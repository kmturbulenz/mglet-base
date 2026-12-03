#include <type_traits>

#include "errr.h"
#include "gpu_check.h"
#include "gpu_include.h"
#include "mapped_arr_view.h"
#include "runtime_wrapper.h"

namespace mglet::gpu {

namespace {

struct sip_launch_config {
    std::size_t shared_bytes = 0;
    mgletint cube_size = -1;
    mgletint mapping_grid = 0;
    std::size_t grid_count = 0;
};

sip_launch_config sip_config(
    std::size_t count, const mgletint* grids, const gridinfo_t* info)
{
    sip_launch_config config;
    const auto max_shared_bytes = max_lds_size_per_block();
    std::size_t largest = 0;
    for (std::size_t g = 0; g < count; ++g) {
        if (grids[g] == 0) continue;
        ++config.grid_count;
        const auto& grid = info[grids[g] - 1];
        const auto cube = grid.ii == grid.jj && grid.jj == grid.kk ? grid.ii : 0;
        if (config.cube_size == -1) {
            config.cube_size = cube;
            config.mapping_grid = grids[g] - 1;
        }
        else if (config.cube_size != cube) config.cube_size = 0;
        if (grid.ii <= 4 || grid.jj <= 4 || grid.kk <= 4) continue;
        const auto size = std::size_t(grid.ii - 4) * (grid.jj - 4) * (grid.kk - 4);
        if (size <= max_shared_bytes / sizeof(mgletreal) && size > largest)
            largest = size;
    }
    config.shared_bytes = largest * sizeof(mgletreal);
    return config;
}

template <class Launch>
void sip_dispatch(mgletint cube_size, Launch launch) {
    switch (cube_size) {
    case 20: launch(std::integral_constant<mgletint, 20>{}); break;
    case 24: launch(std::integral_constant<mgletint, 24>{}); break;
    case 28: launch(std::integral_constant<mgletint, 28>{}); break;
    default: launch(std::integral_constant<mgletint, 0>{}); break;
    }
}

template <bool Backward>
unsigned sip_block_size(const sip_launch_config& config) {
#if defined(_MGLET_HIP_) && !defined(_MGLET_DOUBLE_PRECISION_)
    // Measured on gfx1201; larger 20^3 forward batches favor 320 threads.
    switch (config.cube_size) {
    case 20: return !Backward && config.grid_count >= 256 ? 320 : 256;
    case 24: return 384;
    case 28: return 1024;
    }
#endif
    return 512;
}

// The cache contains only interior cells; neighboring halo values stay in res.
// The template keeps the large-grid global-memory path free of LDS accesses.
template <bool Cached>
__device__ __forceinline__ void sipiter1_grid(
    mgletreal* __restrict__ res,
    const mgletreal* __restrict__ rhs,
    const mgletreal* __restrict__ lw,
    const mgletreal* __restrict__ ls,
    const mgletreal* __restrict__ lb,
    const mgletreal* __restrict__ lpr,
    const mgletifk* __restrict__ mip,
    const mgletifk* __restrict__ idxsip,
    mgletreal* cached_res,
    mgletint kk, mgletint jj, mgletint ii, mgletint ip3, mgletint map_ip3)
{
    const auto nk = kk - 4, nj = jj - 4, ni = ii - 4;
    for (mgletint m = 9; m <= ii + jj + kk - 6; ++m) {
        const auto lm = static_cast<mgletint>(mip[map_ip3 + m - 1]);
        const auto lp = static_cast<mgletint>(mip[map_ip3 + m]) - lm;

        for (mgletint ip = 1 + threadIdx.x; ip <= lp; ip += blockDim.x) {
            const auto iacc = lm + ip;
            const auto sip_idx = ip3 + iacc - 1;
            const auto local = static_cast<mgletint>(idxsip[map_ip3 + iacc - 1]) - 1;
            const auto idx = ip3 + local;
            const auto idx_km = idx - 1;
            const auto idx_jm = idx - kk;
            const auto idx_im = idx - kk * jj;

            mgletreal value = (rhs[idx] + res[idx]) * lpr[sip_idx];
            if constexpr (Cached) {
                const auto k = local % kk - 2;
                const auto j = (local / kk) % jj - 2;
                const auto i = local / (kk * jj) - 2;
                const auto c = k + nk * (j + nj * i);
                value -= lb[sip_idx] * (k > 0 ? cached_res[c - 1] : res[idx_km]);
                value -= ls[sip_idx] * (j > 0 ? cached_res[c - nk] : res[idx_jm]);
                value -= lw[sip_idx] * (i > 0 ? cached_res[c - nk * nj] : res[idx_im]);
                cached_res[c] = value;
            } else {
                value -= lb[sip_idx] * res[idx_km];
                value -= ls[sip_idx] * res[idx_jm];
                value -= lw[sip_idx] * res[idx_im];
                res[idx] = value;
            }
        }
        __syncthreads();
    }

    if constexpr (Cached) {
        for (mgletint c = threadIdx.x; c < ni * nj * nk; c += blockDim.x) {
            const auto k = 2 + c % nk;
            const auto j = 2 + (c / nk) % nj;
            const auto i = 2 + c / (nk * nj);
            res[ip3 + k + j * kk + i * kk * jj] = cached_res[c];
        }
    }
}

template <bool Cached>
__device__ __forceinline__ void sipiter2_grid(
    mgletreal* __restrict__ phi,
    mgletreal* __restrict__ res,
    const mgletreal* __restrict__ ue,
    const mgletreal* __restrict__ un,
    const mgletreal* __restrict__ ut,
    const mgletifk* __restrict__ mip,
    const mgletifk* __restrict__ idxsip,
    mgletreal* cached_res,
    mgletint kk, mgletint jj, mgletint ii, mgletint ip3, mgletint map_ip3)
{
    const auto nk = kk - 4, nj = jj - 4, ni = ii - 4;
    for (mgletint m = ii + jj + kk - 6; m >= 9; --m) {
        const auto lm = static_cast<mgletint>(mip[map_ip3 + m - 1]);
        const auto lp = static_cast<mgletint>(mip[map_ip3 + m]) - lm;

        for (mgletint ip = 1 + threadIdx.x; ip <= lp; ip += blockDim.x) {
            const auto iacc = lm + ip;
            const auto sip_idx = ip3 + iacc - 1;
            const auto local = static_cast<mgletint>(idxsip[map_ip3 + iacc - 1]) - 1;
            const auto idx = ip3 + local;
            const auto idx_kp = idx + 1;
            const auto idx_jp = idx + kk;
            const auto idx_ip = idx + kk * jj;

            mgletreal value = res[idx];
            if constexpr (Cached) {
                const auto k = local % kk - 2;
                const auto j = (local / kk) % jj - 2;
                const auto i = local / (kk * jj) - 2;
                const auto c = k + nk * (j + nj * i);
                value -= ut[sip_idx] * (k < nk - 1 ? cached_res[c + 1] : res[idx_kp]);
                value -= un[sip_idx] * (j < nj - 1 ? cached_res[c + nk] : res[idx_jp]);
                value -= ue[sip_idx] * (i < ni - 1 ? cached_res[c + nk * nj] : res[idx_ip]);
                cached_res[c] = value;
            } else {
                value -= ut[sip_idx] * res[idx_kp];
                value -= un[sip_idx] * res[idx_jp];
                value -= ue[sip_idx] * res[idx_ip];
                res[idx] = value;
            }
        }
        __syncthreads();
    }

    for (mgletint c = threadIdx.x; c < ni * nj * nk; c += blockDim.x) {
        const auto k = 2 + c % nk;
        const auto j = 2 + (c / nk) % nj;
        const auto i = 2 + c / (nk * nj);
        const auto idx = ip3 + k + j * kk + i * kk * jj;
        const auto value = Cached ? cached_res[c] : res[idx];
        if constexpr (Cached) res[idx] = value;
        phi[idx] += value;
    }
}

template <mgletint CubeSize>
__global__ void sipiter1_hyperplane_level_kernel(
    mgletreal* __restrict__ res,
    const mgletreal* __restrict__ rhs,
    const mgletreal* __restrict__ lw,
    const mgletreal* __restrict__ ls,
    const mgletreal* __restrict__ lb,
    const mgletreal* __restrict__ lpr,
    const mgletifk* __restrict__ mip,
    const mgletifk* __restrict__ idxsip,
    mgletint nmygridsonlvl,
    const mgletint* __restrict__ mygridsonlvl,
    const gridinfo_t* __restrict__ gridinfo,
    const mgletint* __restrict__ ip3d,
    mgletint mapping_grid,
    std::size_t shared_bytes)
{
    if (blockIdx.x >= nmygridsonlvl) return;
    const auto grid_id = mygridsonlvl[blockIdx.x];
    if (grid_id == 0) return;
    const auto igrid = grid_id - 1;
    const auto kk = CubeSize ? CubeSize : gridinfo[igrid].kk;
    const auto jj = CubeSize ? CubeSize : gridinfo[igrid].jj;
    const auto ii = CubeSize ? CubeSize : gridinfo[igrid].ii;
    if (kk <= 4 || jj <= 4 || ii <= 4) return;
    const auto ip3 = ip3d[igrid] - 1;
    // Equal-sized grids have identical traversal tables.
    const auto map_ip3 = CubeSize ? ip3d[mapping_grid] - 1 : ip3;
    extern __shared__ mgletreal cached_res[];
    const auto interior_size = std::size_t(kk - 4) * (jj - 4) * (ii - 4);
    if (interior_size <= shared_bytes / sizeof(mgletreal))
        sipiter1_grid<true>(res, rhs, lw, ls, lb, lpr, mip, idxsip,
                            cached_res, kk, jj, ii, ip3, map_ip3);
    else
        sipiter1_grid<false>(res, rhs, lw, ls, lb, lpr, mip, idxsip,
                             cached_res, kk, jj, ii, ip3, map_ip3);
}

template <mgletint CubeSize>
__global__ void sipiter2_hyperplane_level_kernel(
    mgletreal* __restrict__ phi,
    mgletreal* __restrict__ res,
    const mgletreal* __restrict__ ue,
    const mgletreal* __restrict__ un,
    const mgletreal* __restrict__ ut,
    const mgletifk* __restrict__ mip,
    const mgletifk* __restrict__ idxsip,
    mgletint nmygridsonlvl,
    const mgletint* __restrict__ mygridsonlvl,
    const gridinfo_t* __restrict__ gridinfo,
    const mgletint* __restrict__ ip3d,
    mgletint mapping_grid,
    std::size_t shared_bytes)
{
    if (blockIdx.x >= nmygridsonlvl) return;
    const auto grid_id = mygridsonlvl[blockIdx.x];
    if (grid_id == 0) return;
    const auto igrid = grid_id - 1;
    const auto kk = CubeSize ? CubeSize : gridinfo[igrid].kk;
    const auto jj = CubeSize ? CubeSize : gridinfo[igrid].jj;
    const auto ii = CubeSize ? CubeSize : gridinfo[igrid].ii;
    if (kk <= 4 || jj <= 4 || ii <= 4) return;
    const auto ip3 = ip3d[igrid] - 1;
    const auto map_ip3 = CubeSize ? ip3d[mapping_grid] - 1 : ip3;
    extern __shared__ mgletreal cached_res[];
    const auto interior_size = std::size_t(kk - 4) * (jj - 4) * (ii - 4);
    if (interior_size <= shared_bytes / sizeof(mgletreal))
        sipiter2_grid<true>(phi, res, ue, un, ut, mip, idxsip,
                            cached_res, kk, jj, ii, ip3, map_ip3);
    else
        sipiter2_grid<false>(phi, res, ue, un, ut, mip, idxsip,
                             cached_res, kk, jj, ii, ip3, map_ip3);
}

void sipiter1_hyperplane_level(
    MappedArrView<mgletreal>(res),
    MappedArrView<const mgletreal> rhs,
    MappedArrView<const mgletreal> siplw,
    MappedArrView<const mgletreal> sipls,
    MappedArrView<const mgletreal> siplb,
    MappedArrView<const mgletreal> siplpr,
    MappedArrView<const mgletifk> miphp,
    MappedArrView<const mgletifk> idxhp,
    MappedArrView<const mgletint> mygridsonlvl,
    MappedArrView<const gridinfo_t> gridinfo,
    MappedArrView<const mgletint> ip3d)
{
    const auto nmygridsonlvl = mygridsonlvl.flat_size();

    const auto blocks = ::dim3{static_cast<unsigned>(nmygridsonlvl)};
    const auto config = sip_config(
        nmygridsonlvl, mygridsonlvl.host_ptr(), gridinfo.host_ptr());
    const auto threads = ::dim3{sip_block_size<false>(config)};

    sip_dispatch(config.cube_size, [&](auto size) {
        sipiter1_hyperplane_level_kernel<decltype(size)::value>
            <<<blocks, threads, config.shared_bytes>>>(
            res.device_ptr(),
            rhs.device_ptr(),
            siplw.device_ptr(),
            sipls.device_ptr(),
            siplb.device_ptr(),
            siplpr.device_ptr(),
            miphp.device_ptr(),
            idxhp.device_ptr(),
            nmygridsonlvl,
            mygridsonlvl.device_ptr(),
            gridinfo.device_ptr(),
            ip3d.device_ptr(),
            config.mapping_grid,
            config.shared_bytes);
    });

    GPU_CHECK(gpuGetLastError());
    GPU_CHECK(gpuDeviceSynchronize());
}

void sipiter2_hyperplane_level(
    MappedArrView<mgletreal> dp,
    MappedArrView<mgletreal> res,
    MappedArrView<const mgletreal> sipue,
    MappedArrView<const mgletreal> sipun,
    MappedArrView<const mgletreal> siput,
    MappedArrView<const mgletifk> miphp,
    MappedArrView<const mgletifk> idxhp,
    MappedArrView<const mgletint> mygridsonlvl,
    MappedArrView<const gridinfo_t> gridinfo,
    MappedArrView<const mgletint> ip3d)
{
    const auto nmygridsonlvl = mygridsonlvl.flat_size();

    const auto blocks = ::dim3{static_cast<unsigned>(nmygridsonlvl)};
    const auto config = sip_config(
        nmygridsonlvl, mygridsonlvl.host_ptr(), gridinfo.host_ptr());
    const auto threads = ::dim3{sip_block_size<true>(config)};

    sip_dispatch(config.cube_size, [&](auto size) {
        sipiter2_hyperplane_level_kernel<decltype(size)::value>
            <<<blocks, threads, config.shared_bytes>>>(
            dp.device_ptr(),
            res.device_ptr(),
            sipue.device_ptr(),
            sipun.device_ptr(),
            siput.device_ptr(),
            miphp.device_ptr(),
            idxhp.device_ptr(),
            nmygridsonlvl,
            mygridsonlvl.device_ptr(),
            gridinfo.device_ptr(),
            ip3d.device_ptr(),
            config.mapping_grid,
            config.shared_bytes);
    });

    GPU_CHECK(gpuGetLastError());
    GPU_CHECK(gpuDeviceSynchronize());
}

} // namespace

extern "C" void sipiter1_hyperplane_level_c(
    CFI_cdesc_t* res,
    CFI_cdesc_t* rhs,
    CFI_cdesc_t* siplw,
    CFI_cdesc_t* sipls,
    CFI_cdesc_t* siplb,
    CFI_cdesc_t* siplpr,
    CFI_cdesc_t* miphp,
    CFI_cdesc_t* idxhp,
    CFI_cdesc_t* mygridsonlvl,
    CFI_cdesc_t* gridinfo,
    CFI_cdesc_t* ip3d)
{
    mglet::gpu::sipiter1_hyperplane_level(
        mglet::gpu::MappedArrView<mgletreal>(res),
        mglet::gpu::MappedArrView<const mgletreal>(rhs),
        mglet::gpu::MappedArrView<const mgletreal>(siplw),
        mglet::gpu::MappedArrView<const mgletreal>(sipls),
        mglet::gpu::MappedArrView<const mgletreal>(siplb),
        mglet::gpu::MappedArrView<const mgletreal>(siplpr),
        mglet::gpu::MappedArrView<const mgletifk>(miphp),
        mglet::gpu::MappedArrView<const mgletifk>(idxhp),
        mglet::gpu::MappedArrView<const mgletint>(mygridsonlvl),
        mglet::gpu::MappedArrView<const gridinfo_t>(gridinfo),
        mglet::gpu::MappedArrView<const mgletint>(ip3d));
}

extern "C" void sipiter2_hyperplane_level_c(
    CFI_cdesc_t* dp,
    CFI_cdesc_t* res,
    CFI_cdesc_t* sipue,
    CFI_cdesc_t* sipun,
    CFI_cdesc_t* siput,
    CFI_cdesc_t* miphp,
    CFI_cdesc_t* idxhp,
    CFI_cdesc_t* mygridsonlvl,
    CFI_cdesc_t* gridinfo,
    CFI_cdesc_t* ip3d)
{
    mglet::gpu::sipiter2_hyperplane_level(
        mglet::gpu::MappedArrView<mgletreal>(dp),
        mglet::gpu::MappedArrView<mgletreal>(res),
        mglet::gpu::MappedArrView<const mgletreal>(sipue),
        mglet::gpu::MappedArrView<const mgletreal>(sipun),
        mglet::gpu::MappedArrView<const mgletreal>(siput),
        mglet::gpu::MappedArrView<const mgletifk>(miphp),
        mglet::gpu::MappedArrView<const mgletifk>(idxhp),
        mglet::gpu::MappedArrView<const mgletint>(mygridsonlvl),
        mglet::gpu::MappedArrView<const gridinfo_t>(gridinfo),
        mglet::gpu::MappedArrView<const mgletint>(ip3d));
}

} // namespace mglet::gpu
