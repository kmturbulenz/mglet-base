
MODULE laplacephi_mod
    USE core_mod

    IMPLICIT NONE(type, external)
    PRIVATE

    TYPE(field_t) :: me_active
    TYPE(intfield_t) :: me_idx, me_k, me_j, me_i, &
        nbr_kp, nbr_km, nbr_jp, nbr_jm, nbr_ip, nbr_im

    PUBLIC :: laplacephi, laplacephi_level, laplacephi_init, laplacephi_finish

CONTAINS

    SUBROUTINE laplacephi(res_f, phi_f)
        ! Subroutine arguments
        TYPE(field_t), INTENT(inout) :: res_f
        TYPE(field_t), INTENT(in) :: phi_f

        ! Local variables
        TYPE(field_t), POINTER :: gsaw, gsae, gsas, gsan, gsab, gsat, gsap, bp_f

        CALL get_field(gsaw, "GSAW")
        CALL get_field(gsae, "GSAE")
        CALL get_field(gsas, "GSAS")
        CALL get_field(gsan, "GSAN")
        CALL get_field(gsab, "GSAB")
        CALL get_field(gsat, "GSAT")
        CALL get_field(gsap, "GSAP")
        CALL get_field(bp_f, "BP")

        CALL profile_range_push("laplacephi")

        ! This is the MGLET-way of iterating
        ! CALL laplacephi_impl(res_f%arr, phi_f%arr, gsaw%arr, gsae%arr, &
        !     gsas%arr, gsan%arr, gsab%arr, gsat%arr, gsap%arr, bp_f%arr)

        ! This is a new idea
        CALL laplacephi_glob(res_f%arr, phi_f%arr, gsaw%arr, gsae%arr, &
            gsas%arr, gsan%arr, gsab%arr, gsat%arr, gsap%arr, bp_f%arr, &
            me_active%arr, me_k%arr, me_j%arr, me_i%arr, &
            nbr_kp%arr, nbr_km%arr, nbr_jp%arr, nbr_jm%arr, nbr_ip%arr, &
            nbr_im%arr)

        CALL profile_range_pop()

    END SUBROUTINE laplacephi


    SUBROUTINE laplacephi_init()
        ! Initialization code for laplacephi module

        INTEGER(intk) :: idx, idx_kp, idx_km, idx_jp, idx_jm, idx_ip, idx_im
        INTEGER(intk) :: i, j, k, ii, jj, kk, igrid, ip3, ipx, ipy, ipz, ig
        INTEGER(intk) :: count
        REAL(realk) :: val

        CALL me_active%init("me_active")
        CALL me_idx%init("me_idx")
        CALL me_k%init("me_k")
        CALL me_j%init("me_j")
        CALL me_i%init("me_i")
        CALL nbr_kp%init("nbr_kp")
        CALL nbr_km%init("nbr_km")
        CALL nbr_jp%init("nbr_jp")
        CALL nbr_jm%init("nbr_jm")
        CALL nbr_ip%init("nbr_ip")
        CALL nbr_im%init("nbr_im")

        me_active%arr = 0.0_realk
        me_idx%arr = 1
        me_k%arr = 1
        me_j%arr = 1
        me_i%arr = 1
        nbr_kp%arr = 1
        nbr_km%arr = 1
        nbr_jp%arr = 1
        nbr_jm%arr = 1
        nbr_ip%arr = 1
        nbr_im%arr = 1

        count = 0
        DO ig = 1, nmygrids

            igrid = mygrids(ig)
            CALL get_mgdims(kk, jj, ii, igrid)
            CALL get_ip3(ip3, igrid)
            CALL get_ip1x(ipx, igrid)
            CALL get_ip1y(ipy, igrid)
            CALL get_ip1z(ipz, igrid)

            DO i = 1, ii
                DO j = 1, jj
                    DO k = 1, kk

                        count = count + 1
                        idx = ip3 + (k-1) + (j-1)*kk + (i-1)*kk*jj
                        IF (count /= idx) THEN
                            PRINT *, "Count and idx mismatch: ", count, idx
                            CALL errr(__FILE__, __LINE__)
                        END IF

                        idx_kp = idx + 1
                        idx_km = idx - 1
                        idx_jp = idx + kk
                        idx_jm = idx - kk
                        idx_ip = idx + kk*jj
                        idx_im = idx - kk*jj

                        IF (i > 2 .AND. i < ii-1 .AND. &
                            j > 2 .AND. j < jj-1 .AND. &
                            k > 2 .AND. k < kk-1) THEN
                            me_active%arr(idx) = 1.0_realk
                            me_idx%arr(idx) = INT(idx, ifk)
                            me_k%arr(idx) = INT(ipz + (k-1), ifk)
                            me_j%arr(idx) = INT(ipy + (j-1), ifk)
                            me_i%arr(idx) = INT(ipx + (i-1), ifk)
                            nbr_kp%arr(idx) = INT(idx_kp, ifk)
                            nbr_km%arr(idx) = INT(idx_km, ifk)
                            nbr_jp%arr(idx) = INT(idx_jp, ifk)
                            nbr_jm%arr(idx) = INT(idx_jm, ifk)
                            nbr_ip%arr(idx) = INT(idx_ip, ifk)
                            nbr_im%arr(idx) = INT(idx_im, ifk)
                        END IF

                    END DO
                END DO
            END DO
        END DO

        CALL me_active%copy_arr_to_device()
        CALL me_idx%copy_arr_to_device()
        CALL me_k%copy_arr_to_device()
        CALL me_j%copy_arr_to_device()
        CALL me_i%copy_arr_to_device()
        CALL nbr_kp%copy_arr_to_device()
        CALL nbr_km%copy_arr_to_device()
        CALL nbr_jp%copy_arr_to_device()
        CALL nbr_jm%copy_arr_to_device()
        CALL nbr_ip%copy_arr_to_device()
        CALL nbr_im%copy_arr_to_device()

    END SUBROUTINE laplacephi_init

    SUBROUTINE laplacephi_finish()

        ! Finalization code for laplacephi module
        CALL me_active%finish()
        CALL me_idx%finish()
        CALL me_k%finish()
        CALL me_j%finish()
        CALL me_i%finish()
        CALL nbr_kp%finish()
        CALL nbr_km%finish()
        CALL nbr_jp%finish()
        CALL nbr_jm%finish()
        CALL nbr_ip%finish()
        CALL nbr_im%finish()

    END SUBROUTINE laplacephi_finish


    SUBROUTINE laplacephi_glob(res, phi, aw, ae, as, an, ab, at, ap, bp, &
        me_active, me_k, me_j, me_i, &
        nbr_kp, nbr_km, nbr_jp, nbr_jm, nbr_ip, nbr_im)

        ! Subroutine arguments
        REAL(realk), INTENT(inout) :: res(*)
        REAL(realk), INTENT(in) :: phi(*)
        REAL(realk), INTENT(in) :: aw(*), ae(*), as(*), an(*), ab(*), at(*)
        REAL(realk), INTENT(in) :: ap(*), bp(*), me_active(*)
        INTEGER(ifk), INTENT(in) :: me_k(*), me_j(*), me_i(*), &
            nbr_kp(*), nbr_km(*), nbr_jp(*), nbr_jm(*), nbr_ip(*), nbr_im(*)

        ! Local variables
        INTEGER(intk) :: iter
        REAL(realk) :: val

        !$omp target teams distribute parallel do private(iter, val)
        DO iter = 1, idim3d

            val = - ap(iter)*phi(iter) &
                - aw(me_i(iter))*phi(nbr_im(iter))*bp(nbr_im(iter))*bp(iter) &
                - ae(me_i(iter))*phi(nbr_ip(iter))*bp(iter)*bp(nbr_ip(iter)) &
                - as(me_j(iter))*phi(nbr_jm(iter))*bp(nbr_jm(iter))*bp(iter) &
                - an(me_j(iter))*phi(nbr_jp(iter))*bp(iter)*bp(nbr_jp(iter)) &
                - ab(me_k(iter))*phi(nbr_km(iter))*bp(nbr_km(iter))*bp(iter) &
                - at(me_k(iter))*phi(nbr_kp(iter))*bp(iter)*bp(nbr_kp(iter))

            res(iter) = &
                (1.0 - me_active(iter)) * res(iter) + &
                (0.0 + me_active(iter)) * val

        END DO
        !$omp end target teams distribute parallel do

    END SUBROUTINE laplacephi_glob


    SUBROUTINE laplacephi_impl(res, phi, aw, ae, as, an, ab, at, ap, bp)
        ! Subroutine arguments
        REAL(realk), INTENT(inout) :: res(*)
        REAL(realk), INTENT(in) :: phi(*)
        REAL(realk), INTENT(in) :: aw(*), ae(*), as(*), an(*), ab(*), at(*)
        REAL(realk), INTENT(in) :: ap(*), bp(*)

        ! Local variables
        INTEGER(intk) :: i, igrid, kk, jj, ii, ip3, ipx, ipy, ipz

        !$omp target teams distribute private(i, igrid, kk, jj, ii, ip3, ipx, &
        !$omp& ipy, ipz)
        DO i = 1, nmygrids
            igrid = mygrids(i)
            CALL get_mgdims(kk, jj, ii, igrid)

            CALL get_ip3(ip3, igrid)
            CALL get_ip1x(ipx, igrid)
            CALL get_ip1y(ipy, igrid)
            CALL get_ip1z(ipz, igrid)

            !$omp parallel
            CALL laplacephi_grid(kk, jj, ii, res(ip3), phi(ip3), &
                aw(ipx), ae(ipx), an(ipy), as(ipy), at(ipz), ab(ipz), &
                ap(ip3), bp(ip3))
            !$omp end parallel
        END DO
        !$omp end target teams distribute
    END SUBROUTINE laplacephi_impl


    SUBROUTINE laplacephi_level(ilevel, res_f, phi_f)
        ! Subroutine arguments
        INTEGER(intk), INTENT(in):: ilevel
        TYPE(field_t), INTENT(inout) :: res_f
        TYPE(field_t), INTENT(in) :: phi_f

        ! Local variables
        TYPE(field_t), POINTER :: gsaw, gsae, gsas, gsan, gsab, gsat, gsap, bp_f

        CALL get_field(gsaw, "GSAW")
        CALL get_field(gsae, "GSAE")
        CALL get_field(gsas, "GSAS")
        CALL get_field(gsan, "GSAN")
        CALL get_field(gsab, "GSAB")
        CALL get_field(gsat, "GSAT")
        CALL get_field(gsap, "GSAP")
        CALL get_field(bp_f, "BP")

        CALL profile_range_push("laplacephi_level")

        CALL laplacephi_level_impl(ilevel, res_f%arr, phi_f%arr, gsaw%arr, &
            gsae%arr, gsas%arr, gsan%arr, gsab%arr, gsat%arr, gsap%arr, &
            bp_f%arr)

        CALL profile_range_pop()
        END SUBROUTINE laplacephi_level


    SUBROUTINE laplacephi_level_impl(ilevel, res, phi, aw, ae, as, an, ab, &
            at, ap, bp)
        ! Subroutine arguments
        INTEGER(intk), INTENT(in) :: ilevel
        REAL(realk), INTENT(inout) :: res(*)
        REAL(realk), INTENT(in) :: phi(*)
        REAL(realk), INTENT(in) :: aw(*), ae(*), as(*), an(*), ab(*), at(*)
        REAL(realk), INTENT(in) :: ap(*), bp(*)

        ! Local variables
        INTEGER(intk) :: i
        INTEGER(intk) :: igrid, kk, jj, ii, ip3, ipx, ipy, ipz

        !$omp target teams distribute private(i, igrid, kk, jj, ii, ip3, ipx, &
        !$omp& ipy, ipz)
        DO i = 1, nmygridslvl(ilevel)

            igrid = mygridslvl(i, ilevel)
            CALL get_mgdims(kk, jj, ii, igrid)

            CALL get_ip3(ip3, igrid)
            CALL get_ip1x(ipx, igrid)
            CALL get_ip1y(ipy, igrid)
            CALL get_ip1z(ipz, igrid)

            BLOCK

            REAL(realk) :: bp_local(kk, jj, ii)

            bp_local(1:kk, 1:jj, 1:ii) = bp(ip3:ip3+ii*jj*kk-1)

            !$omp parallel
            CALL laplacephi_grid(kk, jj, ii, res(ip3), phi(ip3), &
                aw(ipx), ae(ipx), an(ipy), as(ipy), at(ipz), ab(ipz), &
                ap(ip3), bp_local)
            !$omp end parallel

            END BLOCK

        END DO
        !$omp end target teams distribute
    END SUBROUTINE laplacephi_level_impl


    SUBROUTINE laplacephi_grid(kk, jj, ii, res, phi, aw, ae, an, as, &
            at, ab, ap, bp)
        !$omp declare target
        ! Subroutine arguments
        INTEGER(intk), INTENT(in) :: kk, jj, ii
        REAL(realk), INTENT(inout) :: res(kk, jj, ii)
        REAL(realk), INTENT(in) :: phi(kk, jj, ii)
        REAL(realk), INTENT(in) :: aw(ii), ae(ii), an(jj), as(jj), &
            at(kk), ab(kk)
        REAL(realk), INTENT(in) :: ap(kk, jj, ii)
        REAL(realk), INTENT(in) :: bp(kk, jj, ii)

        ! Local variables
        INTEGER :: k, j, i

        !$omp do collapse(3) private(i, j, k)
        DO i = 3, ii-2
            DO j = 3, jj-2
                DO k = 3, kk-2
                    res(k, j, i) = &
                        - aw(i)*phi(k, j, i-1)*bp(k, j, i-1)*bp(k, j, i) &
                        - ae(i)*phi(k, j, i+1)*bp(k, j, i)*bp(k, j, i+1) &
                        - as(j)*phi(k, j-1, i)*bp(k, j-1, i)*bp(k, j, i) &
                        - an(j)*phi(k, j+1, i)*bp(k, j, i)*bp(k, j+1, i) &
                        - ab(k)*phi(k-1, j, i)*bp(k-1, j, i)*bp(k, j, i) &
                        - at(k)*phi(k+1, j, i)*bp(k, j, i)*bp(k+1, j, i) &
                        - ap(k, j, i)*phi(k, j, i)
                END DO
            END DO
        END DO
        !$omp end do

    END SUBROUTINE laplacephi_grid
END MODULE laplacephi_mod
