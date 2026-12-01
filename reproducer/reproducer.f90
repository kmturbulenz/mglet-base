

PROGRAM allocatable_array_reproducer

    USE iso_fortran_env, ONLY: int32, real32, error_unit
    USE allocatable_data_mod
    IMPLICIT NONE (type, external)

    ! Parameters for problem definition
    INTEGER, PARAMETER :: n_grids = 64
    INTEGER, PARAMETER :: ii = 32
    INTEGER, PARAMETER :: jj = 32
    INTEGER, PARAMETER :: kk = 32
    REAL(real32), ALLOCATABLE :: array(:, :, :, :), ref(:, :, :, :)
    INTEGER :: ig

    ! Local variables
    TYPE(collection_t), ALLOCATABLE :: mastersmall(:)

    ! Allocate the 4D array for storing real values
    ALLOCATE(array(kk, jj, ii, n_grids))
    array = 1.0_real32
    ALLOCATE(ref(kk, jj, ii, n_grids))
    ref = array

    ALLOCATE(mastersmall(n_grids))
    CALL initialize(mastersmall, n_grids, kk, jj, ii)

    !$omp target data map(tofrom: array, mastersmall)

    !$omp target teams distribute private(ig)
    DO ig = 1, n_grids
        ! Setting the "stencils" on one grid
        !$omp parallel
        CALL set_stencils(array(:, :, :, ig), mastersmall(ig))
        !$omp end parallel
    END DO
    !$omp end target teams distribute

    !$omp end target data

    DO ig = 1, n_grids
        CALL set_stencils(ref(:, :, :, ig), mastersmall(ig))
    END DO

    WRITE(*, *) MINVAL(array), MAXVAL(array)
    WRITE(*, *) MINVAL(ref), MAXVAL(ref)
    WRITE(*, *) "Difference:", MAXVAL(ABS(array - ref))

    DEALLOCATE(array)
    DEALLOCATE(mastersmall)
    DEALLOCATE(ref)

CONTAINS

    SUBROUTINE set_stencils(array, mastersmall)

        REAL(real32), INTENT(INOUT) :: array(*)
        TYPE(collection_t), INTENT(IN) :: mastersmall

        INTEGER :: i

        ! Loop over all stencils in the mastersmall collection

        !$omp do private(i)
        DO i = 1, SIZE(mastersmall%stencils)

            BLOCK

            INTEGER :: j, idx_center, idx_peri, iter
            REAL(real32) :: coeff_peri

            ! Processing one stencil
            DO j = 1, mastersmall%stencils(i)%n_stencil
                DO iter = 2, mastersmall%stencils(i)%n_stencil
                    idx_center = mastersmall%stencils(i)%int_values(1)
                    idx_peri = mastersmall%stencils(i)%int_values(iter)
                    coeff_peri = mastersmall%stencils(i)%real_values(iter)
                    array(idx_center) = array(idx_center) + &
                        coeff_peri * array(idx_center)
                END DO
            END DO

            END BLOCK

        END DO
        !$omp end do

    END SUBROUTINE set_stencils

END PROGRAM allocatable_array_reproducer
