MODULE allocatable_data_mod

    USE iso_fortran_env, ONLY: int32, real32
    IMPLICIT NONE (type, external)
    PRIVATE

    ! Type declarations (replication of MGLET-NG)
    TYPE :: stencil_data_t
        INTEGER(int32), ALLOCATABLE :: int_values(:)
        REAL(real32), ALLOCATABLE :: real_values(:)
    END TYPE stencil_data_t

    TYPE, EXTENDS(stencil_data_t) :: stencil_t
        INTEGER :: n_stencil = 0
    END TYPE stencil_t

    TYPE :: collection_t
        TYPE(stencil_t), ALLOCATABLE :: stencils(:)
    END TYPE collection_t

    ! Public subroutines
    PUBLIC :: initialize, collection_t

CONTAINS

    SUBROUTINE initialize(mastersmall, n_grids, kk, jj, ii)

        INTEGER, INTENT(in) :: n_grids, kk, jj, ii
        TYPE(collection_t), ALLOCATABLE, INTENT(inout) :: mastersmall(:)

        INTEGER :: i, j, t, n, m, ic, jc, kc, idx(7)

        DO i = 1, n_grids

            ! Number of stencils for one grid
            n = 20 + MOD(i-1, 20)
            ALLOCATE(mastersmall(i)%stencils(n))
            mastersmall(i)%stencils%n_stencil = 0

            ! Creating the stencils
            j = 0

            DO ic = 3, ii-2, 5
                DO jc = 3, jj-2, 3
                    DO kc = 3, kk-2, 4

                        ! Adding a new stencil
                        j = j + 1
                        IF (j <= n) THEN
                            ! Number for this stencil
                            m = 2 + MOD(j-1, 3)
                            mastersmall(i)%stencils(j)%n_stencil = m
                            ALLOCATE(mastersmall(i)%stencils(j)%int_values(m), &
                                     mastersmall(i)%stencils(j)%real_values(m))

                            ! Initialize arrays with default values
                            mastersmall(i)%stencils(j)%int_values = 1_int32
                            mastersmall(i)%stencils(j)%real_values = 0.0_real32

                            idx(1) = (kc-1) + (jc-1)*(kk) + (ic-1)*(jj)*(kk)
                            idx(2) = (kc-1+1) + (jc-1)*(kk) + (ic-1)*(jj)*(kk)
                            idx(3) = (kc-1-1) + (jc-1)*(kk) + (ic-1)*(jj)*(kk)
                            idx(4) = (kc-1) + (jc-1+1)*(kk) + (ic-1)*(jj)*(kk)
                            idx(5) = (kc-1) + (jc-1-1)*(kk) + (ic-1)*(jj)*(kk)
                            idx(6) = (kc-1) + (jc-1)*(kk) + (ic-1+1)*(jj)*(kk)
                            idx(7) = (kc-1) + (jc-1)*(kk) + (ic-1-1)*(jj)*(kk)

                            DO t = 1, m
                                mastersmall(i)%stencils(j)%int_values(t) = &
                                    idx(t)
                                mastersmall(i)%stencils(j)%real_values(t) = &
                                    0.1_real32 * REAL(t, real32)
                            END DO

                        END IF

                    END DO
                END DO
            END DO

        END DO

    END SUBROUTINE initialize

END MODULE allocatable_data_mod

