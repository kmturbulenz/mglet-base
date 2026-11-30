MODULE allocatable_data_mod

    USE iso_fortran_env, ONLY: int32, real32
    IMPLICIT NONE (type, external)
    PRIVATE

    ! Type declarations (replication of MGLET-NG)
    TYPE :: stencil_data_t
        INTEGER(int32), ALLOCATABLE :: values(:)
        REAL(real32), ALLOCATABLE :: real_values(:)
    END TYPE stencil_data_t

    TYPE, EXTENDS(stencil_data_t) :: stencil_t
        INTEGER :: n_values = 0
    END TYPE stencil_t

    TYPE :: collection_t
        TYPE(stencil_t), ALLOCATABLE :: stencils(:)
    END TYPE collection_t


    ! Module-level variables (public)
    TYPE(collection_t), PUBLIC :: temporary, result

END MODULE allocatable_data_mod
