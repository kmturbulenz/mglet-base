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

    ! Public subroutines
    PUBLIC :: initialize, finish

CONTAINS

    SUBROUTINE initialize(n_objects, max_array_size)
        INTEGER, INTENT(in) :: n_objects, max_array_size
        INTEGER :: i, j, allocation_status
        INTEGER(int32) :: i32, j32

        ! Allocation and initialization of temporary objects
        ALLOCATE(temporary%stencils(n_objects), STAT=allocation_status)
        IF (allocation_status /= 0) ERROR STOP "Temporary object allocation failed"

        DO i = 1, n_objects
            ! Number of entries and allocation
            temporary%stencils(i)%n_values = 1 + MOD(i - 1, max_array_size)
            ALLOCATE(temporary%stencils(i)%values(max_array_size), &
                temporary%stencils(i)%real_values(max_array_size), &
                STAT=allocation_status)
            IF (allocation_status /= 0) ERROR STOP "Temporary values allocation failed"

            ! Initialize arrays with default values
            temporary%stencils(i)%values = -1_int32
            temporary%stencils(i)%real_values = -1.0_real32

            ! Filling arrays with computed values
            DO j = 1, temporary%stencils(i)%n_values
                i32 = INT(i, int32)
                j32 = INT(j, int32)
                temporary%stencils(i)%values(j) = i32 + j32
                temporary%stencils(i)%real_values(j) = &
                    REAL(i, real32) + 0.5_real32 * REAL(j, real32)
            END DO
        END DO

        ! Allocate and populate result
        ALLOCATE(result%stencils(n_objects), STAT=allocation_status)
        IF (allocation_status /= 0) ERROR STOP "Result object allocation failed"

        DO i = 1, n_objects
            result%stencils(i)%n_values = temporary%stencils(i)%n_values
            ALLOCATE(result%stencils(i)%values(result%stencils(i)%n_values), &
                result%stencils(i)%real_values(result%stencils(i)%n_values), &
                STAT=allocation_status)
            IF (allocation_status /= 0) ERROR STOP "Result values allocation failed"

            result%stencils(i)%values = &
                temporary%stencils(i)%values(1:result%stencils(i)%n_values)
            result%stencils(i)%real_values = &
                temporary%stencils(i)%real_values(1:result%stencils(i)%n_values)
        END DO

        ! Deallocate temporary (it's no longer needed)
        DEALLOCATE(temporary%stencils)

    END SUBROUTINE initialize


    SUBROUTINE finish(n_objects)
        INTEGER, INTENT(in) :: n_objects
        INTEGER :: i, allocation_status

        ! Deallocate inner arrays of result
        DO i = 1, n_objects
            IF (ALLOCATED(result%stencils(i)%values)) THEN
                DEALLOCATE(result%stencils(i)%values, STAT=allocation_status)
                IF (allocation_status /= 0) ERROR STOP "Failed to deallocate result values"
            END IF
            IF (ALLOCATED(result%stencils(i)%real_values)) THEN
                DEALLOCATE(result%stencils(i)%real_values, STAT=allocation_status)
                IF (allocation_status /= 0) ERROR STOP "Failed to deallocate result real_values"
            END IF
        END DO

        ! Deallocate outer result array
        IF (ALLOCATED(result%stencils)) THEN
            DEALLOCATE(result%stencils, STAT=allocation_status)
            IF (allocation_status /= 0) ERROR STOP "Failed to deallocate result stencils"
        END IF

    END SUBROUTINE finish

END MODULE allocatable_data_mod

