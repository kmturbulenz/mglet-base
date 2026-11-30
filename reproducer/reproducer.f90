

PROGRAM allocatable_array_reproducer

    USE iso_fortran_env, ONLY: int32, real32, error_unit
    USE allocatable_data_mod
    IMPLICIT NONE (type, external)

    ! Parameters for problem definition
    INTEGER, PARAMETER :: n_objects = 64
    INTEGER, PARAMETER :: max_array_size = 128
    INTEGER, PARAMETER :: n_iterations = 20
    REAL(real32), PARAMETER :: real_tolerance = 32.0 * EPSILON(1.0_real32)

    ! Local variables
    INTEGER :: i, j, iteration
    INTEGER(int32) :: increment, expected
    REAL(real32) :: real_expected

    CALL check(n_objects > 0, "n_objects must be positive")
    CALL check(max_array_size > 0, "max_array_size must be positive")
    CALL check(n_iterations >= 0, "n_iterations must be nonnegative")

    WRITE(*, '(A, I0)') "Objects: ", n_objects
    WRITE(*, '(A, I0)') "Maximum inner array size: ", max_array_size
    WRITE(*, '(A, I0)') "Iterations: ", n_iterations

    ! Initialize temporary and result
    CALL initialize(n_objects, max_array_size)

    ! Verification of copied data
    DO i = 1, n_objects
        DO j = 1, result%stencils(i)%n_values
            expected = INT(i, int32) + INT(j, int32)
            CALL check(result%stencils(i)%values(j) == expected, &
                "Incorrect copied value")
            real_expected = REAL(i, real32) + 0.5_real32 * REAL(j, real32)
            CALL check(ABS(result%stencils(i)%real_values(j) - real_expected) &
                <= real_tolerance * MAX(1.0_real32, ABS(real_expected)), &
                "Incorrect copied real value")
        END DO
    END DO

    DO iteration = 1, n_iterations
        DO i = 1, n_objects
            result%stencils(i)%values = result%stencils(i)%values + &
                INT(iteration, int32)
            result%stencils(i)%real_values = result%stencils(i)%real_values + &
                0.25_real32 * REAL(iteration, real32)
        END DO
    END DO

    increment = INT(n_iterations, int32) * &
        (INT(n_iterations, int32) + 1_int32) / 2_int32
    DO i = 1, n_objects
        DO j = 1, result%stencils(i)%n_values
            expected = INT(i, int32) + INT(j, int32) + increment
            CALL check(result%stencils(i)%values(j) == expected, &
                "Incorrect value after dummy operations")
            real_expected = REAL(i, real32) + 0.5_real32 * REAL(j, real32) + &
                0.25_real32 * REAL(increment, real32)
            CALL check(ABS(result%stencils(i)%real_values(j) - real_expected) &
                <= real_tolerance * MAX(1.0_real32, ABS(real_expected)), &
                "Incorrect real value after dummy operations")
        END DO
        DEALLOCATE(result%stencils(i)%values, result%stencils(i)%real_values)
        CALL check(.NOT. ALLOCATED(result%stencils(i)%values), &
            "Result inner array is still allocated")
        CALL check(.NOT. ALLOCATED(result%stencils(i)%real_values), &
            "Result real inner array is still allocated")
    END DO

    DEALLOCATE(result%stencils)
    CALL check(.NOT. ALLOCATED(result%stencils), &
        "Result object array is still allocated")
    WRITE(*, '(A)') "PASS: allocation, operations, checks and deallocation"

CONTAINS

    SUBROUTINE check(condition, message)
        LOGICAL, INTENT(in) :: condition
        CHARACTER(LEN=*), INTENT(in) :: message

        IF (.NOT. condition) THEN
            WRITE(error_unit, '(A)') "FAIL: "//message
            ERROR STOP 1
        END IF
    END SUBROUTINE check

END PROGRAM allocatable_array_reproducer
