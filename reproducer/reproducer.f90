PROGRAM allocatable_array_reproducer

    USE iso_fortran_env, ONLY: int32, real32, error_unit
    IMPLICIT NONE (type, external)

    ! Parameters for problem definition
    INTEGER, PARAMETER :: n_objects = 64
    INTEGER, PARAMETER :: max_array_size = 128
    INTEGER, PARAMETER :: n_iterations = 20
    REAL(real32), PARAMETER :: real_tolerance = 32.0 * EPSILON(1.0_real32)

    ! Type declarations
    TYPE :: buffer_t
        INTEGER(int32), ALLOCATABLE :: values(:)
        REAL(real32), ALLOCATABLE :: real_values(:)
    END TYPE buffer_t

    TYPE, EXTENDS(buffer_t) :: object_t
        INTEGER :: n_values = 0
    END TYPE object_t

    TYPE :: collection_t
        TYPE(object_t), ALLOCATABLE :: objects(:)
    END TYPE collection_t


    ! Local variables
    TYPE(collection_t) :: temporary, result
    INTEGER :: i, j, iteration, allocation_status
    INTEGER(int32) :: increment, expected
    REAL(real32) :: real_expected

    CALL check(n_objects > 0, "n_objects must be positive")
    CALL check(max_array_size > 0, "max_array_size must be positive")
    CALL check(n_iterations >= 0, "n_iterations must be nonnegative")

    WRITE(*, '(A, I0)') "Objects: ", n_objects
    WRITE(*, '(A, I0)') "Maximum inner array size: ", max_array_size
    WRITE(*, '(A, I0)') "Iterations: ", n_iterations

    ! Allocation and initialization of temporary objects
    ALLOCATE(temporary%objects(n_objects), STAT=allocation_status)
    CALL check(allocation_status == 0, "Temporary object allocation failed")

    DO i = 1, n_objects
        ! Number of entries and allocation
        temporary%objects(i)%n_values = 1 + MOD(i - 1, max_array_size)
        ALLOCATE(temporary%objects(i)%values(max_array_size), &
            temporary%objects(i)%real_values(max_array_size), &
            STAT=allocation_status)
        CALL check(allocation_status == 0, "Temporary values allocation failed")

        ! Initialize arrays with default values
        temporary%objects(i)%values = -1_int32
        temporary%objects(i)%real_values = -1.0_real32
        ! Filling arrays with computed values
        DO j = 1, temporary%objects(i)%n_values
            temporary%objects(i)%values(j) = INT(i, int32) + INT(j, int32)
            temporary%objects(i)%real_values(j) = &
                REAL(i, real32) + 0.5_real32 * REAL(j, real32)
        END DO
    END DO

    ALLOCATE(result%objects(n_objects), STAT=allocation_status)
    CALL check(allocation_status == 0, "Result object allocation failed")

    DO i = 1, n_objects
        result%objects(i)%n_values = temporary%objects(i)%n_values
        ALLOCATE(result%objects(i)%values(result%objects(i)%n_values), &
            result%objects(i)%real_values(result%objects(i)%n_values), &
            STAT=allocation_status)
        CALL check(allocation_status == 0, "Result values allocation failed")
        result%objects(i)%values = &
            temporary%objects(i)%values(1:result%objects(i)%n_values)
        result%objects(i)%real_values = &
            temporary%objects(i)%real_values(1:result%objects(i)%n_values)
        CALL check(SIZE(result%objects(i)%values) == &
            result%objects(i)%n_values, "Incorrect inner array size")
        CALL check(SIZE(result%objects(i)%real_values) == &
            result%objects(i)%n_values, "Incorrect real inner array size")
        DO j = 1, result%objects(i)%n_values
            expected = INT(i, int32) + INT(j, int32)
            CALL check(result%objects(i)%values(j) == expected, &
                "Incorrect copied value")
            real_expected = REAL(i, real32) + 0.5_real32 * REAL(j, real32)
            CALL check(ABS(result%objects(i)%real_values(j) - real_expected) &
                <= real_tolerance * MAX(1.0_real32, ABS(real_expected)), &
                "Incorrect copied real value")
        END DO
    END DO

    ! Deallocating the outer array also deallocates its inner arrays.
    DEALLOCATE(temporary%objects)
    CALL check(.NOT. ALLOCATED(temporary%objects), &
        "Temporary object array is still allocated")

    DO iteration = 1, n_iterations
        DO i = 1, n_objects
            result%objects(i)%values = result%objects(i)%values + &
                INT(iteration, int32)
            result%objects(i)%real_values = result%objects(i)%real_values + &
                0.25_real32 * REAL(iteration, real32)
        END DO
    END DO

    increment = INT(n_iterations, int32) * &
        (INT(n_iterations, int32) + 1_int32) / 2_int32
    DO i = 1, n_objects
        DO j = 1, result%objects(i)%n_values
            expected = INT(i, int32) + INT(j, int32) + increment
            CALL check(result%objects(i)%values(j) == expected, &
                "Incorrect value after dummy operations")
            real_expected = REAL(i, real32) + 0.5_real32 * REAL(j, real32) + &
                0.25_real32 * REAL(increment, real32)
            CALL check(ABS(result%objects(i)%real_values(j) - real_expected) &
                <= real_tolerance * MAX(1.0_real32, ABS(real_expected)), &
                "Incorrect real value after dummy operations")
        END DO
        DEALLOCATE(result%objects(i)%values, result%objects(i)%real_values)
        CALL check(.NOT. ALLOCATED(result%objects(i)%values), &
            "Result inner array is still allocated")
        CALL check(.NOT. ALLOCATED(result%objects(i)%real_values), &
            "Result real inner array is still allocated")
    END DO

    DEALLOCATE(result%objects)
    CALL check(.NOT. ALLOCATED(result%objects), &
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
