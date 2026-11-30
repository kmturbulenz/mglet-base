# C object-array reproducer

This standalone C11 translation of the Fortran reproducer uses only synthetic
data and the C standard library. It has no solver, MPI, HDF5, or CMake
dependencies.

Build and run:

```sh
make check
```

The parameters at the top of [reproducer.c](reproducer.c) control the object
count, maximum inner array size, and operation loop count. Each object embeds
a `buffer_t` containing dynamically allocated `int32_t` and single-precision
`float` arrays. Composition replaces Fortran's type extension.

Temporary arrays have the maximum size; result arrays are allocated to exactly
the used length. Initialization, copying, arithmetic, and expected-value checks
match the Fortran example, accounting for C's zero-based indexing. Floating
point checks use a tolerance based on `FLT_EPSILON`.

C has no intrinsic array-size query or automatic nested deallocation, so the
allocation lengths are explicit and the temporary collection cleanup frees
each inner array before freeing the outer array. The result arrays are freed
explicitly as well. Freed pointers are set to `NULL`. Failures print `FAIL` and
exit with a nonzero status; success prints `PASS`.

For runtime bounds, undefined-behavior, and leak checks with GCC:

```sh
make clean
make check CC=gcc \
    CFLAGS='-std=c11 -Wall -Wextra -Wpedantic -Werror -O0 -g -fsanitize=address,undefined -fno-omit-frame-pointer'
```

Clean the executable with `make clean`. Only this folder is needed to compile
or share the C reproducer.
