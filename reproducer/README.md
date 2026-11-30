# Allocatable object-array reproducer

This standalone, synthetic Fortran program has no solver code or dependencies
on MPI, HDF5, or CMake. It demonstrates an allocatable array of derived-type
objects, each inheriting an allocatable integer array and an allocatable
single-precision (`real32`) real array.

Build and run with GNU Fortran:

```sh
make check
```

To select a versioned compiler:

```sh
make check FC=gfortran-13
```

The three parameters at the top of [reproducer.f90](reproducer.f90) control
the object count, maximum inner array size, and operation loop count.
Each temporary object gets maximum-size integer and real buffers. Their used
length cycles from 1 through the maximum size, and the result gets exactly
sized buffers. The program checks copied values, adds each iteration number
to every integer result and one quarter of it to every real result, and checks
against the independently calculated expected values. Real-value checks use
the relative tolerance defined near the size parameters, with an absolute
tolerance floor for values smaller than one.

Both implicit nested deallocation (when freeing the temporary object array)
and explicit inner-array deallocation are exercised. Success prints `PASS`;
allocation or correctness failures terminate with a nonzero exit status.
The default compiler flags enable runtime checks.

Clean the executable with:

```sh
make clean
```

Only this folder is needed to compile or share the reproducer.
