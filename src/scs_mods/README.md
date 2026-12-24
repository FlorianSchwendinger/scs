## Summary of modifications

These modifications are against [scs 3.4.0](https://github.com/cvxgrp/scs/tree/3.4.0)
(commit `14a55d06`), the tag `src/scs` points to. `src/Makevars` and
`src/Makevars.win` copy the files in this directory over the upstream tree
before `libscsdir.a` is built; the submodule itself is never committed in
modified form. `tools/make_scs_mods.R` regenerates these files from the pristine
submodule and stops if upstream changed the text it edits, so run it after
every submodule bump.

1. `scs.mk`: the `OPT` default (`-O3 -march=native -fno-math-errno`) is
   emptied so that R's own `CFLAGS` govern (`-march=native` is not portable),
   and `-Wwrite-strings`, `-Wstrict-prototypes` and
   `-Werror=incompatible-pointer-types` are removed from the `CFLAGS` line
   (compiler specific; CRAN does not allow `-Werror`). `linsys/eigcg.c`, which
   only the indirect solvers use, is compiled with `-UUSE_LAPACK`: it calls
   `dsyev` and `dgemm` without the hidden lengths of 2, and webR's linker,
   which takes in all of `libscsdir.a`, stops on that.
   `tools/make_scs_mods.R` stops if the core or the direct solver starts to
   use the file.

2. `cones.c`: the calls to the LAPACK/BLAS routines with character
   arguments (`dsyevd`, `dsyev`, `zheevd`, `zheev`, `dsyrk`, `zherk`) and
   their prototypes gain the hidden Fortran character-length arguments
   (`FCONE` in "Writing R Extensions", 6.6.1), one `FC_LEN_T` per character
   argument, via the macros `SCS_FCLEN` / `SCS_FCONE` (`FC_LEN_T` comes from
   `Rconfig.h`). Upstream omits them, which is undefined behavior and the
   suspected cause of the segfault in `test_problems.R` on CRAN's
   r-oldrel-macos-arm64. On webR, where R's BLAS/LAPACK take the hidden
   lengths and the linker checks function signatures, the package does not
   link without them. `dgesvd` is called by the spectral cones only, which
   are not built (`USE_SPECTRAL_CONES = 0`), and is left alone.

3. `aa.c`: the same change as 2 for Anderson acceleration, which calls
   LAPACK/BLAS on every accelerated solve (`dgemv`, `dgetrs`, `dtrsv`,
   `dtrmv`, `dormqr`).

Up to SCS 3.3.2 two more modifications were needed (`sprintf` to `snprintf`,
and `zheevr`, which R's LAPACK lacks, to `zheev`). SCS 3.4.0 has made both.
