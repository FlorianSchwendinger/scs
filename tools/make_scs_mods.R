## Regenerate src/scs_mods/ from the pristine bundled SCS sources (src/scs).
##
## src/Makevars copies the files in src/scs_mods over the upstream tree before
## libscsdir.a is built; the submodule itself is never committed in modified
## form. This script is the only place the modifications are defined. Run it
## from the package root after every submodule bump:
##
##     Rscript tools/make_scs_mods.R
##
## Every edit names the exact upstream text it expects and how many times. If
## upstream changed that text the script stops with a DRIFT message instead of
## writing a stale copy. What is changed and why is listed in
## src/scs_mods/README.md; keep the two in step.

scs_root <- "src/scs"
mods_dir <- "src/scs_mods"
if (!dir.exists(scs_root) || !file.exists("DESCRIPTION")) {
  stop("run from the package root; '", scs_root, "' not found in ", getwd())
}
dirty <- suppressWarnings(system2("git", c("-C", scs_root, "status", "--short"),
                                  stdout = TRUE, stderr = FALSE))
if (length(dirty)) {
  stop("the submodule has local modifications (an in-tree build copies scs_mods ",
       "over it); restore it first:\n  git -C src/scs checkout -- . && ",
       "git -C src/scs clean -fdq\n", paste(dirty, collapse = "\n"))
}

count_fixed <- function(text, pattern) {
  lengths(regmatches(text, gregexpr(pattern, text, fixed = TRUE)))
}

## Replace the fixed string `from` by `to` in `text`, asserting that `from`
## occurs exactly `expect` times.
edit_fixed <- function(text, from, to, expect, label, file) {
  n <- count_fixed(text, from)
  if (n != expect) {
    stop("DRIFT [", label, "]: expected ", expect, " occurrence(s) of\n  ", from,
         "\nin ", file, " but found ", n,
         ". Upstream changed; review the modification before regenerating.")
  }
  cat(sprintf("%-4s %-12s %d site(s)\n", label, file, expect))
  gsub(from, to, text, fixed = TRUE)
}

read_upstream <- function(file) {
  path <- file.path(scs_root, file)
  if (!file.exists(path)) stop("DRIFT: missing ", path)
  paste(readLines(path, warn = FALSE), collapse = "\n")
}
write_mod <- function(text, file) {
  dir.create(mods_dir, showWarnings = FALSE)
  writeLines(text, file.path(mods_dir, basename(file)))
}

## 1. scs.mk: build flags ----------------------------------------------------
mk <- read_upstream("scs.mk")
mk <- edit_fixed(
  mk,
  from = "OPT ?= -O3 -march=native -fno-math-errno",
  to = paste("# R package: no optimization flags of its own, R's CFLAGS govern",
             "# (-march=native is not portable).",
             "OPT ?=", sep = "\n"),
  expect = 1L, label = "M1a", file = "scs.mk"
)
mk <- edit_fixed(
  mk,
  from = paste("override CFLAGS += -g -Wall -Wwrite-strings -pedantic",
               "-funroll-loops -Wstrict-prototypes $(INCLUDE) $(OPT)",
               "-Werror=incompatible-pointer-types"),
  to = "override CFLAGS += -g -Wall -pedantic -funroll-loops $(INCLUDE) $(OPT)",
  expect = 1L, label = "M1b", file = "scs.mk"
)
## linsys/eigcg.c serves only the indirect (CG) solvers but is part of
## libscsdir.a, and calls dsyev and dgemm without the hidden lengths (below). A
## linker that takes in the whole archive, as webR's does, then stops on dgemm.
## Compiled without LAPACK, the file has no such calls.
mk <- edit_fixed(
  mk,
  from = "override CFLAGS += $(CUSTOM_FLAGS)",
  to = paste("override CFLAGS += $(CUSTOM_FLAGS)",
             "# R package: used by the indirect solvers only, see scs_mods/README.md",
             "$(LINSYS)/eigcg.o: override CFLAGS += -UUSE_LAPACK", sep = "\n"),
  expect = 1L, label = "M1c", file = "scs.mk"
)
write_mod(mk, "scs.mk")

## Fortran hidden character-length arguments: the macros --------------------
## A Fortran routine with CHARACTER arguments takes one hidden length argument
## per character argument after its regular ones; "Writing R Extensions"
## (section 6.6.1) requires C callers to pass them (FCONE). Upstream omits
## them. Omitting them is undefined behavior: the callee reads, and with
## sibling calls may write, stack slots the caller never set up. This is the
## suspected cause of the segfault on CRAN's r-oldrel-macos-arm64, and on webR
## it is a link error ("function signature mismatch"), since R's BLAS/LAPACK
## there are built with the hidden lengths and wasm-ld checks signatures.
fclen_macros <- paste(
  '/* R package: Fortran hidden character-length arguments ("Writing R',
  ' * Extensions", 6.6.1). Each LAPACK/BLAS routine below that takes CHARACTER',
  ' * arguments gets one FC_LEN_T length per character argument, after its',
  ' * regular arguments. Rconfig.h defines FC_LEN_T. */',
  '#include <stddef.h>',
  '#ifdef R_LANG',
  '#include <Rconfig.h>',
  '#endif',
  '#ifdef FC_LEN_T',
  '#define SCS_FCLEN , FC_LEN_T',
  '#define SCS_FCONE , (FC_LEN_T)1',
  '#else',
  '#define SCS_FCLEN',
  '#define SCS_FCONE',
  '#endif',
  sep = "\n")

## Guard: every prototype and call of `routines` in `text` must pass lengths.
check_fclen <- function(text, routines, label, file) {
  n_calls <- sum(vapply(routines, function(fn) count_fixed(text, fn), integer(1)))
  n_done <- count_fixed(text, "SCS_FCLEN);") + count_fixed(text, "SCS_FCONE);")
  if (n_calls != n_done) {
    stop("DRIFT [", label, "]: ", n_calls, " prototypes/calls of ",
         paste(routines, collapse = " "), " in ", file, " but ", n_done,
         " pass hidden lengths")
  }
}

## 2. cones.c: hidden character lengths --------------------------------------
## The routines with CHARACTER arguments are dsyevd, dsyev, zheevd, zheev,
## dsyrk and zherk. dgesvd is used by the spectral cones only, which are not
## built (USE_SPECTRAL_CONES = 0), and is left alone.
cones <- read_upstream("src/cones.c")
cones <- edit_fixed(
  cones,
  from = '#include "scs_blas.h" /* contains BLAS(X) macros and type info */',
  to = paste('#include "scs_blas.h" /* contains BLAS(X) macros and type info */',
             '', fclen_macros, sep = "\n"),
  expect = 1L, label = "M2a", file = "cones.c"
)
## prototypes
cones <- edit_fixed(                                 # dsyevd: jobz, uplo
  cones,
  from = '                 blas_int *iwork, blas_int *liwork, blas_int *info);',
  to = paste(
    '                 blas_int *iwork, blas_int *liwork,',
    '                 blas_int *info SCS_FCLEN SCS_FCLEN);',
    sep = "\n"),
  expect = 1L, label = "M2b", file = "cones.c"
)
cones <- edit_fixed(                                 # zheevd: jobz, uplo
  cones,
  from = '                  blas_int *liwork, blas_int *info);',
  to = '                  blas_int *liwork, blas_int *info SCS_FCLEN SCS_FCLEN);',
  expect = 1L, label = "M2c", file = "cones.c"
)
cones <- edit_fixed(                                 # dsyrk: uplo, trans
  cones,
  from = paste(
    '                const blas_int *lda, const scs_float *beta, scs_float *c,',
    '                const blas_int *ldc);',
    sep = "\n"),
  to = paste(
    '                const blas_int *lda, const scs_float *beta, scs_float *c,',
    '                const blas_int *ldc SCS_FCLEN SCS_FCLEN);',
    sep = "\n"),
  expect = 1L, label = "M2d", file = "cones.c"
)
cones <- edit_fixed(                                 # zherk: uplo, trans
  cones,
  from = paste(
    '                 const scs_float *beta, SCS_BLAS_COMPLEX_TYPE *c,',
    '                 const blas_int *ldc);',
    sep = "\n"),
  to = paste(
    '                 const scs_float *beta, SCS_BLAS_COMPLEX_TYPE *c,',
    '                 const blas_int *ldc SCS_FCLEN SCS_FCLEN);',
    sep = "\n"),
  expect = 1L, label = "M2e", file = "cones.c"
)
cones <- edit_fixed(                                 # dsyev: jobz, uplo
  cones,
  from = paste(
    '                blas_int *lda, scs_float *w, scs_float *work, blas_int *lwork,',
    '                blas_int *info);',
    sep = "\n"),
  to = paste(
    '                blas_int *lda, scs_float *w, scs_float *work, blas_int *lwork,',
    '                blas_int *info SCS_FCLEN SCS_FCLEN);',
    sep = "\n"),
  expect = 1L, label = "M2f", file = "cones.c"
)
cones <- edit_fixed(                                 # zheev: jobz, uplo
  cones,
  from = paste(
    '                 SCS_BLAS_COMPLEX_TYPE *work, blas_int *lwork, scs_float *rwork,',
    '                 blas_int *info);',
    sep = "\n"),
  to = paste(
    '                 SCS_BLAS_COMPLEX_TYPE *work, blas_int *lwork, scs_float *rwork,',
    '                 blas_int *info SCS_FCLEN SCS_FCLEN);',
    sep = "\n"),
  expect = 1L, label = "M2g", file = "cones.c"
)
## calls
cones <- edit_fixed(                                 # zheevd, dsyevd workspace queries
  cones,
  from = '&liwork_opt, &neg_one, &info);',
  to = '&liwork_opt, &neg_one, &info SCS_FCONE SCS_FCONE);',
  expect = 2L, label = "M2h", file = "cones.c"
)
cones <- edit_fixed(                                 # dsyev workspace query (spectral cones)
  cones,
  from = paste(
    '    BLAS(syev)("V", "L", &n_spec, w->Xs, &n_spec, w->e, &wkopt, &neg_one,',
    '               &info);',
    sep = "\n"),
  to = paste(
    '    BLAS(syev)("V", "L", &n_spec, w->Xs, &n_spec, w->e, &wkopt, &neg_one,',
    '               &info SCS_FCONE SCS_FCONE);',
    sep = "\n"),
  expect = 1L, label = "M2i", file = "cones.c"
)
cones <- edit_fixed(                                 # dsyevd, zheevd
  cones,
  from = '&liwork, &info);',
  to = '&liwork, &info SCS_FCONE SCS_FCONE);',
  expect = 2L, label = "M2j", file = "cones.c"
)
cones <- edit_fixed(                                 # dsyev, the fallback of dsyevd
  cones,
  from = 'w->e, w->work, &lwork, &info);',
  to = 'w->e, w->work, &lwork, &info\n               SCS_FCONE SCS_FCONE);',
  expect = 1L, label = "M2k", file = "cones.c"
)
cones <- edit_fixed(                                 # zheev, the fallback of zheevd
  cones,
  from = 'SCS_BLAS_COMPLEX_CAST(w->cwork), &lcwork, w->work, &info);',
  to = 'SCS_BLAS_COMPLEX_CAST(w->cwork), &lcwork, w->work, &info\n                SCS_FCONE SCS_FCONE);',
  expect = 1L, label = "M2l", file = "cones.c"
)
cones <- edit_fixed(                                 # dsyrk
  cones,
  from = '             &nb, &zero, w->work, &nb);',
  to = '             &nb, &zero, w->work, &nb SCS_FCONE SCS_FCONE);',
  expect = 1L, label = "M2m", file = "cones.c"
)
cones <- edit_fixed(                                 # zherk
  cones,
  from = '              SCS_BLAS_COMPLEX_CAST(w->cwork), &nb);',
  to = '              SCS_BLAS_COMPLEX_CAST(w->cwork), &nb SCS_FCONE SCS_FCONE);',
  expect = 1L, label = "M2n", file = "cones.c"
)
check_fclen(cones, c("BLAS(syevd)(", "BLASC(heevd)(", "BLAS(syev)(", "BLASC(heev)(",
                     "BLAS(syrk)(", "BLASC(herk)("), "M2", "cones.c")
write_mod(cones, "src/cones.c")

## 3. aa.c: hidden character lengths -----------------------------------------
## Anderson acceleration calls LAPACK/BLAS on every accelerated solve when
## USE_LAPACK is defined. The routines with CHARACTER arguments are dgemv,
## dgetrs, dtrsv, dtrmv and dormqr; the others aa.c uses (dnrm2, daxpy, dscal,
## dgesv, dgeqp3) have none.
aa <- read_upstream("src/aa.c")
aa <- edit_fixed(
  aa,
  from = '#include "scs_blas.h"',
  to = paste('#include "scs_blas.h"', '', fclen_macros, sep = "\n"),
  expect = 1L, label = "M3a", file = "aa.c"
)
## prototypes
aa <- edit_fixed(                                    # dgemv: trans
  aa,
  from = paste(
    '                const aa_float *x, const blas_int *incx, const aa_float *beta,',
    '                aa_float *y, const blas_int *incy);',
    sep = "\n"),
  to = paste(
    '                const aa_float *x, const blas_int *incx, const aa_float *beta,',
    '                aa_float *y, const blas_int *incy SCS_FCLEN);',
    sep = "\n"),
  expect = 1L, label = "M3b", file = "aa.c"
)
aa <- edit_fixed(                                    # dgetrs: trans
  aa,
  from = '                 aa_float *b, const blas_int *ldb, blas_int *info);',
  to = '                 aa_float *b, const blas_int *ldb, blas_int *info SCS_FCLEN);',
  expect = 1L, label = "M3c", file = "aa.c"
)
aa <- edit_fixed(                                    # dtrsv, dtrmv: uplo, trans, diag
  aa,
  from = paste(
    '                const blas_int *n, const aa_float *a, const blas_int *lda,',
    '                aa_float *x, const blas_int *incx);',
    sep = "\n"),
  to = paste(
    '                const blas_int *n, const aa_float *a, const blas_int *lda,',
    '                aa_float *x, const blas_int *incx SCS_FCLEN SCS_FCLEN',
    '                SCS_FCLEN);',
    sep = "\n"),
  expect = 2L, label = "M3d", file = "aa.c"
)
aa <- edit_fixed(                                    # dormqr: side, trans
  aa,
  from = paste(
    '                 const blas_int *ldc, aa_float *work, const blas_int *lwork,',
    '                 blas_int *info);',
    sep = "\n"),
  to = paste(
    '                 const blas_int *ldc, aa_float *work, const blas_int *lwork,',
    '                 blas_int *info SCS_FCLEN SCS_FCLEN);',
    sep = "\n"),
  expect = 1L, label = "M3e", file = "aa.c"
)
## calls
aa <- edit_fixed(                                    # dgemv in relax()
  aa,
  from = '   a->x_work, &one);',
  to = '   a->x_work, &one SCS_FCONE);',
  expect = 1L, label = "M3f", file = "aa.c"
)
aa <- edit_fixed(                                    # dgemv, refinement residual
  aa,
  from = '             a->gamma_red, &one, &onef, a->ir_res, &one);',
  to = '             a->gamma_red, &one, &onef, a->ir_res, &one SCS_FCONE);',
  expect = 1L, label = "M3g", file = "aa.c"
)
aa <- edit_fixed(                                    # dgemv, f -= D gamma
  aa,
  from = paste(
    '  ("NoTrans", &bdim, &blen, &neg_onef, a->D, &bdim, gamma, &one, &onef, f,',
    '   &one);',
    sep = "\n"),
  to = paste(
    '  ("NoTrans", &bdim, &blen, &neg_onef, a->D, &bdim, gamma, &one, &onef, f,',
    '   &one SCS_FCONE);',
    sep = "\n"),
  expect = 1L, label = "M3h", file = "aa.c"
)
aa <- edit_fixed(                                    # dgetrs, refinement solve
  aa,
  from = '             &brank, &info);',
  to = '             &brank, &info SCS_FCONE);',
  expect = 1L, label = "M3i", file = "aa.c"
)
aa <- edit_fixed(                                    # dtrsv, R u = c_top
  aa,
  from = '                 &aug_rows, a->gamma_red, &one);',
  to = '                 &aug_rows, a->gamma_red, &one SCS_FCONE SCS_FCONE SCS_FCONE);',
  expect = 1L, label = "M3j", file = "aa.c"
)
aa <- edit_fixed(                                    # dtrmv + dtrsv, refinement
  aa,
  from = '                     &aug_rows, a->ir_res, &one);',
  to = '                     &aug_rows, a->ir_res, &one SCS_FCONE SCS_FCONE SCS_FCONE);',
  expect = 2L, label = "M3k", file = "aa.c"
)
aa <- edit_fixed(                                    # dormqr, Q' c_aug
  aa,
  from = '     a->c_aug, &aug_rows, a->qr_work, &a->qr_lwork, &info);',
  to = '     a->c_aug, &aug_rows, a->qr_work, &a->qr_lwork, &info SCS_FCONE SCS_FCONE);',
  expect = 1L, label = "M3l", file = "aa.c"
)
aa <- edit_fixed(                                    # dormqr, Q' B_aug
  aa,
  from = '       a->tau, a->B_aug, &aug_rows, a->qr_work, &a->qr_lwork, &info);',
  to = paste(
    '       a->tau, a->B_aug, &aug_rows, a->qr_work, &a->qr_lwork, &info',
    '       SCS_FCONE SCS_FCONE);',
    sep = "\n"),
  expect = 1L, label = "M3m", file = "aa.c"
)
aa <- edit_fixed(                                    # dormqr workspace queries
  aa,
  from = '         a->c_aug, &b_aug, &q_ormqr_c, &b_neg_one, &info_q);',
  to = '         a->c_aug, &b_aug, &q_ormqr_c, &b_neg_one, &info_q SCS_FCONE SCS_FCONE);',
  expect = 1L, label = "M3n", file = "aa.c"
)
aa <- edit_fixed(
  aa,
  from = '         a->B_aug, &b_aug, &q_ormqr_b, &b_neg_one, &info_q);',
  to = '         a->B_aug, &b_aug, &q_ormqr_b, &b_neg_one, &info_q SCS_FCONE SCS_FCONE);',
  expect = 1L, label = "M3o", file = "aa.c"
)
check_fclen(aa, c("BLAS(gemv)", "BLAS(getrs)", "BLAS(trsv)", "BLAS(trmv)", "BLAS(ormqr)"),
            "M3", "aa.c")
write_mod(aa, "src/aa.c")

## Guard: nothing the package runs uses linsys/eigcg.c -------------------------
## It is compiled without LAPACK (M1c), which switches it off. If the core or
## the direct solver starts to use it, drop M1c and give its calls of dsyev and
## dgemm the hidden lengths instead.
uses_eigcg <- function(path) any(grepl("SCS(eigcg_", readLines(path, warn = FALSE), fixed = TRUE))
direct <- c(Sys.glob(file.path(scs_root, "src", "*.c")),
            Sys.glob(file.path(scs_root, "linsys", "cpu", "direct", "*.[ch]")),
            file.path(scs_root, "linsys", c("scs_matrix.c", "csparse.c")))
if (any(hits <- vapply(direct, uses_eigcg, NA))) {
  stop("DRIFT [guard]: linsys/eigcg.c is now used by ", paste(direct[hits], collapse = ", "))
}

## Guard: no bare printf in any file the static archive compiles -------------
## (output must go through scs_printf, which is Rprintf under R_LANG)
compiled <- c(
  Sys.glob(file.path(scs_root, "src", "*.c")),
  Sys.glob(file.path(scs_root, "include", "*.h")),
  Sys.glob(file.path(scs_root, "linsys", "*.c")),
  Sys.glob(file.path(scs_root, "linsys", "*.h")),
  Sys.glob(file.path(scs_root, "linsys", "cpu", "direct", "*.[ch]")),
  Sys.glob(file.path(scs_root, "linsys", "external", "amd", "*.[ch]")),
  Sys.glob(file.path(scs_root, "linsys", "external", "qdldl", "*.[ch]"))
)
if (length(compiled) < 30L) {
  stop("DRIFT [guard]: only ", length(compiled), " compiled source files under ", scs_root)
}
bare_printf <- function(path) {
  lines <- readLines(path, warn = FALSE)
  hits <- grepl("(^|[^A-Za-z_])printf\\(", lines) & !grepl("scs_printf", lines)
  if (any(hits)) paste0(path, ":", which(hits)) else character()
}
hits <- unlist(lapply(compiled, bare_printf), use.names = FALSE)
if (length(hits)) {
  stop("DRIFT [guard]: bare printf( in compiled sources:\n  ", paste(hits, collapse = "\n  "))
}
cat(sprintf("%-4s bare printf guard clean (%d files)\n", "G", length(compiled)))

## Show the result as a diff against upstream (review aid; not stored) -------
for (f in c("scs.mk", "src/cones.c", "src/aa.c")) {
  d <- suppressWarnings(system2("diff", c("-u", file.path(scs_root, f),
                                          file.path(mods_dir, basename(f))),
                                stdout = TRUE, stderr = FALSE))
  cat(sprintf("-- %s: %d added, %d removed lines vs upstream\n", basename(f),
              sum(startsWith(d, "+")) - 1L, sum(startsWith(d, "-")) - 1L))
}
cat("make_scs_mods.R: src/scs_mods regenerated\n")
