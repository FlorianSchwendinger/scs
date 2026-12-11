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
write_mod(mk, "scs.mk")

## 2. cones.c: sprintf -> snprintf ------------------------------------------
## 12 sites in format_cone_header(): 8 compiled always, 4 under
## USE_SPECTRAL_CONES (changed too; harmless). `line` is `char line[128]`.
cones <- read_upstream("src/cones.c")
cones <- edit_fixed(
  cones,
  from = "sprintf(line, ",
  to = "snprintf(line, sizeof(line), ",
  expect = 12L, label = "M2", file = "cones.c"
)

## 3. cones.c: complex PSD cone, zheevr -> zheev -----------------------------
## R's LAPACK has no zheevr. Three sites, each matched exactly.
cones <- edit_fixed(
  cones,
  from = paste(
    'void BLASC(heevr)(const char *jobz, const char *range, const char *uplo,',
    '                  blas_int *n, SCS_BLAS_COMPLEX_TYPE *a, blas_int *lda,',
    '                  scs_float *vl, scs_float *vu, blas_int *il, blas_int *iu,',
    '                  scs_float *abstol, blas_int *m, scs_float *w,',
    '                  SCS_BLAS_COMPLEX_TYPE *z, blas_int *ldz, blas_int *isuppz,',
    '                  SCS_BLAS_COMPLEX_TYPE *cwork, blas_int *lcwork,',
    '                  scs_float *rwork, blas_int *lrwork, blas_int *iwork,',
    '                  blas_int *liwork, blas_int *info);',
    sep = "\n"),
  to = paste(
    '/* R package: zheev instead of zheevr (R\'s LAPACK has no zheevr) */',
    'void BLASC(heev)(const char *jobz, const char *uplo, blas_int *n,',
    '                 SCS_BLAS_COMPLEX_TYPE *a, blas_int *lda, scs_float *w,',
    '                 SCS_BLAS_COMPLEX_TYPE *work, blas_int *lwork,',
    '                 scs_float *rwork, blas_int *info);',
    sep = "\n"),
  expect = 1L, label = "M3a", file = "cones.c"
)
cones <- edit_fixed(
  cones,
  from = paste(
    '    BLASC(heevr)("V", "A", "L", &n_max_csd, SCS_BLAS_COMPLEX_CAST(w0->cXs),',
    '                 &n_max_csd, &d_f, &d_f, &d_i, &d_i, &abstol, &m, w0->e,',
    '                 SCS_BLAS_COMPLEX_CAST(w0->cZ), &n_max_csd, w0->isuppz,',
    '                 SCS_BLAS_COMPLEX_CAST(&lcwork_opt), &neg_one, &lrwork_opt,',
    '                 &neg_one, &liwork_opt_c, &neg_one, &info);',
    sep = "\n"),
  to = paste(
    '    /* R package: zheev workspace query; rwork is not touched by a query */',
    '    BLASC(heev)("V", "L", &n_max_csd, SCS_BLAS_COMPLEX_CAST(w0->cXs),',
    '                &n_max_csd, w0->e, SCS_BLAS_COMPLEX_CAST(&lcwork_opt),',
    '                &neg_one, &lrwork_opt, &info);',
    '    /* zheev needs rwork of length max(1, 3n - 2); it lives in w0->work */',
    '    lrwork_opt = (scs_float)MAX(1, 3 * n_max_csd - 2);',
    sep = "\n"),
  expect = 1L, label = "M3b", file = "cones.c"
)
cones <- edit_fixed(
  cones,
  from = paste(
    '  BLASC(heevr)("V", "A", "L", &nb, SCS_BLAS_COMPLEX_CAST(w->cXs), &nb, &d_f,',
    '               &d_f, &d_i, &d_i, &abstol, &m, w->e,',
    '               SCS_BLAS_COMPLEX_CAST(w->cZ), &nb, w->isuppz,',
    '               SCS_BLAS_COMPLEX_CAST(w->cwork), &w->lcwork, w->work, &w->lwork,',
    '               w->iwork, &w->liwork, &info);',
    sep = "\n"),
  to = paste(
    '  /* R package: zheev (R\'s LAPACK has no zheevr). The eigenvectors come',
    '   * back in cXs; copy them to cZ where the reconstruction expects them. */',
    '  (void)d_f; (void)d_i; (void)abstol; (void)m;',
    '  BLASC(heev)("V", "L", &nb, SCS_BLAS_COMPLEX_CAST(w->cXs), &nb, w->e,',
    '              SCS_BLAS_COMPLEX_CAST(w->cwork), &w->lcwork, w->work, &info);',
    '  if (info == 0)',
    '    memcpy(w->cZ, w->cXs, (size_t)n * (size_t)n * sizeof(scs_complex_float));',
    sep = "\n"),
  expect = 1L, label = "M3c", file = "cones.c"
)

## 4. cones.c: Fortran hidden character-length arguments ---------------------
## A Fortran routine with CHARACTER arguments takes one hidden length argument
## per character argument after its regular ones; "Writing R Extensions"
## (section 6.6.1) requires C callers to pass them (FCONE). Upstream omits
## them. Omitting them is undefined behaviour: the callee reads, and with
## sibling calls may write, stack slots the caller never set up. This is the
## suspected cause of the segfault on CRAN's r-oldrel-macos-arm64 (where the
## 9th and later arguments of these routines are passed on the stack).
## Applies to the routines compiled into the package (dsyevr, zheev, dsyrk,
## zherk); the spectral cone routines (dsyev, dgesvd) are not built
## (USE_SPECTRAL_CONES = 0) and are left alone. Runs after M3, so the zheev
## text is the one M3 wrote.
cones <- edit_fixed(
  cones,
  from = '#include "scs_blas.h" /* contains BLAS(X) macros and type info */',
  to = paste(
    '#include "scs_blas.h" /* contains BLAS(X) macros and type info */',
    '',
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
    sep = "\n"),
  expect = 1L, label = "M4a", file = "cones.c"
)
## prototypes
cones <- edit_fixed(
  cones,
  from = paste(
    '                 blas_int *isuppz, scs_float *work, blas_int *lwork,',
    '                 blas_int *iwork, blas_int *liwork, blas_int *info);',
    sep = "\n"),
  to = paste(
    '                 blas_int *isuppz, scs_float *work, blas_int *lwork,',
    '                 blas_int *iwork, blas_int *liwork, blas_int *info',
    '                 SCS_FCLEN SCS_FCLEN SCS_FCLEN);',
    sep = "\n"),
  expect = 1L, label = "M4b", file = "cones.c"
)
cones <- edit_fixed(
  cones,
  from = paste(
    '                 SCS_BLAS_COMPLEX_TYPE *work, blas_int *lwork,',
    '                 scs_float *rwork, blas_int *info);',
    sep = "\n"),
  to = paste(
    '                 SCS_BLAS_COMPLEX_TYPE *work, blas_int *lwork,',
    '                 scs_float *rwork, blas_int *info SCS_FCLEN SCS_FCLEN);',
    sep = "\n"),
  expect = 1L, label = "M4c", file = "cones.c"
)
cones <- edit_fixed(
  cones,
  from = paste(
    '                const blas_int *lda, const scs_float *beta, scs_float *c,',
    '                const blas_int *ldc);',
    sep = "\n"),
  to = paste(
    '                const blas_int *lda, const scs_float *beta, scs_float *c,',
    '                const blas_int *ldc SCS_FCLEN SCS_FCLEN);',
    sep = "\n"),
  expect = 1L, label = "M4d", file = "cones.c"
)
cones <- edit_fixed(
  cones,
  from = paste(
    '                 const scs_float *beta, SCS_BLAS_COMPLEX_TYPE *c,',
    '                 const blas_int *ldc);',
    sep = "\n"),
  to = paste(
    '                 const scs_float *beta, SCS_BLAS_COMPLEX_TYPE *c,',
    '                 const blas_int *ldc SCS_FCLEN SCS_FCLEN);',
    sep = "\n"),
  expect = 1L, label = "M4e", file = "cones.c"
)
## calls
cones <- edit_fixed(
  cones,
  from = '                &wkopt, &neg_one, &iwkopt, &neg_one, &info);',
  to = '                &wkopt, &neg_one, &iwkopt, &neg_one, &info SCS_FCONE SCS_FCONE\n                SCS_FCONE);',
  expect = 1L, label = "M4f", file = "cones.c"
)
cones <- edit_fixed(
  cones,
  from = '              &w->liwork, &info);',
  to = '              &w->liwork, &info SCS_FCONE SCS_FCONE SCS_FCONE);',
  expect = 1L, label = "M4g", file = "cones.c"
)
cones <- edit_fixed(
  cones,
  from = '                &neg_one, &lrwork_opt, &info);',
  to = '                &neg_one, &lrwork_opt, &info SCS_FCONE SCS_FCONE);',
  expect = 1L, label = "M4h", file = "cones.c"
)
cones <- edit_fixed(
  cones,
  from = '              SCS_BLAS_COMPLEX_CAST(w->cwork), &w->lcwork, w->work, &info);',
  to = paste(
    '              SCS_BLAS_COMPLEX_CAST(w->cwork), &w->lcwork, w->work, &info',
    '              SCS_FCONE SCS_FCONE);',
    sep = "\n"),
  expect = 1L, label = "M4i", file = "cones.c"
)
cones <- edit_fixed(
  cones,
  from = '             &zero, w->Xs, &nb);',
  to = '             &zero, w->Xs, &nb SCS_FCONE SCS_FCONE);',
  expect = 1L, label = "M4j", file = "cones.c"
)
cones <- edit_fixed(
  cones,
  from = '              SCS_BLAS_COMPLEX_CAST(w->cXs), &nb);',
  to = '              SCS_BLAS_COMPLEX_CAST(w->cXs), &nb SCS_FCONE SCS_FCONE);',
  expect = 1L, label = "M4k", file = "cones.c"
)
## Guard: every call in cones.c to a routine with character arguments that
## the package compiles must now pass the lengths, in its prototype and at
## every call site.
n_calls <- sum(vapply(c("BLAS(syevr)(", "BLASC(heev)(", "BLAS(syrk)(", "BLASC(herk)("),
                      function(fn) count_fixed(cones, fn), integer(1)))
n_done <- count_fixed(cones, "SCS_FCLEN);") + count_fixed(cones, "SCS_FCONE);")
if (n_calls != n_done) {
  stop("DRIFT [M4]: ", n_calls, " prototypes/calls of dsyevr/zheev/dsyrk/zherk ",
       "in cones.c but ", n_done, " pass hidden lengths")
}
write_mod(cones, "src/cones.c")

## 5. aa.c: Fortran hidden character-length arguments ------------------------
## The same omission as in 4, in Anderson acceleration (aa.c), which calls
## LAPACK/BLAS on every accelerated solve when USE_LAPACK is defined. The
## routines with CHARACTER arguments are dgemv, dgetrs, dtrsv, dtrmv and
## dormqr; the others aa.c uses (dnrm2, daxpy, dscal, dgesv, dgeqp3) have
## none. On webR these five are link errors ("function signature mismatch"),
## since R's BLAS/LAPACK there are built with the hidden lengths and wasm-ld
## checks signatures.
aa <- read_upstream("src/aa.c")
aa <- edit_fixed(
  aa,
  from = '#include "scs_blas.h"',
  to = paste(
    '#include "scs_blas.h"',
    '',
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
    sep = "\n"),
  expect = 1L, label = "M5a", file = "aa.c"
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
  expect = 1L, label = "M5b", file = "aa.c"
)
aa <- edit_fixed(                                    # dgetrs: trans
  aa,
  from = '                 aa_float *b, const blas_int *ldb, blas_int *info);',
  to = '                 aa_float *b, const blas_int *ldb, blas_int *info SCS_FCLEN);',
  expect = 1L, label = "M5c", file = "aa.c"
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
  expect = 2L, label = "M5d", file = "aa.c"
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
  expect = 1L, label = "M5e", file = "aa.c"
)
## calls
aa <- edit_fixed(                                    # dgemv in relax()
  aa,
  from = '   a->x_work, &one);',
  to = '   a->x_work, &one SCS_FCONE);',
  expect = 1L, label = "M5f", file = "aa.c"
)
aa <- edit_fixed(                                    # dgemv, refinement residual
  aa,
  from = '             a->gamma_red, &one, &onef, a->ir_res, &one);',
  to = '             a->gamma_red, &one, &onef, a->ir_res, &one SCS_FCONE);',
  expect = 1L, label = "M5g", file = "aa.c"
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
  expect = 1L, label = "M5h", file = "aa.c"
)
aa <- edit_fixed(                                    # dgetrs, refinement solve
  aa,
  from = '             &brank, &info);',
  to = '             &brank, &info SCS_FCONE);',
  expect = 1L, label = "M5i", file = "aa.c"
)
aa <- edit_fixed(                                    # dtrsv, R u = c_top
  aa,
  from = '                 &aug_rows, a->gamma_red, &one);',
  to = '                 &aug_rows, a->gamma_red, &one SCS_FCONE SCS_FCONE SCS_FCONE);',
  expect = 1L, label = "M5j", file = "aa.c"
)
aa <- edit_fixed(                                    # dtrmv + dtrsv, refinement
  aa,
  from = '                     &aug_rows, a->ir_res, &one);',
  to = '                     &aug_rows, a->ir_res, &one SCS_FCONE SCS_FCONE SCS_FCONE);',
  expect = 2L, label = "M5k", file = "aa.c"
)
aa <- edit_fixed(                                    # dormqr, Q' c_aug
  aa,
  from = '     a->c_aug, &aug_rows, a->qr_work, &a->qr_lwork, &info);',
  to = '     a->c_aug, &aug_rows, a->qr_work, &a->qr_lwork, &info SCS_FCONE SCS_FCONE);',
  expect = 1L, label = "M5l", file = "aa.c"
)
aa <- edit_fixed(                                    # dormqr, Q' B_aug
  aa,
  from = '       a->tau, a->B_aug, &aug_rows, a->qr_work, &a->qr_lwork, &info);',
  to = paste(
    '       a->tau, a->B_aug, &aug_rows, a->qr_work, &a->qr_lwork, &info',
    '       SCS_FCONE SCS_FCONE);',
    sep = "\n"),
  expect = 1L, label = "M5m", file = "aa.c"
)
aa <- edit_fixed(                                    # dormqr workspace queries
  aa,
  from = '         a->c_aug, &b_aug, &q_ormqr_c, &b_neg_one, &info_q);',
  to = '         a->c_aug, &b_aug, &q_ormqr_c, &b_neg_one, &info_q SCS_FCONE SCS_FCONE);',
  expect = 1L, label = "M5n", file = "aa.c"
)
aa <- edit_fixed(
  aa,
  from = '         a->B_aug, &b_aug, &q_ormqr_b, &b_neg_one, &info_q);',
  to = '         a->B_aug, &b_aug, &q_ormqr_b, &b_neg_one, &info_q SCS_FCONE SCS_FCONE);',
  expect = 1L, label = "M5o", file = "aa.c"
)
## Guard: as for cones.c, every prototype and call of these five routines
## must now pass the lengths.
n_calls <- sum(vapply(c("BLAS(gemv)", "BLAS(getrs)", "BLAS(trsv)", "BLAS(trmv)", "BLAS(ormqr)"),
                      function(fn) count_fixed(aa, fn), integer(1)))
n_done <- count_fixed(aa, "SCS_FCLEN);") + count_fixed(aa, "SCS_FCONE);")
if (n_calls != n_done) {
  stop("DRIFT [M5]: ", n_calls, " prototypes/calls of dgemv/dgetrs/dtrsv/dtrmv/dormqr ",
       "in aa.c but ", n_done, " pass hidden lengths")
}
write_mod(aa, "src/aa.c")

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
