## NaN or an infinite entry in b or obj: since SCS 3.4.0 the solve fails at once
## with status -4 and a NaN solution (cvxgrp/scs#547). SCS 3.3.2 ran to max_iters
## on an infinite entry and returned a status of " (inaccurate - reached max_iters)".

A <- matrix(c(1, 1), ncol = 1)
cone <- list(l = 2)
ctrl <- list(eps_abs = 1e-9, eps_rel = 1e-9)

cases <- list(b_nan = list(b = c(NaN, 1), obj = -1),
              b_na = list(b = c(NA, 1), obj = -1),
              b_inf = list(b = c(1, Inf), obj = -1),
              b_neg_inf = list(b = c(1, -Inf), obj = -1),
              obj_nan = list(b = c(1, 1), obj = NaN),
              obj_inf = list(b = c(1, 1), obj = Inf))

for (nm in names(cases)) {
    d <- cases[[nm]]
    sol <- scs(A = A, b = d$b, obj = d$obj, cone = cone, control = ctrl)
    expect_identical(sol$info$status_val, -4L, info = nm)
    expect_identical(sol$info$status, "failure", info = nm)
    ## no iteration ran: populate_on_failure() in src/scs/src/scs.c sets iter to -1
    expect_identical(sol$info$iter, -1L, info = nm)
    expect_true(all(is.nan(c(sol$x, sol$y, sol$s, sol$info$pobj, sol$info$dobj))), info = nm)
}
