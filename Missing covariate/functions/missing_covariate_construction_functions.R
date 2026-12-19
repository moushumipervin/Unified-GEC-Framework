###############################################################################
# construction_functions.R
#
# Functions for the missing-covariate simulation on constructions of the
# calibration function (Section 5.2; Table 5, Tables S5 and S6).
# This file only defines functions. Run construction_tables.R to reproduce
# the tables.
#
#   a = plug-in
#   b = exact conditional score
#   c = componentwise direct regression (random forest)
#   d = direct regression of x2 on O only (additive logistic spline),
#       known factors kept outside
#   AIPWopt-b = AIPW with the variance-optimal augmentation in
#               span(b, h, log(1 - pi)) (Corollary 5)
#
# Design follows Section 7.3 of the paper: K = 3 folds, cross-fitted logistic
# model for x2 | x1, y; main-effects logistic working PS; calibration vector
# (b(beta), g(1/pi)).
#
# Notes
#   * Construction c fits one random forest per target with randomForest
#     (ntree = 100, nodesize = 5, mtry = 2, i.e. all covariates).
#   * Each replication sets its own seed (gen_data(), rf_pred()), so results do
#     not depend on whether replications run in parallel.
#   * Requires the randomForest package. Base R otherwise (MASS ships with R).
###############################################################################

expit <- function(t) 1 / (1 + exp(-pmax(pmin(t, 500), -500)))

logit_fit <- function(X, y, it = 50) {
  b <- numeric(ncol(X))
  for (i in seq_len(it)) {
    p <- expit(drop(X %*% b)); W <- p * (1 - p) + 1e-10
    st <- drop(solve(crossprod(X * W, X) + 1e-8 * diag(ncol(X)), crossprod(X, y - p)))
    b <- b + st
    if (max(abs(st)) < 1e-9) break
  }
  b
}

# ---- helpers for the N x 3 x 3 array D (D[n, k, ] is the k-th row of D_n) ----
Dbe <- function(D, be) vapply(1:3, function(k) drop(D[, k, ] %*% be), numeric(dim(D)[1]))   # D_n beta
lD  <- function(l, D) Reduce(`+`, lapply(1:3, function(k) l[k] * D[, k, ]))                  # sum_k l_k D_n[k, ]
wD  <- function(w, D) t(vapply(1:3, function(k) colSums(w * D[, k, ]), numeric(3)))          # sum_n w_n D_n

# ---- entropies: weight map, derivative, debiasing covariate, restricted domain ----
ENT <- list(
  ET = list(W = function(v) exp(v),        dW = function(v) exp(v),
            G = function(p) -log(p),       neg = FALSE),
  HD = list(W = function(v) 1 / (4 * v * v), dW = function(v) -1 / (2 * v^3),
            G = function(p) -sqrt(p) / 2,  neg = TRUE),
  CE = list(W = function(v) -1 / expm1(v), dW = function(v) exp(v) / expm1(v)^2,
            G = function(p) log1p(-p),     neg = TRUE)
)
# d g(1/pi) / d(index)
DG <- list(ET = function(p) -(1 - p), HD = function(p) -sqrt(p) * (1 - p) / 4, CE = function(p) -p)

# ---- GEC: joint damped Newton for (lambda, beta); b_i(beta) = c_i - D_i beta ----
gec <- function(ent, cm, D, d, X, y, ph, b0) {
  E <- ENT[[ent]]; N <- length(d); g <- E$G(ph); r <- which(d == 1)
  Xr <- X[r, , drop = FALSE]; yr <- y[r]; Dr <- D[r, , , drop = FALSE]
  psi <- function(l, be) {
    s <- cbind(cm - Dbe(D, be), g); v <- drop(s[r, , drop = FALSE] %*% l)
    if (E$neg && isTRUE(max(v) >= 0)) return(NULL)
    if (isTRUE(max(v) > 50)) return(NULL)
    w <- E$W(v); U <- Xr * drop(yr - Xr %*% be)
    f <- c(drop(crossprod(s[r, , drop = FALSE], w)) - colSums(s), drop(crossprod(U, w))) / N
    list(f = f, s = s, v = v, w = w, U = U)
  }
  l <- c(0, 0, 0, 1); be <- b0; cur <- psi(l, be)
  for (it in 1:200) {
    f <- cur$f
    if (isTRUE(max(abs(f)) < 1e-9)) return(list(be = be, l = l))
    sr <- cur$s[r, , drop = FALSE]; w <- cur$w; U <- cur$U; dw <- E$dW(cur$v)
    dv <- -lD(l[1:3], Dr)
    J <- matrix(0, 7, 7)
    J[1:4, 1:4] <- crossprod(sr * dw, sr)
    J[1:4, 5:7] <- crossprod(sr * dw, dv)
    J[1:3, 5:7] <- J[1:3, 5:7] - wD(w, Dr) + wD(rep(1, N), D)
    J[5:7, 1:4] <- crossprod(U * dw, sr)
    J[5:7, 5:7] <- crossprod(U * dw, dv) - crossprod(Xr * w, Xr)
    st <- tryCatch(solve(J / N, -f), error = function(e) NULL)
    if (is.null(st)) return(NULL)
    a <- 1; ok <- FALSE; n2 <- sqrt(sum(f^2))
    while (a > 1e-8) {
      new <- psi(l + a * st[1:4], be + a * st[5:7])
      if (!is.null(new) && isTRUE(sqrt(sum(new$f^2)) < (1 - 1e-4 * a) * n2)) { ok <- TRUE; break }
      a <- a / 2
    }
    if (!ok) return(NULL)
    l <- l + a * st[1:4]; be <- be + a * st[5:7]; cur <- new
  }
  NULL
}

# ---- AIPW ----
aipw <- function(cm, D, d, X, y, ph) {
  w <- d / ph; X0 <- X * (d == 1)
  A <- crossprod(X0 * w, X0) - wD(w - 1, D)
  B <- drop(crossprod(X0, w * y)) - drop(crossprod(cm, w - 1))
  drop(solve(A, B))
}

# AIPW with the w-optimal coefficients on S = (b, h, log(1 - pi)), fixed point in beta
aipw_opt <- function(cm, D, d, X, y, ph, O, b0) {
  r <- d == 1; h <- ph * O; be <- b0; w <- (1 - ph[r]) / ph[r]^2; Xr <- X[r, , drop = FALSE]
  for (it in 1:200) {
    S <- cbind(cm - Dbe(D, be), h, log1p(-ph)); Sr <- S[r, , drop = FALSE]
    U <- Xr * drop(y[r] - Xr %*% be)
    ga <- t(MASS::ginv(crossprod(Sr * w, Sr)) %*% crossprod(Sr * w, U))   # = lstsq(...).T
    aug <- drop(ga %*% colSums(S * (d / ph - 1)))
    new <- drop(solve(crossprod(Xr / ph[r], Xr), drop(crossprod(Xr, y[r] / ph[r])) - aug))
    if (max(abs(new - be)) < 1e-8) return(new)
    be <- 0.5 * be + 0.5 * new
  }
  NULL
}

# ---- sandwich SEs; al = list(x2, p, q) adds the score of the logistic model for x2 ----
nuis_db <- function(al, be, X, y) {
  p <- al$p; dp <- p * (1 - p); a <- y - be[1] - be[2] * X[, 2]
  cbind(-be[3], -be[3] * X[, 2], if (al$q == "a") a - 2 * be[3] * p else a - be[3]) * dp
}

se_gec <- function(ent, cm, D, d, X, y, ph, O, be, l, al = NULL) {
  E <- ENT[[ent]]; N <- length(d); r <- d == 1
  s <- cbind(cm - Dbe(D, be), E$G(ph)); v <- drop(s %*% l)
  w <- numeric(N); dw <- numeric(N); w[r] <- E$W(v[r]); dw[r] <- E$dW(v[r])
  X0 <- X * r; U <- X0 * ifelse(r, y - drop(X0 %*% be), 0)
  gp <- DG[[ent]](ph)
  Ps <- cbind((d - ph) * O, (w - 1) * s, w * U)
  dv <- -lD(l[1:3], D)
  J <- matrix(0, 10, 10)
  J[1:3, 1:3]  <- -crossprod(O * (ph * (1 - ph)), O)
  J[4:7, 1:3]  <- crossprod(s * (dw * l[4] * gp), O)
  J[7, 1:3]    <- J[7, 1:3] + drop(crossprod(O, (w - 1) * gp))
  J[4:7, 4:7]  <- crossprod(s * dw, s)
  J[4:7, 8:10] <- crossprod(s * dw, dv)
  J[4:6, 8:10] <- J[4:6, 8:10] - wD(w - 1, D)
  J[8:10, 1:3] <- crossprod(U * (dw * l[4] * gp), O)
  J[8:10, 4:7] <- crossprod(U * dw, s)
  J[8:10, 8:10] <- crossprod(U * dw, dv) - crossprod(X0 * w, X0)
  if (!is.null(al)) {
    p <- al$p; e <- d * (ifelse(is.finite(al$x2), al$x2, 0) - p)
    db <- nuis_db(al, be, X, y); tt <- dw * drop(db %*% l[1:3])
    K <- matrix(0, 13, 13); K[4:13, 4:13] <- J
    K[1:3, 1:3]   <- -crossprod(O * (d * p * (1 - p)), O)
    K[7:10, 1:3]  <- crossprod(s * tt, O)
    K[7:9, 1:3]   <- K[7:9, 1:3] + crossprod(db * (w - 1), O)
    K[11:13, 1:3] <- crossprod(U * tt, O)
    J <- K; Ps <- cbind(e * O, Ps)
  }
  Ai <- solve(J); m <- ncol(J)
  sqrt(diag(Ai %*% crossprod(Ps) %*% t(Ai)))[(m - 2):m]
}

se_aipw <- function(cm, D, d, X, y, ph, O, be, al = NULL) {
  r <- d == 1; X0 <- X * r; U <- X0 * ifelse(r, y - drop(X0 %*% be), 0)
  b <- cm - Dbe(D, be); w <- d / ph
  Ps <- cbind((d - ph) * O, w * U - (w - 1) * b)
  J <- matrix(0, 6, 6)
  J[1:3, 1:3] <- -crossprod(O * (ph * (1 - ph)), O)
  J[4:6, 1:3] <- -crossprod((U - b) * (w * (1 - ph)), O)
  J[4:6, 4:6] <- -crossprod(X0 * w, X0) + wD(w - 1, D)
  if (!is.null(al)) {
    p <- al$p; e <- d * (ifelse(is.finite(al$x2), al$x2, 0) - p); db <- nuis_db(al, be, X, y)
    K <- matrix(0, 9, 9); K[4:9, 4:9] <- J
    K[1:3, 1:3] <- -crossprod(O * (d * p * (1 - p)), O)
    K[7:9, 1:3] <- -crossprod(db * (w - 1), O)
    J <- K; Ps <- cbind(e * O, Ps)
  }
  Ai <- solve(J); m <- ncol(J)
  sqrt(diag(Ai %*% crossprod(Ps) %*% t(Ai)))[(m - 2):m]
}

# ---- nuisance fits ----
npsd <- function(u) sqrt(mean((u - mean(u))^2))   # population SD (divides by n)

# additive penalized logistic spline for x2 | (x1, y); penalty chosen by AIC
gamlogit <- function(O, x, tr, te) {
  B <- list()
  for (u in list(O[, 2], O[, 3])) {
    z <- (u - mean(u[tr])) / npsd(u[tr])
    kn <- quantile(z[tr], c(.05, .35, .65, .95), names = FALSE)
    f <- function(k) (pmax(z - kn[k], 0)^3 - pmax(z - kn[4], 0)^3) / (kn[4] - kn[k])   # natural cubic spline
    B <- c(B, list(z, f(1) - f(3), f(2) - f(3)))
  }
  Z <- cbind(1, do.call(cbind, B)); sdv <- apply(Z[tr, , drop = FALSE], 2, npsd); sdv[1] <- 1
  Z <- sweep(Z, 2, sdv, "/"); P <- diag(c(0, 0, 1, 1, 0, 1, 1)); A <- Z[tr, , drop = FALSE]; yy <- x[tr]
  best <- NULL
  for (lam in c(.01, .1, 1, 10, 100, 1000)) {
    b <- numeric(7)
    for (i in 1:40) {
      p <- expit(drop(A %*% b)); W <- p * (1 - p) + 1e-10; H <- crossprod(A * W, A)
      st <- drop(solve(H + lam * P + 1e-8 * diag(7), drop(crossprod(A, yy - p)) - lam * drop(P %*% b)))
      b <- b + st
      if (max(abs(st)) < 1e-8) break
    }
    df <- sum(diag(solve(H + lam * P + 1e-8 * diag(7), H))); p <- pmin(pmax(p, 1e-12), 1 - 1e-12)
    aic <- -2 * sum(yy * log(p) + (1 - yy) * log(1 - p)) + 2 * df
    if (is.null(best) || aic < best$aic) best <- list(aic = aic, b = b)
  }
  expit(drop(Z[te, , drop = FALSE] %*% best$b))
}

# random forest for (x2, x1*x2, y*x2) | (x1, y); one forest per target
rf_pred <- function(O, Tm, tr, te, seed) {
  xtr <- data.frame(x1 = O[tr, 2], y = O[tr, 3]); xte <- data.frame(x1 = O[te, 2], y = O[te, 3])
  vapply(1:3, function(j) {
    set.seed(seed * 3 + j)
    fit <- randomForest::randomForest(x = xtr, y = Tm[tr, j], ntree = 100, nodesize = 5, mtry = 2)
    unname(predict(fit, xte))
  }, numeric(length(te)))
}

PS <- list(PS1 = function(x, y) -.25 + .5 * x + .5 * y,
           PS3 = function(x, y) .25 + .5 * x + .5 * (y - 2) - .25 * (y - 2)^2,   # PS1-type index with a quadratic term in y
           PS5 = function(x, y) .25 + .75 * sin(y) + .5 * x - .5 * x * (y - 2))

true_beta <- function(OR) {
  if (OR == "OR1") c(1, 1, 2) else c(.5 - 1.5 * exp(-2 * pi^2), 2 * pi * exp(-pi^2 / 2) + .75, 1)
}

covered <- function(est, tr, se) { z <- abs(est - tr) < 1.96 * se; z[is.na(z)] <- FALSE; z }

# ---- data generation (one replication) ----
gen_data <- function(OR, ps, N, seed) {
  hash_ <- function(s) { ch <- utf8ToInt(s); sum(ch * 31^(seq_along(ch) - 1)) %% 2^31 }
  set.seed((seed * 7919 + N * 104729 + hash_(paste0(OR, ps))) %% .Machine$integer.max)
  x1 <- rnorm(N); x2 <- rbinom(N, 1, .5)
  y <- if (OR == "OR1") 1 + x1 + 2 * x2 + rnorm(N) else
    .5 + 2 * sin(pi * x1) - 1.5 * cos(2 * pi * x1) + .25 * x1^3 + x2 + 2 * rnorm(N)
  d <- rbinom(N, 1, expit(PS[[ps]](x1, y)))
  fold <- (sample.int(N) - 1) %% 3
  list(x1 = x1, x2 = x2, y = y, d = d, fold = fold)
}

# ---- all estimators for one data set; Em = optional RF predictions (N x 3) ----
analyze <- function(dat, tr, seed = 1, Em = NULL) {
  x1 <- dat$x1; x2 <- dat$x2; y <- dat$y; d <- dat$d; fold <- dat$fold; N <- length(y)
  X <- cbind(1, x1, x2); O <- cbind(1, x1, y); r <- d == 1
  ph <- pmin(pmax(expit(drop(O %*% logit_fit(O, d))), 1e-12), 1 - 1e-12)
  out <- list(); cov <- list(); se <- list()
  out$Full <- unname(lm.fit(X, y)$coefficients)
  out$CC   <- unname(lm.fit(X[r, ], y[r])$coefficients)
  ipw <- drop(solve(crossprod(X[r, ] / ph[r], X[r, ]), drop(crossprod(X[r, ], y[r] / ph[r]))))
  out$IPW <- ipw
  
  p <- numeric(N); q <- numeric(N); Tm <- cbind(x2, x1 * x2, y * x2)
  fill_E <- is.null(Em); if (fill_E) Em <- matrix(0, N, 3)
  for (k in 0:2) {
    ti <- which(fold != k & r); ei <- which(fold == k)
    p[ei] <- expit(drop(O[ei, ] %*% logit_fit(O[ti, ], x2[ti])))
    q[ei] <- gamlogit(O, x2, ti, ei)
    if (fill_E) Em[ei, ] <- rf_pred(O, Tm, ti, ei, seed)
  }
  CD <- function(ex2, ex1x2, eyx2, ex22) {
    D <- array(0, c(N, 3, 3))
    D[, 1, ] <- cbind(1, x1, ex2); D[, 2, ] <- cbind(x1, x1^2, ex1x2); D[, 3, ] <- cbind(ex2, ex1x2, ex22)
    list(cm = cbind(y, x1 * y, eyx2), D = D)
  }
  cons <- list(a = CD(p, x1 * p, y * p, p * p), b = CD(p, x1 * p, y * p, p),
               c = CD(Em[, 1], Em[, 2], Em[, 3], Em[, 1]), d = CD(q, x1 * q, y * q, q))
  for (k in names(cons)) {
    cm <- cons[[k]]$cm; D <- cons[[k]]$D
    al <- if (k %in% c("a", "b")) list(x2 = x2, p = p, q = k) else NULL
    nm <- paste0("AIPW-", k)
    b1 <- aipw(cm, D, d, X, y, ph); out[[nm]] <- b1
    se[[nm]] <- tryCatch(suppressWarnings(se_aipw(cm, D, d, X, y, ph, O, b1, al)), error = function(e) rep(NA_real_, 3))
    cov[[nm]] <- covered(b1, tr, se[[nm]])
    for (e in names(ENT)) {
      nm <- paste0(e, "-", k)
      z <- suppressWarnings(gec(e, cm, D, d, X, y, ph, ipw))
      ok <- !is.null(z) && all(is.finite(z$be))
      out[[nm]] <- if (ok) z$be else rep(NA_real_, 3)
      if (ok) {
        se[[nm]] <- tryCatch(suppressWarnings(se_gec(e, cm, D, d, X, y, ph, O, z$be, z$l, al)),
                             error = function(e) rep(NA_real_, 3))
        cov[[nm]] <- covered(z$be, tr, se[[nm]])
      }
    }
  }
  ao <- aipw_opt(cons$b$cm, cons$b$D, d, X, y, ph, O, ipw)
  out[["AIPWopt-b"]] <- if (is.null(ao)) rep(NA_real_, 3) else ao
  list(est = out, se = se, cov = cov, rate = mean(d))
}

one <- function(OR, ps, N, seed) {
  tr <- true_beta(OR)
  res <- analyze(gen_data(OR, ps, N, seed), tr, seed)
  list(err = lapply(res$est, function(v) v - tr), cov = res$cov, rate = res$rate)
}

# ---- Monte Carlo summary over B replications ----
run <- function(OR, ps, N, B, cores = 1) {
  f1 <- function(b) one(OR, ps, N, b - 1)
  R <- if (cores > 1 && .Platform$OS.type == "unix") {
    parallel::mclapply(seq_len(B), f1, mc.cores = cores)
  } else lapply(seq_len(B), f1)
  if (any(vapply(R, inherits, logical(1), "try-error"))) stop("a replication failed")
  keys <- names(R[[1]]$err); res <- list()
  for (k in keys) {
    M <- do.call(rbind, lapply(R, function(x) x$err[[k]])); M <- M[stats::complete.cases(M), , drop = FALSE]
    Cv <- do.call(rbind, lapply(R, function(x) x$cov[[k]]))
    res[[k]] <- list(bias = colMeans(M), sd = apply(M, 2, sd), rmse = sqrt(colMeans(M^2)),
                     fail = B - nrow(M), cov = if (is.null(Cv)) NULL else colMeans(Cv))
  }
  cat(sprintf("\n== %s %s N=%d B=%d rate=%.3f   (x10)  bias | SD | RMSE\n",
              OR, ps, N, B, mean(vapply(R, `[[`, numeric(1), "rate"))))
  fmt <- function(v) paste(sprintf("%7.2f", 10 * v), collapse = " ")
  for (k in keys) {
    v <- res[[k]]
    cat(sprintf("%-10s %s | %s | %s | %s | fail %d\n", k, fmt(v$bias), fmt(v$sd), fmt(v$rmse),
                if (is.null(v$cov)) "  -" else paste(sprintf("%.3f", v$cov), collapse = " "), v$fail))
  }
  invisible(res)
}
