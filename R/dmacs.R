#' Compute dMACS effect size described in Nye & Drasgow (2011) for two groups.
#'
#' `dmacs` returns the dMACS effect size statistics given a set of loadings
#'   and intercepts.
#'
#' The \eqn{d_\text{MACS}} effect size is defined as
#'   (Nye & Drasgow, 2011, p. 968)
#' \deqn{d_{\text{MACS}, i} = \frac{1}{\mathit{SD}_{iP}}
#'   \sqrt{\int [(\nu_{iR} - \nu{iF}) +
#'               (\lambda_{iR} - \lambda_{iF}) \eta]^2 f(\eta) d \eta}}
#'   where \eqn{\lambda} is the loading and \eqn{\nu} is the intercept, F and R
#'   denote the focal and the reference group. The effect size reflects the
#'   standardized mean difference on an item due to measurement noninvariance,
#'   and is analogous to the Cohen's d effect size.
#'
#' @param loadings A \eqn{2 \times p} matrix of factor loadings, where p
#'   is the number of items.
#' @param intercepts A \eqn{2 \times p} matrix of measurement intercepts.
#' @param pooled_item_sd A numeric vector of length p of the pooled standard
#'   deviation (SD) of the items across groups.
#' @param latent_mean latent factor mean for the reference group. Default to 0.
#' @param latent_sd latent factor SD for the reference group. Default to 1.
#' @param uniqueness A vector of length \eqn{p} of uniqueness.
#' @param ns A vector of length \eqn{p} of sample sizes.
#' @param item_weights Default is `NULL`. Otherwise, one can specify a vector
#'   of length \eqn{p} of weights; if so, test-level dMACS will be computed
#'   for the weighted sum of the items (unit weights give the plain sum).
#' @param pooled_test_sd The pooled standard deviation of the weighted item
#'   sum. Only used when `item_weights` is not `NULL`. If not supplied, it is
#'   approximated from `loadings`, `pooled_item_sd`, and `latent_sd`,
#'   assuming the same latent variance in both groups (and equal group
#'   pooling weights, or the weights in `ns` when it has one entry per
#'   group). For `dmacs_ordered()` and `fmacs_ordered()` only the weighted
#'   sum of the item variances is used, as the cross-item covariances are
#'   not identifiable from the inputs.
#'
#' @return A 1 x p matrix of dMACS effect size. If `item_weights` is not
#'   `NULL`, \eqn{p} = 1.
#' @references Nye, C. & Drasgow, F. (2011). Effect size indices for
#'   analyses of measurement equivalence: Understanding the practical
#'   importance of differences between groups.
#'   Journal of Applied Psychology, 96(5), 966-980.
#' @examples
#' lambdaf <- c(.8, .5, .7, .5)
#' lambdar <- c(.8, .5, .4, .6)
#' nuf <- c(0.1, 0, 0.2, 0)
#' nur <- c(0.2, 0, 0, 0)
#' dmacs(rbind(nuf, nur),
#'       loadings = rbind(lambdaf, lambdar),
#'       pooled_item_sd = c(1, 1, 1, 1),
#'       latent_mean = 0,
#'       latent_sd = 1)
#' dmacs(rbind(nuf, nur),
#'       loadings = rbind(lambdaf, lambdar),
#'       pooled_item_sd = c(1, 1, 1, 1),
#'       latent_mean = 0,
#'       latent_sd = 1,
#'       item_weights = c(1, 1, 1, 1))
#' @export
dmacs <- function(intercepts, loadings = NULL,
                  pooled_item_sd = NULL,
                  latent_mean = 0, latent_sd = 1,
                  uniqueness = NULL, ns = NULL,
                  item_weights = NULL, pooled_test_sd = NULL) {
    if (nrow(intercepts) != 2) {
        stop("Number of rows of loadings must be 2")
    }
    if (!is.null(item_weights)) {
        # Normalize once (unit weights give the plain item sum); wsum() is
        # scale-invariant and composite_sd() normalizes idempotently, so
        # the numerator and the denominator use the same weights.
        item_weights <- normalize_item_weights(item_weights)
        if (!is.null(pooled_test_sd)) {
            pooled_sd <- pooled_test_sd
        } else if (is.null(pooled_item_sd)) {
            if (is.null(uniqueness)) {
                pooled_sd <- NULL
            } else {
                pooled_sd <- composite_sd_from_uniqueness(
                    loadings, latent_sd, uniqueness, item_weights, ns
                )
            }
        } else {
            # latent_sd[1], as in the item-level integral below
            pooled_sd <- composite_sd(loadings, pooled_item_sd, latent_sd[1],
                                      item_weights, ns)
        }
        cn_out <- "item_sum"
        intercepts <- matrix(
            apply(intercepts, MARGIN = 1, FUN = wsum,
                  w = item_weights),
            ncol = 1)
        if (!is.null(loadings)) {
            loadings <- matrix(
                apply(loadings, MARGIN = 1, FUN = wsum,
                      w = item_weights),
                ncol = 1)
        }
    } else {
        pooled_sd <- pooled_item_sd
        cn_out <- colnames(loadings)
    }
    if (!is.null(loadings)) {
        dloading <- diff(loadings)
    } else {
        dloading <- 0
    }
    psi <- latent_sd[1]^2
    dintercept <- diff(intercepts)
    integral <- dintercept^2 + 2 * dintercept * dloading * latent_mean +
        dloading^2 * (psi + latent_mean^2)
    if (is.null(pooled_sd) && !is.null(uniqueness)) {
        message("Pooled item SD is computed based on the input parameters")
        pooled_sd <- sqrt(
            implied_pooledvar_linear(ns, loadings, latent_sd, uniqueness)
        )
    }
    if (is.null(pooled_sd)) {
        stop("Supply `pooled_test_sd`, `pooled_item_sd`, or `uniqueness` for test-level dMACS.")
    }
    out <- sqrt(integral) / pooled_sd
    rownames(out) <- "dmacs"
    colnames(out) <- cn_out
    suppress_zero_loadings(out, loadings = loadings)
}

wsum <- function(x, w, ...) {
    stats::weighted.mean(x, w = w, ...) * length(x)
}
# Normalize item weights so that unit weights give the plain item sum
# (i.e., the composite score is sum(w_n * Y)).
normalize_item_weights <- function(w) {
    w * length(w) / sum(w)
}
# Pooled SD of the weighted item sum. The variance of the sum is the
# sum of the (quadratically weighted) item variances plus the
# cross-item covariances induced by the common factor,
# 2 * sum_{i < j} w_i w_j lambda_i lambda_j * sigma^2. The latter is
# pooled over groups, assuming the same latent variance (latent_sd^2)
# in all groups and group pooling weights `ns` (equal weights if `ns`
# does not have one entry per group).
composite_sd <- function(loadings, pooled_item_sd, latent_sd,
                         item_weights, ns = NULL) {
    w <- normalize_item_weights(item_weights)
    var_part <- sum(w^2 * pooled_item_sd^2)
    if (is.null(loadings) || !any(loadings != 0)) {
        return(sqrt(var_part))
    }
    G <- nrow(loadings)
    if (is.null(ns) || length(ns) != G || any(ns <= 0)) {
        wg <- rep(1 / G, G)
    } else {
        wg <- ns / sum(ns)
    }
    s <- as.numeric(loadings %*% w)
    q <- as.numeric(loadings^2 %*% w^2)
    sqrt(var_part + latent_sd^2 * as.numeric(crossprod(wg, s^2 - q)))
}

#' @rdname dmacs
#' @param thresholds A matrix with two rows for measurement thresholds. The
#'     matrix must have column names indicating to which item index each column
#'     corresponds.
#' @param link Link function for the model (probit or logit).
#' @param thetas Not currently used.
#' @examples
#' # Thresholds
#' lambda <- rbind(c(.8, .5, .7, .5),
#'                 c(.8, .5, .4, .6))
#' tau <- rbind(c(-0.5, 0, 1, -0.3, 0.1, 0.5, -0.5, 1.5),
#'              c(-0.5, 0, 1, -0.5, 0.3, 0.5, -1, 1.5))
#' # three thresholds for items 1 and 2; one threshold for items 3 and 4
#' colnames(tau) <- c(1, 1, 1, 2, 2, 2, 3, 4)
#' dmacs_ordered(tau,
#'               loadings = lambda,
#'               pooled_item_sd = c(1, 1, 1, 1),
#'               latent_mean = 0,
#'               latent_sd = 1)
#' @export
dmacs_ordered <- function(thresholds, loadings,
                          thetas = 1,
                          link = c("probit", "logit"),
                          pooled_item_sd = NULL,
                          latent_mean = 0, latent_sd = 1,
                          item_weights = NULL, pooled_test_sd = NULL) {
    if (ncol(thresholds) < ncol(loadings)) {
        stop("number of thresholds should be at least the number of loadings.")
    }
    if (is.null(colnames(thresholds))) {
        stop("thresholds should have column names to indicate which thresholds",
             " are for which items")
    }
    stopifnot(nrow(thresholds) == 2, nrow(loadings) == 2)
    link <- match.arg(link)
    expected_item <- function(a, cs, eta, li = link) {
        # Check the parameterization in lavaan
        nc <- length(cs)
        pfun <- switch(li, logit = stats::plogis, probit = stats::pnorm)
        probs <- pfun(tcrossprod(rep(a, each = nc), eta) - cs)
        c(colSums(probs))
    }

    expected_item_diff <- function(j, thresholds, thres_list, loadings, eta) {
        th <- thresholds[, thres_list[[j]], drop = FALSE]
        (expected_item(loadings[1, j], cs = th[1, ], eta = eta) -
            expected_item(loadings[2, j], cs = th[2, ], eta = eta))
    }
    # item_names <- colnames(loadings)
    thres_list <- split(seq_len(ncol(thresholds)),
                        as.numeric(colnames(thresholds)))
    if (!is.null(item_weights)) {
        item_weights <- normalize_item_weights(item_weights)
        if (!is.null(pooled_test_sd)) {
            pooled_sd <- pooled_test_sd
        } else if (is.null(pooled_item_sd)) {
            stop("Supply `pooled_test_sd` or `pooled_item_sd` for test-level dMACS.")
        } else {
            # Only the variance part of the sum score; the cross-item
            # covariances are not identifiable from the inputs here.
            pooled_sd <- sqrt(sum(item_weights^2 * pooled_item_sd^2))
        }
        cn_out <- "item_sum"
        integrals <- stats::integrate(
            function(x) {
                out <- 0
                for (j in seq_along(thres_list)) {
                    out <- out + expected_item_diff(
                        j, thresholds, thres_list, loadings, eta = x
                    ) * item_weights[j]
                }
                out^2 * stats::dnorm(x, mean = latent_mean, sd = latent_sd)
            },
            lower = -Inf, upper = Inf
        )$value
    } else {
        pooled_sd <- pooled_item_sd
        cn_out <- colnames(loadings)
        integrals <- rep(NA, length(thres_list))
        for (j in seq_along(integrals)) {
            integrals[j] <- stats::integrate(
                function(x) {
                    expected_item_diff(
                        j, thresholds, thres_list, loadings, eta = x
                    )^2 *
                        stats::dnorm(x, mean = latent_mean, sd = latent_sd)
                },
                lower = -Inf, upper = Inf
            )$value
        }
    }
    out <- matrix(sqrt(integrals) / pooled_sd, nrow = 1)
    # if (!is.null(rownames(loadings))) {
    #     rownames(out) <- paste(rownames(loadings), collapse = " vs ")
    # }
    rownames(out) <- "dmacs"
    colnames(out) <- cn_out
    suppress_zero_loadings(out)
}

# Function to extract specific parameters
getpt <- function(pt, type = c("load", "int", "thres", "uniq", "equality"),
                  ind_names) {
    # ind_names <- lavaan::lavNames(object, "ov.ind", block = 1)
    rowids <- numeric(0)
    type <- match.arg(type, several.ok = TRUE)
    if ("load" %in% type) {
        rowids <- c(rowids, which(pt$op == "=~" & pt$rhs %in% ind_names))
    }
    if ("thres" %in% type) {
        rowids <- c(rowids, which(pt$op == "|" & pt$lhs %in% ind_names))
    }
    if ("int" %in% type) {
        rowids <- c(rowids, which(pt$op == "~1" & pt$lhs %in% ind_names))
    }
    if ("uniq" %in% type) {
        rowids <- c(rowids, which(pt$op == "~~" & pt$lhs %in% ind_names &
                                      pt$lhs == pt$rhs))
    }
    if ("equality" %in% type) {
        rowids <- c(rowids, which(pt$op == "=="))
    }
    pt[rowids, ]
}
# Compute pooled variance
implied_pooledvar_linear <- function(ns, ld, lat_sd, uniq) {
    ld <- as.matrix(ld)
    uniq <- as.matrix(uniq)
    vars <- ld^2 * lat_sd^2 + uniq
    pooledvar(vars, ns)
}

# Pooled SD of a weighted item sum when item uniquenesses are supplied
# instead of pooled item SDs. The composite residual variance uses squared
# item weights, while the common-factor component uses the weighted loading.
composite_sd_from_uniqueness <- function(loadings, latent_sd, uniqueness,
                                         item_weights, ns = NULL) {
    n_items <- length(item_weights)
    if (is.null(dim(uniqueness))) {
        uniqueness <- matrix(rep(uniqueness, each = 2), nrow = 2)
    } else {
        uniqueness <- as.matrix(uniqueness)
    }
    if (ncol(uniqueness) != n_items || nrow(uniqueness) != 2) {
        stop("`uniqueness` must be a vector of length p or a 2 x p matrix.")
    }
    if (is.null(loadings)) {
        composite_loading <- rep(0, 2)
    } else {
        loadings <- as.matrix(loadings)
        if (!identical(dim(loadings), dim(uniqueness))) {
            stop("`loadings` and `uniqueness` must have matching dimensions.")
        }
        composite_loading <- as.numeric(loadings %*% item_weights)
    }
    if (length(latent_sd) == 1) {
        latent_sd <- rep(latent_sd, 2)
    }
    residual_var <- as.numeric(uniqueness %*% (item_weights^2))
    composite_var <- composite_loading^2 * latent_sd[1:2]^2 + residual_var
    if (is.null(ns)) {
        return(sqrt(mean(composite_var)))
    }
    sqrt(pooledvar(matrix(composite_var, ncol = 1), ns))
}

pooledsd_sampstat <- function(sampstat, ninv_ov, ns, ordered) {
    if (ordered) {
        vars <- lapply(sampstat,
                   function(x) vapply(
                       ninv_ov, function(x, y) {
                           th <- x$th[grep(paste0(y, "\\|t"), names(x$th))]
                           var_from_thres(th)
                       }, x = x, FUN.VALUE = numeric(1)
                   ))
    } else {
        vars <- lapply(sampstat, function(x) diag(x$cov)[ninv_ov])
    }
    vars <- do.call(rbind, vars)
    sqrt(pooledvar(vars, ns))
}

pooledvar <- function(vars, ns) {
    if (ncol(vars) == 0) {
        return(numeric(0))
    }
    w <- prop.table(as.matrix(ns), margin = 2)
    if (ncol(w) == 1) {
        w <- matrix(w, nrow = nrow(vars), ncol = ncol(vars))
    }
    # vars <- matrix(vars, ncol = length(ns))
    # apply(vars, MARGIN = 1, stats::weighted.mean, w = ns - 1)
    colSums(vars * w)
}

var_from_thres <- function(thres, mean = 0, sd = 1) {
    cum_ps <- stats::pnorm(thres, mean = mean, sd = sd)
    ps <- diff(c(0, cum_ps, 1))
    vals <- seq_len(length(thres) + 1) - 1
    sum(vals^2 * ps) - (sum(vals * ps))^2
}

check_inv <- function(ind, par_type, pt) {
    pt_par <- getpt(pt, type = par_type, ind_names = ind)
    if (any(pt_par$free == 0) &&
        (nrow(unique(pt_par[
            pt_par$free == 0,
            c("lhs", "op", "rhs")
        ])) <
            length(unique(pt_par$est[pt_par$free == 0])))) {
        return(FALSE)
    } else {
        npar_uniq <- nrow(unique(
            pt_par[pt_par$free != 0, c("lhs", "op", "rhs")]
        ))
        sum(pt$lhs %in% pt_par$plabel & pt$rhs %in% pt_par$plabel &
            pt$op == "==") >= nrow(pt_par) - npar_uniq -
            sum(pt_par$free == 0)
    }
}

suppress_zero_loadings <- function(x, loadings = NULL) {
    if (is.null(loadings)) {
        return(x)
    } else {
        return(x[, which(colSums(loadings != 0) > 0), drop = FALSE])
    }
}


to_mat_loadings <- function(pars, ninv_ov) {
    loadings <- lapply(
        pars,
        FUN = function(x) {
            sel_lambda <- x$lambda[ninv_ov, , drop = FALSE]
            dm <- dimnames(sel_lambda)
            out <- c(sel_lambda)
            names(out) <-
                outer(dm[[1]], dm[[2]], FUN = paste, sep = "-")
            out
        }
    )
    do.call(rbind, loadings)
}

to_mat_thresholds <- function(pars, ninv_ov, num_lvs) {
    thress <- lapply(
        pars,
        FUN = function(x) {
            th_names <- rownames(x$tau)
            out <- x$tau[
                grep(paste0(ninv_ov, "\\|t", collapse = "|"), th_names), ,
                drop = FALSE
            ]
            t(out)
        }
    )
    thres_mat <- do.call(rbind, thress)
    thres_names <- match(
        gsub("\\|t.$",
            replacement = "",
            x = colnames(thres_mat)
        ),
        table = ninv_ov
    )
    thres_mat <- t(rep(1, num_lvs)) %x% thres_mat
    colnames(thres_mat) <- t(rep(1, num_lvs)) %x% thres_names
    thres_mat
}

#' Item-level effect size for non-invariance
#' 
#' For two groups, the function uses [dmacs()] to compute
#'   \eqn{d_\text{MACS}}. For more than two groups, the function
#'   uses [fmacs()] to compute \eqn{f_\text{MACS}}, a
#'   generalisation of \eqn{d_\text{MACS}} similar to the 
#'   Cohen's \eqn{f} effect size.
#'
#' @param object A CFA model of class [`lavaan::lavaan-class`]
#'   fitted by [lavaan::cfa()]
#' @param ... Additional arguments passed to [dmacs()] or [fmacs()]
#' 
#' @return A matrix of 1 row showing the effect size values for
#'   each non-invariant item on each latent variable.
es_lavaan <- function(object, ...) {
    pt <- lavaan::parTable(object)
    ind_names <- lavaan::lavNames(object, "ov.ind", block = 1)
    ordered <- length(lavaan::lavInspect(object, "ordered")) > 0
    if (ordered) {
        par_type <- c("load", "thres", "uniq")
    } else {
        par_type <- c("load", "int")
    }
    inv_ind <- vapply(ind_names, FUN = check_inv,
                      FUN.VALUE = logical(1),
                      par_type = par_type, pt = pt)
    pars <- lavaan::lavInspect(object, what = "est")
    lv_names <- get_lvnames(object)[[1]]
    num_lvs <- length(lv_names)
    alpha1 <- pars[[1]]$alpha
    if (is.null(alpha1)) {
        alpha1 <- rep(0, num_lvs)
    } else {
        alpha1 <- as.numeric(alpha1)
    }
    sv1 <- as.numeric(sqrt(diag(as.matrix(pars[[1]]$psi))))
    dots <- list(...)
    item_weights <- dots$item_weights
    # Consume so it is not forwarded again (it would collide with the
    # explicit pooled_test_sd below); a user-supplied value takes
    # precedence over the sample-based one.
    user_test_sd <- dots$pooled_test_sd
    dots$pooled_test_sd <- NULL
    if (is.null(item_weights)) {
        ninv_ov <- ind_names[which(!inv_ind)]
        lmean <- rep(alpha1, each = length(ninv_ov))
        lsd <- rep(sv1, each = length(ninv_ov))
    } else {
        # dmacs() aggregates the items into a single column when
        # item_weights is given, so the latent parameters stay scalar-ish
        # (one value per latent variable).
        ninv_ov <- ind_names
        lmean <- alpha1
        lsd <- sv1
    }
    # pt_par <- getpt(pt, type = par_type, ind_names = ind_names)
    # pt_eq <- getpt(pt, type = "equality", ind_names = ind_names)
    # ninv_par <-
    #     setdiff(pt_par$plabel, unique(c(pt_eq$lhs, pt_eq$rhs)))
    # # Remove pairs of values that are not free
    # free <- NULL
    # ninv_par <-
    #     pt_par$plabel[pt_par$plabel %in% ninv_par & pt_par$free != 0]
    # plabel <- NULL
    # ninv_ov <- unique(unlist(
    #     pt_par[pt_par$plabel %in% ninv_par, c("lhs", "rhs")]
    # ))
    # ninv_ov <- intersect(ninv_ov, ind_names)
    loading_mat <- to_mat_loadings(pars, ninv_ov)
    sampstat <- lavaan::lavInspect(object, "sampstat")
    ns <- lavaan::lavInspect(object, "nobs")
    # Pooled SD of the weighted item sum, including all cross-item
    # covariances (w' Sigma w per group, pooled like the item SDs).
    # Only for continuous indicators: for ordered models sampstat$cov is
    # on the latent-response scale, so the observed-scale variance-only
    # fallback in dmacs_ordered()/fmacs_ordered() is used instead.
    pooled_test_sd <- user_test_sd
    if (!is.null(item_weights) && is.null(pooled_test_sd) && !ordered) {
        # Same composite-score scaling as in dmacs()/fmacs() (unit weights
        # give the plain item sum).
        w <- normalize_item_weights(item_weights)
        var_T <- vapply(sampstat, function(s) {
            cov <- s$cov[ninv_ov, ninv_ov, drop = FALSE]
            as.numeric(crossprod(w, cov %*% w))
        }, numeric(1))
        pooled_test_sd <- sqrt(pooledvar(matrix(var_T, ncol = 1), ns))
    }
    if (ordered) {
        # Need to think about input for thresholds to accommodate different
        # number of categories for different items
        thres_mat <- to_mat_thresholds(pars, ninv_ov, num_lvs)
        pooled_item_sd <- pooledsd_sampstat(
            sampstat, ninv_ov, ns, ordered = TRUE
        )
        if (lavaan::lavInspect(object, what = "ngroups") > 2) {
            es_fun <- function(...) fmacs_ordered(..., num_obs = ns)
        } else {
            es_fun <- dmacs_ordered
        }
        do.call(es_fun, c(
            list(
                thresholds = thres_mat,
                loadings = loading_mat,
                latent_mean = lmean,
                latent_sd = lsd,
                pooled_item_sd = rep(pooled_item_sd, num_lvs),
                pooled_test_sd = pooled_test_sd
            ),
            dots
        ))
    } else {
        intercept_mat <- lapply(
            pars,
            FUN = function(x) {
                x$nu[ninv_ov,]
            }
        )
        intercept_mat <- do.call(rbind, intercept_mat)
        pooled_item_sd <- pooledsd_sampstat(
            sampstat, ninv_ov, ns, ordered = FALSE
        )
        es_fun <- dmacs
        if (lavaan::lavInspect(object, what = "ngroups") > 2) {
            es_fun <- function(...) fmacs(..., num_obs = ns)
        }
        if (num_lvs > 1) {
            # dmacs() and fmacs() take latent parameters per latent
            # variable, so run them once per latent variable. The column
            # order matches to_mat_loadings() (all items of factor 1,
            # then factor 2, etc.).
            do.call(cbind, lapply(seq_len(num_lvs), function(k) {
                lam_k <- do.call(rbind, lapply(pars,
                    function(x) x$lambda[ninv_ov, lv_names[k], drop = TRUE]
                ))
                colnames(lam_k) <- ninv_ov
                out_k <- do.call(es_fun, c(
                    list(
                        intercepts = intercept_mat,
                        loadings = lam_k,
                        pooled_item_sd = pooled_item_sd,
                        latent_mean = alpha1[k],
                        latent_sd = sv1[k],
                        pooled_test_sd = pooled_test_sd
                    ),
                    dots
                ))
                if (ncol(out_k) > 0) {
                    colnames(out_k) <- paste0(
                        colnames(out_k), "-", lv_names[k]
                    )
                }
                out_k
            }))
        } else {
            do.call(es_fun, c(
                list(
                    intercepts = intercept_mat,
                    loadings = loading_mat,
                    pooled_item_sd = pooled_item_sd,
                    latent_mean = lmean,
                    latent_sd = lsd,
                    pooled_test_sd = pooled_test_sd
                ),
                dots
            ))
        }
    }
}

#' @rdname es_lavaan
#' @export
pin_effsize <- es_lavaan
