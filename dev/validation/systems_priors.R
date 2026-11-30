# Sensitivity of the calibration to its priors (version 0.7.0, phase 2): the
# posterior of the calibration of the 13 systems (the validation of a
# variant of systems_selection.R kept in a folder, by default the defaults
# of 0.6.0; every system weighing as one web; without the size term) with
# the default priors (prior_sd = 1.5 for the coefficients, prior_sigma = 2.5
# for the standard deviations of the web effects) and with half and twice
# each scale, summarised by its mode and the curvature at the mode (Laplace
# approximation): the log posterior of fit_calibration_bayes_monotone() and
# fit_decay(), maximised as they do before sampling. Sampling the posterior
# of the 72 webs takes hours for each setting; the samplers start from this
# mode, and with a normal-looking posterior its mean is close to it.
#
# Run from the root of the package after systems_selection.R with a folder:
#   Rscript dev/validation/systems_priors.R <folder> <registry> [<variant>]
# Output: dev/validation/systems_priors_<registry>.rds
pkgload::load_all(".", quiet = TRUE)
args <- commandArgs(trailingOnly = TRUE)
keep <- args[1]
nm <- args[2]
variant <- if (length(args) >= 3L) args[3] else "profile_all"
out_dir <- file.path("dev", "validation")
v <- readRDS(file.path(keep, sprintf("validation_%s_%s.rds", nm, variant)))
counts <- sum_over_masses(v$counts, c("predicted", "observed"))
dcounts <- sum_over_masses(v$decay, c("pairs", "observed"))

priors <- data.frame(setting = c("default", "sd half", "sd twice", "sigma half", "sigma twice"),
                     prior_sd = c(1.5, 0.75, 3, 1.5, 1.5),
                     prior_sigma = c(2.5, 2.5, 2.5, 1.25, 5), stringsAsFactors = FALSE)
gh <- gauss_hermite(20L)

# Classes: the log posterior of fit_calibration_bayes_monotone()
cm <- count_matrices(counts, NULL)
mm <- monotone_map(cm$classes, cm$covariates)
K <- length(mm$names)
lower <- rep(-30, K)
lower[mm$steps] <- 0
lower[K] <- -10
upper <- c(rep(30, K - 1L), 5)
free_fit <- fit_calibration(counts, 20L)
C <- length(cm$classes)
w <- 1 / pmax(diag(free_fit$vcov)[seq_len(C)], 1e-4)
w[!is.finite(w)] <- 1
th0 <- mm$start(free_fit$theta[seq_len(C)], w, free_fit$theta[["log_sigma"]],
                beta = free_fit$theta[cm$covariates])
class_mode <- function(prior_sd, prior_sigma) {
  lp <- function(th) {
    if (any(!is.finite(th)) || any(th < lower) || any(th > upper)) return(-Inf)
    ls <- th[[K]]
    z <- th[-K]
    marginal_loglik(mm$alpha(th), cm, gh) - sum(z^2) / (2 * prior_sd^2) +
      stats::dnorm(exp(ls), 0, prior_sigma, log = TRUE) + ls
  }
  opt <- stats::optim(pmin(pmax(th0, lower), upper), function(t) -lp(t), method = "L-BFGS-B",
                      lower = lower, upper = upper,
                      control = list(maxit = 5000L, factr = 1e5, ndeps = rep(1e-4, K)))
  inside <- opt$par
  inside[mm$steps] <- pmax(inside[mm$steps], 0.05)
  H <- stats::optimHess(inside, function(t) -lp(t))
  V <- mm$J %*% solve(H) %*% t(mm$J)
  est <- drop(mm$J %*% opt$par)
  names(est) <- class_parameter_names(cm$classes, cm$covariates)
  sigma <- exp(est[["log_sigma"]])
  data.frame(model = "classes", parameter = c(names(est), "sigma", paste0("p_new: ", cm$classes)),
             estimate = c(est, sigma, p_new_system(est[seq_len(C)], sigma)),
             sd = c(sqrt(diag(V)), sigma * sqrt(V[K, K]), rep(NA_real_, C)),
             stringsAsFactors = FALSE)
}

# Decay: the log posterior of fit_decay()
webs <- decay_webs(dcounts, NULL)
pn <- decay_names(!is.null(dcounts$web_nodes), !is.null(dcounts$profile_frequency), FALSE,
                  !is.null(dcounts$predation))
Kd <- length(pn)
n_extra <- Kd - 11L
dlower <- c(-30, rep(0, 8L), -30, rep(-30, n_extra), -10)
dupper <- c(30, rep(20, 8L), 30, rep(30, n_extra), 5)
rate <- sum(dcounts$observed) / sum(dcounts$pairs)
dstart <- stats::setNames(c(stats::qlogis(min(max(rate, 1e-3), 0.5)), rep(0.5, 8L), 0,
                            rep(0, n_extra), 0), pn)
decay_mode <- function(prior_sd, prior_sigma) {
  lp <- function(theta) {
    if (any(!is.finite(theta)) || any(theta < dlower) || any(theta > dupper)) {
      return(structure(-Inf, gradient = rep(0, Kd)))
    }
    ll <- decay_marginal(theta, webs, gh, gradient = TRUE)
    ls <- theta[[Kd]]
    z <- theta[-Kd]
    out <- ll - sum(z^2) / (2 * prior_sd^2) + stats::dnorm(exp(ls), 0, prior_sigma, log = TRUE) + ls
    attr(out, "gradient") <- attr(ll, "gradient") + c(-z / prior_sd^2, 1 - exp(2 * ls) / prior_sigma^2)
    out
  }
  f <- function(t) -as.numeric(lp(pmin(pmax(t, dlower), dupper)))
  g <- function(t) -attr(lp(pmin(pmax(t, dlower), dupper)), "gradient")
  opt <- stats::optim(dstart, f, g, method = "L-BFGS-B", lower = dlower, upper = dupper,
                      control = list(maxit = 5000L, factr = 1e5))
  inside <- opt$par
  inside[2:9] <- pmax(inside[2:9], 0.05)
  H <- stats::optimHess(inside, f, g)
  V <- solve(H)
  sigma <- exp(opt$par[[Kd]])
  data.frame(model = "decay", parameter = c(pn, "sigma"),
             estimate = c(opt$par, sigma), sd = c(sqrt(diag(V)), sigma * sqrt(V[Kd, Kd])),
             stringsAsFactors = FALSE)
}

res <- do.call(rbind, lapply(seq_len(nrow(priors)), function(k) {
  t0 <- Sys.time()
  out <- rbind(class_mode(priors$prior_sd[k], priors$prior_sigma[k]),
               decay_mode(priors$prior_sd[k], priors$prior_sigma[k]))
  message(priors$setting[k], ": ", format(Sys.time() - t0))
  cbind(setting = priors$setting[k], out, stringsAsFactors = FALSE)
}))
rownames(res) <- NULL
wide <- stats::reshape(res[c("setting", "model", "parameter", "estimate")],
                       idvar = c("model", "parameter"), timevar = "setting", direction = "wide")
names(wide) <- sub("^estimate\\.", "", names(wide))
sds <- res[res$setting == "default", c("model", "parameter", "sd")]
wide <- merge(wide, sds, by = c("model", "parameter"), sort = FALSE)
options(width = 200)
print(wide, digits = 3, row.names = FALSE)
saveRDS(list(priors = priors, modes = res, table = wide, registry = nm, variant = variant),
        file.path(out_dir, sprintf("systems_priors_%s.rds", nm)))
