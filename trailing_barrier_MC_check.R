# ============================================================
# Monte Carlo cross-check of trailing-barrier European put prices
# Companion to Thomas and Dassios, "Long-term option pricing with
# an assumed maximum drawdown".
# ============================================================
# PURPOSE
# Compare the continuous-time Laplace-transform price with an
# independent simulation of the trailing-reflected asset price.
# The asset starts at its running maximum: Y_0 = M_0 = S0.
# The reflecting barrier is b*M_t, where M_t is the running maximum
# of the reflected (not the unrestricted) asset price.
#
# HOW TO USE
# Put this file and trailing_barrier_price_delta.R # in your R working
# directory. Run the following commands:
#
# install.packages("pracma")  # once only, if not already installed
# source("trailing_barrier_price_delta.R")
# source("trailing_barrier_MC_check.R")
# trailing_put_MC_check()
#
# The default example uses the second reference case in the pricing
# file (Laplace price approximately 0.0466427423).
# To change the model parameters or simulation settings, e.g.:
# trailing_put_MC_check(tau=25, S0=1, K=1.5, b=0.5,
#                       r=0.055, q=0.045, sigma=0.13,
#                       nSim=20000, N_steps=c(1000,4000,16000))
# Expected Laplace price for this example: approximately 0.0891345086.
#
# tau: maturity in years; S0: initial asset price and running maximum;
# K: strike; b: barrier fraction (0 < b < 1); r: annual risk-free rate;
# q: annual continuous yield; sigma: annual volatility of notional GBM.
# nSim: independent paths per time grid; N_steps: total time steps
# over the whole maturity (not steps per year); seed: random seed.
# Rates and volatility are entered as decimals, not percentages.
#
# OUTPUT
# One row per time grid, giving the Laplace price, Monte Carlo price,
# Monte Carlo standard error, approximate 95% sampling interval,
# MC minus Laplace difference, and simulation elapsed seconds.
#
# INTERPRETATION
# The simulation uses exact Gaussian log-return increments under Q_N,
# but checks the running maximum and reflecting barrier only at grid
# times. Missed intra-step extrema generally make the simulated put
# too expensive. Increasing N_steps reduces this discretisation bias;
# increasing nSim reduces sampling error, not discretisation bias.
# The confidence interval measures sampling error ONLY, so the Laplace
# price need not lie within it, particularly for coarse grids.
# Convergence need not be monotonic because of sampling noise.
# Each grid uses the same seed for reproducibility, but the paths are
# not coupled across grids. The function changes R's random seed state.
# Only current prices and maxima are stored, keeping memory O(nSim).
# No additional packages are needed for the simulation itself.
# ============================================================

trailing_put_MC_check <- function(
    tau = 10, S0 = 1, K = 1, b = 0.6,
    r = 0.015, q = 0.010, sigma = 0.20,
    nSim = 20000, N_steps = c(500, 2000, 8000), seed = 1930,
    ilt_shift = 10, ilt_ns = 20, ilt_nd = 19) {

  scalar <- function(x) is.numeric(x) && length(x) == 1L && is.finite(x)
  if (!all(vapply(list(tau,S0,K,b,r,q,sigma,nSim,seed), scalar, logical(1))))
    stop("Model parameters, nSim and seed must be finite numeric scalars.")
  if (tau < 0 || S0 <= 0 || K <= 0 || b <= 0 || b >= 1 || sigma <= 0)
    stop("Require tau >= 0, S0 > 0, K > 0, 0 < b < 1, sigma > 0.")
  if (nSim < 2 || nSim != floor(nSim) || nSim > .Machine$integer.max)
    stop("nSim must be an integer of at least 2.")
  if (!is.numeric(N_steps) || !length(N_steps) ||
      any(!is.finite(N_steps)) || any(N_steps < 1) ||
      any(N_steps != floor(N_steps)) || any(N_steps > .Machine$integer.max))
    stop("N_steps must contain positive integers.")
  if (seed != floor(seed) || abs(seed) > .Machine$integer.max)
    stop("seed must be a valid integer seed.")
  if (!exists("trailing_put_price", mode = "function"))
    stop("First source trailing_barrier_price_delta.R.")

  laplace <- trailing_put_price(tau=tau, S0=S0, K=K, b=b,
                                r=r, q=q, sigma=sigma,
                                ilt_shift=ilt_shift, ilt_ns=ilt_ns,
                                ilt_nd=ilt_nd)
  if (!is.finite(laplace)) stop("Non-finite Laplace price.")

  simulate <- function(n) {
    start <- proc.time()[["elapsed"]]
    set.seed(seed)
    dt <- tau/n
    drift <- (r-q-0.5*sigma^2)*dt
    vol <- sigma*sqrt(dt)
    log_b <- log(b)
    # Log prices relative to S0; initial price equals initial maximum.
    log_Y <- log_M <- rep(0, nSim)
    if (tau > 0 && K > b*S0) {
      for (j in seq_len(n)) {
        # Evolve the previously reflected price by a GBM increment.
        log_Y <- log_Y + drift + vol*rnorm(nSim)
        # Update the high-water mark M, then push Y up to the barrier.
        log_M <- pmax(log_M, log_Y)
        log_Y <- pmax(log_Y, log_M + log_b)
      }
      # Discounted payoff, evaluated only for in-the-money paths
      # to avoid exponentiating unnecessarily large asset prices.
      payoff <- numeric(nSim)
      itm <- log_Y < log(K)-log(S0)
      payoff[itm] <- exp(-r*tau)*pmax(K-S0*exp(log_Y[itm]), 0)
    } else {
      payoff <- rep(if (tau == 0) max(K-S0,0) else 0, nSim)
    }
    mc <- mean(payoff)
    se <- sd(payoff)/sqrt(nSim)
    half <- qnorm(0.975)*se
    data.frame(N_steps=n, nSim=nSim, Laplace_price=laplace,
               MC_price=mc, MC_SE=se,
               MC_CI_lower=max(0,mc-half), MC_CI_upper=mc+half,
               MC_less_Laplace=mc-laplace,
               elapsed_seconds=proc.time()[["elapsed"]]-start)
  }
  out <- do.call(rbind, lapply(N_steps, simulate))
  if (tau > 0 && K > b*S0 && any(out$MC_SE == 0))
    warning("Zero sample variance on at least one grid; sampling interval may be uninformative.")
  out
}
