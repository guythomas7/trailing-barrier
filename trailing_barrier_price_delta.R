# Trailing-barrier European puts: valuation and hedge delta
# Companion R code for the paper by Thomas and Dassios.
#
# Installation and use (once in each R session):
#   install.packages("pracma")     # only if not already installed
#   source("trailing_barrier_price_delta.R")
#
# At inception, when the asset is at its running maximum:
#   trailing_put_price(tau=10, S0=1, K=1, b=0.6,
#                      r=0.015, q=0.01, sigma=0.2)
#   Expected price: approximately 0.0466427423.
#
# At any admissible current state (including inception, y=m=S0):
#   trailing_put_price_state(tau=10, y=0.9, m=1, K=1, b=0.6,
#                            r=0.015, q=0.01, sigma=0.2)
#   trailing_put_delta_state(tau=10, y=0.9, m=1, K=1, b=0.6,
#                            r=0.015, q=0.01, sigma=0.2)
#   trailing_put_price_delta_state(10, 0.9, 1, 1, 0.6, 0.015, 0.01, 0.2)
#   Expected price and delta: approximately 0.0696207064 and -0.2165650593.
#
# INPUTS (all scalar; rates and time in consistent units, e.g. years)
#   tau    remaining time to expiry, >= 0
#   S0     initial price, equal to the initial running maximum
#   y, m   current asset price and running maximum, b*m <= y <= m
#   K      strike, > 0
#   b      barrier as a fraction of the running maximum, 0 < b < 1
#   r, q   continuously compounded risk-free rate and yield (can be negative)
#   sigma  annual volatility of the notional GBM, > 0
#
# The log of the notional GBM has drift r-q-sigma^2/2 under Q_N.
# The observed asset is continuously reflected at b*M_t. Prices are
# discounted expected European put payoffs under Q_N. Delta is dP/dy
# holding m fixed, with the one-sided derivative at y=m. The lookback
# boundary condition makes this the hedge delta at a new maximum.
#
# OUTPUTS AND NUMERICAL SAFEGUARDS
#   Price and delta are numeric scalars; the combined function 
#   traling_put_price_delta_state() returns a one-row data frame. At 
#   expiry, price is intrinsic value and delta is -1, 0 or -0.5 
#   (convention at the payoff kink). Before expiry,  delta is exactly 
#   zero at the reflecting barrier; price and delta are both zero 
#   if K <= b*m.
#
#   The valuation and delta functions check model inputs and settings.
#   Each numerical inversion uses ilt_shift=10, then, if necessary, shifts 8 and 12.
#   Errors, non-finite results and values materially outside the bounds
#   below trigger retries with the alternative shift values. Redults 
#   just outside the admissible interval (e.g. delta a tiny amount over
#   zero) are set to the nearest bound, as this is more likely to 
#   arise from mathematical imprecision than a failure of the inversion.
#   A successful use of an alternative shift generates a warning 
#   and identifies the shift used. Invalid model inputs or exhausted 
#   attempts at inversion return NA_real_ (with warning);
#   warn=FALSE suppresses these warnings, not the validity checks.
#   Set warn=FALSE to suppress warnings; checks and returned values are unchanged.
#   Attributes price_failed / delta_failed flag inversion failures; 
#   failure_reason describes them, ilt_shift_used records a successful
#   inversion, and bounds gives the admissible interval for price 
#   or delta when one has been calculated. The combined data frame output 
#   from trailing_put_price_delta_state contains the numeric values only.
#
#   Price bounds: [0, fixed-barrier put price], with the fixed barrier
#   equal to the CURRENT b*m (b*S0 at inception). The upper bound is
#   calculated analytically, with integration of the known fixed-barrier
#   CDF as a backup if its closed form is numerically unstable.

#   Delta bounds: [-exp(-r*tau)*K/y, 0] by default.  For a given Brownian
#   path and initial running maximum, a proportionate increase in the 
#   current asset price cannot produce a larger proportionate increase
#   in the terminal aasset price. This gives the above bound on the put delta.
#   Delta can genuinely be below -1, e.g. Y = m = 1, K = 10, b = 0.8, 
#   r = 0.055, q = 0.045, sigma = 0.2, tau =10 gives a delta of - 1.387, 
#   confirmed by finite differences. Intuitively, for a sufficiently 
#   deep-in-the-money put, the effect of a small change in the initial 
#   asset price on the expected terminal asset pricing can be amplified 
#   by subsequent reflection. But this is unlikely to be relevant for 
#   NNEG puts. To enforce the conventional narrower range, just specify 
#   delta_bounds=c(-1,0).

#   The bounds are useful checks, not guarantees of inversion accuracy.
#   For additional checks, use trailing_put_price_check(),
#   trailing_put_delta_check() (also compares with a finite difference),
#   or the separate Monte Carlo check script. E.g.:
#     trailing_put_price_check(10,1,1,0.6,0.015,0.01,0.2)
#     trailing_put_delta_check(10,0.9,1,1,0.6,0.015,0.01,0.2)
#   The shift-check routines deliberately disable fallbacks so that each row tests its own shift.
#   For extreme parameters, consult the arbitrary-precision Python code.
#
# ----------------------------------------------------------------------

if (!requireNamespace("pracma", quietly=TRUE)) {
  stop("Install the 'pracma' package: install.packages('pracma')")
}

# ---- Laplace kernel and analytical integrals ---------------------------

.tb_complex_expm1 <- function(z) {
  # Stable exp(z)-1 near zero (R's expm1 does not accept complex numbers).
  if (Mod(z)<1e-6) return(z+z^2/2+z^3/6+z^4/24+z^5/120+z^6/720)
  exp(z)-1
}

.tb_exp_integral <- function(z, lower, upper) {
  # Integral of exp(z*d).
  if (Mod(z)<1e-10) return(as.complex(upper-lower))
  exp(z*lower)*.tb_complex_expm1(z*(upper-lower))/z
}

.tb_exp_integral_moment1 <- function(z, lower, upper) {
  # Integral of d*exp(z*d); power series near z=0.
  if (Mod(z)<1e-5) {
    ans <- 0+0i
    for (n in 0:8) {
      ans <- ans+z^n/factorial(n)*(upper^(n+2)-lower^(n+2))/(n+2)
    }
    return(ans)
  }
  (exp(z*upper)*(z*upper-1)-exp(z*lower)*(z*lower-1))/z^2
}

.tb_integral_exp_J <- function(lambda, a, k, lower, upper) {
  # Integral exp(lambda*d)*J(a,d+k) dd, J(a,L)=(1-exp(-a*L))/a.
  # J(0,L)=L.
  if (Mod(a)<1e-8) {
    return(.tb_exp_integral_moment1(lambda, lower, upper) +
             k*.tb_exp_integral(lambda, lower, upper))
  }
  (.tb_exp_integral(lambda, lower, upper) -
      exp(-a*k)*.tb_exp_integral(lambda-a, lower, upper))/a
}

.tb_kernel_quantities <- function(s, b, r, q, sigma) {
  A <- -log(b)
  gamma <- (q-r+0.5*sigma^2)/sigma^2
  rho <- sqrt(gamma^2+2*s/sigma^2)
  if (Re(rho)<0) rho <- -rho
  # Use scaled hyperbolic functions to avoid overflow.
  E <- exp(-2*rho*A)
  psi0_scaled <- 0.5*((1-gamma/rho)+(1+gamma/rho)*E)
  Lambda <- ((rho^2-gamma^2)*(1-E))/((rho-gamma)+(rho+gamma)*E)
  list(A=A, gamma=gamma, rho=rho, Lambda=Lambda,
       lambda_minus=gamma-rho, lambda_plus=gamma+rho,
       h_minus=(1-gamma/rho)/(sigma^2*psi0_scaled),
       h_plus=(1+gamma/rho)*E/(sigma^2*psi0_scaled))
}

.tb_integral_g0 <- function(lambda, m, K, lower, upper) {
  # Integral exp(lambda*d)*(K-m*exp(-d)) dd.
  if (upper<=lower) return(0+0i)
  K*.tb_exp_integral(lambda, lower, upper) -
    m*.tb_exp_integral(lambda-1, lower, upper)
}

.tb_integral_g1 <- function(lambda, Lambda, k, m, K, lower, upper) {
  # Integral exp(lambda*d)*g1(d) dd, where
  # g1(d)=K*J(Lambda,d+k)-m*exp(-d)*J(Lambda-1,d+k).
  if (upper<=lower) return(0+0i)
  K*.tb_integral_exp_J(lambda, Lambda, k, lower, upper) -
    m*.tb_integral_exp_J(lambda-1, Lambda-1, k, lower, upper)
}

# ---- General-state payoff transform and its analytical derivative ------
# x=log(m/y), A=-log(b), D reflected on [0,A], starting at x.
# Future Y=m*exp(R-D), where R accumulates reflection at D=0.
# Transform in tau of E[(K-Y)^+]; discount by evaluating at s+r.
# For derivative_x=TRUE return the derivative in x, holding m fixed.
# Hedge delta is -1/y times that derivative.

trailing_put_state_payoff_laplace_scalar <- function(
    s, y, m, K, b, r, q, sigma, derivative_x=FALSE) {
  if (K<=b*m) return(0+0i)
  ker <- .tb_kernel_quantities(as.complex(s), b, r, q, sigma)
  A <- ker$A; gamma <- ker$gamma; rho <- ker$rho; Lambda <- ker$Lambda
  x <- min(max(log(m/y), 0), A)
  k <- log(K/m)
  d0 <- max(0, -k)
  if (d0>=A) return(0+0i)
  lm <- ker$lambda_minus; lp <- ker$lambda_plus
  
  interval_integrals <- function(lower, upper) {
    list(I0_minus=.tb_integral_g0(lm,m,K,lower,upper),
         I0_plus=.tb_integral_g0(lp,m,K,lower,upper),
         I1_minus=.tb_integral_g1(lm,Lambda,k,m,K,lower,upper),
         I1_plus=.tb_integral_g1(lp,Lambda,k,m,K,lower,upper))
  }
  answer <- 0+0i
  ccoef <- sigma^2/2
  
  # Region d<x: u=d, v=x in the general Green kernel.
  if (x>d0) {
    ints <- interval_integrals(d0, x)
    # Coefficients of exp((gamma-rho)*d) and exp((gamma+rho)*d).
    a1_minus <- -1/(2*rho); a1_plus <- 1/(2*rho)
    B_minus <- 0.5*(1-(gamma-Lambda)/rho)
    B_plus <- 0.5*(1+(gamma-Lambda)/rho)
    denominator <- (1-gamma/rho)+(1+gamma/rho)*exp(-2*rho*A)
    
    if (!derivative_x) {
      psi_ratio <- exp(-rho*x)*((1-gamma/rho) +
                                  (1+gamma/rho)*exp(-2*rho*(A-x)))/denominator
      common_left <- exp(-gamma*x)*psi_ratio/ccoef
    } else {
      # [psi_s'(x)-gamma*psi_s(x)]/psi_s(0).
      derivative_ratio <- -(rho^2-gamma^2)/rho*exp(-rho*x)*
        (1-exp(-2*rho*(A-x)))/denominator
      common_left <- exp(-gamma*x)*derivative_ratio/ccoef
    }
    answer <- answer+common_left*(a1_minus*ints$I0_minus +
                                    a1_plus*ints$I0_plus+B_minus*ints$I1_minus+B_plus*ints$I1_plus)
  }
  
  # Region d>=x: u=x, v=d in the general Green kernel.
  if (A>max(d0,x)) {
    ints <- interval_integrals(max(d0,x), A)
    sinh_x <- sinh(rho*x); cosh_x <- cosh(rho*x)
    A1_x <- sinh_x/rho
    A0_x <- cosh_x+(gamma/rho)*sinh_x
    B_x <- A0_x-Lambda*A1_x
    
    if (!derivative_x) {
      atom_coefficient <- A1_x
      continuous_coefficient <- B_x
    } else {
      A1_prime_x <- cosh_x
      A0_prime_x <- rho*sinh_x+gamma*cosh_x
      B_prime_x <- A0_prime_x-Lambda*A1_prime_x
      atom_coefficient <- A1_prime_x-gamma*A1_x
      continuous_coefficient <- B_prime_x-gamma*B_x
    }
    atom_integral <- ker$h_minus*ints$I0_minus+ker$h_plus*ints$I0_plus
    continuous_integral <- ker$h_minus*ints$I1_minus+ker$h_plus*ints$I1_plus
    answer <- answer+exp(-gamma*x)*(atom_coefficient*atom_integral +
                                      continuous_coefficient*continuous_integral)
  }
  answer
}

trailing_put_state_payoff_laplace <- function(
    s, y, m, K, b, r, q, sigma, derivative_x=FALSE) {
  # pracma::invlap() supplies a vector of complex transform arguments.
  vapply(s, function(si) {
    trailing_put_state_payoff_laplace_scalar(si,y,m,K,b,r,q,sigma,derivative_x)
  }, complex(1))
}


# Inception is the special case y=m=S0 of the general-state transform.
# These wrappers retain the names used in earlier versions.
trailing_put_payoff_laplace_scalar <- function(s, S0, K, b, r, q, sigma) {
  trailing_put_state_payoff_laplace_scalar(s, S0, S0, K, b, r, q, sigma)
}

trailing_put_payoff_laplace <- function(s, S0, K, b, r, q, sigma) {
  trailing_put_state_payoff_laplace(s, S0, S0, K, b, r, q, sigma)
}

# ---- Fixed-barrier analytical price bound -------------------------------
# For X=log(Y/B), B=b*m fixed, let x=log(y/B), L=log(K/B),
# v=sigma*sqrt(tau), h=-x-(r-q-sigma^2/2)*tau and theta=2*(r-q)/sigma^2.
# The reflected-BM CDF at z>=0 is
#   Phi((z+h)/v) - exp((theta-1)*z)*Phi((-z+h)/v).
# Integrate this CDF against B*exp(z) dz, 0<=z<=L, and discount.
# The normalized integrals below are obtained by integration by parts.

.tb_log_normal_interval <- function(lo, hi) {
  # log(P(lo < Z < hi)), using the more accurate normal tail.
  if (lo >= hi) return(-Inf)
  if (lo >= 0) {
    a <- pnorm(-lo, log.p=TRUE); d <- pnorm(-hi, log.p=TRUE)
  } else {
    a <- pnorm(hi, log.p=TRUE); d <- pnorm(lo, log.p=TRUE)
  }
  if (a == d) return(-Inf)
  a + log(-expm1(d-a))
}

.tb_fixed_put_bound <- function(tau, y, m, K, b, r, q, sigma) {
  B <- b*m
  if (K <= B) return(0)
  if (tau == 0) return(max(K-y, 0))
  L <- log(K) - log(B)
  x <- log(y) - log(B)
  v <- sigma*sqrt(tau)
  h <- -x - (r-q-sigma^2/2)*tau
  theta <- 2*(r-q)/sigma^2
  cap <- -expm1(-L)                 # (K-B)/K
  scale <- exp(log(K)-r*tau)       # discounted strike
  
  I <- function(c, e) {
    # Integral of exp(c*z-L)*Phi((e*z+h)/v), 0 <= z <= L.
    if (c == 0) {                  # exact limit for theta=0, e=-1
      H <- function(z) z*pnorm(z) + dnorm(z)
      return(exp(-L)*v*(H(h/v)-H((h-L)/v)))
    }
    end <- exp(c*L-L+pnorm((e*L+h)/v, log.p=TRUE))
    begin <- exp(-L+pnorm(h/v, log.p=TRUE))
    z0 <- e*h/v-c*v
    term <- exp(-L-e*c*h+(c*v)^2/2 +
                  .tb_log_normal_interval(z0, z0+L/v))
    (end-begin-e*term)/c
  }
  
  # Near theta=0, subtraction divided by theta can lose precision.
  # Also check each integral, since both must be between 0 and cap.
  safe_I <- function(c, e) tryCatch(I(c, e), error=function(e) NA_real_,
                                    warning=function(w) NA_real_)
  a <- safe_I(1, 1)
  d <- if (theta != 0 && abs(theta)*max(1, L) < 1e-5) NA_real_ else safe_I(theta, -1)
  fraction <- a-d
  if (!all(is.finite(c(a, d, fraction))) ||
      min(a, d, fraction) < -1e-10 ||
      max(a, d, fraction) > cap+1e-10) {
    # Backup: integrate the same exact CDF, in log space for stability.
    f <- function(z) {
      l1 <- pnorm((z+h)/v, log.p=TRUE)
      l2 <- (theta-1)*z+pnorm((-z+h)/v, log.p=TRUE)
      ans <- exp(z-L+l1)*(-expm1(pmin(0, l2-l1)))
      ans[is.infinite(l1) & l1 < 0] <- 0
      ans
    }
    fraction <- integrate(f, 0, L, rel.tol=1e-8,
                          abs.tol=1e-10, subdivisions=200L)$value
  }
  if (!is.finite(fraction) || fraction < -1e-9 ||
      fraction > cap+1e-9 || !is.finite(scale)) {
    stop("Could not evaluate the fixed-barrier price bound reliably.")
  }
  scale*min(max(fraction, 0), cap)
}

# ---- Shared validation and inversion safeguards -------------------------

.tb_scalar <- function(x) {
  is.numeric(x) && !is.complex(x) && length(x)==1L &&
    is.null(dim(x)) && is.finite(x)
}

.tb_validate <- function(tau, y, m, K, b, r, q, sigma,
                         ilt_shift, ilt_ns, ilt_nd, fallback_ilt_shifts) {
  inputs <- list(tau=tau, y=y, m=m, K=K, b=b, r=r, q=q, sigma=sigma)
  for (nm in names(inputs)) {
    if (!.tb_scalar(inputs[[nm]])) stop(nm, " must be one finite real number.")
  }
  if (tau < 0 || y <= 0 || m <= 0 || K <= 0 ||
      b <= 0 || b >= 1 || sigma <= 0 || b*m <= 0 || b*m >= m) {
    stop("Require tau>=0, y>0, m>0, K>0, 0<b<1, sigma>0 and a representable barrier.")
  }
  tolerance <- 1e-10*(m-b*m)
  if (y < b*m-tolerance || y > m+tolerance) {
    stop("Require b*m <= y <= m.")
  }
  if (!.tb_scalar(ilt_shift) || ilt_shift <= 0 ||
      !is.numeric(fallback_ilt_shifts) || is.complex(fallback_ilt_shifts) ||
      any(!is.finite(fallback_ilt_shifts) | fallback_ilt_shifts <= 0)) {
    stop("Inversion shifts must be finite and positive.")
  }
  for (n in list(ilt_ns, ilt_nd)) {
    if (!.tb_scalar(n) || n < 1 || n != floor(n) || n > .Machine$integer.max) {
      stop("ilt_ns and ilt_nd must be positive integers.")
    }
  }
  min(max(y, b*m), m)
}

.tb_result <- function(value, kind, failed=FALSE, reason=NULL,
                       shift=NULL, calculation_type=NULL, bounds=NULL) {
  value <- as.numeric(value)
  attr(value, paste0(kind, "_failed")) <- failed
  attr(value, "failure_reason") <- reason
  attr(value, "ilt_shift_used") <- shift
  attr(value, "calculation_type") <- calculation_type
  attr(value, "bounds") <- bounds
  value
}

.tb_evaluate <- function(kind, tau, y, m, K, b, r, q, sigma,
                         ilt_shift, ilt_ns, ilt_nd, warn,
                         fallback_ilt_shifts,
                         bound_tolerance, delta_bounds=NULL,
                         boundary_tolerance=1e-10) {
  # One policy for both prices and deltas.
  if (!is.logical(warn) || length(warn)!=1L || is.na(warn)) {
    stop("warn must be TRUE or FALSE.")
  }
  fname <- paste0("trailing_put_", kind, "_state()")
  fail <- function(reason, bounds=NULL) {
    if (warn) warning(fname, ": ", reason, "; returning NA", call.=FALSE)
    .tb_result(NA_real_, kind, TRUE, reason, bounds=bounds)
  }
  
  checked <- tryCatch({
    y <- .tb_validate(tau, y, m, K, b, r, q, sigma,
                      ilt_shift, ilt_ns, ilt_nd, fallback_ilt_shifts)
    if (!.tb_scalar(bound_tolerance) || bound_tolerance < 0 ||
        !.tb_scalar(boundary_tolerance) || boundary_tolerance < 0 ||
        boundary_tolerance >= 1) {
      stop("Invalid bound or boundary tolerance.")
    }
    if (!is.null(delta_bounds) &&
        (!is.numeric(delta_bounds) || is.complex(delta_bounds) ||
         length(delta_bounds)!=2L || any(!is.finite(delta_bounds)) ||
         delta_bounds[1] >= delta_bounds[2])) {
      stop("delta_bounds must be NULL or two increasing finite numbers.")
    }
    y
  }, error=function(e) e)
  if (inherits(checked, "error")) return(fail(conditionMessage(checked)))
  y <- checked
  
  delta <- kind=="delta"
  if (tau==0) {
    value <- if (!delta) max(K-y, 0) else if (y<K) -1 else if (y>K) 0 else -0.5
    return(.tb_result(value, kind, calculation_type="terminal"))
  }
  if (K<=b*m) {
    return(.tb_result(0, kind, calculation_type="worthless_put"))
  }
  if (delta && abs(y-b*m) <= boundary_tolerance*(m-b*m)) {
    return(.tb_result(0, kind, calculation_type="barrier_boundary"))
  }
  
  # Compute the model-based admissible interval before inversion.
  # No binding assumption that delta is always >= -1.
  bounds <- tryCatch({
    if (delta) {
      ans <- c(-exp(log(K)-log(y)-r*tau), 0)
      if (!is.null(delta_bounds)) {
        ans <- c(max(ans[1], delta_bounds[1]), min(ans[2], delta_bounds[2]))
      }
      ans
    } else {
      c(0, .tb_fixed_put_bound(tau, y, m, K, b, r, q, sigma))
    }
  }, error=function(e) e, warning=function(w) w)
  if (inherits(bounds, "condition")) return(fail(conditionMessage(bounds)))
  tolerance <- if (delta) bound_tolerance else
    bound_tolerance*exp(log(K)-r*tau)
  if (any(!is.finite(bounds)) || bounds[1] > bounds[2] ||
      !is.finite(tolerance)) {
    return(fail("Could not establish finite output bounds."))
  }
  
  # Work in units of m for scale invariance and to reduce numerical
  # overflow. Convert price back to money units; delta is dimensionless.
  transform <- function(s) {
    ans <- trailing_put_state_payoff_laplace(
      s+r, y/m, 1, K/m, b, r, q, sigma, derivative_x=delta)
    if (delta) -ans/(y/m) else m*ans
  }
  reasons <- character(0)
  for (shift in unique(c(ilt_shift, fallback_ilt_shifts))) {
    value <- tryCatch({
      inversion <- pracma::invlap(Fs=transform, t1=tau, t2=tau, nnt=1,
                                  a=shift, ns=ilt_ns, nd=ilt_nd)
      as.numeric(inversion$y[1])
    }, error=function(e) e, warning=function(w) w)
    
    reason <- if (inherits(value, "condition")) {
      conditionMessage(value)
    } else if (!.tb_scalar(value)) {
      "non-finite inversion result"
    } else if (value < bounds[1]-tolerance || value > bounds[2]+tolerance) {
      paste0("out-of-range ", kind, " ", signif(value, 10),
             " (bounds ", paste(signif(bounds, 10), collapse=", "), ")")
    } else NULL
    
    if (!is.null(reason)) {
      reasons <- c(reasons, paste0("shift ", shift, ": ", reason))
      next
    }
    fallback <- shift != ilt_shift
    if (fallback && warn) {
      warning(fname, ": primary inversion rejected; fallback shift ",
              shift, " succeeded (", paste(reasons, collapse="; "), ").",
              call.=FALSE)
    }
    value <- min(max(value, bounds[1]), bounds[2])
    return(.tb_result(value, kind, shift=shift, bounds=bounds,
                      calculation_type=if (fallback) "fallback_inversion"
                      else "primary_inversion"))
  }
  fail(paste("All inverse-Laplace attempts failed:",
             paste(reasons, collapse="; ")), bounds)
}

# ---- Public pricing and delta functions ---------------------------------

trailing_put_price_state <- function(
    tau, y, m, K, b, r, q, sigma,
    ilt_shift=10, ilt_ns=20, ilt_nd=19, warn=TRUE,
    fallback_ilt_shifts=c(8, 12),
    price_bound_tolerance=1e-7) {
  .tb_evaluate("price", tau, y, m, K, b, r, q, sigma,
               ilt_shift, ilt_ns, ilt_nd, warn, fallback_ilt_shifts,
               price_bound_tolerance)
}

trailing_put_price <- function(
    tau, S0, K, b, r, q, sigma,
    ilt_shift=10, ilt_ns=20, ilt_nd=19, warn=TRUE,
    fallback_ilt_shifts=c(8, 12),
    price_bound_tolerance=1e-7) {
  trailing_put_price_state(tau, S0, S0, K, b, r, q, sigma,
                           ilt_shift, ilt_ns, ilt_nd, warn,
                           fallback_ilt_shifts,
                           price_bound_tolerance)
}

trailing_put_delta_state <- function(
    tau, y, m, K, b, r, q, sigma,
    ilt_shift=10, ilt_ns=20, ilt_nd=19,
    boundary_tolerance=1e-10, warn=TRUE,
    fallback_ilt_shifts=c(8, 12),
    delta_bounds=NULL, delta_bound_tolerance=1e-6) {
  .tb_evaluate("delta", tau, y, m, K, b, r, q, sigma,
               ilt_shift, ilt_ns, ilt_nd, warn, fallback_ilt_shifts,
               delta_bound_tolerance, delta_bounds,
               boundary_tolerance)
}

# Shorter, backwards-compatible name.
trailing_put_delta <- trailing_put_delta_state

trailing_put_price_delta_state <- function(
    tau, y, m, K, b, r, q, sigma, ilt_shift=10, ilt_ns=20, ilt_nd=19,
    warn=TRUE, fallback_ilt_shifts=c(8, 12), delta_bounds=NULL) {
  price <- trailing_put_price_state(tau, y, m, K, b, r, q, sigma,
                                    ilt_shift, ilt_ns, ilt_nd, warn,
                                    fallback_ilt_shifts)
  delta <- trailing_put_delta_state(tau, y, m, K, b, r, q, sigma,
                                    ilt_shift, ilt_ns, ilt_nd, warn=warn,
                                    fallback_ilt_shifts=fallback_ilt_shifts,
                                    delta_bounds=delta_bounds)
  # Keep the scalar data frame format used by earlier versions.
  scalar_or_na <- function(x) if (.tb_scalar(x)) x else NA_real_
  yy <- scalar_or_na(y); mm <- scalar_or_na(m); kk <- scalar_or_na(K)
  data.frame(tau=scalar_or_na(tau), y=yy, m=mm,
             drawdown_x=if (isTRUE(yy>0 && mm>0)) log(mm/yy) else NA_real_,
             strike_ratio=if (isTRUE(mm>0)) kk/mm else NA_real_,
             price=as.numeric(price), delta=as.numeric(delta))
}

# ---- Optional numerical cross-checks ------------------------------------
# Independent shifts (no fallback) and a finite-difference check of delta.
# These are diagnostic routines; they are not needed in a hedging program.

trailing_put_price_check <- function(
    tau, S0, K, b, r, q, sigma, shifts=c(8, 10, 12),
    ilt_ns=20, ilt_nd=19) {
  if (!is.numeric(shifts) || is.complex(shifts) || !length(shifts) ||
      any(!is.finite(shifts) | shifts<=0)) stop("Supply positive finite shifts.")
  values <- vapply(shifts, function(s) {
    trailing_put_price(tau, S0, K, b, r, q, sigma, s, ilt_ns, ilt_nd,
                       warn=FALSE, fallback_ilt_shifts=numeric(0))
  }, numeric(1))
  data.frame(ilt_shift=shifts, put_value=values,
             difference_from_last=values-tail(values, 1))
}

trailing_put_delta_check <- function(
    tau, y, m, K, b, r, q, sigma, shifts=c(8, 10, 12),
    relative_bump=1e-4, ilt_ns=20, ilt_nd=19) {
  if (!is.numeric(shifts) || is.complex(shifts) || !length(shifts) ||
      any(!is.finite(shifts) | shifts<=0)) stop("Supply positive finite shifts.")
  if (!.tb_scalar(relative_bump) || relative_bump<=0) {
    stop("relative_bump must be positive.")
  }
  y <- .tb_validate(tau, y, m, K, b, r, q, sigma,
                    shifts[1], ilt_ns, ilt_nd, numeric(0))
  deltas <- vapply(shifts, function(s) {
    trailing_put_delta_state(tau, y, m, K, b, r, q, sigma, s,
                             ilt_ns, ilt_nd, warn=FALSE,
                             fallback_ilt_shifts=numeric(0))
  }, numeric(1))
  P <- function(yy) {
    as.numeric(trailing_put_price_state(
      tau, yy, m, K, b, r, q, sigma, tail(shifts, 1), ilt_ns, ilt_nd,
      warn=FALSE, fallback_ilt_shifts=numeric(0)))
  }
  # Hold m fixed; keep the finite-difference states inside the corridor.
  h <- min(relative_bump*y, (m-b*m)/4)
  if (y-h>=b*m && y+h<=m) {
    lo <- y-h; hi <- y+h; fd_type <- "central"
  } else if (y+h<=m) {
    lo <- y; hi <- y+h; fd_type <- "forward"
  } else {
    lo <- y-h; hi <- y; fd_type <- "backward"
  }
  fd <- if (hi>lo) (P(hi)-P(lo))/(hi-lo) else NA_real_
  data.frame(ilt_shift=shifts, transform_delta=deltas,
             finite_difference_delta=fd, finite_difference_type=fd_type,
             transform_minus_finite_difference=deltas-fd)
}
