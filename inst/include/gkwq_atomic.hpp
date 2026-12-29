// =====================================================================
//  gkwq_atomic.hpp -- incomplete-beta atomics for gkwqreg
//
//  Why this file exists at all: TMB ships qbeta() with reverse-mode
//  shape derivatives, and they are silently wrong.  The second shape
//  argument is reduced by its integer part in
//  TMB/include/tiny_ad/beta/toms708.cpp:337-342
//
//      n = (int) trunc(b0);  b0 -= n;
//      if (b0 == 0.) { --n; b0 = 1.; }
//
//  and that last statement assigns a LITERAL to an AD variable, cutting
//  the derivative chain.  TMB's qbeta atomic takes its shape partials
//  from that same pbeta, so it inherits the defect: d/dshape2 comes back
//  as exactly 0 whenever shape2 is a whole number at or above a
//  branch-dependent threshold.
//
//  So we supply our own dI/dp and dI/dq from the series expansion of the
//  regularized incomplete beta, and build two atomics on top of them:
//
//    qbeta_safe (tau, p, q)  ->  z    with  I_z(p,q) = tau
//    gamma_solve(mu,  q, tau) ->  p    with  I_mu(p,q) = tau
//
//  The second is the implicit anchor of the `beta` family, which has no
//  closed-form solve.
//
//  A note on branching.  Two conditions below are evaluated with
//  asDouble(): the reflection rule and the series stopping rule.  Both
//  are safe, and they are NOT the taping hazard described in SPEC N4.
//  That hazard is about branches that change WHICH FUNCTION is being
//  computed.  Here both sides of the reflection compute the identical
//  mathematical quantity -- I_x(p,q) = 1 - I_{1-x}(q,p) is an exact
//  identity -- and the stopping rule merely truncates a convergent
//  series.  Freezing either into the tape changes the arithmetic path,
//  not the value or its first derivative.  Second derivatives taken from
//  the tape (obj$he()) can lose accuracy, so the information matrix is
//  computed by differencing the gradient instead.
// =====================================================================
#ifndef GKWQ_ATOMIC_HPP
#define GKWQ_ATOMIC_HPP

#include <cmath>
#include <limits>

extern "C" {
double Rf_pbeta(double, double, double, int, int);
double Rf_qbeta(double, double, double, int, int);
}

namespace gkwq {

// ---------------------------------------------------------------------
// Branch-free psi(q) - psi(p + q).
//
// Both digammas are shifted by 8 through psi(x) = psi(x + 8) - sum 1/(x+k),
// k = 0..7, so no loop bound depends on a value, and then expanded in the
// asymptotic series. They agree to about p / q, so each pair of terms is
// subtracted algebraically: subtracting the two values would lose every digit
// of a derivative in q once q is large.
// ---------------------------------------------------------------------
template <class T>
inline T digamma_diff(const T &q, const T &p) {
  T s = p + q;
  T r = T(0.0);
  for (int k = 0; k < 8; k++) r += T(1.0) / ((q + T(k)) * (s + T(k)));
  T zq  = q + T(8.0), zs = s + T(8.0);
  T iq2 = T(1.0) / (zq * zq), is2 = T(1.0) / (zs * zs);
  // sum B_{2n} / (2n z^{2n})
  T bq = iq2 * (T(1.0 / 12.0) - iq2 * (T(1.0 / 120.0) - iq2 * (T(1.0 / 252.0)
               - iq2 * (T(1.0 / 240.0) - iq2 * T(1.0 / 132.0)))));
  T bs = is2 * (T(1.0 / 12.0) - is2 * (T(1.0 / 120.0) - is2 * (T(1.0 / 252.0)
               - is2 * (T(1.0 / 240.0) - is2 * T(1.0 / 132.0)))));
  return -logspace_add(T(0.0), T(log(p) - log(zq)))
         - p * (r + T(0.5) / (zq * zs)) - (bq - bs);
}

// Stirling remainder lgamma(z) - [(z - 1/2) log z - z + log(2 pi)/2], for
// z >= 8. The first omitted term is below 1e-15 there.
template <class T>
inline T stirling_rem(const T &z) {
  T zi  = T(1.0) / z;
  T zi2 = zi * zi;
  return zi * (T(1.0 / 12.0)
         - zi2 * (T(1.0 / 360.0)
         - zi2 * (T(1.0 / 1260.0)
         - zi2 * (T(1.0 / 1680.0)
         - zi2 * (T(1.0 / 1188.0)
         - zi2 * (T(691.0 / 360360.0)
         - zi2 * T(1.0 / 156.0)))))));
}

// ---------------------------------------------------------------------
// Branch-free log B(p, q).
//
// The direct form lgamma(p) + lgamma(q) - lgamma(p + q) subtracts numbers
// of size q log q: at q = 1e15 it loses about 3 units, and its derivative
// in q loses every digit. Both shapes are shifted by N = 8, and with
// P = p + 8, Q = q + 8, S = P + Q the terms of size q log q cancel
// algebraically:
//   log B(P,Q) = -(P - 1/2) log(1 + Q/P) - (Q - 1/2) log(1 + P/Q)
//                - log(S)/2 + log(2 pi)/2 + r(P) + r(Q) - r(S),
// where r is the Stirling remainder. The shift is undone by
//   B(p,q) = B(P,Q) prod_{k<16} (p+q+k) / prod_{k<8} (p+k)(q+k).
// ---------------------------------------------------------------------
template <class T>
inline T lbeta_(const T &p, const T &q) {
  T s = p + q;
  T shift = T(0.0);
  for (int k = 0; k < 8; k++)
    shift += log(s + T(k)) - log(p + T(k)) + log(s + T(k + 8)) - log(q + T(k));
  T P = p + T(8.0), Q = q + T(8.0), S = s + T(16.0);
  T lr = log(P) - log(Q);
  // logspace_add(0, x) = log(1 + e^x), accurate for very negative x
  return shift
       - (P - T(0.5)) * logspace_add(T(0.0), T(-lr))
       - (Q - T(0.5)) * logspace_add(T(0.0), lr)
       - T(0.5) * log(S) + T(0.91893853320467274178)
       + stirling_rem(P) + stirling_rem(Q) - stirling_rem(S);
}

// ---------------------------------------------------------------------
// Unscaled series for dI/dp and dI/dq, with exp(L) factored out.
//
//   I_x(p,q) = exp(L) * S,   L = p log x + q log(1-x) - log p - lbeta(p,q)
//   S = sum_{k>=0} T_k,      T_0 = 1,  T_k = T_{k-1} * x (p+q+k-1)/(p+k)
//
// Differentiating the recursion term by term:
//   dT_k/dp = dT_{k-1}/dp * r_k + T_{k-1} * x (1-q)/(p+k)^2
//   dT_k/dq = dT_{k-1}/dq * r_k + T_{k-1} * x /(p+k)
//
// We return Ap = S * dLp + dSp and Aq = S * dLq + dSq, so that
//   dI/dp = exp(L) * Ap,   dI/dq = exp(L) * Aq.
// Factoring out exp(L) lets the atomics cancel L against log_dbeta(x,p,q)
// algebraically (exp(L)/f = x*(1-x)/p), avoiding both 0*Inf NaNs in far tails
// and catastrophic cancellation in lbeta(p,q) at large shapes.
//
// lx = log(x) and l1mx = log(1 - x) come from the caller, which can form both
// without rounding 1 - x.
//
// ibeta_deriv_scaled() normally calls it with x <= (p+1)/(p+q+2), reflecting
// otherwise, which keeps every r_k < 1 so the terms decay monotonically.
// Because gkwqreg constrains delta >= 0, the second shape q = delta+1 is
// always >= 1, and the decay rate is bounded by r_1 = x(p+q)/(p+1) <=
// (p+q)/(p+q+2). When that rate is too close to 1 it reflects instead; the
// terms of the reflected series then rise before they decay, which the
// stopping rule tolerates because it only fires once T_k is negligible.
// ---------------------------------------------------------------------
template <class T>
inline void ibeta_series_scaled(const T &x, const T &lx, const T &l1mx,
                                const T &p, const T &q, T &S, T &Ap, T &Aq,
                                int maxit = 100000, double tol = 1e-16) {
  T dLp = lx   - T(1.0) / p - digamma_diff(p, q);
  T dLq = l1mx              - digamma_diff(q, p);

  T Tk = T(1.0);
  S    = T(1.0);
  T dSp = T(0.0), dSq = T(0.0), dTp = T(0.0), dTq = T(0.0);

  bool done = false;
  for (int k = 1; k <= maxit; k++) {
    T pk = p + T(k);
    T r  = x * (p + q + T(k - 1)) / pk;
    dTp  = dTp * r + Tk * x * (T(1.0) - q) / (pk * pk);
    dTq  = dTq * r + Tk * x / pk;
    Tk   = Tk * r;
    S   += Tk;
    dSp += dTp;
    dSq += dTq;
    // Algorithmic stopping rule for a convergent series; see header note.
    // The derivative terms decay more slowly than T_k, so they are checked too.
    if (std::fabs(asDouble(Tk))  < tol * std::fabs(asDouble(S)) &&
        std::fabs(asDouble(dTp)) <= tol * std::fabs(asDouble(dSp)) &&
        std::fabs(asDouble(dTq)) <= tol * std::fabs(asDouble(dSq))) {
      done = true;
      break;
    }
  }
  // A truncated series is not a derivative: a non-finite gradient makes the
  // optimizer step back and flags a fit that ends here.
  if (!done) S = T(std::numeric_limits<double>::quiet_NaN());

  Ap = S * dLp + dSp;
  Aq = S * dLq + dSq;
}

// Reflection wrapper: I_x(p,q) = 1 - I_{1-x}(q,p), so the derivatives swap
// roles and change sign, and L_eff = p log x + q log(1-x) - log(peff) - lbeta(p,q)
// satisfies exp(L_eff) / f(x;p,q) = x*(1-x)/peff = c on both branches.
template <class T>
inline void ibeta_deriv_scaled(const T &x, const T &p, const T &q,
                               T &Up, T &Uq, T &peff, T &c) {
  // See header note: both sides yield the identical mathematical ratios in the
  // atomics below, so the branch only decides cost and accuracy.
  double xd = asDouble(x), pd = asDouble(p), qd = asDouble(q);
  bool direct = xd <= (pd + 1.0) / (pd + qd + 2.0);
  // Near the mode with a large first shape the direct terms decay like x^k and
  // need about 37 / -log(x) terms (3.4e5 at x = 1 - 1.1e-4). The reflected
  // series then converges in a few dozen terms; its terms first grow to about
  // exp((1-x)(p+q)), so it is used only while that cannot overflow.
  if (direct && 37.0 / -std::log(xd) > 1000.0 && (1.0 - xd) * (pd + qd) < 500.0)
    direct = false;
  // The mirror image: a slow reflected series, with a direct one that is short.
  else if (!direct && 37.0 / -std::log1p(-xd) > 1000.0 &&
           xd * (pd + qd) < 500.0)
    direct = true;
  T lx   = log(x);
  T l1mx = logspace_sub(T(0.0), lx);              // log(1 - x)
  if (direct) {
    T S;
    ibeta_series_scaled(x, lx, l1mx, p, q, S, Up, Uq);
    peff = p;
    c    = (x / p) * (T(1.0) - x);
  } else {
    T S, Ap_r, Aq_r;
    ibeta_series_scaled(T(T(1.0) - x), l1mx, lx, q, p, S, Ap_r, Aq_r);  // roles swap
    Up   = -Aq_r;
    Uq   = -Ap_r;
    peff = q;
    c    = x * ((T(1.0) - x) / q);
  }
}

// log of the Beta(p,q) density at x, used as dI/dx in both atomics.
template <class T>
inline T log_dbeta_(const T &x, const T &p, const T &q) {
  return (p - T(1.0)) * log(x) + (q - T(1.0)) * log(T(1.0) - x) - lbeta_(p, q);
}

// ---------------------------------------------------------------------
// Double-only root finder for the `beta` family's implicit anchor:
// given mu, q = delta+1 and tau, find p = gamma with I_mu(p,q) = tau.
//
// I_mu(p,q) is strictly decreasing in p, with limits 1 as p -> 0+ and 0
// as p -> inf, so a root always exists for any tau in (0,1).  (The
// delta-solve has no such guarantee -- it needs tau > mu^gamma -- which
// is why gamma is the only admissible anchor for this family; SPEC 1.4.)
//
// Bracket by doubling on the log scale, then bisect.  Bisection rather
// than Newton because this runs once per observation per tape pass and
// robustness matters more than the handful of iterations saved.
// ---------------------------------------------------------------------
inline double gamma_solve_double(double mu, double q, double tau) {
  if (!(mu > 0.0 && mu < 1.0) || !(q > 0.0) || !(tau > 0.0 && tau < 1.0))
    return std::numeric_limits<double>::quiet_NaN();

  double lo = 1e-8, hi = 1e8;
  // Rf_pbeta(x, a, b, lower_tail, log_p)
  double flo = Rf_pbeta(mu, lo, q, 1, 0) - tau;   // -> 1 - tau > 0
  if (flo < 0.0)
    return std::numeric_limits<double>::quiet_NaN();

  // The root grows like 1/(1 - mu), and clamp01 only holds mu at 1 - eps_mu,
  // so a fixed upper end is reachable rather than generous: at mu = 1 - 1e-8
  // with tau = 0.05 the root is 3.0e8, past a bracket stopping at 1e8. A NaN
  // there is not local to the observation -- ATOMIC_REVERSE then evaluates
  // ibeta_deriv at a NaN shape and the whole gradient follows. Let the bracket
  // follow the root instead.
  double fhi = Rf_pbeta(mu, hi, q, 1, 0) - tau;
  while (fhi > 0.0 && hi < 1e300) {
    hi *= 16.0;
    fhi = Rf_pbeta(mu, hi, q, 1, 0) - tau;
  }
  if (fhi > 0.0)
    return std::numeric_limits<double>::quiet_NaN();

  for (int it = 0; it < 200; it++) {
    double mid = std::sqrt(lo * hi);                   // geometric bisection
    double fm  = Rf_pbeta(mu, mid, q, 1, 0) - tau;
    if (fm > 0.0) { lo = mid; } else { hi = mid; }
    if (hi / lo - 1.0 < 1e-14) break;
  }
  return std::sqrt(lo * hi);
}

}  // namespace gkwq

// =====================================================================
//  Atomic 1:  qbeta_safe(tau, p, q) -> z with I_z(p,q) = tau
//
//  Value from R's qbeta.  Derivatives by the implicit function theorem
//  on H(z,p,q) = I_z(p,q) - tau:
//      dz/dtau = 1 / f(z)
//      dz/dp   = -(dI/dp) / f(z)
//      dz/dq   = -(dI/dq) / f(z)
//  with f the Beta(p,q) density and dI/dp, dI/dq from our own series --
//  never from toms708.
// =====================================================================
TMB_ATOMIC_STATIC_FUNCTION(
    // ATOMIC_NAME
    qbeta_safe
    ,
    // INPUT_DIM
    3
    ,
    // ATOMIC_DOUBLE
    ty[0] = Rf_qbeta(tx[0], tx[1], tx[2], 1, 0);
    ,
    // ATOMIC_REVERSE  (locals prefixed: the macro's own reverse() already
    // has parameters named p and q)
    Type z_   = ty[0];
    if (asDouble(z_) <= 0.0 || asDouble(z_) >= 1.0) {
      // Rf_qbeta underflowed to 0 or rounded to 1; downstream pos_clamp/neg_clamp
      // zeros the sensitivity anyway, whereas log(0) would produce 0*(-Inf)=NaN.
      px[0] = Type(0.0);
      px[1] = Type(0.0);
      px[2] = Type(0.0);
    } else {
      Type sh1_ = tx[1];
      Type sh2_ = tx[2];
      Type Up_;
      Type Uq_;
      Type peff_;
      Type c_;
      gkwq::ibeta_deriv_scaled(z_, sh1_, sh2_, Up_, Uq_, peff_, c_);
      Type inv_f_ = exp(-gkwq::log_dbeta_(z_, sh1_, sh2_));
      px[0] =  inv_f_ * py[0];
      px[1] = -c_ * Up_ * py[0];
      px[2] = -c_ * Uq_ * py[0];
    }
)

// =====================================================================
//  Atomic 2:  gamma_solve(mu, q, tau) -> p with I_mu(p,q) = tau
//
//  The implicit anchor of the `beta` family.  Same implicit function
//  theorem, differentiated the other way round:
//      dp/dmu  = -f(mu) / (dI/dp)  = -(peff / (mu*(1-mu))) / Up
//      dp/dq   = -(dI/dq) / (dI/dp) = -Uq / Up
//      dp/dtau =  1 / (dI/dp)       =  exp(-L_eff) / Up
// =====================================================================
TMB_ATOMIC_STATIC_FUNCTION(
    // ATOMIC_NAME
    gamma_solve
    ,
    // INPUT_DIM
    3
    ,
    // ATOMIC_DOUBLE
    ty[0] = gkwq::gamma_solve_double(tx[0], tx[1], tx[2]);
    ,
    // ATOMIC_REVERSE  (see note above on local names)
    Type mu_  = tx[0];
    Type sh2_ = tx[1];
    Type sh1_ = ty[0];
    Type Up_;
    Type Uq_;
    Type peff_;
    Type c_;
    gkwq::ibeta_deriv_scaled(mu_, sh1_, sh2_, Up_, Uq_, peff_, c_);
    Type Leff_ = sh1_ * log(mu_) + sh2_ * log(Type(1.0) - mu_)
               - log(peff_) - gkwq::lbeta_(sh1_, sh2_);
    px[0] = -(peff_ / (mu_ * (Type(1.0) - mu_))) / Up_ * py[0];
    px[1] = -(Uq_ / Up_) * py[0];
    px[2] =  exp(-Leff_) / Up_ * py[0];
)

#endif  // GKWQ_ATOMIC_HPP
