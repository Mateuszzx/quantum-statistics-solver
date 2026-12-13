/**
 * @file nflb.cpp
 * @brief Implementation of the Non-Fermi-Liquid with Boltzmann (NFLB) distribution.
 */

#include "qss/distributions.hpp"
#include "qss/types.hpp"
#include <cmath>
#include <limits>

namespace qss::detail
{

// ---- Non-Fermi-Liquid (NFLB) ----
// For x = beta*(e_k - mu):
//   f(x) = (e^x - sqrt(e^{2x} + 8 e^x) + 8) / (2e^x + 166)
// Saturation: x >> 0  -> 0,  x << 0 -> 1/2

namespace
{
/**
 * @brief Core calculation for Non-Fermi-Liquid distribution.
 *
 * Computes the distribution function derived from a specific spin-liquid ansatz:
 * \f[
 * f(x) = \frac{e^x - \sqrt{e^{2x} + 8e^x} + 8}{2e^x + 16}
 * \f]
 * where \f$ x = \beta(E - \mu) \f$.
 *
 * @param x Scaled energy difference \f$ \beta(E - \mu) \f$.
 * @return double Distribution value in [0, 0.5].
 */
inline double nflb_from_x(double x) noexcept
{
    if (x > UP_EXP_LIMIT)
        return 0.0;
    if (x < DOWN_EXP_LIMIT)
        return 0.5;

    const double ex = std::exp(x);
    const double num = -std::sqrt(ex * ex + 8.0 * ex);
    const double den = ex + 8.0;
    return num / (2*den) + 1.0 / 2.0;
}

// n_k = n_{k,up} + n_{k,down},  e_{k,sigma} = e_k + spin_shift * delta.
// (1 - n_k)^2 n_k / [n_{k,sigma}^2 (1 - n_{k,sigma})] = exp((e_{k,sigma} - mu)/kBT).
//
// Let u and v be the occupations at e_k - |delta| and e_k + |delta|.
// x_lower = (e_k - mu - abs(delta))/kBT, x_upper = (e_k - mu + abs(delta))/kBT.
// exp(x_lower) u^2(1-u) = exp(x_upper) v^2(1-v) = (u+v)(1-u-v)^2.
// With a = exp(-|delta|/kBT) and v/u = a(1+aw)/(1+w), we get
// exp(x_lower) w[1+(1+a)w][2+(1+a)w] = 1+a+(1+a^2)w.
inline double nflb_from_field(double x_lower, double signed_d) noexcept
{
    const double a = std::exp(-std::abs(signed_d));

    // Set w = s*y/t with exp(x_lower)*s = t^2. Bisect on y in [0, 1].
    const double s = x_lower > 0.0 ? std::exp(-x_lower) : 1.0;
    const double t = x_lower < 0.0 ? std::exp(0.5 * x_lower) : 1.0;
    const double b = (1.0 + a) * s;
    const double rhs_offset = (1.0 + a) * t;
    const double rhs_slope = (1.0 + a * a) * s;

    double left = 0.0;
    double right = 1.0;
    for (int i = 0; i < 64; ++i)
    {
        const double mid = 0.5 * (left + right);
        if (mid == left || mid == right)
            break;

        const double lhs = mid * (t + b * mid) * (2.0 * t + b * mid);
        const double rhs = rhs_offset + rhs_slope * mid;
        if (lhs < rhs)
            left = mid;
        else
            right = mid;
    }

    // p = t*w, z = (1+a*w)/(1+w). Normalize the three weights.
    const double p = s * (0.5 * (left + right));
    const double z = (t + a * p) / (t + p);
    const double lower = p * (1.0 + z);
    const double upper = lower * a * z;
    const double empty = t * z;
    return (signed_d < 0.0 ? lower : upper) / (lower + upper + empty);
}
} // namespace

double nflb_distribution(double e_k, double mu, double kBT, double delta, int spin_shift) noexcept
{
    const double shift = spin_shift * delta;
    if (shift == 0.0)
        return nflb_from_x((e_k - mu) / kBT);

    if (!(kBT > 0.0) || !std::isfinite(kBT) || !std::isfinite(shift)
        || !std::isfinite(e_k) || !std::isfinite(mu))
        return std::numeric_limits<double>::quiet_NaN();

    return nflb_from_field((e_k - mu - std::abs(shift)) / kBT, shift / kBT);
}

} // namespace qss::detail
