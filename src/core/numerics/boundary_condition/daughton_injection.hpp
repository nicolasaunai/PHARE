#ifndef PHARE_CORE_NUMERICS_BOUNDARY_CONDITION_DAUGHTON_INJECTION_HPP
#define PHARE_CORE_NUMERICS_BOUNDARY_CONDITION_DAUGHTON_INJECTION_HPP

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>

/**
 * @file
 * The pieces of the Daughton, Scudder & Karimabadi 2006 injection at an open face (Phys. Plasmas
 * 13, 072101, Sec. II.A), as pure functions: no patch, no particle array, no random generator.
 * The condition that uses them (step 3 of the plan) holds the per-node state and the random
 * numbers. Ported from the Python sandbox ~/Documents/daughton_sandbox_2d/dsb2d.py, where each
 * piece was tested (runs 1 to 8).
 *
 * One face node, once per step:
 *
 *     particles near the face + ghost layer ──► 10 sums (Sums) at the face node and node 1
 *       ──► normalBlend + faceSmooth (box9: ¾ ¼ along the normal, ¼ ½ ¼ along the face)
 *       ──► relax  (Eq. 5, memory tau_R)
 *       ──► toMoments: n, U, P
 *       ──► inwardFlux (Eq. 7) ──► expectedCount, InjectionCounter (Eq. 8: whole particles,
 *           the remainder kept for the next step)
 *       ──► crossingVelocity (Eqs. 9, 11, 13) ──► startPosition (outside the face, where the
 *           particle was at the start of the step: PHARE's push brings it in)
 *       (maxwellianVelocity: the deposit-only ghost layer beyond the face)
 *
 * Units: velocities as in PHARE; a particle's weight w is a density (PHARE: w = n / ppc), so
 * sums of w are densities. P is the pressure divided by the mass: P_ab / n = vth_a^2 delta_ab for
 * a Maxwellian of thermal velocity vth (standard deviation per component, as PHARE's vth).
 */
namespace PHARE::core::daughton
{
// --------------------------------------------------------------------------- the 10 sums

//! index of the symmetric pair (a, b) in the 6 second moments: xx, xy, xz, yy, yz, zz
constexpr std::size_t pairIndex(std::size_t const a, std::size_t const b)
{
    constexpr std::array<std::array<std::size_t, 3>, 3> index{{{0, 1, 2}, {1, 3, 4}, {2, 4, 5}}};
    return index[a][b];
}


/**
 * @brief The 10 sums of a population at one node: S0 = sum of w, S1_a = sum of w v_a,
 * S2_ab = sum of w v_a v_b (each term times the particle's shape weight at the node).
 *
 * Relaxing and averaging are done on these sums, never on n, U, P: relaxing n, U, T separately
 * cooled the plasma by 9 to 39 % in the sandbox (run 1). The sums are linear in the particles.
 */
struct Sums
{
    double s0 = 0.;
    std::array<double, 3> s1{};
    std::array<double, 6> s2{};

    Sums& operator+=(Sums const& other)
    {
        s0 += other.s0;
        for (std::size_t a = 0; a < 3; ++a)
            s1[a] += other.s1[a];
        for (std::size_t k = 0; k < 6; ++k)
            s2[k] += other.s2[k];
        return *this;
    }

    Sums& operator*=(double const factor)
    {
        s0 *= factor;
        for (auto& s : s1)
            s *= factor;
        for (auto& s : s2)
            s *= factor;
        return *this;
    }

    friend Sums operator+(Sums lhs, Sums const& rhs) { return lhs += rhs; }
    friend Sums operator*(double const factor, Sums sums) { return sums *= factor; }
    friend Sums operator-(Sums lhs, Sums const& rhs) { return lhs += (-1.) * rhs; }

    //! add one particle of weight @p w (already times its shape weight) and velocity @p v
    void add(double const w, std::array<double, 3> const& v)
    {
        s0 += w;
        for (std::size_t a = 0; a < 3; ++a)
        {
            s1[a] += w * v[a];
            for (std::size_t b = a; b < 3; ++b)
                s2[pairIndex(a, b)] += w * v[a] * v[b];
        }
    }
};


//! n, U, P of a node: n = S0, U = S1 / S0, P = S2 - S1 S1 / S0 (pressure over mass)
struct Moments
{
    double n = 0.;
    std::array<double, 3> U{};
    std::array<double, 6> P{};
};


/** @brief n, U, P from the sums. An empty node (S0 <= 0) gives n = S0, U = 0, P = 0. */
inline Moments toMoments(Sums const& sums)
{
    Moments m;
    m.n = sums.s0;
    if (sums.s0 <= 0.)
        return m;
    for (std::size_t a = 0; a < 3; ++a)
        m.U[a] = sums.s1[a] / sums.s0;
    for (std::size_t a = 0; a < 3; ++a)
        for (std::size_t b = a; b < 3; ++b)
            m.P[pairIndex(a, b)] = sums.s2[pairIndex(a, b)] - sums.s1[a] * m.U[b];
    return m;
}


inline Sums toSums(Moments const& m)
{
    Sums s;
    s.s0 = m.n;
    for (std::size_t a = 0; a < 3; ++a)
    {
        s.s1[a] = m.n * m.U[a];
        for (std::size_t b = a; b < 3; ++b)
            s.s2[pairIndex(a, b)] = m.P[pairIndex(a, b)] + m.n * m.U[a] * m.U[b];
    }
    return s;
}


/**
 * @brief The sums of a drifting Maxwellian of density @p n, bulk velocity @p V and thermal
 * velocity @p Vth (standard deviation per component, as PHARE's input): a known state (tests).
 */
inline Sums maxwellianSums(double const n, std::array<double, 3> const& V,
                           std::array<double, 3> const& Vth)
{
    Moments m;
    m.n = n;
    m.U = V;
    for (std::size_t a = 0; a < 3; ++a)
        m.P[pairIndex(a, a)] = n * Vth[a] * Vth[a];
    return toSums(m);
}


/**
 * @brief Floors before the flux and the draws: n > 0 and the diagonal of P > 0, so an empty or
 * cold node injects (almost) nothing instead of dividing by zero.
 */
inline Moments safe(Moments m)
{
    constexpr double floor = 1e-12;
    m.n = std::max(m.n, floor);
    for (std::size_t a = 0; a < 3; ++a)
        m.P[pairIndex(a, a)] = std::max(m.P[pairIndex(a, a)], floor * m.n);
    return m;
}


/**
 * @brief Can a face cell inject from @p m (before safe())? No if a value is not finite, if the
 * density is not above @p nMin, or if the velocity covariance P / n is not clearly positive
 * definite: det of the correlation matrix (C_ab / sqrt(C_aa C_bb)) not above @p minCorrDet.
 *
 * Why (2026-12-01): a node that holds only a few particles of a population (one far from its own
 * Harris sheet) gives a nearly singular covariance, rank 1 with two particles. Eqs. 11 and 13 then
 * divide by ~0 and draw tangents of ~10^3 vth (a particle moved 2 cells in one step and stopped
 * the run). The time filter only hid it by mixing in older steps; with tau_R = 0 it came after 38
 * iterations. Such a node has no reliable state to continue outside: it injects nothing.
 */
inline bool usable(Moments const& m, double const nMin, double const minCorrDet = 1e-6)
{
    if (!std::isfinite(m.n) or !(m.n > nMin))
        return false;
    for (auto const u : m.U)
        if (!std::isfinite(u))
            return false;
    for (auto const p : m.P)
        if (!std::isfinite(p))
            return false;
    std::array<double, 3> d;
    for (std::size_t a = 0; a < 3; ++a)
    {
        d[a] = m.P[pairIndex(a, a)];
        if (!(d[a] > 0.))
            return false;
    }
    auto const r = [&](std::size_t const a, std::size_t const b) {
        return m.P[pairIndex(a, b)] / std::sqrt(d[a] * d[b]);
    };
    double const r01 = r(0, 1), r02 = r(0, 2), r12 = r(1, 2);
    double const det = 1. + 2. * r01 * r02 * r12 - r01 * r01 - r02 * r02 - r12 * r12;
    return det > minCorrDet;
}


// --------------------------------------------------------------------------- filters

/**
 * @brief The paper's 9-point filter, part along the normal, centred on the face node (node 0,
 * completed by the ghost layer), with the missing node -1 set equal to node 0 (zero normal
 * gradient): (1/4 + 1/2) node 0 + 1/4 node 1.
 */
inline Sums normalBlend(Sums const& node0, Sums const& node1)
{
    return 0.75 * node0 + 0.25 * node1;
}


/** @brief The paper's 9-point filter, part along the face: (1/4, 1/2, 1/4) over 3 nodes. */
inline Sums faceSmooth(Sums const& before, Sums const& centre, Sums const& after)
{
    return 0.25 * before + 0.5 * centre + 0.25 * after;
}


/**
 * @brief The fraction 1 - exp(-dt / tau) that a relaxation of memory @p tau takes in one step of
 * @p dt. tau = 0 gives 1 (no memory); tau = +infinity gives 0 (the state is held).
 */
inline double relaxFraction(double const dt, double const tau)
{
    if (tau <= 0.)
        return 1.;
    if (std::isinf(tau))
        return 0.;
    return -std::expm1(-dt / tau);
}


/** @brief Eq. 5 with a time: state <- R measured + (1 - R) state, R = relaxFraction(dt, tau_R).
 * For the sums, or any value with + and a product by a double (the open face's W). */
template<typename State>
State relax(State const& state, State const& measured, double const R)
{
    return R * measured + (1. - R) * state;
}


// --------------------------------------------------------------------------- special functions

/** @brief exp(z^2) erfc(z) for z >= 0, with no overflow for large z. */
inline double erfcx(double const z)
{
    if (z < 25.)
        return std::exp(z * z) * std::erfc(z);
    // asymptotic series, error < 1e-16 for z >= 25
    double sum = 1., term = 1.;
    double const inv2z2 = 1. / (2. * z * z);
    for (int k = 1; k < 9; ++k)
    {
        term *= -(2 * k - 1) * inv2z2;
        sum += term;
    }
    return sum / (z * std::sqrt(M_PI));
}


/**
 * @brief log Q, with Q = integral from y to infinity of y' exp(-(y' - a)^2) dy' and z = y - a,
 * y >= 0: Q = exp(-z^2) / 2 + (sqrt(pi) / 2) a erfc(z).
 *
 * z >= 0: written as exp(-z^2) [1/2 + (sqrt(pi)/2) a erfcx(z)], so it does not underflow far in
 * the tail. z < 0 happens only when a > 0: both terms are then positive.
 */
inline double logQ(double const z, double const a)
{
    double const halfSqrtPi = 0.5 * std::sqrt(M_PI);
    if (z >= 0.)
    {
        double const h = 0.5 + halfSqrtPi * a * erfcx(z);
        return -z * z + std::log(std::max(h, std::numeric_limits<double>::min()));
    }
    return std::log(0.5 * std::exp(-z * z) + halfSqrtPi * a * std::erfc(z));
}


// --------------------------------------------------------------------------- Eqs. 7, 9, 11, 13

/**
 * @brief Eq. 7: the number of particles per unit area and time that a drifting Maxwellian sends
 * through the face, inward.
 *
 * Gamma = n Vt / sqrt(pi) T(a), a = Uin / Vt, Vt = sqrt(2 P_nn / n), T(a) = Q(y = 0), where Uin is
 * the drift toward the inside and P_nn the pressure along the normal. At rest:
 * Gamma = n vth / sqrt(2 pi). For a fast inward drift: Gamma -> n Uin.
 */
inline double inwardFlux(double const n, double const Uin, double const Vt)
{
    double const a = Uin / Vt;
    return n * Vt / std::sqrt(M_PI) * std::exp(logQ(-a, a));
}


/**
 * @brief Eq. 9: the speed along the normal of a particle that crosses the face inward, drawn
 * from the flux-weighted inward half: pdf(y) ~ y exp(-(y - a)^2), y = speed / Vt, a = Uin / Vt.
 *
 * Solves Q(y) / Q(0) = 1 - u for @p u uniform in [0, 1): bisection on [0, max(a, 0) + 10], then
 * Newton steps kept inside the bracket. The number of iterations is fixed, so it cannot loop
 * for ever (Hybrid-VPIC's sampler can, for a large drift). Returns the speed (>= 0).
 */
inline double inwardSpeed(double const Uin, double const Vt, double const u)
{
    constexpr int nBisect = 30;
    constexpr int nNewton = 4;

    double const a      = Uin / Vt;
    double const target = logQ(-a, a) + std::log1p(-u);
    double lo = 0., hi = std::max(a, 0.) + 10.;
    for (int i = 0; i < nBisect; ++i)
    {
        double const mid = 0.5 * (lo + hi);
        if (logQ(mid - a, a) > target) // Q(mid) too big: the answer is right of mid
            lo = mid;
        else
            hi = mid;
    }
    double y = 0.5 * (lo + hi);
    for (int i = 0; i < nNewton; ++i)
    {
        double const lq = logQ(y - a, a);
        double const f  = lq - target;
        if (f > 0.)
            lo = y;
        else
            hi = y;
        double const slope = -y * std::exp(-(y - a) * (y - a) - lq); // d log Q / dy
        double const next  = y - f / slope;
        y = (std::isfinite(next) and next >= lo and next <= hi) ? next : 0.5 * (lo + hi);
    }
    return y * Vt;
}


/**
 * @brief Eqs. 11, 13: the two tangent components of a velocity, given its normal component
 * @p vn, from the drifting Maxwellian @p m conditioned on it.
 *
 * First tangent t1 = normal + 1 given the normal (Eq. 11), second t2 = normal + 2 given both
 * (Eq. 13), cyclic, so a full pressure tensor (off-diagonal terms) is kept. With A the 2x2
 * covariance of (normal, t1) and c the covariances of t2 with them, t2 has the mean
 * U_t2 + c^T A^-1 d and the variance c22 - c^T A^-1 c.
 *
 * @param z1, z2 standard normal numbers.
 */
inline std::array<double, 3> withTangents(Moments const& m, std::size_t const normal,
                                          double const vn, double const z1, double const z2)
{
    std::size_t const t1 = (normal + 1) % 3;
    std::size_t const t2 = (normal + 2) % 3;
    auto const C         = [&](std::size_t const a, std::size_t const b) {
        return m.P[pairIndex(a, b)] / m.n; // covariance of the velocities
    };
    double const cnn = C(normal, normal), cn1 = C(normal, t1), cn2 = C(normal, t2);
    double const c11 = C(t1, t1), c12 = C(t1, t2), c22 = C(t2, t2);

    std::array<double, 3> v{};
    v[normal]       = vn;
    double const dn = vn - m.U[normal];

    // Eq. 11
    double const var1 = std::max(c11 - cn1 * cn1 / cnn, 0.);
    v[t1]             = m.U[t1] + dn * cn1 / cnn + std::sqrt(var1) * z1;
    double const d1   = v[t1] - m.U[t1];

    // Eq. 13
    double const detA = std::max(cnn * c11 - cn1 * cn1, std::numeric_limits<double>::min());
    double const k_n  = (c11 * cn2 - cn1 * c12) / detA; // (A^-1 c)_normal
    double const k_1  = (cnn * c12 - cn1 * cn2) / detA; // (A^-1 c)_t1
    double const var2 = std::max(c22 - (cn2 * k_n + c12 * k_1), 0.);
    v[t2]             = m.U[t2] + k_n * dn + k_1 * d1 + std::sqrt(var2) * z2;

    return v;
}


/**
 * @brief The velocity of a particle that crosses the face inward (Eqs. 9, 11, 13), drawn from the
 * drifting Maxwellian @p m: the normal component from the flux-weighted half (Eq. 9), the
 * tangents from the Maxwellian conditioned on it (withTangents).
 *
 * @param m the node's n, U, P (after safe()).
 * @param normal the direction of the face's normal: 0, 1 or 2 (x, y, z).
 * @param inward +1 if the inside is toward larger coordinates (a lower face), -1 otherwise.
 * @param u uniform in [0, 1): the normal speed (Eq. 9).
 * @param z1, z2 standard normal numbers: the two tangents (Eqs. 11, 13).
 */
inline std::array<double, 3> crossingVelocity(Moments const& m, std::size_t const normal,
                                              double const inward, double const u,
                                              double const z1, double const z2)
{
    double const Vt  = std::sqrt(2. * m.P[pairIndex(normal, normal)] / m.n);
    double const Uin = inward * m.U[normal];
    return withTangents(m, normal, inward * inwardSpeed(Uin, Vt, u), z1, z2);
}


/**
 * @brief A velocity of the full drifting Maxwellian @p m (no flux weight): the particles of the
 * deposit-only ghost layer, which only fill the outer half of the face node.
 *
 * @param zn, z1, z2 standard normal numbers.
 */
inline std::array<double, 3> maxwellianVelocity(Moments const& m, std::size_t const normal,
                                                double const zn, double const z1, double const z2)
{
    double const vn = m.U[normal] + std::sqrt(m.P[pairIndex(normal, normal)] / m.n) * zn;
    return withTangents(m, normal, vn, z1, z2);
}


// --------------------------------------------------------------------------- Eq. 8, the count

/**
 * @brief Eq. 8: how many particles of weight @p weight come in through one face node in a step.
 *
 * A particle of weight w is a density: in a cell of volume V it stands for w V physical
 * particles. The face of that cell has area V / dxNormal, and Gamma dt of them cross each unit
 * of area: Gamma dt (V / dxNormal) / (w V) = Gamma dt / (w dxNormal).
 */
inline double expectedCount(double const flux, double const dt, double const dxNormal,
                            double const weight)
{
    return flux * dt / (weight * dxNormal);
}


/**
 * @brief Eq. 8's accumulator: whole particles now, the fraction kept for the next steps.
 *
 * With an expected count of 0.3 per step, the steps give 0, 0, 0, 1, 0, 0, 1, ...: over many
 * steps the count is exact, not Poisson-noisy (the reason the counter was chosen, run 8).
 */
struct InjectionCounter
{
    double remainder = 0.; //!< in [0, 1) between steps

    std::uint64_t take(double const expected)
    {
        remainder += std::max(expected, 0.);
        double const whole = std::floor(remainder);
        remainder -= whole;
        return static_cast<std::uint64_t>(whole);
    }
};


// --------------------------------------------------------------------------- where it starts

/**
 * @brief Entry b): where a new particle is at the start of the step, so that PHARE's own push
 * brings it in.
 *
 * It crosses the face at @p crossing at the time t_n + (1 - r) dt, so it spends the fraction
 * @p r of the step inside. At the start of the step it was at crossing - v (1 - r) dt, outside
 * the face (for the inward velocity of crossingVelocity). Straight line: in a field, the error
 * on where it ends is of order dt^2.
 *
 * @param crossing the point of the face where it crosses (physical coordinates).
 * @param v its velocity (only the first dim components move it).
 * @param r uniform in [0, 1).
 */
template<std::size_t dim>
std::array<double, dim> startPosition(std::array<double, dim> const& crossing,
                                      std::array<double, 3> const& v, double const r,
                                      double const dt)
{
    std::array<double, dim> x;
    for (std::size_t i = 0; i < dim; ++i)
        x[i] = crossing[i] - v[i] * (1. - r) * dt;
    return x;
}


/**
 * @brief Offset, in cells, of a point drawn along the face with the order-1 shape (a hat on
 * [-1, 1]) around a node: the sum of two uniforms in [0, 1), minus 1.
 *
 * The fit gives one state per node; spreading each node's particles with the same hat as
 * PHARE's order-1 deposit makes the injected profile the linear interpolation of the node values.
 */
inline double hatOffset(double const r1, double const r2)
{
    return r1 + r2 - 1.;
}

} // namespace PHARE::core::daughton

#endif // PHARE_CORE_NUMERICS_BOUNDARY_CONDITION_DAUGHTON_INJECTION_HPP
