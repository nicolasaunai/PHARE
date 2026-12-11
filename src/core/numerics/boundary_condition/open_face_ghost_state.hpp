#ifndef PHARE_CORE_NUMERICS_BOUNDARY_CONDITION_OPEN_FACE_GHOST_STATE_HPP
#define PHARE_CORE_NUMERICS_BOUNDARY_CONDITION_OPEN_FACE_GHOST_STATE_HPP

#include "core/data/grid/gridlayoutdefs.hpp"
#include "core/numerics/boundary_condition/daughton_injection.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <iterator>
#include <optional>
#include <span>
#include <vector>

/**
 * @file
 * The ghost state of an open face: the inside state (fitted from the particles near the face)
 * plus one incoming fast wave of amplitude a, the same for every population (PLAN_v4 section 3,
 * IMPL_SPEC_v1 section 1.3). The particles alone carry the wave: the ghost B stays a plain
 * mirror, since a B_t scaled by (1 + a) with B_n != 0 is a current sheet on the face whose Hall
 * field rotates B_t in the last cell. The wave's B forms inside, from E_t = -(Ve x B)_t.
 *
 * Convention relied on (daughton_injection.hpp): daughton::Moments holds, per population, the
 * number density n, the bulk velocity U and P, the PRESSURE DIVIDED BY THE MASS (P_ab = sum of
 * w (v_a - U_a)(v_b - U_b)), so the pressure of a population of mass m is m P and its velocity
 * covariance is P / n. Moments are given in the same units as B (B^2 / 2 is a pressure).
 */
namespace PHARE::core
{
//! below this density a population has no state to continue outside (as in the Daughton condition)
inline constexpr double openFaceDensityMin = 1e-6;

//! k, the share of the gap W - w the wave closes: at a free end (W - w = 2 rho cf u_inc) a wave
//! of amplitude u_inc / cf comes in, the amplitude of the inverted reflection it cancels
inline constexpr double openFaceWaveGain = 0.5;


struct OpenFaceOptions
{
    double stiffness;        //!< r: how fast the box is pulled to the reference, 0 = mirror
    double totalPressureRef; //!< P_tot,ref; the normal stress reference is P_tot,ref - Bn^2 / 2
    double maxAmplitude = 0.2;
    double fitMemory    = 0.; //!< tau of the time filter, 0 = none
    double waveMemory   = 0.; //!< time over which W forgets the incoming wave, 0 = W is W_target
};


//! n, U, P / m of one population at a face node, and its mass
struct PopulationFit
{
    daughton::Moments moments;
    double mass;
};


struct FaceNodeInput
{
    std::span<PopulationFit const> populations;
    double Bt2;         //!< square of the tangential magnetic field at the face node
    double Bn2;         //!< square of the normal magnetic field
    double Pe;          //!< electron pressure
    Side side;          //!< Upper: the box is below the face along the normal, Lower: above
    std::size_t normal; //!< direction of the face's normal: 0, 1 or 2
};


//! the incoming fast wave a ghost state carries (faceNodeWave, ghostStateWith)
struct FaceNodeWave
{
    double a  = 0.; //!< amplitude, clamped
    double cf = 0.; //!< fast speed, 0 where the node has no wave
};


struct FaceNodeGhost
{
    double a  = 0.;                             //!< amplitude of the incoming fast wave
    double cf = 0.;                             //!< fast speed
    std::vector<daughton::Moments> populations; //!< n_g, U_g, P_g of each population
};


namespace open_face_detail
{
    //! smallest determinant of the velocity correlation matrix a draw accepts (daughton::usable's)
    inline constexpr double minCorrelationDeterminant = 1e-6;

    //! the off-diagonal pairs (a, b) of a velocity covariance
    inline constexpr std::array<std::array<std::size_t, 2>, 3> crossPairs{{{0, 1}, {0, 2}, {1, 2}}};


    inline bool isFinite(daughton::Moments const& moments)
    {
        auto const finite = [](double const value) { return std::isfinite(value); };
        return std::isfinite(moments.n) and std::ranges::all_of(moments.U, finite)
               and std::ranges::all_of(moments.P, finite);
    }

    //! is there a population to continue outside: finite values, a density above the floor
    inline bool isPresent(daughton::Moments const& moments)
    {
        return isFinite(moments) and moments.n > openFaceDensityMin;
    }


    //! det of the correlation matrix P_ab / sqrt(P_aa P_bb); no correlation with a variance of 0
    inline double correlationDeterminant(daughton::Moments const& moments)
    {
        using daughton::pairIndex;
        auto const& P = moments.P;
        std::array<double, crossPairs.size()> correlation{};
        std::ranges::transform(crossPairs, correlation.begin(), [&](auto const& pair) {
            auto const [a, b]  = pair;
            double const scale = std::sqrt(P[pairIndex(a, a)] * P[pairIndex(b, b)]);
            return scale > 0. ? P[pairIndex(a, b)] / scale : 0.;
        });
        auto const [r01, r02, r12] = correlation;
        return 1. + 2. * r01 * r02 * r12 - r01 * r01 - r02 * r02 - r12 * r12;
    }


    //! P made positive semi-definite where rounding broke it: variances not below 0 and
    //! |P_ab| <= sqrt(P_aa P_bb), so no correlation with a variance of 0
    inline daughton::Moments withBoundedCovariance(daughton::Moments moments)
    {
        using daughton::pairIndex;
        auto& P = moments.P;
        for (std::size_t axis = 0; axis < 3; ++axis)
            P[pairIndex(axis, axis)] = std::max(P[pairIndex(axis, axis)], 0.);
        for (auto const& [a, b] : crossPairs)
        {
            double const bound = std::sqrt(P[pairIndex(a, a)] * P[pairIndex(b, b)]);
            P[pairIndex(a, b)] = std::clamp(P[pairIndex(a, b)], -bound, bound);
        }
        return moments;
    }


    //! the correlations multiplied by @p shrink, the variances kept
    inline daughton::Moments withCorrelationsShrunk(daughton::Moments moments, double const shrink)
    {
        for (auto const& [a, b] : crossPairs)
            moments.P[daughton::pairIndex(a, b)] *= shrink;
        return moments;
    }


    /**
     * @brief The covariance made drawable: bounded, then its correlations shrunk, as little as
     * possible, until their determinant passes minCorrelationDeterminant.
     *
     * Shrinking by s moves the eigenvalues lambda >= -1 of a correlation matrix whose terms are
     * within +-1 to 1 - s + s lambda >= 1 - 2 s: s = 1/4 always passes (det >= 1/8).
     */
    inline daughton::Moments withDrawableCovariance(daughton::Moments const& moments)
    {
        auto const bounded = withBoundedCovariance(moments);
        for (double const shrink : {1., 0.99, 0.9, 0.5, 0.25})
            if (auto const shrunk = withCorrelationsShrunk(bounded, shrink);
                correlationDeterminant(shrunk) > minCorrelationDeterminant)
                return shrunk;
        return withCorrelationsShrunk(bounded, 0.);
    }


    using Matrix3 = std::array<std::array<double, 3>, 3>;

    /**
     * @brief The lower triangular L with C = L L^T, for a positive semi-definite C. A pivot of 0
     * (a variance of 0, or a direction fixed by the ones before) leaves its column empty: nothing
     * is drawn along it, instead of a division by 0.
     */
    inline Matrix3 choleskyFactor(Matrix3 const& C)
    {
        Matrix3 L{};
        for (std::size_t row = 0; row < 3; ++row)
            for (std::size_t column = 0; column <= row; ++column)
            {
                double residual = C[row][column];
                for (std::size_t earlier = 0; earlier < column; ++earlier)
                    residual -= L[row][earlier] * L[column][earlier];

                double const pivot = L[column][column];
                if (row == column)
                    L[row][column] = std::sqrt(std::max(residual, 0.));
                else
                    L[row][column] = pivot > 0. ? residual / pivot : 0.;
            }
        return L;
    }
} // namespace open_face_detail


/**
 * @brief The state a population is drawn from at an open face, or nothing if no population is
 * there to continue outside: a value that is not finite, or a density not above
 * openFaceDensityMin.
 *
 * n and U are kept as they are. Only the velocity covariance P / n is regularised, so that it can
 * be drawn (ghostVelocity): a negative variance (rounding) becomes 0, a correlation beyond +-1 is
 * bounded, and a nearly singular correlation matrix is shrunk toward none until its determinant
 * passes daughton::usable's bound. A cold population (P = 0) stays cold: it is drawn as a beam.
 *
 * Why: a cold population (a beam) or a thin one (a few particles: a nearly singular covariance)
 * must keep its density in the ghost state. Dropped, it leaves its half of the face node empty,
 * the failure an open face is there to avoid. Only the shape of its distribution is approximated.
 */
inline std::optional<daughton::Moments> drawableState(daughton::Moments const& moments)
{
    using namespace open_face_detail;
    if (!isPresent(moments))
        return std::nullopt;
    return withDrawableCovariance(moments);
}


/**
 * @brief A velocity drawn from the Gaussian of @p drawable (a drawableState): v = U + L z, with
 * C = L L^T the velocity covariance P / n ordered normal, normal + 1, normal + 2. That is
 * daughton::maxwellianVelocity's order: for a covariance with no variance of 0 it gives the same
 * velocity for the same z (the normal drawn first, the tangents conditioned on it).
 *
 * A variance of 0 gives exactly U along its axis: a cold population is drawn as a beam, where
 * maxwellianVelocity would divide by 0.
 *
 * @param standardNormals z: three standard normal numbers, the one along the normal first.
 */
inline std::array<double, 3> ghostVelocity(daughton::Moments const& drawable,
                                           std::size_t const normal,
                                           std::array<double, 3> const& standardNormals)
{
    using daughton::pairIndex;
    std::array<std::size_t, 3> const axes{normal, (normal + 1) % 3, (normal + 2) % 3};

    open_face_detail::Matrix3 C{};
    for (std::size_t row = 0; row < 3; ++row)
        for (std::size_t column = 0; column < 3; ++column)
            C[row][column] = drawable.P[pairIndex(axes[row], axes[column])] / drawable.n;
    auto const L = open_face_detail::choleskyFactor(C);

    auto velocity = drawable.U;
    for (std::size_t row = 0; row < 3; ++row)
        for (std::size_t column = 0; column <= row; ++column)
            velocity[axes[row]] += L[row][column] * standardNormals[column];
    return velocity;
}


namespace open_face_detail
{
    //! what the populations make together: mass density, bulk velocity, normal ion pressure
    struct Bulk
    {
        double rho = 0.;
        std::array<double, 3> u{};
        double Pinn = 0.;
    };


    //! a population at the face node: its drawable state if it is there, and its mass
    struct PopulationState
    {
        std::optional<daughton::Moments> drawable;
        double mass;
    };

    inline std::vector<PopulationState> populationStatesOf(std::span<PopulationFit const> fits)
    {
        std::vector<PopulationState> states;
        states.reserve(fits.size());
        std::ranges::transform(fits, std::back_inserter(states), [](PopulationFit const& fit) {
            return PopulationState{drawableState(fit.moments), fit.mass};
        });
        return states;
    }


    //! the fit alone, no wave (a = 0): for a node where P_e is not known
    inline OpenFaceOptions withoutWave(OpenFaceOptions options)
    {
        options.stiffness = 0.;
        return options;
    }


    //! +1 on an upper face, -1 on a lower one: the sign of the normal pointing out of the box
    inline double outwardSign(Side const side)
    {
        return side == Side::Upper ? 1. : -1.;
    }


    //! rho = sum m n ; u = sum m n U / rho ; Pinn = sum m (P_nn + n (U_n - u_n)^2), over the
    //! populations present at the node
    inline Bulk bulkOf(std::vector<PopulationState> const& populations, std::size_t const normal)
    {
        auto const sumOver = [&](auto const& term) {
            double total = 0.;
            for (auto const& [drawable, mass] : populations)
                if (drawable)
                    total += term(*drawable, mass);
            return total;
        };

        Bulk bulk;
        bulk.rho = sumOver(
            [](daughton::Moments const& moments, double const mass) { return mass * moments.n; });
        if (!(bulk.rho > 0.))
            return Bulk{};
        for (std::size_t direction = 0; direction < 3; ++direction)
            bulk.u[direction] = sumOver([&](daughton::Moments const& moments, double const mass) {
                                    return mass * moments.n * moments.U[direction];
                                })
                                / bulk.rho;
        auto const normalNormal = daughton::pairIndex(normal, normal);
        bulk.Pinn               = sumOver([&](daughton::Moments const& moments, double const mass) {
            double const drift = moments.U[normal] - bulk.u[normal];
            return mass * (moments.P[normalNormal] + moments.n * drift * drift);
        });
        return bulk;
    }


    //! cf^2 = (3 Pinn + Pe + Bt^2) / rho, 0 where no population has a state
    inline double fastSpeedSquared(FaceNodeInput const& input, Bulk const& bulk)
    {
        return bulk.rho > 0. ? (3. * bulk.Pinn + input.Pe + input.Bt2) / bulk.rho : 0.;
    }


    //! the incoming wave of a face node, before its reference W is chosen (ghostState)
    struct IncomingWave
    {
        double w;          //!< incoming invariant Pi - rho cf un
        double pull;       //!< r (P_tot,ref - Bn^2 / 2 - Pi), 0 when r = 0
        double rhoCf2;     //!< rho cf^2
        double machFactor; //!< max(0, 1 - Mn^2)

        double Wtarget() const { return w + pull / openFaceWaveGain; }
    };

    inline IncomingWave incomingWaveOf(FaceNodeInput const& input, OpenFaceOptions const& options,
                                       Bulk const& bulk, double const cf2)
    {
        double const Pi = bulk.Pinn + input.Pe + input.Bt2 / 2;
        double const cf = std::sqrt(cf2);
        double const un = outwardSign(input.side) * bulk.u[input.normal];

        // only an outflow keeps the wave out: into the box (Mn < 0 before the max) it comes in
        double const Mn = std::max(0., un / cf);
        // no pull without stiffness: 0 times a stress that is not finite is not 0
        double const pull
            = options.stiffness == 0.
                  ? 0.
                  : options.stiffness * (options.totalPressureRef - input.Bn2 / 2 - Pi);
        return {.w          = Pi - bulk.rho * cf * un,
                .pull       = pull,
                .rhoCf2     = bulk.rho * cf2,
                .machFactor = std::max(0., 1. - Mn * Mn)};
    }


    /**
     * @brief The amplitude a, before the clamp: k (W - w) / (rho cf^2) max(0, 1 - Mn^2), written
     * (k (W - W_target) + pull) / (rho cf^2) max(0, 1 - Mn^2) so that no W given (W = W_target)
     * gives r (P_tot,ref - Bn^2 / 2 - Pi) / (rho cf^2) max(0, 1 - Mn^2) to the bit.
     */
    inline double unclampedAmplitude(IncomingWave const& wave, std::optional<double> const W,
                                     OpenFaceOptions const& options)
    {
        // the mirror whatever the inputs: 0 times a stress that is not finite is not 0
        bool const mirrors = options.stiffness == 0. and !W;
        // a reference cannot be compared with an invariant that is not finite
        bool const invariantUnknown = W and !std::isfinite(wave.w);
        if (mirrors or invariantUnknown)
            return 0.;

        double const memoryGap = W ? openFaceWaveGain * (*W - wave.Wtarget()) : 0.;
        return (memoryGap + wave.pull) / wave.rhoCf2 * wave.machFactor;
    }


    //! the population's state with one wave of amplitude a added: n, P scaled, U shifted toward
    //! the box
    inline daughton::Moments withWave(daughton::Moments state, double const a, double const cf,
                                      FaceNodeInput const& input)
    {
        state.n *= 1. + a;
        for (auto& pressureComponent : state.P)
            pressureComponent *= 1. + a;
        state.U[input.normal] -= outwardSign(input.side) * cf * a;
        return state;
    }
} // namespace open_face_detail


/**
 * @brief W_target of a face node: the value its slow reference W relaxes to (ghostState,
 * OpenFaceState). Nothing where the node has no wave: no population has a state, cf^2 is not
 * positive, or W_target is not finite (a value W must not be moved by).
 */
inline std::optional<double> waveReferenceTarget(FaceNodeInput const& input,
                                                 OpenFaceOptions const& options)
{
    using namespace open_face_detail;

    auto const bulk  = bulkOf(populationStatesOf(input.populations), input.normal);
    double const cf2 = fastSpeedSquared(input, bulk);
    if (!(cf2 > 0.))
        return std::nullopt;
    double const Wtarget = incomingWaveOf(input, options, bulk, cf2).Wtarget();
    if (!std::isfinite(Wtarget))
        return std::nullopt;
    return Wtarget;
}


/**
 * @brief The first step of ghostState: the clamped amplitude a and the fast speed cf of a face
 * node, from its own fitted state (both 0 if no population has a state or cf^2 is not positive).
 */
inline FaceNodeWave faceNodeWave(FaceNodeInput const& input, OpenFaceOptions const& options,
                                 std::optional<double> const W = std::nullopt)
{
    using namespace open_face_detail;

    auto const bulk  = bulkOf(populationStatesOf(input.populations), input.normal);
    double const cf2 = fastSpeedSquared(input, bulk);
    if (!(cf2 > 0.))
        return {};
    double const a
        = std::clamp(unclampedAmplitude(incomingWaveOf(input, options, bulk, cf2), W, options),
                     -options.maxAmplitude, options.maxAmplitude);
    return {.a = a, .cf = std::sqrt(cf2)};
}


/**
 * @brief The second step of ghostState: each population's drawableState with @p wave added
 * (n_g = (1 + a) n, U_g = U - outward cf a e_n, P_g = (1 + a) P); empty (n = 0) for a population
 * with no state. @p wave need not be the node's own: OpenFaceState gives it a smoothed a.
 */
inline FaceNodeGhost ghostStateWith(FaceNodeInput const& input, FaceNodeWave const& wave)
{
    using namespace open_face_detail;

    auto const populations = populationStatesOf(input.populations);
    FaceNodeGhost ghost{.a = wave.a, .cf = wave.cf, .populations = {}};
    ghost.populations.reserve(populations.size());
    std::ranges::transform(
        populations, std::back_inserter(ghost.populations), [&](PopulationState const& population) {
            return population.drawable ? withWave(*population.drawable, wave.a, wave.cf, input)
                                       : daughton::Moments{};
        });
    return ghost;
}


/**
 * @brief The ghost state of a face node, from the populations fitted just inside the face.
 *
 * With rho = sum m n, u the bulk velocity, un its component along the outward normal, Pinn the
 * normal ion pressure (with the relative drift of the populations), and n the normal direction:
 *
 *     Pi       = Pinn + Pe + Bt^2 / 2                     normal stress
 *     cf^2     = (3 Pinn + Pe + Bt^2) / rho               fast speed (ions: gamma = 3)
 *     w        = Pi - rho cf un                           incoming invariant
 *     W_target = w + (r / k) (P_tot,ref - Bn^2 / 2 - Pi)  no r term when r = 0; k = 1/2
 *     a        = k (W - w) / (rho cf^2)                   W: the slow reference, W_target if none
 *     a       *= max(0, 1 - Mn^2),  Mn = max(0, un / cf)   only a fast outflow keeps it out
 *     a        = clamp(a, -a_max, +a_max)
 *     n_g = (1 + a) n ;  U_g = U - outward cf a e_n ;  P_g = (1 + a) P     (P / n unchanged)
 *
 * With W = W_target, k cancels: a = r (P_tot,ref - Bn^2 / 2 - Pi) / (rho cf^2), the box is held
 * at its reference at once. Why W: on the staggered mesh a ghost that copies the inside velocity
 * never compresses the last cell (a free end: dPi = 0, dun = 2 u_inc, a pulse reflected
 * inverted). A purely outgoing fast wave leaves w unchanged (dPi = rho cf dun), the free end does
 * not: against a W that remembers the state before the pulse, the first gives a = 0, the second
 * a = 2 k u_inc / cf, a denser and slower ghost that pushes back. OpenFaceState relaxes W to
 * W_target over wave_memory, so the box still reaches its reference.
 *
 * The same a for every population. With no W given, r = 0 gives a = 0, whatever the other inputs,
 * and a ghost equal to the fit; with W given, a w that is not finite gives a = 0. Each population
 * enters as its drawableState: a cold or thin one keeps its n and U (only its covariance is
 * regularised); one with no state (too dilute, or a value not finite) injects nothing: its ghost
 * is empty (n = 0), and it does not enter rho, u, Pinn. If no population has a state, or cf^2 is
 * not positive, a = 0.
 *
 * It is faceNodeWave then ghostStateWith: OpenFaceState smooths a along the face between the two.
 *
 * @param W the slow reference of the node (OpenFaceState); none: W = W_target.
 */
inline FaceNodeGhost ghostState(FaceNodeInput const& input, OpenFaceOptions const& options,
                                std::optional<double> const W = std::nullopt)
{
    return ghostStateWith(input, faceNodeWave(input, options, W));
}

} // namespace PHARE::core

#endif // PHARE_CORE_NUMERICS_BOUNDARY_CONDITION_OPEN_FACE_GHOST_STATE_HPP
