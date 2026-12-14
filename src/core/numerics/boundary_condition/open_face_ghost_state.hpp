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
#include <ranges>
#include <span>
#include <vector>

/**
 * @file
 * The ghost state of an open face: the inside state (fitted from the particles near the face)
 * plus one incoming fast wave of amplitude a, the same for every population (PLAN_v4 section 3,
 * IMPL_SPEC_v1 section 1.3). The particles alone carry the wave. B: plain mirror (see
 * FieldBoundaryConditionDivergenceFreeTransverseNeumann); the wave's B forms inside, from
 * E_t = -(Ve x B)_t. The outside sends no stream in: where the plasma just inside moves toward the
 * box faster than a fifth of its thermal speed, the entering particles are drawn at that speed,
 * with the same temperature (withoutStreamTowardsTheBox says why).
 *
 * What the wave is measured against (the outside is not known, the face must be told what it
 * sends in):
 * - nothing (stiffness 0): no wave, the ghost is the mirror of the inside;
 * - a total pressure (stiffness, totalPressureRef), with or without a slow reference W of the
 *   incoming invariant remembered at the face (waveMemory): right for waves on a plasma that
 *   stays what it was, wrong once the plasma that leaves has changed for good (a shock that has
 *   gone by, vortices carried out);
 * - the plasma a few cells inside the box (insideBandOffset, faceCellWaveAgainstInside), as it
 *   was when the plasma now at the face was there (insideReferenceDelay): the face sends in the
 *   incoming invariant the plasma brings with it. A wave on its way out does not change it, and
 *   a change the flow carries to the face is in the reference before it is at the face.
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

//! the share of its normal thermal speed up to which the ghost follows an inward bulk velocity
//! (withoutStreamTowardsTheBox): twice the noise of the mean velocity of 100 particles
inline constexpr double openFaceInwardStreamTolerance = 0.2;


struct OpenFaceOptions
{
    double stiffness;        //!< r: how fast the box is pulled to the reference, 0 = mirror
    double totalPressureRef; //!< P_tot,ref; the normal stress reference is P_tot,ref - Bn^2 / 2
    double maxAmplitude = 0.2;
    //! time over which W forgets the incoming wave, 0 = W is W_target. The fitted plasma itself
    //! has no memory: a reservoir that does not follow the inside is unstable when B crosses the
    //! face; the slow part is carried by W
    double waveMemory = 0.;
    //! > 0: the references of the incoming waves (W, and the Alfvén one) are read in the band
    //! of cells that starts this many cells inside the box (the inside band,
    //! faceCellWaveAgainstInside), instead of remembered at the face
    int insideBandOffset = 0;
    bool readsItsReferenceInside() const { return insideBandOffset > 0; }

    //! is the box pulled toward P_tot,ref? Without it, and without a reference W, the ghost is
    //! the mirror
    bool pullsTowardsAReference() const { return stiffness > 0.; }

    //! does the face keep slow references of its incoming waves (W, and the Alfvén one)?
    bool remembersTheWaves() const { return waveMemory > 0.; }

    //! does the face have references to hold the incoming Alfvén wave at (remembered, or read
    //! inside the box)?
    bool holdsTheIncomingAlfvenWave() const
    {
        return remembersTheWaves() or readsItsReferenceInside();
    }
};


//! n, U, P / m of one population at a face cell, and its mass
struct PopulationFit
{
    daughton::Moments moments;
    double mass;
};


struct FaceCellInput
{
    std::span<PopulationFit const> populations;
    double Bt2;         //!< square of the tangential magnetic field at the face cell
    double Bn2;         //!< square of the normal magnetic field
    double Pe;          //!< electron pressure
    Side side;          //!< Upper: the box is below the face along the normal, Lower: above
    std::size_t normal; //!< direction of the face's normal: 0, 1 or 2
};


//! the incoming fast wave a ghost state carries (faceCellWave, ghostStateWith)
struct FaceCellWave
{
    double a  = 0.; //!< amplitude, clamped
    double cf = 0.; //!< fast speed, 0 where the cell has no wave
};


//! what the incoming invariant reads of a plasma: its normal stress and its velocity along the
//! outward normal
struct NormalState
{
    double Pi; //!< Pinn + Pe + Bt^2 / 2
    double un;

    NormalState& operator+=(NormalState const& other)
    {
        Pi += other.Pi;
        un += other.un;
        return *this;
    }

    friend NormalState operator*(double const factor, NormalState state)
    {
        state.Pi *= factor;
        state.un *= factor;
        return state;
    }
};


struct FaceCellGhost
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


    //! every value of @p values is finite: neither NaN nor infinite
    inline bool allFinite(std::ranges::input_range auto const& values)
    {
        return std::ranges::all_of(values, [](double const value) { return std::isfinite(value); });
    }

    inline bool isFinite(daughton::Moments const& moments)
    {
        return std::isfinite(moments.n) and allFinite(moments.U) and allFinite(moments.P);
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


    //! a population at the face cell: its drawable state if it is there, and its mass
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


    //! the fit alone, no wave (a = 0): for a cell where P_e is not known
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
    //! populations present at the cell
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
    inline double fastSpeedSquared(FaceCellInput const& input, Bulk const& bulk)
    {
        return bulk.rho > 0. ? (3. * bulk.Pinn + input.Pe + input.Bt2) / bulk.rho : 0.;
    }


    inline NormalState normalStateOf(FaceCellInput const& input, Bulk const& bulk)
    {
        return {.Pi = bulk.Pinn + input.Pe + input.Bt2 / 2,
                .un = outwardSign(input.side) * bulk.u[input.normal]};
    }


    //! the incoming wave of a face cell, before its reference W is chosen (ghostState)
    struct IncomingWave
    {
        double w;           //!< incoming invariant Pi - rho cf un
        double pull;        //!< r (P_tot,ref - Bn^2 / 2 - Pi), 0 when r = 0
        double cf;          //!< fast speed
        double rhoCf2;      //!< rho cf^2
        double inflowShare; //!< max(0, 1 - Mn^2): the share of the wave the outflow lets in
        double un;          //!< velocity along the outward normal

        double Wtarget() const { return w + pull / openFaceWaveGain; }
        double rhoCf() const { return rhoCf2 / cf; }
    };

    //! the incoming wave of a face cell; nothing where no population has a state or cf^2 is not
    //! positive. W_target and the amplitude both come from it, so they cannot disagree
    inline std::optional<IncomingWave> incomingWave(FaceCellInput const& input,
                                                    OpenFaceOptions const& options)
    {
        auto const bulk  = bulkOf(populationStatesOf(input.populations), input.normal);
        double const cf2 = fastSpeedSquared(input, bulk);
        if (!(cf2 > 0.))
            return std::nullopt;

        auto const [Pi, un] = normalStateOf(input, bulk);
        double const cf     = std::sqrt(cf2);

        // only an outflow keeps the wave out: into the box (Mn < 0 before the max) it comes in
        double const Mn = std::max(0., un / cf);
        // no pull without stiffness: 0 times a stress that is not finite is not 0
        double const pull
            = options.pullsTowardsAReference()
                  ? options.stiffness * (options.totalPressureRef - input.Bn2 / 2 - Pi)
                  : 0.;
        return IncomingWave{.w           = Pi - bulk.rho * cf * un,
                            .pull        = pull,
                            .cf          = cf,
                            .rhoCf2      = bulk.rho * cf2,
                            .inflowShare = std::max(0., 1. - Mn * Mn),
                            .un          = un};
    }


    /**
     * @brief The amplitude a before the clamp, with W = W_target (no reference of its own):
     * r (P_tot,ref - Bn^2 / 2 - Pi) / (rho cf^2) max(0, 1 - Mn^2).
     */
    inline double unclampedAmplitude(IncomingWave const& wave, OpenFaceOptions const& options)
    {
        // the mirror whatever the inputs: 0 times a stress that is not finite is not 0
        bool const noWaveComesIn = !options.pullsTowardsAReference();
        if (noWaveComesIn)
            return 0.;
        return wave.pull / wave.rhoCf2 * wave.inflowShare;
    }


    /**
     * @brief The amplitude a before the clamp, against the slow reference @p W:
     * k (W - w) / (rho cf^2) max(0, 1 - Mn^2), written (k (W - W_target) + pull) / (rho cf^2)
     * max(0, 1 - Mn^2) so that W = W_target gives the amplitude without a reference.
     */
    inline double unclampedAmplitudeAgainst(IncomingWave const& wave, double const W)
    {
        // a reference cannot be compared with an invariant that is not finite
        bool const invariantUnknown = !std::isfinite(wave.w);
        if (invariantUnknown)
            return 0.;
        double const memoryGap = openFaceWaveGain * (W - wave.Wtarget());
        return (memoryGap + wave.pull) / wave.rhoCf2 * wave.inflowShare;
    }


    /**
     * @brief The incoming invariant of the plasma @p inside, written with the rho cf of the face
     * cell (@p wave): Pi_inside - rho cf un_inside. Nothing where it is not finite.
     *
     * Why the face cell's rho cf: the difference with the face cell's own w is then
     * (Pi_inside - Pi) - rho cf (un_inside - un), which a fast wave on its way out leaves at 0
     * whatever the state it travels on. Each w with its own rho cf differs by un times the change
     * of rho cf, which is not a wave.
     */
    inline std::optional<double> invariantOfInside(NormalState const& inside,
                                                   IncomingWave const& wave)
    {
        double const W = inside.Pi - wave.rhoCf() * inside.un;
        if (!std::isfinite(W))
            return std::nullopt;
        return W;
    }


    /**
     * @brief The amplitude a before the clamp, against the invariant @p W read inside the box:
     * (k (W - w) + pull) / (rho cf^2) max(0, 1 - Mn^2). The pull is added, not relaxed to: this W
     * has no memory to carry it.
     */
    inline double unclampedAmplitudeAgainstInside(IncomingWave const& wave, double const W)
    {
        bool const invariantUnknown = !std::isfinite(wave.w);
        if (invariantUnknown)
            return 0.;
        return (openFaceWaveGain * (W - wave.w) + wave.pull) / wave.rhoCf2 * wave.inflowShare;
    }


    inline FaceCellWave clampedWave(double const unclampedA, IncomingWave const& wave,
                                    OpenFaceOptions const& options)
    {
        return {.a  = std::clamp(unclampedA, -options.maxAmplitude, options.maxAmplitude),
                .cf = wave.cf};
    }


    //! sqrt(P_nn / n), the thermal speed along the normal; 0 where there is no plasma
    inline double normalThermalSpeedOf(daughton::Moments const& state, std::size_t const normal)
    {
        bool const hasPlasma = state.n > 0.;
        if (!hasPlasma)
            return 0.;
        double const normalPressure = state.P[daughton::pairIndex(normal, normal)];
        return std::sqrt(std::max(normalPressure, 0.) / state.n);
    }


    /**
     * @brief @p state with its inward bulk velocity along the normal limited to
     * openFaceInwardStreamTolerance times its normal thermal speed; a slower one, an outward one,
     * P (about U, so the temperature) and the tangential velocity are kept.
     *
     * Why no stream: the one thing known of the outside of an open (outflow) face is that it
     * sends no stream in, particles enter by their thermal motion. A copy of an inward bulk
     * velocity feeds a stream into the box, as if a reconnection site sat just outside it.
     * Why a tolerance: a cut at 0 is a one-way valve, the fluctuations of a plasma at rest pass
     * outward and not inward, and the box leaks (both measured on a Harris sheet).
     */
    inline daughton::Moments withoutStreamTowardsTheBox(daughton::Moments state, Side const side,
                                                        std::size_t const normal)
    {
        double const inwardSpeedLimit
            = openFaceInwardStreamTolerance * normalThermalSpeedOf(state, normal);
        double const inwardSpeed        = -outwardSign(side) * state.U[normal];
        bool const streamsTowardsTheBox = inwardSpeed > inwardSpeedLimit;
        if (streamsTowardsTheBox)
            state.U[normal] = -outwardSign(side) * inwardSpeedLimit;
        return state;
    }


    //! the population's state with one wave of amplitude a added: n, P scaled, U shifted toward
    //! the box
    inline daughton::Moments withWave(daughton::Moments state, FaceCellWave const& wave,
                                      Side const side, std::size_t const normal)
    {
        state.n *= 1. + wave.a;
        for (auto& pressureComponent : state.P)
            pressureComponent *= 1. + wave.a;
        state.U[normal] -= outwardSign(side) * wave.cf * wave.a;
        return state;
    }
} // namespace open_face_detail


/**
 * @brief W_target of a face cell: the value its slow reference W relaxes to (ghostState,
 * OpenFaceState). Nothing where the cell has no wave: no population has a state, cf^2 is not
 * positive, or W_target is not finite (a value W must not be moved by).
 */
inline std::optional<double> waveReferenceTarget(FaceCellInput const& input,
                                                 OpenFaceOptions const& options)
{
    auto const wave = open_face_detail::incomingWave(input, options);
    if (!wave)
        return std::nullopt;
    double const Wtarget = wave->Wtarget();
    if (!std::isfinite(Wtarget))
        return std::nullopt;
    return Wtarget;
}


/**
 * @brief The first step of ghostState: the clamped amplitude a and the fast speed cf of a face
 * cell, from its own fitted state, with W = W_target (both 0 if no population has a state or
 * cf^2 is not positive).
 */
inline FaceCellWave faceCellWave(FaceCellInput const& input, OpenFaceOptions const& options)
{
    using namespace open_face_detail;
    auto const wave = incomingWave(input, options);
    if (!wave)
        return {};
    return clampedWave(unclampedAmplitude(*wave, options), *wave, options);
}


//! faceCellWave against the slow reference @p W of the cell (OpenFaceState)
inline FaceCellWave faceCellWave(FaceCellInput const& input, OpenFaceOptions const& options,
                                 double const W)
{
    using namespace open_face_detail;
    auto const wave = incomingWave(input, options);
    if (!wave)
        return {};
    return clampedWave(unclampedAmplitudeAgainst(*wave, W), *wave, options);
}


//! the NormalState of the plasma of a band; nothing where it has no plasma
inline std::optional<NormalState> normalStateOf(FaceCellInput const& input)
{
    using namespace open_face_detail;
    auto const bulk = bulkOf(populationStatesOf(input.populations), input.normal);
    if (!(bulk.rho > 0.))
        return std::nullopt;
    return normalStateOf(input, bulk);
}


//! the outward Mach number (of the fast speed) below which the flow is too slow to be what
//! brings the plasma to the face: the inside band is then read as if the plasma moved at this
//! Mach number
inline constexpr double openFaceCarryingMach = 0.3;

namespace open_face_detail
{
    //! the speed the inside band is read as carried at when the flow is slower, or toward the box
    inline double slowestCarryingSpeed(IncomingWave const& wave)
    {
        return openFaceCarryingMach * wave.cf;
    }
} // namespace open_face_detail

/**
 * @brief The longest delay an inside band @p insideBandDistance from the face is read with, in
 * the plasma @p input: insideBandDistance / (openFaceCarryingMach cf). 0 where it has no wave.
 */
inline double longestInsideReferenceDelay(FaceCellInput const& input,
                                          OpenFaceOptions const& options,
                                          double const insideBandDistance)
{
    auto const wave = open_face_detail::incomingWave(input, options);
    return wave ? insideBandDistance / open_face_detail::slowestCarryingSpeed(*wave) : 0.;
}

/**
 * @brief How long ago the plasma now at the face cell @p input was in the inside band,
 * @p insideBandDistance deeper in the box: insideBandDistance / un, at most
 * longestInsideReferenceDelay (a plasma at rest, or moving toward the box). 0 where the cell has
 * no wave.
 *
 * Why a delay: what the flow carries to the face (a vortex, a layer, a change of density) is in
 * the inside band before it is at the face. Read at the same instant, it would be taken for a
 * difference between the two, and sent back as a wave.
 */
inline double insideReferenceDelay(FaceCellInput const& input, OpenFaceOptions const& options,
                                   double const insideBandDistance)
{
    auto const wave = open_face_detail::incomingWave(input, options);
    if (!wave)
        return 0.;
    double const carryingSpeed = std::max(wave->un, open_face_detail::slowestCarryingSpeed(*wave));
    return insideBandDistance / carryingSpeed;
}


/**
 * @brief faceCellWave against the plasma @p inside, read a few cells deeper in the box: the wave
 * that brings the incoming invariant of the face cell to the one of that plasma,
 * W = Pi_inside - rho cf un_inside (invariantOfInside).
 *
 * What it says of the outside: it sends in what is already inside (no gradient of the incoming
 * invariant along the normal). A fast wave on its way out changes neither value: it passes. A
 * change that is not a wave (a shock that has gone by, a compression driven along the face) is
 * in both: the face follows it, where a reference remembered in time (wave_memory) reads it as a
 * wave to send back until it forgets.
 */
inline FaceCellWave faceCellWaveAgainstInside(FaceCellInput const& input, NormalState const& inside,
                                              OpenFaceOptions const& options)
{
    using namespace open_face_detail;
    auto const wave = incomingWave(input, options);
    if (!wave)
        return {};
    auto const W = invariantOfInside(inside, *wave);
    if (!W)
        return {.a = 0., .cf = wave->cf};
    return clampedWave(unclampedAmplitudeAgainstInside(*wave, *W), *wave, options);
}


/**
 * @brief One population's ghost state: its drawableState of @p fitted, without a stream toward
 * the box, with @p wave added (n_g = (1 + a) n, U_g = U - outward cf a e_n, P_g = (1 + a) P);
 * nothing if the population has no state there, before or after the wave (a wave with a < 0
 * can take a population just above the density floor below it; the table stores it empty, a
 * refined level draws the table's state instead). The one construction of a ghost: ghostStateWith
 * for every population of a face cell, a refined level's particle condition for its own
 * population (its own fit, the wave of the level-0 table).
 */
inline std::optional<daughton::Moments> populationGhostWith(daughton::Moments const& fitted,
                                                            FaceCellWave const& wave,
                                                            Side const side,
                                                            std::size_t const normal)
{
    using namespace open_face_detail;
    auto const drawable = drawableState(fitted);
    if (!drawable)
        return std::nullopt;
    // the wave may still push inward: the pressure response, not clipped
    auto const ghost
        = withWave(withoutStreamTowardsTheBox(*drawable, side, normal), wave, side, normal);
    bool const drawableAfterTheWave = drawableState(ghost).has_value();
    if (!drawableAfterTheWave)
        return std::nullopt;
    return ghost;
}


/**
 * @brief The second step of ghostState: each population's populationGhostWith; empty (n = 0) for
 * a population with no state. @p wave need not be the cell's own: OpenFaceState gives it a
 * smoothed a.
 */
inline FaceCellGhost ghostStateWith(FaceCellInput const& input, FaceCellWave const& wave)
{
    FaceCellGhost ghost{.a = wave.a, .cf = wave.cf, .populations = {}};
    ghost.populations.reserve(input.populations.size());
    std::ranges::transform(
        input.populations, std::back_inserter(ghost.populations), [&](PopulationFit const& fit) {
            return populationGhostWith(fit.moments, wave, input.side, input.normal)
                .value_or(daughton::Moments{});
        });
    return ghost;
}


/**
 * @brief The ghost state of a face cell, from the populations fitted just inside the face.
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
 *     U_n outward -> max(U_n outward, -t sqrt(P_nn / n))   no stream in; t: tolerance (0.2)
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
 * The same a for every population. Without a W, r = 0 gives a = 0, whatever the other inputs,
 * and a ghost equal to the fit (but for a fast inward U_n, limited); with W given, a w that is not
 * finite gives a = 0. w and a are computed from the fitted state, inward U_n included. Each
 * population enters as its drawableState: a cold or thin one keeps its n and U (only its covariance
 * is regularised); one with no state (too dilute, or a value not finite) injects nothing: its ghost
 * is empty (n = 0), and it does not enter rho, u, Pinn. If no population has a state, or cf^2 is
 * not positive, a = 0.
 *
 * It is faceCellWave then ghostStateWith: OpenFaceState smooths a along the face between the two.
 * Here W = W_target; the overload below takes the slow reference W of the cell.
 */
inline FaceCellGhost ghostState(FaceCellInput const& input, OpenFaceOptions const& options)
{
    return ghostStateWith(input, faceCellWave(input, options));
}

//! ghostState against the slow reference @p W of the cell (OpenFaceState)
inline FaceCellGhost ghostState(FaceCellInput const& input, OpenFaceOptions const& options,
                                double const W)
{
    return ghostStateWith(input, faceCellWave(input, options, W));
}

} // namespace PHARE::core

#endif // PHARE_CORE_NUMERICS_BOUNDARY_CONDITION_OPEN_FACE_GHOST_STATE_HPP
