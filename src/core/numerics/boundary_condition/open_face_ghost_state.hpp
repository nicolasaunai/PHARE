#ifndef PHARE_CORE_NUMERICS_BOUNDARY_CONDITION_OPEN_FACE_GHOST_STATE_HPP
#define PHARE_CORE_NUMERICS_BOUNDARY_CONDITION_OPEN_FACE_GHOST_STATE_HPP

#include "core/numerics/boundary_condition/daughton_injection.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <iterator>
#include <span>
#include <vector>

/**
 * @file
 * The ghost state of an open face: the inside state (fitted from the particles near the face)
 * plus one incoming fast wave of amplitude a, the same for every population, B and E (PLAN_v4
 * section 3, IMPL_SPEC_v1 section 1.3).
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


struct OpenFaceOptions
{
    double stiffness;        //!< r: how fast the box is pulled to the reference, 0 = mirror
    double totalPressureRef; //!< P_tot,ref; the normal stress reference is P_tot,ref - Bn^2 / 2
    double maxAmplitude = 0.2;
    double fitMemory    = 0.; //!< tau of the time filter, 0 = none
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
    int outward;        //!< +1 on an upper face, -1 on a lower face
    std::size_t normal; //!< direction of the face's normal: 0, 1 or 2
};


struct FaceNodeGhost
{
    double a  = 0.;                             //!< amplitude of the incoming fast wave
    double cf = 0.;                             //!< fast speed
    std::vector<daughton::Moments> populations; //!< n_g, U_g, P_g of each population
};


namespace open_face_detail
{
    //! what the populations make together: mass density, bulk velocity, normal ion pressure
    struct Bulk
    {
        double rho = 0.;
        std::array<double, 3> u{};
        double Pinn = 0.;
    };


    inline bool hasState(PopulationFit const& population)
    {
        return daughton::usable(population.moments, openFaceDensityMin);
    }


    //! rho = sum m n ; u = sum m n U / rho ; Pinn = sum m (P_nn + n (U_n - u_n)^2)
    inline Bulk bulkOf(FaceNodeInput const& input)
    {
        auto const sumOver = [&](auto const& term) {
            double total = 0.;
            for (auto const& population : input.populations)
                if (hasState(population))
                    total += term(population);
            return total;
        };

        Bulk bulk;
        bulk.rho = sumOver(
            [](auto const& population) { return population.mass * population.moments.n; });
        if (!(bulk.rho > 0.))
            return Bulk{};
        for (std::size_t direction = 0; direction < 3; ++direction)
            bulk.u[direction] = sumOver([&](auto const& population) {
                                    auto const& [moments, mass] = population;
                                    return mass * moments.n * moments.U[direction];
                                })
                                / bulk.rho;
        auto const nn = daughton::pairIndex(input.normal, input.normal);
        bulk.Pinn     = sumOver([&](auto const& population) {
            auto const& [moments, mass] = population;
            double const drift          = moments.U[input.normal] - bulk.u[input.normal];
            return mass * (moments.P[nn] + moments.n * drift * drift);
        });
        return bulk;
    }


    //! amplitude a, before the clamp: stiffness (Pi_ref - Pi) / (rho cf^2), nothing in when
    //! super-fast
    inline double rawAmplitude(FaceNodeInput const& input, OpenFaceOptions const& options,
                               Bulk const& bulk, double const cf2)
    {
        double const Pi = bulk.Pinn + input.Pe + input.Bt2 / 2;
        double const a  = options.stiffness * (options.totalPressureRef - input.Bn2 / 2 - Pi)
                         / (bulk.rho * cf2);

        double const Mn = input.outward * bulk.u[input.normal] / std::sqrt(cf2);
        return a * std::max(0., 1. - Mn * Mn);
    }


    //! the population's fit with one wave of amplitude a added: n, P scaled, U shifted toward the
    //! box
    inline daughton::Moments withWave(daughton::Moments fit, double const a, double const cf,
                                      FaceNodeInput const& input)
    {
        fit.n *= 1. + a;
        for (auto& p : fit.P)
            p *= 1. + a;
        fit.U[input.normal] -= input.outward * cf * a;
        return fit;
    }
} // namespace open_face_detail


/**
 * @brief The ghost state of a face node, from the populations fitted just inside the face.
 *
 * With rho = sum m n, u the bulk velocity, Pinn the normal ion pressure (with the relative drift
 * of the populations), and n the normal direction:
 *
 *     Pi    = Pinn + Pe + Bt^2 / 2                       normal stress
 *     cf^2  = (3 Pinn + Pe + Bt^2) / rho                 fast speed (ions: gamma = 3)
 *     a     = r (P_tot,ref - Bn^2 / 2 - Pi) / (rho cf^2)
 *     a    *= max(0, 1 - Mn^2),  Mn = outward u_n / cf    nothing comes in when super-fast
 *     a     = clamp(a, -a_max, +a_max)
 *     n_g = (1 + a) n ;  U_g = U - outward cf a e_n ;  P_g = (1 + a) P     (P / n unchanged)
 *
 * The same a for every population. r = 0 gives a = 0 and a ghost equal to the fit. A population
 * with no usable state (too few particles, singular covariance: daughton::usable) injects
 * nothing: its ghost is empty (n = 0), and it does not enter rho, u, Pinn. If no population has
 * a state, or cf^2 is not positive, a = 0.
 */
inline FaceNodeGhost ghostState(FaceNodeInput const& input, OpenFaceOptions const& options)
{
    using namespace open_face_detail;

    auto const bulk  = bulkOf(input);
    double const cf2 = bulk.rho > 0. ? (3. * bulk.Pinn + input.Pe + input.Bt2) / bulk.rho : 0.;

    FaceNodeGhost ghost;
    if (cf2 > 0.)
    {
        ghost.cf = std::sqrt(cf2);
        ghost.a  = std::clamp(rawAmplitude(input, options, bulk, cf2), -options.maxAmplitude,
                              options.maxAmplitude);
    }

    ghost.populations.reserve(input.populations.size());
    std::ranges::transform(input.populations, std::back_inserter(ghost.populations),
                           [&](PopulationFit const& population) {
                               return hasState(population)
                                          ? withWave(population.moments, ghost.a, ghost.cf, input)
                                          : daughton::Moments{};
                           });
    return ghost;
}

} // namespace PHARE::core

#endif // PHARE_CORE_NUMERICS_BOUNDARY_CONDITION_OPEN_FACE_GHOST_STATE_HPP
