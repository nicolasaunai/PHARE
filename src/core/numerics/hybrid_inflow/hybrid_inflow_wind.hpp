#ifndef PHARE_CORE_NUMERICS_HYBRID_INFLOW_HYBRID_INFLOW_WIND_HPP
#define PHARE_CORE_NUMERICS_HYBRID_INFLOW_HYBRID_INFLOW_WIND_HPP

#include "core/numerics/boundary_condition/face_profile.hpp"
#include "core/numerics/boundary_condition/particle_boundary_condition.hpp"

#include "initializer/data_provider.hpp"
#include "initializer/dict_utils.hpp"

#include <array>
#include <cstddef>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

/** @file What a hybrid inflow face derives from its wind (the populations that enter), kept out
 * of BoundaryFactory so that the factory stays the same for MHD and hybrid faces. */

namespace PHARE::core
{
/** @brief What V_q reads of a wind, for each wind population the model has: its charge, the
 *  profile of its density and of each component of its velocity
 * (velocities[component][population]). */
template<std::size_t dim>
struct WindChargeCarriers
{
    std::vector<double> charges;
    std::vector<FaceProfile<dim>> densities;
    std::array<std::vector<FaceProfile<dim>>, 3> velocities;
};

/** @param wind {population name: {density, velocity, vth}}, as written by pyphare.
 *  @param populations the populations of the model, for their charge. A wind population that
 *  the model does not have is skipped here (the particle registration refuses it). */
template<std::size_t dim>
WindChargeCarriers<dim> chargeCarriersOf(initializer::PHAREDict const& wind,
                                         std::vector<ParticleBoundaryInfo> const& populations)
{
    WindChargeCarriers<dim> carriers;
    for (auto const& pop : populations)
        if (wind.contains(pop.name))
        {
            auto const& populationWind = wind[pop.name];
            auto const velocity        = faceProfiles<dim>(populationWind, "velocity");
            carriers.charges.push_back(pop.charge);
            carriers.densities.push_back(faceProfile<dim>(populationWind["density"]));
            for (std::size_t component = 0; component < 3; ++component)
                carriers.velocities[component].push_back(velocity[component]);
        }
    return carriers;
}

/** @brief sum_s q_s n_s v_s / sum_s q_s n_s at each point, v_s one velocity component of
 *  population s. computedFrom hands the values at a point as one flat list: they are packed
 *  (the densities, then the velocities) and unpacked here, side by side. */
template<std::size_t dim>
FaceProfile<dim> chargeWeightedMean(std::vector<double> const& charges,
                                    std::vector<FaceProfile<dim>> const& densities,
                                    std::vector<FaceProfile<dim>> const& velocities)
{
    auto densitiesThenVelocities = densities;
    densitiesThenVelocities.insert(densitiesThenVelocities.end(), velocities.begin(),
                                   velocities.end());

    return computedFrom(
        std::move(densitiesThenVelocities),
        [charges](std::vector<double> const& densitiesThenVelocitiesAtPoint) {
            auto const nbrPopulations = charges.size();
            auto const n = std::span{densitiesThenVelocitiesAtPoint}.first(nbrPopulations);
            auto const v = std::span{densitiesThenVelocitiesAtPoint}.last(nbrPopulations);

            double qn = 0., qnv = 0.;
            for (std::size_t iPop = 0; iPop < nbrPopulations; ++iPop)
            {
                double const chargeDensity = charges[iPop] * n[iPop];
                qn += chargeDensity;
                qnv += chargeDensity * v[iPop];
            }
            if (!(qn > 0.))
                throw std::runtime_error(
                    "BoundaryFactory: hybrid inflow: the wind has no positive charge "
                    "density (sum of charge x density) somewhere on the face, cannot compute "
                    "its velocity there.");
            return qnv / qn;
        });
}

/**
 * @brief Charge-weighted velocity of an inflow wind: V_q = sum_s q_s n_s V_s / sum_s q_s n_s.
 *
 * Ohm's law takes the electron velocity Ve = (sum_s q_s F_s - J) / Ne (Electrons). In the uniform
 * wind J = 0, so Ve = V_q, and E = -V_q x B is what Ohm's law gives on the other side of the face.
 * With a single velocity for every population, V_q is that velocity.
 *
 * The densities and velocities may depend on the position and the time (FaceProfile): V_q is
 * then computed point by point. A uniform wind gives uniform profiles. The density of one
 * population may vanish somewhere, the charge density of the whole wind may not: V_q has no
 * meaning without a plasma, and its evaluation throws there.
 *
 * @param wind {population name: {density, velocity, vth}}, as written by pyphare.
 * @param populations the populations of the model, for their charge. A wind population that the
 * model does not have is skipped here (the particle registration refuses it).
 */
template<std::size_t dim>
std::array<FaceProfile<dim>, 3>
windChargeVelocity(initializer::PHAREDict const& wind,
                   std::vector<ParticleBoundaryInfo> const& populations)
{
    auto const [charges, densities, velocities] = chargeCarriersOf<dim>(wind, populations);

    std::array<FaceProfile<dim>, 3> chargeVelocity;
    for (std::size_t component = 0; component < 3; ++component)
        chargeVelocity[component] = chargeWeightedMean(charges, densities, velocities[component]);
    return chargeVelocity;
}


/** @brief E = -V x B, the electric field of a plasma moving at V across B. Uniform when V and B
 *  are. */
template<std::size_t dim>
std::array<FaceProfile<dim>, 3> motionalElectricField(std::array<FaceProfile<dim>, 3> const& V,
                                                      std::array<FaceProfile<dim>, 3> const& B)
{
    // component i of -V x B is V_k B_j - V_j B_k, with (i, j, k) in cyclic order
    auto const component = [&](std::size_t const j, std::size_t const k) {
        return computedFrom<dim>({V[j], V[k], B[j], B[k]}, [](std::vector<double> const& values) {
            auto const Vj = values[0], Vk = values[1], Bj = values[2], Bk = values[3];
            return Vk * Bj - Vj * Bk;
        });
    };
    return {component(1, 2), component(2, 0), component(0, 1)};
}


/** @brief The total magnetic field on a face: its @p evolvedB, plus the external field there when
 *  one is declared ("external_B" of the face, as written by pyphare). */
template<std::size_t dim>
std::array<FaceProfile<dim>, 3> totalFaceField(std::array<FaceProfile<dim>, 3> const& evolvedB,
                                               initializer::PHAREDict const& face)
{
    if (!face.contains("external_B"))
        return evolvedB;

    auto const externalB = faceProfiles<dim>(face, "external_B");
    auto const total     = [&](std::size_t const component) {
        return computedFrom<dim>({evolvedB[component], externalB[component]},
                                     [](std::vector<double> const& B) { return B[0] + B[1]; });
    };
    return {total(0), total(1), total(2)};
}
} // namespace PHARE::core

#endif // PHARE_CORE_NUMERICS_HYBRID_INFLOW_HYBRID_INFLOW_WIND_HPP
