#ifndef PHARE_CORE_NUMERICS_BOUNDARY_CONDITION_PARTICLE_BOUNDARY_CONDITION_OUTFLOW_HPP
#define PHARE_CORE_NUMERICS_BOUNDARY_CONDITION_PARTICLE_BOUNDARY_CONDITION_OUTFLOW_HPP

#include "core/boundary/boundary_defs.hpp"
#include "core/numerics/boundary_condition/particle_boundary_condition.hpp"

namespace PHARE::core
{
/**
 * @brief Particle boundary condition for an outflow boundary (hybrid side of the "open" type):
 * particles leave, nothing comes back.
 *
 * The condition itself never acts. The ion updater already does the work at the real push: a
 * domain particle that crosses the face lands in a ghost cell beyond it, which is not in the
 * non-level-ghost box (nothing beyond a physical face is), so it is erased with the other
 * particles that left the domain, and it is not deposited. Nothing is kept beyond the face: the
 * stock (levelGhostParticles) stays empty, so there is nothing to deposit, refill or hand over.
 *
 *              ghost │ domain
 *                    │
 *        erased  x <─┼── o     real push: the updater drops it (IonUpdater::updateAndDepositAll_)
 *                    │
 *
 * Not done here (field side and moments, not decided): the face node gets only the inside half
 * of n and F, and no resistive layer damps the waves near the face.
 */
template<typename ParticleArrayT, typename FieldT, typename GridLayoutT>
class ParticleBoundaryConditionOutflow
    : public IParticleBoundaryCondition<ParticleArrayT, FieldT, GridLayoutT>
{
public:
    using Super     = IParticleBoundaryCondition<ParticleArrayT, FieldT, GridLayoutT>;
    using data_type = Super::data_type;

    /** @brief Never acts: the ion updater erases the leavers. */
    bool actsAt(ParticleBoundaryStage const /*stage*/) const override { return false; }

    ParticleBoundaryConditionType getType() const override
    {
        return ParticleBoundaryConditionType::Outflow;
    }

    void apply(ParticleBoundaryStage const /*stage*/, data_type& /*data*/,
               BoundaryLocation const /*location*/,
               Box<int, Super::dimension> const& /*ghostBox*/, GridLayoutT const& /*gridLayout*/,
               double const /*time*/) override
    {
    }
};

} // namespace PHARE::core

#endif // PHARE_CORE_NUMERICS_BOUNDARY_CONDITION_PARTICLE_BOUNDARY_CONDITION_OUTFLOW_HPP
