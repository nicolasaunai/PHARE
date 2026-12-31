#ifndef PHARE_CORE_NUMERICS_BOUNDARY_CONDITION_PARTICLE_BOUNDARY_CONDITION_OUTFLOW_HPP
#define PHARE_CORE_NUMERICS_BOUNDARY_CONDITION_PARTICLE_BOUNDARY_CONDITION_OUTFLOW_HPP

#include "core/boundary/boundary_defs.hpp"
#include "core/numerics/boundary_condition/particle_boundary_condition.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <tuple>

namespace PHARE::core
{
/**
 * @brief Particle boundary condition for an outflow boundary (hybrid side of the "open" type):
 * particles leave, nothing comes back.
 *
 * Particles. The ion updater does the work at the real push: a domain particle that crosses the
 * face lands in a ghost cell beyond it, which is not in the non-level-ghost box (nothing beyond a
 * physical face is), so it is erased with the other particles that left the domain, and it is not
 * deposited. One case is left to this condition: a stock particle of an inflow face next to this
 * one, which drifts along that face and beyond this one. The updater keeps it, for it is still in a
 * ghost cell. Refill erases it, or it could come back in. Nothing is kept beyond the face.
 *
 *              ghost │ domain
 *        erased  x <─┼── o     real push: the updater drops it (IonUpdater::updateAndDepositAll_)
 *
 * Face nodes. Nothing is deposited beyond the face, so a node whose shape crosses the face gets
 * only the part of its shape that is inside. After each deposit (PredictedMoments, Moments),
 * before the border sums, the density and the flux of such a node are divided by that part.
 * This is exact for a uniform plasma near the face. For the B-spline shapes, node k from the
 * face (k = 0 on the face):
 *
 *                 face
 *       order     k=0      k=1       k=2
 *         1       1/2      1         1
 *         2       1/2      47/48     1
 *         3       1/2      23/24     1
 *
 * Only the particle moments of the population (density, flux) are touched: B, E and the other
 * fields at the face are the field conditions' job. Along the face the whole node row is scaled,
 * ghost nodes at the patch ends included: at orders 2 and 3 a patch deposits there on nodes a
 * neighbour owns, and the border sums add that part to the neighbour's.
 * The scaling is linear, so each patch scales its own part and the border sums still add up.
 * Where two outflow faces meet, each face scales its own nodes: a corner node is scaled by both,
 * which is right because the shape is a product of 1D shapes. Boxes of a corner or an edge
 * (codimension > 1) are skipped, so each face scales once.
 *
 * On a refined level too: the face nodes are completed after the level ghost particles are
 * deposited (SolverPPC::moveIons_), so their part of a cut node is scaled as well.
 *
 * Not done here: the momentum tensor (deposited elsewhere, for diagnostics). The damping layer near
 * the face is on the field side: DampingLayer in core/numerics/ohm/ohm.hpp.
 */
template<typename ParticleArrayT, typename FieldT, typename GridLayoutT>
class ParticleBoundaryConditionOutflow
    : public IParticleBoundaryCondition<ParticleArrayT, FieldT, GridLayoutT>
{
public:
    using Super     = IParticleBoundaryCondition<ParticleArrayT, FieldT, GridLayoutT>;
    using data_type = Super::data_type;

    static constexpr std::size_t dimension    = Super::dimension;
    static constexpr std::size_t interp_order = GridLayoutT::options.interp_order;

    /** @brief Part of the shape of node k (k = 0 on the face) that is inside the domain, for a
     *  uniform plasma. 1 for the nodes the face does not cut. */
    static constexpr double insideFraction(std::size_t const k)
    {
        if (k == 0)
            return 0.5;
        if (k == 1 and interp_order == 2)
            return 47. / 48.;
        if (k == 1 and interp_order == 3)
            return 23. / 24.;
        return 1.;
    }

    //! number of nodes, from the face, whose shape crosses the face
    static constexpr std::size_t cutNodes = interp_order == 1 ? 1 : 2;

    /** @brief Outflow acts after the real push, then after each deposit. */
    bool actsAt(ParticleBoundaryStage const stage) const override
    {
        return stage == ParticleBoundaryStage::Refill
               or stage == ParticleBoundaryStage::PredictedMoments
               or stage == ParticleBoundaryStage::Moments;
    }

    bool actsOnRefinedLevels() const override { return true; }

    ParticleBoundaryConditionType getType() const override
    {
        return ParticleBoundaryConditionType::Outflow;
    }

    void apply(ParticleBoundaryStage const stage, data_type& data,
               BoundaryLocation const location, Box<int, dimension> const& ghostBox,
               GridLayoutT const& gridLayout, double const /*time*/) override
    {
        if (stage == ParticleBoundaryStage::Refill)
        {
            data.levelGhostParticles.erase_in(ghostBox);
            return;
        }
        if (!actsAt(stage) or !isFaceBox(ghostBox, gridLayout.AMRBox()))
            return;

        completeFaceNodes_(data.density, location, gridLayout);
        for (std::size_t c = 0; c < 3; ++c)
            completeFaceNodes_(data.flux[c], location, gridLayout);
    }

    /** @brief True if @p ghostBox is beyond the patch in one direction only (a face box), false
     *  for the box of an edge or a corner. */
    static bool isFaceBox(Box<int, dimension> const& ghostBox, Box<int, dimension> const& domain)
    {
        std::size_t beyond = 0;
        for (std::size_t d = 0; d < dimension; ++d)
            if (ghostBox.upper[d] < domain.lower[d] or ghostBox.lower[d] > domain.upper[d])
                ++beyond;
        return beyond == 1;
    }

private:
    template<typename Field>
    static void completeFaceNodes_(Field& field, BoundaryLocation const location,
                                   GridLayoutT const& layout)
    {
        auto const direction = getDirection(location);
        auto const dir       = static_cast<std::size_t>(direction);
        bool const lower     = getSide(location) == Side::Lower;

        // local index of the node on the face (moments are primal: a node sits on the face)
        auto const face = lower ? layout.physicalStartIndex(field, direction)
                                : layout.physicalEndIndex(field, direction);

        for (std::size_t k = 0; k < cutNodes; ++k)
        {
            auto const node = lower ? face + k : face - k;
            scalePlane_(field, dir, static_cast<std::uint32_t>(node), 1. / insideFraction(k));
        }
    }

    // multiply by `factor` every value of `field` whose index along `dir` is `index`
    template<typename Field>
    static void scalePlane_(Field& field, std::size_t const dir, std::uint32_t const index,
                            double const factor)
    {
        auto const shape = field.shape();

        std::size_t count = 1;
        for (std::size_t d = 0; d < dimension; ++d)
            if (d != dir)
                count *= shape[d];

        for (std::size_t c = 0; c < count; ++c)
        {
            std::array<std::uint32_t, dimension> ix{};
            std::size_t rest = c;
            for (std::size_t d = 0; d < dimension; ++d)
            {
                if (d == dir)
                {
                    ix[d] = index;
                    continue;
                }
                ix[d] = static_cast<std::uint32_t>(rest % shape[d]);
                rest /= shape[d];
            }
            std::apply([&](auto... i) { field(i...) *= factor; }, ix);
        }
    }
};

} // namespace PHARE::core

#endif // PHARE_CORE_NUMERICS_BOUNDARY_CONDITION_PARTICLE_BOUNDARY_CONDITION_OUTFLOW_HPP
