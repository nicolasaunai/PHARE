#ifndef PHARE_CORE_NUMERICS_OHM_PLANET_OHM_HPP
#define PHARE_CORE_NUMERICS_OHM_PLANET_OHM_HPP


#include "core/def.hpp"
#include "core/data/grid/gridlayoutdefs.hpp"
#include "core/data/vecfield/vecfield_component.hpp"
#include "core/models/planet.hpp"
#include "core/utilities/box/box.hpp"
#include "core/utilities/point/point.hpp"

#include <cstddef>
#include <optional>


namespace PHARE::core
{
/**
 * @brief The electric field inside a planet, on one patch:
 *
 *     mantle    E = pressure term + η J      η its resistivity, J = curl B1
 *     core      E = 0                        a perfect conductor, B1 never changes there
 *
 * It replaces Ohm's law at the E points (middles of the cell edges, or nodes) that are in the
 * planet, for no plasma is there: no -Ve x B, no Hall term, no hyper-resistivity.
 *
 * - The pressure term stays, as Ohm's law has it: it is a discrete gradient, so its curl is 0 on
 *   every cell, unless it is cut at the surface.
 * - η J is not a friction of the ions, which are not there. An ion next to the surface, which feels
 *   some of these E points, is pushed without it (resistivityAt): neither does it exchange momentum
 *   with other populations through the mantle, nor is there a term of their drift (IonDrift).
 * - The electrons must be stopped on the moment nodes that such an E point averages
 *   (feedsElectricFieldInside), before Ohm's law: the first E points outside then see half of
 *   -Ve x B. Cut on the E points only, or on the nodes for the Hall term alone, the ions do not get
 *   the work that -Ve x B takes from the field, and in a wind the field grows at the surface until
 *   the run dies.
 *
 * Does nothing without a planet, if it has no interior, or if it does not reach the patch
 * (actsOnPatch).
 */
template<typename GridLayout>
class PlanetOhm
{
    static constexpr auto dimension = GridLayout::dimension;

public:
    PlanetOhm(std::optional<Planet<dimension>> const& planet, GridLayout const& layout)
        : layout_{layout}
    {
        auto const cellsWithGhosts = grow(layout.AMRBox(), GridLayout::options.field_ghost_width);
        if (planet and planet->hasInterior()
            and planet->reaches(cellsWithGhosts, layout.meshSize()))
            planet_ = planet;
    }

    NO_DISCARD bool actsOnPatch() const { return planet_.has_value(); }

    //! true for an E point where this replaces Ohm's law, core included
    NO_DISCARD bool isInPlanet(auto const& Ecomponent, auto const&... ijk) const
    {
        return actsOnPatch() and isInside_(Ecomponent, localToAMR_(ijk...));
    }

    //! of an E point in the planet, 0 in the core
    NO_DISCARD double resistivityAt(auto const& Ecomponent, auto const&... ijk) const
    {
        return planet_->resistivityAt(positionOf_(Ecomponent, localToAMR_(ijk...)));
    }

    //! true if the electron velocity of this moment node is averaged on an E point of the planet
    template<typename VecField>
    NO_DISCARD bool feedsElectricFieldInside(VecField const& E, auto const&... node) const
    {
        if (not actsOnPatch())
            return false;

        auto const amrNode = localToAMR_(node...);
        for (std::size_t iComponent = 0; iComponent < 3; ++iComponent)
        {
            auto const& Ecomponent = E[iComponent];
            if (isInside_(Ecomponent, amrNode))
                return true;

            // Ex is between two nodes along x: this one is also the upper node of the edge before
            if (iComponent < dimension)
            {
                auto edgeBefore = amrNode;
                --edgeBefore[iComponent];
                if (isInside_(Ecomponent, edgeBefore))
                    return true;
            }
        }
        return false;
    }

    //! points out of the planet are not touched
    template<typename VecField>
    void operator()(VecField const& pressureTerm, VecField const& J, VecField& E) const
    {
        if (not actsOnPatch())
            return;

        setComponentInside_<Component::X>(pressureTerm, J, E);
        setComponentInside_<Component::Y>(pressureTerm, J, E);
        setComponentInside_<Component::Z>(pressureTerm, J, E);
    }

private:
    template<auto component, typename VecField>
    void setComponentInside_(VecField const& pressureTerm, VecField const& J, VecField& E) const
    {
        auto& Ec = E(component);
        layout_.evalOnBox(Ec, [&](auto const&... ijk) {
            auto const position = positionOf_(Ec, localToAMR_(ijk...));
            if (not planet_->contains(position))
                return;

            // J is on the E points
            Ec(ijk...) = planet_->coreContains(position)
                             ? 0.
                             : pressureTerm(component)(ijk...)
                                   + planet_->resistivityAt(position) * J(component)(ijk...);
        });
    }

    Point<int, dimension> localToAMR_(auto const&... ijk) const
    {
        return layout_.localToAMR(Point{ijk...}.as_signed());
    }

    Point<double, dimension> positionOf_(auto const& field,
                                         Point<int, dimension> const& amrIndex) const
    {
        return layout_.fieldNodeCoordinates(field, amrIndex);
    }

    bool isInside_(auto const& field, Point<int, dimension> const& amrIndex) const
    {
        return planet_->contains(positionOf_(field, amrIndex));
    }

    GridLayout layout_;
    std::optional<Planet<dimension>> planet_; // empty when there is nothing to do on this patch
};


} // namespace PHARE::core


#endif // PHARE_CORE_NUMERICS_OHM_PLANET_OHM_HPP
