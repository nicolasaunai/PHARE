#ifndef PHARE_CORE_NUMERICS_OHM_PLANET_OHM_HPP
#define PHARE_CORE_NUMERICS_OHM_PLANET_OHM_HPP


#include "core/def.hpp"
#include "core/data/grid/gridlayoutdefs.hpp"
#include "core/data/vecfield/vecfield_component.hpp"
#include "core/models/planet.hpp"
#include "core/utilities/box/box.hpp"
#include "core/utilities/index/index.hpp"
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
 * - The electrons are stopped on the nodes of B whose product B Ve such an E point averages
 *   (stopsElectronsAt, read by Ohm's law): the first E points outside then see a part of -Ve x B
 *   only. Cut there, on both sides of the average, the term still gives the ions what it takes from
 *   the field. Cut on the E points only, it does not.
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

    //! true if an E point of the planet averages the product B Ve of this node of the B component
    //! along bAxis
    template<auto bAxis, typename VecField>
    NO_DISCARD bool stopsElectronsAt(VecField const& E, MeshIndex<dimension> const& bNode) const
    {
        if (not actsOnPatch())
            return false;

        constexpr auto iB   = static_cast<std::size_t>(bAxis);
        constexpr auto next = (iB + 1) % 3, afterNext = (iB + 2) % 3;
        auto const amrNode = layout_.localToAMR(bNode.template as<int>());

        // Bz is in the middle of a face with Ex on its two sides along y, and Ey along x
        return hasEpointInside_(E[next], amrNode, afterNext)
               or hasEpointInside_(E[afterNext], amrNode, next);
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

    //! true if one of the two points of this E component around a node of B, along sideAxis, is in
    //! the planet. There is one such point only along an invariant direction
    bool hasEpointInside_(auto const& Ecomponent, Point<int, dimension> const& amrBnode,
                          std::size_t const sideAxis) const
    {
        if (isInside_(Ecomponent, amrBnode))
            return true;
        if (sideAxis >= dimension)
            return false;

        auto otherSide = amrBnode;
        ++otherSide[sideAxis];
        return isInside_(Ecomponent, otherSide);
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
