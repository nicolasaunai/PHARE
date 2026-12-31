#ifndef PHARE_CORE_MODELS_PLANET_HPP
#define PHARE_CORE_MODELS_PLANET_HPP


#include "core/def.hpp"
#include "core/utilities/box/box.hpp"
#include "core/utilities/point/point.hpp"

#include "initializer/dict_utils.hpp"
#include "initializer/data_provider.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <optional>
#include <stdexcept>
#include <string>


namespace PHARE::core
{
/**
 * @brief What a planet is made of, for the electric field (numerics/ohm/planet_ohm.hpp): a
 * perfectly conducting core, if any, in a resistive mantle.
 */
struct PlanetInterior
{
    std::optional<double> coreRadius;
    double mantleResistivity = 0.; //!< 0 only if there is no mantle, the core filling the planet
};


/**
 * @brief The body in the plasma: a disc in 2D, a sphere in 3D. It absorbs the ions. The electric
 * field sees it only if it has an interior.
 *
 * Positions are measured from the AMR index 0, as GridLayout::cellCenteredCoordinates. A surface
 * belongs to what it encloses.
 */
template<std::size_t dim>
class Planet
{
public:
    Planet(Point<double, dim> const& center, double const radius,
           std::optional<PlanetInterior> const& interior = std::nullopt)
        : center_{center}
        , radius_{radius}
        , interior_{interior}
    {
        if (not isFiniteAndPositive_(radius))
            throw std::runtime_error("Planet: radius must be finite and > 0, got "
                                     + std::to_string(radius));
        if (interior_)
            checkInterior_();
    }

    //! the planet declared in the simulation dict, if any
    NO_DISCARD static std::optional<Planet> FROM(initializer::PHAREDict const& simulation)
    {
        if (not simulation.contains("planet"))
            return std::nullopt;

        auto const& planet = simulation["planet"];
        return Planet{
            Point<double, dim>{initializer::parseDimXYZType<double, dim>(planet, "center")},
            planet["radius"].template to<double>(), interiorFROM_(planet)};
    }

    NO_DISCARD bool contains(Point<double, dim> const& position) const
    {
        return isWithin_(radius_, position);
    }

    NO_DISCARD bool coreContains(Point<double, dim> const& position) const
    {
        return interior_ and interior_->coreRadius and isWithin_(*interior_->coreRadius, position);
    }

    NO_DISCARD bool hasInterior() const { return interior_.has_value(); }

    NO_DISCARD bool isResistive() const { return interior_ and interior_->mantleResistivity > 0.; }

    //! the resistivity at a position in the planet: the one of the mantle, 0 in the core
    NO_DISCARD double resistivityAt(Point<double, dim> const& positionInside) const
    {
        return isResistive() and not coreContains(positionInside) ? interior_->mantleResistivity
                                                                  : 0.;
    }

    //! false if no point of the cells of @p box is in the planet
    NO_DISCARD bool reaches(Box<int, dim> const& box, auto const& meshSize) const
    {
        auto nearestPointToCenter = center_;
        for (std::size_t iDir = 0; iDir < dim; ++iDir)
            nearestPointToCenter[iDir] = std::clamp(center_[iDir], box.lower[iDir] * meshSize[iDir],
                                                    (box.upper[iDir] + 1) * meshSize[iDir]);
        return contains(nearestPointToCenter);
    }

    //! a box that holds the cells of the planet, one cell wider on each side: the rounding of the
    //! surface cannot put a point of the planet out of it
    NO_DISCARD Box<int, dim> boxOfItsCells(auto const& meshSize) const
    {
        auto const cellAt = [&](double const position, std::size_t const iDir) {
            return static_cast<int>(std::floor(position / meshSize[iDir]));
        };
        Box<int, dim> cells;
        for (std::size_t iDir = 0; iDir < dim; ++iDir)
        {
            cells.lower[iDir] = cellAt(center_[iDir] - radius_, iDir) - 1;
            cells.upper[iDir] = cellAt(center_[iDir] + radius_, iDir) + 1;
        }
        return cells;
    }

private:
    static bool isFiniteAndPositive_(double const value)
    {
        return value > 0. and std::isfinite(value);
    }

    static std::optional<PlanetInterior> interiorFROM_(initializer::PHAREDict const& planet)
    {
        bool const hasCore   = planet.contains("core_radius");
        bool const hasMantle = planet.contains("mantle_resistivity");
        if (not hasCore and not hasMantle)
            return std::nullopt;

        PlanetInterior interior;
        if (hasCore)
            interior.coreRadius = planet["core_radius"].template to<double>();
        if (hasMantle)
            interior.mantleResistivity = planet["mantle_resistivity"].template to<double>();
        return interior;
    }

    void checkInterior_() const
    {
        auto const& [coreRadius, mantleResistivity] = *interior_;
        bool const isCoreInPlanet
            = not coreRadius or (isFiniteAndPositive_(*coreRadius) and *coreRadius <= radius_);
        if (not isCoreInPlanet)
            throw std::runtime_error("Planet: the core radius must be in ]0, radius], got "
                                     + std::to_string(*coreRadius));

        bool const isAllCore = coreRadius and *coreRadius == radius_;
        bool const isMantleValid
            = isAllCore ? mantleResistivity == 0. : isFiniteAndPositive_(mantleResistivity);
        if (not isMantleValid)
            throw std::runtime_error("Planet: the mantle resistivity must be finite and > 0, "
                                     "or 0 if the planet is all core, got "
                                     + std::to_string(mantleResistivity));
    }

    NO_DISCARD bool isWithin_(double const radius, Point<double, dim> const& position) const
    {
        double squaredDistance = 0.;
        for (std::size_t iDir = 0; iDir < dim; ++iDir)
            squaredDistance += (position[iDir] - center_[iDir]) * (position[iDir] - center_[iDir]);
        return squaredDistance <= radius * radius;
    }

    Point<double, dim> center_;
    double radius_;
    std::optional<PlanetInterior> interior_;
};


/**
 * @brief The cells of a patch, its particle ghost cells included, whose centre is in the planet.
 *
 * All the patches of a level agree on a cell they share. Empty on a patch the planet does not
 * reach, and without a planet.
 */
template<typename GridLayout>
class PlanetCells
{
    static constexpr auto dimension = GridLayout::dimension;

public:
    PlanetCells() = default;

    PlanetCells(std::optional<Planet<dimension>> const& planet, GridLayout const& layout)
    {
        auto const cellsWithGhosts
            = grow(layout.AMRBox(), GridLayout::options.particle_ghost_width);
        if (planet and planet->reaches(cellsWithGhosts, layout.meshSize()))
            onPatch_.emplace(*planet, layout);
    }

    NO_DISCARD bool empty() const { return not onPatch_; }

    NO_DISCARD bool operator()(auto const& cell) const
    {
        return onPatch_
               and onPatch_->planet.contains(onPatch_->layout.cellCenteredCoordinates(Point{cell}));
    }

private:
    struct PlanetOnPatch
    {
        Planet<dimension> planet;
        GridLayout layout;
    };
    std::optional<PlanetOnPatch> onPatch_;
};


} // namespace PHARE::core


#endif // PHARE_CORE_MODELS_PLANET_HPP
