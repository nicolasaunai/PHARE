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
 * @brief The body in the plasma: a disc in 2D, a sphere in 3D. It absorbs the ions.
 *
 * Positions are measured from the AMR index 0, as GridLayout::cellCenteredCoordinates.
 */
template<std::size_t dim>
class Planet
{
public:
    Planet(Point<double, dim> const& center, double const radius)
        : center_{center}
        , radius_{radius}
    {
        if (not(radius > 0.) or not std::isfinite(radius))
            throw std::runtime_error("Planet: radius must be finite and > 0, got "
                                     + std::to_string(radius));
    }

    //! the planet declared in the simulation dict, if any
    NO_DISCARD static std::optional<Planet> FROM(initializer::PHAREDict const& simulation)
    {
        if (not simulation.contains("planet"))
            return std::nullopt;

        auto const& planet = simulation["planet"];
        return Planet{
            Point<double, dim>{initializer::parseDimXYZType<double, dim>(planet, "center")},
            planet["radius"].template to<double>()};
    }

    //! the surface is part of the planet
    NO_DISCARD bool contains(Point<double, dim> const& position) const
    {
        double squaredDistance = 0.;
        for (std::size_t iDir = 0; iDir < dim; ++iDir)
            squaredDistance += (position[iDir] - center_[iDir]) * (position[iDir] - center_[iDir]);
        return squaredDistance <= radius_ * radius_;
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

private:
    Point<double, dim> center_;
    double radius_;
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
