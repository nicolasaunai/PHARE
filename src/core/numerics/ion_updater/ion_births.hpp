#ifndef PHARE_CORE_NUMERICS_ION_UPDATER_ION_BIRTHS_HPP
#define PHARE_CORE_NUMERICS_ION_UPDATER_ION_BIRTHS_HPP


#include "core/data/ions/ion_source.hpp"
#include "core/numerics/interpolator/interpolator.hpp"
#include "core/utilities/box/box_spans.hpp"
#include "core/utilities/point/point.hpp"
#include "core/utilities/range/range.hpp"

#include <cstddef>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>


namespace PHARE::core
{
/**
 * @brief The ions that the sources of the populations create in a patch at each step.
 *
 * They are created in the cells that the patch owns and whose centre is out of the planet: never
 * in a ghost cell. Every level creates its own, under a finer level too: the coarse ions there feed
 * the border of the finer level. They are counted by the finest level that covers their cell, as
 * the absorbed ones.
 *
 * The rates are read once, at construction.
 */
template<typename Ions, typename GridLayout>
class IonBirths
{
    static constexpr auto dimension    = GridLayout::dimension;
    static constexpr auto interp_order = GridLayout::options.interp_order;
    using Source                       = IonSource<dimension>;

public:
    //! @param boxing which cells the patch owns, are in the planet, are under a finer level
    IonBirths(Ions const& ions, auto const& boxing)
        : layout_{boxing.layout}
    {
        for (auto const& pop : ions)
            if (pop.source())
                birthCells_.emplace(pop.name(), birthCellsOf_(*pop.source(), boxing));
    }

    /** @brief Adds the ions born during a step to the domain ions, the density and the flux of
     *  their population.
     *
     * To be called after the ions are pushed to @p newTime: the ions of time n are then all pushed
     * by the electric field that their own moments made, which conserves the momentum. */
    void create(Ions& ions, double const currentTime, double const newTime) const
    {
        for (auto& pop : ions)
            if (pop.source())
                createIonsOf_(pop, birthCells_.at(pop.name()), newTime, newTime - currentTime);
    }


private:
    struct BirthCell
    {
        typename Source::Cell iCell;
        double rate;
        bool countedOnThisLevel; // and not by a finer one
    };

    void createIonsOf_(auto& pop, std::vector<BirthCell> const& birthCells, double const birthTime,
                       double const dt) const
    {
        auto& domainIons           = pop.domainParticles();
        auto const firstNewIon     = domainIons.size();
        double const massPerWeight = pop.mass() * layout_.cellVolume();

        for (auto const& [iCell, rate, countedOnThisLevel] : birthCells)
            pop.source()->forEachBirth(
                iCell, layout_.levelNumber(), rate, birthTime, dt, [&](auto&& ion) {
                    if (countedOnThisLevel)
                        pop.created().add(ion.v, ion.weight * massPerWeight);
                    domainIons.emplace_back(std::move(ion)); // unlike insert, maps its cell
                });

        auto newIons = makeRange(domainIons, firstNewIon, domainIons.size());
        Interpolator<dimension, interp_order>{}(newIons, pop.particleDensity(), pop.flux(),
                                                layout_);
    }

    static std::vector<BirthCell> birthCellsOf_(Source const& source, auto const& boxing)
    {
        auto const cells = cellsOpenToBirths_(boxing);
        if (cells.empty())
            return {};
        auto const rates = source.ratesAt(centresOf_(cells, boxing.layout));

        std::vector<BirthCell> birthCells;
        for (std::size_t i = 0; i < cells.size(); ++i)
            if (rates[i] > 0.)
                birthCells.push_back(
                    {cells[i].toArray(), rates[i], not boxing.isUnderFinerLevel(cells[i])});
        return birthCells;
    }

    // the rate is never asked inside the planet, where it may have no meaning
    static std::vector<Point<int, dimension>> cellsOpenToBirths_(auto const& boxing)
    {
        std::vector<Point<int, dimension>> cells;
        for_each_point(boxing.domainBox, [&](auto const& cell) {
            if (boxing.isOwned(cell) and not boxing.insidePlanet(cell))
                cells.push_back(cell);
        });
        return cells;
    }

    // in the order of the cells: the rates are read back in that order
    static typename Source::Points centresOf_(std::vector<Point<int, dimension>> const& cells,
                                              GridLayout const& layout)
    {
        typename Source::Points centres;
        for (auto const& cell : cells)
        {
            auto const centre = layout.cellCenteredCoordinates(cell);
            for (std::size_t iDir = 0; iDir < dimension; ++iDir)
                centres[iDir].push_back(centre[iDir]);
        }
        return centres;
    }

    GridLayout layout_;
    std::unordered_map<std::string /*population*/, std::vector<BirthCell>> birthCells_;
};

} // namespace PHARE::core


#endif // PHARE_CORE_NUMERICS_ION_UPDATER_ION_BIRTHS_HPP
