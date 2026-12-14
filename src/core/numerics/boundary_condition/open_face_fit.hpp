#ifndef PHARE_CORE_NUMERICS_BOUNDARY_CONDITION_OPEN_FACE_FIT_HPP
#define PHARE_CORE_NUMERICS_BOUNDARY_CONDITION_OPEN_FACE_FIT_HPP

#include "core/boundary/boundary_defs.hpp"
#include "core/data/grid/gridlayoutdefs.hpp"
#include "core/def.hpp"
#include "core/numerics/boundary_condition/daughton_injection.hpp"
#include "core/numerics/boundary_condition/open_face_state.hpp"
#include "core/utilities/box/box.hpp"
#include "core/utilities/box/box_spans.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <iterator>
#include <optional>
#include <vector>

/**
 * @file
 * What a level-0 patch measures at an open face (IMPL_SPEC_AMR_v1 section 1.4), with plain
 * particle arrays, fields and a GridLayout, no SAMRAI: the messenger calls bandCellRecords on
 * every level-0 patch that holds cells of the band of an open face, gathers the records of every
 * rank and builds the face table from them (OpenFaceState::rebuild: band sums per face cell, wave
 * amplitude smoothed along the face, ghost state).
 *
 * The band of a face is the faceSumBandDepth layers of cells next to it. For each band cell a
 * patch holds: each population's plain sums over its domain particles in that cell, each particle
 * counted once with its weight (w, w v, w v v: daughton::Sums, no shape function, no field).
 * For a face cell (the first layer, held by the patch that touches the face) also B and P_e
 * there, which only feed the waves: the amplitude of the fast one, and the reference B of the
 * Alfvén one (open_face_alfven.hpp).
 *
 *              face
 *     outside   |  cell 0 |  cell 1 |  cell 2 |   inside ...       (lower face; mirrored on
 *                 face cell  deeper band cells                       an upper one)
 *
 * A face that reads its wave references inside the box (OpenFaceOptions::insideBandOffset) has a
 * second band, the inside band (insideBandLayers): as many layers, that many cells inside,
 * measured the same way, B and P_e on its first layer as if the face were there. The layers
 * between the two bands are not recorded.
 *
 * Why per cell, from the particles of the cell: a fit through a shape function along the face
 * (sums deposited on the nodes with the order-1 hat, then a cell taking the mean of its two
 * nodes) is a smoothed copy of the inside, and every exchange between the reservoir and the
 * inside smooths again: a current sheet crossing the face was flattened there, thinned,
 * reconnected and detached from the face. Summing each particle once, in its own cell, gives
 * each face cell the mean density of its own band, unbiased whatever the profile along the face.
 *
 * Which level fits what: on level 0 the face table holds the whole ghost state. On a finer level
 * a patch touching the face fits the state of its own face cells from its own band (heldBandMean,
 * no communication: a sheet resolved by that level only keeps its fine profile), and takes the
 * wave (a, cf) from the table, for the level-0 cell that contains the fine one.
 */
namespace PHARE::core
{
/**
 * @brief The cells next to a face whose particles a fit sums: the @p depth layers next to the
 * face (the band of the fit, unless told deeper), along the whole of @p patchCells and @p overhang
 * cells beyond it along the face. The open faces take it on the domain without overhang; the
 * Daughton faces on a patch, with the ghost overhang (the cells in front of a neighbour: this patch
 * holds the particles in transit there).
 */
template<std::size_t dim>
NO_DISCARD Box<int, dim> faceSumBand(Box<int, dim> const& patchCells,
                                     BoundaryLocation const location, int const overhang,
                                     int const depth = faceSumBandDepth)
{
    auto const normal      = static_cast<std::size_t>(getDirection(location));
    bool const onLowerFace = getSide(location) == Side::Lower;
    int const deepest      = depth - 1;

    auto band = grow(patchCells, overhang);
    band.lower[normal]
        = onLowerFace ? patchCells.lower[normal] : patchCells.upper[normal] - deepest;
    band.upper[normal]
        = onLowerFace ? patchCells.lower[normal] + deepest : patchCells.upper[normal];
    return band;
}


/**
 * @brief An open face seen from one level-0 patch, in AMR indices: the cells of its band the
 * patch holds (none if the patch is farther from the face than the band), and where the face
 * cells and the face nodes are along the normal. A patch thinner than the band holds part of it:
 * the patches behind it hold the rest.
 */
template<std::size_t dim>
struct OpenFaceBandOnPatch
{
    using Point = std::array<int, dim>;

    /** @param insideBandOfTheFace the inside band of a face that reads its references inside the
     *  box (insideBandLayers): the patch then records its cells too. */
    OpenFaceBandOnPatch(BoundaryLocation const location, Box<int, dim> const& domainCells,
                        Box<int, dim> const& patchCells,
                        std::optional<BandLayers> const insideBandOfTheFace = std::nullopt)
        : normal{static_cast<std::size_t>(getDirection(location))}
        , outward{getSide(location) == Side::Upper ? 1 : -1}
        , faceCellLayer{outward > 0 ? domainCells.upper[normal] : domainCells.lower[normal]}
        , faceNode{outward > 0 ? faceCellLayer + 1 : faceCellLayer}
        , insideBand{insideBandOfTheFace}
        , heldCells{patchCells
                    * faceSumBand(domainCells, location, noOverhang,
                                  measuredBandDepth(insideBandOfTheFace))}
    {
    }

    std::size_t normal;
    int outward;                            //!< +1 on an upper face, -1 on a lower face
    int faceCellLayer;                      //!< index along the normal of the face cells
    int faceNode;                           //!< index along the normal of the face nodes
    std::optional<BandLayers> insideBand;   //!< none for a face that reads no reference inside
    //! the cells of the patch among the layers the face measures (measuredBandDepth)
    std::optional<Box<int, dim>> heldCells;

    NO_DISCARD bool isFaceCell(Point const& cell) const { return cell[normal] == faceCellLayer; }

    //! how many cells inside the face @p cell is: 0 for a face cell
    NO_DISCARD int depthOf(Point const& cell) const
    {
        return outward * (faceCellLayer - cell[normal]);
    }

    //! is @p cell in the band of the fit or in the inside band? Between the two, the layers
    //! that nothing reads
    NO_DISCARD bool isInABand(Point const& cell) const
    {
        int const depth = depthOf(cell);
        return fitBandLayers.hold(depth) or (insideBand and insideBand->hold(depth));
    }

    //! is @p cell in the first layer of the band of the fit, or of the inside band: the cells
    //! whose record holds B and P_e
    NO_DISCARD bool startsABand(Point const& cell) const
    {
        int const depth = depthOf(cell);
        return depth == fitBandLayers.first or (insideBand and depth == insideBand->first);
    }

    //! where a quantity is read at the face, along the normal: the face node where it is primal
    //! there, the face cell (half a cell inside) where it is dual. With @p bandStartDepth: the
    //! same that many cells deeper, as if the face were at the first layer of a band there
    NO_DISCARD int faceIndexFor(QtyCentering const centeringAlongNormal,
                                int const bandStartDepth = 0) const
    {
        int const atTheFace
            = centeringAlongNormal == QtyCentering::primal ? faceNode : faceCellLayer;
        return atTheFace - outward * bandStartDepth;
    }

    //! index along the normal of the node @p depth nodes inside the face
    NO_DISCARD int nodeInside(int const depth) const { return faceNode - outward * depth; }

    //! the cell of the band @p depth cells inside the face from @p faceCell
    NO_DISCARD Point bandCellAt(Point faceCell, int const depth) const
    {
        faceCell[normal] = faceCellLayer - outward * depth;
        return faceCell;
    }

    //! the layers of the band of the fit the patch holds, from the face: all of them, unless the
    //! patch is thinner than that band (a patch that touches the face holds at least one); none
    //! for a patch that does not touch the face
    NO_DISCARD int fitLayersHeld() const
    {
        if (!holdsTheFaceLayer())
            return 0;
        int const layersFromTheFace = heldCells->upper[normal] - heldCells->lower[normal] + 1;
        return std::min(layersFromTheFace, faceSumBandDepth);
    }

    //! does the patch touch the face (it holds the face cells in front of its cells)?
    NO_DISCARD bool holdsTheFaceLayer() const
    {
        return heldCells and heldCells->lower[normal] <= faceCellLayer
               and faceCellLayer <= heldCells->upper[normal];
    }

    //! the face cells the patch holds, none if it does not touch the face
    NO_DISCARD std::optional<Box<int, dim>> heldFaceCells() const
    {
        if (!holdsTheFaceLayer())
            return std::nullopt;
        auto faceCells          = *heldCells;
        faceCells.lower[normal] = faceCellLayer;
        faceCells.upper[normal] = faceCellLayer;
        return faceCells;
    }

private:
    static constexpr int noOverhang = 0; // only domain particles are summed
};


/**
 * @brief Local index, in a field of @p layout with @p centering, of the AMR index @p amrIndex: a
 * primal index k is the node on the lower edge of cell k, a dual index the cell itself.
 */
template<typename GridLayoutT>
NO_DISCARD std::array<std::uint32_t, GridLayoutT::dimension>
localIndexOf(GridLayoutT const& layout,
             std::array<QtyCentering, GridLayoutT::dimension> const& centering,
             std::array<int, GridLayoutT::dimension> const& amrIndex)
{
    std::array<std::uint32_t, GridLayoutT::dimension> local;
    for (std::size_t direction = 0; direction < GridLayoutT::dimension; ++direction)
        local[direction] = static_cast<std::uint32_t>(
            amrIndex[direction] - layout.AMRBox().lower[direction]
            + static_cast<int>(layout.physicalStartIndex(centering[direction],
                                                         static_cast<Direction>(direction))));
    return local;
}


/**
 * @brief The plain sums of the particles of @p particles in @p cell, each counted once with its
 * weight (w, w v, w v v): s0 is the cell's mean density. Only that cell is visited, through the
 * array's cell map.
 */
template<typename ParticleArrayT>
NO_DISCARD daughton::Sums cellSums(ParticleArrayT const& particles,
                                   std::array<int, ParticleArrayT::dimension> const& cell)
{
    using Particle = typename ParticleArrayT::value_type;
    std::vector<Particle> inCell;
    inCell.reserve(particles.nbr_particles_in(cell));
    particles.export_particles(Box<int, ParticleArrayT::dimension>{cell, cell}, inCell,
                               [](Particle const& particle) { return particle; });

    daughton::Sums sums;
    for (auto const& particle : inCell)
        sums.add(particle.weight, particle.v);
    return sums;
}


/**
 * @brief The plain sums per band cell of the face cell @p faceCell, from the particles of one
 * patch alone: the layers of the band it holds (OpenFaceBandOnPatch::fitLayersHeld, at least one:
 * the patch touches the face), divided by their number. A patch thinner than the band uses fewer
 * layers: its fit then depends on the patch layout, though it is statistically equivalent.
 */
template<typename ParticleArrayT, std::size_t dim>
NO_DISCARD daughton::Sums heldBandMean(ParticleArrayT const& particles,
                                       OpenFaceBandOnPatch<dim> const& band,
                                       std::array<int, dim> const& faceCell)
{
    int const layersHeld = band.fitLayersHeld();
    daughton::Sums total;
    for (int depth = 0; depth < layersHeld; ++depth)
        total += cellSums(particles, band.bandCellAt(faceCell, depth));
    total *= 1. / static_cast<double>(layersHeld);
    return total;
}


namespace open_face_fit_detail
{
    /**
     * @brief The points of a field of @p centering that the face cell @p faceCell spans: the
     * cell's own index along the normal and along a dual tangent; along a primal tangent its two
     * nodes i and i + 1, whose mean is the value at the middle of the cell.
     */
    template<std::size_t dim>
    NO_DISCARD Box<int, dim> pointsSpanningFaceCell(std::array<QtyCentering, dim> const& centering,
                                                    std::size_t const normal,
                                                    std::array<int, dim> const& faceCell)
    {
        Box<int, dim> points{faceCell, faceCell};
        for (std::size_t direction = 0; direction < dim; ++direction)
            if (direction != normal and centering[direction] == QtyCentering::primal)
                points.upper[direction] += 1;
        return points;
    }


    /**
     * @brief The mean of @p field over a face cell, at @p indexAlongNormal along the normal:
     * along each tangent the cell itself where the field is dual, its two nodes where it is
     * primal. Only values of the patch's own cells and nodes are read.
     */
    template<typename FieldT, typename GridLayoutT>
    NO_DISCARD double
    meanOverFaceCell(FieldT const& field, GridLayoutT const& layout, std::size_t const normal,
                     std::array<int, GridLayoutT::dimension> faceCell, int const indexAlongNormal)
    {
        constexpr std::size_t dim = GridLayoutT::dimension;
        auto const centering      = GridLayoutT::centering(field.physicalQuantity());
        faceCell[normal]          = indexAlongNormal;
        auto const points         = pointsSpanningFaceCell<dim>(centering, normal, faceCell);

        double total = 0.;
        for_each_point(points, [&](auto const& point) {
            total += field(localIndexOf(layout, centering, point.toArray()));
        });
        return total / static_cast<double>(points.size());
    }


    //! the sums of each population in @p cell, in the ions' order
    template<typename ParticleArrayT>
    NO_DISCARD std::vector<daughton::Sums>
    sumsOfEachPopulation(std::vector<ParticleArrayT const*> const& populations,
                         std::array<int, ParticleArrayT::dimension> const& cell)
    {
        std::vector<daughton::Sums> sums;
        sums.reserve(populations.size());
        std::ranges::transform(
            populations, std::back_inserter(sums),
            [&](ParticleArrayT const* particles) { return cellSums(*particles, cell); });
        return sums;
    }
} // namespace open_face_fit_detail


/**
 * @brief B at the first cell of a band (@p bandStartCell: a face cell, or the first cell of the
 * inside band): each component at the face along the normal (faceIndexFor), as if the face were
 * at that cell, its mean over the cell along the face (meanOverFaceCell).
 */
template<std::size_t dim, typename VecFieldT, typename GridLayoutT>
NO_DISCARD std::array<double, 3> magneticFieldOfFaceCell(VecFieldT const& B,
                                                         GridLayoutT const& layout,
                                                         OpenFaceBandOnPatch<dim> const& band,
                                                         std::array<int, dim> const& bandStartCell)
{
    int const bandStartDepth = band.depthOf(bandStartCell);
    std::array<double, 3> Bcell;
    for (std::size_t component = 0; component < 3; ++component)
    {
        auto const& Bcomponent = B[component];
        auto const centering   = GridLayoutT::centering(Bcomponent.physicalQuantity());
        Bcell[component]       = open_face_fit_detail::meanOverFaceCell(
            Bcomponent, layout, band.normal, bandStartCell,
            band.faceIndexFor(centering[band.normal], bandStartDepth));
    }
    return Bcell;
}


/**
 * @brief P_e at the first cell of a band (@p bandStartCell, as magneticFieldOfFaceCell): its mean
 * over the cell along the face, at node 1 inside the face, as if the face were at that cell.
 * Nothing if @p Pe is null (not computed yet: a level being created) or not finite there (never
 * computed on this patch data: the first step after a level-0 rebalance, which does not move P_e).
 */
template<std::size_t dim, typename FieldT, typename GridLayoutT>
NO_DISCARD std::optional<double>
electronPressureOfFaceCell(FieldT const* Pe, GridLayoutT const& layout,
                           OpenFaceBandOnPatch<dim> const& band,
                           std::array<int, dim> const& bandStartCell)
{
    if (Pe == nullptr)
        return std::nullopt;
    constexpr int firstNodeInside = 1;
    double const value            = open_face_fit_detail::meanOverFaceCell(
        *Pe, layout, band.normal, bandStartCell,
        band.nodeInside(firstNodeInside + band.depthOf(bandStartCell)));
    if (!std::isfinite(value))
        return std::nullopt;
    return value;
}


/**
 * @brief What this patch measures in the band of one open face (and in its inside band, for a
 * face that reads its reference there): one record per band cell it holds, for the face table
 * (OpenFaceState::rebuild). Nothing if it holds none.
 *
 * @param populations the domain particles of every population on the patch, in the ions' order:
 * the sums of a record keep it. They must hold every particle once (the particle exchange done).
 * @param B the magnetic field, read on the patch's own cells and nodes only.
 * @param Pe the electron pressure; null where it is not computed yet: the records then hold NaN,
 * and the table has no wave there.
 */
template<std::size_t dim, typename ParticleArrayT, typename PressureFieldT, typename VecFieldT,
         typename GridLayoutT>
NO_DISCARD std::vector<BandCellRecord<dim>>
bandCellRecords(OpenFaceBandOnPatch<dim> const& band,
                std::vector<ParticleArrayT const*> const& populations, VecFieldT const& B,
                PressureFieldT const* Pe, GridLayoutT const& layout)
{
    std::vector<BandCellRecord<dim>> records;
    if (!band.heldCells)
        return records;

    records.reserve(band.heldCells->size());
    for_each_point(*band.heldCells, [&](auto const& point) {
        auto const cell = point.toArray();
        if (!band.isInABand(cell))
            return;
        BandCellRecord<dim> record{
            .cell = cell, .sums = open_face_fit_detail::sumsOfEachPopulation(populations, cell)};
        if (band.startsABand(cell))
        {
            record.B  = magneticFieldOfFaceCell(B, layout, band, cell);
            record.Pe = electronPressureOfFaceCell(Pe, layout, band, cell)
                            .value_or(BandCellRecord<dim>::notMeasuredHere);
        }
        records.push_back(std::move(record));
    });
    return records;
}

} // namespace PHARE::core

#endif // PHARE_CORE_NUMERICS_BOUNDARY_CONDITION_OPEN_FACE_FIT_HPP
