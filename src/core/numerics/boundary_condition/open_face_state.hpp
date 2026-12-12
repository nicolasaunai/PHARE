#ifndef PHARE_CORE_NUMERICS_BOUNDARY_CONDITION_OPEN_FACE_STATE_HPP
#define PHARE_CORE_NUMERICS_BOUNDARY_CONDITION_OPEN_FACE_STATE_HPP

#include "core/boundary/boundary_defs.hpp"
#include "core/def.hpp"
#include "core/numerics/boundary_condition/daughton_injection.hpp"
#include "core/numerics/boundary_condition/open_face_alfven.hpp"
#include "core/numerics/boundary_condition/open_face_ghost_state.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <limits>
#include <map>
#include <optional>
#include <span>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace PHARE::core
{
//! layers of cells next to a face whose particles a face cell's fit sums (open_face_fit.hpp)
inline constexpr int faceSumBandDepth = 3;


/**
 * @brief What one rank measures in one level-0 cell of the band of an open face, before the
 * face table is built from the records of every rank (open_face_fit.hpp says what and why).
 */
template<std::size_t dim>
struct BandCellRecord
{
    static constexpr double notMeasuredHere = std::numeric_limits<double>::quiet_NaN();
    static constexpr std::array<double, 3> BNotMeasuredHere{notMeasuredHere, notMeasuredHere,
                                                            notMeasuredHere};

    std::array<int, dim> cell;        //!< AMR index of the level-0 cell
    std::vector<daughton::Sums> sums; //!< per population, in the ions' order: the plain sums of
                                      //!< its domain particles in the cell
    //! B of a face cell; NaN for a deeper cell
    std::array<double, 3> B = BNotMeasuredHere;
    double Pe = notMeasuredHere; //!< P_e of a face cell; NaN deeper, or not computed yet
};


//! the squares of B at a face cell, along the face (tangents) and along the normal
struct FaceMagneticSquares
{
    double Bt2 = 0.;
    double Bn2 = 0.;
};

//! B^2 of @p B split along the face and along the normal
inline FaceMagneticSquares magneticSquaresOf(std::array<double, 3> const& B,
                                             std::size_t const normal)
{
    FaceMagneticSquares squares;
    for (std::size_t component = 0; component < 3; ++component)
    {
        auto& square = component == normal ? squares.Bn2 : squares.Bt2;
        square += B[component] * B[component];
    }
    return squares;
}


/** @brief The extent of an open face on level 0, in cells. */
template<std::size_t dim>
struct FaceExtent
{
    //! the first level-0 face cell along each tangent; along the normal, the layer of cells
    //! just inside the face
    std::array<int, dim> lowerCell;
    //! the last level-0 face cell along each tangent; along the normal, the same layer
    std::array<int, dim> upperCell;
    std::array<bool, dim> periodic; //!< true where the domain is periodic along that tangent
};


namespace open_face_table_detail
{
    //! s0, s1 (3), s2 (6)
    inline constexpr std::size_t valuesPerSums = 10;
    static_assert(sizeof(daughton::Sums) == valuesPerSums * sizeof(double));

    inline constexpr std::size_t valuesPerB  = 3;
    inline constexpr std::size_t valuesPerPe = 1;

    //! cell, the sums of each population, B, Pe
    template<std::size_t dim>
    constexpr std::size_t packedRecordSize(std::size_t const nbrPopulations)
    {
        return dim + valuesPerSums * nbrPopulations + valuesPerB + valuesPerPe;
    }

    inline void appendSums(std::vector<double>& flat, daughton::Sums const& sums)
    {
        flat.push_back(sums.s0);
        flat.insert(flat.end(), sums.s1.begin(), sums.s1.end());
        flat.insert(flat.end(), sums.s2.begin(), sums.s2.end());
    }

    inline daughton::Sums sumsFrom(std::span<double const> const values)
    {
        daughton::Sums sums;
        sums.s0 = values[0];
        std::ranges::copy(values.subspan(1, sums.s1.size()), sums.s1.begin());
        std::ranges::copy(values.subspan(1 + sums.s1.size(), sums.s2.size()), sums.s2.begin());
        return sums;
    }

    template<std::size_t dim>
    void appendRecord(std::vector<double>& flat, BandCellRecord<dim> const& record)
    {
        for (auto const index : record.cell)
            flat.push_back(static_cast<double>(index)); // exact: |index| < 2^53
        for (auto const& sums : record.sums)
            appendSums(flat, sums);
        flat.insert(flat.end(), record.B.begin(), record.B.end());
        flat.push_back(record.Pe);
    }

    template<std::size_t dim>
    BandCellRecord<dim> recordFrom(std::span<double const> const values,
                                   std::size_t const nbrPopulations)
    {
        BandCellRecord<dim> record;
        for (std::size_t direction = 0; direction < dim; ++direction)
            record.cell[direction] = static_cast<int>(values[direction]);
        auto sumsValues = values.subspan(dim, valuesPerSums * nbrPopulations);
        record.sums.reserve(nbrPopulations);
        for (std::size_t population = 0; population < nbrPopulations; ++population)
            record.sums.push_back(
                sumsFrom(sumsValues.subspan(population * valuesPerSums, valuesPerSums)));
        auto const fields = values.subspan(dim + valuesPerSums * nbrPopulations);
        std::ranges::copy(fields.first(valuesPerB), record.B.begin());
        record.Pe = fields[valuesPerB];
        return record;
    }

    //! the bits of every value of a record: a total order, NaN included
    template<std::size_t dim>
    std::vector<std::uint64_t> bitsOf(BandCellRecord<dim> const& record)
    {
        std::vector<double> flat;
        appendRecord(flat, record);
        std::vector<std::uint64_t> bits(flat.size());
        std::ranges::transform(flat, bits.begin(), [](double const value) {
            return std::bit_cast<std::uint64_t>(value);
        });
        return bits;
    }
} // namespace open_face_table_detail


/**
 * @brief The records as flat doubles, for MPI: every record has the same size for a given number
 * of populations (open_face_table_detail::packedRecordSize).
 */
template<std::size_t dim>
NO_DISCARD std::vector<double>
packedBandCellRecords(std::vector<BandCellRecord<dim>> const& records)
{
    using namespace open_face_table_detail;
    std::vector<double> flat;
    if (records.empty())
        return flat;

    auto const nbrPopulations = records.front().sums.size();
    bool const sameSize       = std::ranges::all_of(
        records, [&](auto const& record) { return record.sums.size() == nbrPopulations; });
    if (!sameSize)
        throw std::runtime_error("open face: records with different numbers of populations");

    flat.reserve(records.size() * packedRecordSize<dim>(nbrPopulations));
    for (auto const& record : records)
        appendRecord(flat, record);
    return flat;
}


//! the records packed by packedBandCellRecords()
template<std::size_t dim>
NO_DISCARD std::vector<BandCellRecord<dim>>
unpackedBandCellRecords(std::span<double const> const flat, std::size_t const nbrPopulations)
{
    using namespace open_face_table_detail;
    auto const recordSize = packedRecordSize<dim>(nbrPopulations);
    if (flat.size() % recordSize != 0)
        throw std::runtime_error("open face: " + std::to_string(flat.size())
                                 + " packed values are not whole records of "
                                 + std::to_string(recordSize));

    std::vector<BandCellRecord<dim>> records;
    records.reserve(flat.size() / recordSize);
    for (std::size_t start = 0; start < flat.size(); start += recordSize)
        records.push_back(recordFrom<dim>(flat.subspan(start, recordSize), nbrPopulations));
    return records;
}


/**
 * @brief The face table of one open face: the ghost state of every level-0 face cell, the same
 * on every rank, shared by the particle conditions of the face on every level (IMPL_SPEC_AMR_v1
 * sections 1 and 2; what is fitted, and why per cell: open_face_fit.hpp). The B and E
 * conditions do not read it: the ghost B is a plain mirror.
 *
 * The messenger gathers the records of every rank once per coarse step and rebuilds the table;
 * the particle conditions read it on any level (cellGhost):
 * - a level-L cell is in the level-0 cell of index i >> L along each tangent (refinement ratio
 *   2): the state is piecewise constant along the face;
 * - along a periodic tangent the table wraps, along another one a cell beyond an end (a corner
 *   ghost cell the face rules) takes the end cell's state: every cell has a state.
 *
 * Indices are AMR indices, all dimensions given; the component along the normal of a cell read
 * is ignored.
 */
template<std::size_t dim>
class OpenFaceState
{
    static_assert(dim > 0 and dim < 4, "Only dimensions 1,2,3 are supported.");

public:
    using Point = std::array<int, dim>;

    /**
     * @brief A face whose side is not known: its table can only be filled by set() (tests);
     * rebuild() needs the side (the direction of the incoming wave, which way is inside) and
     * refuses.
     */
    OpenFaceState(OpenFaceOptions const& options, std::size_t const normal)
        : options_{options}
        , normal_{normal}
        , tangentDirections_{tangentsOf_(normal)}
    {
        if (normal_ >= dim)
            throw std::runtime_error("OpenFaceState: normal direction " + std::to_string(normal_)
                                     + " in dimension " + std::to_string(dim));
    }

    OpenFaceState(OpenFaceOptions const& options, BoundaryLocation const location)
        : OpenFaceState{options, static_cast<std::size_t>(getDirection(location))}
    {
        side_ = getSide(location);
    }

    NO_DISCARD OpenFaceOptions const& options() const { return options_; }
    NO_DISCARD std::size_t normal() const { return normal_; }


    /**
     * @brief The table from the records of every rank, in any order and however split.
     *
     * Every cell of the band (faceSumBandDepth layers) must have a record. Then:
     * - each face cell's slab: the sums of its band's cells added in the order of their cells
     *   (so the result does not depend on the order of the records, nor on the patches that
     *   sent them), divided by faceSumBandDepth: per band cell, so s0 is the band's mean
     *   density; B and P_e from the face cell's own record. A cell held by overlapping patches
     *   comes once per patch: its records are added too (the patch that does not own the cell
     *   holds no particle there), in the order of their values, and the first gives B and P_e;
     * - the slow reference of the incoming wave: W <- W_target + (W - W_target) exp(-dt /
     *   waveMemory), from the slab (waveReferenceTarget); W_target itself for a cell met
     *   for the first time, waveMemory = 0, or dt <= 0; W kept where W_target is not known (P_e
     *   not known, a value not finite);
     * - the references of the incoming Alfvén wave (open_face_alfven.hpp), the bulk velocity of
     *   the fit and B, relaxed by the same law as W; none at all without wave memory, kept
     *   where B or the bulk velocity is not known;
     * - the amplitude a of each cell from its own fitted state (faceCellWave, against W where
     *   waveMemory > 0), a = 0 where P_e is not known (NaN);
     * - a smoothed along each tangent in turn, (1/4, 1/2, 1/4) over the cells, wrapping along a
     *   periodic tangent, repeating the end cell beyond another end; a cell with no wave (P_e not
     *   known, cf = 0) gives 0 to its neighbours and keeps a = 0;
     * - the ghost state of each cell: its own fitted state with its smoothed a (ghostStateWith).
     *
     * The control a is smoothed, not the state the ghost particles are drawn from: smoothing the
     * state along the face flattens what varies on a few cells, a bias the face would inject.
     *
     * @param populationMasses the mass of each population, in the ions' order.
     * @param dt the coarse time step since the last rebuild; <= 0: the first fit, W = W_target.
     */
    void rebuild(std::vector<BandCellRecord<dim>> records,
                 std::vector<double> const& populationMasses, FaceExtent<dim> const& extent,
                 double const dt)
    {
        if (!side_)
            throw std::runtime_error("open face: the side of the face is not known: build the "
                                     "OpenFaceState from its BoundaryLocation");
        auto const tableExtent = checked_(extent);
        throwIfMisplaced_(records, tableExtent, populationMasses.size());
        auto const measured = bandMeansOf_(inCellOrder_(std::move(records)), tableExtent);
        throwIfIncomplete_(measured, tableExtent);

        auto fitted  = fittedCells_(measured, populationMasses, dt);
        auto const a = smoothedAlongTheFace_(amplitudesOf_(measured, fitted), tableExtent);
        // replaced only now: fittedCells_ reads the W of the last rebuild in it
        table_  = tableOf_(measured, std::move(fitted), a);
        extent_ = tableExtent;
    }


    //! empties the table: tests, and whatever must start the wave reference afresh
    void forget()
    {
        table_.clear();
        extent_ = FaceExtent<dim>{};
    }


    /**
     * @brief Tests only: the ghost state of a level-0 face cell, set directly (no fit, no W),
     * and its Alfvén reference if given. The table then spans the cells set, not periodic.
     */
    void set(int const level, Point const& faceCell, FaceCellGhost ghost,
             std::optional<AlfvenReference> const alfvenReference = std::nullopt)
    {
        if (level != 0)
            throw std::runtime_error("OpenFaceState::set: the face table is on level 0, not "
                                     + std::to_string(level));
        auto const cell = projected_(faceCell);
        widenExtentTo_(cell);
        table_.insert_or_assign(cell,
                                FaceCellState{std::nullopt, alfvenReference, std::move(ghost)});
    }


    /**
     * @brief The state a face cell of level @p level injects for one population: the ghost state
     * of the level-0 face cell that contains it (n, U, P / m). Empty (n = 0) for a population the
     * table does not hold.
     *
     * @throws std::runtime_error if the table is empty (never built): a fill before the first fit
     * would otherwise inject nothing silently.
     */
    NO_DISCARD daughton::Moments cellGhost(int const level, Point const& faceCell,
                                           std::size_t const population) const
    {
        auto const& ghost = stateOfFaceCell_(level, faceCell).ghost;
        if (population >= ghost.populations.size())
            return daughton::Moments{};
        return ghost.populations[population];
    }


    /**
     * @brief The amplitude a of the incoming wave of a level-0 face cell, after its smoothing
     * along the face: what the cell's ghost state carries. No boundary condition reads it (the
     * ghost B is a plain mirror): it shows the wave the table holds.
     *
     * @throws std::runtime_error if the table is empty, as cellGhost.
     */
    NO_DISCARD double amplitudeOfCell(Point const& faceCell) const
    {
        constexpr int rootLevel = 0;
        return stateOfFaceCell_(rootLevel, faceCell).ghost.a;
    }


    /**
     * @brief The incoming wave {a, cf} of the level-0 face cell that contains the level-@p level
     * cell @p faceCell: a refined level fits the state of its own cells, the wave (slow, smooth
     * along the face) comes from the table.
     *
     * @throws std::runtime_error if the table is empty, as cellGhost.
     */
    NO_DISCARD FaceCellWave waveOfCell(int const level, Point const& faceCell) const
    {
        auto const& ghost = stateOfFaceCell_(level, faceCell).ghost;
        return {.a = ghost.a, .cf = ghost.cf};
    }


    /**
     * @brief The references of the incoming Alfvén wave of the level-0 face cell that contains
     * the level-@p level cell @p faceCell (open_face_alfven.hpp); none without wave memory, or
     * before the cell had B and a bulk velocity.
     *
     * @throws std::runtime_error if the table is empty, as cellGhost.
     */
    NO_DISCARD std::optional<AlfvenReference> alfvenReferenceOfCell(int const level,
                                                                    Point const& faceCell) const
    {
        return stateOfFaceCell_(level, faceCell).alfvenReference;
    }


    /**
     * @brief Does the level-@p level face node @p faceNode also lie on another non-periodic face
     * of the domain (an edge or a corner of the box)? From the extent of the table: along a
     * non-periodic tangent, the nodes at both ends of the face (refinement ratio 2 per level). A
     * table built by set() spans the cells set.
     */
    NO_DISCARD bool liesOnAnotherPhysicalFace(int const level, Point const& faceNode) const
    {
        int const nodesPerLevel0Cell = 1 << level;
        return std::ranges::any_of(tangents_(), [&](std::size_t const tangent) {
            if (extent_.periodic[tangent])
                return false;
            int const firstNode = extent_.lowerCell[tangent] * nodesPerLevel0Cell;
            int const lastNode  = (extent_.upperCell[tangent] + 1) * nodesPerLevel0Cell;
            return faceNode[tangent] == firstNode or faceNode[tangent] == lastNode;
        });
    }


private:
    //! one level-0 face cell: the slow references of its incoming waves, and its ghost state
    struct FaceCellState
    {
        std::optional<double> W; //!< none for a cell set directly, or never known
        //! none without wave memory, for a cell set directly, or never known
        std::optional<AlfvenReference> alfvenReference;
        FaceCellGhost ghost;
    };
    using Table = std::map<Point, FaceCellState>; //!< keyed by the face cell, normal entry 0

    //! what the band of one face cell measured, its layers added
    struct MeasuredCell
    {
        std::vector<daughton::Sums> meanSumsPerBandCell; //!< per population
        std::array<double, 3> B = BandCellRecord<dim>::BNotMeasuredHere;
        double Pe               = BandCellRecord<dim>::notMeasuredHere;
        std::array<bool, faceSumBandDepth> layersHeld{}; //!< by depth: a record was added

        /**
         * @brief Add the record of the band cell @p depth cells inside the face. B and P_e come
         * from the first face record only: the records come in cell-then-value order
         * (inCellOrder_), so the choice does not depend on the ranks.
         */
        void add(BandCellRecord<dim> const& record, int const depth)
        {
            meanSumsPerBandCell.resize(record.sums.size());
            for (std::size_t population = 0; population < record.sums.size(); ++population)
                meanSumsPerBandCell[population] += record.sums[population];

            auto const layer             = static_cast<std::size_t>(depth);
            bool const isFirstFaceRecord = layer == 0 and !layersHeld[0];
            if (isFirstFaceRecord)
            {
                B  = record.B;
                Pe = record.Pe;
            }
            layersHeld[layer] = true;
        }

        //! divided by faceSumBandDepth, so that s0 is the band's mean density
        void scaleToOneBandCell()
        {
            constexpr double perBandCell = 1. / faceSumBandDepth;
            for (auto& sums : meanSumsPerBandCell)
                sums *= perBandCell;
        }

        bool holdsEveryLayer() const { return std::ranges::all_of(layersHeld, std::identity{}); }
    };
    using Measured = std::map<Point, MeasuredCell>;

    //! a cell during rebuild, between its fit and its ghost state
    struct FittedCell
    {
        std::vector<PopulationFit> fits; //!< the cell's input views them
        std::optional<double> W;
        std::optional<AlfvenReference> alfvenReference;
        FaceCellWave wave; //!< from the cell's own state, before a is smoothed
    };
    using FittedCells = std::map<Point, FittedCell>;
    using Amplitudes  = std::map<Point, std::optional<double>>; //!< none: the cell has no wave


    //! the directions along the face, in its first dim - 1 entries
    static std::array<std::size_t, dim> tangentsOf_(std::size_t const normal)
    {
        std::array<std::size_t, dim> tangents{};
        std::size_t count = 0;
        for (std::size_t direction = 0; direction < dim; ++direction)
            if (direction != normal)
            {
                tangents[count] = direction;
                ++count;
            }
        return tangents;
    }

    //! the directions along the face
    std::span<std::size_t const> tangents_() const
    {
        return std::span<std::size_t const>{tangentDirections_.data(), dim - 1};
    }


    //! the index of a cell with the component along the normal dropped: its face cell
    Point projected_(Point cell) const
    {
        cell[normal_] = 0;
        return cell;
    }

    FaceExtent<dim> checked_(FaceExtent<dim> extent) const
    {
        extent.periodic[normal_] = false;
        if (extent.upperCell[normal_] != extent.lowerCell[normal_])
            throw std::runtime_error("open face: the extent spans more than one layer of cells");
        for (auto const tangent : tangents_())
            if (extent.upperCell[tangent] < extent.lowerCell[tangent])
                throw std::runtime_error("open face: an empty extent along direction "
                                         + std::to_string(tangent));
        return extent;
    }

    //! cells along @p tangent
    static int cellCountAlong_(FaceExtent<dim> const& extent, std::size_t const tangent)
    {
        return extent.upperCell[tangent] - extent.lowerCell[tangent] + 1;
    }

    //! the table cell holding @p cell: wrapped along a periodic tangent, the end cell beyond an
    //! end of a non-periodic one
    Point resolvedOn_(FaceExtent<dim> const& extent, Point cell) const
    {
        cell = projected_(cell);
        for (auto const tangent : tangents_())
        {
            int const lower = extent.lowerCell[tangent];
            int const upper = extent.upperCell[tangent];
            if (extent.periodic[tangent])
            {
                int const period = cellCountAlong_(extent, tangent);
                cell[tangent]    = lower + ((cell[tangent] - lower) % period + period) % period;
            }
            else
                cell[tangent] = std::clamp(cell[tangent], lower, upper);
        }
        return cell;
    }

    void widenExtentTo_(Point const& cell)
    {
        if (table_.empty())
        {
            extent_ = FaceExtent<dim>{cell, cell, {}};
            return;
        }
        for (std::size_t direction = 0; direction < dim; ++direction)
        {
            extent_.lowerCell[direction] = std::min(extent_.lowerCell[direction], cell[direction]);
            extent_.upperCell[direction] = std::max(extent_.upperCell[direction], cell[direction]);
        }
    }


    // ---------------------------------------------------------------- rebuild

    //! the order in which the sums of a face cell are added, whatever the order of the records:
    //! by cell, then (a cell held by overlapping patches) by the bits of their values
    static std::vector<BandCellRecord<dim>> inCellOrder_(std::vector<BandCellRecord<dim>> records)
    {
        std::ranges::sort(records, [](auto const& record, auto const& other) {
            if (record.cell != other.cell)
                return record.cell < other.cell;
            return std::ranges::lexicographical_compare(open_face_table_detail::bitsOf(record),
                                                        open_face_table_detail::bitsOf(other));
        });
        return records;
    }

    //! how many cells inside the face @p cell is: 0 for a face cell
    int depthOf_(Point const& cell, FaceExtent<dim> const& extent) const
    {
        int const faceLayer = extent.lowerCell[normal_];
        return *side_ == Side::Lower ? cell[normal_] - faceLayer : faceLayer - cell[normal_];
    }

    bool isInTheBand_(Point const& cell, FaceExtent<dim> const& extent) const
    {
        int const depth             = depthOf_(cell, extent);
        bool const withinBandDepth  = depth >= 0 and depth < faceSumBandDepth;
        bool const withinFaceExtent = std::ranges::all_of(tangents_(), [&](auto const tangent) {
            return cell[tangent] >= extent.lowerCell[tangent]
                   and cell[tangent] <= extent.upperCell[tangent];
        });
        return withinBandDepth and withinFaceExtent;
    }

    void throwIfMisplaced_(std::vector<BandCellRecord<dim>> const& records,
                           FaceExtent<dim> const& extent, std::size_t const nbrPopulations) const
    {
        for (auto const& record : records)
        {
            if (!isInTheBand_(record.cell, extent))
                throw std::runtime_error("open face: a record at " + describe_(record.cell)
                                         + " is not in the band of the face");
            if (record.sums.size() != nbrPopulations)
                throw std::runtime_error("open face: a record does not hold one sum per "
                                         "population");
        }
    }

    /**
     * @brief Each face cell's band, its records added in the order of @p sorted (inCellOrder_),
     * per band cell; B and P_e from the face cell's first record.
     */
    Measured bandMeansOf_(std::vector<BandCellRecord<dim>> const& sorted,
                          FaceExtent<dim> const& extent) const
    {
        Measured measured;
        for (auto const& record : sorted)
            measured[projected_(record.cell)].add(record, depthOf_(record.cell, extent));
        for (auto& [faceCell, band] : measured)
            band.scaleToOneBandCell();
        return measured;
    }

    std::size_t faceCellCount_(FaceExtent<dim> const& extent) const
    {
        std::size_t count = 1;
        for (auto const tangent : tangents_())
            count *= static_cast<std::size_t>(cellCountAlong_(extent, tangent));
        return count;
    }

    void throwIfIncomplete_(Measured const& measured, FaceExtent<dim> const& extent) const
    {
        auto const expected = faceCellCount_(extent);
        if (measured.size() != expected)
            throw std::runtime_error("open face: the records cover "
                                     + std::to_string(measured.size()) + " of the "
                                     + std::to_string(expected) + " face cells");

        for (auto const& [faceCell, band] : measured)
            if (!band.holdsEveryLayer())
                throw std::runtime_error("open face: the band of the face cell "
                                         + describe_(faceCell) + " misses some of its "
                                         + std::to_string(faceSumBandDepth) + " cells");
    }

    //! each cell from its own sums: fits, the wave references, and a before the smoothing
    FittedCells fittedCells_(Measured const& measured, std::vector<double> const& populationMasses,
                             double const dt) const
    {
        FittedCells fitted;
        for (auto const& [faceCell, band] : measured)
        {
            auto fits            = fitsOf_(band.meanSumsPerBandCell, populationMasses);
            auto const input     = inputOf_(fits, band);
            auto const* previous = previousStateOf_(faceCell);
            auto const W = waveReference_(previous, waveReferenceTargetOf_(input, band), dt);
            auto const alfvenReference
                = alfvenReference_(previous, alfvenReferenceTargetOf_(fits, band), dt);
            auto const wave = waveOf_(input, band, W);
            fitted.emplace(faceCell, FittedCell{std::move(fits), W, alfvenReference, wave});
        }
        return fitted;
    }

    //! the cell's state of the last rebuild; null for a cell met for the first time
    FaceCellState const* previousStateOf_(Point const& faceCell) const
    {
        auto const found = table_.find(faceCell);
        return found == table_.end() ? nullptr : &found->second;
    }

    //! the slow reference W (wave_memory), from the cell's W of the last rebuild; none: unknown
    std::optional<double> waveReference_(FaceCellState const* previous,
                                         std::optional<double> const Wtarget, double const dt) const
    {
        bool const hasLastW = previous != nullptr and previous->W.has_value();
        if (!Wtarget) // W is not moved by a value that is not known
            return hasLastW ? previous->W : std::nullopt;

        bool const relaxesNow = hasLastW and options_.remembersTheWaves() and dt > 0.;
        if (!relaxesNow)
            return Wtarget;
        double const fraction = daughton::relaxFraction(dt, options_.waveMemory);
        return daughton::relax(*previous->W, *Wtarget, fraction);
    }

    /**
     * @brief The current values the Alfvén references relax to: the bulk velocity of the fit and
     * B. None without wave memory (no reference at all, as no W), nor where B or the bulk
     * velocity is not known (they keep their last value: a value not finite would stay for good).
     */
    std::optional<AlfvenReference> alfvenReferenceTargetOf_(std::vector<PopulationFit> const& fits,
                                                            MeasuredCell const& band) const
    {
        if (!options_.remembersTheWaves() or !magneticFieldKnown_(band))
            return std::nullopt;
        auto const bulk
            = open_face_detail::bulkOf(open_face_detail::populationStatesOf(fits), normal_);
        bool const bulkVelocityKnown
            = bulk.rho > 0. and std::ranges::all_of(bulk.u, [](double const component) {
                  return std::isfinite(component);
              });
        if (!bulkVelocityKnown)
            return std::nullopt;
        return AlfvenReference{.U = bulk.u, .B = band.B};
    }

    //! the Alfvén references (wave_memory), from the cell's of the last rebuild: the law of W
    std::optional<AlfvenReference> alfvenReference_(FaceCellState const* previous,
                                                    std::optional<AlfvenReference> const& target,
                                                    double const dt) const
    {
        bool const hasLastReference = previous != nullptr and previous->alfvenReference;
        if (!target) // not moved by a value that is not known
            return hasLastReference ? previous->alfvenReference : std::nullopt;

        bool const relaxesNow = hasLastReference and options_.remembersTheWaves() and dt > 0.;
        if (!relaxesNow)
            return target;
        double const fraction = daughton::relaxFraction(dt, options_.waveMemory);
        return relax(*previous->alfvenReference, *target, fraction);
    }

    static std::vector<PopulationFit> fitsOf_(std::vector<daughton::Sums> const& sums,
                                              std::vector<double> const& populationMasses)
    {
        std::vector<PopulationFit> fits;
        fits.reserve(sums.size());
        for (std::size_t population = 0; population < sums.size(); ++population)
            fits.push_back(
                PopulationFit{daughton::toMoments(sums[population]), populationMasses[population]});
        return fits;
    }

    static bool electronPressureKnown_(MeasuredCell const& band) { return std::isfinite(band.Pe); }

    static bool magneticFieldKnown_(MeasuredCell const& band)
    {
        return std::ranges::all_of(band.B,
                                   [](double const component) { return std::isfinite(component); });
    }

    //! @p fits must outlive the input, which only views them
    FaceCellInput inputOf_(std::vector<PopulationFit> const& fits, MeasuredCell const& band) const
    {
        auto const squares = magneticSquaresOf(band.B, normal_);
        return {.populations = fits,
                .Bt2         = squares.Bt2,
                .Bn2         = squares.Bn2,
                .Pe          = electronPressureKnown_(band) ? band.Pe : 0.,
                .side        = *side_,
                .normal      = normal_};
    }

    //! none where P_e is not known: the input holds 0 in its place, which must not move W
    std::optional<double> waveReferenceTargetOf_(FaceCellInput const& input,
                                                 MeasuredCell const& band) const
    {
        if (!electronPressureKnown_(band))
            return std::nullopt;
        return waveReferenceTarget(input, options_);
    }

    FaceCellWave waveOf_(FaceCellInput const& input, MeasuredCell const& band,
                         std::optional<double> const W) const
    {
        if (!electronPressureKnown_(band))
            return faceCellWave(input, open_face_detail::withoutWave(options_));
        // without memory, or with W not known yet, W is W_target: the overload without W
        bool const remembersTheWave = options_.remembersTheWaves() and W.has_value();
        return remembersTheWave ? faceCellWave(input, options_, *W) : faceCellWave(input, options_);
    }

    //! a cell with no wave of its own must not get one from its neighbours
    static bool hasAWave_(MeasuredCell const& band, FaceCellWave const& wave)
    {
        return electronPressureKnown_(band) and wave.cf > 0.;
    }

    static Amplitudes amplitudesOf_(Measured const& measured, FittedCells const& fitted)
    {
        Amplitudes amplitudes;
        for (auto const& [faceCell, fit] : fitted)
            amplitudes.emplace(faceCell, hasAWave_(measured.at(faceCell), fit.wave)
                                             ? std::optional{fit.wave.a}
                                             : std::nullopt);
        return amplitudes;
    }

    /**
     * @brief (1/4, 1/2, 1/4) along each tangent in turn, the neighbours resolved as any cell. A
     * cell with no wave gives 0 to its neighbours and keeps none, at every pass. The terms are
     * added in a fixed order, so the result depends on the table only.
     */
    Amplitudes smoothedAlongTheFace_(Amplitudes amplitudes, FaceExtent<dim> const& extent) const
    {
        for (auto const tangent : tangents_())
        {
            auto const aBeside = [&](Point cell, int const offset) {
                cell[tangent] += offset;
                return amplitudes.at(resolvedOn_(extent, cell)).value_or(0.);
            };
            auto const smoothedAt = [&](Point const& cell, double const a) {
                return 0.25 * aBeside(cell, -1) + 0.5 * a + 0.25 * aBeside(cell, +1);
            };
            Amplitudes smoothed;
            for (auto const& [faceCell, a] : amplitudes)
                smoothed.emplace(faceCell,
                                 a ? std::optional{smoothedAt(faceCell, *a)} : std::nullopt);
            amplitudes = std::move(smoothed);
        }
        return amplitudes;
    }

    //! each cell's own fitted state, with its smoothed a
    Table tableOf_(Measured const& measured, FittedCells fitted, Amplitudes const& smoothed) const
    {
        Table table;
        for (auto& [faceCell, fit] : fitted)
        {
            auto const input = inputOf_(fit.fits, measured.at(faceCell));
            FaceCellWave const wave{.a = smoothed.at(faceCell).value_or(0.), .cf = fit.wave.cf};
            table.emplace(faceCell,
                          FaceCellState{fit.W, fit.alfvenReference, ghostStateWith(input, wave)});
        }
        return table;
    }


    // ---------------------------------------------------------------- lookups

    //! the level-0 face cell holding the level-@p level cell @p faceCell (refinement ratio 2:
    //! >> level is the floor of / 2^level, also below 0)
    Point level0CellOf_(int const level, Point const& faceCell) const
    {
        if (level < 0)
            throw std::runtime_error("open face: level " + std::to_string(level));
        Point cell = projected_(faceCell);
        for (auto const tangent : tangents_())
            cell[tangent] >>= level;
        return cell;
    }

    FaceCellState const& stateOfFaceCell_(int const level, Point const& faceCell) const
    {
        if (table_.empty())
            throw std::runtime_error("open face: the face table is empty, read at level "
                                     + std::to_string(level) + ", cell " + describe_(faceCell)
                                     + " (a fill before the first fit?)");
        auto const tableCell = resolvedOn_(extent_, level0CellOf_(level, faceCell));
        // a table built by set() may have holes: a cell must not read one
        auto const found = table_.find(tableCell);
        if (found == table_.end())
            throw std::runtime_error("open face: no state at the face cell "
                                     + describe_(tableCell));
        return found->second;
    }

    static std::string describe_(Point const& cell)
    {
        std::string text = "(";
        for (std::size_t direction = 0; direction < dim; ++direction)
            text += (direction > 0 ? ", " : "") + std::to_string(cell[direction]);
        return text + ")";
    }


    OpenFaceOptions options_;
    std::size_t normal_;
    std::array<std::size_t, dim> tangentDirections_; //!< the first dim - 1: see tangents_()
    std::optional<Side> side_{};
    FaceExtent<dim> extent_{};
    Table table_{};
};

} // namespace PHARE::core

#endif // PHARE_CORE_NUMERICS_BOUNDARY_CONDITION_OPEN_FACE_STATE_HPP
