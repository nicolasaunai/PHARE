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
#include <deque>
#include <functional>
#include <iterator>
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

//! layers of cells along the normal of a face, counted from it (0: the layer of the face cells)
struct BandLayers
{
    int first;
    int count;

    bool hold(int const depth) const { return depth >= first and depth < first + count; }
    //! which layer of the band the cells @p depth inside the face are: 0 for its first
    int layerOf(int const depth) const { return depth - first; }
};

//! the band of the fit: the faceSumBandDepth layers next to the face
inline constexpr BandLayers fitBandLayers{.first = 0, .count = faceSumBandDepth};

//! the inside band of a face that reads its references inside the box (as many layers as the
//! band of the fit, measured the same way); none for another face
inline std::optional<BandLayers> insideBandLayers(OpenFaceOptions const& options)
{
    if (!options.readsItsReferenceInside())
        return std::nullopt;
    return BandLayers{.first = options.insideBandOffset, .count = faceSumBandDepth};
}

//! layers of cells next to an open face that its table needs a record of: down to the last
//! layer of its deepest band
inline int measuredBandDepth(std::optional<BandLayers> const& insideBand)
{
    auto const& deepestBand = insideBand.value_or(fitBandLayers);
    return deepestBand.first + deepestBand.count;
}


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
    //! B of the first cell of a band (a face cell, the first cell of the inside band); NaN for
    //! another cell
    std::array<double, 3> B = BNotMeasuredHere;
    double Pe = notMeasuredHere; //!< P_e of the same cells; NaN elsewhere, or not computed yet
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
    //! the size of a level-0 cell along the normal; none: not known (enough for a face that
    //! reads no reference inside the box; rebuild refuses it for one that does)
    std::optional<double> cellSizeAlongNormal{};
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


//! what the incoming waves read of the plasma of an inside band, each where it is known
struct InsidePlasma
{
    std::optional<NormalState> normalState{};         //!< for the fast wave
    std::optional<AlfvenReference> alfvenReference{}; //!< for the Alfvén wave
};


namespace open_face_table_detail
{
    //! the mean of the values added that were known
    template<typename Value>
    struct MeanOfKnown
    {
        Value sum{};
        int count = 0;

        void add(std::optional<Value> const& value)
        {
            if (value)
            {
                sum += *value;
                ++count;
            }
        }

        std::optional<Value> mean() const
        {
            return count > 0 ? std::optional{(1. / count) * sum} : std::nullopt;
        }
    };
} // namespace open_face_table_detail


/**
 * @brief The plasmas of the inside band of one face cell, kept for as long as a reference can
 * be read back in them: oldest first, about plasmasKeptPerLongestDelay of them, not one per
 * time step.
 *
 * A kept plasma is the mean of the rebuilds since the one before: the plasma of one time step,
 * held until the next one is kept, would send its noise into the box as a wave.
 */
class InsideHistory
{
public:
    static constexpr double plasmasKeptPerLongestDelay = 64.;

    /**
     * @brief Add the plasma the inside band has at @p time (not before the last one added).
     * @param longestDelay the longest delay a reference is read with in that plasma: what is
     * older is forgotten.
     */
    void add(double const time, InsidePlasma const& plasma, double const longestDelay)
    {
        sinceTheLastKept_.add(time, plasma);
        if (lastKeptIsNotAfter_(time - longestDelay / plasmasKeptPerLongestDelay))
            keepTheMeanSinceTheLastKept_();
        forgetWhatNoDelayReads_(time - longestDelay);
    }

    /**
     * @brief What the band had of @p part (a member of InsidePlasma) at @p time: the last one
     * known that was kept at or before that time; the oldest known if none is that old (the
     * first time steps: the reference is then the plasma the run started with); nothing if none
     * is known.
     */
    template<typename Part>
    std::optional<Part> partAsItWasAt(double const time,
                                      std::optional<Part> InsidePlasma::* const part) const
    {
        auto const partOf  = [&](AtTime const& atTime) { return atTime.plasma.*part; };
        auto const isKnown = [&](AtTime const& atTime) { return partOf(atTime).has_value(); };

        auto const firstLater = std::ranges::upper_bound(kept_, time, {}, &AtTime::time);
        auto const lastKnownBefore
            = std::find_if(std::make_reverse_iterator(firstLater), kept_.rend(), isKnown);
        if (lastKnownBefore != kept_.rend())
            return partOf(*lastKnownBefore);

        auto const oldestKnown = std::ranges::find_if(firstLater, kept_.end(), isKnown);
        return oldestKnown != kept_.end() ? partOf(*oldestKnown) : std::nullopt;
    }

private:
    struct AtTime
    {
        double time;
        InsidePlasma plasma;
    };

    //! the plasmas added since the last one kept, for their mean (each part over the rebuilds
    //! where it was known, at their mean time)
    struct SinceTheLastKept
    {
        double timeSum   = 0.;
        int rebuildCount = 0;
        open_face_table_detail::MeanOfKnown<NormalState> normalState{};
        open_face_table_detail::MeanOfKnown<AlfvenReference> alfvenReference{};

        void add(double const time, InsidePlasma const& plasma)
        {
            timeSum += time;
            ++rebuildCount;
            normalState.add(plasma.normalState);
            alfvenReference.add(plasma.alfvenReference);
        }

        //! requires a plasma added
        AtTime mean() const
        {
            return {.time   = timeSum / rebuildCount,
                    .plasma = {.normalState     = normalState.mean(),
                               .alfvenReference = alfvenReference.mean()}};
        }
    };

    //! true too when nothing is kept yet
    bool lastKeptIsNotAfter_(double const time) const
    {
        return kept_.empty() or kept_.back().time <= time;
    }

    void keepTheMeanSinceTheLastKept_()
    {
        kept_.push_back(sinceTheLastKept_.mean());
        sinceTheLastKept_ = {};
    }

    //! the newest of the plasmas older than @p oldestTimeRead stays: it is what a read at the
    //! longest delay gets
    void forgetWhatNoDelayReads_(double const oldestTimeRead)
    {
        auto const secondOldestIsOlderToo
            = [&] { return kept_.size() > 1 and kept_[1].time < oldestTimeRead; };
        while (secondOldestIsOlderToo())
            kept_.pop_front();
    }

    std::deque<AtTime> kept_{}; //!< oldest first
    SinceTheLastKept sinceTheLastKept_{};
};


/**
 * @brief The face table of one open face: the ghost state of every level-0 face cell, the same
 * on every rank, shared by the particle conditions of the face on every level (IMPL_SPEC_AMR_v1
 * sections 1 and 2; what is fitted, and why per cell: open_face_fit.hpp). The rule of the
 * incoming Alfvén wave on the face nodes reads it too (holdIncomingAlfvenWaveOnFaceNodes,
 * open_face_alfven_on_patch.hpp): the references of the face cells (alfvenReferenceOfCell) and
 * the ends of the face (liesOnAnotherPhysicalFace). The B and E conditions do not read it: the
 * ghost B is a plain mirror.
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
     * Every cell of the band (faceSumBandDepth layers) must have a record; for a face that reads
     * its references inside the box, every cell of its inside band too (insideBandLayers).
     * Then:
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
     * - for a face that reads its references inside the box, instead of the three items above:
     *   the plasma of each cell's inside band is added to its history (InsideHistory), and
     *   a and the Alfvén references are those of the band as it was when the plasma now at the
     *   face was there (insideReferenceDelay, from extent.cellSizeAlongNormal); no W is kept;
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
        auto const sorted   = inCellOrder_(std::move(records));
        auto const measured = bandMeansOf_(sorted, tableExtent, fitBandLayers);
        throwIfIncomplete_(measured, tableExtent, "band");
        double const insideBandDistance = insideBandDistance_(tableExtent);
        advanceClock_(dt);
        // kept before the fit: on the first rebuild the history must hold a plasma for
        // fittedCells_ to read
        if (auto const insideBand = insideBandLayers(options_))
            keepInsidePlasmas_(completeInsideBandMeansOf_(sorted, tableExtent, *insideBand),
                               populationMasses, insideBandDistance);

        auto fitted  = fittedCells_(measured, populationMasses, insideBandDistance, dt);
        auto const a = smoothedAlongTheFace_(amplitudesOf_(measured, fitted), tableExtent);
        // replaced only now: fittedCells_ reads the W of the last rebuild in it
        table_  = tableOf_(measured, std::move(fitted), a);
        extent_ = tableExtent;
    }


    //! empties the table: tests, and whatever must start the wave reference afresh
    void forget()
    {
        insideHistories_.clear();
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
     * the level-@p level cell @p faceCell (open_face_alfven.hpp); none for a face that neither
     * remembers its references nor reads them inside the box, or before the cell had B and a
     * bulk velocity.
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
    //! one level-0 face cell: the references of its incoming waves, and its ghost state
    struct FaceCellState
    {
        //! none for a cell set directly, never known, or of a face that reads it inside the box
        std::optional<double> W;
        //! none for a face with no reference (remembered, or read inside), for a cell set
        //! directly, or never known
        std::optional<AlfvenReference> alfvenReference;
        FaceCellGhost ghost;
    };
    using Table = std::map<Point, FaceCellState>; //!< keyed by the face cell, normal entry 0

    //! what one band of a face cell measured, its layers added
    struct MeasuredCell
    {
        std::vector<daughton::Sums> meanSumsPerBandCell; //!< per population
        std::array<double, 3> B = BandCellRecord<dim>::BNotMeasuredHere;
        double Pe               = BandCellRecord<dim>::notMeasuredHere;
        //! by layer of the band: a record was added (both bands have faceSumBandDepth layers)
        std::array<bool, faceSumBandDepth> layersHeld{};

        /**
         * @brief Add the record of the cell of the band's layer @p layerOfBand (0: its first
         * layer, the nearest to the face). B and P_e come from the first record of the first
         * layer only: the records come in cell-then-value order (inCellOrder_), so the choice
         * does not depend on the ranks.
         */
        void add(BandCellRecord<dim> const& record, int const layerOfBand)
        {
            meanSumsPerBandCell.resize(record.sums.size());
            for (std::size_t population = 0; population < record.sums.size(); ++population)
                meanSumsPerBandCell[population] += record.sums[population];

            auto const layer                     = static_cast<std::size_t>(layerOfBand);
            bool const isFirstRecordOfFirstLayer = layer == 0 and !layersHeld[0];
            if (isFirstRecordOfFirstLayer)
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

    //! the references of the incoming waves of a cell and its wave, during rebuild
    struct ReferencesAndWave
    {
        std::optional<double> W;
        std::optional<AlfvenReference> alfvenReference;
        FaceCellWave wave;
    };
    using Amplitudes = std::map<Point, std::optional<double>>; //!< none: the cell has no wave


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

    //! is @p cell where the table may get a record from: down to its deepest band (the layers
    //! between two bands are accepted, and not read)
    bool isInTheMeasuredLayers_(Point const& cell, FaceExtent<dim> const& extent) const
    {
        int const depth = depthOf_(cell, extent);
        bool const withinMeasuredDepth
            = depth >= 0 and depth < measuredBandDepth(insideBandLayers(options_));
        bool const withinFaceExtent = std::ranges::all_of(tangents_(), [&](auto const tangent) {
            return cell[tangent] >= extent.lowerCell[tangent]
                   and cell[tangent] <= extent.upperCell[tangent];
        });
        return withinMeasuredDepth and withinFaceExtent;
    }

    void throwIfMisplaced_(std::vector<BandCellRecord<dim>> const& records,
                           FaceExtent<dim> const& extent, std::size_t const nbrPopulations) const
    {
        for (auto const& record : records)
        {
            if (!isInTheMeasuredLayers_(record.cell, extent))
                throw std::runtime_error("open face: a record at " + describe_(record.cell)
                                         + " is not in the layers of cells the face measures");
            if (record.sums.size() != nbrPopulations)
                throw std::runtime_error("open face: a record does not hold one sum per "
                                         "population");
        }
    }

    /**
     * @brief Each face cell's band over @p layers, its records added in the order of @p sorted
     * (inCellOrder_), per band cell; B and P_e from the first record of the band's first layer.
     */
    Measured bandMeansOf_(std::vector<BandCellRecord<dim>> const& sorted,
                          FaceExtent<dim> const& extent, BandLayers const& layers) const
    {
        Measured measured;
        for (auto const& record : sorted)
            if (int const depth = depthOf_(record.cell, extent); layers.hold(depth))
                measured[projected_(record.cell)].add(record, layers.layerOf(depth));
        for (auto& [faceCell, band] : measured)
            band.scaleToOneBandCell();
        return measured;
    }

    //! the inside band of each face cell; throws if the records miss a cell of one of them
    Measured completeInsideBandMeansOf_(std::vector<BandCellRecord<dim>> const& sorted,
                                        FaceExtent<dim> const& extent,
                                        BandLayers const& insideBand) const
    {
        auto inside = bandMeansOf_(sorted, extent, insideBand);
        throwIfIncomplete_(inside, extent,
                           "inside band (" + std::to_string(insideBand.first)
                               + " cells inside the box: the domain must hold it along the "
                                 "normal of the face)");
        return inside;
    }

    std::size_t faceCellCount_(FaceExtent<dim> const& extent) const
    {
        std::size_t count = 1;
        for (auto const tangent : tangents_())
            count *= static_cast<std::size_t>(cellCountAlong_(extent, tangent));
        return count;
    }

    //! @param bandName "band", or what says which band it is: for the message
    void throwIfIncomplete_(Measured const& measured, FaceExtent<dim> const& extent,
                            std::string const& bandName) const
    {
        auto const expected = faceCellCount_(extent);
        if (measured.size() != expected)
            throw std::runtime_error("open face: the records of the " + bandName + " cover "
                                     + std::to_string(measured.size()) + " of the "
                                     + std::to_string(expected) + " face cells");

        for (auto const& [faceCell, band] : measured)
            if (!band.holdsEveryLayer())
                throw std::runtime_error("open face: the " + bandName + " of the face cell "
                                         + describe_(faceCell) + " misses some of its "
                                         + std::to_string(faceSumBandDepth) + " cells");
    }

    //! each cell from its own sums: fits, the wave references, and a before the smoothing
    FittedCells fittedCells_(Measured const& measured, std::vector<double> const& populationMasses,
                             double const insideBandDistance, double const dt) const
    {
        FittedCells fitted;
        for (auto const& [faceCell, band] : measured)
        {
            auto fits        = fitsOf_(band.meanSumsPerBandCell, populationMasses);
            auto const input = inputOf_(fits, band);
            auto const [W, alfvenReference, wave]
                = options_.readsItsReferenceInside()
                      ? referencesAndWaveReadInside_(faceCell, input, band, insideBandDistance)
                      : referencesAndWaveRemembered_(faceCell, fits, input, band, dt);
            fitted.emplace(faceCell, FittedCell{std::move(fits), W, alfvenReference, wave});
        }
        return fitted;
    }

    //! for a cell of a face that remembers its references (or has none)
    ReferencesAndWave referencesAndWaveRemembered_(Point const& faceCell,
                                                   std::vector<PopulationFit> const& fits,
                                                   FaceCellInput const& input,
                                                   MeasuredCell const& band, double const dt) const
    {
        auto const& previous = previousStateOf_(faceCell);
        auto const W         = relaxedToward_(previous.W, waveReferenceTargetOf_(input, band), dt);
        auto const alfvenReference
            = relaxedToward_(previous.alfvenReference, alfvenReferenceTargetOf_(fits, band), dt);
        return {.W = W, .alfvenReference = alfvenReference, .wave = waveOf_(input, band, W)};
    }

    //! for a cell of a face that reads its references in its inside band, as the band was when
    //! the plasma now at the face was there; no W is kept
    ReferencesAndWave referencesAndWaveReadInside_(Point const& faceCell,
                                                   FaceCellInput const& input,
                                                   MeasuredCell const& band,
                                                   double const insideBandDistance) const
    {
        double const delay           = insideReferenceDelay(input, options_, insideBandDistance);
        auto const insideNormalState = insidePartOf_(faceCell, delay, &InsidePlasma::normalState);
        return {.W               = std::nullopt,
                .alfvenReference = insidePartOf_(faceCell, delay, &InsidePlasma::alfvenReference),
                .wave            = waveAgainstInside_(input, band, insideNormalState)};
    }

    //! the cell's state of the last rebuild; for a cell met for the first time, one with no
    //! reference
    FaceCellState const& previousStateOf_(Point const& faceCell) const
    {
        static FaceCellState const neverSeen{};
        auto const found = table_.find(faceCell);
        return found == table_.end() ? neverSeen : found->second;
    }

    /**
     * @brief The law of the slow references (wave_memory), W and the Alfvén references: not moved
     * by a target that is not known; the target itself the first time, without wave memory, or
     * for dt <= 0; otherwise relaxed toward it by 1 - exp(-dt / wave_memory). None: unknown.
     */
    template<typename Value>
    std::optional<Value> relaxedToward_(std::optional<Value> const& last,
                                        std::optional<Value> const& target, double const dt) const
    {
        if (!target)
            return last;
        bool const relaxesNow = last.has_value() and options_.remembersTheWaves() and dt > 0.;
        if (!relaxesNow)
            return target;
        double const fraction = daughton::relaxFraction(dt, options_.waveMemory);
        return daughton::relax(*last, *target, fraction);
    }

    /**
     * @brief The current values the Alfvén references relax to (alfvenStateOf_). None without
     * wave memory: no reference at all, as no W.
     */
    std::optional<AlfvenReference> alfvenReferenceTargetOf_(std::vector<PopulationFit> const& fits,
                                                            MeasuredCell const& band) const
    {
        if (!options_.remembersTheWaves())
            return std::nullopt;
        return alfvenStateOf_(fits, band);
    }

    /**
     * @brief What the incoming Alfvén wave reads of the plasma of a band: the bulk velocity of
     * its fit and its B. None where B or the bulk velocity is not known (a reference keeps its
     * last value: a value not finite would stay for good).
     */
    std::optional<AlfvenReference> alfvenStateOf_(std::vector<PopulationFit> const& fits,
                                                  MeasuredCell const& band) const
    {
        if (!magneticFieldKnown_(band))
            return std::nullopt;
        auto const bulk
            = open_face_detail::bulkOf(open_face_detail::populationStatesOf(fits), normal_);
        bool const bulkVelocityKnown = bulk.rho > 0. and open_face_detail::allFinite(bulk.u);
        if (!bulkVelocityKnown)
            return std::nullopt;
        return AlfvenReference{.U = bulk.u, .B = band.B};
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
        return open_face_detail::allFinite(band.B);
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
            return noWaveOf_(input);
        // without memory, or with W not known yet, W is W_target: the overload without W
        bool const remembersTheWave = options_.remembersTheWaves() and W.has_value();
        return remembersTheWave ? faceCellWave(input, options_, *W) : faceCellWave(input, options_);
    }

    //! the cell with no incoming wave: where what a wave is computed from is not known
    FaceCellWave noWaveOf_(FaceCellInput const& input) const
    {
        return faceCellWave(input, open_face_detail::withoutWave(options_));
    }

    //! dt <= 0 is the first fit: the clock does not move
    void advanceClock_(double const dt) { time_ += std::max(dt, 0.); }

    //! how far inside the box the inside band is: 0 for a face with none. One that has an
    //! inside band needs the cell size: the delay its band is read with comes from it
    double insideBandDistance_(FaceExtent<dim> const& extent) const
    {
        if (!options_.readsItsReferenceInside())
            return 0.;
        if (!extent.cellSizeAlongNormal)
            throw std::runtime_error("open face: a face that reads its references inside the box "
                                     "needs the cell size along its normal (FaceExtent)");
        return options_.insideBandOffset * *extent.cellSizeAlongNormal;
    }

    //! add the plasma each face cell has in its inside band now to its history
    void keepInsidePlasmas_(Measured const& inside, std::vector<double> const& populationMasses,
                            double const insideBandDistance)
    {
        for (auto const& [faceCell, band] : inside)
        {
            auto const fits  = fitsOf_(band.meanSumsPerBandCell, populationMasses);
            auto const input = inputOf_(fits, band);
            double const longestDelay
                = longestInsideReferenceDelay(input, options_, insideBandDistance);
            insideHistories_[faceCell].add(time_, insidePlasmaOf_(fits, input, band), longestDelay);
        }
    }

    //! what the incoming waves read of the plasma of an inside band. No normal state where P_e
    //! is not known: its stress would miss it
    InsidePlasma insidePlasmaOf_(std::vector<PopulationFit> const& fits, FaceCellInput const& input,
                                 MeasuredCell const& band) const
    {
        return {.normalState = electronPressureKnown_(band) ? normalStateOf(input) : std::nullopt,
                .alfvenReference = alfvenStateOf_(fits, band)};
    }

    //! what the inside band of @p faceCell had of @p part (a member of InsidePlasma) @p delay
    //! ago (InsideHistory::partAsItWasAt); nothing for a cell with no history
    template<typename Part>
    std::optional<Part> insidePartOf_(Point const& faceCell, double const delay,
                                      std::optional<Part> InsidePlasma::* const part) const
    {
        auto const found = insideHistories_.find(faceCell);
        if (found == insideHistories_.end())
            return std::nullopt;
        return found->second.partAsItWasAt(time_ - delay, part);
    }

    //! the wave of a cell against the normal state its inside band had; none where P_e is not
    //! known at the face, or that state is not
    FaceCellWave waveAgainstInside_(FaceCellInput const& input, MeasuredCell const& band,
                                    std::optional<NormalState> const& insideNormalState) const
    {
        if (!electronPressureKnown_(band) or !insideNormalState)
            return noWaveOf_(input);
        return faceCellWaveAgainstInside(input, *insideNormalState, options_);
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

    double time_ = 0.; //!< the table's clock: the time steps of its rebuilds, added
    std::map<Point, InsideHistory> insideHistories_{}; //!< by face cell
};

} // namespace PHARE::core

#endif // PHARE_CORE_NUMERICS_BOUNDARY_CONDITION_OPEN_FACE_STATE_HPP
