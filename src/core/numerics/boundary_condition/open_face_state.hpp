#ifndef PHARE_CORE_NUMERICS_BOUNDARY_CONDITION_OPEN_FACE_STATE_HPP
#define PHARE_CORE_NUMERICS_BOUNDARY_CONDITION_OPEN_FACE_STATE_HPP

#include "core/boundary/boundary_defs.hpp"
#include "core/data/grid/gridlayoutdefs.hpp"
#include "core/def.hpp"
#include "core/numerics/boundary_condition/daughton_injection.hpp"
#include "core/numerics/boundary_condition/open_face_ghost_state.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <map>
#include <numeric>
#include <optional>
#include <span>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace PHARE::core
{
/**
 * @brief What one rank measures at one level-0 face node of an open face, before the face table
 * is built from the records of every rank (IMPL_SPEC_AMR_v1 section 1).
 */
template<std::size_t dim>
struct FaceNodeRecord
{
    std::array<int, dim> node;        //!< AMR index of the level-0 face node; normal entry ignored
    std::vector<daughton::Sums> slab; //!< per population, in the ions' order: the mean of the sums
                                      //!< at nodes 1 and 2 inside, not smoothed, no half-hat
                                      //!< correction at a physical end
    double Bt2;                       //!< as magneticSquaresAt gives it
    double Bn2;                       //!< as magneticSquaresAt gives it
    double Pe;                        //!< P_e at node 1; NaN when it is not computed yet
};


/** @brief The extent of an open face on level 0. */
template<std::size_t dim>
struct FaceExtent
{
    std::array<int, dim> lowerNode; //!< first level-0 face node along each tangent (normal ignored)
    std::array<int, dim> upperNode; //!< last level-0 face node along each tangent (normal ignored)
    std::array<bool, dim> periodic; //!< true where the domain is periodic along that tangent: the
                                    //!< node upperNode is then the node lowerNode
};


namespace open_face_table_detail
{
    //! s0, s1 (3), s2 (6)
    inline constexpr std::size_t valuesPerSums = 10;
    static_assert(sizeof(daughton::Sums) == valuesPerSums * sizeof(double));

    //! node, the slab of each population, Bt2, Bn2, Pe
    template<std::size_t dim>
    constexpr std::size_t packedRecordSize(std::size_t const nbrPopulations)
    {
        return dim + valuesPerSums * nbrPopulations + 3;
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
    void appendRecord(std::vector<double>& flat, FaceNodeRecord<dim> const& record)
    {
        for (auto const index : record.node)
            flat.push_back(static_cast<double>(index)); // exact: |index| < 2^53
        for (auto const& sums : record.slab)
            appendSums(flat, sums);
        flat.push_back(record.Bt2);
        flat.push_back(record.Bn2);
        flat.push_back(record.Pe);
    }

    template<std::size_t dim>
    FaceNodeRecord<dim> recordFrom(std::span<double const> const values,
                                   std::size_t const nbrPopulations)
    {
        FaceNodeRecord<dim> record;
        for (std::size_t direction = 0; direction < dim; ++direction)
            record.node[direction] = static_cast<int>(values[direction]);
        auto slabValues = values.subspan(dim, valuesPerSums * nbrPopulations);
        record.slab.reserve(nbrPopulations);
        for (std::size_t population = 0; population < nbrPopulations; ++population)
            record.slab.push_back(
                sumsFrom(slabValues.subspan(population * valuesPerSums, valuesPerSums)));
        auto const fields = values.subspan(dim + valuesPerSums * nbrPopulations);
        record.Bt2        = fields[0];
        record.Bn2        = fields[1];
        record.Pe         = fields[2];
        return record;
    }

    //! the bits of every value of a record: a total order, NaN included, for duplicates
    template<std::size_t dim>
    std::vector<std::uint64_t> bitsOf(FaceNodeRecord<dim> const& record)
    {
        std::vector<double> flat;
        appendRecord(flat, record);
        std::vector<std::uint64_t> bits(flat.size());
        std::ranges::transform(flat, bits.begin(), [](double const value) {
            return std::bit_cast<std::uint64_t>(value);
        });
        return bits;
    }

    //! value / divisor rounded toward minus infinity (divisor > 0)
    inline int floorDivided(int const value, int const divisor)
    {
        return value >= 0 ? value / divisor : -((-value + divisor - 1) / divisor);
    }
} // namespace open_face_table_detail


/**
 * @brief The records as flat doubles, for MPI: every record has the same size for a given number
 * of populations (open_face_table_detail::packedRecordSize).
 */
template<std::size_t dim>
NO_DISCARD std::vector<double> packed(std::vector<FaceNodeRecord<dim>> const& records)
{
    using namespace open_face_table_detail;
    std::vector<double> flat;
    if (records.empty())
        return flat;

    auto const nbrPopulations = records.front().slab.size();
    bool const sameSize       = std::ranges::all_of(
        records, [&](auto const& record) { return record.slab.size() == nbrPopulations; });
    if (!sameSize)
        throw std::runtime_error("open face: records with different numbers of populations");

    flat.reserve(records.size() * packedRecordSize<dim>(nbrPopulations));
    for (auto const& record : records)
        appendRecord(flat, record);
    return flat;
}


//! the records packed by packed()
template<std::size_t dim>
NO_DISCARD std::vector<FaceNodeRecord<dim>>
unpackedFaceNodeRecords(std::span<double const> const flat, std::size_t const nbrPopulations)
{
    using namespace open_face_table_detail;
    auto const recordSize = packedRecordSize<dim>(nbrPopulations);
    if (flat.size() % recordSize != 0)
        throw std::runtime_error("open face: " + std::to_string(flat.size())
                                 + " packed values are not whole records of "
                                 + std::to_string(recordSize));

    std::vector<FaceNodeRecord<dim>> records;
    records.reserve(flat.size() / recordSize);
    for (std::size_t start = 0; start < flat.size(); start += recordSize)
        records.push_back(recordFrom<dim>(flat.subspan(start, recordSize), nbrPopulations));
    return records;
}


/**
 * @brief The face table of one open face: the ghost state of every level-0 face node, the same
 * on every rank, shared by the particle conditions, the B condition and the E condition of the
 * face on every level (IMPL_SPEC_AMR_v1 sections 1 and 2).
 *
 * The messenger gathers the records of every rank once per coarse step and rebuilds the table;
 * the conditions read it on any level:
 * - a level-L index i is at the level-0 position i / 2^L along the face (refinement ratio 2):
 *   linear interpolation between the two level-0 nodes around it, along each tangent;
 * - along a periodic tangent the table wraps, along another one it is continued beyond each end
 *   with the end node's value (zero gradient along the face): every position has a state.
 *
 * Indices are AMR indices, all dimensions given; the component along the normal is ignored. Along
 * the face, the node i is at the lower corner of the cell i and the dual position i lies between
 * the nodes i and i + 1 of the same level.
 */
template<std::size_t dim>
class OpenFaceState
{
    static_assert(dim > 0 and dim < 4, "Only dimensions 1,2,3 are supported.");

public:
    using Point = std::array<int, dim>;

    /**
     * @brief A face whose side is not known: its table can only be filled by set() (tests);
     * rebuild() needs the side (the direction of the incoming wave) and refuses.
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
     * One record per node is kept (a node shared by two patches comes twice, equal), then:
     * - at a non-periodic end of the face the end node's slab holds half a hat along that tangent:
     *   its sums are doubled (exact for a uniform plasma), once per such tangent;
     * - the slab sums are smoothed along each tangent in turn, (1/4, 1/2, 1/4), wrapping or
     *   continuing the end node as above;
     * - time filter: filtered <- relax(filtered, smoothed, 1 - exp(-dt / fitMemory)); the
     *   smoothed sums themselves for a node met for the first time, fitMemory = 0, or dt <= 0;
     * - the ghost state of each node (ghostState), a = 0 where P_e is not known (NaN).
     *
     * The records are first keyed by node, and every step after that reads the table by node:
     * the result does not depend on the order of the records.
     *
     * @param populationMasses the mass of each population, in the ions' order.
     * @param dt the coarse time step since the last rebuild; <= 0: the first fit, no filter.
     */
    void rebuild(std::vector<FaceNodeRecord<dim>> records,
                 std::vector<double> const& populationMasses, FaceExtent<dim> const& extent,
                 double const dt)
    {
        if (!side_)
            throw std::runtime_error("open face: the side of the face is not known: build the "
                                     "OpenFaceState from its BoundaryLocation");
        auto const tableExtent = normalised_(extent);
        auto const measured    = oneRecordPerNode_(std::move(records), tableExtent);
        throwIfIncomplete_(measured, tableExtent, populationMasses.size());

        auto const smoothed = smoothedAlongTheFace_(
            withWholeHatsAtTheEnds_(slabsOf_(measured), tableExtent), tableExtent);
        Table table;
        for (auto const& [node, record] : measured)
        {
            auto filtered = filtered_(node, smoothed.at(node), dt);
            auto ghost    = ghostOf_(filtered, populationMasses, record);
            table.emplace(node, FaceNodeState{std::move(filtered), std::move(ghost)});
        }
        table_  = std::move(table);
        extent_ = tableExtent;
    }


    //! empties the table: a level-0 regrid, or tests
    void forget()
    {
        table_.clear();
        extent_ = FaceExtent<dim>{};
    }


    /**
     * @brief Tests only: the ghost state of a level-0 face node, set directly (no fit, no time
     * filter). The table then spans the nodes set, not periodic.
     */
    void set(int const level, Point const& faceNode, FaceNodeGhost ghost)
    {
        if (level != 0)
            throw std::runtime_error("OpenFaceState::set: the face table is on level 0, not "
                                     + std::to_string(level));
        auto const node = projected_(faceNode);
        widenExtentTo_(node);
        table_.insert_or_assign(node, FaceNodeState{{}, std::move(ghost)});
    }

    //! replaced by the face table (forget): kept while the messenger still calls it
    void clear(int const level)
    {
        if (level == 0)
            forget();
    }


    /**
     * @brief The state injected by a face cell of level @p level for one population: the mean
     * of the 2^(dim-1) face nodes of the cell on that level, each interpolated from the table,
     * all in conserved form (the sums n, n U, P + n U U), so a uniform state returns itself.
     *
     * The price of the conserved form: a velocity difference delta between two nodes becomes
     * extra variance in the cell (delta^2 / 4 along it, for two nodes of the same n), a heating
     * where the velocity along the face is sheared (the edge of an exhaust). Small while
     * delta << vth.
     *
     * @throws std::runtime_error if the table is empty (never built): a fill before the first fit
     * would otherwise inject nothing silently.
     */
    NO_DISCARD daughton::Moments cellGhost(int const level, Point const& faceCell,
                                           std::size_t const population) const
    {
        if (table_.empty())
            throw std::runtime_error("open face: the face table is empty, read at level "
                                     + std::to_string(level) + ", cell " + describe_(faceCell)
                                     + " (a fill before the first fit?)");
        auto const sumsAt = [&](Point const& levelNode) {
            return interpolated_<daughton::Sums>(level, levelNode, [&](Point const& tableNode) {
                return populationSums_(fittedStateAt_(tableNode).ghost, population);
            });
        };
        auto const corners = nodesAround_(faceCell, cellCentering_);
        auto const sums    = std::transform_reduce(corners.begin(), corners.end(), daughton::Sums{},
                                                   std::plus<>{}, sumsAt);
        return daughton::toMoments((1. / static_cast<double>(corners.size())) * sums);
    }


    /**
     * @brief The amplitude a at a position of level @p level along the face, for a quantity of
     * @p centering (its entry along the normal is ignored): the mean of the face nodes of that
     * level around the position (i and i + 1 along each tangent where it is dual, the node
     * itself along a primal one), each interpolated from the table.
     *
     * An empty table (never built) gives a = 0: B is then the plain mirror.
     */
    NO_DISCARD double amplitude(int const level, Point const& position,
                                std::array<QtyCentering, dim> const& centering) const
    {
        if (table_.empty())
            return 0.;
        auto const amplitudeAt = [&](Point const& levelNode) {
            return interpolated_<double>(level, levelNode, [&](Point const& tableNode) {
                return amplitudeAtTableNode_(tableNode);
            });
        };
        auto const nodes = nodesAround_(position, centering);
        double const total
            = std::transform_reduce(nodes.begin(), nodes.end(), 0., std::plus<>{}, amplitudeAt);
        return total / static_cast<double>(nodes.size());
    }


private:
    static constexpr std::size_t cornerCount = 1u << (dim - 1);
    using Corners                            = std::array<Point, cornerCount>;

    //! one level-0 face node: the time-filtered sums of each population, and its ghost state
    struct FaceNodeState
    {
        std::vector<daughton::Sums> filtered; //!< empty for a node set directly (set())
        FaceNodeGhost ghost;
    };
    using Table = std::map<Point, FaceNodeState>; //!< keyed by the node, normal entry 0
    using Slabs = std::map<Point, std::vector<daughton::Sums>>;

    //! a face cell is at the dual position along every tangent
    static constexpr std::array<QtyCentering, dim> cellCentering_ = [] {
        std::array<QtyCentering, dim> centering{};
        centering.fill(QtyCentering::dual);
        return centering;
    }();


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


    //! the index of a node with the component along the normal dropped: it does not matter
    Point projected_(Point node) const
    {
        node[normal_] = 0;
        return node;
    }

    FaceExtent<dim> normalised_(FaceExtent<dim> extent) const
    {
        extent.lowerNode[normal_] = 0;
        extent.upperNode[normal_] = 0;
        extent.periodic[normal_]  = false;
        for (auto const tangent : tangents_())
        {
            bool const tooShort = extent.periodic[tangent]
                                      ? extent.upperNode[tangent] <= extent.lowerNode[tangent]
                                      : extent.upperNode[tangent] < extent.lowerNode[tangent];
            if (tooShort)
                throw std::runtime_error("open face: an empty extent along direction "
                                         + std::to_string(tangent));
        }
        return extent;
    }

    //! nodes along @p tangent: along a periodic one the upper node is the lower one
    static int nodeCountAlong_(FaceExtent<dim> const& extent, std::size_t const tangent)
    {
        int const span = extent.upperNode[tangent] - extent.lowerNode[tangent];
        return extent.periodic[tangent] ? span : span + 1;
    }

    //! the table node holding @p node: wrapped along a periodic tangent, the end node beyond an
    //! end of a non-periodic one
    Point resolvedOn_(FaceExtent<dim> const& extent, Point node) const
    {
        node = projected_(node);
        for (auto const tangent : tangents_())
        {
            int const lower = extent.lowerNode[tangent];
            int const upper = extent.upperNode[tangent];
            if (extent.periodic[tangent])
            {
                int const period = upper - lower;
                node[tangent]    = lower + ((node[tangent] - lower) % period + period) % period;
            }
            else
                node[tangent] = std::clamp(node[tangent], lower, upper);
        }
        return node;
    }

    bool isOnTheFace_(FaceExtent<dim> const& extent, Point const& node) const
    {
        for (auto const tangent : tangents_())
        {
            bool const beyond = node[tangent] < extent.lowerNode[tangent]
                                or node[tangent] > extent.upperNode[tangent];
            if (beyond and !extent.periodic[tangent])
                return false;
        }
        return true;
    }

    void widenExtentTo_(Point const& node)
    {
        if (table_.empty())
        {
            extent_ = FaceExtent<dim>{node, node, {}};
            return;
        }
        for (std::size_t direction = 0; direction < dim; ++direction)
        {
            extent_.lowerNode[direction] = std::min(extent_.lowerNode[direction], node[direction]);
            extent_.upperNode[direction] = std::max(extent_.upperNode[direction], node[direction]);
        }
    }


    // ---------------------------------------------------------------- rebuild

    /** @brief The records keyed by their table node. Of two records of the same node, the one
     * given at the lower index, then the one with the lower bits is kept: equal records are
     * the rule, and any choice that does not depend on their order would do. */
    std::map<Point, FaceNodeRecord<dim>> oneRecordPerNode_(std::vector<FaceNodeRecord<dim>> records,
                                                           FaceExtent<dim> const& extent) const
    {
        auto const precedes = [&](FaceNodeRecord<dim> const& record,
                                  FaceNodeRecord<dim> const& other) {
            auto const node      = projected_(record.node);
            auto const otherNode = projected_(other.node);
            if (node != otherNode)
                return node < otherNode;
            return std::ranges::lexicographical_compare(open_face_table_detail::bitsOf(record),
                                                        open_face_table_detail::bitsOf(other));
        };

        std::map<Point, FaceNodeRecord<dim>> byNode;
        for (auto& record : records)
        {
            if (!isOnTheFace_(extent, projected_(record.node)))
                throw std::runtime_error("open face: a record at " + describe_(record.node)
                                         + " is beyond the face");
            auto const tableNode = resolvedOn_(extent, record.node);
            auto const kept      = byNode.find(tableNode);
            if (kept == byNode.end())
                byNode.emplace(tableNode, std::move(record));
            else if (precedes(record, kept->second))
                kept->second = std::move(record);
        }
        return byNode;
    }

    void throwIfIncomplete_(std::map<Point, FaceNodeRecord<dim>> const& measured,
                            FaceExtent<dim> const& extent, std::size_t const nbrPopulations) const
    {
        std::size_t expected = 1;
        for (auto const tangent : tangents_())
            expected *= static_cast<std::size_t>(nodeCountAlong_(extent, tangent));
        if (measured.size() != expected)
            throw std::runtime_error("open face: the records cover "
                                     + std::to_string(measured.size()) + " of the "
                                     + std::to_string(expected) + " face nodes");

        bool const everyPopulation = std::ranges::all_of(measured, [&](auto const& entry) {
            return entry.second.slab.size() == nbrPopulations;
        });
        if (!everyPopulation)
            throw std::runtime_error("open face: a record does not hold one slab per population");
    }

    static Slabs slabsOf_(std::map<Point, FaceNodeRecord<dim>> const& measured)
    {
        Slabs slabs;
        for (auto const& [node, record] : measured)
            slabs.emplace(node, record.slab);
        return slabs;
    }

    //! at a non-periodic end the end node gathered half its hat along that tangent: doubled
    Slabs withWholeHatsAtTheEnds_(Slabs slabs, FaceExtent<dim> const& extent) const
    {
        for (auto& [node, slab] : slabs)
            for (auto const tangent : tangents_())
            {
                bool const atAnEnd = node[tangent] == extent.lowerNode[tangent]
                                     or node[tangent] == extent.upperNode[tangent];
                if (atAnEnd and !extent.periodic[tangent])
                    for (auto& sums : slab)
                        sums *= 2.;
            }
        return slabs;
    }

    //! (1/4, 1/2, 1/4) along each tangent in turn, the neighbours resolved as any position
    Slabs smoothedAlongTheFace_(Slabs slabs, FaceExtent<dim> const& extent) const
    {
        for (auto const tangent : tangents_())
        {
            Slabs smoothed;
            for (auto const& [node, slab] : slabs)
            {
                auto before = node, after = node;
                before[tangent] -= 1;
                after[tangent] += 1;
                auto const& slabBefore = slabs.at(resolvedOn_(extent, before));
                auto const& slabAfter  = slabs.at(resolvedOn_(extent, after));

                std::vector<daughton::Sums> here(slab.size());
                for (std::size_t population = 0; population < slab.size(); ++population)
                    here[population] = daughton::faceSmooth(
                        slabBefore[population], slab[population], slabAfter[population]);
                smoothed.emplace(node, std::move(here));
            }
            slabs = std::move(smoothed);
        }
        return slabs;
    }

    //! the time filter (fit_memory), from the node's filtered sums of the last rebuild
    std::vector<daughton::Sums>
    filtered_(Point const& node, std::vector<daughton::Sums> const& smoothed, double const dt) const
    {
        auto const previous = table_.find(node);
        bool const remembers
            = previous != table_.end() and previous->second.filtered.size() == smoothed.size();
        bool const filtersNow = remembers and options_.fitMemory > 0. and dt > 0.;
        if (!filtersNow)
            return smoothed;

        double const fraction = daughton::relaxFraction(dt, options_.fitMemory);
        std::vector<daughton::Sums> filtered(smoothed.size());
        for (std::size_t population = 0; population < smoothed.size(); ++population)
            filtered[population] = daughton::relax(previous->second.filtered[population],
                                                   smoothed[population], fraction);
        return filtered;
    }

    FaceNodeGhost ghostOf_(std::vector<daughton::Sums> const& filtered,
                           std::vector<double> const& populationMasses,
                           FaceNodeRecord<dim> const& record) const
    {
        std::vector<PopulationFit> fits;
        fits.reserve(filtered.size());
        for (std::size_t population = 0; population < filtered.size(); ++population)
            fits.push_back(PopulationFit{daughton::toMoments(filtered[population]),
                                         populationMasses[population]});

        bool const electronPressureKnown = std::isfinite(record.Pe);
        FaceNodeInput const input{.populations = fits,
                                  .Bt2         = record.Bt2,
                                  .Bn2         = record.Bn2,
                                  .Pe          = electronPressureKnown ? record.Pe : 0.,
                                  .side        = *side_,
                                  .normal      = normal_};
        return ghostState(input, electronPressureKnown ? options_
                                                       : open_face_detail::withoutWave(options_));
    }


    // ---------------------------------------------------------------- lookups

    /**
     * @brief The value at the level-@p level face node @p levelNode: the level-0 position
     * levelNode / 2^L, linear between the two level-0 nodes around it along each tangent. A
     * level-0 node reads its own value only (exact).
     */
    template<typename Value, typename ValueAtTableNode>
    Value interpolated_(int const level, Point const& levelNode,
                        ValueAtTableNode const& valueAtTableNode) const
    {
        if (level < 0)
            throw std::runtime_error("open face: level " + std::to_string(level));
        int const nodesPerCoarseNode = 1 << level; // refinement ratio 2 between levels

        Point below = projected_(levelNode);
        std::array<double, dim> fraction{};
        for (auto const tangent : tangents_())
        {
            below[tangent]
                = open_face_table_detail::floorDivided(levelNode[tangent], nodesPerCoarseNode);
            fraction[tangent]
                = static_cast<double>(levelNode[tangent] - below[tangent] * nodesPerCoarseNode)
                  / nodesPerCoarseNode;
        }

        Value total{};
        for (std::size_t corner = 0; corner < cornerCount; ++corner)
        {
            Point node          = below;
            double weight       = 1.;
            auto const tangents = tangents_();
            for (std::size_t bit = 0; bit < tangents.size(); ++bit)
            {
                auto const tangent    = tangents[bit];
                bool const takesAbove = (corner >> bit) & 1u;
                if (takesAbove)
                    node[tangent] += 1;
                weight *= takesAbove ? fraction[tangent] : 1. - fraction[tangent];
            }
            if (weight > 0.)
                total = total + weight * valueAtTableNode(resolvedOn_(extent_, node));
        }
        return total;
    }

    /**
     * @brief The 2^(dim-1) face nodes around @p position, for a quantity of @p centering: offsets
     * 0 or 1 along each tangent where it is dual, 0 along a primal one. A primal tangent gives
     * each node twice, every node as often: the mean over the corners is that of the nodes.
     */
    Corners nodesAround_(Point const& position,
                         std::array<QtyCentering, dim> const& centering) const
    {
        Corners corners;
        for (std::size_t corner = 0; corner < cornerCount; ++corner)
        {
            Point node          = projected_(position);
            auto const tangents = tangents_();
            for (std::size_t bit = 0; bit < tangents.size(); ++bit)
            {
                auto const tangent    = tangents[bit];
                bool const offsetHere = (corner >> bit) & 1u;
                if (offsetHere and centering[tangent] == QtyCentering::dual)
                    node[tangent] += 1;
            }
            corners[corner] = node;
        }
        return corners;
    }

    //! a table built by set() may have holes: a cell must not read one
    FaceNodeState const& fittedStateAt_(Point const& tableNode) const
    {
        auto const found = table_.find(tableNode);
        if (found == table_.end())
            throw std::runtime_error("open face: no state at the face node "
                                     + describe_(tableNode));
        return found->second;
    }

    //! a hole (a table built by set()) has no wave
    double amplitudeAtTableNode_(Point const& tableNode) const
    {
        auto const found = table_.find(tableNode);
        return found == table_.end() ? 0. : found->second.ghost.a;
    }

    static daughton::Sums populationSums_(FaceNodeGhost const& ghost, std::size_t const population)
    {
        if (population >= ghost.populations.size())
            return daughton::Sums{};
        return daughton::toSums(ghost.populations[population]);
    }

    static std::string describe_(Point const& node)
    {
        std::string text = "(";
        for (std::size_t direction = 0; direction < dim; ++direction)
            text += (direction > 0 ? ", " : "") + std::to_string(node[direction]);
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
