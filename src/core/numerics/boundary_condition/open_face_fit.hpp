#ifndef PHARE_CORE_NUMERICS_BOUNDARY_CONDITION_OPEN_FACE_FIT_HPP
#define PHARE_CORE_NUMERICS_BOUNDARY_CONDITION_OPEN_FACE_FIT_HPP

#include "core/boundary/boundary_defs.hpp"
#include "core/data/grid/gridlayoutdefs.hpp"
#include "core/def.hpp"
#include "core/numerics/boundary_condition/daughton_face_sums.hpp"
#include "core/numerics/boundary_condition/daughton_injection.hpp"
#include "core/numerics/boundary_condition/open_face_ghost_state.hpp"
#include "core/numerics/boundary_condition/open_face_state.hpp"
#include "core/utilities/box/box.hpp"
#include "core/utilities/box/box_spans.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <iterator>
#include <limits>
#include <optional>
#include <ranges>
#include <stdexcept>
#include <string>
#include <vector>

/**
 * @file
 * What a patch measures at an open face (IMPL_SPEC_AMR_v1 section 1.4), with plain fields and a
 * GridLayout, no SAMRAI: the messenger calls faceNodeRecords on every level-0 patch that touches
 * an open face, gathers the records of every rank and builds the face table from them
 * (OpenFaceState::rebuild: time filter, wave amplitude smoothed along the face, ghost state).
 *
 * For each face node of the patch: each population's 10 border-summed sums, read at nodes 1 and
 * 2 inside the face (same tangential index); B and P_e next to the face.
 *
 *              face
 *     node      0         1         2
 *     outside   |  cell 0 |  cell 1 |  cell 2 |   inside ...       (lower face; mirrored on
 *                                                                    an upper one)
 *
 * The sums are deposited with the order-1 hat whatever the interpolation order (depositSums):
 * node k gathers the cells k - 1 and k. Nodes 1 and 2 are therefore complete with the 3 cells
 * next to the face (faceSumBandDepth), and never need anything beyond the face.
 */
namespace PHARE::core
{
//! cells next to a face whose particles go into the sum fields: node 2 gathers cells 1 and 2
inline constexpr int faceSumBandDepth = 3;


/**
 * @brief Replaced by the face table. How many nodes beyond a physical end of the face the fit
 * continues its state: the ghosts that the conditions of the face fill in the corner ghost boxes
 * it rules, fields and particles.
 */
template<typename GridLayoutT>
inline constexpr int faceEndOverhang
    = std::max(GridLayoutT::options.field_ghost_width, GridLayoutT::options.particle_ghost_width);


/**
 * @brief The cells whose particles the sum fields of a face need: the faceSumBandDepth cells next
 * to the face, along the whole patch and @p overhang cells beyond it along the face (the cells in
 * front of a neighbour: this patch holds the particles in transit there).
 */
template<std::size_t dim>
NO_DISCARD Box<int, dim> faceSumBand(Box<int, dim> const& patchCells,
                                     BoundaryLocation const location, int const overhang)
{
    auto const normal      = static_cast<std::size_t>(getDirection(location));
    bool const onLowerFace = getSide(location) == Side::Lower;
    int const deepest      = faceSumBandDepth - 1;

    auto band = grow(patchCells, overhang);
    band.lower[normal]
        = onLowerFace ? patchCells.lower[normal] : patchCells.upper[normal] - deepest;
    band.upper[normal]
        = onLowerFace ? patchCells.lower[normal] + deepest : patchCells.upper[normal];
    return band;
}


/**
 * @brief Where an open face is on one patch, in AMR indices: its nodes, which way is out, and,
 * along each tangent, whether the face goes on beyond the patch.
 *
 * Where it goes on (a neighbour patch, or a periodic image), the border sums made this patch's
 * ghost nodes there complete, and the smoothing along the face reads them. Where it does not (a
 * physical end of the face: a corner of the domain), nothing was deposited beyond: the end node
 * holds half of its order-1 hat along that tangent. Its sums are doubled there (exact for a
 * uniform plasma), and the smoothing uses the node itself for the missing neighbour.
 */
template<std::size_t dim>
struct OpenFaceOnPatch
{
    using Point = std::array<int, dim>;

    /**
     * @param location the face.
     * @param patchCells the cells of the patch.
     * @param ghostBox the ghost cells beyond the face (PhysicalBoundaryBox::box of codimension 1):
     * along the face, it reaches beyond the patch where the face goes on.
     */
    OpenFaceOnPatch(BoundaryLocation const location, Box<int, dim> const& patchCells,
                    Box<int, dim> const& ghostBox)
        : normal{static_cast<std::size_t>(getDirection(location))}
        , side{getSide(location)}
        , outward{static_cast<int>(side)}
        , cellsAlongNormal{patchCells.upper[normal] - patchCells.lower[normal] + 1}
        , faceNodes{faceNodesOf_(patchCells)}
        , readNodes{readNodesOf_(patchCells, ghostBox)}
    {
    }

    std::size_t normal;
    Side side;
    int outward;             //!< +1 on an upper face, -1 on a lower face
    int cellsAlongNormal;    //!< thickness of the patch
    Box<int, dim> faceNodes; //!< the primal nodes on the face, over the patch
    Box<int, dim> readNodes; //!< faceNodes, plus one node along each tangent where the face goes on

    //! the node @p depth nodes inside the face from @p faceNode, at the same tangential index
    NO_DISCARD Point inside(Point node, int const depth) const
    {
        node[normal] -= outward * depth;
        return node;
    }

    //! index along the normal of the cells just inside the face
    NO_DISCARD int firstInsideCell() const
    {
        int const faceNode = faceNodes.lower[normal];
        return outward > 0 ? faceNode - 1 : faceNode;
    }

    //! the directions along the face
    NO_DISCARD auto tangents() const
    {
        return std::views::iota(std::size_t{0}, dim)
               | std::views::filter(
                   [normal = normal](std::size_t const direction) { return direction != normal; });
    }

    //! replaced by the face table. 2 per tangent along which @p node ends the face with nothing
    //! beyond: half its hat is empty
    NO_DISCARD double halfHatCorrection(Point const& node) const
    {
        double correction = 1.;
        for (auto const tangent : tangents())
            if (endsTheFace_(node, tangent))
                correction *= 2.;
        return correction;
    }

    /**
     * @brief Replaced by the face table. faceNodes, and @p overhang nodes more beyond each physical
     * end of the face (a tangent along which it does not go on): where the ghost boxes of the
     * corners it rules read it.
     */
    NO_DISCARD Box<int, dim> nodesWithEndsContinued(int const overhang) const
    {
        auto nodes = faceNodes;
        for (auto const tangent : tangents())
        {
            if (!goesOnBelow_(tangent))
                nodes.lower[tangent] -= overhang;
            if (!goesOnAbove_(tangent))
                nodes.upper[tangent] += overhang;
        }
        return nodes;
    }

    //! replaced by the face table. The face node nearest to @p node: the end node, beyond an end
    NO_DISCARD Point nearestFaceNode(Point node) const
    {
        for (std::size_t direction = 0; direction < dim; ++direction)
            node[direction] = std::clamp(node[direction], faceNodes.lower[direction],
                                         faceNodes.upper[direction]);
        return node;
    }

private:
    Box<int, dim> faceNodesOf_(Box<int, dim> const& patchCells) const
    {
        auto nodes = patchCells;
        for (std::size_t direction = 0; direction < dim; ++direction)
            nodes.upper[direction] += 1; // one more node than cells
        int const faceNode  = outward > 0 ? patchCells.upper[normal] + 1 : patchCells.lower[normal];
        nodes.lower[normal] = faceNode;
        nodes.upper[normal] = faceNode;
        return nodes;
    }

    Box<int, dim> readNodesOf_(Box<int, dim> const& patchCells, Box<int, dim> const& ghostBox) const
    {
        auto nodes = faceNodes;
        for (auto const tangent : tangents())
        {
            if (ghostBox.lower[tangent] < patchCells.lower[tangent])
                nodes.lower[tangent] -= 1;
            if (ghostBox.upper[tangent] > patchCells.upper[tangent])
                nodes.upper[tangent] += 1;
        }
        return nodes;
    }

    bool goesOnBelow_(std::size_t const tangent) const
    {
        return readNodes.lower[tangent] < faceNodes.lower[tangent];
    }

    bool goesOnAbove_(std::size_t const tangent) const
    {
        return readNodes.upper[tangent] > faceNodes.upper[tangent];
    }

    bool endsTheFace_(Point const& node, std::size_t const tangent) const
    {
        bool const atLowerEnd = node[tangent] == faceNodes.lower[tangent];
        bool const atUpperEnd = node[tangent] == faceNodes.upper[tangent];
        return (atLowerEnd and !goesOnBelow_(tangent)) or (atUpperEnd and !goesOnAbove_(tangent));
    }
};


/** @brief The 10 sum fields of one population on a patch, and its mass. */
template<typename FieldT>
struct PopulationSumFields
{
    std::array<FieldT*, daughton::nbrSums> sums{}; //!< all null if the population has none
    double mass = 1.;

    //! a population without sum fields has no state at the face: it injects nothing
    NO_DISCARD bool hasSums() const { return sums[0] != nullptr; }
};


//! the squares of B at a face node, along the face (tangents) and along the normal
struct FaceMagneticSquares
{
    double Bt2 = 0.;
    double Bn2 = 0.;
};


namespace open_face_fit_detail
{
    template<std::size_t dim>
    std::array<int, dim> asNode(auto const& point)
    {
        std::array<int, dim> node;
        for (std::size_t direction = 0; direction < dim; ++direction)
            node[direction] = point[direction];
        return node;
    }

    //! position of @p node in a vector holding one value per node of @p nodes (row-major)
    template<std::size_t dim>
    std::size_t flatIndex(Box<int, dim> const& nodes, std::array<int, dim> const& node)
    {
        std::size_t index = 0;
        for (std::size_t direction = 0; direction < dim; ++direction)
            index = index
                        * static_cast<std::size_t>(nodes.upper[direction] - nodes.lower[direction]
                                                   + 1)
                    + static_cast<std::size_t>(node[direction] - nodes.lower[direction]);
        return index;
    }

    //! (1/4, 1/2, 1/4) along @p tangent; at an end of @p nodes the missing neighbour is the node
    template<std::size_t dim>
    std::vector<daughton::Sums> smoothedAlong(std::vector<daughton::Sums> const& values,
                                              Box<int, dim> const& nodes, std::size_t const tangent)
    {
        std::vector<daughton::Sums> smoothed(values.size());
        for_each_point(nodes, [&](auto const& point) {
            auto const node = asNode<dim>(point);
            auto before     = node;
            auto after      = node;
            if (node[tangent] > nodes.lower[tangent])
                before[tangent] -= 1;
            if (node[tangent] < nodes.upper[tangent])
                after[tangent] += 1;
            smoothed[flatIndex(nodes, node)] = daughton::faceSmooth(
                values[flatIndex(nodes, before)], values[flatIndex(nodes, node)],
                values[flatIndex(nodes, after)]);
        });
        return smoothed;
    }
} // namespace open_face_fit_detail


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
 * @brief One population's slab at a face node: the mean of the sums at nodes 1 and 2 inside the
 * face. At a physical end of the face the node holds half its hat along that tangent: the face
 * table makes up for it (OpenFaceState::rebuild), not this.
 */
template<std::size_t dim, typename FieldT, typename GridLayoutT>
NO_DISCARD daughton::Sums meanSlabSums(std::array<FieldT*, daughton::nbrSums> const& sums,
                                       GridLayoutT const& layout, OpenFaceOnPatch<dim> const& face,
                                       std::array<int, dim> const& faceNode)
{
    auto const atNode1 = daughton::readSums(sums, layout, face.inside(faceNode, 1));
    auto const atNode2 = daughton::readSums(sums, layout, face.inside(faceNode, 2));
    return 0.5 * (atNode1 + atNode2);
}


//! replaced by the face table: meanSlabSums with the empty half hat at a physical end made up for
template<std::size_t dim, typename FieldT, typename GridLayoutT>
NO_DISCARD daughton::Sums slabSums(std::array<FieldT*, daughton::nbrSums> const& sums,
                                   GridLayoutT const& layout, OpenFaceOnPatch<dim> const& face,
                                   std::array<int, dim> const& faceNode)
{
    return face.halfHatCorrection(faceNode) * meanSlabSums(sums, layout, face, faceNode);
}


/**
 * @brief Replaced by the face table. One population's sums at every face node of the patch (in
 * for_each_point order of face.faceNodes): slabSums smoothed along the face, (1/4, 1/2, 1/4) along
 * each tangent in turn, reading one node beyond the patch where the face goes on.
 */
template<std::size_t dim, typename FieldT, typename GridLayoutT>
NO_DISCARD std::vector<daughton::Sums>
smoothedSlabSums(std::array<FieldT*, daughton::nbrSums> const& sums, GridLayoutT const& layout,
                 OpenFaceOnPatch<dim> const& face)
{
    using namespace open_face_fit_detail;

    std::vector<daughton::Sums> values(face.readNodes.size());
    for_each_point(face.readNodes, [&](auto const& point) {
        auto const node                         = asNode<dim>(point);
        values[flatIndex(face.readNodes, node)] = slabSums(sums, layout, face, node);
    });

    for (auto const tangent : face.tangents())
        values = smoothedAlong(values, face.readNodes, tangent);

    std::vector<daughton::Sums> onFaceNodes(face.faceNodes.size());
    for_each_point(face.faceNodes, [&](auto const& point) {
        auto const node                              = asNode<dim>(point);
        onFaceNodes[flatIndex(face.faceNodes, node)] = values[flatIndex(face.readNodes, node)];
    });
    return onFaceNodes;
}


/**
 * @brief One component of a field at a face node, from its last values inside the face: along
 * the normal, the face value where it is primal, the cell just inside where it is dual (N - 1/2);
 * along the face, the mean of the two cells around the node where it is dual.
 */
template<std::size_t dim, typename FieldT, typename GridLayoutT>
NO_DISCARD double valueAtFaceNode(FieldT const& field, GridLayoutT const& layout,
                                  OpenFaceOnPatch<dim> const& face,
                                  std::array<int, dim> const& faceNode)
{
    auto const centering = GridLayoutT::centering(field.physicalQuantity());
    auto nearest         = faceNode;
    if (centering[face.normal] == QtyCentering::dual)
        nearest[face.normal] = face.firstInsideCell();

    // a corner is a set of offsets -1 (one bit per direction): only along the dual tangents
    auto const onDualTangentsOnly = [&](std::size_t const corner) {
        for (std::size_t direction = 0; direction < dim; ++direction)
        {
            bool const offsetHere = (corner >> direction) & 1u;
            bool const averagedHere
                = direction != face.normal and centering[direction] == QtyCentering::dual;
            if (offsetHere and !averagedHere)
                return false;
        }
        return true;
    };

    double total      = 0.;
    std::size_t count = 0;
    for (std::size_t corner = 0; corner < (1u << dim); ++corner)
    {
        if (!onDualTangentsOnly(corner))
            continue;
        auto index = nearest;
        for (std::size_t direction = 0; direction < dim; ++direction)
            index[direction] -= static_cast<int>((corner >> direction) & 1u);
        auto const local = localIndexOf(layout, centering, index);
        total += field(local);
        ++count;
    }
    return total / static_cast<double>(count);
}


//! B^2 at a face node, split along the face and along the normal (valueAtFaceNode per component)
template<std::size_t dim, typename VecFieldT, typename GridLayoutT>
NO_DISCARD FaceMagneticSquares magneticSquaresAt(VecFieldT const& B, GridLayoutT const& layout,
                                                 OpenFaceOnPatch<dim> const& face,
                                                 std::array<int, dim> const& faceNode)
{
    FaceMagneticSquares squares;
    for (std::size_t component = 0; component < 3; ++component)
    {
        double const Bcomponent = valueAtFaceNode(B[component], layout, face, faceNode);
        auto& square            = component == face.normal ? squares.Bn2 : squares.Bt2;
        square += Bcomponent * Bcomponent;
    }
    return squares;
}


/**
 * @brief P_e at node 1 inside the face. Nothing if @p Pe is null (not computed yet: a level being
 * created) or not finite there (never computed on this patch data: the first step after a level-0
 * rebalance, which does not move P_e).
 */
template<std::size_t dim, typename FieldT, typename GridLayoutT>
NO_DISCARD std::optional<double> electronPressureAt(FieldT const* Pe, GridLayoutT const& layout,
                                                    OpenFaceOnPatch<dim> const& face,
                                                    std::array<int, dim> const& faceNode)
{
    if (Pe == nullptr)
        return std::nullopt;
    auto const centering = GridLayoutT::centering(Pe->physicalQuantity());
    auto const atNode1   = localIndexOf(layout, centering, face.inside(faceNode, 1));
    double const value   = (*Pe)(atNode1);
    if (!std::isfinite(value))
        return std::nullopt;
    return value;
}


namespace open_face_fit_detail
{
    template<std::size_t dim>
    void throwIfTooThin(OpenFaceOnPatch<dim> const& face)
    {
        if (face.cellsAlongNormal < faceSumBandDepth)
            throw std::runtime_error("open face: the fit reads nodes 1 and 2 inside the face, so a "
                                     "patch touching it needs "
                                     + std::to_string(faceSumBandDepth)
                                     + " cells along the normal, got "
                                     + std::to_string(face.cellsAlongNormal));
    }
} // namespace open_face_fit_detail


/**
 * @brief What this patch measures at its own face nodes (face.faceNodes): one record per node,
 * for the face table (OpenFaceState::rebuild).
 *
 * @param populations the sum fields and mass of every population, in the ions' order: the slab
 * of a record keeps it (a population without sum fields has an empty slab: zero sums).
 * @param B the magnetic field, its ghosts filled (the mean along a dual tangent reads one).
 * @param Pe the electron pressure; null where it is not computed yet: the records then hold NaN,
 * and the table has no wave there.
 */
template<std::size_t dim, typename FieldT, typename PressureFieldT, typename VecFieldT,
         typename GridLayoutT>
NO_DISCARD std::vector<FaceNodeRecord<dim>>
faceNodeRecords(OpenFaceOnPatch<dim> const& face,
                std::vector<PopulationSumFields<FieldT>> const& populations, VecFieldT const& B,
                PressureFieldT const* Pe, GridLayoutT const& layout)
{
    using namespace open_face_fit_detail;
    throwIfTooThin(face);

    auto const slabAt = [&](std::array<int, dim> const& faceNode) {
        std::vector<daughton::Sums> slab;
        slab.reserve(populations.size());
        std::ranges::transform(populations, std::back_inserter(slab), [&](auto const& population) {
            return population.hasSums() ? meanSlabSums(population.sums, layout, face, faceNode)
                                        : daughton::Sums{};
        });
        return slab;
    };

    std::vector<FaceNodeRecord<dim>> records;
    records.reserve(face.faceNodes.size());
    for_each_point(face.faceNodes, [&](auto const& point) {
        auto const faceNode        = asNode<dim>(point);
        auto const magneticSquares = magneticSquaresAt(B, layout, face, faceNode);
        records.push_back(
            FaceNodeRecord<dim>{.node = faceNode,
                                .slab = slabAt(faceNode),
                                .Bt2  = magneticSquares.Bt2,
                                .Bn2  = magneticSquares.Bn2,
                                .Pe   = electronPressureAt(Pe, layout, face, faceNode)
                                          .value_or(std::numeric_limits<double>::quiet_NaN())});
    });
    return records;
}


/**
 * @brief Replaced by the face table. The ghost state of every face node of one patch, in
 * for_each_point order of face.faceNodes.
 *
 * @param populations the sum fields and mass of every population, in the ions' order: the ghost
 * state keeps it, so the particle conditions index it the same way.
 * @param B the magnetic field, its ghosts filled (the mean along a dual tangent reads one).
 * @param Pe the electron pressure; null where it is not computed yet. Where P_e is not known the
 * ghost state is the fit alone (a = 0).
 */
template<std::size_t dim, typename FieldT, typename PressureFieldT, typename VecFieldT,
         typename GridLayoutT>
NO_DISCARD std::vector<FaceNodeGhost>
faceNodeGhosts(OpenFaceOptions const& options, OpenFaceOnPatch<dim> const& face,
               std::vector<PopulationSumFields<FieldT>> const& populations, VecFieldT const& B,
               PressureFieldT const* Pe, GridLayoutT const& layout)
{
    using namespace open_face_fit_detail;

    // per population, per face node
    std::vector<std::vector<daughton::Sums>> fits;
    fits.reserve(populations.size());
    std::ranges::transform(populations, std::back_inserter(fits), [&](auto const& population) {
        return population.hasSums() ? smoothedSlabSums(population.sums, layout, face)
                                    : std::vector<daughton::Sums>(face.faceNodes.size());
    });

    auto const fitsAt = [&](std::size_t const node) {
        std::vector<PopulationFit> here;
        here.reserve(populations.size());
        for (std::size_t population = 0; population < populations.size(); ++population)
            here.push_back(PopulationFit{daughton::toMoments(fits[population][node]),
                                         populations[population].mass});
        return here;
    };

    std::vector<FaceNodeGhost> ghosts(face.faceNodes.size());
    for_each_point(face.faceNodes, [&](auto const& point) {
        auto const faceNode         = asNode<dim>(point);
        auto const nodeIndex        = flatIndex(face.faceNodes, faceNode);
        auto const populationFits   = fitsAt(nodeIndex);
        auto const magneticSquares  = magneticSquaresAt(B, layout, face, faceNode);
        auto const electronPressure = electronPressureAt(Pe, layout, face, faceNode);

        FaceNodeInput const input{.populations = populationFits,
                                  .Bt2         = magneticSquares.Bt2,
                                  .Bn2         = magneticSquares.Bn2,
                                  .Pe          = electronPressure.value_or(0.),
                                  .side        = face.side,
                                  .normal      = face.normal};
        auto const nodeOptions
            = electronPressure ? options : open_face_detail::withoutWave(options);
        ghosts[nodeIndex] = ghostState(input, nodeOptions);
    });
    return ghosts;
}


/**
 * @brief Replaced by the face table (faceNodeRecords, OpenFaceState::rebuild): kept while the
 * messenger still calls it. Set, in @p state, the ghost state of every face node of one patch, for
 * level
 * @p levelNumber (faceNodeGhosts), and beyond each physical end of the face the state of its end
 * node (zero gradient along the face), over faceEndOverhang nodes: the corner ghost boxes that
 * the face rules read them.
 *
 * A node shared by two patches is set by both, to the same value: its sums are border-summed,
 * and so are those of the node beyond, which the smoothing reads. The messenger forgets the
 * nodes of the level (OpenFaceState::clear) before its patches set them.
 */
template<std::size_t dim, typename FieldT, typename PressureFieldT, typename VecFieldT,
         typename GridLayoutT>
void fitOpenFace(OpenFaceState<dim>& state, int const levelNumber, OpenFaceOnPatch<dim> const& face,
                 std::vector<PopulationSumFields<FieldT>> const& populations, VecFieldT const& B,
                 PressureFieldT const* Pe, GridLayoutT const& layout)
{
    using namespace open_face_fit_detail;
    throwIfTooThin(face);

    auto const ghosts = faceNodeGhosts(state.options(), face, populations, B, Pe, layout);
    for_each_point(face.nodesWithEndsContinued(faceEndOverhang<GridLayoutT>),
                   [&](auto const& point) {
                       auto const node     = asNode<dim>(point);
                       auto const faceNode = face.nearestFaceNode(node);
                       state.set(levelNumber, node, ghosts[flatIndex(face.faceNodes, faceNode)]);
                   });
}

} // namespace PHARE::core

#endif // PHARE_CORE_NUMERICS_BOUNDARY_CONDITION_OPEN_FACE_FIT_HPP
