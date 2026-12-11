#ifndef PHARE_CORE_NUMERICS_BOUNDARY_CONDITION_OPEN_FACE_STATE_HPP
#define PHARE_CORE_NUMERICS_BOUNDARY_CONDITION_OPEN_FACE_STATE_HPP

#include "core/data/grid/gridlayoutdefs.hpp"
#include "core/def.hpp"
#include "core/numerics/boundary_condition/daughton_injection.hpp"
#include "core/numerics/boundary_condition/open_face_ghost_state.hpp"

#include <array>
#include <cstddef>
#include <functional>
#include <map>
#include <numeric>
#include <utility>

namespace PHARE::core
{
/**
 * @brief The ghost state of every face node of one open face, shared by the particle conditions,
 * the B condition and the E condition of that face (one ghost state, so they all agree).
 *
 * Written by whoever fits the state (once per step), read by the others. It holds, per level and
 * per face node, a FaceNodeGhost: "one state serves every patch of the face on this rank"
 * (same storage as the Daughton condition's nodes_).
 *
 * Indices are AMR indices of the face node, all dimensions given; the component along the
 * normal is ignored (a face node and the ghost cell in front of it are the same key), so a caller
 * never needs to know which index the face sits at. Along the face, the node i is at the lower
 * corner of the cell i and the dual position i lies between the nodes i and i + 1.
 */
template<std::size_t dim>
class OpenFaceState
{
    static_assert(dim > 0 and dim < 4, "Only dimensions 1,2,3 are supported.");

public:
    using Point = std::array<int, dim>;

    OpenFaceState(OpenFaceOptions const& options, std::size_t const normal)
        : options_{options}
        , normal_{normal}
    {
    }

    NO_DISCARD OpenFaceOptions const& options() const { return options_; }
    NO_DISCARD std::size_t normal() const { return normal_; }


    void set(int const level, Point const& faceNode, FaceNodeGhost ghost)
    {
        nodes_.insert_or_assign(keyOf(level, faceNode), std::move(ghost));
    }


    //! forget the nodes of one level (it is regridded); the other levels are kept
    void clear(int const level)
    {
        std::erase_if(nodes_, [&](auto const& node) { return node.first.first == level; });
    }


    /**
     * @brief The state injected by a face cell for one population: the mean of the 2^(dim-1)
     * face nodes of the cell, averaged in conserved form (the sums n, n U, P + n U U), so a
     * uniform state returns itself. A node that was never set counts as an empty state.
     */
    NO_DISCARD daughton::Moments cellGhost(int const level, Point const& faceCell,
                                           std::size_t const population) const
    {
        auto const corners = cornersOf(faceCell);
        auto const sums    = std::transform_reduce(
            corners.begin(), corners.end(), daughton::Sums{}, std::plus<>{},
            [&](Point const& node) { return populationSums(level, node, population); });
        return daughton::toMoments((1. / corners.size()) * sums);
    }


    /**
     * @brief The amplitude a at a position along the face: the face node itself if the position is
     * primal, the mean of the nodes around it (2^(dim-1) corners) if it is dual. A node never
     * set has a = 0.
     */
    NO_DISCARD double amplitude(int const level, Point const& index,
                                QtyCentering const centering) const
    {
        if (centering == QtyCentering::primal)
            return ghostAt(level, index).a;

        auto const nodes = cornersOf(index);
        auto const total
            = std::transform_reduce(nodes.begin(), nodes.end(), 0., std::plus<>{},
                                    [&](Point const& node) { return ghostAt(level, node).a; });
        return total / static_cast<double>(nodes.size());
    }


private:
    static constexpr std::size_t cornerCount = 1u << (dim - 1);
    using Corners                            = std::array<Point, cornerCount>;
    using Key                                = std::pair<int, Point>;


    //! the index of a node with the component along the normal dropped: it does not matter
    Point alongTheFace(Point node) const
    {
        node[normal_] = 0;
        return node;
    }

    Key keyOf(int const level, Point const& node) const { return {level, alongTheFace(node)}; }


    //! the 2^(dim-1) nodes of the face cell @p cell: offsets 0 or 1 along each tangent
    Corners cornersOf(Point const& cell) const
    {
        Corners corners;
        for (std::size_t corner = 0; corner < cornerCount; ++corner)
        {
            Point node             = alongTheFace(cell);
            std::size_t tangential = 0;
            for (std::size_t direction = 0; direction < dim; ++direction)
                if (direction != normal_)
                    node[direction] += static_cast<int>((corner >> tangential++) & 1u);
            corners[corner] = node;
        }
        return corners;
    }


    FaceNodeGhost const& ghostAt(int const level, Point const& node) const
    {
        static FaceNodeGhost const unknown{};
        auto const found = nodes_.find(keyOf(level, node));
        return found == nodes_.end() ? unknown : found->second;
    }


    daughton::Sums populationSums(int const level, Point const& node,
                                  std::size_t const population) const
    {
        auto const& ghost = ghostAt(level, node);
        if (population >= ghost.populations.size())
            return daughton::Sums{};
        return daughton::toSums(ghost.populations[population]);
    }


    OpenFaceOptions options_;
    std::size_t normal_;
    std::map<Key, FaceNodeGhost> nodes_;
};

} // namespace PHARE::core

#endif // PHARE_CORE_NUMERICS_BOUNDARY_CONDITION_OPEN_FACE_STATE_HPP
