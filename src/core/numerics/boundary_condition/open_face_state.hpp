#ifndef PHARE_CORE_NUMERICS_BOUNDARY_CONDITION_OPEN_FACE_STATE_HPP
#define PHARE_CORE_NUMERICS_BOUNDARY_CONDITION_OPEN_FACE_STATE_HPP

#include "core/data/grid/gridlayoutdefs.hpp"
#include "core/def.hpp"
#include "core/numerics/boundary_condition/daughton_injection.hpp"
#include "core/numerics/boundary_condition/open_face_ghost_state.hpp"

#include <array>
#include <compare>
#include <cstddef>
#include <functional>
#include <map>
#include <numeric>
#include <stdexcept>
#include <string>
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
        if (normal_ >= dim)
            throw std::runtime_error("OpenFaceState: normal direction " + std::to_string(normal_)
                                     + " in dimension " + std::to_string(dim));
    }

    NO_DISCARD OpenFaceOptions const& options() const { return options_; }
    NO_DISCARD std::size_t normal() const { return normal_; }


    void set(int const level, Point const& faceNode, FaceNodeGhost ghost)
    {
        nodes_.insert_or_assign(keyOf(level, faceNode), std::move(ghost));
    }


    //! forget the nodes of one level (before it is fitted again); the other levels are kept
    void clear(int const level)
    {
        std::erase_if(nodes_, [&](auto const& entry) { return entry.first.level == level; });
    }


    /**
     * @brief The state injected by a face cell for one population: the mean of the 2^(dim-1)
     * face nodes of the cell, averaged in conserved form (the sums n, n U, P + n U U), so a
     * uniform state returns itself.
     *
     * The price of the conserved form: a velocity difference delta between two nodes becomes
     * extra variance in the cell (delta^2 / 4 along it, for two nodes of the same n), a heating
     * where the velocity along the face is sheared (the edge of an exhaust). Small while
     * delta << vth.
     *
     * @throws std::runtime_error if a node of the cell was never set on @p level: a fill before the
     * fit of that level (level creation, regrid, restart) would otherwise inject a half-empty cell
     * silently.
     */
    NO_DISCARD daughton::Moments cellGhost(int const level, Point const& faceCell,
                                           std::size_t const population) const
    {
        auto const sumsAt = [&](Point const& node) {
            return populationSums(fittedGhostAt(level, node), population);
        };
        auto const corners = nodesAround(faceCell, cellCentering);
        auto const sums    = std::transform_reduce(corners.begin(), corners.end(), daughton::Sums{},
                                                   std::plus<>{}, sumsAt);
        return daughton::toMoments((1. / static_cast<double>(corners.size())) * sums);
    }


    /**
     * @brief The amplitude a at a position along the face of a quantity of @p centering (its entry
     * along the normal is ignored): the mean of the face nodes around the position, the nodes i
     * and i + 1 along each tangent where it is dual, the node itself along a primal one.
     *
     * A node never set counts as a = 0, deliberately (unlike cellGhost, no error): B is then the
     * plain mirror there. Such a node is on a level not fitted (only the root level is, today), or
     * in front of a patch this rank does not hold.
     */
    NO_DISCARD double amplitude(int const level, Point const& position,
                                std::array<QtyCentering, dim> const& centering) const
    {
        auto const nodes = nodesAround(position, centering);
        double const total
            = std::transform_reduce(nodes.begin(), nodes.end(), 0., std::plus<>{},
                                    [&](Point const& node) { return amplitudeAt(level, node); });
        return total / static_cast<double>(nodes.size());
    }


private:
    static constexpr std::size_t cornerCount = 1u << (dim - 1);
    using Corners                            = std::array<Point, cornerCount>;

    //! a face node: its level, and its index with the component along the normal dropped
    struct Key
    {
        int level;
        Point alongTheFace;

        auto operator<=>(Key const&) const = default;
    };

    //! a face cell is at the dual position along every tangent
    static constexpr std::array<QtyCentering, dim> cellCentering = [] {
        std::array<QtyCentering, dim> centering{};
        centering.fill(QtyCentering::dual);
        return centering;
    }();


    //! the index of a node with the component along the normal dropped: it does not matter
    Point projectedOnTheFace(Point node) const
    {
        node[normal_] = 0;
        return node;
    }

    Key keyOf(int const level, Point const& node) const
    {
        return {level, projectedOnTheFace(node)};
    }


    /**
     * @brief The 2^(dim-1) face nodes around @p position, for a quantity of @p centering: offsets
     * 0 or 1 along each tangent where it is dual, 0 along a primal one. A primal tangent gives
     * each node twice, every node as often: the mean over the corners is that of the nodes.
     */
    Corners nodesAround(Point const& position, std::array<QtyCentering, dim> const& centering) const
    {
        Corners corners;
        for (std::size_t corner = 0; corner < cornerCount; ++corner)
        {
            Point node             = projectedOnTheFace(position);
            std::size_t tangentBit = 0; // the bit of corner that holds this tangent's offset
            for (std::size_t direction = 0; direction < dim; ++direction)
            {
                if (direction == normal_)
                    continue;
                bool const offsetHere = (corner >> tangentBit) & 1u;
                ++tangentBit;
                if (offsetHere and centering[direction] == QtyCentering::dual)
                    node[direction] += 1;
            }
            corners[corner] = node;
        }
        return corners;
    }


    FaceNodeGhost const& fittedGhostAt(int const level, Point const& node) const
    {
        auto const found = nodes_.find(keyOf(level, node));
        if (found == nodes_.end())
            throw std::runtime_error("open face: no ghost state at the face node " + describe(node)
                                     + " of level " + std::to_string(level)
                                     + " (a fill before the fit of this level?)");
        return found->second;
    }

    double amplitudeAt(int const level, Point const& node) const
    {
        auto const found = nodes_.find(keyOf(level, node));
        return found == nodes_.end() ? 0. : found->second.a;
    }

    static daughton::Sums populationSums(FaceNodeGhost const& ghost, std::size_t const population)
    {
        if (population >= ghost.populations.size())
            return daughton::Sums{};
        return daughton::toSums(ghost.populations[population]);
    }

    static std::string describe(Point const& node)
    {
        std::string text = "(";
        for (std::size_t direction = 0; direction < dim; ++direction)
            text += (direction > 0 ? ", " : "") + std::to_string(node[direction]);
        return text + ")";
    }


    OpenFaceOptions options_;
    std::size_t normal_;
    std::map<Key, FaceNodeGhost> nodes_;
};

} // namespace PHARE::core

#endif // PHARE_CORE_NUMERICS_BOUNDARY_CONDITION_OPEN_FACE_STATE_HPP
