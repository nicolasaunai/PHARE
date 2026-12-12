#ifndef PHARE_CORE_NUMERICS_BOUNDARY_CONDITION_OPEN_FACE_ALFVEN_HPP
#define PHARE_CORE_NUMERICS_BOUNDARY_CONDITION_OPEN_FACE_ALFVEN_HPP

#include "core/data/grid/gridlayoutdefs.hpp"
#include "core/def.hpp"
#include "core/numerics/boundary_condition/open_face_ghost_state.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <numeric>

/**
 * @file
 * The incoming Alfvén wave of an open face, held at a slow reference (non-reflecting condition).
 *
 * Why: when B crosses an open face nothing else sets the Alfvén wave that enters the box. The
 * reservoir copies U_t and the ghost B_t is a plain mirror, so the tangential field of the last
 * cell random-walks on the reservoir's noise, and an outgoing Alfvén pulse is reflected whole.
 *
 * The rule, at each node of the face, once the ion moments are complete:
 *
 *     s      = sign(Bref_n outwardSign)          outwardSign: +1 upper face, -1 lower face
 *     V*_t   = Uref_t - s (B_t - Bref_t) / sqrt(rho)    holds the incoming Alfvén invariant
 *                                                       u_t + s B_t / sqrt(rho) at its reference
 *     share  = max(0, 1 - M^2) Bref_n^2 / (Bref_n^2 + delta^2 |Bref_t|^2),
 *              M = max(0, outwardSign u_n) / (|Bref_n| / sqrt(rho))
 *     P      = I_t - Bref_t Bref_t^T / (|Bref_t|^2 + delta^2 Bref_n^2)          delta = 0.1
 *     chargeFlux_t += Ne share P (V*_t - u_t)               chargeFlux_n untouched
 *
 * rho is the ion mass density, Ne the ion charge density, u the ion bulk velocity (mass
 * weighted), B the field at the node. Uref and Bref are slow references of u and B
 * (OpenFaceState, relaxed over wave_memory like W): the geometry of the field (s, P, the share)
 * is the slow one, the instantaneous B enters only in B_t - Bref_t.
 *
 * Nothing comes in against a super-Alfvénic outflow, and the share fades where B barely crosses
 * the face: with B nearly along it and noisy, s would flip from node to node and an inflow would
 * get the full correction with a random sign. With an oblique field only the component along
 * n x Bref_t is an Alfvén wave; the in-plane one belongs to the fast/slow pair, and the rule
 * leaves it nearly alone: P keeps only delta^2 Bref_n^2 / (|Bref_t|^2 + delta^2 Bref_n^2) of
 * it. With Bref_t -> 0 both components are Alfvén waves and P -> I_t.
 *
 * Why the centre of mass: the Alfvén relation holds for the mass-weighted bulk velocity u, and
 * moving every species by the same dV moves u by dV and the charge flux by Ne dV.
 * Why the ion charge flux: it is what Ohm's law reads, through Ve = (chargeFlux - J) / Ne
 * (Electrons::computeBulkVelocity); the ion bulk velocity is not read there.
 * Why the face node itself, not the reservoir: the last cell's B_t responds to V_face -
 * V_inside, a quantity of order dx d/dx, so the value at the face node must be exact to that
 * order, which a reservoir fitted on a band of cells cannot give.
 */
namespace PHARE::core
{
//! delta of the rule above: below Bref_t = delta Bref_n both tangential directions are Alfvén
//! waves, and below Bref_n = delta Bref_t the field barely crosses the face
inline constexpr double openFaceAlfvenObliquity = 0.1;


//! the slow references of the incoming Alfvén wave of a face cell (OpenFaceState): the bulk
//! velocity U and B, all three components; the rule reads their tangential part
struct AlfvenReference
{
    std::array<double, 3> U;
    std::array<double, 3> B;

    AlfvenReference& operator+=(AlfvenReference const& other)
    {
        for (std::size_t component = 0; component < 3; ++component)
        {
            U[component] += other.U[component];
            B[component] += other.B[component];
        }
        return *this;
    }

    AlfvenReference& operator*=(double const factor)
    {
        for (std::size_t component = 0; component < 3; ++component)
        {
            U[component] *= factor;
            B[component] *= factor;
        }
        return *this;
    }

    friend AlfvenReference operator+(AlfvenReference lhs, AlfvenReference const& rhs)
    {
        return lhs += rhs;
    }
    friend AlfvenReference operator*(double const factor, AlfvenReference reference)
    {
        return reference *= factor;
    }
};

//! the references moved toward @p target by @p fraction (daughton::relax, componentwise)
inline AlfvenReference relax(AlfvenReference const& last, AlfvenReference const& target,
                             double const fraction)
{
    return daughton::relax(last, target, fraction);
}


//! what the rule reads at one face node: the ion moments and B there
struct FaceNodePlasma
{
    double rho;                       //!< ion mass density
    double Ne;                        //!< ion charge density
    std::array<double, 3> u;          //!< ion bulk velocity, mass weighted
    std::array<double, 3> chargeFlux; //!< ion charge flux, sum over populations of q n V
    std::array<double, 3> B;          //!< B projected on the node
};


namespace open_face_alfven_detail
{
    using Vector3 = std::array<double, 3>;

    inline bool allFinite(Vector3 const& vector)
    {
        return std::ranges::all_of(vector, [](double const value) { return std::isfinite(value); });
    }

    //! every value the rule reads is finite: a node that is not is left as it is
    inline bool isMeasured(FaceNodePlasma const& node, AlfvenReference const& reference)
    {
        return std::isfinite(node.rho) and std::isfinite(node.Ne) and allFinite(node.u)
               and allFinite(node.chargeFlux) and allFinite(node.B) and allFinite(reference.U)
               and allFinite(reference.B);
    }

    //! an Alfvén wave can be held: there is plasma, and a reference field
    inline bool carriesAnAlfvenWave(FaceNodePlasma const& node, AlfvenReference const& reference)
    {
        bool const hasPlasma = node.rho > 0. and node.Ne > 0.;
        bool const hasAField
            = std::inner_product(reference.B.begin(), reference.B.end(), reference.B.begin(), 0.)
              > 0.;
        return isMeasured(node, reference) and hasPlasma and hasAField;
    }

    //! the tangential part of @p vector
    inline Vector3 tangentialPartOf(Vector3 vector, std::size_t const normal)
    {
        vector[normal] = 0.;
        return vector;
    }

    inline double squaredNorm(Vector3 const& vector)
    {
        return std::inner_product(vector.begin(), vector.end(), vector.begin(), 0.);
    }

    //! s = sign(Bref_n outwardSign)
    inline double alfvenSignOf(AlfvenReference const& reference, double const outwardSign,
                               std::size_t const normal)
    {
        return reference.B[normal] * outwardSign > 0. ? 1. : -1.;
    }

    /**
     * @brief The share of the incoming wave the face lets in: max(0, 1 - M^2), times
     * Bref_n^2 / (Bref_n^2 + delta^2 |Bref_t|^2), the fade where the field barely crosses it.
     */
    inline double inflowShareOf(FaceNodePlasma const& node, AlfvenReference const& reference,
                                double const outwardSign, std::size_t const normal)
    {
        double const Bn           = reference.B[normal];
        double const alfvenSpeed  = std::abs(Bn) / std::sqrt(node.rho);
        bool const crossesTheFace = alfvenSpeed > 0.;
        if (!crossesTheFace)
            return 0.;
        double const M     = std::max(0., outwardSign * node.u[normal]) / alfvenSpeed;
        double const delta = openFaceAlfvenObliquity;
        double const crossing
            = Bn * Bn
              / (Bn * Bn + delta * delta * squaredNorm(tangentialPartOf(reference.B, normal)));
        return std::max(0., 1. - M * M) * crossing;
    }

    //! V*_t - u_t, with V*_t = Uref_t - s (B_t - Bref_t) / sqrt(rho); 0 along the normal
    inline Vector3 velocityGapOf(FaceNodePlasma const& node, AlfvenReference const& reference,
                                 double const s, std::size_t const normal)
    {
        Vector3 velocityGap{};
        for (std::size_t component = 0; component < 3; ++component)
            if (component != normal)
            {
                double const Vstar
                    = reference.U[component]
                      - s * (node.B[component] - reference.B[component]) / std::sqrt(node.rho);
                velocityGap[component] = Vstar - node.u[component];
            }
        return velocityGap;
    }

    //! P @p tangential: its part that is an Alfvén wave, for the reference field @p Bref
    inline Vector3 alfvenPartOf(Vector3 tangential, Vector3 const& Bref, std::size_t const normal)
    {
        auto const Bt        = tangentialPartOf(Bref, normal);
        double const Bn      = Bref[normal];
        double const BtDotV  = std::inner_product(Bt.begin(), Bt.end(), tangential.begin(), 0.);
        double const delta   = openFaceAlfvenObliquity;
        double const alongBt = BtDotV / (squaredNorm(Bt) + delta * delta * Bn * Bn);
        for (std::size_t component = 0; component < 3; ++component)
            tangential[component] -= alongBt * Bt[component];
        return tangential;
    }
} // namespace open_face_alfven_detail


/**
 * @brief The ion charge flux of a face node with its incoming Alfvén wave held at @p reference
 * (the rule of this file); untouched where no Alfvén wave can be held (no plasma, no reference
 * field, a value not finite) and along the normal.
 */
inline std::array<double, 3> chargeFluxHoldingTheAlfvenReference(FaceNodePlasma const& node,
                                                                 AlfvenReference const& reference,
                                                                 Side const side,
                                                                 std::size_t const normal)
{
    using namespace open_face_alfven_detail;
    if (!carriesAnAlfvenWave(node, reference))
        return node.chargeFlux;

    double const outwardSign = open_face_detail::outwardSign(side);
    double const s           = alfvenSignOf(reference, outwardSign, normal);
    auto const correction
        = alfvenPartOf(velocityGapOf(node, reference, s, normal), reference.B, normal);
    double const share = inflowShareOf(node, reference, outwardSign, normal);

    auto heldChargeFlux = node.chargeFlux;
    for (std::size_t component = 0; component < 3; ++component)
        if (component != normal)
            heldChargeFlux[component] += node.Ne * share * correction[component];
    return heldChargeFlux;
}

} // namespace PHARE::core

#endif // PHARE_CORE_NUMERICS_BOUNDARY_CONDITION_OPEN_FACE_ALFVEN_HPP
