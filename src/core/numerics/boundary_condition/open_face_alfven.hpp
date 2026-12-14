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
 * weighted), B the field at the node. Uref and Bref are references of u and B (OpenFaceState):
 * slow ones, relaxed over wave_memory like W, or the plasma of the inside band, for a face that
 * reads its references inside the box. The geometry of the field (s, P, the share) is the one
 * of the reference, the instantaneous B enters only in B_t - Bref_t.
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
 *
 * Known limits, not handled: the references are per level-0 face cell and averaged at the
 * nodes, so a steady field that varies along the face on the scale of a coarse cell is pulled
 * toward its smoothed profile; and the shift scales as 1 / sqrt(rho), with no density floor.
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
    using open_face_detail::allFinite;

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
        bool const hasAField = squaredNorm(reference.B) > 0.;
        return isMeasured(node, reference) and hasPlasma and hasAField;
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
     * A Bref_n^2 of 0 (also a tiny Bref_n whose square underflows) lets nothing in.
     */
    inline double inflowShareOf(FaceNodePlasma const& node, AlfvenReference const& reference,
                                double const outwardSign, std::size_t const normal)
    {
        double const Brefn             = reference.B[normal];
        double const Brefn2            = Brefn * Brefn;
        bool const fieldCrossesTheFace = Brefn2 > 0.;
        if (!fieldCrossesTheFace)
            return 0.;
        double const alfvenSpeed = std::abs(Brefn) / std::sqrt(node.rho);
        double const M           = std::max(0., outwardSign * node.u[normal]) / alfvenSpeed;
        double const delta       = openFaceAlfvenObliquity;
        double const Breft2      = squaredNorm(tangentialPartOf(reference.B, normal));
        double const crossing    = Brefn2 / (Brefn2 + delta * delta * Breft2);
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

    /**
     * @brief P @p tangentialVelocity: its part that is an Alfvén wave, for the reference field
     * @p Bref. A denominator of 0 (a field whose squares underflow) is no field: no correction.
     */
    inline Vector3 alfvenPartOf(Vector3 tangentialVelocity, Vector3 const& Bref,
                                std::size_t const normal)
    {
        auto const Breft         = tangentialPartOf(Bref, normal);
        double const Brefn       = Bref[normal];
        double const delta       = openFaceAlfvenObliquity;
        double const denominator = squaredNorm(Breft) + delta * delta * Brefn * Brefn;
        bool const hasAField     = denominator > 0.;
        if (!hasAField)
            return Vector3{};
        double const BreftDotVelocity
            = std::inner_product(Breft.begin(), Breft.end(), tangentialVelocity.begin(), 0.);
        double const alongBreft = BreftDotVelocity / denominator;
        for (std::size_t component = 0; component < 3; ++component)
            tangentialVelocity[component] -= alongBreft * Breft[component];
        return tangentialVelocity;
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
