#ifndef PHARE_CORE_NUMERICS_MASK_LAYER_HPP
#define PHARE_CORE_NUMERICS_MASK_LAYER_HPP


#include "core/data/grid/gridlayoutdefs.hpp"
#include "core/numerics/boundary_condition/face_profile.hpp"
#include "core/utilities/point/point.hpp"

#include "initializer/data_provider.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <string>
#include <vector>


namespace PHARE::core
{
/**
 * @brief A mask layer next to a hybrid inflow face: B = B0 + B1, with B0 the field of the wind
 * (the face's B). After each step, in the layer, the tangential components of B1 are multiplied
 * by F < 1; B0 and the normal component are never touched (Li, Fu & Dorfman 2022, ApJ 924 33,
 * doi 10.3847/1538-4357/ac32c0, after Umeda et al. 2001):
 *
 *     B_t  <-  B0_t + F(d) (B_t - B0_t)       F(d) = 1 - strength (1 - d/L)^2     (d < L)
 *
 *        F │ 1 ───────╮
 *          │            ╲
 *          │              ╲ 1 - strength
 *          └──────────┼────┼──► x
 *               inner edge  face
 *
 * B0 (and the wind n0, V0 of the ion mask) are those of the face: numbers, or functions
 * f(x, y[, z], t) read at the masked point and time (FaceProfile).
 *
 * This B0 is not the external field of ExternalFieldState. With one, the face's B and the masked
 * B are both evolved fields (total minus external): the departure from the wind is the same.
 *
 * d is the distance of a B point to the face, L the thickness (lengths measured from the AMR
 * index 0, like GridLayout::fieldNodeCoordinates, so every level sees the same layer). Li 2022
 * uses strength = r^2 = 0.01 and L = 5 d_i. The wind brings B1 = 0, so the mask leaves the wind
 * alone and eats the waves that go back toward the face.
 *
 * Time: `strength` is per level-0 step. A level advancing by dt applies F^(dt / dt0), so every
 * level is masked at the same rate per unit time (a level-1 step is half a level-0 step).
 *
 * div B: the normal component is not masked. In 1D (or for waves at normal incidence) nothing
 * tangential varies along the face, so div B is unchanged. Otherwise the mask adds
 * (F - 1) ∂_t B1_t to div B, at most `strength` times the tangential gradient per step.
 */
//! the wind of one ion population at a masked face (n0, V0), for the ion mask
template<std::size_t dim>
struct MaskWind
{
    std::string population;
    FaceProfile<dim> density;
    std::array<FaceProfile<dim>, 3> velocity;
};


template<std::size_t dim>
struct MaskLayer
{
    std::size_t direction;              //!< 0, 1, 2: normal of the face
    bool lower;                         //!< the lower face of the direction, else the upper one
    double face;                        //!< position of the face along the direction
    double thickness;                   //!< L, > 0
    double strength;                    //!< 1 - F at the face, in (0, 1]
    std::array<FaceProfile<dim>, 3> B0; //!< field of the wind (the face's B)
    //! wind populations whose ions are masked too; empty: B only
    std::vector<MaskWind<dim>> winds{};

    //! F at a position along the normal: 1 beyond the inner edge, 1 - strength at and beyond
    //! the face
    double factor(double const x) const
    {
        double const d = lower ? x - face : face - x;
        if (d >= thickness)
            return 1.;
        double const r = d <= 0. ? 1. : 1. - d / thickness;
        return 1. - strength * r * r;
    }

    //! true if the layer overlaps the patch @p box (one node of margin on each side)
    template<typename Box, typename MeshSize>
    bool reaches(Box const& box, MeshSize const& dl) const
    {
        auto const lo = (box.lower[direction] - 1) * dl[direction];
        auto const up = (box.upper[direction] + 2) * dl[direction];
        return lower ? lo < face + thickness and up >= face : up > face - thickness and lo <= face;
    }

    MaskLayer static FROM(initializer::PHAREDict const& dict)
    {
        auto const direction = dict["direction"].template to<int>();
        auto const thickness = dict["thickness"].template to<double>();
        auto const strength  = dict["strength"].template to<double>();
        if (direction < 0 or direction > 2)
            throw std::runtime_error("MaskLayer: direction must be 0, 1 or 2, got "
                                     + std::to_string(direction));
        if (!(thickness > 0.))
            throw std::runtime_error("MaskLayer: thickness must be > 0, got "
                                     + std::to_string(thickness));
        if (!(strength > 0. and strength <= 1.))
            throw std::runtime_error("MaskLayer: strength must be in (0, 1], got "
                                     + std::to_string(strength));
        std::vector<MaskWind<dim>> winds;
        if (dict.contains("winds"))
        {
            auto const& all = dict["winds"];
            auto const nbr  = all["count"].template to<std::size_t>();
            for (std::size_t i = 0; i < nbr; ++i)
            {
                auto const& w = all[std::to_string(i)];
                winds.push_back({w["population"].template to<std::string>(),
                                 faceProfile<dim>(w["density"]), faceProfiles<dim>(w, "velocity")});
            }
        }
        return {static_cast<std::size_t>(direction),
                dict["lower"].template to<bool>(),
                dict["face"].template to<double>(),
                thickness,
                strength,
                faceProfiles<dim>(dict, "B0"),
                std::move(winds)};
    }
};


template<std::size_t dim>
struct MaskLayers
{
    std::vector<MaskLayer<dim>> layers{};
    double timeStep = 0.; //!< dt0, the level-0 step; 0: F is applied once per call

    //! the exponent of F for a step of @p dt: dt / dt0 (1 without dt0)
    double steps(double const dt) const { return timeStep > 0. ? dt / timeStep : 1.; }

    bool empty() const { return layers.empty(); }

    //! true if a layer masks the ions too
    bool masksIons() const
    {
        return std::any_of(layers.begin(), layers.end(),
                           [](auto const& layer) { return !layer.winds.empty(); });
    }

    //! reads "mask_layers" in @p algo (the dict of simulation/algo); none if absent
    MaskLayers static FROM(initializer::PHAREDict const& algo)
    {
        MaskLayers out;
        if (!algo.contains("mask_layers"))
            return out;
        auto const& all = algo["mask_layers"];
        auto const nbr  = all["count"].template to<std::size_t>();
        for (std::size_t i = 0; i < nbr; ++i)
            out.layers.push_back(MaskLayer<dim>::FROM(all[std::to_string(i)]));
        if (all.contains("time_step"))
            out.timeStep = all["time_step"].template to<double>();
        return out;
    }

    /** @brief masks the tangential B1 of @p B on the domain nodes of @p layout's patch (ghosts are
     *  refilled by the caller). Layers of two faces multiply at a corner. A patch far from every
     *  layer is left untouched. @p steps: the exponent of F (see steps()); @p time: the time
     *  B0 is read at. */
    template<typename GridLayout, typename VecField>
    void operator()(GridLayout const& layout, VecField& B, double const steps = 1.,
                    double const time = 0.) const
    {
        static_assert(GridLayout::dimension == dim);
        constexpr auto dimension = GridLayout::dimension;
        auto const box           = layout.AMRBox();
        auto const dl            = layout.meshSize();

        for (auto const& layer : layers)
        {
            if (layer.direction >= dimension)
                throw std::runtime_error("MaskLayer: a layer along direction "
                                         + std::to_string(layer.direction) + " in a "
                                         + std::to_string(dimension) + "D simulation");
            if (!layer.reaches(box, dl))
                continue;
            auto const d = layer.direction;

            for (auto const c : {Component::X, Component::Y, Component::Z})
            {
                auto const ic = static_cast<std::size_t>(c);
                if (ic == d)
                    continue; // the normal component is never masked
                auto& Bc       = B(c);
                auto const& b0 = layer.B0[ic];
                auto const xOf = [&](auto const&... ijk) {
                    return layout.fieldNodeCoordinates(
                        Bc, layout.localToAMR(Point{ijk...}.as_signed()));
                };
                if (b0.isUniform())
                {
                    auto const b0c = b0.uniformValue();
                    layout.evalOnBox(Bc, [&](auto const&... ijk) {
                        auto const F = std::pow(layer.factor(xOf(ijk...)[d]), steps);
                        if (F < 1.)
                            Bc(ijk...) = b0c + F * (Bc(ijk...) - b0c);
                    });
                    continue;
                }
                // B0 a function: read it once at the masked nodes, then mask them in the same order
                typename FaceProfile<dim>::points_type points;
                layout.evalOnBox(Bc, [&](auto const&... ijk) {
                    auto const x = xOf(ijk...);
                    if (layer.factor(x[d]) < 1.)
                        for (std::size_t k = 0; k < dim; ++k)
                            points[k].push_back(x[k]);
                });
                if (points[0].empty())
                    continue;
                auto const b0Values = b0.at(points, time);
                std::size_t node    = 0;
                layout.evalOnBox(Bc, [&](auto const&... ijk) {
                    auto const f = layer.factor(xOf(ijk...)[d]);
                    if (!(f < 1.))
                        return;
                    auto const F   = std::pow(f, steps);
                    auto const b0c = b0Values[node++];
                    Bc(ijk...)     = b0c + F * (Bc(ijk...) - b0c);
                });
            }
        }
    }


    /** @brief masks the ions of the wind populations in the layers, on the
     *  domain particles of @p layout's patch. Each particle at a factor F < 1 gets
     *
     *      v <- v - (1 - F) (V - V0)          w <- w (n0 + F (n - n0)) / n
     *
     *  with n = particle density and V = flux / n of its population at the particle (linear
     *  interpolation of the primal moments), n0, V0 the wind of the face: the bulk departure
     *  from the wind is damped by F, the thermal spread is kept. Called before the final push of
     *  a step, which then deposits moments that agree with the masked particles. @p steps: the
     *  exponent of F (see steps()); @p time: the time n0 and V0 are read at. */
    template<typename GridLayout, typename Ions>
    void maskIons(GridLayout const& layout, Ions& ions, double const steps = 1.,
                  double const time = 0.) const
    {
        static_assert(GridLayout::dimension == dim);
        constexpr auto dimension = GridLayout::dimension;
        auto const box           = layout.AMRBox();
        auto const dl            = layout.meshSize();

        // local index of the primal node at the lower corner of an AMR cell
        std::array<int, dimension> nodeShift;
        for (std::size_t k = 0; k < dimension; ++k)
            nodeShift[k] = static_cast<int>(layout.physicalStartIndex(QtyCentering::primal,
                                                                      static_cast<Direction>(k)))
                           - box.lower[k];

        auto atParticle = [&](auto const& f, auto const& particle) {
            double out = 0.;
            for (std::uint32_t corner = 0; corner < (1u << dimension); ++corner)
            {
                std::array<std::uint32_t, dimension> idx;
                double w = 1.;
                for (std::size_t k = 0; k < dimension; ++k)
                {
                    bool const up = (corner >> k) & 1u;
                    idx[k] = static_cast<std::uint32_t>(particle.iCell[k] + nodeShift[k] + up);
                    w *= up ? particle.delta[k] : 1. - particle.delta[k];
                }
                out += w * f(idx);
            }
            return out;
        };

        for (auto const& layer : layers)
        {
            if (layer.winds.empty() or layer.direction >= dimension or !layer.reaches(box, dl))
                continue;
            auto const d = layer.direction;

            for (auto& pop : ions)
            {
                MaskWind<dim> const* wind = nullptr;
                for (auto const& w : layer.winds)
                    if (w.population == pop.name())
                        wind = &w;
                if (!wind)
                    continue;

                auto const& n  = pop.particleDensity();
                auto const& Fx = pop.flux()(Component::X);
                auto const& Fy = pop.flux()(Component::Y);
                auto const& Fz = pop.flux()(Component::Z);

                auto const xOf = [&](auto const& particle, std::size_t const k) {
                    return (particle.iCell[k] + particle.delta[k]) * dl[k];
                };
                // the wind at the masked particles, read once, in the order they are visited
                typename FaceProfile<dim>::points_type points;
                for (auto const& particle : pop.domainParticles())
                    if (layer.factor(xOf(particle, d)) < 1.)
                        for (std::size_t k = 0; k < dim; ++k)
                            points[k].push_back(xOf(particle, k));
                if (points[0].empty())
                    continue;
                auto const n0 = wind->density.at(points, time);
                std::array<std::vector<double>, 3> V0;
                for (std::size_t c = 0; c < 3; ++c)
                    V0[c] = wind->velocity[c].at(points, time);

                std::size_t iMasked = 0;
                for (auto& particle : pop.domainParticles())
                {
                    double const f = layer.factor(xOf(particle, d));
                    if (!(f < 1.))
                        continue;
                    auto const i    = iMasked++;
                    double const F  = std::pow(f, steps);
                    double const np = atParticle(n, particle);
                    if (!(np > 0.))
                        continue;
                    std::array<double, 3> const V{atParticle(Fx, particle) / np,
                                                  atParticle(Fy, particle) / np,
                                                  atParticle(Fz, particle) / np};
                    for (std::size_t c = 0; c < 3; ++c)
                        particle.v[c] -= (1. - F) * (V[c] - V0[c][i]);
                    particle.weight *= (n0[i] + F * (np - n0[i])) / np;
                }
            }
        }
    }
};

} // namespace PHARE::core


#endif /* PHARE_CORE_NUMERICS_MASK_LAYER_HPP */
