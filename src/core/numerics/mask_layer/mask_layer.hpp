#ifndef PHARE_CORE_NUMERICS_MASK_LAYER_HPP
#define PHARE_CORE_NUMERICS_MASK_LAYER_HPP


#include "core/data/grid/gridlayoutdefs.hpp"
#include "core/utilities/point/point.hpp"

#include "initializer/data_provider.hpp"

#include <array>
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
 * d is the distance of a B point to the face, L the thickness (lengths measured from the AMR
 * index 0, like GridLayout::fieldNodeCoordinates, so every level sees the same layer). Li 2022
 * uses strength = r^2 = 0.01 and L = 5 d_i. The wind brings B1 = 0, so the mask leaves the wind
 * alone and eats the waves that go back toward the face.
 *
 * div B: the normal component is not masked. In 1D (or for waves at normal incidence) nothing
 * tangential varies along the face, so div B is unchanged. Otherwise the mask adds
 * (F - 1) ∂_t B1_t to div B, at most `strength` times the tangential gradient per step.
 */
//! the wind of one ion population at a masked face (n0, V0), for the ion mask
struct MaskWind
{
    std::string population;
    double density;
    std::array<double, 3> velocity;
};


struct MaskLayer
{
    std::size_t direction;    //!< 0, 1, 2: normal of the face
    bool lower;               //!< the lower face of the direction, else the upper one
    double face;              //!< position of the face along the direction
    double thickness;         //!< L, > 0
    double strength;          //!< 1 - F at the face, in (0, 1]
    std::array<double, 3> B0; //!< field of the wind (the face's B)
    //! wind populations whose ions are masked too; empty: B only
    std::vector<MaskWind> winds{};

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

    //! true if [lo, up] along the normal overlaps the layer
    bool reaches(double const lo, double const up) const
    {
        return lower ? lo < face + thickness and up >= face
                     : up > face - thickness and lo <= face;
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
        auto const& b0 = dict["B0"];
        std::vector<MaskWind> winds;
        if (dict.contains("winds"))
        {
            auto const& all = dict["winds"];
            auto const nbr  = all["count"].template to<std::size_t>();
            for (std::size_t i = 0; i < nbr; ++i)
            {
                auto const& w = all[std::to_string(i)];
                auto const& v = w["velocity"];
                winds.push_back({w["population"].template to<std::string>(),
                                 w["density"].template to<double>(),
                                 {v["x"].template to<double>(), v["y"].template to<double>(),
                                  v["z"].template to<double>()}});
            }
        }
        return {static_cast<std::size_t>(direction),
                dict["lower"].template to<bool>(),
                dict["face"].template to<double>(),
                thickness,
                strength,
                {b0["x"].template to<double>(), b0["y"].template to<double>(),
                 b0["z"].template to<double>()},
                std::move(winds)};
    }
};


struct MaskLayers
{
    std::vector<MaskLayer> layers{};

    bool empty() const { return layers.empty(); }

    //! true if a layer masks the ions too
    bool masksIons() const
    {
        for (auto const& layer : layers)
            if (!layer.winds.empty())
                return true;
        return false;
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
            out.layers.push_back(MaskLayer::FROM(all[std::to_string(i)]));
        return out;
    }

    /** @brief masks the tangential B1 of @p B on the domain nodes of @p layout's patch (ghosts are
     *  refilled by the caller). Layers of two faces multiply at a corner. A patch far from every
     *  layer is left untouched. */
    template<typename GridLayout, typename VecField>
    void operator()(GridLayout const& layout, VecField& B) const
    {
        constexpr auto dimension = GridLayout::dimension;
        auto const box           = layout.AMRBox();
        auto const dl            = layout.meshSize();

        for (auto const& layer : layers)
        {
            if (layer.direction >= dimension)
                throw std::runtime_error("MaskLayer: a layer along direction "
                                         + std::to_string(layer.direction) + " in a "
                                         + std::to_string(dimension) + "D simulation");
            auto const d  = layer.direction;
            auto const lo = (box.lower[d] - 1) * dl[d];
            auto const up = (box.upper[d] + 2) * dl[d];
            if (!layer.reaches(lo, up))
                continue;

            for (auto const c : {Component::X, Component::Y, Component::Z})
            {
                auto const ic = static_cast<std::size_t>(c);
                if (ic == d)
                    continue; // the normal component is never masked
                auto& Bc       = B(c);
                auto const b0c = layer.B0[ic];
                layout.evalOnBox(Bc, [&](auto const&... ijk) {
                    auto const x = layout.fieldNodeCoordinates(
                        Bc, layout.localToAMR(Point{ijk...}.as_signed()));
                    auto const F = layer.factor(x[d]);
                    if (F < 1.)
                        Bc(ijk...) = b0c + F * (Bc(ijk...) - b0c);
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
     *  a step, which then deposits moments that agree with the masked particles. */
    template<typename GridLayout, typename Ions>
    void maskIons(GridLayout const& layout, Ions& ions) const
    {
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
            if (layer.winds.empty() or layer.direction >= dimension)
                continue;
            auto const d  = layer.direction;
            auto const lo = (box.lower[d] - 1) * dl[d];
            auto const up = (box.upper[d] + 2) * dl[d];
            if (!layer.reaches(lo, up))
                continue;

            for (auto& pop : ions)
            {
                MaskWind const* wind = nullptr;
                for (auto const& w : layer.winds)
                    if (w.population == pop.name())
                        wind = &w;
                if (!wind)
                    continue;

                auto const& n  = pop.particleDensity();
                auto const& Fx = pop.flux()(Component::X);
                auto const& Fy = pop.flux()(Component::Y);
                auto const& Fz = pop.flux()(Component::Z);

                for (auto& particle : pop.domainParticles())
                {
                    double const x = (particle.iCell[d] + particle.delta[d]) * dl[d];
                    double const F = layer.factor(x);
                    if (!(F < 1.))
                        continue;
                    double const np = atParticle(n, particle);
                    if (!(np > 0.))
                        continue;
                    std::array<double, 3> const V{atParticle(Fx, particle) / np,
                                                  atParticle(Fy, particle) / np,
                                                  atParticle(Fz, particle) / np};
                    for (std::size_t c = 0; c < 3; ++c)
                        particle.v[c] -= (1. - F) * (V[c] - wind->velocity[c]);
                    particle.weight *= (wind->density + F * (np - wind->density)) / np;
                }
            }
        }
    }
};

} // namespace PHARE::core


#endif /* PHARE_CORE_NUMERICS_MASK_LAYER_HPP */
