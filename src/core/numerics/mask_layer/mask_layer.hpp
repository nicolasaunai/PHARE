#ifndef PHARE_CORE_NUMERICS_MASK_LAYER_HPP
#define PHARE_CORE_NUMERICS_MASK_LAYER_HPP


#include "core/data/grid/gridlayoutdefs.hpp"
#include "core/utilities/point/point.hpp"

#include "initializer/data_provider.hpp"

#include <array>
#include <cstddef>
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
struct MaskLayer
{
    std::size_t direction;    //!< 0, 1, 2: normal of the face
    bool lower;               //!< the lower face of the direction, else the upper one
    double face;              //!< position of the face along the direction
    double thickness;         //!< L, > 0
    double strength;          //!< 1 - F at the face, in (0, 1]
    std::array<double, 3> B0; //!< field of the wind (the face's B)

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
        return {static_cast<std::size_t>(direction),
                dict["lower"].template to<bool>(),
                dict["face"].template to<double>(),
                thickness,
                strength,
                {b0["x"].template to<double>(), b0["y"].template to<double>(),
                 b0["z"].template to<double>()}};
    }
};


struct MaskLayers
{
    std::vector<MaskLayer> layers{};

    bool empty() const { return layers.empty(); }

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
};

} // namespace PHARE::core


#endif /* PHARE_CORE_NUMERICS_MASK_LAYER_HPP */
