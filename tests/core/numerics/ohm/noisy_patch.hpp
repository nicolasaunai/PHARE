#ifndef PHARE_TESTS_CORE_NUMERICS_OHM_NOISY_PATCH_HPP
#define PHARE_TESTS_CORE_NUMERICS_OHM_NOISY_PATCH_HPP

#include "phare_core.hpp"
#include "simulator/simulator_def.hpp"

#include "core/data/electrons/hall_density.hpp"
#include "core/numerics/ohm/ohm.hpp"
#include "core/numerics/ohm/planet_ohm.hpp"
#include "core/utilities/box/box_spans.hpp"

#include "tests/core/data/vecfield/test_vecfield_fixtures.hpp"

#include <array>
#include <cmath>
#include <cstddef>
#include <optional>
#include <random>

namespace PHARE::core::test
{
inline HallDensity const densityFloor{ElectronDensityFloor{0.05}};
inline HallDensity const hallLimiter{ElectronDensityFloor{0.05}, /*C=*/0.2};


// a patch and what Ohm's law reads, noise without spatial correlation. One node in ten has no ion
template<std::size_t dim, std::size_t interp = 1>
struct NoisyPatch
{
    using GridLayout_t = PHARE_Types<PHARE::SimOpts{dim, interp}>::Hybrid::GridLayout_t;
    using Grid_t       = Grid<NdArrayVector<dim>, HybridQuantity::Scalar>;
    using VecField_t   = UsableVecField<dim>;
    using Vector       = HybridQuantity::Vector;

    static constexpr std::array meshSize{0.25, 0.2, 0.3};

    Box<int, dim> const cells;
    GridLayout_t const layout{layoutOf(cells)};

    Grid_t n{"n", HybridQuantity::Scalar::rho, layout.allocSize(HybridQuantity::Scalar::rho)};
    VecField_t Ji{"Ji", layout, Vector::J};
    VecField_t B{"B", layout, Vector::B};
    VecField_t J{"J", layout, Vector::J};
    VecField_t pressureTerm{"pressureTerm", layout, Vector::E};
    VecField_t G{"G", layout, Vector::V};
    VecField_t E{"E", layout, Vector::E};

    explicit NoisyPatch(Box<int, dim> const& amrCells)
        : cells{amrCells}
    {
        std::mt19937_64 generator{20261231};
        std::uniform_real_distribution<double> noise{-1., 1.};
        for (auto* field : {&Ji, &B, &J, &pressureTerm, &G})
            for (auto& component : *field)
                for (auto& value : component)
                    value = noise(generator);
        for (auto& value : n)
            value = noise(generator) < -0.8 ? 0. : std::exp(3. * noise(generator));
    }

    // cells of the larger patch, ghosts included, with its fields
    NoisyPatch(Box<int, dim> const& amrCells, NoisyPatch const& larger)
        : NoisyPatch{amrCells}
    {
        copy_(larger, larger.n, n);
        copy_(larger, larger.Ji, Ji);
        copy_(larger, larger.B, B);
        copy_(larger, larger.J, J);
        copy_(larger, larger.pressureTerm, pressureTerm);
        copy_(larger, larger.G, G);
    }

    void computeE(OhmInfo const& info, HallDensity const& hallDensity,
                  std::optional<Planet<dim>> const& planet)
    {
        PlanetOhm const planetOhm{planet, layout};
        Ohm<GridLayout_t>{info, layout, hallDensity, planetOhm}(
            n, Ji.super(), pressureTerm.super(), B.super(), J.super(), &G.super(), E.super());
        planetOhm(pressureTerm.super(), J.super(), E.super());
    }

private:
    static GridLayout_t layoutOf(Box<int, dim> const& cells)
    {
        std::array<double, dim> dl;
        std::array<std::uint32_t, dim> nbrCells;
        Point<double, dim> origin;
        for (std::size_t iDir = 0; iDir < dim; ++iDir)
        {
            dl[iDir]       = meshSize[iDir];
            nbrCells[iDir] = cells.shape()[iDir];
            origin[iDir]   = cells.lower[iDir] * meshSize[iDir];
        }
        return {dl, nbrCells, origin, cells};
    }

    void copy_(NoisyPatch const& larger, VecField_t const& from, VecField_t& to) const
    {
        for (std::size_t c = 0; c < 3; ++c)
            copy_(larger, from[c], to[c]);
    }

    void copy_(NoisyPatch const& larger, auto const& from, auto& to) const
    {
        for_each_point(layout.ghostBoxFor(to), [&](auto const& node) {
            to(node) = from(larger.layout.AMRToLocal(layout.localToAMR(node)));
        });
    }
};

} // namespace PHARE::core::test

#endif
