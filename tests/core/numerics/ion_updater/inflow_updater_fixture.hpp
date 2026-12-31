#ifndef PHARE_TESTS_CORE_NUMERICS_ION_UPDATER_INFLOW_UPDATER_FIXTURE_HPP
#define PHARE_TESTS_CORE_NUMERICS_ION_UPDATER_INFLOW_UPDATER_FIXTURE_HPP

// Shared 2D setup for the inflow tests that push particles with the real IonUpdater.
//
// A World holds patches, the boundary rules of each patch, and plays one time step as SolverPPC
// does it:
//
//     push of copies (domain_only)   PredictedRefill, PredictedMoments
//     real push (all)                Refill, Moments
//                                    Leavers
//     exchange (stand-in)            a patch ghost particle in a neighbour's cells goes to the
//                                    neighbour's domain; all patch ghosts are then emptied
//
// E = B = 0 unless a test sets them, so particles go in straight lines.
// Root level, dx = dy = 0.1, dt = 0.01 unless a test says otherwise.

#include "phare_core.hpp"
#include "simulator/simulator_def.hpp"

#include "core/data/ions/ion_population/particle_pack.hpp"
#include "core/numerics/boundary_condition/particle_boundary_condition.hpp"
#include "core/numerics/boundary_condition/particle_boundary_condition_inflow.hpp"
#include "core/models/planet.hpp"
#include "core/numerics/ion_updater/ion_updater.hpp"
#include "core/utilities/box/box.hpp"

#include "tests/core/data/tensorfield/test_tensorfield_fixtures.hpp"
#include "tests/core/data/vecfield/test_vecfield_fixtures.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <numbers>
#include <optional>
#include <string>
#include <tuple>
#include <vector>

namespace PHARE::core::inflow_test
{
constexpr double dx = 0.1;

// normal density and its integral
inline double phi(double const z)
{
    return std::exp(-0.5 * z * z) / std::sqrt(2. * std::numbers::pi);
}
inline double Phi(double const z)
{
    return 0.5 * (1. + std::erf(z / std::numbers::sqrt2));
}

/**
 * What a drifting Maxwellian sends through a face, per unit time and unit area.
 * u: the drift along the inward normal. vth: thermal velocity along the normal. vt2: the mean of
 * the squared velocity along the face, summed over the two other axes (vth_t^2 + V_t^2 each).
 *
 *     number    n [ vth phi(z) + u Phi(z) ]                         z = u / vth
 *     momentum  n [ (u^2 + vth^2) Phi(z) + u vth phi(z) ]           (normal momentum, mass 1)
 *     energy    n/2 [ (u^3 + 3 u vth^2) Phi(z) + vth (u^2 + 2 vth^2) phi(z) ] + number * vt2 / 2
 *
 * They are the moments 0, 1, 2 and 3 of the normal velocity over v_n > 0 (the particles that
 * cross). With vth = 0 (a cold beam): n u, n u^2, n u^3 / 2 + n u vt2 / 2.
 */
struct FaceFlux
{
    double n, u, vth, vt2;

    double number() const
    {
        if (vth == 0.)
            return u > 0. ? n * u : 0.;
        double const z = u / vth;
        return n * (vth * phi(z) + u * Phi(z));
    }
    double momentum() const
    {
        if (vth == 0.)
            return u > 0. ? n * u * u : 0.;
        double const z = u / vth;
        return n * ((u * u + vth * vth) * Phi(z) + u * vth * phi(z));
    }
    double energy() const
    {
        double normal = 0.;
        if (vth == 0.)
            normal = u > 0. ? 0.5 * n * u * u * u : 0.;
        else
        {
            double const z = u / vth;
            normal         = 0.5 * n
                     * ((u * u * u + 3. * u * vth * vth) * Phi(z)
                        + vth * (u * u + 2. * vth * vth) * phi(z));
        }
        return normal + 0.5 * number() * vt2;
    }
    double meanVn() const { return momentum() / number(); }
};


template<std::size_t interp>
struct Setup2D
{
    static constexpr std::size_t dim          = 2;
    static constexpr std::size_t interp_order = interp;
    static constexpr PHARE::SimOpts opts{dim, interp_order};

    using PHARETypes    = PHARE::core::PHARE_Types<opts>;
    using Ions          = PHARETypes::Hybrid::Ions_t;
    using Electromag    = PHARETypes::Hybrid::Electromag_t;
    using GridLayout    = PHARETypes::Hybrid::GridLayout_t;
    using ParticleArray = PHARETypes::Hybrid::ParticleArray_t;
    using Grid          = PHARETypes::Hybrid::Grid_t;
    using IonUpdater_t  = IonUpdater<Ions, Electromag, GridLayout>;
    using Boxing_t      = UpdaterSelectionBoxing<IonUpdater_t, GridLayout>;
    using Box_t         = Box<int, dim>;
    using Particle_t    = ParticleArray::value_type;
    using Field_t       = Grid::field_type;
    using Condition_t   = IParticleBoundaryCondition<ParticleArray, Field_t, GridLayout>;
    using Inflow_t      = ParticleBoundaryConditionInflow<ParticleArray, Field_t, GridLayout>;

    static constexpr int ghostWidth = static_cast<int>(GridLayout::options.particle_ghost_width);
};


inline PHARE::initializer::PHAREDict makeDict(std::vector<std::string> const& names)
{
    PHARE::initializer::PHAREDict dict;
    dict["simulation"]["algo"]["ion_updater"]["pusher"]["name"] = std::string{"modified_boris"};
    dict["ions"]["nbrPopulations"]                               = names.size();
    for (std::size_t i = 0; i < names.size(); ++i)
    {
        auto const key                                          = "pop" + std::to_string(i);
        dict["ions"][key]["name"]                               = names[i];
        dict["ions"][key]["mass"]                               = 1.;
        dict["ions"][key]["particle_initializer"]["charge"]     = 1.;
    }
    return dict;
}


/** A face of a 2D box: its location, the axis of its normal, and its side (-1 lower, +1 upper). */
struct Face
{
    BoundaryLocation location;
    std::size_t axis;
    int side;
    char const* name;

    std::size_t along() const { return 1 - axis; } // the axis along the face
    double inward() const { return -side; }        // sign of an inward velocity along the normal
};

inline std::array<Face, 4> constexpr faces2D{{
    {BoundaryLocation::XLower, 0, -1, "x-lower"},
    {BoundaryLocation::XUpper, 0, +1, "x-upper"},
    {BoundaryLocation::YLower, 1, -1, "y-lower"},
    {BoundaryLocation::YUpper, 1, +1, "y-upper"},
}};

/** The @p width cells beyond @p face of @p box, along the face from @p lo to @p hi. */
template<typename Box_t>
Box_t beyond(Box_t const& box, Face const& face, int const width, int const lo, int const hi)
{
    Box_t b = box;
    if (face.side < 0)
    {
        b.lower[face.axis] = box.lower[face.axis] - width;
        b.upper[face.axis] = box.lower[face.axis] - 1;
    }
    else
    {
        b.lower[face.axis] = box.upper[face.axis] + 1;
        b.upper[face.axis] = box.upper[face.axis] + width;
    }
    b.lower[face.along()] = lo;
    b.upper[face.along()] = hi;
    return b;
}

/** The ghost box SAMRAI gives for @p face of @p box: the stock cells, along the face over the
 * patch and @p width cells beyond it (in front of the neighbours). */
template<typename Box_t>
Box_t faceGhostBox(Box_t const& box, Face const& face, int const width)
{
    return beyond(box, face, width, box.lower[face.along()] - width,
                  box.upper[face.along()] + width);
}


/** One patch: layout, fields, populations, and the boxes the solver would build. */
template<std::size_t interp>
struct Patch
{
    using S = Setup2D<interp>;
    static constexpr std::size_t dim = S::dim;
    static constexpr int mapMargin   = 4; // cell map larger than the ghost box

    struct Pop
    {
        Pop(std::string const& name, typename S::GridLayout const& layout,
            typename S::Box_t const& box)
            : density{name + "_particleDensity", HybridQuantity::Scalar::rho,
                      layout.allocSize(HybridQuantity::Scalar::rho), 0.}
            , chargeDensity{name + "_chargeDensity", HybridQuantity::Scalar::rho,
                            layout.allocSize(HybridQuantity::Scalar::rho), 0.}
            , flux{name + "_flux", layout, HybridQuantity::Vector::V}
            , popM{name + "_momentumTensor", layout, HybridQuantity::Tensor::M}
            , domain{grow(box, mapMargin)}
            , patchGhost{grow(box, mapMargin)}
            , levelGhost{grow(box, mapMargin)}
            , levelGhostOld{grow(box, mapMargin)}
            , levelGhostNew{grow(box, mapMargin)}
            , pack{name, &domain, &patchGhost, &levelGhost, &levelGhostOld, &levelGhostNew}
        {
        }
        typename S::Grid density, chargeDensity;
        UsableVecField<dim> flux;
        UsableTensorField<dim> popM;
        typename S::ParticleArray domain, patchGhost, levelGhost, levelGhostOld, levelGhostNew;
        ParticlesPack<typename S::ParticleArray> pack;
    };

    PHARE::initializer::PHAREDict const& dict; // kept alive by the World
    typename S::Box_t const box;
    typename S::GridLayout layout;
    UsableVecField<dim> E, B;
    typename S::Electromag em{"EM"};
    typename S::Grid ionChargeDensity, ionMassDensity;
    UsableVecField<dim> Vi, chargeFlux, chargeFluxE;
    UsableTensorField<dim> M;
    std::vector<std::unique_ptr<Pop>> pops;
    typename S::Ions ions;
    typename S::Boxing_t boxing;
    LevelGhostOwnership<dim> ghostOwnership;

    /** what makeNonLevelGhostBoxFor gives: the patch, plus its particle ghost box cut to each
     * same-level neighbour. Nothing beyond a physical face. */
    static std::vector<typename S::Box_t>
    nonLevelGhostBoxes(typename S::Box_t const& box,
                       std::vector<typename S::Box_t> const& neighbours)
    {
        std::vector<typename S::Box_t> boxes{box};
        for (auto const& other : neighbours)
            if (other != box)
                if (auto const overlap = grow(box, S::ghostWidth) * other)
                    boxes.push_back(*overlap);
        return boxes;
    }

    /** (box, id) pairs: the boxes differ, so the id never decides */
    static auto withSameId(std::vector<typename S::Box_t> const& boxes)
    {
        return generate_from([](auto const& other) { return std::make_pair(other, 0); }, boxes);
    }

    /** where the patch is in the hierarchy, and what is in the plasma */
    struct Surroundings
    {
        bool isRootLevel = true;
        std::optional<Planet<dim>> planet{};
        std::vector<typename S::Box_t> coveredByFinerLevel{};
        std::vector<typename S::Box_t> nonOwnedBoxes{};
        int level = 0; // its mesh size is dx / 2^level

        double meshSize() const { return dx / (1 << level); }
    };

    Patch(PHARE::initializer::PHAREDict const& dict_, typename S::Box_t const& box_,
          std::vector<typename S::Box_t> const& neighbours = {},
          Surroundings const& surroundings                 = {})
        : dict{dict_}
        , box{box_}
        , layout{{surroundings.meshSize(), surroundings.meshSize()},
                 {static_cast<std::uint32_t>(box.shape()[0]),
                  static_cast<std::uint32_t>(box.shape()[1])},
                 {box.lower[0] * surroundings.meshSize(), box.lower[1] * surroundings.meshSize()},
                 box,
                 surroundings.level}
        , E{"EM_E", layout, HybridQuantity::Vector::E}
        , B{"EM_B", layout, HybridQuantity::Vector::B}
        , ionChargeDensity{"chargeDensity", HybridQuantity::Scalar::rho,
                           layout.allocSize(HybridQuantity::Scalar::rho), 0.}
        , ionMassDensity{"massDensity", HybridQuantity::Scalar::rho,
                         layout.allocSize(HybridQuantity::Scalar::rho), 0.}
        , Vi{"bulkVel", layout, HybridQuantity::Vector::V}
        , chargeFlux{"chargeFlux", layout, HybridQuantity::Vector::V}
        , chargeFluxE{"chargeFluxE", layout, HybridQuantity::Vector::J}
        , M{"momentumTensor", layout, HybridQuantity::Tensor::M}
        , ions{dict["ions"]}
        , boxing{layout,
                 nonLevelGhostBoxes(box, neighbours),
                 surroundings.nonOwnedBoxes,
                 surroundings.isRootLevel,
                 PlanetCells<typename S::GridLayout>{surroundings.planet, layout},
                 surroundings.coveredByFinerLevel}
        , ghostOwnership{makeLevelGhostOwnership(box, 0, withSameId(neighbours), S::ghostWidth)}
    {
        E.set_on(em.E);
        B.set_on(em.B);

        auto const& [V, m, cd, md, cf, cfE] = ions.getCompileTimeResourcesViewList();
        Vi.set_on(V);
        chargeFlux.set_on(cf);
        chargeFluxE.set_on(cfE);
        M.set_on(m);
        cd.setBuffer(&ionChargeDensity);
        md.setBuffer(&ionMassDensity);

        auto& popViews = ions.getRunTimeResourcesViewList();
        for (std::size_t i = 0; i < popViews.size(); ++i)
        {
            pops.push_back(std::make_unique<Pop>(popViews[i].name(), layout, box));
            auto& P                                = *pops.back();
            auto const& [F, popm, d, c, particles] = popViews[i].getCompileTimeResourcesViewList();
            d.setBuffer(&P.density);
            c.setBuffer(&P.chargeDensity);
            P.popM.set_on(popm);
            P.flux.set_on(F);
            particles.setBuffer(&P.pack);
        }
    }

    void push(double const dt, UpdaterMode const mode)
    {
        typename S::IonUpdater_t updater{dict["simulation"]["algo"]["ion_updater"]};
        updater.updatePopulations(ions, em, boxing, dt, mode);
    }
};


/** A boundary rule acting on one patch: which condition, for which population, on which box. */
template<std::size_t interp>
struct FaceRule
{
    typename Setup2D<interp>::Condition_t* condition; // not owned
    std::size_t pop;
    BoundaryLocation location;
    typename Setup2D<interp>::Box_t ghostBox;
};


template<std::size_t interp>
struct World
{
    using S       = Setup2D<interp>;
    using Patch_t = Patch<interp>;
    using Stage   = ParticleBoundaryStage;

    PHARE::initializer::PHAREDict dict;
    double dt = 0.01;
    bool copyPush = true; //!< play the push of copies (domain_only) too, as the solver does

    std::vector<std::unique_ptr<Patch_t>> patches;
    std::vector<std::vector<FaceRule<interp>>> rules; //!< per patch

    World(std::vector<std::string> const& popNames, std::vector<typename S::Box_t> const& boxes)
        : dict{makeDict(popNames)}
    {
        for (auto const& box : boxes)
            patches.push_back(std::make_unique<Patch_t>(dict, box, boxes));
        rules.resize(boxes.size());
    }

    void apply(std::size_t const ip, Stage const stage, double const time)
    {
        auto& patch = *patches[ip];
        for (auto const& r : rules[ip])
        {
            auto& P = *patch.pops[r.pop];
            typename S::Condition_t::data_type data{P.domain,   P.patchGhost, P.levelGhost,
                                                    *P.density, P.flux,       patch.ghostOwnership};
            r.condition->apply(stage, data, r.location, r.ghostBox, patch.layout, time);
        }
    }
    void applyAll(Stage const stage, double const time)
    {
        for (std::size_t ip = 0; ip < patches.size(); ++ip)
            apply(ip, stage, time);
    }

    void init(double const time) { applyAll(Stage::Refill, time); }

    /** one step to @p newTime, as SolverPPC does it */
    void step(double const newTime)
    {
        if (copyPush)
        {
            for (auto& p : patches)
                p->push(dt, UpdaterMode::domain_only);
            applyAll(Stage::PredictedRefill, newTime);
            applyAll(Stage::PredictedMoments, newTime);
        }
        else // Refill still needs the stock of the new time: it draws it itself
            applyAll(Stage::PredictedRefill, newTime);

        for (auto& p : patches)
            p->push(dt, UpdaterMode::all);
        applyAll(Stage::Refill, newTime);
        applyAll(Stage::Moments, newTime);
        applyAll(Stage::Leavers, newTime);
        exchange();
    }

    /** stand-in for the particle exchange: a patch ghost particle in a neighbour's cells goes to
     * that neighbour's domain. Then the patch ghosts are emptied. */
    void exchange()
    {
        for (std::size_t k = 0; k < dict["ions"]["nbrPopulations"].template to<std::size_t>();
             ++k)
        {
            for (auto& to : patches)
                for (auto& from : patches)
                    if (from != to)
                        for (auto const& p : from->pops[k]->patchGhost)
                            if (isIn(p.iCell, to->box))
                                to->pops[k]->domain.push_back(p);
            for (auto& p : patches)
                p->pops[k]->patchGhost.clear();
        }
    }

    std::vector<typename S::Particle_t> allDomain(std::size_t const pop = 0) const
    {
        std::vector<typename S::Particle_t> all;
        for (auto const& p : patches)
            for (auto const& part : p->pops[pop]->domain)
                all.push_back(part);
        return all;
    }
};


/** particles sorted by (cell, delta, v, weight), to compare two sets bit for bit */
template<typename Particle>
void sortParticles(std::vector<Particle>& particles)
{
    std::sort(particles.begin(), particles.end(), [](auto const& a, auto const& b) {
        return std::tie(a.iCell, a.delta, a.v, a.weight) < std::tie(b.iCell, b.delta, b.v, b.weight);
    });
}

} // namespace PHARE::core::inflow_test

#endif
