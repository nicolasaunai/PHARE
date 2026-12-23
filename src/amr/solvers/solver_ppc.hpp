#ifndef PHARE_SOLVER_PPC_HPP
#define PHARE_SOLVER_PPC_HPP

#include "phare_mpi.hpp" // IWYU pragma: keep
#include "core/models/quantities/hybrid_quantities.hpp"
#include "core/models/planet.hpp"
#include "core/models/total_magnetic_field.hpp"
#include "core/numerics/ohm/ohm.hpp"
#include "core/numerics/mask_layer/mask_layer.hpp"
#include "core/numerics/ampere/ampere.hpp"
#include "core/numerics/ion_friction/ion_friction.hpp"
#include "core/utilities/algorithm.hpp"
#include "core/utilities/logic.hpp"
#include "mpi/mpi_utils.hpp"
#include "core/data/vecfield/vecfield.hpp"
#include "core/numerics/ion_updater/ion_births.hpp"
#include "core/numerics/ion_updater/ion_updater.hpp"
#include "core/numerics/riemann_solvers/mhd_speeds.hpp"

#include "amr/solvers/solver.hpp"
#include "amr/messengers/hybrid_messenger.hpp"
#include "amr/resources_manager/amr_utils.hpp"
#include "amr/solvers/solver_field_evolvers.hpp"
#include "amr/solvers/solver_hybrid_field_evolvers.hpp"
#include "amr/physical_models/physical_model.hpp"
#include "amr/messengers/hybrid_messenger_info.hpp"

#include <SAMRAI/hier/Patch.h>
#include "SAMRAI/hier/PatchLevel.h"

#include <array>
#include <memory>
#include <optional>
#include <span>
#include <stdexcept>
#include <tuple>
#include <unordered_map>
#include <vector>
#include <cmath>


namespace PHARE::solver
{
// -----------------------------------------------------------------------------

template<typename HybridModel, typename AMR_Types>
class SolverPPC : public ISolver<AMR_Types>
{
private:
    static constexpr auto dimension = HybridModel::dimension;

    using Electromag       = HybridModel::electromag_type;
    using Ions             = HybridModel::ions_type;
    using ParticleArray    = Ions::particle_array_type;
    using VecFieldT        = HybridModel::vecfield_type;
    using FieldT           = HybridModel::field_type;
    using GridLayout       = HybridModel::gridlayout_type;
    using Scalar           = GridLayout::Scalar;
    using ResourcesManager = HybridModel::resources_manager_type;
    using IPhysicalModel_t = IPhysicalModel<AMR_Types>;
    using IMessenger       = amr::IMessenger<IPhysicalModel_t>;
    using HybridMessenger  = amr::HybridMessenger<HybridModel>;

    using FE_t         = FieldEvolverDispatchers<HybridModel>;
    using Faraday_t    = FE_t::Faraday_t;
    using Ampere_t     = FE_t::Ampere_t;
    using Ohm_t        = OhmLevelTransformer<HybridModel>;
    using IonUpdater_t = PHARE::core::IonUpdater<Ions, Electromag, GridLayout>;

    Electromag electromagPred_{"EMPred"};
    Electromag electromagAvg_{"EMAvg"};

    VecFieldT Bold_{this->name() + "_Bold", core::HybridQuantity::Vector::B};
    VecFieldT fluxSumE_{this->name() + "_fluxSumE", core::HybridQuantity::Vector::E};

    // ion push without the resistive part of E (core/numerics/ion_friction),
    // registered and allocated only when something is resistive (pushesWithCorrectedE_)
    Electromag electromagIons_{"EMIons"};
    VecFieldT Javg_{this->name() + "_Javg", core::HybridQuantity::Vector::J};

    // the friction terms W and P of each population on the moment nodes (keepsFrictionTerms_),
    // kept from the trial push and averaged with the predicted ones for the real push
    // (core::FrictionPush)
    struct FrictionTerms
    {
        FieldT W;
        std::vector<VecFieldT> P; // one per population, never resized once registered

        NO_DISCARD bool isUsable() const
        {
            return W.isUsable() and core::all(P, [](auto const& p) { return p.isUsable(); });
        }
        NO_DISCARD bool isSettable() const
        {
            return W.isSettable() and core::all(P, [](auto const& p) { return p.isSettable(); });
        }
        // const too: allocate() is const (as Electromag)
        NO_DISCARD auto getCompileTimeResourcesViewList() { return std::forward_as_tuple(W); }
        NO_DISCARD auto getCompileTimeResourcesViewList() const { return std::forward_as_tuple(W); }
        NO_DISCARD auto& getRunTimeResourcesViewList() { return P; }
        NO_DISCARD auto const& getRunTimeResourcesViewList() const { return P; }
    };
    FrictionTerms frictionTerms_{{this->name() + "_frictionW", core::HybridQuantity::Scalar::rho},
                                 {}};
    std::unordered_map<std::size_t, double> oldTime_;

    core::OhmInfo ohm_info;
    //! mask layers of the hybrid inflow faces (none: B is never masked)
    core::MaskLayers<dimension> maskLayers_;
    IonUpdater_t ionUpdater_;


public:
    using patch_t     = AMR_Types::patch_t;
    using level_t     = AMR_Types::level_t;
    using hierarchy_t = AMR_Types::hierarchy_t;
    using level_ptr   = AMR_Types::level_ptr;


    explicit SolverPPC(PHARE::initializer::PHAREDict const& dict)
        : ISolver<AMR_Types>{"PPC"}
        , ohm_info{core::OhmInfo::FROM(dict["ohm"])}
        , maskLayers_{core::MaskLayers<dimension>::FROM(dict)}
        , ionUpdater_{dict["ion_updater"]}

    {
    }

    ~SolverPPC() override = default;


    std::string modelName() const override { return HybridModel::model_name; }

    void fillMessengerInfo(std::unique_ptr<amr::IMessengerInfo> const& info) const override;


    void registerResources(IPhysicalModel_t& model) override;


    void allocate(IPhysicalModel_t& model, patch_t& patch,
                  double const allocateTime) const override;

    void prepareStep(IPhysicalModel_t& model, level_t& level, double const currentTime) override;

    void accumulateFluxSum(IPhysicalModel_t& model, level_t& level, double const coef) override;

    void resetFluxSum(IPhysicalModel_t& model, level_t& level) override;

    void reflux(IPhysicalModel_t& model, level_t& level, IMessenger& messenger,
                double const time) override;

    double computeStableDt(IPhysicalModel_t& model, level_t& level,
                           CFLNumbers const& cflNumbers) override;

    void advanceLevel(hierarchy_t const& hierarchy, int const levelNumber, IPhysicalModel_t& model,
                      IMessenger& fromCoarserMessenger, double const currentTime,
                      double const newTime) override;


    void onRegrid() override
    {
        boxing.clear();
        ionUpdater_.reset();
    }



    NO_DISCARD auto getCompileTimeResourcesViewList()
    {
        return std::forward_as_tuple(Bold_, fluxSumE_);
    }

    NO_DISCARD auto getCompileTimeResourcesViewList() const
    {
        return std::forward_as_tuple(Bold_, fluxSumE_);
    }


private:
    using Messenger = amr::HybridMessenger<HybridModel>;


    void predictor1_(level_t& level, HybridModel& model, Messenger& fromCoarser,
                     double const currentTime, double const newTime);


    void predictor2_(level_t& level, HybridModel& model, Messenger& fromCoarser,
                     double const currentTime, double const newTime);


    void corrector_(level_t& level, HybridModel& model, Messenger& fromCoarser,
                    double const currentTime, double const newTime);


    void average_(level_t& level, HybridModel& model, Messenger& fromCoarser,
                  double const currentTime, double const newTime);


    // the ions are pushed with E minus its resistive parts, which are no force on them: the
    // electron friction, whose reaction they feel, and the eta_m J of the mantle of a planet
    bool pushesWithCorrectedE_(HybridModel const& model) const
    {
        return ohm_info.isResistive or (model.planet and model.planet->isResistive());
    }
    // the friction terms kept between the pushes: read with two populations or more, in a
    // resistive plasma (the mantle of a planet takes no part in the friction between them)
    bool keepsFrictionTerms_(HybridModel const& model) const
    {
        return ohm_info.isResistive and model.state.ions.size() > 1;
    }

    // on the current patch
    void pushIonsWithSolverE_(Ions& ions, auto const& externalField, auto const& boxing,
                              double const dt, core::UpdaterMode mode)
    {
        // in place: average_ sets B average again before the next push
        core::addExternalField(externalField, electromagAvg_.B);
        ionUpdater_.updatePopulations(ions, electromagAvg_, boxing, dt, mode);
    }

    void moveIonsWithCorrectedE_(level_t& level, HybridModel& model, auto const& levelBoxing,
                                 double const dt, core::UpdaterMode mode);

    void moveIons_(level_t& level, HybridModel& model, Messenger& fromCoarser,
                   double const currentTime, double const newTime, core::UpdaterMode mode);

    void createIons_(level_t& level, HybridModel& model, double const currentTime,
                     double const newTime);


    void make_boxes(hierarchy_t const& hierarchy, level_ptr const& level, HybridModel const& model)
    {
        auto const finerLevel = finerLevelOf_(hierarchy, *level);
        auto& levelBoxing     = boxing[level->getLevelNumber()]
            = LevelBoxing{level, finerLevel, {}, {}};

        auto const neighbors = amr::makeSameLevelNeighbors(hierarchy, level->getLevelNumber());
        // read to count each absorbed and each created ion on one level
        bool const countsIons = model.planet or model.state.ions.hasSource();
        auto const finerBoxes = countsIons and finerLevel
                                    ? amr::coarsenedBoxesOf<dimension>(*finerLevel)
                                    : std::vector<core::Box<int, dimension>>{};

        for (auto const& patch : *level)
        {
            auto const layout   = amr::layoutFromPatch<GridLayout>(*patch);
            auto const ghostBox = grow(layout.AMRBox(), GridLayout::options.particle_ghost_width);
            auto const coveredByFinerLevel = overlapsWith_(ghostBox, finerBoxes);

            if (auto [it, suc] = levelBoxing.patches.try_emplace(
                    amr::to_string(patch->getGlobalId()),
                    Boxing_t{layout, amr::makeNonLevelGhostBoxFor<GridLayout>(*patch, neighbors),
                             amr::makeNonOwnedBoxesFor<GridLayout::dimension>(*patch, neighbors),
                             level->getLevelNumber() == 0,
                             core::PlanetCells<GridLayout>{model.planet, layout},
                             coveredByFinerLevel});
                !suc)
                throw std::runtime_error("boxing map insertion failure");
        }
    }

    auto& setup_level(hierarchy_t const& hierarchy, int const levelNumber, HybridModel const& model)
    {
        auto level = hierarchy.getPatchLevel(levelNumber);
        // the level may have been re-created without a regrid notification, and the finer level
        // may have appeared, changed or vanished
        auto const it            = boxing.find(levelNumber);
        bool const needsCreating
            = it == boxing.end()
              or not it->second.isBuiltFor(level, finerLevelOf_(hierarchy, *level));
        if (needsCreating)
        {
            make_boxes(hierarchy, level, model);
            prepareIonBirths_(boxing[levelNumber], model.state.ions);
        }
        return *level;
    }

    // null on the finest level
    static level_ptr finerLevelOf_(hierarchy_t const& hierarchy, level_t const& level)
    {
        auto const finerLevelNumber = level.getLevelNumber() + 1;
        return hierarchy.levelExists(finerLevelNumber) ? hierarchy.getPatchLevel(finerLevelNumber)
                                                       : nullptr;
    }

    // the parts of `boxes` that lie in `box`
    static auto overlapsWith_(core::Box<int, dimension> const& box,
                              std::vector<core::Box<int, dimension>> const& boxes)
    {
        std::vector<core::Box<int, dimension>> overlaps;
        for (auto const& other : boxes)
            if (auto const overlap = box * other)
                overlaps.push_back(*overlap);
        return overlaps;
    }

    using Boxing_t    = core::UpdaterSelectionBoxing<IonUpdater_t, GridLayout>;
    using IonBirths_t = core::IonBirths<Ions, GridLayout>;
    struct LevelBoxing
    {
        std::weak_ptr<level_t> level;      // identity of the level the boxes were built for
        std::weak_ptr<level_t> finerLevel; // and of the one covering it, null on the finest
        std::unordered_map<std::string /*patchid*/, Boxing_t> patches;
        std::unordered_map<std::string /*patchid*/, IonBirths_t> births; // empty without a source

        bool isBuiltFor(level_ptr const& current, level_ptr const& currentFiner) const
        {
            return refersTo(level, current) and refersTo(finerLevel, currentFiner);
        }

        // unlike lock() == current, tells a level removed since from no level at all
        static bool refersTo(std::weak_ptr<level_t> const& recorded, level_ptr const& current)
        {
            return not recorded.owner_before(current) and not current.owner_before(recorded);
        }
    };
    std::unordered_map<int /*level*/, LevelBoxing> boxing;

    // Python gives the rates: here, once per set of patches, and not at each step
    static void prepareIonBirths_(LevelBoxing& levelBoxing, Ions const& ions)
    {
        if (not ions.hasSource())
            return;

        try
        {
            for (auto const& [patchId, patchBoxing] : levelBoxing.patches)
                levelBoxing.births.try_emplace(patchId, ions, patchBoxing);
        }
        catch (std::exception const& ex)
        {
            PHARE_LOG_ERROR(ex.what());
        }
        // a rate may be refused on one rank only: the others must not go on and wait for it
        if (mpi::any_errors())
            throw std::runtime_error("SolverPPC: the rate of an ion source was refused");
    }


    // the moments of moveIons_ where the particle boundary conditions act, in this order: refill,
    // then deposit. After the push of copies (domain_only) the particle arrays have not moved, and
    // must not: the Predicted stages (see core::ParticleBoundaryStage)
    using Stage                               = core::ParticleBoundaryStage;
    static constexpr std::array afterCopyPush = {Stage::PredictedRefill, Stage::PredictedMoments};
    static constexpr std::array afterRealPush = {Stage::Refill, Stage::Moments};


}; // end solverPPC



// -----------------------------------------------------------------------------



template<typename HybridModel, typename AMR_Types>
void SolverPPC<HybridModel, AMR_Types>::registerResources(IPhysicalModel_t& model)
{
    auto& hmodel = dynamic_cast<HybridModel&>(model);
    hmodel.resourcesManager->registerResources(electromagPred_);
    hmodel.resourcesManager->registerResources(electromagAvg_);

    hmodel.resourcesManager->registerResources(Bold_);
    hmodel.resourcesManager->registerResources(fluxSumE_);

    // registered under the same conditions as they are allocated
    if (pushesWithCorrectedE_(hmodel))
    {
        hmodel.resourcesManager->registerResources(electromagIons_);
        hmodel.resourcesManager->registerResources(Javg_);
    }
    if (keepsFrictionTerms_(hmodel) and frictionTerms_.P.empty())
    {
        frictionTerms_.P.reserve(hmodel.state.ions.size());
        for (auto const& pop : hmodel.state.ions)
            frictionTerms_.P.emplace_back(this->name() + "_frictionP_" + pop.name(),
                                          core::HybridQuantity::Vector::V);
        hmodel.resourcesManager->registerResources(frictionTerms_);
    }
}




template<typename HybridModel, typename AMR_Types>
void SolverPPC<HybridModel, AMR_Types>::allocate(IPhysicalModel_t& model, patch_t& patch,
                                                 double const allocateTime) const
{
    auto& hmodel = dynamic_cast<HybridModel&>(model);
    hmodel.resourcesManager->allocate(electromagPred_, patch, allocateTime);
    hmodel.resourcesManager->allocate(electromagAvg_, patch, allocateTime);

    hmodel.resourcesManager->allocate(Bold_, patch, allocateTime);
    hmodel.resourcesManager->allocate(fluxSumE_, patch, allocateTime);

    // as registerResources
    if (pushesWithCorrectedE_(hmodel))
    {
        hmodel.resourcesManager->allocate(electromagIons_, patch, allocateTime);
        hmodel.resourcesManager->allocate(Javg_, patch, allocateTime);
    }
    if (keepsFrictionTerms_(hmodel))
        hmodel.resourcesManager->allocate(frictionTerms_, patch, allocateTime);
}




template<typename HybridModel, typename AMR_Types>
void SolverPPC<HybridModel, AMR_Types>::fillMessengerInfo(
    std::unique_ptr<amr::IMessengerInfo> const& info) const
{
    auto& hybridInfo = dynamic_cast<amr::HybridMessengerInfo&>(*info);

    auto const& Eavg  = electromagAvg_.E;
    auto const& Bpred = electromagPred_.B;

    hybridInfo.ghostElectric.emplace_back(Eavg.name());
    hybridInfo.initMagnetic.emplace_back(Bpred.name());
    hybridInfo.ghostMagnetic.emplace_back(Bpred.name());
    hybridInfo.refluxElectric  = Eavg.name();
    hybridInfo.fluxSumElectric = fluxSumE_.name();
}


template<typename HybridModel, typename AMR_Types>
void SolverPPC<HybridModel, AMR_Types>::prepareStep(IPhysicalModel_t& model, level_t& level,
                                                    double const currentTime)
{
    oldTime_[level.getLevelNumber()] = currentTime;

    auto& hybridModel = dynamic_cast<HybridModel&>(model);
    auto& B           = hybridModel.state.electromag.B;

    for (auto& patch : level)
    {
        auto dataOnPatch = hybridModel.resourcesManager->setOnPatch(*patch, B, Bold_);

        hybridModel.resourcesManager->setTime(Bold_, *patch, currentTime);

        Bold_.copyData(B);
    }
}


template<typename HybridModel, typename AMR_Types>
void SolverPPC<HybridModel, AMR_Types>::accumulateFluxSum(IPhysicalModel_t& model, level_t& level,
                                                          double const coef)
{
    PHARE_LOG_SCOPE(1, "SolverPPC::accumulateFluxSum");

    auto& hybridModel = dynamic_cast<HybridModel&>(model);
    auto& Eavg        = electromagAvg_.E;
    auto& rm          = *hybridModel.resourcesManager;

    for (auto& patch : rm.enumerate(level, fluxSumE_, Eavg))
        core::operate<core::PlusEqualsProduct>(fluxSumE_, Eavg, coef);
}


template<typename HybridModel, typename AMR_Types>
void SolverPPC<HybridModel, AMR_Types>::resetFluxSum(IPhysicalModel_t& model, level_t& level)
{
    PHARE_LOG_SCOPE(1, "SolverPPC::resetFluxSum");

    auto& hybridModel = dynamic_cast<HybridModel&>(model);

    for (auto& patch : level)
    {
        auto const& layout = amr::layoutFromPatch<GridLayout>(*patch);
        auto _             = hybridModel.resourcesManager->setOnPatch(*patch, fluxSumE_);

        fluxSumE_.zero();
    }
}


template<typename HybridModel, typename AMR_Types>
void SolverPPC<HybridModel, AMR_Types>::reflux(IPhysicalModel_t& model, level_t& level,
                                               IMessenger& messenger, double const time)
{
    auto& hybridModel     = dynamic_cast<HybridModel&>(model);
    auto& hybridMessenger = dynamic_cast<HybridMessenger&>(messenger);
    auto& Eavg            = electromagAvg_.E;
    auto& B               = hybridModel.state.electromag.B;
    auto dt               = time - oldTime_[level.getLevelNumber()];

    Faraday_t{level, hybridModel}(Bold_, Eavg, B, dt);

    // the reflux redoes B from Bold over the whole level: the mask of this step is redone too
    if (!maskLayers_.empty())
    {
        auto& rm = *hybridModel.resourcesManager;
        for (auto& patch : rm.enumerate(level, B))
            maskLayers_(amr::layoutFromPatch<GridLayout>(*patch), B, maskLayers_.steps(dt), time);
    }

    hybridMessenger.fillMagneticGhosts(B, level, time);
}


template<typename HybridModel, typename AMR_Types>
double SolverPPC<HybridModel, AMR_Types>::computeStableDt(IPhysicalModel_t& model, level_t& level,
                                                          CFLNumbers const& cflNumbers)
{
    PHARE_LOG_SCOPE(1, "SolverPPC::computeStableDt");

    throw std::runtime_error("Adaptive time-stepping not ready in hybrid.");

    double const wave = cflNumbers.wave;

    auto& hybridModel = dynamic_cast<HybridModel&>(model);
    auto& n           = hybridModel.state.ions.massDensity();
    auto& B           = hybridModel.state.electromag.B;

    // whistler wave cfl criterion
    double dt = std::numeric_limits<double>::max();

    auto& rm = *hybridModel.resourcesManager;
    for (auto& patch : rm.enumerate(level, n, B))
    {
        auto const& layout = amr::layoutFromPatch<GridLayout>(*patch);

        auto const meshSize = layout.meshSize();

        auto const& Bx = B(core::Component::X);
        auto const& By = B(core::Component::Y);
        auto const& Bz = B(core::Component::Z);

        layout.evalOnBox(n, [&](auto&... args) mutable {
            core::MeshIndex<dimension> const index{args...};

            auto const rho = n(index);
            auto const bx  = GridLayout::template project<Scalar::Bx, Scalar::rho>(Bx, index);
            auto const by  = GridLayout::template project<Scalar::By, Scalar::rho>(By, index);
            auto const bz  = GridLayout::template project<Scalar::Bz, Scalar::rho>(Bz, index);

            auto const BdotB = bx * bx + by * by + bz * bz;

            double invDtWhistler = 0;
            for (std::size_t d = 0; d < dimension; ++d)
                invDtWhistler
                    += core::compute_whistler_(1.0 / meshSize[d], rho, BdotB) / meshSize[d];

            dt = std::min(dt, wave / invDtWhistler);
        });
    }

    return dt;
}



template<typename HybridModel, typename AMR_Types>
void SolverPPC<HybridModel, AMR_Types>::advanceLevel(hierarchy_t const& hierarchy,
                                                     int const levelNumber,
                                                     IPhysicalModel_t& level_model,
                                                     IMessenger& fromCoarserMessenger,
                                                     double const currentTime, double const newTime)
{
    PHARE_LOG_SCOPE(1, "SolverPPC::advanceLevel");

    auto& model       = dynamic_cast<HybridModel&>(level_model);
    auto& fromCoarser = dynamic_cast<HybridMessenger&>(fromCoarserMessenger);
    auto& level       = setup_level(hierarchy, levelNumber, model);

    predictor1_(level, model, fromCoarser, currentTime, newTime);

    average_(level, model, fromCoarser, currentTime, newTime);

    moveIons_(level, model, fromCoarser, currentTime, newTime, core::UpdaterMode::domain_only);

    predictor2_(level, model, fromCoarser, currentTime, newTime);


    average_(level, model, fromCoarser, currentTime, newTime);

    if (maskLayers_.masksIons())
    {
        // the ion mask: on the particles at n, with the predicted moments of
        // the domain_only push; the push below then deposits moments that agree with them
        PHARE_LOG_SCOPE(1, "SolverPPC::advanceLevel.mask_ions");
        auto& rm = *model.resourcesManager;
        for (auto& patch : rm.enumerate(level, model.state.ions))
            maskLayers_.maskIons(amr::layoutFromPatch<GridLayout>(*patch), model.state.ions,
                                 maskLayers_.steps(newTime - currentTime), currentTime);
    }

    moveIons_(level, model, fromCoarser, currentTime, newTime, core::UpdaterMode::all);

    corrector_(level, model, fromCoarser, currentTime, newTime);

    model.updateExternalField(level, newTime);
}




template<typename HybridModel, typename AMR_Types>
void SolverPPC<HybridModel, AMR_Types>::predictor1_(level_t& level, HybridModel& model,
                                                    Messenger& fromCoarser,
                                                    double const currentTime, double const newTime)
{
    PHARE_LOG_SCOPE(1, "SolverPPC::predictor1_");

    TimeSetter setTime{level, model, newTime};

    Faraday_t faraday{level, model};
    {
        PHARE_LOG_SCOPE(1, "SolverPPC::predictor1_.faraday");
        auto const dt = newTime - currentTime;
        faraday(model.state.electromag.B, model.state.electromag.E, electromagPred_.B, dt);
        setTime(electromagPred_.B);
    }
    {
        PHARE_LOG_SCOPE(1, "SolverPPC::predictor1_.faraday::schedules");
        fromCoarser.fillMagneticGhosts(electromagPred_.B, level, newTime);
    }

    Ampere_t ampere{level, model};
    {
        PHARE_LOG_SCOPE(1, "SolverPPC::predictor1_.ampere");
        ampere(electromagPred_.B, model.state.J);
        setTime(model.state.J);
    }


    Ohm_t ohm{ohm_info, level, model};
    {
        PHARE_LOG_SCOPE(1, "SolverPPC::predictor1_.ohm");
        updateElectrons(level, model);
        ohm(electromagPred_.B, electromagPred_.E, model.state.electrons);
        setTime(electromagPred_.E);
    }
}


template<typename HybridModel, typename AMR_Types>
void SolverPPC<HybridModel, AMR_Types>::predictor2_(level_t& level, HybridModel& model,
                                                    Messenger& fromCoarser,
                                                    double const currentTime, double const newTime)
{
    PHARE_LOG_SCOPE(1, "SolverPPC::predictor2_");

    TimeSetter setTime{level, model, newTime};

    Faraday_t faraday{level, model};
    {
        PHARE_LOG_SCOPE(1, "SolverPPC::predictor2_.faraday");
        auto dt = newTime - currentTime;
        faraday(model.state.electromag.B, electromagAvg_.E, electromagPred_.B, dt);
        setTime(electromagPred_.B);
    }
    {
        PHARE_LOG_SCOPE(1, "SolverPPC::predictor2_.faraday::schedules");
        fromCoarser.fillMagneticGhosts(electromagPred_.B, level, newTime);
    }

    Ampere_t ampere{level, model};
    {
        PHARE_LOG_SCOPE(1, "SolverPPC::predictor2_.ampere");
        ampere(electromagPred_.B, model.state.J);
        setTime(model.state.J);
    }

    Ohm_t ohm{ohm_info, level, model};
    {
        PHARE_LOG_SCOPE(1, "SolverPPC::predictor2_.ohm");
        updateElectrons(level, model);
        ohm(electromagPred_.B, electromagPred_.E, model.state.electrons);
        setTime(electromagPred_.E);
    }
}




template<typename HybridModel, typename AMR_Types>
void SolverPPC<HybridModel, AMR_Types>::corrector_(level_t& level, HybridModel& model,
                                                   Messenger& fromCoarser, double const currentTime,
                                                   double const newTime)
{
    PHARE_LOG_SCOPE(1, "SolverPPC::corrector_");

    auto levelNumber = level.getLevelNumber();
    TimeSetter setTime{level, model, newTime};

    auto& electromag = model.state.electromag;
    Faraday_t faraday{level, model};
    {
        PHARE_LOG_SCOPE(1, "SolverPPC::corrector_.faraday");
        auto dt = newTime - currentTime;
        faraday(electromag.B, electromagAvg_.E, electromag.B, dt);
        setTime(model.state.electromag.B);
    }
    if (!maskLayers_.empty())
    {
        // once per step, on the final B (Li et al. 2022 mask at the last field substep)
        PHARE_LOG_SCOPE(1, "SolverPPC::corrector_.mask_layers");
        auto& rm = *model.resourcesManager;
        for (auto& patch : rm.enumerate(level, electromag.B))
            maskLayers_(amr::layoutFromPatch<GridLayout>(*patch), electromag.B,
                        maskLayers_.steps(newTime - currentTime), newTime);
    }
    {
        PHARE_LOG_SCOPE(1, "SolverPPC::corrector_.faraday::schedules");
        fromCoarser.fillMagneticGhosts(model.state.electromag.B, level, newTime);
    }

    Ampere_t ampere{level, model};
    {
        PHARE_LOG_SCOPE(1, "SolverPPC::corrector_.ampere");
        ampere(electromag.B, model.state.J);
        setTime(model.state.J);
    }

    Ohm_t ohm{ohm_info, level, model};
    {
        PHARE_LOG_SCOPE(1, "SolverPPC::corrector_.ohm");

        updateElectrons(level, model);
        ohm(electromag.B, electromag.E, model.state.electrons);
        setTime(model.state.electromag.E);
    }
    {
        PHARE_LOG_SCOPE(1, "SolverPPC::corrector_.ohm::schedules");
        fromCoarser.fillElectricGhosts(model.state.electromag.E, level, newTime);
    }
}



template<typename HybridModel, typename AMR_Types>
void SolverPPC<HybridModel, AMR_Types>::average_(level_t& level, HybridModel& model,
                                                 Messenger& fromCoarser, double const currentTime,
                                                 double const newTime)
{
    {
        PHARE_LOG_SCOPE(1, "SolverPPC::average_");

        TimeSetter setTime{level, model, newTime};
        auto& rm         = *model.resourcesManager;
        auto& electromag = model.state.electromag;
        for (auto& _ : rm.enumerate(level, electromag, electromagPred_, electromagAvg_))
        {
            PHARE::core::average(electromag.B, electromagPred_.B, electromagAvg_.B);
            PHARE::core::average(electromag.E, electromagPred_.E, electromagAvg_.E);
        }

        setTime(electromagAvg_.B);
        setTime(electromagAvg_.E);
    }


    // the following will fill E on all edges of all ghost cells, including those
    // on domain border. For level ghosts, electric field will be obtained from
    // next coarser level E average

    PHARE_LOG_SCOPE(1, "SolverPPC::average::schedules");
    fromCoarser.fillElectricGhosts(electromagAvg_.E, level, (currentTime + newTime) / 2.);
}


void _debug_log_move_ions(auto& level, auto& model)
{
    auto& rm                              = *model.resourcesManager;
    std::size_t nbrLevelGhostOldParticles = 0;
    std::size_t nbrLevelGhostParticles    = 0;

    for (auto& patch : rm.enumerate(level, model.state.ions))
    {
        for (auto& pop : model.state.ions)
        {
            nbrLevelGhostOldParticles += pop.levelGhostParticlesOld().size();
            nbrLevelGhostParticles += pop.levelGhostParticles().size();

            if (nbrLevelGhostOldParticles < nbrLevelGhostParticles
                and nbrLevelGhostOldParticles > 0)
                throw std::runtime_error("Error - there are less old level ghost particles ("
                                         + std::to_string(nbrLevelGhostOldParticles)
                                         + ") than pushable ("
                                         + std::to_string(nbrLevelGhostParticles) + ")");
        }
    }
}


template<typename HybridModel, typename AMR_Types>
void SolverPPC<HybridModel, AMR_Types>::moveIons_(level_t& level, HybridModel& model,
                                                  Messenger& fromCoarser, double const currentTime,
                                                  double const newTime, core::UpdaterMode mode)
{
    PHARE_DEBUG_DO(_debug_log_move_ions(level, model);)

    TimeSetter setTime{level, model, newTime};
    auto& rm                = *model.resourcesManager;
    auto const& levelBoxing = boxing[level.getLevelNumber()].patches;

    auto& ions          = model.state.ions;
    auto& externalField = model.externalFieldManager.state();
    try
    {
        PHARE_LOG_SCOPE(1, "SolverPPC::moveIons");
        auto dt = newTime - currentTime;
        if (pushesWithCorrectedE_(model))
        {
            moveIonsWithCorrectedE_(level, model, levelBoxing, dt, mode);
        }
        else
        {
            for (auto& patch : rm.enumerate(level, ions, electromagAvg_, externalField))
                pushIonsWithSolverE_(ions, externalField,
                                     levelBoxing.at(amr::to_string(patch->getGlobalId())), dt,
                                     mode);
        }
    }
    catch (core::DictionaryException const& ex)
    {
        PHARE_LOG_ERROR(ex());
    }
    if (mpi::any_errors())
        throw core::DictionaryException{}("ID", "Updater::updatePopulations");

    // this needs to be done before calling the messenger
    setTime(ions);

    // level ghost particles are deposited by one patch each, the border sums then add them up
    {
        PHARE_LOG_SCOPE(1, "SolverPPC::moveIons::fillIonPopMomentGhosts");
        fromCoarser.fillIonPopMomentGhosts(ions, level, newTime);
    }

    if (mode != core::UpdaterMode::domain_only)
        createIons_(level, model, currentTime, newTime);

    // particle boundary conditions, after every deposit (an outflow face scales a cut node with
    // its level ghost part, refined levels) and before the border sums: only the faces that act
    // at each moment do something
    std::span<Stage const> const stages = mode == core::UpdaterMode::domain_only
                                              ? std::span<Stage const>{afterCopyPush}
                                              : std::span<Stage const>{afterRealPush};
    for (auto const stage : stages)
    {
        PHARE_LOG_SCOPE(1, "SolverPPC::moveIons::particleBC");
        fromCoarser.applyParticleBoundaryConditions(ions, level, newTime, stage);
    }
    {
        PHARE_LOG_SCOPE(1, "SolverPPC::moveIons::fillFluxBorders");
        fromCoarser.fillFluxBorders(ions, level, newTime);
    }
    {
        PHARE_LOG_SCOPE(1, "SolverPPC::moveIons::fillDensityBorders");
        fromCoarser.fillDensityBorders(ions, level, newTime);
    }

    if (mode != core::UpdaterMode::domain_only)
    {
        PHARE_LOG_SCOPE(1, "SolverPPC::moveIons::fillIonGhostParticles");

        // the filter below is exact only if the updater kept owned domain particles only
        PHARE_DEBUG_DO({
            for (auto& patch : rm.enumerate(level, ions))
            {
                auto const& boxes = levelBoxing.at(amr::to_string(patch->getGlobalId()));
                for (auto const& pop : ions)
                    for (auto const& particle : pop.domainParticles())
                        if (!boxes.isOwned(particle.iCell))
                            throw std::runtime_error("domain particle outside owned cells");
            }
        })

        {
            // must come before fillIonGhostParticles, which empties patchGhostParticles
            PHARE_LOG_SCOPE(1, "SolverPPC::moveIons::particleBC::Leavers");
            fromCoarser.applyParticleBoundaryConditions(ions, level, newTime, Stage::Leavers);
        }

        fromCoarser.fillIonGhostParticles(ions, level, newTime);

        // the exchange hands a leaving particle to every patch whose domain contains its
        // cell; on overlapping patches only the owner keeps it
        for (auto& patch : rm.enumerate(level, ions))
            ions.eraseDomainParticlesIn(
                levelBoxing.at(amr::to_string(patch->getGlobalId())).nonOwnedBoxes);
    }

    for ([[maybe_unused]] auto& patch : rm.enumerate(level, ions))
        ionUpdater_.updateIons(ions);

    {
        PHARE_LOG_SCOPE(1, "SolverPPC::moveIons::fillIonMomentGhosts");
        fromCoarser.fillIonMomentGhosts(ions, level, newTime);
    }
    // no need to update time, since it has been done before
}


/* After the real push only. The trial push has none: its moments are those of the ions that the
 * real push moves. Before the particle boundary conditions and the border sums, which complete the
 * moments that the births are deposited in.
 */
template<typename HybridModel, typename AMR_Types>
void SolverPPC<HybridModel, AMR_Types>::createIons_(level_t& level, HybridModel& model,
                                                    double const currentTime, double const newTime)
{
    auto& ions = model.state.ions;
    if (not ions.hasSource())
        return;

    PHARE_LOG_SCOPE(1, "SolverPPC::createIons");

    auto const& births = boxing[level.getLevelNumber()].births;
    for (auto& patch : model.resourcesManager->enumerate(level, ions))
        births.at(amr::to_string(patch->getGlobalId())).create(ions, currentTime, newTime);
}


/* With a resistive Ohm's law, E holds eta J, the friction of the ions on the electrons. Each
 * population is pushed with E plus the reaction of that friction on it (IonFriction): E - eta J
 * for a single population. J is curl of B average, as the eta J held by E average: of the evolved
 * field alone, the external field B0 is added to the B that pushes the ions after that curl.
 * With two populations or more the correction also depends on the moments. The trial push
 * (domain_only) reads the time-n moments and keeps its terms; the real push restarts from the
 * time-n particles, so it uses the average of these and of the terms of the predicted moments,
 * centered as E average is (core::FrictionPush).
 * The eta_m J of the mantle of a planet (PlanetOhm) is no friction of the ions: every population is
 * pushed with E - eta_m J there.
 */
template<typename HybridModel, typename AMR_Types>
void SolverPPC<HybridModel, AMR_Types>::moveIonsWithCorrectedE_(level_t& level, HybridModel& model,
                                                                auto const& levelBoxing,
                                                                double const dt,
                                                                core::UpdaterMode mode)
{
    PHARE_LOG_SCOPE(1, "SolverPPC::moveIonsWithCorrectedE_");

    auto& rm            = *model.resourcesManager;
    auto& ions          = model.state.ions;
    auto& externalField = model.externalFieldManager.state();

    // per patch: J = curl of B average on the ghost box shrunk by one (B average ghosts are
    // filled), the push fields take B average, plus the external field. eta is read where Ohm's law
    // reads it: with the damping layers (OhmInfo::etaNuAt), else the ions in a layer would feel
    // (eta(x) - eta) J. Not in the planet, where Ohm's law is not used
    auto const prepare = [&](auto const& layout, auto const& planetOhm) {
        core::Ampere<GridLayout, core::AmpereBox{core::AmpereMode::ShrinkedGhost, 1}>{layout}(
            electromagAvg_.B, Javg_);
        electromagIons_.B.copyData(electromagAvg_.B);
        core::addExternalField(externalField, electromagIons_.B);
        auto const etaAt = [&info = ohm_info, layout, planetOhm](auto const& Ec,
                                                                 auto const&... ijk) {
            if (planetOhm.isInPlanet(Ec, ijk...))
                return 0.;
            if (!info.hasLayers())
                return info.eta;
            return info
                .etaNuAt(layout.fieldNodeCoordinates(
                    Ec, layout.localToAMR(core::Point{ijk...}.as_signed())))
                .first;
        };
        return core::IonFriction<GridLayout, decltype(etaAt)>{layout, etaAt};
    };

    // the ions next to the planet feel some E points of its mantle
    auto const removeMantleEtaJ = [&](auto const& layout, auto const& planetOhm) {
        if (not planetOhm.actsOnPatch())
            return;
        auto const mantleEtaAt = [&](auto const& Ec, auto const&... ijk) {
            return planetOhm.isInPlanet(Ec, ijk...) ? planetOhm.resistivityAt(Ec, ijk...) : 0.;
        };
        core::IonFriction<GridLayout, decltype(mantleEtaAt)>{layout, mantleEtaAt}.minusEtaJ(
            Javg_, electromagIons_.E, electromagIons_.E);
    };

    // most patches, with a resistive planet in a plasma that is not
    auto const hasNothingToCorrect = [&](auto const& planetOhm) {
        return not ohm_info.isResistive and not planetOhm.actsOnPatch();
    };

    if (not keepsFrictionTerms_(model)) // E - eta J: no moment read
    {
        for (auto& patch :
             rm.enumerate(level, ions, electromagAvg_, electromagIons_, Javg_, externalField))
        {
            auto const& boxing = levelBoxing.at(amr::to_string(patch->getGlobalId()));
            core::PlanetOhm const planetOhm{model.planet, boxing.layout};
            if (hasNothingToCorrect(planetOhm))
            {
                pushIonsWithSolverE_(ions, externalField, boxing, dt, mode);
                continue;
            }
            prepare(boxing.layout, planetOhm).minusEtaJ(Javg_, electromagAvg_.E, electromagIons_.E);
            removeMantleEtaJ(boxing.layout, planetOhm);
            ionUpdater_.updatePopulations(ions, electromagIons_, boxing, dt, mode);
        }
        return;
    }

    auto const push = mode == core::UpdaterMode::domain_only ? core::FrictionPush::trial
                                                             : core::FrictionPush::real;
    auto& W         = frictionTerms_.W;
    auto& P         = frictionTerms_.P;
    for (auto& patch : rm.enumerate(level, ions, electromagAvg_, electromagIons_, Javg_,
                                    frictionTerms_, externalField))
    {
        auto const& boxing = levelBoxing.at(amr::to_string(patch->getGlobalId()));
        core::PlanetOhm const planetOhm{model.planet, boxing.layout};
        auto const friction = prepare(boxing.layout, planetOhm);

        // the terms read the moments: all are set before the updater resets them
        friction.weight(ions, W, push);
        auto Ps = std::begin(P);
        for (auto const& pop : ions)
            friction.populationTerm(pop, ions, *Ps++, push);

        ionUpdater_.updatePopulations(
            ions,
            [&](auto const& pop) -> Electromag const& {
                // P is ordered as the populations, held in a vector
                auto const& Pk = P[static_cast<std::size_t>(&pop - &*std::begin(ions))];
                friction.field(pop.charge(), W, Pk, Javg_, electromagAvg_.E, electromagIons_.E);
                removeMantleEtaJ(boxing.layout, planetOhm);
                return electromagIons_;
            },
            boxing, dt, mode);
    }
}



} // namespace PHARE::solver




#endif
