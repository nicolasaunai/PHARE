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
#include "mpi/mpi_utils.hpp"
#include "core/data/vecfield/vecfield.hpp"
#include "core/numerics/ion_updater/ion_births.hpp"
#include "core/numerics/ion_updater/ion_updater.hpp"
#include "core/numerics/riemann_solvers/mhd_speeds.hpp"

#include "amr/solvers/ion_push_field.hpp"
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

    std::unordered_map<std::size_t, double> oldTime_;

    core::OhmInfo ohm_info;
    //! registered and allocated only when something is resistive
    IonPushField<HybridModel> ionPushField_{this->name(), ohm_info};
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


    void pushIons_(level_t& level, HybridModel& model, double const dt, core::UpdaterMode mode);

    void moveIons_(level_t& level, HybridModel& model, Messenger& fromCoarser,
                   double const currentTime, double const newTime, core::UpdaterMode mode);

    void createIons_(level_t& level, HybridModel& model, double const currentTime,
                     double const newTime);

    void completeAtPhysicalFaces_(level_t& level, HybridModel& model, double const newTime,
                                  core::UpdaterMode mode);

    void checkDomainIonsAreOwned_(level_t& level, HybridModel& model) const;

    void exchangeLeavingIons_(level_t& level, HybridModel& model, Messenger& fromCoarser,
                              double const newTime);

    // does nothing without a mask layer
    void maskMagneticField_(level_t& level, HybridModel& model, double const dt, double const time)
    {
        if (maskLayers_.empty())
            return;

        PHARE_LOG_SCOPE(1, "SolverPPC::maskMagneticField_");
        auto& B = model.state.electromag.B;
        for (auto& patch : model.resourcesManager->enumerate(level, B))
            maskLayers_(amr::layoutFromPatch<GridLayout>(*patch), B, maskLayers_.steps(dt), time);
    }

    // does nothing without a mask layer that masks the ions
    void maskIons_(level_t& level, HybridModel& model, double const dt, double const time)
    {
        if (not maskLayers_.masksIons())
            return;

        PHARE_LOG_SCOPE(1, "SolverPPC::maskIons_");
        auto& ions = model.state.ions;
        for (auto& patch : model.resourcesManager->enumerate(level, ions))
            maskLayers_.maskIons(amr::layoutFromPatch<GridLayout>(*patch), ions,
                                 maskLayers_.steps(dt), time);
    }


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
        model.levelGhostOwnerships->update(hierarchy, levelNumber);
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

    auto const& boxesOf_(patch_t const& patch) const
    {
        return boxing.at(patch.getPatchLevelNumber())
            .patches.at(amr::to_string(patch.getGlobalId()));
    }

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
            throw std::runtime_error("SolverPPC: the rate of an ion source was refused: "
                                     + mpi::first_error());
    }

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

    if (ionPushField_.isNeeded(hmodel))
    {
        ionPushField_.makeFrictionTerms(hmodel.state.ions);
        hmodel.resourcesManager->registerResources(ionPushField_);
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

    if (ionPushField_.isNeeded(hmodel)) // as registerResources
        hmodel.resourcesManager->allocate(ionPushField_, patch, allocateTime);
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
    maskMagneticField_(level, hybridModel, dt, time);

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

    // on the particles at n, with the predicted moments: the push below then deposits moments that
    // agree with them
    maskIons_(level, model, newTime - currentTime, currentTime);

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
    // once per step, on the final B (Li et al. 2022 mask at the last field substep)
    maskMagneticField_(level, model, newTime - currentTime, newTime);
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


template<typename HybridModel, typename AMR_Types>
void SolverPPC<HybridModel, AMR_Types>::moveIons_(level_t& level, HybridModel& model,
                                                  Messenger& fromCoarser, double const currentTime,
                                                  double const newTime, core::UpdaterMode mode)
{
    auto& ions            = model.state.ions;
    bool const isRealPush = mode == core::UpdaterMode::all;

    pushIons_(level, model, newTime - currentTime, mode);

    // this needs to be done before calling the messenger
    TimeSetter setTime{level, model, newTime};
    setTime(ions);

    // level ghost particles are deposited by one patch each, the border sums then add them up
    fromCoarser.fillIonPopMomentGhosts(ions, level, newTime);
    if (isRealPush)
        createIons_(level, model, currentTime, newTime);
    // after every deposit: on a refined level an open face scales a cut node with its level ghost
    // part
    completeAtPhysicalFaces_(level, model, newTime, mode);
    fromCoarser.fillFluxBorders(ions, level, newTime);
    fromCoarser.fillDensityBorders(ions, level, newTime);

    if (isRealPush)
        exchangeLeavingIons_(level, model, fromCoarser, newTime);

    for ([[maybe_unused]] auto& patch : model.resourcesManager->enumerate(level, ions))
        ionUpdater_.updateIons(ions);
    fromCoarser.fillIonMomentGhosts(ions, level, newTime);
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


// refill the ghost cells beyond the faces, then deposit. After the push of copies the particle
// arrays have not moved, and must not: the Predicted stages (core::ParticleBoundaryStage)
template<typename HybridModel, typename AMR_Types>
void SolverPPC<HybridModel, AMR_Types>::completeAtPhysicalFaces_(level_t& level, HybridModel& model,
                                                                 double const newTime,
                                                                 core::UpdaterMode mode)
{
    PHARE_LOG_SCOPE(1, "SolverPPC::moveIons::particleBC");

    using Stage             = core::ParticleBoundaryStage;
    bool const pushedCopies = mode == core::UpdaterMode::domain_only;
    for (auto const stage : pushedCopies
                                ? std::array{Stage::PredictedRefill, Stage::PredictedMoments}
                                : std::array{Stage::Refill, Stage::Moments})
        model.applyParticleBoundaryConditions(level, stage, newTime);
}


template<typename HybridModel, typename AMR_Types>
void SolverPPC<HybridModel, AMR_Types>::checkDomainIonsAreOwned_(level_t& level,
                                                                 HybridModel& model) const
{
    auto& ions = model.state.ions;
    for (auto& patch : model.resourcesManager->enumerate(level, ions))
        for (auto const& pop : ions)
            for (auto const& particle : pop.domainParticles())
                if (!boxesOf_(*patch).isOwned(particle.iCell))
                    throw std::runtime_error("domain particle outside owned cells");
}


template<typename HybridModel, typename AMR_Types>
void SolverPPC<HybridModel, AMR_Types>::exchangeLeavingIons_(level_t& level, HybridModel& model,
                                                             Messenger& fromCoarser,
                                                             double const newTime)
{
    PHARE_LOG_SCOPE(1, "SolverPPC::moveIons::fillIonGhostParticles");

    auto& rm   = *model.resourcesManager;
    auto& ions = model.state.ions;

    // the filter below is exact only if the updater kept owned domain particles only
    PHARE_DEBUG_DO(checkDomainIonsAreOwned_(level, model);)

    fromCoarser.fillIonGhostParticles(ions, level, newTime);

    // the exchange hands a leaving particle to every patch whose domain contains its
    // cell; on overlapping patches only the owner keeps it
    for (auto& patch : rm.enumerate(level, ions))
        ions.eraseDomainParticlesIn(boxesOf_(*patch).nonOwnedBoxes);
}


template<typename HybridModel, typename AMR_Types>
void SolverPPC<HybridModel, AMR_Types>::pushIons_(level_t& level, HybridModel& model,
                                                  double const dt, core::UpdaterMode mode)
{
    PHARE_LOG_SCOPE(1, "SolverPPC::moveIons");

    auto& rm            = *model.resourcesManager;
    auto& ions          = model.state.ions;
    auto& externalField = model.externalFieldManager.state();

    auto const pushWith = [&](auto const& electricFieldOf, auto const& boxes) {
        // in place: average_ sets B average again before the next push
        core::addExternalField(externalField, electromagAvg_.B);
        ionUpdater_.updatePopulations(ions, electricFieldOf, electromagAvg_.B, boxes, dt, mode);
    };

    try
    {
        if (ionPushField_.isNeeded(model))
        {
            auto const push = mode == core::UpdaterMode::domain_only ? core::FrictionPush::trial
                                                                     : core::FrictionPush::real;
            for (auto& patch :
                 rm.enumerate(level, ions, electromagAvg_, ionPushField_, externalField))
            {
                auto const& boxes = boxesOf_(*patch);
                pushWith(
                    ionPushField_.fieldOfEachPopulation(boxes.layout, model, electromagAvg_, push),
                    boxes);
            }
        }
        else
        {
            auto const ohmField = [&](auto const&) -> VecFieldT const& { return electromagAvg_.E; };
            for (auto& patch : rm.enumerate(level, ions, electromagAvg_, externalField))
                pushWith(ohmField, boxesOf_(*patch));
        }
    }
    catch (core::DictionaryException const& ex)
    {
        PHARE_LOG_ERROR(ex());
    }
    if (mpi::any_errors())
        throw core::DictionaryException{}("ID", "Updater::updatePopulations")("reason",
                                                                              mpi::first_error());
}


} // namespace PHARE::solver




#endif
