#ifndef PHARE_AMR_PHYSICAL_MODELS_ION_TALLY_RESTART_HPP
#define PHARE_AMR_PHYSICAL_MODELS_ION_TALLY_RESTART_HPP


#include "amr/samrai.hpp"

#include "core/data/ions/ion_tally.hpp"

#include <SAMRAI/tbox/Database.h>
#include <SAMRAI/tbox/RestartManager.h>
#include <SAMRAI/tbox/Serializable.h>

#include <functional>
#include <memory>
#include <string>
#include <utility>


namespace PHARE::solver
{
/**
 * @brief Keeps one tally of each population of @p ions (what the planet absorbed, or what the
 * source created) across a restart: it is restored at construction and written with every
 * restart file.
 *
 * Restart files are per rank, as the tallies.
 */
template<typename Ions>
class IonTallyRestart : public SAMRAI::tbox::Serializable
{
public:
    //! gives the tally to keep, of a population
    using TallyOf = std::function<core::IonTally&(typename Ions::value_type&)>;

    //! @param itemName do not change it: existing restart files have their totals under this name
    IonTallyRestart(Ions& ions, TallyOf tallyOf, std::string itemName)
        : ions_{ions}
        , tallyOf_{std::move(tallyOf)}
        , itemName_{std::move(itemName)}
    {
        auto* restartManager = SamraiLifeCycle::getRestartManager();
        restartManager->registerRestartItem(itemName_, this);

        // absent if the planet, or the source, is new in the restarted run
        auto const root = restartManager->getRootDatabase();
        if (restartManager->isFromRestart() and root->isDatabase(itemName_))
            restore_(*root->getDatabase(itemName_));
    }

    ~IonTallyRestart() override
    {
        SamraiLifeCycle::getRestartManager()->unregisterRestartItem(itemName_);
    }

    IonTallyRestart(IonTallyRestart const&)            = delete;
    IonTallyRestart& operator=(IonTallyRestart const&) = delete;


    void putToRestart(std::shared_ptr<SAMRAI::tbox::Database> const& database) const override
    {
        for (auto& pop : ions_)
        {
            auto const& tally = tallyOf_(pop);
            auto const totals = database->putDatabase(pop.name());
            // a double holds this count exactly up to 2^53, a SAMRAI integer up to 2^31 only
            totals->putDouble("particles", static_cast<double>(tally.particles));
            totals->putDouble("mass", tally.mass);
            totals->putDoubleArray("momentum", tally.momentum.data(), tally.momentum.size());
            totals->putDouble("kinetic_energy", tally.kineticEnergy);
        }
    }

private:
    void restore_(SAMRAI::tbox::Database& database)
    {
        for (auto& pop : ions_)
        {
            if (not database.isDatabase(pop.name()))
                continue;
            auto& tally       = tallyOf_(pop);
            auto const totals = database.getDatabase(pop.name());
            tally.particles   = static_cast<std::size_t>(totals->getDouble("particles"));
            tally.mass        = totals->getDouble("mass");
            totals->getDoubleArray("momentum", tally.momentum.data(), tally.momentum.size());
            tally.kineticEnergy = totals->getDouble("kinetic_energy");
        }
    }

    Ions& ions_;
    TallyOf tallyOf_;
    std::string itemName_;
};

} // namespace PHARE::solver


#endif // PHARE_AMR_PHYSICAL_MODELS_ION_TALLY_RESTART_HPP
