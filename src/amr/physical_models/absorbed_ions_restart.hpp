#ifndef PHARE_AMR_PHYSICAL_MODELS_ABSORBED_IONS_RESTART_HPP
#define PHARE_AMR_PHYSICAL_MODELS_ABSORBED_IONS_RESTART_HPP


#include "amr/samrai.hpp"

#include <SAMRAI/tbox/Database.h>
#include <SAMRAI/tbox/RestartManager.h>
#include <SAMRAI/tbox/Serializable.h>

#include <memory>
#include <string>


namespace PHARE::solver
{
/**
 * @brief Keeps the absorbed totals of the populations of @p ions across a restart: they are
 * restored at construction and written with every restart file.
 *
 * Restart files are per rank, as the totals.
 */
template<typename Ions>
class AbsorbedIonsRestart : public SAMRAI::tbox::Serializable
{
    static inline std::string const itemName = "PHARE_absorbed_ions";

public:
    explicit AbsorbedIonsRestart(Ions& ions)
        : ions_{ions}
    {
        auto* restartManager = SamraiLifeCycle::getRestartManager();
        restartManager->registerRestartItem(itemName, this);

        // absent if the planet is new in the restarted run
        auto const root = restartManager->getRootDatabase();
        if (restartManager->isFromRestart() and root->isDatabase(itemName))
            restore_(*root->getDatabase(itemName));
    }

    ~AbsorbedIonsRestart() override
    {
        SamraiLifeCycle::getRestartManager()->unregisterRestartItem(itemName);
    }

    AbsorbedIonsRestart(AbsorbedIonsRestart const&)            = delete;
    AbsorbedIonsRestart& operator=(AbsorbedIonsRestart const&) = delete;


    void putToRestart(std::shared_ptr<SAMRAI::tbox::Database> const& database) const override
    {
        for (auto const& pop : ions_)
        {
            auto const& absorbed = pop.absorbed();
            auto const totals    = database->putDatabase(pop.name());
            // a double holds this count exactly up to 2^53, a SAMRAI integer up to 2^31 only
            totals->putDouble("particles", static_cast<double>(absorbed.particles));
            totals->putDouble("mass", absorbed.mass);
            totals->putDoubleArray("momentum", absorbed.momentum.data(), absorbed.momentum.size());
            totals->putDouble("kinetic_energy", absorbed.kineticEnergy);
        }
    }

private:
    void restore_(SAMRAI::tbox::Database& database)
    {
        for (auto& pop : ions_)
        {
            if (not database.isDatabase(pop.name()))
                continue;
            auto& absorbed     = pop.absorbed();
            auto const totals  = database.getDatabase(pop.name());
            absorbed.particles = static_cast<std::size_t>(totals->getDouble("particles"));
            absorbed.mass      = totals->getDouble("mass");
            totals->getDoubleArray("momentum", absorbed.momentum.data(), absorbed.momentum.size());
            absorbed.kineticEnergy = totals->getDouble("kinetic_energy");
        }
    }

    Ions& ions_;
};

} // namespace PHARE::solver


#endif // PHARE_AMR_PHYSICAL_MODELS_ABSORBED_IONS_RESTART_HPP
