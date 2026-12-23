#ifndef PHARE_DIAGNOSTIC_DETAIL_TYPES_INFO_HPP
#define PHARE_DIAGNOSTIC_DETAIL_TYPES_INFO_HPP

#include "diagnostic/detail/h5typewriter.hpp"


namespace PHARE::diagnostic::h5
{


template<typename H5Writer>
class InfoDiagnosticWriter : public H5TypeWriter<H5Writer>
{
public:
    using Super = H5TypeWriter<H5Writer>;
    using Super::checkCreateFileFor_;
    using Super::fileData_;
    using Super::h5Writer_;
    using Super::initDataSets_;
    using Super::writeAttributes_;
    using Attributes = Super::Attributes;
    using GridLayout = H5Writer::GridLayout;
    using FloatType  = H5Writer::FloatType;

    InfoDiagnosticWriter(H5Writer& h5Writer)
        : Super{h5Writer}
    {
    }

    void write(DiagnosticProperties&) override;

    void compute(DiagnosticProperties&) override {}

    void createFiles(DiagnosticProperties& diagnostic) override;

    void getDataSetInfo(DiagnosticProperties& diagnostic, std::size_t iLevel,
                        std::string const& patchID, Attributes& patchAttributes) override;

    void initDataSets(DiagnosticProperties& diagnostic,
                      std::unordered_map<std::size_t, std::vector<std::string>> const& patchIDs,
                      Attributes& patchAttributes, std::size_t maxLevel) override;

    void writeAttributes(
        DiagnosticProperties&, Attributes&,
        std::unordered_map<std::size_t, std::vector<std::pair<std::string, Attributes>>>&,
        std::size_t maxLevel) override;

private:
    using PatchAttributes
        = std::unordered_map<std::size_t, std::vector<std::pair<std::string, Attributes>>>;

    void writeParticleCounts_(DiagnosticProperties& diagnostic, Attributes& fileAttributes,
                              PatchAttributes& patchAttributes, std::size_t maxLevel);

    // totals over the domain, without the tree of levels and patches
    void writeIonTalliesFile_(DiagnosticProperties& diagnostic, Attributes& fileAttributes,
                              auto const& tallyOf);

    // one group per population: its tally since the start of the run
    void writeIonTallies_(HighFiveFile& file, auto const& tallyOf);
};


template<typename H5Writer>
void InfoDiagnosticWriter<H5Writer>::createFiles(DiagnosticProperties& diagnostic)
{
    std::string tree{"/"};
    checkCreateFileFor_(diagnostic, fileData_, tree, "particle_count", "absorbed_ions",
                        "created_ions");
}


template<typename H5Writer>
void InfoDiagnosticWriter<H5Writer>::getDataSetInfo(DiagnosticProperties& diagnostic,
                                                    std::size_t iLevel, std::string const& patchID,
                                                    Attributes& patchAttributes)
{
}


template<typename H5Writer>
void InfoDiagnosticWriter<H5Writer>::initDataSets(
    DiagnosticProperties& diagnostic,
    std::unordered_map<std::size_t, std::vector<std::string>> const& patchIDs,
    Attributes& patchAttributes, std::size_t maxLevel)
{
}



template<typename H5Writer>
void InfoDiagnosticWriter<H5Writer>::write(DiagnosticProperties& diagnostic)
{
}


template<typename H5Writer>
void InfoDiagnosticWriter<H5Writer>::writeAttributes(
    DiagnosticProperties& diagnostic, Attributes& fileAttributes,
    std::unordered_map<std::size_t, std::vector<std::pair<std::string, Attributes>>>&
        patchAttributes,
    std::size_t maxLevel)
{
    if (diagnostic.quantity == "/absorbed_ions")
        writeIonTalliesFile_(diagnostic, fileAttributes,
                             [](auto const& pop) { return pop.absorbed(); });
    else if (diagnostic.quantity == "/created_ions")
        writeIonTalliesFile_(diagnostic, fileAttributes,
                             [](auto const& pop) { return pop.created(); });
    else
        writeParticleCounts_(diagnostic, fileAttributes, patchAttributes, maxLevel);
}


template<typename H5Writer>
void InfoDiagnosticWriter<H5Writer>::writeParticleCounts_(DiagnosticProperties& diagnostic,
                                                          Attributes& fileAttributes,
                                                          PatchAttributes& patchAttributes,
                                                          std::size_t maxLevel)
{
    auto& h5Writer = this->h5Writer_;

    std::size_t lvl_idx = -1, p_idx = 0;
    auto gatherParticleCounts
        = [&](GridLayout& gridLayout, std::string patchID, std::size_t iLevel) {
              if (iLevel != lvl_idx)
              {
                  lvl_idx = iLevel;
                  p_idx   = 0;
              }

              auto& patches = patchAttributes[iLevel];
              assert(patches[p_idx].first == patchID);
              patches[p_idx].second["particle_count"]
                  = sum_from(h5Writer.modelView().getIons(),
                             [](auto const& pop) { return pop.domainParticles().size(); });
              ++p_idx;
          };

    Attributes defaultPatchAttributes;

    if (diagnostic.quantity == "/particle_count")
    {
        h5Writer.modelView().visitHierarchy(gatherParticleCounts, h5Writer_.minLevel, maxLevel);
        defaultPatchAttributes["particle_count"] = std::size_t{0};
    }

    writeAttributes_(diagnostic, Super::h5FileForQuantity(diagnostic), fileAttributes,
                     patchAttributes, maxLevel, defaultPatchAttributes);
}


template<typename H5Writer>
void InfoDiagnosticWriter<H5Writer>::writeIonTalliesFile_(DiagnosticProperties& diagnostic,
                                                          Attributes& fileAttributes,
                                                          auto const& tallyOf)
{
    auto& file = Super::h5FileForQuantity(diagnostic);
    writeIonTallies_(file, tallyOf);
    Super::writeFileAttributes_(diagnostic, file, fileAttributes);
}


template<typename H5Writer>
void InfoDiagnosticWriter<H5Writer>::writeIonTallies_(HighFiveFile& file, auto const& tallyOf)
{
    for (auto const& pop : h5Writer_.modelView().getIons())
    {
        core::IonTally const tally = tallyOf(pop);
        std::vector<double> momentum;
        for (double const component : tally.momentum)
            momentum.push_back(mpi::sum(component));

        Attributes totals;
        totals["particles"]      = mpi::sum(static_cast<double>(tally.particles));
        totals["mass"]           = mpi::sum(tally.mass);
        totals["momentum"]       = momentum;
        totals["kinetic_energy"] = mpi::sum(tally.kineticEnergy);
        h5Writer_.writeGlobalAttributeDict(file, totals, h5Writer_.timePath() + "/" + pop.name());
    }
}


} // namespace PHARE::diagnostic::h5

#endif /* PHARE_DIAGNOSTIC_DETAIL_TYPES_INFO_H */
