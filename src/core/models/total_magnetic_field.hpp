#ifndef PHARE_CORE_MODELS_TOTAL_MAGNETIC_FIELD_HPP
#define PHARE_CORE_MODELS_TOTAL_MAGNETIC_FIELD_HPP

#include "core/data/field/field_traits.hpp"
#include "core/def.hpp"
#include "core/models/external_field_state.hpp"
#include "core/utilities/algorithm.hpp"
#include "core/utilities/scratch.hpp"

#include <cstddef>
#include <optional>

namespace PHARE::core
{
/**
 * @brief B += B0 on the whole ghost box of a patch. Nothing when no external field is declared.
 */
template<typename VecFieldT>
void addExternalField(ExternalFieldState<VecFieldT> const& externalField, VecFieldT& B)
{
    if (externalField.isEnabled())
        operate<PlusEquals>(B, externalField.B0());
}


/**
 * @brief The magnetic field B = B0 + B1 of a patch, B0 the external field and B1 the evolved one.
 *
 * Without an external field B is B1 itself: nothing is copied. With one, the sum taken at the
 * construction is held in a scratch buffer for the lifetime of this object. Both fields must be
 * set on the patch, and stay so as long as B is read.
 */
template<typename VecFieldT>
class TotalMagneticField
{
public:
    TotalMagneticField(ExternalFieldState<VecFieldT> const& externalField, VecFieldT const& B1)
        : B_{B1}
    {
        if (!externalField.isEnabled())
            return;

        pointAtScratch_();
        B_.copyData(B1);
        addExternalField(externalField, B_);
    }

    //! without an external field this is B1 itself: writing to it changes the evolved field
    NO_DISCARD VecFieldT& operator*() { return B_; }
    NO_DISCARD VecFieldT const& operator*() const { return B_; }
    NO_DISCARD VecFieldT const* operator->() const { return &B_; }

private:
    using Field  = VecFieldT::field_type;
    using Value  = VecFieldT::value_type;
    using Buffer = Scratch<Value>;

    // B_ keeps its names and shapes, not its values. TensorField::view_on needs a layout, which
    // the diagnostics do not have where they read B
    void pointAtScratch_()
    {
        std::size_t nbrValues = 0;
        for (auto const& component : B_)
            nbrValues += component.size();

        Value* nextComponent = scratch_.emplace(nbrValues).data();
        for (auto& component : B_)
        {
            component = Field{component.name(), component.physicalQuantity(), nextComponent,
                              component.shape()};
            nextComponent += component.size();
        }
    }

    std::optional<Buffer> scratch_; // empty without an external field
    VecFieldT B_;                   // a view on scratch_, or on the data of B1
};

} // namespace PHARE::core

#endif // PHARE_CORE_MODELS_TOTAL_MAGNETIC_FIELD_HPP
