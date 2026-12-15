#ifndef PHARE_CORE_NUMERICS_BOUNDARY_CONDITION_FACE_PROFILE_HPP
#define PHARE_CORE_NUMERICS_BOUNDARY_CONDITION_FACE_PROFILE_HPP

#include "core/def.hpp"
#include "core/utilities/box/box.hpp"
#include "core/utilities/box/box_spans.hpp"
#include "core/utilities/span.hpp"

#include "initializer/data_provider.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <functional>
#include <ranges>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>
#include <variant>
#include <vector>

namespace PHARE::core
{
/**
 * @brief A quantity a face prescribes beyond it (a density, a component of a velocity or of B):
 * one number, the same everywhere and always, or values that depend on the position along the
 * face and on the time.
 *
 * The values come from a user function f(x[, y[, z]], t) (fromUserFunction), or are computed
 * from other profiles (computedFrom: E = -V x B from V and B). A uniform profile calls no
 * function: a face whose quantities are all numbers behaves, bit for bit, as when it knew
 * numbers only.
 */
template<std::size_t dim>
class FaceProfile
{
public:
    //! the coordinates of a set of points: one vector per direction
    using points_type = std::array<std::vector<double>, dim>;
    //! one value per point, at a time
    using values_at_type     = std::function<std::vector<double>(points_type const&, double)>;
    using user_function_type = initializer::SpaceTimeFunction<dim>;

    FaceProfile() = default; // the number 0

    // explicit: a braced list of numbers is then an array of numbers only, never of profiles
    explicit FaceProfile(double const uniformValue)
        : value_{uniformValue}
    {
    }

    explicit FaceProfile(values_at_type valuesAt)
        : value_{std::move(valuesAt)}
    {
    }

    /** @brief The profile of a user function f(x[, y[, z]], t), as pyphare writes it in the
     *  dict. The function must return one value per point. */
    static FaceProfile fromUserFunction(user_function_type function)
    {
        return FaceProfile{values_at_type{
            [function = std::move(function)](points_type const& points, double const time) {
                auto const values = std::apply(
                    [&](auto const&... coordinates) {
                        return function(make_const_span(coordinates)..., time);
                    },
                    points);
                bool const oneValuePerPoint = values and values->size() == nbrPoints(points);
                if (!oneValuePerPoint)
                    throw std::runtime_error(
                        "FaceProfile: the user function must return one value per point ("
                        + std::to_string(nbrPoints(points)) + " expected).");
                return std::vector<double>(values->begin(), values->end());
            }}};
    }

    NO_DISCARD static std::size_t nbrPoints(points_type const& points) { return points[0].size(); }

    NO_DISCARD bool isUniform() const { return std::holds_alternative<double>(value_); }

    //! the number of a uniform profile (throws std::bad_variant_access for another one)
    NO_DISCARD double uniformValue() const { return std::get<double>(value_); }

    NO_DISCARD std::vector<double> at(points_type const& points, double const time) const
    {
        if (isUniform())
            return std::vector<double>(nbrPoints(points), uniformValue());
        return std::get<values_at_type>(value_)(points, time);
    }

private:
    std::variant<double, values_at_type> value_{0.};
};


//! true when every profile of the range is a number
NO_DISCARD bool areUniform(std::ranges::input_range auto const& profiles)
{
    return std::ranges::all_of(profiles, [](auto const& profile) { return profile.isUniform(); });
}

//! the numbers of uniform profiles
template<std::size_t dim, std::size_t N>
NO_DISCARD std::array<double, N> uniformValues(std::array<FaceProfile<dim>, N> const& profiles)
{
    std::array<double, N> values;
    std::ranges::transform(profiles, values.begin(), &FaceProfile<dim>::uniformValue);
    return values;
}

template<std::size_t dim, std::size_t N>
NO_DISCARD std::array<FaceProfile<dim>, N> uniformProfiles(std::array<double, N> const& values)
{
    std::array<FaceProfile<dim>, N> profiles;
    std::ranges::transform(values, profiles.begin(),
                           [](double const value) { return FaceProfile<dim>{value}; });
    return profiles;
}


/**
 * @brief The profile whose value at a point is @p combine of the values of @p profiles there
 * (in their order, as a std::vector<double>). Uniform when they all are: @p combine is then
 * called once, here.
 */
template<std::size_t dim, typename Combine>
NO_DISCARD FaceProfile<dim> computedFrom(std::vector<FaceProfile<dim>> profiles, Combine combine)
{
    using profile_type = FaceProfile<dim>;

    if (areUniform(profiles))
    {
        std::vector<double> uniformValues(profiles.size());
        std::ranges::transform(profiles, uniformValues.begin(), &profile_type::uniformValue);
        return profile_type{combine(uniformValues)};
    }

    return profile_type{typename profile_type::values_at_type{
        [profiles = std::move(profiles), combine = std::move(combine)](
            typename profile_type::points_type const& points, double const time) {
            std::vector<std::vector<double>> valuesOfEachProfile(profiles.size());
            std::ranges::transform(profiles, valuesOfEachProfile.begin(),
                                   [&](auto const& profile) { return profile.at(points, time); });

            std::vector<double> combined(profile_type::nbrPoints(points));
            std::vector<double> profileValuesAtPoint(profiles.size());
            for (std::size_t iPoint = 0; iPoint < combined.size(); ++iPoint)
            {
                std::ranges::transform(valuesOfEachProfile, profileValuesAtPoint.begin(),
                                       [&](auto const& values) { return values[iPoint]; });
                combined[iPoint] = combine(profileValuesAtPoint);
            }
            return combined;
        }}};
}


/**
 * @brief The coordinates of each index of @p box, as @p coordinatesOf gives them (a cell centre,
 * the node of a field), in the order for_each_point visits the box: values computed at these
 * points are read back in that order.
 *
 * GridLayout::indexesToCoordVectors does the same from a list of index tuples and returns a
 * tuple of vectors; a profile takes an array, and the boxes here are walked by for_each_point.
 */
template<typename Index, std::size_t dim, typename CoordinatesOf>
NO_DISCARD typename FaceProfile<dim>::points_type pointsOf(Box<Index, dim> const& box,
                                                           CoordinatesOf coordinatesOf)
{
    typename FaceProfile<dim>::points_type points;
    for (auto& coordinate : points)
        coordinate.reserve(box.size());
    for_each_point(box, [&](auto const& index) {
        auto const position = coordinatesOf(index);
        for (std::size_t iDir = 0; iDir < dim; ++iDir)
            points[iDir].push_back(position[iDir]);
    });
    return points;
}


/** @brief The profile written at a dict leaf: a number, or a user function of the position and
 *  the time. */
template<std::size_t dim>
NO_DISCARD FaceProfile<dim> faceProfile(initializer::PHAREDict const& leaf)
{
    using user_function_type = typename FaceProfile<dim>::user_function_type;

    if (auto const* number = std::get_if<double>(&leaf.data))
        return FaceProfile<dim>{*number};
    if (auto const* function = std::get_if<user_function_type>(&leaf.data))
        return FaceProfile<dim>::fromUserFunction(*function);
    throw std::runtime_error(
        "FaceProfile: a face quantity must be a number or a function of position and time.");
}

//! the three components "x", "y", "z" of the vector written at @p dict[@p key]
template<std::size_t dim>
NO_DISCARD std::array<FaceProfile<dim>, 3> faceProfiles(initializer::PHAREDict const& dict,
                                                        std::string const& key)
{
    auto const& components = dict[key];
    return {faceProfile<dim>(components["x"]), faceProfile<dim>(components["y"]),
            faceProfile<dim>(components["z"])};
}

} // namespace PHARE::core

#endif // PHARE_CORE_NUMERICS_BOUNDARY_CONDITION_FACE_PROFILE_HPP
