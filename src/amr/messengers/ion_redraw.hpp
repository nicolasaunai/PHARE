#ifndef PHARE_ION_REDRAW_HPP
#define PHARE_ION_REDRAW_HPP

// Replaces the fine ions found in one coarse cell by fewer, heavier ones, all of them taken among
// the fine ions with their position and velocity. Used by ion_synchronizer.hpp.

#include <span>
#include <array>
#include <cmath>
#include <tuple>
#include <limits>
#include <utility>
#include <vector>
#include <cstdint>
#include <cstddef>
#include <algorithm>

namespace PHARE::amr
{
// small generator, cheap to seed for each cell
struct SplitMix64
{
    using result_type = std::uint64_t;
    std::uint64_t state;

    static constexpr result_type min() { return 0; }
    static constexpr result_type max() { return ~result_type{0}; }
    result_type operator()()
    {
        std::uint64_t z = (state += 0x9e3779b97f4a7c15ULL);
        z               = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
        z               = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
        return z ^ (z >> 31);
    }
    double uniform() { return ((*this)() >> 11) * 0x1p-53; } // in [0, 1)
};


// draw : exact mass. Everything else is right on average
// shape: exact mass, energy, and density and flux deposited on the coarse nodes with the order 1
//        shape. Everything else is right on average
//
// Both first order the ions along a Hilbert curve in velocity space, so that neighbors in the list
// are close in velocity. The result does not depend on the order of the ions in memory.
// `Particles` is any array of particles expressed on the fine mesh.
template<std::size_t dim>
class IonRedraw
{
    static constexpr std::size_t nodes = std::size_t{1} << dim;
    static constexpr std::size_t K     = 4 * nodes + 1; // sums kept by `shape`

public:
    // forgets the ions of the previous cell, keeps the memory
    void clear() { index_.clear(); }

    std::size_t size() const { return index_.size(); }

    void add(std::size_t const index) { index_.push_back(static_cast<std::uint32_t>(index)); }

    // Systematic draw: with the ions side by side along the curve, each as long as its weight,
    // take those under the teeth of a comb of regular step placed at random. An ion is taken with a
    // probability proportional to its weight, two neighbors rarely both are, and all the ions kept
    // have the same weight. Calls keep(index, weight), the weight still being that of a fine ion
    void draw(auto const& ions, std::size_t const rounds, std::uint64_t const seed, auto&& keep)
    {
        std::size_t const n = size();
        if (n == 0)
            return;
        sort_(ions);
        double total = 0;
        for (auto const s :
             sorted_) // in this order, for the last digits not to depend on the ranks
            total += w_[static_cast<std::uint32_t>(s)];
        std::size_t const wanted = (n + (std::size_t{1} << rounds) - 1) >> rounds;
        double const step        = total / static_cast<double>(wanted);
        double const offset      = SplitMix64{seed}.uniform();

        double reached      = 0;
        double tooth        = offset * step;
        std::size_t teeth   = 0;
        std::size_t heavist = 0; // the last ion with a weight
        for (std::size_t s = 0; s < n and teeth < wanted; ++s)
        {
            auto const i = static_cast<std::uint32_t>(sorted_[s]);
            reached += w_[i];
            heavist = i;
            if (tooth < reached)
            {
                std::size_t const before = teeth;
                do
                    tooth = (static_cast<double>(++teeth) + offset) * step;
                while (teeth < wanted and tooth < reached);
                keep(index_[i], static_cast<double>(teeth - before) * step);
            }
        }
        if (teeth < wanted) // rounding of the last sum
            keep(index_[heavist], static_cast<double>(wanted - teeth) * step);
    }

    // Changes weights only. In groups of ions close in velocity, move the weights along a vector
    // that changes none of the K sums, by +up or -down with probabilities down/(up+down) and
    // up/(up+down), until one of them is zero.
    // The sums of any ion are a combination d of those of K others, the basis: the vector is
    // (d on the basis, -1 on the ion). When an ion of the basis is the one that goes, the new one
    // takes its place, and the inverse of the basis is updated rather than computed again
    void shape(auto const& ions, std::size_t const rounds, std::uint64_t const seed, auto&& keep)
    {
        std::size_t const total = size();
        if (total <= K)
        {
            for (auto const i : index_)
                keep(i, ions[i].weight);
            return;
        }
        sort_(ions);
        SplitMix64 rng{seed};
        std::size_t const usual = K << rounds;
        for (std::size_t first = 0; first < total;)
        {
            // the last group takes what is left, a cell keeps K ions at least
            std::size_t const n      = total - first < 2 * usual ? total - first : usual;
            std::size_t const wanted = std::max(K, (n + (std::size_t{1} << rounds) / 2) >> rounds);
            reduce_(ions, std::span{sorted_}.subspan(first, n), wanted, rng, keep);
            first += n;
        }
    }

private:
    // ----------------------------------------------------------------- order in velocity space

    static constexpr int velocityBits = 5; // per component, more makes the draw no quieter
    static constexpr int positionBits = 9 / dim;
    static constexpr int digit        = 8;
    static constexpr int keyBits      = 3 * digit;
    static_assert(3 * velocityBits + dim * positionBits <= keyBits);

    // Rank along the Hilbert curve, after J. Skilling (2004). Has no branch: vectorized
    static std::uint32_t alongCurve_(std::uint32_t x, std::uint32_t y, std::uint32_t z)
    {
        auto const bit = [](std::uint32_t v, int b) { return -((v >> b) & 1u); }; // all ones or 0
        auto exchange  = [&](std::uint32_t& v, int b, std::uint32_t low) {
            std::uint32_t const m = bit(v, b), t = (x ^ v) & low & ~m;
            x ^= (low & m) | t;
            v ^= t;
        };
#pragma GCC unroll 8
        for (int b = velocityBits - 1; b > 0; --b)
        {
            std::uint32_t const low = (1u << b) - 1;
            x ^= low & bit(x, b);
            exchange(y, b, low);
            exchange(z, b, low);
        }
        y ^= x;
        z ^= y;
        std::uint32_t t = 0;
#pragma GCC unroll 8
        for (int b = velocityBits - 1; b > 0; --b)
            t ^= ((1u << b) - 1) & bit(z, b);
        auto const spread = [](std::uint32_t v) { // two zeros between the bits
            v = (v | v << 8) & 0x300f00f;
            v = (v | v << 4) & 0x30c30c3;
            return (v | v << 2) & 0x9249249;
        };
        return spread(x ^ t) << 2 | spread(y ^ t) << 1 | spread(z ^ t);
    }

    static std::pair<float, float> range_(std::vector<float> const& values, std::size_t const n)
    {
        constexpr std::size_t lanes = 16; // written so that it is vectorized
        std::array<float, lanes> lo, hi;
        lo.fill(std::numeric_limits<float>::max());
        hi.fill(std::numeric_limits<float>::lowest());
        auto const* const v = values.data();
        std::size_t i       = 0;
        for (; i + lanes <= n; i += lanes)
            for (std::size_t l = 0; l < lanes; ++l)
            {
                lo[l] = v[i + l] < lo[l] ? v[i + l] : lo[l];
                hi[l] = v[i + l] > hi[l] ? v[i + l] : hi[l];
            }
        for (; i < n; ++i)
        {
            lo[0] = std::min(lo[0], v[i]);
            hi[0] = std::max(hi[0], v[i]);
        }
        return {*std::min_element(lo.begin(), lo.end()), *std::max_element(hi.begin(), hi.end())};
    }

    // fills sorted_ with (key, place in index_), along the curve
    void sort_(auto const& ions)
    {
        std::size_t const n = size();
        if (w_.size() < n)
        {
            for (auto& v : v_)
                v.resize(n);
            w_.resize(n);
            place_.resize(n);
            key_.resize(n);
            buffer_.resize(n);
        }
        sorted_.resize(n);
        constexpr std::size_t ahead = 8;
        for (std::size_t i = 0; i < n; ++i)
        {
            if (i + ahead < n)
                __builtin_prefetch(&ions[index_[i + ahead]]);
            auto const& p = ions[index_[i]];
            for (std::size_t c = 0; c < 3; ++c)
                v_[c][i] = static_cast<float>(p.v[c]);
            w_[i]               = p.weight;
            std::uint32_t place = 0; // in the coarse cell, separates ions of equal velocity
            for (std::size_t d = 0; d < dim; ++d)
                place = place << positionBits
                        | static_cast<std::uint32_t>(p.iCell[d] & 1) << (positionBits - 1)
                        | static_cast<std::uint32_t>(p.delta[d] * (1 << (positionBits - 1)));
            place_[i] = place;
        }
        std::array<float, 3> low;
        float width = 0;
        for (std::size_t c = 0; c < 3; ++c)
        {
            auto const [lo, hi] = range_(v_[c], n);
            low[c]              = lo;
            width               = std::max(width, hi - lo);
        }
        float const scale = width > 0 ? ((1 << velocityBits) - 0.01f) / width : 0.f;
        {
            auto const* const x = v_[0].data();
            auto const* const y = v_[1].data();
            auto const* const z = v_[2].data();
            auto const* const s = place_.data();
            auto* const key     = key_.data();
#pragma GCC ivdep
            for (std::size_t i = 0; i < n; ++i)
            {
                auto const cell = [&](float const v, float const lo) {
                    return static_cast<std::uint32_t>(static_cast<std::int32_t>((v - lo) * scale));
                };
                key[i] = alongCurve_(cell(x[i], low[0]), cell(y[i], low[1]), cell(z[i], low[2]))
                             << (dim * positionBits)
                         | s[i];
            }
        }
        for (std::size_t i = 0; i < n; ++i)
            sorted_[i] = static_cast<std::uint64_t>(key_[i]) << 32 | i;

        // radix sort
        auto* from = sorted_.data();
        auto* to   = buffer_.data();
        std::array<std::array<std::uint32_t, 1 << digit>, keyBits / digit> count{};
        for (std::size_t i = 0; i < n; ++i)
            for (int pass = 0; pass < keyBits / digit; ++pass)
                ++count[pass][(key_[i] >> (pass * digit)) & ((1 << digit) - 1)];
        for (int pass = 0; pass < keyBits / digit; ++pass)
        {
            std::uint32_t sum = 0;
            for (auto& c : count[pass])
                sum += std::exchange(c, sum);
            for (std::size_t i = 0; i < n; ++i)
                to[count[pass][(from[i] >> (32 + pass * digit)) & ((1 << digit) - 1)]++] = from[i];
            std::swap(from, to);
        }
        if (from != sorted_.data())
            std::copy(from, from + n, sorted_.data());

        // equal keys are rare. Their order must not be the one in memory, that depends on the ranks
        auto const before = [&](std::uint64_t const a, std::uint64_t const b) {
            auto const& p = ions[index_[static_cast<std::uint32_t>(a)]];
            auto const& q = ions[index_[static_cast<std::uint32_t>(b)]];
            return std::tie(p.v, p.iCell, p.delta, p.weight)
                   < std::tie(q.v, q.iCell, q.delta, q.weight);
        };
        for (std::size_t i = 1; i < n; ++i)
            for (std::size_t k = i; k > 0 and sorted_[k] >> 32 == sorted_[k - 1] >> 32
                                    and before(sorted_[k], sorted_[k - 1]);
                 --k)
                std::swap(sorted_[k], sorted_[k - 1]);
    }


    // --------------------------------------------------------------------------------- shape

    // K numbers, by packs of 8 that the compiler maps on the registers there are
    using Pack                         = double __attribute__((vector_size(64)));
    static constexpr std::size_t packs = (K + 7) / 8;

    struct alignas(64) Row
    {
        std::array<Pack, packs> pack{};
        double operator[](std::size_t const i) const { return pack[i / 8][i % 8]; }
        void set(std::size_t const i, double const x) { pack[i / 8][i % 8] = x; }
    };

    void reduce_(auto const& ions, std::span<std::uint64_t const> const group,
                 std::size_t const wanted, SplitMix64& rng, auto&& keep)
    {
        auto const ionAt = [&](std::size_t const g) -> auto const& {
            return ions[index_[static_cast<std::uint32_t>(group[g])]];
        };
        std::size_t const n = group.size();
        weight_.resize(n);

        // velocities centered and of order 1: the same sums are kept, with less rounding
        std::array<double, 3> mean{};
        double norm = 0;
        for (std::size_t g = 0; g < n; ++g)
        {
            weight_[g] = ionAt(g).weight;
            for (std::size_t c = 0; c < 3; ++c)
                mean[c] += ionAt(g).v[c] / static_cast<double>(n);
        }
        for (std::size_t g = 0; g < n; ++g)
            for (std::size_t c = 0; c < 3; ++c)
                norm = std::max(norm, std::abs(ionAt(g).v[c] - mean[c]));
        norm = norm > 0 ? 1 / norm : 1;

        auto const sumsOf = [&](std::size_t const g) {
            std::array<double, K> s;
            auto const& p  = ionAt(g);
            double const x = (p.v[0] - mean[0]) * norm, y = (p.v[1] - mean[1]) * norm,
                         z = (p.v[2] - mean[2]) * norm;
            for (std::size_t node = 0; node < nodes; ++node)
            {
                double shape = 1;
                for (std::size_t d = 0; d < dim; ++d)
                {
                    double const r = 0.5 * ((p.iCell[d] & 1) + p.delta[d]); // in the coarse cell
                    shape *= (node >> d) & 1 ? r : 1 - r;
                }
                s[4 * node]     = shape;
                s[4 * node + 1] = shape * x;
                s[4 * node + 2] = shape * y;
                s[4 * node + 3] = shape * z;
            }
            s[K - 1] = x * x + y * y + z * z;
            return s;
        };

        constexpr double tiny   = 1e-9;
        constexpr double minute = 1e-13;
        std::size_t left        = n;
        std::size_t next        = 0;
        std::size_t updates     = 0;

        // at first the basis is made of K empty places, the ions fill them one by one
        std::array<std::size_t, K> basis;
        Row inBasis;                // the weights of the ions of the basis, 0 for empty places
        Row taken;                  // 1 for the places that are not empty
        std::array<Row, K> inverse; // transposed
        auto const reset = [&] {
            basis.fill(none_);
            inBasis = Row{};
            taken   = Row{};
            for (std::size_t k = 0; k < K; ++k)
            {
                inverse[k] = Row{};
                inverse[k].set(k, 1);
            }
        };
        reset();

        auto const combination = [&](auto const& s) {
            Row d;
            for (std::size_t b = 0; b < packs; ++b)
            {
                Pack sum{};
                for (std::size_t k = 0; k < K; ++k)
                    sum += s[k] * inverse[k].pack[b];
                d.pack[b] = sum;
            }
            return d;
        };
        auto const enter
            = [&](std::size_t const g, double const w, std::size_t const r, Row const& d) {
                  double const pivot = 1 / d[r];
                  for (std::size_t k = 0; k < K; ++k)
                  {
                      double const f = inverse[k][r] * pivot;
                      for (std::size_t b = 0; b < packs; ++b)
                          inverse[k].pack[b] -= f * d.pack[b];
                      inverse[k].set(r, f);
                  }
                  basis[r] = g;
                  inBasis.set(r, w);
                  taken.set(r, 1);
              };
        // puts g in an empty place, if its sums are not a combination of those of the basis
        auto const fill = [&](std::size_t const g, double const w, Row const& d) {
            std::size_t r = K;
            double best   = tiny;
            for (std::size_t k = 0; k < K; ++k)
                if (basis[k] == none_ and std::abs(d[k]) > best)
                    best = std::abs(d[k]), r = k;
            if (r == K)
                return false;
            enter(g, w, r, d);
            return true;
        };
        auto const rebuild = [&] {
            auto const members = basis;
            auto const weights = inBasis;
            reset();
            for (std::size_t k = 0; k < K; ++k)
                if (members[k] != none_)
                    fill(members[k], weights[k], combination(sumsOf(members[k])));
            updates = 0;
        };
        // smallest of all, and where it is
        auto const smallest = [](Row const& row) {
            Pack low = row.pack[0];
            for (std::size_t b = 1; b < packs; ++b)
                low = row.pack[b] < low ? row.pack[b] : low;
            double value = low[0];
            for (int l = 1; l < 8; ++l)
                value = std::min(value, low[l]);
            for (std::size_t k = 0; k < K; ++k)
                if (row[k] == value)
                    return std::pair{value, k};
            return std::pair{value, K};
        };

        std::size_t empty   = K;
        constexpr double no = std::numeric_limits<double>::max();
        for (; next < n and left > wanted; ++next)
        {
            auto d         = combination(sumsOf(next));
            double const w = weight_[next];
            if (empty > 0 and fill(next, w, d))
            {
                --empty;
                continue;
            }

            // how far to go one way and the other before a weight of the basis is zero.
            // An empty place stays so, d is zero there but for the rounding
            Row upTo, downTo, size;
            for (std::size_t b = 0; b < packs; ++b)
                d.pack[b] *= taken.pack[b];
            for (std::size_t b = 0; b < packs; ++b)
            {
                Pack const dd    = d.pack[b];
                size.pack[b]     = dd < 0 ? -dd : dd;
                Pack const ratio = inBasis.pack[b] / size.pack[b];
                upTo.pack[b]     = dd < -minute ? ratio : Pack{} + no;
                downTo.pack[b]   = dd > minute ? ratio : Pack{} + no;
            }
            auto [up, kUp]     = smallest(upTo);
            auto [down, kDown] = smallest(downTo);
            if (w <= up)
                up = w, kUp = K; // the ion itself goes first

            bool const goUp   = rng.uniform() * (up + down) < down;
            double const step = goUp ? up : -down;
            auto const gone   = goUp ? kUp : kDown;
            for (std::size_t b = 0; b < packs; ++b)
            {
                Pack const moved = inBasis.pack[b] + step * d.pack[b];
                inBasis.pack[b]  = moved > 0 ? moved : Pack{};
            }
            --left;
            weight_[next] = 0; // or in the basis, see below
            if (gone < K)
            {
                double largest = 1;
                for (std::size_t k = 0; k < K; ++k)
                    largest = std::max(largest, size[k]);
                bool const poor = size[gone] < 1e-3 * largest;

                weight_[basis[gone]] = 0;
                enter(next, w - step, gone, d);
                if (poor or ++updates == 512)
                    rebuild();
            }
        }
        for (std::size_t k = 0; k < K; ++k)
            if (basis[k] != none_)
                weight_[basis[k]] = inBasis[k];
        for (std::size_t g = 0; g < n; ++g)
            if (weight_[g] > 0)
                keep(index_[static_cast<std::uint32_t>(group[g])], weight_[g]);
    }

    static constexpr std::size_t none_ = std::numeric_limits<std::size_t>::max();

    std::vector<std::uint32_t> index_; // the ions of the cell
    std::array<std::vector<float>, 3> v_;
    std::vector<double> w_;
    std::vector<std::uint32_t> place_, key_;
    std::vector<std::uint64_t> sorted_, buffer_;
    std::vector<double> weight_;
};

} // namespace PHARE::amr

#endif
