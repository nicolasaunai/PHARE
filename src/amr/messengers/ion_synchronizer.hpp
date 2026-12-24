#ifndef PHARE_ION_SYNCHRONIZER_HPP
#define PHARE_ION_SYNCHRONIZER_HPP

// STUDY PROTOTYPE, inactive by default.
//
// Replaces the domain ions of a coarse level that lie under the next finer level by ions built
// from the fine ones, each time the fine level has caught up with the coarse one.
//
// Configured by environment variables:
//   PHARE_ION_SYNC        none | random | pair | shape | merge2 | merge4 | cell | node | exact |
//                         maxwell | copy
//   PHARE_ION_SYNC_ROUNDS n     : random, pair, shape keep one ion in 2^n (default: dimension)
//   PHARE_ION_SYNC_BAND   n > 0 : only the coarse cells within n cells of the level border
//   PHARE_ION_SYNC_EVERY  k     : once every k synchronizations of each level
//   PHARE_ION_SYNC_LOG    1     : print the levels and the ion counts of each redraw
//   PHARE_ION_SYNC_SEED

#include "core/utilities/box/box.hpp"
#include "core/data/particles/particle.hpp"
#include "amr/resources_manager/amr_utils.hpp"
#include "amr/data/particles/particles_data.hpp"
#include "amr/data/particles/particles_variable_fill_pattern.hpp"
#include "synchronizer_pool.hpp"

#include <SAMRAI/hier/CoarsenOperator.h>

#include <map>
#include <span>
#include <cmath>
#include <array>
#include <tuple>
#include <memory>
#include <cstdint>
#include <random>
#include <string>
#include <vector>
#include <cstdlib>
#include <iostream>
#include <algorithm>
#include <stdexcept>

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
};


template<std::size_t dim>
class IonCoarsener
{
public:
    using Particle_t = core::Particle<dim>;
    using Particles  = std::vector<Particle_t>;
    using Cell       = std::array<int, dim>;
    using Vec3       = std::array<double, 3>;
    using Cells      = std::map<Cell, Particles>;

    // rounds: a cell keeps one ion in 2^rounds. A coarse cell covers 2^dim fine cells
    explicit IonCoarsener(std::string mode, std::size_t rounds = dim)
        : mode_{std::move(mode)}
        , rounds_{rounds}
    {
    }

    // same physical position, expressed on the mesh of the coarse level.
    // Weights are densities relative to the cell volume, hence the factor
    static Particle_t toCoarseMesh(Particle_t p)
    {
        for (std::size_t d = 0; d < dim; ++d)
        {
            int const coarse = p.iCell[d] >= 0 ? p.iCell[d] / 2 : (p.iCell[d] - 1) / 2;
            p.delta[d]       = 0.5 * (p.iCell[d] - 2 * coarse + p.delta[d]);
            p.iCell[d]       = coarse;
            p.weight *= 0.5;
        }
        return p;
    }

    // cells hold fine ions already expressed on the coarse mesh.
    // seedOf gives the seed of the draw of a cell
    void operator()(Cells& cells, auto const& seedOf)
    {
        if (mode_ == "copy")
            return;
        if (mode_ == "pair")
        {
            for (auto& [cell, ions] : cells)
            {
                std::vector<Light> light;
                for (auto const& p : ions)
                    light.push_back(lightOf(p, light.size()));
                Particles out;
                drawGroups(light, ions, rounds_, seedOf(cell), [&](auto index, double weight) {
                    out.push_back(ions[index]);
                    out.back().weight = weight;
                });
                ions = std::move(out);
            }
            return;
        }
        Cells const fine = mode_ == "node" ? cells : Cells{};

        for (auto& [cell, ions] : cells)
        {
            rng_ = SplitMix64{seedOf(cell)};
            // the order of the ions in memory depends on the ranks, the result must not
            std::sort(ions.begin(), ions.end(), [](auto const& p, auto const& q) {
                return std::tie(p.v, p.delta, p.weight) < std::tie(q.v, q.delta, q.weight);
            });
            if (mode_ == "random")
                random_(ions);
            else if (mode_ == "node")
                pairs_(ions);
            else if (mode_ == "shape")
                shape_(ions);
            else if (mode_ == "cell")
                cell_(ions);
            else if (mode_ == "exact")
                exact_(ions);
            else if (mode_ == "merge2")
                merge2_(ions);
            else if (mode_ == "merge4")
                merge4_(ions);
            else if (mode_ == "maxwell")
                maxwell_(ions);
            else
                throw std::runtime_error("unknown PHARE_ION_SYNC " + mode_);
        }
        if (mode_ == "node")
            node_(fine, cells);
    }

    // what the cuts need of an ion, small because it is moved around a lot
    struct Light
    {
        std::array<float, 3> v;
        std::uint32_t index; // in the array of ions
        double weight;
    };

    static Light lightOf(Particle_t const& p, std::size_t const index)
    {
        return {
            {static_cast<float>(p.v[0]), static_cast<float>(p.v[1]), static_cast<float>(p.v[2])},
            static_cast<std::uint32_t>(index),
            p.weight};
    }

    // `pair` for the ions of one cell, in one go: cut them into groups of 2^rounds ions close in
    // velocity, keep one ion of each group with a probability proportional to its weight, and give
    // it the weight of the group. This has the same probabilities as drawing in pairs `rounds`
    // times. The result does not depend on the order of the ions in memory.
    // Calls keep(index, weight) for each ion kept
    static void drawGroups(std::span<Light> const ions, auto const& all, std::size_t const rounds,
                           std::uint64_t const seed, auto&& keep)
    {
        SplitMix64 rng{seed};
        auto const draw = [&](auto const b, auto const e) {
            for (auto it = b + 1; it < e; ++it) // a few ions at most
                for (auto k = it; k != b and before_(*k, *(k - 1), 0, all); --k)
                    std::iter_swap(k, k - 1);
            double weight = 0;
            for (auto it = b; it != e; ++it)
                weight += it->weight;
            double x = std::uniform_real_distribution<double>{0, weight}(rng);
            auto one = b;
            while (one + 1 != e and x >= one->weight)
                x -= (one++)->weight;
            keep(one->index, weight);
        };
        if (!ions.empty())
            cut_(ions.begin(), ions.end(), std::ptrdiff_t{1} << rounds, all, draw);
    }

    struct Moments
    {
        double w = 0;
        Vec3 u{};
        std::array<Vec3, 3> P{}; // sum w (v-u)(v-u)
    };

    static Moments moments(Particles const& ions)
    {
        Moments m;
        for (auto const& p : ions)
        {
            m.w += p.weight;
            for (int i = 0; i < 3; ++i)
                m.u[i] += p.weight * p.v[i];
        }
        for (int i = 0; i < 3; ++i)
            m.u[i] /= m.w;
        for (auto const& p : ions)
            for (int i = 0; i < 3; ++i)
                for (int j = 0; j < 3; ++j)
                    m.P[i][j] += p.weight * (p.v[i] - m.u[i]) * (p.v[j] - m.u[j]);
        return m;
    }

private:
    double uniform_() { return uniform01_(rng_); }

    // keep one ion in 2^rounds, that many times heavier. Moments are right on average only
    void random_(Particles& ions)
    {
        double const ratio = std::size_t{1} << rounds_;
        Particles out;
        for (auto& p : ions)
            if (uniform_() * ratio < 1)
            {
                p.weight *= ratio;
                out.push_back(p);
            }
        ions = std::move(out);
    }

    // order the ions of a cell so that neighbors in the list are close in velocity:
    // recursive median cuts along the axis of largest spread
    static void order_(typename Particles::iterator b, typename Particles::iterator e)
    {
        auto const n = std::distance(b, e);
        if (n <= 2)
            return;
        std::array<double, 3> lo{1e99, 1e99, 1e99}, hi{-1e99, -1e99, -1e99};
        for (auto it = b; it != e; ++it)
            for (int i = 0; i < 3; ++i)
            {
                lo[i] = std::min(lo[i], it->v[i]);
                hi[i] = std::max(hi[i], it->v[i]);
            }
        int axis = 0;
        for (int i = 1; i < 3; ++i)
            if (hi[i] - lo[i] > hi[axis] - lo[axis])
                axis = i;
        // even left half so that pairs never straddle the cut
        auto const half = 2 * ((n / 2 + 1) / 2);
        auto const mid  = b + half;
        if (mid == e)
            return;
        std::nth_element(b, mid, e,
                         [&](auto const& p, auto const& q) { return p.v[axis] < q.v[axis]; });
        order_(b, mid);
        order_(mid, e);
    }

    // total order along an axis. Ions split from the same one have the same velocity
    static bool before_(Light const& p, Light const& q, int const axis, auto const& all)
    {
        if (p.v[axis] != q.v[axis])
            return p.v[axis] < q.v[axis];
        auto const &a = all[p.index], &b = all[q.index];
        return std::tie(a.v, a.iCell, a.delta, a.weight)
               < std::tie(b.v, b.iCell, b.delta, b.weight);
    }

    // recursive median cuts along the axis of largest spread, as in order_, down to groups of
    // `size` ions, the last one may be smaller
    static void cut_(auto const b, auto const e, std::ptrdiff_t const size, auto const& all,
                     auto const& group)
    {
        auto const n = std::distance(b, e);
        if (n <= size)
            return group(b, e);
        auto lo = b->v, hi = b->v;
        for (auto it = b + 1; it != e; ++it)
            for (int i = 0; i < 3; ++i)
            {
                lo[i] = std::min(lo[i], it->v[i]);
                hi[i] = std::max(hi[i], it->v[i]);
            }
        int axis = 0;
        for (int i = 1; i < 3; ++i)
            if (hi[i] - lo[i] > hi[axis] - lo[axis])
                axis = i;
        auto const groups = (n + size - 1) / size;
        auto const mid    = b + size * ((groups + 1) / 2);
        if (mid < e)
            std::nth_element(
                b, mid, e, [&](auto const& p, auto const& q) { return before_(p, q, axis, all); });
        cut_(b, mid, size, all, group);
        cut_(mid, e, size, all, group);
    }

    // of two ions close in velocity keep one, drawn with a probability proportional to its
    // weight, and give it the weight of both. Mass exact, all other moments right on average
    void pair_(Particles& ions)
    {
        order_(ions.begin(), ions.end());
        Particles out;
        std::size_t i = 0;
        for (; i + 1 < ions.size(); i += 2)
        {
            auto const w = ions[i].weight + ions[i + 1].weight;
            auto p       = uniform_() * w < ions[i].weight ? ions[i] : ions[i + 1];
            p.weight     = w;
            out.push_back(p);
        }
        if (i < ions.size())
            out.push_back(ions[i]);
        ions = std::move(out);
    }

    void pairs_(Particles& ions)
    {
        for (std::size_t r = 0; r < rounds_; ++r)
            pair_(ions);
    }

    // generalization of pair_: keep one ion in 2^rounds and change weights only, so that the
    // density and the flux deposited on the coarse nodes (order 1 shape) and the energy are exact.
    // All the rest is right on average. In groups of ions close in velocity, move the weights along
    // a vector c that changes none of the K sums, by +tu or -td with probabilities td/(tu+td) and
    // tu/(tu+td), until a weight is zero. With the mass alone and groups of two this is pair_
    void shape_(Particles& ions)
    {
        std::size_t constexpr nodes = std::size_t{1} << dim;
        std::size_t constexpr K     = 4 * nodes + 1;
        std::size_t const usual     = K << rounds_;
        std::size_t const total     = ions.size();
        if (total <= K)
            return;

        order_(ions.begin(), ions.end());
        Particles out;
        for (std::size_t i = 0; i < total;)
        {
            // the last group takes what is left, a cell keeps K ions at least
            std::size_t const group  = total - i < 2 * usual ? total - i : usual;
            std::size_t left         = group;
            std::size_t const wanted = std::max(K, (group + (usual / K) / 2) >> rounds_);
            auto* const p            = &ions[i];
            std::vector<std::array<double, K>> sums(group);
            for (std::size_t g = 0; g < group; ++g)
            {
                for (std::size_t n = 0; n < nodes; ++n)
                {
                    double shape = 1;
                    for (std::size_t d = 0; d < dim; ++d)
                        shape *= (n >> d) & 1 ? p[g].delta[d] : 1 - p[g].delta[d];
                    sums[g][4 * n] = shape;
                    for (int v = 0; v < 3; ++v)
                        sums[g][4 * n + 1 + v] = shape * p[g].v[v];
                }
                sums[g][K - 1]
                    = p[g].v[0] * p[g].v[0] + p[g].v[1] * p[g].v[1] + p[g].v[2] * p[g].v[2];
            }
            std::array<std::size_t, K + 1> active;
            for (std::size_t a = 0; a <= K; ++a)
                active[a] = a;
            for (std::size_t next = K + 1; next <= group and left > wanted; ++next, --left)
            {
                auto const c = nullVector_<K>(sums, active);
                double up = 1e300, down = 1e300;
                std::size_t kUp = 0, kDown = 0;
                for (std::size_t a = 0; a <= K; ++a)
                {
                    double const w = p[active[a]].weight;
                    if (c[a] < 0 and w < -c[a] * up)
                        up = -w / c[a], kUp = a;
                    if (c[a] > 0 and w < c[a] * down)
                        down = w / c[a], kDown = a;
                }
                bool const goUp   = uniform_() * (up + down) < down;
                double const step = goUp ? up : -down;
                auto const gone   = goUp ? kUp : kDown;
                for (std::size_t a = 0; a <= K; ++a)
                    p[active[a]].weight = std::max(p[active[a]].weight + step * c[a], 0.);
                p[active[gone]].weight = 0;
                if (next < group)
                    active[gone] = next;
            }
            for (std::size_t g = 0; g < group; ++g)
                if (p[g].weight > 0)
                    out.push_back(p[g]);
            i += group;
        }
        ions = std::move(out);
    }

    // c such that sum_a c_a sums[active_a] = 0, largest entry 1. Gauss-Jordan, full pivoting
    template<std::size_t K, typename Sums>
    static std::array<double, K + 1> nullVector_(Sums const& sums,
                                                 std::array<std::size_t, K + 1> const& active)
    {
        std::array<std::array<double, K + 1>, K> m;
        for (std::size_t k = 0; k < K; ++k)
        {
            double top = 1e-300;
            for (std::size_t a = 0; a <= K; ++a)
                top = std::max(top, std::abs(m[k][a] = sums[active[a]][k]));
            for (auto& x : m[k])
                x /= top;
        }
        std::array<std::size_t, K + 1> col;
        for (std::size_t a = 0; a <= K; ++a)
            col[a] = a;
        std::size_t rank = 0;
        for (; rank < K; ++rank)
        {
            std::size_t br = rank, bc = rank;
            for (std::size_t k = rank; k < K; ++k)
                for (std::size_t a = rank; a <= K; ++a)
                    if (std::abs(m[k][col[a]]) > std::abs(m[br][col[bc]]))
                        br = k, bc = a;
            if (std::abs(m[br][col[bc]]) < 1e-13)
                break;
            std::swap(m[rank], m[br]);
            std::swap(col[rank], col[bc]);
            double const pivot = m[rank][col[rank]];
            for (std::size_t a = rank; a <= K; ++a)
                m[rank][col[a]] /= pivot;
            for (std::size_t k = 0; k < K; ++k)
                if (k != rank)
                    if (double const f = m[k][col[rank]]; f != 0)
                        for (std::size_t a = rank; a <= K; ++a)
                            m[k][col[a]] -= f * m[rank][col[a]];
        }
        std::array<double, K + 1> c{};
        c[col[rank]] = 1;
        double top   = 1;
        for (std::size_t k = 0; k < rank; ++k)
            top = std::max(top, std::abs(c[col[k]] = -m[k][col[rank]]));
        for (auto& x : c)
            x /= top;
        return c;
    }

    static bool cholesky_(std::array<Vec3, 3> const& A, std::array<Vec3, 3>& L)
    {
        L                 = {};
        double const tiny = 1e-10 * (A[0][0] + A[1][1] + A[2][2]);
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j <= i; ++j)
            {
                double s = A[i][j];
                for (int k = 0; k < j; ++k)
                    s -= L[i][k] * L[j][k];
                if (i == j)
                {
                    if (s <= tiny)
                        return false;
                    L[i][i] = std::sqrt(s);
                }
                else
                    L[i][j] = s / L[j][j];
            }
        return true;
    }

    // v <- u_target + L_target L^-1 (v-u): mass, momentum and pressure tensor become exact
    static void matchMoments_(Particles& ions, Moments const& target)
    {
        auto const m = moments(ions);
        std::array<Vec3, 3> L, T;
        bool const full     = ions.size() > 6 and cholesky_(m.P, L) and cholesky_(target.P, T);
        double const trace  = m.P[0][0] + m.P[1][1] + m.P[2][2];
        double const wanted = target.P[0][0] + target.P[1][1] + target.P[2][2];
        double const scale  = trace > 0 ? std::sqrt(wanted / trace) : 1.;
        for (auto& p : ions)
        {
            Vec3 c, y, r{};
            for (int i = 0; i < 3; ++i)
                c[i] = p.v[i] - m.u[i];
            if (full)
            {
                for (int i = 0; i < 3; ++i)
                {
                    y[i] = c[i];
                    for (int k = 0; k < i; ++k)
                        y[i] -= L[i][k] * y[k];
                    y[i] /= L[i][i];
                }
                for (int i = 0; i < 3; ++i)
                    for (int k = 0; k <= i; ++k)
                        r[i] += T[i][k] * y[k];
            }
            else
                for (int i = 0; i < 3; ++i)
                    r[i] = scale * c[i];
            for (int i = 0; i < 3; ++i)
                p.v[i] = target.u[i] + r[i];
        }
    }

    void cell_(Particles& ions)
    {
        if (ions.size() < 2)
            return;
        auto const target = moments(ions);
        pair_(ions);
        if (ions.size() > 1)
            matchMoments_(ions, target);
    }

    // Everything 'cell' conserves, plus the density and the flux deposited on every coarse node
    // with the order 1 shape in 1D. That shape is linear inside a cell, so the deposit of a cell
    // only depends on its sums of w, w x, w v and w v x. With X = x - <x> split v into
    //   v = u + g X + c ,  sum w X c = 0
    // 1. x' = x + e x (1-x) stays in the cell, e sets sum w x
    // 2. v' = u + g' X' + T L^-1 c  with  g' sum w X'^2 = sum w v X (fine)
    //    T T^t = P(fine) - g' g'^t sum w X'^2 ,  L L^t = sum w c c^t
    void exact_(Particles& ions)
    {
        if constexpr (dim == 1)
        {
            struct Line
            {
                double x = 0, xx = 0;
                Vec3 vx{};
            };
            auto line = [](Particles const& ps, Moments const& m) {
                Line l;
                for (auto const& p : ps)
                    l.x += p.weight * p.delta[0] / m.w;
                for (auto const& p : ps)
                {
                    double const X = p.delta[0] - l.x;
                    l.xx += p.weight * X * X;
                    for (int i = 0; i < 3; ++i)
                        l.vx[i] += p.weight * X * (p.v[i] - m.u[i]);
                }
                return l;
            };
            if (ions.size() < 2)
                return;
            auto const target     = moments(ions);
            auto const targetLine = line(ions, target);
            pair_(ions);

            double wx = 0, wxx = 0;
            for (auto const& p : ions)
            {
                wx += p.weight * p.delta[0];
                wxx += p.weight * p.delta[0] * (1 - p.delta[0]);
            }
            double const e = std::clamp((target.w * targetLine.x - wx) / wxx, -.999, .999);
            for (auto& p : ions)
                p.delta[0] += e * p.delta[0] * (1 - p.delta[0]);

            auto const m = moments(ions);
            auto const l = line(ions, m);
            Moments residual, wanted = target;
            Particles c = ions;
            for (auto& p : c)
                for (int i = 0; i < 3; ++i)
                    p.v[i] -= m.u[i] + l.vx[i] / l.xx * (p.delta[0] - l.x);
            residual = moments(c);
            std::array<Vec3, 3> L, T;
            for (int i = 0; i < 3; ++i)
                for (int j = 0; j < 3; ++j)
                    wanted.P[i][j] -= targetLine.vx[i] * targetLine.vx[j] / l.xx;
            if (ions.size() > 8 and cholesky_(residual.P, L) and cholesky_(wanted.P, T))
                for (std::size_t k = 0; k < ions.size(); ++k)
                {
                    Vec3 y;
                    for (int i = 0; i < 3; ++i)
                    {
                        y[i] = c[k].v[i];
                        for (int j = 0; j < i; ++j)
                            y[i] -= L[i][j] * y[j];
                        y[i] /= L[i][i];
                    }
                    for (int i = 0; i < 3; ++i)
                    {
                        ions[k].v[i]
                            = target.u[i] + targetLine.vx[i] / l.xx * (ions[k].delta[0] - l.x);
                        for (int j = 0; j <= i; ++j)
                            ions[k].v[i] += T[i][j] * y[j];
                    }
                }
            else if (ions.size() > 1)
                matchMoments_(ions, target);
        }
        else
            throw std::runtime_error("PHARE_ION_SYNC exact is 1D only");
    }

    // two ions become their center of mass: mass and momentum exact, energy always lost
    void merge2_(Particles& ions)
    {
        order_(ions.begin(), ions.end());
        Particles out;
        std::size_t i = 0;
        for (; i + 1 < ions.size(); i += 2)
            out.push_back(mean_(ions.begin() + i, 2));
        if (i < ions.size())
            out.push_back(ions[i]);
        ions = std::move(out);
    }

    template<typename It>
    static Particle_t mean_(It it, int n)
    {
        Particle_t m = *it;
        m.weight     = 0;
        m.v          = {};
        m.delta      = {};
        for (int k = 0; k < n; ++k)
        {
            auto const& p = *(it + k);
            m.weight += p.weight;
            for (int i = 0; i < 3; ++i)
                m.v[i] += p.weight * p.v[i];
            for (std::size_t d = 0; d < dim; ++d)
                m.delta[d] += p.weight * p.delta[d];
        }
        for (auto& v : m.v)
            v /= m.weight;
        for (auto& x : m.delta)
            x /= m.weight;
        return m;
    }

    // four ions become two of equal weight, V +- s n: mass, momentum and energy exact.
    // n is the direction of the largest spread of the four
    void merge4_(Particles& ions)
    {
        order_(ions.begin(), ions.end());
        Particles out;
        std::size_t i = 0;
        for (; i + 3 < ions.size(); i += 4)
        {
            Particles four(ions.begin() + i, ions.begin() + i + 4);
            auto const m = moments(four);
            Vec3 n{uniform_() - .5, uniform_() - .5, uniform_() - .5};
            for (int it = 0; it < 20; ++it)
            {
                Vec3 q{};
                for (int a = 0; a < 3; ++a)
                    for (int b = 0; b < 3; ++b)
                        q[a] += m.P[a][b] * n[b];
                double const norm = std::sqrt(q[0] * q[0] + q[1] * q[1] + q[2] * q[2]);
                if (norm <= 0)
                    break;
                for (int a = 0; a < 3; ++a)
                    n[a] = q[a] / norm;
            }
            double const nn = std::sqrt(n[0] * n[0] + n[1] * n[1] + n[2] * n[2]);
            double const s  = std::sqrt((m.P[0][0] + m.P[1][1] + m.P[2][2]) / m.w) / nn;
            auto p          = mean_(four.begin(), 4);
            p.weight *= 0.5;
            auto q = p;
            for (int a = 0; a < 3; ++a)
            {
                p.v[a] = m.u[a] + s * n[a];
                q.v[a] = m.u[a] - s * n[a];
            }
            // two of the four positions would shift the center of mass: spread symmetrically
            for (std::size_t d = 0; d < dim; ++d)
            {
                double var = 0;
                for (auto const& f : four)
                    var += f.weight * std::pow(f.delta[d] - p.delta[d], 2);
                double e       = std::sqrt(var / m.w);
                e              = std::min({e, p.delta[d], 1 - 1e-12 - p.delta[d]});
                double const c = p.delta[d], sign = uniform_() < .5 ? -1 : 1;
                p.delta[d] = c + sign * e;
                q.delta[d] = c - sign * e;
            }
            out.push_back(p);
            out.push_back(q);
        }
        for (; i < ions.size(); ++i)
            out.push_back(ions[i]);
        ions = std::move(out);
    }

    // forget the distribution: draw a Maxwellian that has the moments of the fine ions
    void maxwell_(Particles& ions)
    {
        if (ions.size() < 2)
            return;
        auto const target = moments(ions);
        pair_(ions);
        std::normal_distribution<double> normal;
        for (auto& p : ions)
            for (auto& v : p.v)
                v = normal(rng_);
        if (ions.size() > 1)
            matchMoments_(ions, target);
    }

    // make the density and the flux deposited on every coarse node (order 1 shape, 1D) equal to
    // those the fine ions would deposit there:
    //   w_i <- w_i (1 + sum_n a_n S_n(x_i))    M a = rho_fine - rho
    //   v_i <- v_i + sum_n b_n S_n(x_i)        M b = F_fine - F
    // with M_nm = sum_i w_i S_n S_m, tridiagonal
    void node_(Cells const& fine, Cells& cells)
    {
        if constexpr (dim == 1)
        {
            auto deposit = [](Cells const& from, int q, std::map<int, double>& at) {
                for (auto const& [cell, ions] : from)
                    for (auto const& p : ions)
                    {
                        double const f = p.weight * (q < 0 ? 1. : p.v[q]);
                        at[cell[0]] += f * (1 - p.delta[0]);
                        at[cell[0] + 1] += f * p.delta[0];
                    }
            };
            for (int q = -1; q < 3; ++q)
            {
                std::map<int, double> target, now, diag, upper;
                deposit(fine, q, target);
                deposit(cells, q, now);
                for (auto const& [cell, ions] : cells)
                    for (auto const& p : ions)
                    {
                        double const x = p.delta[0];
                        diag[cell[0]] += p.weight * (1 - x) * (1 - x);
                        diag[cell[0] + 1] += p.weight * x * x;
                        upper[cell[0]] += p.weight * x * (1 - x);
                    }
                std::vector<int> nodes;
                for (auto const& [n, _] : target)
                    nodes.push_back(n);
                std::size_t const N = nodes.size();
                std::vector<double> c(N), d(N);
                auto coupling = [&](std::size_t k) { // between nodes k-1 and k
                    return k > 0 and nodes[k] == nodes[k - 1] + 1 ? upper[nodes[k - 1]] : 0.;
                };
                for (std::size_t k = 0; k < N; ++k)
                {
                    double const a = coupling(k);
                    double const m = diag[nodes[k]] - (k ? a * c[k - 1] : 0.);
                    c[k]           = k + 1 < N ? coupling(k + 1) / m : 0.;
                    d[k] = (target[nodes[k]] - now[nodes[k]] - (k ? a * d[k - 1] : 0.)) / m;
                }
                for (std::size_t k = N - 1; k-- > 0;)
                    d[k] -= c[k] * d[k + 1];
                std::map<int, double> coef;
                for (std::size_t k = 0; k < N; ++k)
                    coef[nodes[k]] = d[k];
                for (auto& [cell, ions] : cells)
                    for (auto& p : ions)
                    {
                        double const s
                            = coef[cell[0]] * (1 - p.delta[0]) + coef[cell[0] + 1] * p.delta[0];
                        if (q < 0)
                            p.weight *= 1 + s;
                        else
                            p.v[q] += s;
                    }
            }
        }
        else
            throw std::runtime_error("PHARE_ION_SYNC node is 1D only");
    }

    std::string mode_;
    std::size_t rounds_;
    SplitMix64 rng_{0};
    std::uniform_real_distribution<double> uniform01_{0, 1};
};


// what the redraw operators of all populations share, set before each synchronization
template<std::size_t dim>
struct IonSyncState
{
    using Cell = typename IonCoarsener<dim>::Cell;
    using Box  = core::Box<int, dim>;

    static std::string env(char const* name, std::string const& fallback)
    {
        auto const* value = std::getenv(name);
        return value ? value : fallback;
    }

    std::string mode   = env("PHARE_ION_SYNC", "none");
    int band           = std::stoi(env("PHARE_ION_SYNC_BAND", "0"));
    int every          = std::stoi(env("PHARE_ION_SYNC_EVERY", "1"));
    bool log           = env("PHARE_ION_SYNC_LOG", "0") == "1";
    std::uint64_t seed = std::stoul(env("PHARE_ION_SYNC_SEED", "1"));
    std::size_t rounds = std::stoul(env("PHARE_ION_SYNC_ROUNDS", std::to_string(dim)));

    std::map<int, std::uint64_t> count; // synchronizations of each coarse level
    std::uint64_t time = 0;             // seeds the draws, so that a restarted run is the same
    std::vector<Box> covered;           // all patches of the fine level, on the coarse mesh

    // tells which cells of a coarse box have their ions replaced
    auto replacedIn(Box box) const
    {
        for (std::size_t d = 0; d < dim; ++d)
        {
            box.lower[d] -= band;
            box.upper[d] += band;
        }
        std::vector<Box> near;
        for (auto const& fine : covered)
            if (fine * box)
                near.push_back(fine);

        return [near = std::move(near), band = band](Cell const& cell) {
            auto under = [&](Cell const& c) {
                return std::any_of(near.begin(), near.end(),
                                   [&](auto const& b) { return isIn(core::Point{c}, b); });
            };
            if (!under(cell))
                return false;
            if (band <= 0)
                return true;
            for (std::size_t d = 0; d < dim; ++d)
                for (int s : {-band, band})
                {
                    auto away = cell;
                    away[d] += s;
                    if (!under(away))
                        return true;
                }
            return false;
        };
    }
};


// Redraws the ions of one population. SAMRAI calls it on the rank of the fine patch, with a
// temporary coarse patch that covers it exactly, then sends the ions of the temporary patch to the
// ranks of the coarse patches it overlaps. The redraw works cell by cell and a coarse cell is
// under one fine patch only, so nothing else needs to be communicated.
template<typename ParticleArray>
class IonCoarsenOperator : public SAMRAI::hier::CoarsenOperator
{
    static constexpr auto dim = ParticleArray::dimension;
    using Coarsener           = IonCoarsener<dim>;
    using State               = IonSyncState<dim>;
    using Data                = ParticlesData<ParticleArray>;

public:
    IonCoarsenOperator(std::shared_ptr<State const> state, std::size_t population)
        : SAMRAI::hier::CoarsenOperator{"IonCoarsenOperator"}
        , state_{std::move(state)}
        , population_{population}
    {
    }

    int getOperatorPriority() const override { return 0; }

    SAMRAI::hier::IntVector getStencilWidth(SAMRAI::tbox::Dimension const& d) const override
    {
        return SAMRAI::hier::IntVector::getZero(d);
    }

    void coarsen(SAMRAI::hier::Patch& coarse, SAMRAI::hier::Patch const& fine, int const dst,
                 int const src, SAMRAI::hier::Box const& coarseBox,
                 SAMRAI::hier::IntVector const& /*ratio*/) const override
    {
        auto const& from = dynamic_cast<Data const&>(*fine.getPatchData(src)).domainParticles;
        auto& to         = dynamic_cast<Data&>(*coarse.getPatchData(dst)).domainParticles;
        auto const box   = phare_box_from<dim>(coarseBox);

        auto const fineBox = phare_box_from<dim>(fine.getBox());
        for (std::size_t d = 0; d < dim; ++d)
            if (fineBox.lower[d] != 2 * box.lower[d] or fineBox.upper[d] != 2 * box.upper[d] + 1)
                throw std::runtime_error("PHARE_ION_SYNC: a fine patch cuts a coarse cell");

        auto const level    = fine.getPatchLevelNumber();
        auto const replaced = state_->replacedIn(box);
        // the draw of a cell depends neither on the patches nor on the ranks
        auto const seedOf = [&](auto const& cell) {
            std::uint64_t h = state_->seed;
            auto mix        = [&](std::uint64_t v) { h = SplitMix64{h ^ v}(); };
            mix(population_);
            mix(level);
            mix(state_->time);
            for (auto const c : cell)
                mix(static_cast<std::uint64_t>(static_cast<std::int64_t>(c)));
            return h;
        };

        to.clear();
        std::size_t nFine = 0;
        if (state_->mode == "pair")
            nFine = pairs_(from, to, box, replaced, seedOf);
        else
        {
            typename Coarsener::Cells cells;
            for (auto const& p : from)
                if (auto const c = Coarsener::toCoarseMesh(p); replaced(c.iCell))
                {
                    cells[c.iCell].push_back(c);
                    ++nFine;
                }
            Coarsener{state_->mode, state_->rounds}(cells, seedOf);
            for (auto const& [_, ions] : cells)
                for (auto const& p : ions)
                    to.push_back(p);
        }

        if (state_->log)
            std::cout << "ION_SYNC L" << level << " to L" << level - 1 << " ions " << nFine
                      << " to " << to.size() << "\n";
    }

private:
    // groups the fine ions by coarse cell, then draws in each. Returns the number of ions read
    std::size_t pairs_(auto const& from, auto& to, auto const& box, auto const& replaced,
                       auto const& seedOf) const
    {
        std::size_t nCells = 1;
        std::array<std::size_t, dim> shape;
        for (std::size_t d = 0; d < dim; ++d)
            nCells *= shape[d] = box.upper[d] - box.lower[d] + 1;
        auto const cellOf = [&](auto const& fineCell) {
            std::size_t c = 0;
            for (std::size_t d = 0; d < dim; ++d) // fine patches start on a coarse cell
                c = c * shape[d] + (fineCell[d] - 2 * box.lower[d]) / 2;
            return c;
        };

        std::vector<std::size_t> start(nCells + 1, 0);
        for (auto const& p : from)
            ++start[cellOf(p.iCell) + 1];
        for (std::size_t c = 0; c < nCells; ++c)
            start[c + 1] += start[c];
        // one pass over the ions, which are large and in no particular order
        std::vector<typename Coarsener::Light> sorted(from.size());
        std::vector<std::size_t> next(start.begin(), start.end() - 1);
        for (std::size_t i = 0; i < from.size(); ++i)
            sorted[next[cellOf(from[i].iCell)]++] = Coarsener::lightOf(from[i], i);

        std::size_t nFine = 0;
        to.reserve((from.size() >> state_->rounds) + nCells);
        for (std::size_t c = 0; c < nCells; ++c)
        {
            std::span const ions{sorted.data() + start[c], start[c + 1] - start[c]};
            if (ions.empty())
                continue;
            auto const cell = Coarsener::toCoarseMesh(from[ions[0].index]).iCell;
            if (!replaced(cell))
                continue;
            nFine += ions.size();
            Coarsener::drawGroups(ions, from, state_->rounds, seedOf(cell),
                                  [&](auto const index, double const weight) {
                                      auto p   = from[index];
                                      p.weight = weight;
                                      to.push_back(Coarsener::toCoarseMesh(p));
                                  });
        }
        return nFine;
    }

    std::shared_ptr<State const> state_;
    std::size_t population_;
};


template<typename HybridModel, std::size_t dim>
class IonSynchronizer
{
    using ResourcesManagerT = typename HybridModel::resources_manager_type;
    using ParticleArray     = typename HybridModel::ions_type::particle_array_type;
    using Operator          = IonCoarsenOperator<ParticleArray>;

public:
    explicit IonSynchronizer(std::shared_ptr<ResourcesManagerT> const& rm)
        : synchronizers_{rm}
    {
    }

    bool active() const { return state_->mode != "none"; }

    void registerPopulations(std::vector<std::string> const& names)
    {
        if (active())
            for (std::size_t i = 0; i < names.size(); ++i)
                synchronizers_.add(names[i], std::make_shared<Operator>(state_, i), names[i],
                                   std::make_shared<ParticleInteriorFillPattern<dim>>());
    }

    void registerLevel(auto const& hierarchy, auto const& level)
    {
        synchronizers_.registerLevel(hierarchy, level);
    }

    void removeLevel(int const levelNumber) { synchronizers_.removeLevel(levelNumber); }

    template<typename Level>
    void operator()(HybridModel& model, Level& fine, Level& coarse, double const time)
    {
        // each level has its own count
        if (!active() or ++state_->count[coarse.getLevelNumber()] % state_->every != 0)
            return;

        // rounded, the last digits may change on restart
        state_->time = static_cast<std::uint64_t>(std::llround(time * 1e9));

        state_->covered.clear();
        for (auto const& samraiBox : fine.getBoxes()) // of all ranks
        {
            auto box = phare_box_from<dim>(samraiBox);
            for (std::size_t d = 0; d < dim; ++d)
            {
                box.lower[d] = box.lower[d] / 2;
                box.upper[d] = box.upper[d] / 2;
            }
            state_->covered.push_back(box);
        }

        // the schedule adds ions to the coarse patches, the previous ones have to go first
        auto& ions = model.state.ions;
        for (auto& patch : coarse)
        {
            auto const box      = phare_box_from<dim>(patch->getBox());
            auto const replaced = state_->replacedIn(box);
            std::size_t covered = 0, all = 0;
            visit_(box, [&](auto const& cell) {
                covered += replaced(cell);
                ++all;
            });
            if (covered == 0)
                continue;

            auto _ = model.resourcesManager->setOnPatch(*patch, ions);
            for (auto& pop : ions)
            {
                auto& domain = pop.domainParticles();
                std::vector<core::Particle<dim>> kept;
                if (covered < all)
                    for (auto const& p : domain)
                        if (!replaced(p.iCell))
                            kept.push_back(p);
                domain.clear();
                for (auto const& p : kept)
                    domain.push_back(p);
            }
        }

        synchronizers_.sync(fine.getLevelNumber());
    }

private:
    static void visit_(auto const& box, auto&& fn, std::array<int, dim> cell = {},
                       std::size_t const d = 0)
    {
        if (d == dim)
            return fn(cell);
        for (cell[d] = box.lower[d]; cell[d] <= box.upper[d]; ++cell[d])
            visit_(box, fn, cell, d + 1);
    }

    std::shared_ptr<IonSyncState<dim>> state_ = std::make_shared<IonSyncState<dim>>();
    SynchronizerPool<ResourcesManagerT> synchronizers_;
};

} // namespace PHARE::amr

#endif
