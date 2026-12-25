#ifndef PHARE_ION_SYNCHRONIZER_HPP
#define PHARE_ION_SYNCHRONIZER_HPP

// STUDY PROTOTYPE, inactive by default.
//
// Replaces the domain ions of a coarse level that lie under the next finer level by ions built
// from the fine ones, each time the fine level has caught up with the coarse one.
//
// Configured by environment variables:
//   PHARE_ION_SYNC        none | draw | shape (ion_redraw.hpp), or for comparison
//                         random | pair | merge2 | merge4 | cell | node | exact | maxwell | copy
//   PHARE_ION_SYNC_ROUNDS n     : random, pair, draw, shape keep one ion in 2^n
//                                 (default: dimension)
//   PHARE_ION_SYNC_BAND   n > 0 : only the coarse cells within n cells of the level border. The
//                                 others are redrawn when a regrid exposes them. 0: all cells
//   PHARE_ION_SYNC_EVERY  k     : once every k synchronizations of each level
//   PHARE_ION_SYNC_LOG    1     : print the levels and the ion counts of each redraw
//   PHARE_ION_SYNC_SEED

#include "core/utilities/box/box.hpp"
#include "core/data/particles/particle.hpp"
#include "amr/resources_manager/amr_utils.hpp"
#include "amr/data/particles/particles_data.hpp"
#include "amr/data/particles/particles_variable_fill_pattern.hpp"
#include "ion_redraw.hpp"
#include "synchronizer_pool.hpp"

#include <SAMRAI/hier/CoarsenOperator.h>

#include <map>
#include <span>
#include <cmath>
#include <array>
#include <tuple>
#include <memory>
#include <optional>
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
            else if (mode_ == "pair" or mode_ == "node")
                pairs_(ions);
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


// true or false for each cell of a box
template<std::size_t dim>
class CellMask
{
public:
    using Cell = std::array<int, dim>;
    using Box  = core::Box<int, dim>;

    explicit CellMask(Box const& box)
        : box_{box}
    {
        std::size_t size = 1;
        for (std::size_t d = dim; d-- > 0;)
        {
            stride_[d] = size;
            size *= box.upper[d] - box.lower[d] + 1;
        }
        in_.resize(size, 0);
    }

    bool operator()(Cell const& cell) const { return in_[at_(cell)]; }
    char& operator[](Cell const& cell) { return in_[at_(cell)]; }
    Box const& box() const { return box_; }

    // calls fn(cell) for the cells of the box where the mask is true
    void forEach(auto&& fn) const
    {
        std::size_t i = 0;
        visit(box_, [&](Cell const& cell) {
            if (in_[i++])
                fn(cell);
        });
    }

    void add(Box const& other)
    {
        if (auto const common = box_ * other)
            visit(*common, [&](Cell const& cell) { (*this)[cell] = 1; });
    }

    // leaves true only the cells with nothing but true cells within n cells, corners included.
    // The outermost n cells of the box are not meaningful after that
    void erode(int const n)
    {
        std::vector<char> next;
        for (std::size_t d = 0; d < dim; ++d)
        {
            next = in_;
            for (int shift = 1; shift <= n; ++shift)
            {
                std::size_t const s = shift * stride_[d];
                for (std::size_t i = 0; i + s < in_.size(); ++i)
                {
                    next[i] &= in_[i + s];
                    next[i + s] &= in_[i];
                }
            }
            std::swap(in_, next);
        }
    }

    // calls fn(cell) for all the cells of a box, last dimension first
    static void visit(Box const& box, auto&& fn, Cell cell = {}, std::size_t const d = 0)
    {
        for (cell[d] = box.lower[d]; cell[d] <= box.upper[d]; ++cell[d])
            if (d + 1 == dim)
                fn(cell);
            else
                visit(box, fn, cell, d + 1);
    }

private:
    std::size_t at_(Cell const& cell) const
    {
        std::size_t i = 0;
        for (std::size_t d = 0; d < dim; ++d)
            i += (cell[d] - box_.lower[d]) * stride_[d];
        return i;
    }

    Box box_;
    std::array<std::size_t, dim> stride_;
    std::vector<char> in_;
};


// what the redraw operators of all populations share, set before each synchronization
template<std::size_t dim>
struct IonSyncState
{
    using Mask = CellMask<dim>;
    using Cell = typename Mask::Cell;
    using Box  = typename Mask::Box;

    static std::string env(char const* name, std::string const& fallback)
    {
        auto const* value = std::getenv(name);
        return value ? value : fallback;
    }

    std::string mode   = env("PHARE_ION_SYNC", "none");
    int band           = std::stoi(env("PHARE_ION_SYNC_BAND", "4"));
    int every          = std::stoi(env("PHARE_ION_SYNC_EVERY", "1"));
    bool log           = env("PHARE_ION_SYNC_LOG", "0") == "1";
    std::uint64_t seed = std::stoul(env("PHARE_ION_SYNC_SEED", "1"));
    std::size_t rounds = std::stoul(env("PHARE_ION_SYNC_ROUNDS", std::to_string(dim)));

    std::map<int, std::uint64_t> count; // synchronizations of each coarse level
    std::uint64_t time = 0;             // seeds the draws, so that a restarted run is the same

    // the patches of a level, of all ranks, on the mesh of the next coarser one. Has their
    // periodic images, and what lies outside of a domain that is not periodic
    using Cover = std::vector<Box>;
    std::map<int, Cover> covers; // by coarse level

    // which of the covered cells have their ions replaced
    enum class Where {
        nearBorder, // the only ones whose ions act on the rest of the level before the next time
        exposed,    // those a regrid is about to uncover, or to leave near the border
        everywhere
    };
    Where where = Where::nearBorder;
    Cover next; // for `exposed`, the cover after the regrid

    static Mask covered(Cover const& cover, Box const& box)
    {
        Mask mask{box};
        for (auto const& b : cover)
            mask.add(b);
        return mask;
    }

    // the cells of a box deeper than `band` in the cover
    Mask deep(Cover const& cover, Box const& box) const
    {
        auto larger = box;
        for (std::size_t d = 0; d < dim; ++d)
        {
            larger.lower[d] -= band;
            larger.upper[d] += band;
        }
        auto wide = covered(cover, larger);
        wide.erode(band);
        Mask mask{box};
        Mask::visit(box, [&](Cell const& cell) { mask[cell] = wide(cell); });
        return mask;
    }

    // the cells redrawn at each synchronization of a coarse level with the next finer one
    Mask nearBorder(int const coarse, Box const& box) const
    {
        auto const& cover = covers.at(coarse);
        auto mask         = covered(cover, box);
        if (band <= 0)
            return mask;
        auto const inside = deep(cover, box);

        // this level is itself the fine one of the next pair of levels: the ions it will give
        // have to be right too
        std::optional<Mask> below;
        if (covers.count(coarse - 1))
            below = nearBorder(coarse - 1, coarsened(box));

        Mask::visit(box, [&](Cell const& cell) {
            auto& m = mask[cell];
            m       = m and (!inside(cell) or (below and (*below)(coarsened(cell))));
        });
        return mask;
    }

    // tells which cells of a box of a coarse level have their ions replaced
    Mask replacedIn(int const coarse, Box const& box) const
    {
        if (where == Where::nearBorder)
            return nearBorder(coarse, box);
        auto mask = covered(covers.at(coarse), box);
        if (where == Where::everywhere)
            return mask;
        auto const inside = deep(next, box);
        std::optional<Mask> fresh;
        if (every == 1)
            fresh = nearBorder(coarse, box);
        Mask::visit(box, [&](Cell const& cell) {
            auto& m = mask[cell];
            m       = m and !inside(cell) and !(fresh and (*fresh)(cell));
        });
        return mask;
    }

    static int coarsened(int const i) { return i >= 0 ? i / 2 : (i - 1) / 2; }
    static Cell coarsened(Cell cell)
    {
        for (auto& c : cell)
            c = coarsened(c);
        return cell;
    }
    static Box coarsened(Box box)
    {
        for (std::size_t d = 0; d < dim; ++d)
        {
            box.lower[d] = coarsened(box.lower[d]);
            box.upper[d] = coarsened(box.upper[d]);
        }
        return box;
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
        auto const replaced = state_->replacedIn(level - 1, box);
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
        if (state_->mode == "draw" or state_->mode == "shape")
            nFine = redraw_(from, to, replaced, seedOf);
        else
        {
            typename Coarsener::Cells cells;
            for (auto const& p : from)
                if (auto const c = Coarsener::toCoarseMesh(p);
                    isIn(core::Point{c.iCell}, box) and replaced(c.iCell))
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
    // Returns the number of fine ions read
    std::size_t redraw_(auto const& from, auto& to, auto const& replaced, auto const& seedOf) const
    {
        using Cell = typename State::Cell;

        std::size_t nFine    = 0;
        auto const fineCells = [](Cell const& coarse, auto&& fn) {
            for (std::size_t child = 0; child < (std::size_t{1} << dim); ++child)
            {
                Cell cell;
                for (std::size_t d = 0; d < dim; ++d)
                    cell[d] = 2 * coarse[d] + ((child >> d) & 1);
                fn(cell);
            }
        };
        replaced.forEach([&](Cell const& cell) {
            fineCells(cell, [&](Cell const& c) { nFine += from.nbr_particles_in(c); });
        });
        to.reserve(nFine >> (state_->rounds > 0 ? state_->rounds - 1 : 0));

        IonRedraw<dim> redraw;
        bool const shape = state_->mode == "shape";
        replaced.forEach([&](Cell const& cell) {
            redraw.clear();
            fineCells(cell, [&](Cell const& c) {
                for (auto const index : from.indexes_in(c))
                    redraw.add(index);
            });
            auto const keep = [&](std::size_t const index, double const weight) {
                auto p   = from[index];
                p.weight = weight;
                to.push_back(Coarsener::toCoarseMesh(p));
            };
            if (shape)
                redraw.shape(from, state_->rounds, seedOf(cell), keep);
            else
                redraw.draw(from, state_->rounds, seedOf(cell), keep);
        });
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
    using State             = IonSyncState<dim>;
    using Where             = typename State::Where;
    using Box               = typename State::Box;
    using Cell              = typename State::Cell;
    using LevelPtr          = std::shared_ptr<SAMRAI::hier::PatchLevel>;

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

    void registerLevel(auto const& hierarchy, LevelPtr const& level)
    {
        if (!active())
            return;
        synchronizers_.registerLevel(hierarchy, level);
        auto const fine          = level->getLevelNumber();
        levels_[fine]            = {level, hierarchy->getPatchLevel(fine - 1)};
        state_->covers[fine - 1] = coverOf_(*level);
    }

    void forgetLevel(int const levelNumber)
    {
        synchronizers_.removeLevel(levelNumber);
        if (auto const it = levels_.find(levelNumber); it != levels_.end())
        {
            state_->covers.erase(levelNumber - 1);
            levels_.erase(it);
        }
    }

    // at the end of a step, when the fine level has caught up with the coarse one
    void operator()(HybridModel& model, int const fine, double const time)
    {
        // each level has its own count
        if (!active() or ++state_->count[fine - 1] % state_->every != 0)
            return;
        redraw_(model, fine, Where::nearBorder, time);
    }

    // The schedules of the old level are gone when a new one takes its place. To call before the
    // new level reads the coarse ions, old and new being in place at the same time
    void beforeRegrid(HybridModel& model, auto const& hierarchy, LevelPtr const& oldLevel,
                      LevelPtr const& newLevel, double const time)
    {
        auto const fine = oldLevel->getLevelNumber();
        if (!active() or fine == 0 or state_->band <= 0)
            return;
        state_->covers[fine - 1]  = coverOf_(*oldLevel);
        state_->next              = coverOf_(*newLevel);
        state_->where             = Where::exposed;
        auto const [any, onFiner] = exposes_(*oldLevel);
        if (any)
        {
            if (onFiner)
                refreshAbove_(model, fine, time);
            registerLevel(hierarchy, oldLevel);
            redraw_(model, fine, Where::exposed, time);
        }
        forgetLevel(fine); // the new one is registered once the hierarchy is complete
    }

    // A level is about to disappear and is not replaced
    void beforeRemoval(auto const& hierarchy, int const levelNumber)
    {
        auto const it = levels_.find(levelNumber);
        if (it != levels_.end() and model_ and state_->band > 0)
        {
            refreshAbove_(*model_, levelNumber, std::nullopt);
            if (auto const level = it->second.first;
                it->second.second != hierarchy->getPatchLevel(levelNumber - 1))
                registerLevel(hierarchy, level); // the coarser level was replaced too
            redraw_(*model_, levelNumber, Where::everywhere, std::nullopt);
        }
        forgetLevel(levelNumber);
    }

private:
    // brings up to date all the ions of a level and of those above it
    void refreshAbove_(HybridModel& model, int const levelNumber, std::optional<double> const time)
    {
        for (auto it = levels_.rbegin(); it != levels_.rend() and it->first > levelNumber; ++it)
            redraw_(model, it->first, Where::everywhere, time);
    }

    void redraw_(HybridModel& model, int const fine, Where const where,
                 std::optional<double> const time)
    {
        model_ = &model;
        if (time) // rounded, the last digits may change on restart
            state_->time = static_cast<std::uint64_t>(std::llround(*time * 1e9));
        state_->where = where;

        // the schedule adds ions to the coarse patches, the previous ones have to go first
        auto& ions = model.state.ions;
        std::vector<Cell> cells;
        for (auto& patch : *levels_.at(fine).second)
        {
            auto const box    = phare_box_from<dim>(patch->getBox());
            auto const& cover = state_->covers.at(fine - 1);
            if (std::none_of(cover.begin(), cover.end(),
                             [&](auto const& b) { return bool{b * box}; }))
                continue;
            cells.clear();
            state_->replacedIn(fine - 1, box).forEach([&](Cell const& cell) {
                cells.push_back(cell);
            });
            if (cells.empty())
                continue;

            auto _ = model.resourcesManager->setOnPatch(*patch, ions);
            for (auto& pop : ions)
                pop.domainParticles().erase_in(cells);
        }
        synchronizers_.sync(fine);
    }

    // whether some cells are exposed, and whether some of these are under yet another level
    std::pair<bool, bool> exposes_(SAMRAI::hier::PatchLevel const& oldLevel) const
    {
        auto const coarse = oldLevel.getLevelNumber() - 1;
        auto const above  = state_->covers.find(coarse + 1);
        bool any = false, onFiner = false;
        for (auto const& samraiBox : oldLevel.getBoxes()) // all ranks have the same answer
        {
            auto const box  = State::coarsened(phare_box_from<dim>(samraiBox));
            auto const mask = state_->replacedIn(coarse, box);
            mask.forEach([&](Cell const&) { any = true; });
            if (any and above != state_->covers.end())
                for (auto const& finer : above->second)
                    if (auto const common = State::coarsened(finer) * box)
                        CellMask<dim>::visit(*common, [&](Cell const& c) { onFiner |= mask(c); });
        }
        return {any, onFiner};
    }

    static typename State::Cover coverOf_(SAMRAI::hier::PatchLevel const& level)
    {
        auto const& geometry = *level.getGridGeometry();
        auto const domain    = State::coarsened(
            phare_box_from<dim>(level.getPhysicalDomainArray()[0].getBoundingBox()));
        auto const ratio    = level.getRatioToLevelZero();
        auto const periodic = geometry.getPeriodicShift(ratio);

        typename State::Cover cover;
        for (auto const& samraiBox : level.getBoxes())
            cover.push_back(State::coarsened(phare_box_from<dim>(samraiBox)));

        constexpr int far = 1 << 28;
        for (std::size_t d = 0; d < dim; ++d)
        {
            int const n = domain.upper[d] - domain.lower[d] + 1;
            if (periodic[d] > 0)
            {
                std::size_t const size = cover.size();
                for (std::size_t i = 0; i < size; ++i)
                    for (int const shift : {-n, n})
                    {
                        auto image = cover[i];
                        image.lower[d] += shift;
                        image.upper[d] += shift;
                        // only those near the domain can matter
                        if (image.upper[d] >= domain.lower[d] - margin
                            and image.lower[d] <= domain.upper[d] + margin)
                            cover.push_back(image);
                    }
            }
            else
            {
                Box outside = domain;
                for (std::size_t e = 0; e < dim; ++e)
                    outside.lower[e] = -far, outside.upper[e] = far;
                auto left = outside, right = outside;
                left.upper[d]  = domain.lower[d] - 1;
                right.lower[d] = domain.upper[d] + 1;
                cover.push_back(left);
                cover.push_back(right);
            }
        }
        return cover;
    }

    static constexpr int margin = 64; // more than any band

    std::shared_ptr<State> state_ = std::make_shared<State>();
    SynchronizerPool<ResourcesManagerT> synchronizers_;
    HybridModel* model_ = nullptr;                        // known from the first synchronization
    std::map<int, std::pair<LevelPtr, LevelPtr>> levels_; // fine and coarse, by fine level number
};

} // namespace PHARE::amr

#endif
