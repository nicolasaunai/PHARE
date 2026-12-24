#ifndef PHARE_ION_SYNCHRONIZER_HPP
#define PHARE_ION_SYNCHRONIZER_HPP

// STUDY PROTOTYPE, single MPI rank only.
//
// Replaces the domain ions of a coarse level that lie under the next finer level by ions built
// from the fine ones, each time the fine level has caught up with the coarse one.
//
// Configured by environment variables, inactive by default:
//   PHARE_ION_SYNC        none | random | pair | merge2 | merge4 | cell | node | exact | maxwell |
//   copy PHARE_ION_SYNC_BAND   n > 0 : only the coarse cells within n cells of the level border
//   PHARE_ION_SYNC_EVERY  k     : once every k synchronizations
//   PHARE_ION_SYNC_SEED

#include "core/utilities/box/box.hpp"
#include "mpi/mpi_utils.hpp"
#include "core/data/particles/particle.hpp"
#include "amr/resources_manager/amr_utils.hpp"

#include <map>
#include <cmath>
#include <array>
#include <random>
#include <string>
#include <vector>
#include <cstdlib>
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

    IonCoarsener(std::string mode, std::size_t seed)
        : mode_{std::move(mode)}
        , rng_{seed}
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

    // cells hold fine ions already expressed on the coarse mesh
    void operator()(Cells& cells)
    {
        if (mode_ == "copy")
            return;
        Cells const fine = mode_ == "node" ? cells : Cells{};

        for (auto& [_, ions] : cells)
        {
            if (mode_ == "random")
                random_(ions);
            else if (mode_ == "pair" or mode_ == "node")
                pair_(ions);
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

    // keep one ion in two, twice as heavy. Moments are right on average only
    void random_(Particles& ions)
    {
        Particles out;
        for (auto& p : ions)
            if (uniform_() < 0.5)
            {
                p.weight *= 2;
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
    std::mt19937_64 rng_;
    std::uniform_real_distribution<double> uniform01_{0, 1};
};


template<typename HybridModel, std::size_t dim>
class IonSynchronizer
{
    using Coarsener = IonCoarsener<dim>;
    using Cell      = typename Coarsener::Cell;

    static std::string env_(char const* name, std::string const& fallback)
    {
        auto const* value = std::getenv(name);
        return value ? value : fallback;
    }

public:
    bool active() const { return mode_ != "none"; }

    template<typename Level>
    void operator()(HybridModel& model, Level& fine, Level& coarse)
    {
        if (!active() or (++count_ % every_) != 0)
            return;
        if (mpi::size() > 1)
            throw std::runtime_error("PHARE_ION_SYNC works on one MPI rank only");

        auto& ions = model.state.ions;
        auto& rm   = *model.resourcesManager;

        std::vector<core::Box<int, dim>> covered;
        for (auto const& patch : fine)
        {
            auto box = phare_box_from<dim>(patch->getBox());
            for (std::size_t d = 0; d < dim; ++d)
            {
                box.lower[d] = box.lower[d] / 2;
                box.upper[d] = box.upper[d] / 2;
            }
            covered.push_back(box);
        }
        auto under = [&](Cell const& cell) {
            return std::any_of(covered.begin(), covered.end(),
                               [&](auto const& box) { return isIn(core::Point{cell}, box); });
        };
        auto replaced = [&](Cell const& cell) {
            if (!under(cell))
                return false;
            if (band_ <= 0)
                return true;
            for (std::size_t d = 0; d < dim; ++d)
                for (int s : {-band_, band_})
                {
                    auto away = cell;
                    away[d] += s;
                    if (!under(away))
                        return true;
                }
            return false;
        };

        std::vector<typename Coarsener::Cells> drawn(ions.size());
        for (auto& patch : fine)
        {
            auto _        = rm.setOnPatch(*patch, ions);
            std::size_t i = 0;
            for (auto& pop : ions)
            {
                for (auto const& p : pop.domainParticles())
                    if (auto const c = Coarsener::toCoarseMesh(p); replaced(c.iCell))
                        drawn[i][c.iCell].push_back(c);
                ++i;
            }
        }
        for (auto& cells : drawn)
            coarsen_(cells);

        for (auto& patch : coarse)
        {
            auto _         = rm.setOnPatch(*patch, ions);
            auto const box = phare_box_from<dim>(patch->getBox());
            std::size_t i  = 0;
            for (auto& pop : ions)
            {
                auto& domain = pop.domainParticles();
                std::vector<core::Particle<dim>> kept;
                for (auto const& p : domain)
                    if (!replaced(p.iCell))
                        kept.push_back(p);
                domain.clear();
                for (auto const& p : kept)
                    domain.push_back(p);
                for (auto const& [cell, inCell] : drawn[i])
                    if (isIn(core::Point{cell}, box))
                        for (auto const& p : inCell)
                            domain.push_back(p);
                ++i;
            }
        }
    }

private:
    std::string mode_ = env_("PHARE_ION_SYNC", "none");
    int band_         = std::stoi(env_("PHARE_ION_SYNC_BAND", "0"));
    int every_        = std::stoi(env_("PHARE_ION_SYNC_EVERY", "1"));
    long count_       = 0;
    Coarsener coarsen_{mode_, std::stoul(env_("PHARE_ION_SYNC_SEED", "1"))};
};

} // namespace PHARE::amr

#endif
