// draw and shape on one coarse cell: time per ion, what they conserve, how noisy the rest is,
// whether the order of the ions in memory matters. Then hard cases: twins, tiny weights, cold
// cells, all ions at the same place
#include "amr/messengers/ion_redraw.hpp"
#include "core/data/particles/particle.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <map>
#include <random>
#include <string>
#include <vector>
#include <chrono>
#include <cstdio>
#include <cstring>
template<int DIM>
void go(int N)
{
    constexpr int NO = 1 << DIM;
    using P          = PHARE::core::Particle<DIM>;
    std::mt19937_64 g{5};
    std::normal_distribution<double> n;
    std::uniform_real_distribution<double> u;
    int CE = 8;
    PHARE::amr::IonRedraw<DIM> red;
    struct A
    {
        double e[7]{};
        double sec = 0, x = 0;
        double nm = 0;
    };
    std::map<std::string, A> S;
    for (int ce = 0; ce < CE; ++ce)
    {
        std::vector<P> a(N);
        for (int i = 0; i < N; ++i)
        {
            auto& p = a[i];
            bool w  = u(g) < .45;
            for (auto& c : p.iCell)
                c = 2 * 7 + (u(g) < .5);
            for (auto& x : p.delta)
                x = u(g);
            p.weight = u(g) < .5 ? 1 : .4;
            if (w)
                p.v = {-4 + .6 * n(g), .5 + .6 * n(g), .6 * n(g)};
            else
                p.v = {1 + 1.1 * n(g), -4 + 1.5 * n(g), 1.2 * n(g)};
            if (i % 5 == 4)
            {
                p.v      = a[i - 1].v;
                p.weight = a[i - 1].weight;
            }
        }
        // sums: mass, energy, density and flux on nodes ; then T, v3 , u
        auto T = [&](auto const& q) {
            std::array<double, 4 * NO + 4> s{};
            double w = 0, v3   = 0;
            double uu[3]{}, vv = 0;
            for (auto& p : q)
            {
                double e = 0;
                for (int c = 0; c < 3; ++c)
                {
                    e += p.v[c] * p.v[c];
                    uu[c] += p.weight * p.v[c];
                }
                vv += p.weight * e;
                w += p.weight;
                v3 += p.weight * p.v[0] * p.v[0] * p.v[0];
                for (int k = 0; k < NO; ++k)
                {
                    double sh = p.weight;
                    for (int d = 0; d < DIM; ++d)
                    {
                        double r = .5 * ((p.iCell[d] & 1) + p.delta[d]);
                        sh *= (k >> d) & 1 ? r : 1 - r;
                    }
                    s[4 * k] += sh;
                    for (int c = 0; c < 3; ++c)
                        s[4 * k + 1 + c] += sh * p.v[c];
                }
            }
            s[4 * NO]     = vv;
            s[4 * NO + 1] = (vv / w - (uu[0] * uu[0] + uu[1] * uu[1] + uu[2] * uu[2]) / w / w) / 3;
            s[4 * NO + 2] = v3 / w;
            s[4 * NO + 3] = w;
            return s;
        };
        auto ref = T(a);
        auto acc = [&](std::string nm, int R, auto&& f) {
            auto& s = S[nm];
            std::vector<std::vector<P>> o(R);
            auto t0 = std::chrono::steady_clock::now();
            for (int r = 0; r < R; ++r)
                f(r, o[r]);
            s.sec += std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count()
                     / R / N / CE;
            for (int r = 0; r < R; ++r)
            {
                auto t   = T(o[r]);
                double k = 1. / R / CE;
                for (int j = 0; j <= 4 * NO; ++j)
                    s.x = std::max(s.x, std::abs(t[j] - ref[j]) / ref[4 * NO]);
                s.e[0] += k * std::pow(t[4 * NO + 3] / ref[4 * NO + 3] - 1, 2);
                double dn = 0, df = 0;
                for (int j = 0; j < NO; ++j)
                {
                    dn += std::pow(t[4 * j] / ref[4 * j] - 1, 2) / NO;
                    df += std::pow((t[4 * j + 1] - ref[4 * j + 1]) / ref[4 * j], 2) / NO;
                }
                s.e[1] += k * dn;
                s.e[2] += k * df;
                s.e[3] += k * std::pow(t[4 * NO + 1] / ref[4 * NO + 1] - 1, 2);
                s.e[4] += k * std::pow(t[4 * NO + 2] - ref[4 * NO + 2], 2);
                s.e[5] += k * (t[4 * NO + 1] / ref[4 * NO + 1] - 1);
                s.e[6] += k * (t[4 * NO + 2] - ref[4 * NO + 2]);
                s.nm += k * o[r].size();
            }
        };
        auto nw = [&](bool sh) {
            return [&, sh](int r, auto& o) {
                red.clear();
                for (int i = 0; i < N; ++i)
                    red.add(i);
                auto k = [&](auto i, double w) {
                    auto p   = a[i];
                    p.weight = w;
                    o.push_back(p);
                };
                if (sh)
                    red.shape(a, DIM, r * 7919ull + 3, k);
                else
                    red.draw(a, DIM, r * 7919ull + 3, k);
            };
        };
        int R = 1500;
        acc("draw", R, nw(false));
        acc("shape", R, nw(true));
        // memory order must not matter
        auto b = a;
        std::shuffle(b.begin(), b.end(), g);
        for (bool sh : {false, true})
        {
            std::vector<P> o1, o2;
            auto run = [&](auto& q, auto& o) {
                red.clear();
                for (int i = 0; i < N; ++i)
                    red.add(i);
                auto k = [&](auto i, double w) {
                    auto p   = q[i];
                    p.weight = w;
                    o.push_back(p);
                };
                if (sh)
                    red.shape(q, DIM, 77, k);
                else
                    red.draw(q, DIM, 77, k);
            };
            run(a, o1);
            run(b, o2);
            if (!(o1 == o2))
                printf("ORDER MATTERS %d\n", sh);
        }
    }
    printf("%dD, %d fine ions per coarse cell\n", DIM, N);
    for (auto& [k, s] : S)
        printf("  %-11s %7.0f ns/ion  kept %4.0f  worst kept sum %.0e | noise: density %.2f%% flux "
               "%.3f  T %.2f%%  v3 %.3f | mean T %+.2f%% v3 %+.3f\n",
               k.c_str(), s.sec * 1e9, s.nm, s.x, 100 * std::sqrt(s.e[1]), std::sqrt(s.e[2]),
               100 * std::sqrt(s.e[3]), std::sqrt(s.e[4]), 100 * s.e[5], s.e[6]);
}
template<int DIM>
void twins()
{
    using P = PHARE::core::Particle<DIM>;
    std::mt19937_64 g{9};
    std::uniform_real_distribution<double> u;
    std::normal_distribution<double> n;
    PHARE::amr::IonRedraw<DIM> red;
    double worst = 0;
    long k0 = 0, k1 = 0;
    int bad = 0;
    for (int c = 0; c < 4000; ++c)
    {
        int N     = 1 + g() % (c % 2 ? 700 : 60);
        int kinds = 1 + g() % 12;
        std::vector<P> a(N);
        std::vector<std::array<double, 3>> vs(kinds);
        for (auto& v : vs)
            v = {n(g), n(g), n(g)};
        bool samePos = c % 7 == 0;
        for (auto& p : a)
        {
            p.v = c % 3 ? vs[g() % kinds] : std::array<double, 3>{n(g) * 1e-3 - 5, n(g) * 1e-3, 0};
            for (auto& i : p.iCell)
                i = samePos ? 14 : 14 + (g() % 2);
            for (auto& x : p.delta)
                x = samePos ? .25 : u(g);
            p.weight = u(g) < .3 ? 1e-6 : 1;
        }
        std::array<double, 2> m0{}, m1{};
        auto sums = [&](auto& q, auto w) {
            std::vector<double> s(4 * (1 << DIM) + 1);
            for (auto& p : q)
            {
                for (int k = 0; k < (1 << DIM); ++k)
                {
                    double sh = p.weight;
                    for (int d = 0; d < DIM; ++d)
                    {
                        double r = .5 * ((p.iCell[d] & 1) + p.delta[d]);
                        sh *= (k >> d) & 1 ? r : 1 - r;
                    }
                    s[4 * k] += sh;
                    for (int e = 0; e < 3; ++e)
                        s[4 * k + 1 + e] += sh * p.v[e];
                }
                for (double v : p.v)
                    s.back() += p.weight * v * v;
            }
            return s;
        };
        for (bool sh : {false, true})
        {
            std::vector<P> o;
            red.clear();
            for (int i = 0; i < N; ++i)
                red.add(i);
            auto keep = [&](auto i, double w) {
                auto p   = a.at(i);
                p.weight = w;
                if (!(w > 0) || !std::isfinite(w))
                    ++bad;
                o.push_back(p);
            };
            if (sh)
                red.shape(a, DIM, c, keep);
            else
                red.draw(a, DIM, c, keep);
            double ma = 0, mb = 0;
            for (auto& p : a)
                ma += p.weight;
            for (auto& p : o)
                mb += p.weight;
            if (std::abs(ma - mb) > 1e-8 * ma)
                ++bad;
            if (sh)
            {
                auto s = sums(a, 0), t = sums(o, 0);
                for (std::size_t j = 0; j < s.size(); ++j)
                    worst = std::max(worst, std::abs(s[j] - t[j]) / (ma * 30));
                k0 += N;
                k1 += o.size();
            }
        }
    }
    printf(
        "%dD twins, tiny weights, cold or tiny cells: wrong %d, worst kept sum %.0e, kept %.2f\n",
        DIM, bad, worst, double(k1) / k0);
}
int main()
{
    twins<1>();
    twins<2>();
    twins<3>();
    go<1>(200);
    go<2>(200);
    go<2>(400);
    go<3>(800);
}
