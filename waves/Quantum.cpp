//
// Quantum particle in a box. See Quantum.h.
//

#include "Quantum.h"

#include <algorithm>
#include <cmath>

namespace waves::quantum {
    namespace {
        const double SQRT2 = std::sqrt(2.0);

        double xAt(const int i, const int N) { return static_cast<double>(i) / (N - 1); }

        // basis table phi_n(x_i), cached per N
        const std::vector<double> &basis(const int N) {
            static int cachedN = -1;
            static std::vector<double> table;
            if (cachedN != N) {
                table.assign(static_cast<size_t>(NMODES) * N, 0.0);
                for (int k = 0; k < NMODES; k++)
                    for (int i = 0; i < N; i++)
                        table[static_cast<size_t>(k) * N + i] = SQRT2 * std::sin((k + 1) * kPi * xAt(i, N));
                cachedN = N;
            }
            return table;
        }

        double trapW(const int i, const int N) { return (i == 0 || i == N - 1) ? 0.5 : 1.0; }
    }

    double energy(const int n) { return E1 * n * n; }

    State level(const int n) {
        State s;
        s.c[std::clamp(n, 1, NMODES) - 1] = 1.0;
        return s;
    }

    State mix(const int n, const int m) {
        if (n == m) return level(n);
        State s;
        s.c[std::clamp(n, 1, NMODES) - 1] = 1.0 / SQRT2;
        s.c[std::clamp(m, 1, NMODES) - 1] = 1.0 / SQRT2;
        return s;
    }

    State packet(const double x0, const double sigma, const double k0) {
        constexpr int N = 2001;
        CSamples psi(N);
        for (int i = 0; i < N; i++) {
            const double x = xAt(i, N), d = x - x0;
            psi[i] = std::exp(-d * d / (4 * sigma * sigma)) * std::exp(cd(0, k0 * x));
        }
        return fromShape(psi);
    }

    State fromShape(const CSamples &psi) {
        const int N = static_cast<int>(psi.size());
        const auto &B = basis(N);
        const double dx = 1.0 / (N - 1);
        State s;
        for (int k = 0; k < NMODES; k++) {
            cd sum = 0;
            for (int i = 0; i < N; i++) sum += trapW(i, N) * B[static_cast<size_t>(k) * N + i] * psi[i];
            s.c[k] = sum * dx;
        }
        normalize(s);
        return s;
    }

    void normalize(State &s) {
        double n = 0;
        for (const cd &c: s.c) n += std::norm(c);
        if (n <= 0) return;
        const double f = 1.0 / std::sqrt(n);
        for (cd &c: s.c) c *= f;
    }

    void evolve(State &s, const double dt) {
        for (int k = 0; k < NMODES; k++)
            if (s.c[k] != 0.0) s.c[k] *= std::exp(cd(0, -energy(k + 1) * dt));
    }

    CSamples sample(const State &s, const int N) {
        const auto &B = basis(N);
        CSamples psi(N, 0.0);
        for (int k = 0; k < NMODES; k++) {
            const cd c = s.c[k];
            if (std::norm(c) < 1e-14) continue;
            const double *row = &B[static_cast<size_t>(k) * N];
            for (int i = 0; i < N; i++) psi[i] += c * row[i];
        }
        return psi;
    }

    Samples density(const CSamples &psi) {
        Samples r(psi.size());
        for (size_t i = 0; i < psi.size(); i++) r[i] = std::norm(psi[i]);
        return r;
    }

    Samples magnitude(const CSamples &psi) {
        Samples r(psi.size());
        for (size_t i = 0; i < psi.size(); i++) r[i] = std::abs(psi[i]);
        return r;
    }

    std::vector<double> levelProbs(const State &s) {
        std::vector<double> p(NMODES);
        double total = 0;
        for (int k = 0; k < NMODES; k++) total += p[k] = std::norm(s.c[k]);
        if (total > 0) for (double &v: p) v /= total;
        return p;
    }

    double overlap(const State &a, const State &b) {
        cd sum = 0;
        for (int k = 0; k < NMODES; k++) sum += std::conj(a.c[k]) * b.c[k];
        return std::abs(sum);
    }

    Stats stats(const State &s) {
        Stats st{};
        double p2 = 0;
        for (int k = 0; k < NMODES; k++) {
            const double w = std::norm(s.c[k]), kn = (k + 1) * kPi;
            st.norm += w;
            st.E += w * energy(k + 1);
            p2 += w * kn * kn; // <p^2> exactly: each level is a standing wave with |p| = n pi
        }
        if (st.norm <= 0) return st;
        constexpr int N = 801;
        const CSamples psi = sample(s, N);
        const double dx = 1.0 / (N - 1);
        double x1 = 0, x2 = 0, p1 = 0;
        for (int i = 0; i < N; i++) {
            const double w = trapW(i, N) * std::norm(psi[i]) * dx, x = xAt(i, N);
            x1 += w * x;
            x2 += w * x * x;
            if (i > 0 && i < N - 1) {
                const cd d = (psi[i + 1] - psi[i - 1]) / (2 * dx);
                p1 += (std::conj(psi[i]) * d).imag() * dx; // <p> = integral psi* (-i d/dx) psi
            }
        }
        st.E /= st.norm;
        st.x = x1 / st.norm;
        st.dx = std::sqrt(std::max(0.0, x2 / st.norm - st.x * st.x));
        st.p = p1 / st.norm;
        st.dp = std::sqrt(std::max(0.0, p2 / st.norm - st.p * st.p));
        return st;
    }

    int measureEnergy(State &s, std::mt19937 &rng) {
        const auto p = levelProbs(s);
        std::discrete_distribution<int> pick(p.begin(), p.end());
        const int n = pick(rng) + 1;
        s = level(n);
        return n;
    }

    std::vector<double> drawPositions(const State &s, std::mt19937 &rng, const int count) {
        constexpr int N = 1001;
        const Samples d = density(sample(s, N));
        std::vector<double> w(N);
        for (int i = 0; i < N; i++) w[i] = trapW(i, N) * d[i];
        std::discrete_distribution<int> pick(w.begin(), w.end());
        std::uniform_real_distribution<double> jitter(-0.5, 0.5);
        std::vector<double> out(count);
        for (double &x: out) x = std::clamp(xAt(pick(rng), N) + jitter(rng) / (N - 1), 0.0, 1.0);
        return out;
    }

    std::vector<int> drawEnergies(const State &s, std::mt19937 &rng, const int count) {
        const auto p = levelProbs(s);
        std::discrete_distribution<int> pick(p.begin(), p.end());
        std::vector<int> out(count);
        for (int &n: out) n = pick(rng) + 1;
        return out;
    }

    double measurePosition(State &s, std::mt19937 &rng, const double width) {
        const double x = drawPositions(s, rng, 1)[0];
        s = packet(x, width, 0);
        return x;
    }
}
