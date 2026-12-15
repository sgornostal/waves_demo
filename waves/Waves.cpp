//
// Standing waves on a string with fixed ends, and operations on them.
//

#include "Waves.h"

#include <algorithm>
#include <cmath>

namespace waves {
    namespace {
        double xAt(const int i, const int N) { return static_cast<double>(i) / (N - 1); }

        template<class F>
        Samples zip(const Samples &a, const Samples &b, F f) {
            Samples r(a.size());
            for (size_t i = 0; i < a.size(); i++) r[i] = f(a[i], b[i]);
            return r;
        }
    }

    Samples Mode::sample(const double t, const int N) const {
        Samples s(N);
        const double time = amp * std::cos(n * OMEGA1 * t + phase);
        for (int i = 0; i < N; i++) s[i] = std::sin(n * kPi * xAt(i, N)) * time;
        return s;
    }

    Samples add(const Samples &a, const Samples &b) { return zip(a, b, [](double p, double q) { return p + q; }); }
    Samples sub(const Samples &a, const Samples &b) { return zip(a, b, [](double p, double q) { return p - q; }); }
    Samples mul(const Samples &a, const Samples &b) { return zip(a, b, [](double p, double q) { return p * q; }); }

    Samples scale(const Samples &a, const double s) {
        Samples r(a);
        for (auto &v: r) v *= s;
        return r;
    }

    Samples square(const Samples &a) { return mul(a, a); }

    Samples travelling(const int n, const double amp, const double phase, const int dir, const double t, const int N) {
        Samples s(N);
        for (int i = 0; i < N; i++) s[i] = amp * std::sin(n * kPi * xAt(i, N) - dir * n * OMEGA1 * t + phase);
        return s;
    }

    double project(const Samples &a, const int n) {
        const int N = static_cast<int>(a.size());
        const double dx = 1.0 / (N - 1);
        double sum = 0;
        for (int i = 0; i < N; i++) {
            const double w = (i == 0 || i == N - 1) ? 0.5 : 1.0; // trapezoid
            sum += w * a[i] * std::sin(n * kPi * xAt(i, N));
        }
        return 2.0 * sum * dx;
    }

    Samples synth(const std::vector<double> &b, const int N) {
        Samples s(N, 0.0);
        for (size_t k = 0; k < b.size(); k++)
            for (int i = 0; i < N; i++) s[i] += b[k] * std::sin((k + 1) * kPi * xAt(i, N));
        return s;
    }

    Samples pluck(const double p, const double h, const int N) {
        Samples s(N);
        for (int i = 0; i < N; i++) {
            const double x = xAt(i, N);
            s[i] = x <= p ? h * x / p : h * (1 - x) / (1 - p);
        }
        return s;
    }

    void NodeTracker::reset(const int N) { maxAbs.assign(N, 0.0); }

    void NodeTracker::push(const Samples &a) {
        if (maxAbs.size() != a.size()) reset(static_cast<int>(a.size()));
        for (size_t i = 0; i < a.size(); i++) maxAbs[i] = std::max(std::abs(a[i]), maxAbs[i] * 0.997);
    }

    double NodeTracker::maxAll() const {
        double m = 0;
        for (const double v: maxAbs) m = std::max(m, v);
        return m;
    }

    std::vector<double> NodeTracker::fixedPoints(const double rel) const {
        std::vector<double> out;
        const double top = maxAll();
        if (top < 1e-9) return out; // flat: everything is fixed (fully cancelled)
        const int N = static_cast<int>(maxAbs.size());
        const double cut = rel * top;
        // local minima of the envelope that stay near zero
        for (int i = 0; i < N; i++) {
            if (maxAbs[i] > cut) continue;
            const double l = i > 0 ? maxAbs[i - 1] : 1e18, r = i < N - 1 ? maxAbs[i + 1] : 1e18;
            if (maxAbs[i] <= l && maxAbs[i] <= r) {
                const double x = xAt(i, N);
                if (out.empty() || x - out.back() > 1.5 / (N - 1)) out.push_back(x);
            }
        }
        return out;
    }
}
