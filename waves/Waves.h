//
// Standing waves on a string with fixed ends, and operations on them.
// Pure math, no graphics: x in [0, 1], waves sampled on N points (ends included).
//

#ifndef DEMO_ENGINE_WAVES_H
#define DEMO_ENGINE_WAVES_H

#include <vector>

namespace waves {
    constexpr double kPi = 3.14159265358979323846;
    constexpr double OMEGA1 = 0.04; // angular frequency of mode 1 (rad per frame); mode n has n * OMEGA1

    using Samples = std::vector<double>;

    // Standing mode n:  psi(x, t) = amp * sin(n pi x) * cos(n OMEGA1 t + phase)
    // Fixed points (nodes) at x = k / n, k = 0..n  ->  n + 1 of them.
    struct Mode {
        int n = 1;
        double amp = 1.0;
        double phase = 0.0;

        Samples sample(double t, int N) const;
    };

    // Pointwise operations.
    Samples add(const Samples &a, const Samples &b);
    Samples sub(const Samples &a, const Samples &b);
    Samples mul(const Samples &a, const Samples &b);
    Samples scale(const Samples &a, double s);
    Samples square(const Samples &a); // intensity |psi|^2

    // Travelling wave  amp * sin(n pi x - dir * n OMEGA1 t + phase), dir = +1 right, -1 left.
    // A standing mode is half a right-mover plus half a left-mover.
    Samples travelling(int n, double amp, double phase, int dir, double t, int N);

    // Fourier sine coefficient: b_n = 2 * integral_0^1 psi(x) sin(n pi x) dx  ("how much of mode n").
    double project(const Samples &a, int n);

    // Rebuild a shape from coefficients b_1..b_K:  sum b_n sin(n pi x).
    Samples synth(const std::vector<double> &b, int N);

    // Plucked string: triangle with peak height h at x = p.
    Samples pluck(double p, double h, int N);

    // Tracks max |psi| at every x over time; points that never move are the fixed points.
    class NodeTracker {
    public:
        void reset(int N);
        void push(const Samples &a); // slowly forgets, so a changed wave re-detects within a few periods
        std::vector<double> fixedPoints(double rel = 0.03) const; // x positions, ends included
        double maxAll() const;
        const Samples &envelope() const { return maxAbs; }

    private:
        Samples maxAbs;
    };
}

#endif //DEMO_ENGINE_WAVES_H
