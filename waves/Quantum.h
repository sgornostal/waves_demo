//
// Quantum particle in a box: the same string with fixed ends, but the wave is a complex wave function.
// Units: hbar = 1, box x in [0, 1], time in ticks. Pure math, no graphics.
//
//   levels:     phi_n(x) = sqrt(2) sin(n pi x),  E_n = n^2 E1        (string had n * omega, box has n^2)
//   state:      psi(x, t) = sum_n c_n e^(-i E_n t) phi_n(x)          (complex amplitudes c_n)
//   Born rule:  |psi(x)|^2 = probability density of finding it at x,  |c_n|^2 = probability of level n
//

#ifndef DEMO_ENGINE_QUANTUM_H
#define DEMO_ENGINE_QUANTUM_H

#include <complex>
#include <random>
#include <vector>

#include "Waves.h"

namespace waves::quantum {
    using cd = std::complex<double>;
    using CSamples = std::vector<cd>;

    constexpr int NMODES = 80;                 // levels kept (n = 1..NMODES)
    constexpr double T_REV = 1200;             // revival time in ticks: every level's clock is back at start
    constexpr double E1 = 2 * kPi / T_REV;     // ground-state energy (= its clock speed, rad per tick)

    double energy(int n); // E_n = n^2 E1

    // c[k] = amplitude of level n = k + 1
    struct State {
        std::vector<cd> c = std::vector<cd>(NMODES, 0.0);
    };

    State level(int n);                                  // one energy level (stationary state)
    State mix(int n, int m);                             // (|n> + |m>) / sqrt 2
    State packet(double x0, double sigma, double k0);    // Gaussian bump at x0, width sigma, momentum k0
    State fromShape(const CSamples &psi);                // project any shape on the levels, normalized
    void normalize(State &s);
    void evolve(State &s, double dt);                    // exact: each c_n turns by -E_n dt

    CSamples sample(const State &s, int N);              // psi on N points, ends included
    Samples density(const CSamples &psi);                // |psi|^2
    Samples magnitude(const CSamples &psi);              // |psi|
    std::vector<double> levelProbs(const State &s);      // |c_n|^2 / norm
    double overlap(const State &a, const State &b);      // |<a|b>|  (1 = same state up to a global phase)

    struct Stats {
        double norm, x, dx, p, dp, E;                    // dx * dp >= 1/2 always (uncertainty)
    };
    Stats stats(const State &s);

    // Measurements: random result by the Born rule, state collapses to match it.
    int measureEnergy(State &s, std::mt19937 &rng);                          // -> level n
    double measurePosition(State &s, std::mt19937 &rng, double width = 0.02); // -> x, narrow bump there

    // Many independent copies of the same state, measured once each (no collapse of s).
    std::vector<double> drawPositions(const State &s, std::mt19937 &rng, int count);
    std::vector<int> drawEnergies(const State &s, std::mt19937 &rng, int count);
}

#endif //DEMO_ENGINE_QUANTUM_H
