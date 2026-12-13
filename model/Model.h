//
// Created by Slava Gornostal on 20.06.2026.
//

#ifndef DEMO_ENGINE_MODEL_H
#define DEMO_ENGINE_MODEL_H

#include <random>
#include <vector>

#include "Wave.h"

namespace qnt {
    // ---- tunables (see CLAUDE.md "Physics rules") ----
    // Units: time = ticks, length unit L = SPEED_PX px, so |v| = 1 means 1 L per tick.
    constexpr double C = 0.5; // light speed, |v| < C
    constexpr int PT[] = {2, 3, 5}; // allowed radii (px)
    constexpr int PT_COUNT = sizeof(PT) / sizeof(PT[0]);
    constexpr double SPEED_PX = 10.0; // px per length unit
    constexpr double K_SPRING = 0.36; // oscillator stiffness: omega0 = sqrt(K/m)
    constexpr double HBAR = 0.6; // oscillator quantum: E_n = HBAR*omega0*(n + 1/2)
    constexpr double CREST_THRESHOLD = 0.5; // crest counts if psi >= this * sum(A)
    constexpr double WINDOW_PERIODS = 2.0; // superposition sampled over N periods of the slowest wave
    constexpr double EXCITE = 0.3; // share of spare energy that goes into oscillator levels
    constexpr double EMIT_PROB = 0.1; // chance per crest that an excited oscillator emits a particle
    constexpr int MAX_CHILDREN = 6;
    constexpr int MAX_PARTICLES = 600;

    double gammaOf(double speed);

    double omega0Of(int type);

    // A particle is a wave: an internal quantum harmonic oscillator whose clock
    // runs on proper time. It wobbles perpendicular to its motion, so its path traces the wave.
    class Particle : public Wave {
    public:
        double x, y; // center (guiding) position, px
        double dx, dy; // velocity, |v| < C
        int type; // index into PT
        double r; // radius = PT[type]
        double m; // mass = r^2
        int n; // oscillator level
        double phi; // oscillator phase
        double tau = 0; // proper time lived

        Particle(double x, double y, int type, double dx, double dy, int n = 0, double phi = 0);

        double speed() const;

        double gamma() const;

        double omega0() const; // rest-frame frequency

        // Wave
        double amplitude() const override; // in px
        double frequency() const override; // omega0 / gamma  (time dilation)
        double phase() const override { return phi; }

        double kineticEnergy() const; // gamma*m*C^2 (incl. rest)
        double oscillatorEnergy() const; // HBAR*omega0*(n + 1/2)
        double energy() const;

        bool tick(); // advance clock by one lab tick; true if the wobble passed a crest

        // current wobble offset (px), perpendicular to velocity; this is the drawn position delta
        void displacement(double &ox, double &oy) const;

        bool isCollidingWith(const Particle &other) const;

        bool isEnergeticWith(const Particle &other) const;
    };

    // Last superposition that decided a collision, for display.
    struct WaveSnapshot {
        std::vector<float> samples; // psi(t) / sum(A), over the window
        std::vector<float> crestAt; // crest positions as fraction of the window
        std::vector<int> crestType; // type each crest became
        float threshold = CREST_THRESHOLD;
        bool created = false;
    };

    class Model {
    public:
        std::vector<Particle> particles;
        int width;
        int height;

        long ticks = 0, creations = 0, bounces = 0, destructive = 0, emissions = 0, failed = 0;
        double initialEnergy = 0;
        WaveSnapshot lastWave;

        Model(int count, int width, int height);

        void init();

        void update();

        double totalEnergy() const;

    private:
        int initialCount;
        std::mt19937 rng{std::random_device{}()};

        double uniform(double a, double b);

        int randInt(int a, int b);

        bool move(Particle &p) const;

        bool emit(Particle &p, std::vector<Particle> &out);

        void collideAll();

        bool create(const std::vector<Particle> &in, double E, int slots, std::vector<Particle> &out);

        void bounce(const std::vector<Particle> &in, double E, std::vector<Particle> &out);
    };
}

#endif //DEMO_ENGINE_MODEL_H
