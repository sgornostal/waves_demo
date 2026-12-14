//
// Created by Slava Gornostal on 20.06.2026.
//

#ifndef DEMO_ENGINE_MODEL_H
#define DEMO_ENGINE_MODEL_H

#include <random>
#include <unordered_map>
#include <vector>

#include "Vec3.h"
#include "Wave.h"

namespace qnt {
    // ---- tunables (see CLAUDE.md "Physics rules") ----
    // Units: time = ticks, length unit L = SPEED_PX px, velocity in L/tick, |v| < C.
    constexpr double C = 0.5; // light speed
    constexpr int PT[] = {2, 3, 5}; // allowed radii (px)
    constexpr int PT_COUNT = sizeof(PT) / sizeof(PT[0]);
    constexpr double SPEED_PX = 10.0; // px per length unit
    constexpr double SPHERE_R = 236.0; // sphere radius, px (area ~ a 1000x700 screen)
    constexpr double OMEGA_PER_MASS = 0.02; // clock rate: omega0 = OMEGA_PER_MASS * m (heavier = faster)
    constexpr double HBAR = 0.2; // E_osc = HBAR*omega0*(n + 1/2), p = HBAR*k
    constexpr double WAVE_PX = 4.0; // wave amplitude per sqrt(quantum): A = WAVE_PX * sqrt(n + 1/2)
    constexpr double CREST_THRESHOLD = 0.5; // crest counts if psi >= this * sum(A)
    constexpr double WINDOW_PERIODS = 2.0; // superposition sampled over N periods of the slowest wave
    constexpr double EXCITE = 0.3; // share of spare energy that goes into oscillator levels
    constexpr double EMIT_PROB = 0.1; // chance per crest that an excited oscillator emits
    constexpr bool DOWNGRADE_CRESTS = false; // true: unaffordable crests become lighter types (heavy matter melts)
                                             // false: weakest crests are dropped (heavy matter is kinematically stable)
    // ---- gravity B: clocks slowed by computation load ----
    constexpr double CELL_PX = 40.0; // 3D grid cell for local collision checks and load accounting
    constexpr double COST_CHECK = 1.0; // work units per pair check
    constexpr double COST_BOUNCE = 20.0;
    constexpr double COST_EMIT = 20.0;
    constexpr double COST_CREATE = 100.0;
    constexpr double LOAD_MEMORY = 0.05; // load = EMA of work per tick with this rate
    constexpr double LOAD_SIGMA_PX = 40.0; // spatial smoothing of the load field
    constexpr double K_LOAD = 0.001; // default strength: alpha = 1 - k * (load - <load>); 0.003 collapses
    constexpr double ALPHA_MIN = 0.01; // clock rate floor (alpha <= 0 would be a horizon)
    constexpr int MAX_CHILDREN = 6;
    constexpr int MAX_PARTICLES = 600;

    double gammaOf(double speed);

    double omega0Of(int type);

    // A particle is a wave on the sphere: an internal quantum harmonic oscillator whose phase
    // is its own clock (a point on a circle), advancing with proper time.
    class Particle : public Wave {
    public:
        long id = 0;
        Vec3 u; // position: unit vector on the sphere
        Vec3 v; // velocity: tangent at u, L/tick
        int type; // index into PT
        double r; // radius = PT[type], px
        double m; // bare mass = r^2
        int n; // oscillator level
        double phi; // clock phase in [0, 2pi)
        double tau = 0; // proper time lived, ticks
        double alpha = 1; // clock rate from computation load (set by the model each tick)
        Vec3 force; // force toward slower clocks (3D, projected to tangent when applied)

        Particle(const Vec3 &u, int type, const Vec3 &v, int n = 0, double phi = 0);

        Vec3 pos() const { return u * SPHERE_R; } // px, 3D
        double speed() const { return v.len(); }
        double gamma() const;
        double omega0() const; // rest-frame clock rate

        double oscillatorEnergy() const; // HBAR*omega0*(n + 1/2)
        double mu() const; // rest mass incl. internal energy: m + E_osc / C^2
        double energy() const; // gamma * mu * C^2
        Vec3 momentum() const; // gamma * mu * v

        // Wave
        double amplitude() const override; // px, counts quanta: WAVE_PX * sqrt(n + 1/2)
        double frequency() const override; // alpha * omega0 / gamma (load and speed slow the clock)
        double phase() const override { return phi; }
        Vec3 wavevector() const override { return momentum() / HBAR; }

        bool tick(); // advance clock by one lab tick; true if the wobble passed a crest

        Vec3 wobbleDir() const; // tangent, perpendicular to motion
        Vec3 drawPos() const; // px, 3D, including the wobble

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

        bool gravity = true;
        double kLoad = K_LOAD; // gravity B strength, adjustable at runtime
        double checksLastTick = 0; // pair checks done in the last tick (for the HUD)
        long ticks = 0, creations = 0, bounces = 0, destructive = 0, emissions = 0, failed = 0;
        double initialEnergy = 0;
        Vec3 initialL; // total angular momentum about the sphere center
        double scaleL = 1; // sum of |L_i| at init, to express drift
        WaveSnapshot lastWave;

        explicit Model(int count);

        void init();

        void update();

        double totalEnergy() const; // sum gamma mu C^2 + sum mu * Phi, Phi = C^2 (alpha - 1); NOT conserved in B

        void setGravity(bool on); // toggles and re-baselines energy

        double loadAt(const Vec3 &pos, Vec3 *grad = nullptr) const; // smoothed load at a 3D point (px)

        double meanLoad = 0; // mean load over particles

        const std::unordered_map<long long, double> &loadCells() const { return load; }

        static Vec3 cellCenter(long long key);

        Vec3 totalAngularMomentum() const;

        const Particle *find(long id) const;

    private:
        std::unordered_map<long long, double> load; // cell -> smoothed work per tick
        std::unordered_map<long long, double> work; // cell -> work this tick

        static long long cellKey(const Vec3 &pos);

        void addWork(const Vec3 &pos, double units);

        void updateLoad();

        void computeField(); // sets alpha and force of every particle from the load field

        void kick(double dt);

        int initialCount;
        long nextId = 1;
        std::mt19937 rng{std::random_device{}()};

        double uniform(double a, double b);

        int randInt(int a, int b);

        Vec3 randomUnit();

        Particle make(const Vec3 &u, int type, const Vec3 &v, int n, double phi);

        static bool move(Particle &p);

        bool emit(Particle &p, std::vector<Particle> &out);

        void collideAll();

        bool create(const std::vector<Particle> &in, int slots, std::vector<Particle> &out);

        void bounce(const std::vector<Particle> &in, std::vector<Particle> &out);
    };
}

#endif //DEMO_ENGINE_MODEL_H
