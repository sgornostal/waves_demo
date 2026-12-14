//
// Created by Slava Gornostal on 20.06.2026.
//

#include "Model.h"

#include <algorithm>
#include <cmath>
#include <functional>
#include <numbers>
#include <unordered_map>

namespace qnt {
    namespace {
        constexpr double PI = std::numbers::pi;
        constexpr double C2 = C * C;

        // Find s in [0, sMax] with f(s) == target, f increasing. False if not bracketed.
        bool solveScale(const std::function<double(double)> &f, const double target, const double sMax, double &s) {
            if (f(0) > target || f(sMax) < target) return false;
            double lo = 0, hi = sMax;
            for (int i = 0; i < 100; i++) {
                const double mid = 0.5 * (lo + hi);
                (f(mid) < target ? lo : hi) = mid;
            }
            s = 0.5 * (lo + hi);
            return true;
        }

        double massOf(const int type) { return static_cast<double>(PT[type]) * PT[type]; }
        double oscEnergy(const int type, const int n) { return HBAR * omega0Of(type) * (n + 0.5); }
        double muOf(const int type, const int n) { return massOf(type) + oscEnergy(type, n) / C2; }

        // energy of a body with rest mass mu and momentum q:  E^2 = (mu C^2)^2 + (q C)^2
        double energyOf(const double mu, const Vec3 &q) { return std::sqrt(mu * mu * C2 * C2 + q.len2() * C2); }

        // type whose rest-frame clock rate is closest to omega
        int typeForFrequency(const double omega) {
            int best = 0;
            for (int t = 1; t < PT_COUNT; t++)
                if (std::abs(omega0Of(t) - omega) < std::abs(omega0Of(best) - omega)) best = t;
            return best;
        }

        // Four-momentum (E, p) and the Lorentz boost by velocity beta (L/tick, |beta| < C).
        struct FourMom {
            double E;
            Vec3 p;
        };

        FourMom boost(const FourMom &a, const Vec3 &beta) {
            const double b = beta.len();
            if (b < 1e-15) return a;
            const double g = gammaOf(b);
            const Vec3 bh = beta / b;
            const double par = a.p.dot(bh);
            return {g * (a.E + beta.dot(a.p)), a.p + bh * ((g - 1) * par + g * a.E * b / C2)};
        }

        // Zero-momentum-frame momenta q_j = s * (a_j - mean a) with sum of energies == Mc2.
        bool solveCM(const std::vector<double> &mu, std::vector<Vec3> a, const double Mc2, std::vector<Vec3> &q) {
            const size_t n = a.size();
            Vec3 mean;
            for (const auto &x: a) mean += x;
            mean = mean / static_cast<double>(n);
            double maxA = 0, rest = 0;
            for (size_t j = 0; j < n; j++) {
                a[j] -= mean;
                maxA = std::max(maxA, a[j].len());
                rest += mu[j] * C2;
            }
            if (rest > Mc2) return false;
            q.assign(n, Vec3{});
            if (maxA < 1e-12) return Mc2 - rest < 1e-9 * Mc2;
            auto f = [&](const double s) {
                double e = 0;
                for (size_t j = 0; j < n; j++) e += energyOf(mu[j], a[j] * s);
                return e;
            };
            double sMax = 1;
            for (int i = 0; i < 200 && f(sMax) < Mc2; i++) sMax *= 2;
            double s;
            if (!solveScale(f, Mc2, sMax, s)) return false;
            for (size_t j = 0; j < n; j++) q[j] = a[j] * s;
            return true;
        }

        // The cluster seen as one system: where, how much energy, momentum, invariant mass.
        struct Frame {
            Vec3 c; // unit point: mu-weighted center
            double E = 0;
            Vec3 P; // in tangent plane at c
            double Mc2 = 0; // invariant mass * C^2
            Vec3 beta; // velocity of the zero-momentum frame
        };

        Frame frameOf(const std::vector<Particle> &in) {
            Frame f;
            Vec3 c;
            for (const auto &p: in) c += p.u * p.mu();
            f.c = c.normalized();
            for (const auto &p: in) {
                f.E += p.energy();
                f.P += transport(f.c, p.momentum());
            }
            f.Mc2 = std::sqrt(std::max(0.0, f.E * f.E - f.P.len2() * C2));
            f.beta = f.P * (C2 / f.E);
            return f;
        }

        Vec3 anyTangent(const Vec3 &u) {
            Vec3 t = tangent(u, {0, 0, 1});
            if (t.len() < 1e-6) t = tangent(u, {1, 0, 0});
            return t.normalized();
        }
    }

    double gammaOf(const double speed) {
        const double b = std::min(speed / C, 1.0 - 1e-15); // guard only; physics keeps |v| < C
        return 1.0 / std::sqrt(1.0 - b * b);
    }

    double omega0Of(const int type) { return OMEGA_PER_MASS * massOf(type); }

    // ---------------- Particle ----------------

    Particle::Particle(const Vec3 &u, const int type, const Vec3 &v, const int n, const double phi)
        : u(u.normalized()), type(std::clamp(type, 0, PT_COUNT - 1)), n(std::max(0, n)), phi(phi) {
        this->v = tangent(this->u, v);
        r = PT[this->type];
        m = massOf(this->type);
    }

    double Particle::gamma() const { return gammaOf(speed()); }
    double Particle::omega0() const { return omega0Of(type); }
    double Particle::oscillatorEnergy() const { return oscEnergy(type, n); }
    double Particle::mu() const { return m + oscillatorEnergy() / C2; }
    double Particle::energy() const { return gamma() * mu() * C2; }
    Vec3 Particle::momentum() const { return v * (gamma() * mu()); }

    double Particle::amplitude() const {
        // quantum amplitude counts quanta, independent of mass, so every type weighs equally in a sum
        return WAVE_PX * std::sqrt(n + 0.5);
    }

    // Only differences in potential are observable; on a closed sphere the uniform part is a global
    // time dilation nobody can see, so the clock rate is measured against the mean potential.
    double Particle::alpha() const { return std::max(ALPHA_MIN, 1.0 + (grav - gravMean) / C2); }

    double Particle::frequency() const { return alpha() * omega0() / gamma(); }

    bool Particle::tick() {
        const double before = phi;
        phi += frequency();
        const bool crest = (before < PI / 2 && phi >= PI / 2) || phi >= 2.5 * PI;
        phi = std::fmod(phi, 2 * PI);
        tau += alpha() / gamma();
        return crest;
    }

    Vec3 Particle::wobbleDir() const {
        const double s = speed();
        return s > 1e-12 ? u.cross(v / s) : anyTangent(u);
    }

    Vec3 Particle::drawPos() const {
        return (pos() + wobbleDir() * (amplitude() * std::sin(phi))).normalized() * SPHERE_R;
    }

    // Swept test: closest approach during the next tick's relative motion (chord approximation).
    bool Particle::isCollidingWith(const Particle &o) const {
        const Vec3 d = o.pos() - pos();
        const Vec3 w = (o.v - v) * SPEED_PX;
        const double approach = d.dot(w);
        if (approach >= 0) return false; // separating or parallel
        const double t = std::clamp(-approach / w.len2(), 0.0, 1.0);
        const double rr = r + o.r;
        return (d + w * t).len2() <= rr * rr;
    }

    // Rule (sphere has no global x/y): |Δv|·SPEED_PX > r_min
    bool Particle::isEnergeticWith(const Particle &o) const {
        return (v - transport(u, o.v)).len() * SPEED_PX > std::min(r, o.r);
    }

    // ---------------- Model ----------------

    Model::Model(const int count) : initialCount(count) {
    }

    double Model::uniform(const double a, const double b) {
        return std::uniform_real_distribution<double>(a, b)(rng);
    }

    int Model::randInt(const int a, const int b) {
        return std::uniform_int_distribution<int>(a, b)(rng);
    }

    Vec3 Model::randomUnit() {
        std::normal_distribution<double> g;
        return Vec3{g(rng), g(rng), g(rng)}.normalized();
    }

    Particle Model::make(const Vec3 &u, const int type, const Vec3 &v, const int n, const double phi) {
        Particle p(u, type, v, n, phi);
        p.id = nextId++;
        return p;
    }

    const Particle *Model::find(const long id) const {
        for (const auto &p: particles) if (p.id == id) return &p;
        return nullptr;
    }

    void Model::init() {
        particles.clear();
        ticks = creations = bounces = destructive = emissions = failed = 0;
        lastWave = {};
        for (int i = 0; i < initialCount; i++) {
            const Vec3 u = randomUnit();
            const Vec3 dir = tangent(u, randomUnit()).normalized();
            particles.push_back(make(u, randInt(0, PT_COUNT - 1), dir * (uniform(0.05, 0.5) * C), randInt(0, 2),
                                     uniform(0, 2 * PI)));
        }
        computeGravity();
        initialEnergy = totalEnergy();
        initialL = totalAngularMomentum();
        scaleL = 0;
        for (const auto &p: particles) scaleL += p.pos().cross(p.momentum()).len();
    }

    double Model::totalEnergy() const {
        double e = 0;
        for (const auto &p: particles) e += p.energy();
        return e + potentialEnergy();
    }

    // U = sum over pairs of -G mu_i mu_j / sqrt(d^2 + eps^2), d = chord distance in L
    double Model::potentialEnergy() const {
        if (!gravity) return 0;
        double u = 0;
        const size_t n = particles.size();
        for (size_t i = 0; i < n; i++)
            for (size_t j = i + 1; j < n; j++) {
                const double d2 = (particles[i].pos() - particles[j].pos()).len2() / (SPEED_PX * SPEED_PX);
                u -= G_GRAV * particles[i].mu() * particles[j].mu() / std::sqrt(d2 + SOFTEN_L * SOFTEN_L);
            }
        return u;
    }

    double Model::potentialAt(const Vec3 &u, const std::vector<long> &skip) const {
        if (!gravity) return 0;
        double phi = 0;
        const Vec3 x = u * SPHERE_R;
        for (const auto &p: particles) {
            if (std::ranges::find(skip, p.id) != skip.end()) continue;
            const double d2 = (x - p.pos()).len2() / (SPEED_PX * SPEED_PX);
            phi -= G_GRAV * p.mu() / std::sqrt(d2 + SOFTEN_L * SOFTEN_L);
        }
        return phi;
    }

    void Model::setGravity(const bool on) {
        gravity = on;
        computeGravity();
        initialEnergy = totalEnergy();
    }

    void Model::computeGravity() {
        for (auto &p: particles) { p.grav = 0; p.force = {}; }
        if (!gravity) return;
        const size_t n = particles.size();
        for (size_t i = 0; i < n; i++)
            for (size_t j = i + 1; j < n; j++) {
                auto &a = particles[i];
                auto &b = particles[j];
                const Vec3 d = (a.pos() - b.pos()) / SPEED_PX; // L
                const double s = std::sqrt(d.len2() + SOFTEN_L * SOFTEN_L);
                a.grav -= G_GRAV * b.mu() / s;
                b.grav -= G_GRAV * a.mu() / s;
                const Vec3 f = d * (G_GRAV * a.mu() * b.mu() / (s * s * s)); // pulls a toward b
                a.force -= f;
                b.force += f;
            }
        double mean = 0;
        for (const auto &p: particles) mean += p.grav;
        mean /= std::max<size_t>(1, n);
        for (auto &p: particles) p.gravMean = mean;
    }

    // Change momentum by force * dt (tangent part); velocity follows from p = gamma mu v.
    void Model::kick(const double dt) {
        if (!gravity) return;
        for (auto &p: particles) {
            const double mu = p.mu();
            const Vec3 P = p.momentum() + tangent(p.u, p.force) * dt;
            p.v = P / std::sqrt(mu * mu + P.len2() / C2);
        }
    }

    Vec3 Model::totalAngularMomentum() const {
        Vec3 l;
        for (const auto &p: particles) l += p.pos().cross(p.momentum());
        return l;
    }

    // Free flight on the sphere: along a great circle (geodesic); the clock ticks on proper time.
    bool Model::move(Particle &p) {
        const double s = p.speed();
        if (s > 1e-15) {
            const double th = s * SPEED_PX / SPHERE_R;
            const Vec3 t = p.v / s;
            const Vec3 u2 = p.u * std::cos(th) + t * std::sin(th);
            const Vec3 t2 = t * std::cos(th) - p.u * std::sin(th);
            p.u = u2.normalized();
            p.v = tangent(p.u, t2).normalized() * s;
        }
        return p.tick();
    }

    // Quantum emission with recoil: two-body decay in the emitter's rest frame, then boosted.
    bool Model::emit(Particle &p, std::vector<Particle> &out) {
        constexpr int lt = 0;
        const double muE = muOf(lt, 0);
        const int k = static_cast<int>(std::ceil(muE * C2 / (HBAR * p.omega0()) - 1e-12));
        if (p.n < k || uniform(0, 1) >= EMIT_PROB) return false;
        const double M = p.mu(), m1 = muOf(p.type, p.n - k), m2 = muE;
        if (M < m1 + m2) return false;
        const double q = C * std::sqrt((M * M - (m1 + m2) * (m1 + m2)) * (M * M - (m1 - m2) * (m1 - m2))) / (2 * M);
        Vec3 d = p.wobbleDir();
        if (std::sin(p.phi) < 0) d = -d;
        const FourMom a = boost({energyOf(m1, -d * q), -d * q}, p.v);
        const FourMom b = boost({energyOf(m2, d * q), d * q}, p.v);
        p.n -= k;
        p.v = tangent(p.u, a.p * (C2 / a.E));
        const Vec3 ue = (p.pos() + d * (p.r + PT[lt] + 1)).normalized();
        out.push_back(make(ue, lt, transport(ue, b.p * (C2 / b.E)), 0, PI / 2));
        return true;
    }

    // Creation from the sum of the colliding waves, with exact four-momentum conservation:
    //  crests of the superposition -> children (count, type from local frequency, direction from crest time,
    //  speed weight from crest height); solved in the zero-momentum frame, boosted back to the lab.
    bool Model::create(const std::vector<Particle> &in, const int slots, std::vector<Particle> &out) {
        std::vector<const Wave *> ws;
        for (const auto &p: in) ws.push_back(&p);
        const Superposition sum(ws);
        Frame fr = frameOf(in);
        fr.P = sum.totalWavevector(fr.c) * HBAR; // momentum = HBAR * sum of wavevectors
        fr.beta = fr.P * (C2 / fr.E);

        const double window = WINDOW_PERIODS * 2 * PI / sum.minFrequency();
        auto crests = sum.crests(window, CREST_THRESHOLD);

        lastWave = {};
        constexpr int S = 160;
        const double norm = sum.maxAmplitude();
        for (int i = 0; i < S; i++)
            lastWave.samples.push_back(static_cast<float>(sum.valueAt(window * i / (S - 1)) / norm));

        std::ranges::sort(crests, [](const Crest &a, const Crest &b) { return a.height > b.height; });
        const int cap = std::max(0, std::min(MAX_CHILDREN, slots));
        if (static_cast<int>(crests.size()) > cap) crests.resize(cap);

        // Fit the children's ground-state rest mass into the invariant mass:
        // DOWNGRADE_CRESTS: a crest that can't afford its type becomes the next lighter type (heaviest first);
        // otherwise (or when all are lightest) drop the weakest crest.
        std::vector<int> types;
        for (const auto &c: crests) types.push_back(typeForFrequency(c.omega));
        while (!crests.empty()) {
            double rest = 0;
            for (const int t: types) rest += muOf(t, 0) * C2;
            if (rest <= fr.Mc2) break;
            int heaviest = -1;
            for (int j = static_cast<int>(types.size()) - 1; j >= 0; j--)
                if (types[j] > 0 && (heaviest < 0 || types[j] > types[heaviest])) heaviest = j;
            if (DOWNGRADE_CRESTS && heaviest >= 0) types[heaviest]--;
            else { crests.pop_back(); types.pop_back(); }
        }
        for (size_t j = 0; j < crests.size(); j++) {
            lastWave.crestAt.push_back(static_cast<float>(crests[j].t / window));
            lastWave.crestType.push_back(types[j]);
        }
        const int n = static_cast<int>(crests.size());
        if (n < 2) return false; // one body can't take both E and p unless its mass == M

        const Vec3 e1 = fr.P.len() > 1e-12 ? fr.P.normalized() : anyTangent(fr.c);
        const Vec3 e2 = fr.c.cross(e1);
        double hSum = 0, hMax = 0;
        for (const auto &c: crests) { hSum += c.height; hMax = std::max(hMax, c.height); }

        std::vector<Particle> kids;
        std::vector<double> labGamma(n);
        auto build = [&]() -> bool {
            double rest0 = 0;
            for (const int t: types) rest0 += muOf(t, 0) * C2;
            const double spare = fr.Mc2 - rest0;
            if (spare < 0) return false;
            std::vector<int> lvl(n);
            std::vector<double> mu(n);
            std::vector<Vec3> a(n);
            double sumR = 0, maxR = 0;
            for (int j = 0; j < n; j++) {
                lvl[j] = static_cast<int>(EXCITE * spare * (crests[j].height / hSum) / (HBAR * omega0Of(types[j])));
                mu[j] = muOf(types[j], lvl[j]);
                const double al = 2 * PI * crests[j].t / window;
                a[j] = (e1 * std::cos(al) + e2 * std::sin(al)) * (crests[j].height / hMax);
                sumR += PT[types[j]];
                maxR = std::max<double>(maxR, PT[types[j]]);
            }
            std::vector<Vec3> q;
            if (!solveCM(mu, a, fr.Mc2, q)) return false;
            const double ring = std::max(1.2 * sumR / PI, maxR) + 1;
            kids.clear();
            for (int j = 0; j < n; j++) {
                const FourMom lab = boost({energyOf(mu[j], q[j]), q[j]}, fr.beta);
                labGamma[j] = lab.E / (mu[j] * C2);
                const Vec3 off = q[j].len() > 1e-12 ? q[j].normalized() : a[j].normalized();
                const Vec3 uj = (fr.c * SPHERE_R + off * ring).normalized();
                kids.push_back(make(uj, types[j], transport(uj, lab.p * (C2 / lab.E)), lvl[j], PI / 2));
            }
            return true;
        };
        // gravitational clock rate at the collision point (crest frequencies are slowed by it too)
        std::vector<long> ids;
        for (const auto &p: in) ids.push_back(p.id);
        const double alphaC = std::max(ALPHA_MIN, 1.0 + (potentialAt(fr.c, {}) - in[0].gravMean) / C2);

        if (!build()) return false;

        // Space-time: a crest is seen at lab frequency; a child moving with gamma_j has its own clock
        // slowed, so its rest-frame rate is omega_crest * gamma_j. Re-type until stable.
        for (int iter = 0; iter < 6; iter++) {
            auto retyped = types;
            for (int j = 0; j < n; j++) retyped[j] = typeForFrequency(crests[j].omega * labGamma[j] / alphaC);
            if (retyped == types) break;
            const auto prev = types;
            types = retyped;
            if (!build()) { types = prev; build(); break; }
        }
        // Gravity: children have different rest mass and positions than parents, so potential energy changes.
        // Pay for it from the local energy budget (iterate: the budget changes the children).
        if (gravity) {
            const double E0 = fr.E;
            auto mutual = [](const std::vector<Particle> &v) {
                double u = 0;
                for (size_t i = 0; i < v.size(); i++)
                    for (size_t j = i + 1; j < v.size(); j++) {
                        const double d2 = (v[i].pos() - v[j].pos()).len2() / (SPEED_PX * SPEED_PX);
                        u -= G_GRAV * v[i].mu() * v[j].mu() / std::sqrt(d2 + SOFTEN_L * SOFTEN_L);
                    }
                return u;
            };
            double uBefore = mutual(in);
            for (const auto &p: in) uBefore += p.mu() * potentialAt(p.u, ids);
            for (int iter = 0; iter < 6; iter++) {
                double uAfter = mutual(kids);
                for (const auto &k: kids) uAfter += k.mu() * potentialAt(k.u, ids);
                fr.E = E0 - (uAfter - uBefore);
                if (std::abs(fr.E - E0) > 0.2 * E0) return false; // too deep a well: refuse, bounce instead
                fr.Mc2 = std::sqrt(std::max(0.0, fr.E * fr.E - fr.P.len2() * C2));
                fr.beta = fr.P * (C2 / fr.E);
                if (!build()) return false;
            }
        }
        for (int j = 0; j < n; j++) lastWave.crestType[j] = types[j];
        out.insert(out.end(), kids.begin(), kids.end());
        lastWave.created = true;
        return true;
    }

    // Elastic scatter in the zero-momentum frame: energy and momentum exact, oscillator levels unchanged.
    void Model::bounce(const std::vector<Particle> &in, std::vector<Particle> &out) {
        const Frame fr = frameOf(in);
        const size_t n = in.size();
        std::vector<Vec3> q(n);
        std::vector<double> mu(n);
        for (size_t i = 0; i < n; i++) {
            mu[i] = in[i].mu();
            q[i] = boost({in[i].energy(), transport(fr.c, in[i].momentum())}, -fr.beta).p;
        }
        if (n == 2) {
            Vec3 nrm = tangent(fr.c, in[0].pos() - in[1].pos()).normalized();
            if (nrm.len() < 0.5) nrm = anyTangent(fr.c);
            for (auto &x: q) x -= nrm * (2 * x.dot(nrm));
        } else {
            for (size_t i = 0; i < n; i++) {
                const Vec3 dl = tangent(fr.c, in[i].u - fr.c).normalized();
                const double d = q[i].dot(dl);
                if (d < 0) q[i] -= dl * (2 * d); // make it outward
            }
            std::vector<Vec3> solved;
            if (solveCM(mu, q, fr.Mc2, solved)) q = solved;
            else failed++;
        }
        for (size_t i = 0; i < n; i++) {
            const FourMom lab = boost({energyOf(mu[i], q[i]), q[i]}, fr.beta);
            Particle b = in[i];
            b.v = transport(b.u, lab.p * (C2 / lab.E));
            out.push_back(b);
        }
    }

    void Model::collideAll() {
        const int n = static_cast<int>(particles.size());
        std::vector<int> group(n);
        for (int i = 0; i < n; i++) group[i] = i;
        std::function<int(int)> find = [&](const int i) -> int {
            if (group[i] != i) group[i] = find(group[i]);
            return group[i];
        };
        std::vector<std::pair<int, int> > hits;
        for (int i = 0; i < n; i++)
            for (int j = i + 1; j < n; j++)
                if (particles[i].isCollidingWith(particles[j])) {
                    hits.emplace_back(i, j);
                    group[find(i)] = find(j);
                }
        if (hits.empty()) return;

        std::unordered_map<int, bool> energetic;
        for (auto [i, j]: hits)
            energetic[find(i)] = energetic[find(i)] || particles[i].isEnergeticWith(particles[j]);

        std::unordered_map<int, std::vector<Particle> > clusters;
        std::vector<Particle> next;
        for (int i = 0; i < n; i++) {
            if (energetic.contains(find(i))) clusters[find(i)].push_back(particles[i]);
            else next.push_back(particles[i]);
        }
        int pending = 0;
        for (auto &[root, c]: clusters) pending += static_cast<int>(c.size());

        for (auto &[root, c]: clusters) {
            pending -= static_cast<int>(c.size());
            const int slots = MAX_PARTICLES - static_cast<int>(next.size()) - pending;
            if (energetic[root]) {
                if (create(c, slots, next)) { creations++; continue; }
                destructive++; // waves cancelled or kinematically impossible
            }
            bounce(c, next);
            bounces++;
        }
        particles = std::move(next);
    }

    // One tick: local collisions, then leapfrog (half kick, drift on the sphere, half kick).
    void Model::update() {
        collideAll();
        computeGravity();
        kick(0.5);
        std::vector<Particle> emitted;
        for (auto &p: particles)
            if (move(p) && static_cast<int>(particles.size() + emitted.size()) < MAX_PARTICLES && emit(p, emitted))
                emissions++;
        particles.insert(particles.end(), emitted.begin(), emitted.end());
        computeGravity();
        kick(0.5);
        ticks++;
    }
}
