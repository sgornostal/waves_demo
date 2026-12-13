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
        constexpr double V_LIMIT = (1.0 - 1e-12) * C;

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

        // type whose rest-frame frequency is closest to omega
        int typeForFrequency(const double omega) {
            int best = 0;
            for (int t = 1; t < PT_COUNT; t++)
                if (std::abs(omega0Of(t) - omega) < std::abs(omega0Of(best) - omega)) best = t;
            return best;
        }

        double oscEnergy(const int type, const int n) { return HBAR * omega0Of(type) * (n + 0.5); }
    }

    double gammaOf(const double speed) {
        const double b = std::min(speed / C, 1.0 - 1e-15); // guard only; physics keeps |v| < C
        return 1.0 / std::sqrt(1.0 - b * b);
    }

    double omega0Of(const int type) { return std::sqrt(K_SPRING / massOf(type)); }

    // ---------------- Particle ----------------

    Particle::Particle(const double x, const double y, const int type, const double dx, const double dy,
                       const int n, const double phi)
        : x(x), y(y), dx(dx), dy(dy), type(std::clamp(type, 0, PT_COUNT - 1)), n(std::max(0, n)), phi(phi) {
        r = PT[this->type];
        m = massOf(this->type);
    }

    double Particle::speed() const { return std::hypot(dx, dy); }
    double Particle::gamma() const { return gammaOf(speed()); }
    double Particle::omega0() const { return omega0Of(type); }

    double Particle::amplitude() const {
        // E_n = 1/2 m omega0^2 A^2  ->  A = sqrt(2 E_n / (m omega0^2)), in L, converted to px
        return std::sqrt(2 * oscillatorEnergy() / (m * omega0() * omega0())) * SPEED_PX;
    }

    double Particle::frequency() const { return omega0() / gamma(); }

    double Particle::kineticEnergy() const { return gamma() * m * C * C; }
    double Particle::oscillatorEnergy() const { return oscEnergy(type, n); }
    double Particle::energy() const { return kineticEnergy() + oscillatorEnergy(); }

    bool Particle::tick() {
        const double before = phi;
        phi += frequency();
        const bool crest = (before < PI / 2 && phi >= PI / 2) || phi >= 2.5 * PI;
        phi = std::fmod(phi, 2 * PI);
        tau += 1.0 / gamma();
        return crest;
    }

    void Particle::displacement(double &ox, double &oy) const {
        const double s = speed();
        double px = 0, py = 1; // at rest: wobble vertically
        if (s > 1e-9) { px = -dy / s; py = dx / s; }
        const double xi = amplitude() * std::sin(phi);
        ox = px * xi;
        oy = py * xi;
    }

    // Swept test: closest approach during the next tick's relative motion.
    bool Particle::isCollidingWith(const Particle &o) const {
        const double px = o.x - x, py = o.y - y;
        const double wx = (o.dx - dx) * SPEED_PX, wy = (o.dy - dy) * SPEED_PX;
        const double approach = px * wx + py * wy;
        if (approach >= 0) return false; // separating or parallel
        const double ww = wx * wx + wy * wy;
        const double t = std::clamp(-approach / ww, 0.0, 1.0);
        const double cx = px + wx * t, cy = py + wy * t;
        const double rr = r + o.r;
        return cx * cx + cy * cy <= rr * rr;
    }

    // Rule: |Δdx|·SPEED_PX > r_min || |Δdy|·SPEED_PX > r_min
    bool Particle::isEnergeticWith(const Particle &o) const {
        const double rmin = std::min(r, o.r);
        return std::abs(dx - o.dx) * SPEED_PX > rmin || std::abs(dy - o.dy) * SPEED_PX > rmin;
    }

    // ---------------- Model ----------------

    Model::Model(const int count, const int width, const int height)
        : width(width), height(height), initialCount(count) {
    }

    double Model::uniform(const double a, const double b) {
        return std::uniform_real_distribution<double>(a, b)(rng);
    }

    int Model::randInt(const int a, const int b) {
        return std::uniform_int_distribution<int>(a, b)(rng);
    }

    void Model::init() {
        particles.clear();
        ticks = creations = bounces = destructive = emissions = failed = 0;
        lastWave = {};
        for (int i = 0; i < initialCount; i++) {
            const int type = randInt(0, PT_COUNT - 1);
            const double r = PT[type];
            const double a = uniform(0, 2 * PI);
            const double v = uniform(0.05, 0.5) * C;
            particles.emplace_back(uniform(r, width - r), uniform(r, height - r), type,
                                   v * std::cos(a), v * std::sin(a), randInt(0, 2), uniform(0, 2 * PI));
        }
        initialEnergy = totalEnergy();
    }

    double Model::totalEnergy() const {
        double e = 0;
        for (const auto &p: particles) e += p.energy();
        return e;
    }

    // Free flight in flat space-time: straight line, specular walls, clock ticks on proper time.
    bool Model::move(Particle &p) const {
        p.x += p.dx * SPEED_PX;
        p.y += p.dy * SPEED_PX;
        if (p.x < p.r) { p.x = 2 * p.r - p.x; p.dx = std::abs(p.dx); }
        if (p.x > width - p.r) { p.x = 2 * (width - p.r) - p.x; p.dx = -std::abs(p.dx); }
        if (p.y < p.r) { p.y = 2 * p.r - p.y; p.dy = std::abs(p.dy); }
        if (p.y > height - p.r) { p.y = 2 * (height - p.r) - p.y; p.dy = -std::abs(p.dy); }
        p.x = std::clamp(p.x, p.r, width - p.r);
        p.y = std::clamp(p.y, p.r, height - p.r);
        return p.tick();
    }

    // Quantum emission: an oscillator holding enough quanta to pay for the lightest particle
    // (rest + ground state) may emit one at a crest, sideways along its wobble.
    bool Model::emit(Particle &p, std::vector<Particle> &out) {
        constexpr int lt = 0;
        const double need = massOf(lt) * C * C + oscEnergy(lt, 0);
        const double q = HBAR * p.omega0();
        const int k = static_cast<int>(std::ceil(need / q));
        if (p.n < k || uniform(0, 1) >= EMIT_PROB) return false;
        const double gamma = (k * q - oscEnergy(lt, 0)) / (massOf(lt) * C * C);
        const double v = C * std::sqrt(1.0 - 1.0 / (gamma * gamma));
        double ox, oy;
        p.displacement(ox, oy);
        double l = std::hypot(ox, oy);
        if (l < 1e-9) { ox = -p.dy; oy = p.dx; l = std::hypot(ox, oy); }
        if (l < 1e-9) { ox = 1; oy = 0; l = 1; }
        ox /= l; oy /= l;
        const double d = p.r + PT[lt] + 1;
        Particle e(std::clamp(p.x + ox * d, 1.0 * PT[lt], width - 1.0 * PT[lt]),
                   std::clamp(p.y + oy * d, 1.0 * PT[lt], height - 1.0 * PT[lt]), lt, ox * v, oy * v, 0, PI / 2);
        p.n -= k;
        out.push_back(e);
        return true;
    }

    // Creation from the sum of the colliding waves:
    //  crests of the superposition (over WINDOW_PERIODS of the slowest wave) above threshold -> children,
    //  crest spacing (local frequency) -> child type, crest time -> direction, crest height -> speed weight.
    bool Model::create(const std::vector<Particle> &in, const double E, const int slots, std::vector<Particle> &out) {
        std::vector<const Wave *> ws;
        for (const auto &p: in) ws.push_back(&p);
        const Superposition sum(ws);
        const double window = WINDOW_PERIODS * 2 * PI / sum.minFrequency();
        auto crests = sum.crests(window, CREST_THRESHOLD);

        // snapshot for display
        lastWave = {};
        constexpr int S = 160;
        const double norm = sum.maxAmplitude();
        for (int i = 0; i < S; i++) lastWave.samples.push_back(static_cast<float>(sum.valueAt(window * i / (S - 1)) / norm));

        std::ranges::sort(crests, [](const Crest &a, const Crest &b) { return a.height > b.height; });
        if (static_cast<int>(crests.size()) > std::min(MAX_CHILDREN, slots))
            crests.resize(std::max(0, std::min(MAX_CHILDREN, slots)));

        // drop weakest crests until the children's rest + ground-state energy fits in E
        std::vector<int> types;
        while (!crests.empty()) {
            types.clear();
            double base = 0;
            for (const auto &c: crests) {
                types.push_back(typeForFrequency(c.omega));
                base += massOf(types.back()) * C * C + oscEnergy(types.back(), 0);
            }
            if (base <= E) break;
            crests.pop_back();
        }
        for (size_t j = 0; j < crests.size(); j++) {
            lastWave.crestAt.push_back(static_cast<float>(crests[j].t / window));
            lastWave.crestType.push_back(types[j]);
        }
        if (crests.empty()) return false;

        const int n = static_cast<int>(crests.size());
        double base = 0, hSum = 0, hMax = 0;
        for (int j = 0; j < n; j++) {
            base += massOf(types[j]) * C * C + oscEnergy(types[j], 0);
            hSum += crests[j].height;
            hMax = std::max(hMax, crests[j].height);
        }
        const double spare = E - base;

        // direction reference: total momentum of the cluster
        double mx = 0, my = 0, mt = 0, px = 0, py = 0;
        for (const auto &p: in) {
            mx += p.m * p.x; my += p.m * p.y; mt += p.m;
            px += p.gamma() * p.m * p.dx; py += p.gamma() * p.m * p.dy;
        }
        mx /= mt; my /= mt;
        const double theta = std::atan2(py, px);

        double sumR = 0, maxR = 0;
        for (const int t: types) { sumR += PT[t]; maxR = std::max<double>(maxR, PT[t]); }
        const double ring = n == 1 ? 0 : std::max(1.2 * sumR / PI, maxR) + 1;

        std::vector<double> w;
        for (int j = 0; j < n; j++) w.push_back(crests[j].height / hMax);

        // Build children for given types; solve the common speed scale s so energy == E.
        std::vector<Particle> kids;
        double s = 0;
        auto build = [&]() -> bool {
            kids.clear();
            double rest = 0, oscTotal = 0;
            for (int j = 0; j < n; j++) rest += massOf(types[j]) * C * C + oscEnergy(types[j], 0);
            const double spareNow = E - rest;
            if (spareNow < 0) return false;
            for (int j = 0; j < n; j++) {
                const double a = theta + 2 * PI * crests[j].t / window;
                const int lvl = static_cast<int>(EXCITE * spareNow * (crests[j].height / hSum) /
                                                 (HBAR * omega0Of(types[j])));
                Particle k(mx + ring * std::cos(a), my + ring * std::sin(a), types[j], std::cos(a), std::sin(a),
                           lvl, PI / 2);
                k.x = std::clamp(k.x, k.r, width - k.r);
                k.y = std::clamp(k.y, k.r, height - k.r);
                oscTotal += k.oscillatorEnergy();
                kids.push_back(k);
            }
            auto f = [&](const double sc) {
                double e = oscTotal;
                for (int j = 0; j < n; j++) e += gammaOf(sc * w[j]) * kids[j].m * C * C;
                return e;
            };
            return solveScale(f, E, V_LIMIT, s);
        };
        if (!build()) return false;

        // Space-time: a crest is seen at lab frequency; a child moving with gamma_j has its own
        // clock slowed, so its rest-frame frequency is omega_crest * gamma_j. Re-type until stable.
        for (int iter = 0; iter < 6; iter++) {
            auto retyped = types;
            for (int j = 0; j < n; j++) retyped[j] = typeForFrequency(crests[j].omega * gammaOf(s * w[j]));
            if (retyped == types) break;
            const auto prev = types;
            types = retyped;
            if (!build()) { types = prev; build(); break; } // new types too heavy for E: keep last valid
        }
        for (int j = 0; j < n; j++) lastWave.crestType[j] = types[j];
        (void) spare;

        for (int j = 0; j < n; j++) {
            kids[j].dx *= s * w[j];
            kids[j].dy *= s * w[j];
            out.push_back(kids[j]);
        }
        lastWave.created = true;
        return true;
    }

    void Model::bounce(const std::vector<Particle> &in, const double E, std::vector<Particle> &out) {
        std::vector<Particle> b = in;
        if (b.size() == 2) {
            auto &p = b[0], &q = b[1];
            double nx = p.x - q.x, ny = p.y - q.y;
            double nl = std::hypot(nx, ny);
            if (nl < 1e-9) { nx = 1; ny = 0; nl = 1; }
            nx /= nl; ny /= nl;
            const double d = (p.dx - q.dx) * nx + (p.dy - q.dy) * ny;
            const double mt = p.m + q.m;
            p.dx -= 2 * q.m / mt * d * nx; p.dy -= 2 * q.m / mt * d * ny;
            q.dx += 2 * p.m / mt * d * nx; q.dy += 2 * p.m / mt * d * ny;
        } else {
            double mx = 0, my = 0, mt = 0;
            for (const auto &p: b) { mx += p.m * p.x; my += p.m * p.y; mt += p.m; }
            mx /= mt; my /= mt;
            for (auto &p: b) {
                double nx = p.x - mx, ny = p.y - my;
                const double nl = std::hypot(nx, ny);
                if (nl < 1e-9) continue;
                nx /= nl; ny /= nl;
                const double d = p.dx * nx + p.dy * ny;
                if (d < 0) { p.dx -= 2 * d * nx; p.dy -= 2 * d * ny; } // make it outward
            }
        }
        // rescale speeds so the cluster's energy is exactly E (oscillator levels unchanged)
        double maxV = 0, osc = 0;
        for (const auto &p: b) { maxV = std::max(maxV, p.speed()); osc += p.oscillatorEnergy(); }
        double s = 1;
        if (maxV > 1e-12) {
            auto f = [&](const double k) {
                double e = osc;
                for (const auto &p: b) e += gammaOf(k * p.speed()) * p.m * C * C;
                return e;
            };
            if (!solveScale(f, E, V_LIMIT / maxV, s)) { s = 1; failed++; }
        }
        for (auto &p: b) { p.dx *= s; p.dy *= s; out.push_back(p); }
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
            double E = 0;
            for (const auto &p: c) E += p.energy();
            pending -= static_cast<int>(c.size());
            const int slots = MAX_PARTICLES - static_cast<int>(next.size()) - pending;
            if (energetic[root]) {
                if (create(c, E, slots, next)) { creations++; continue; }
                destructive++; // waves cancelled: no crest survived
            }
            bounce(c, E, next);
            bounces++;
        }
        particles = std::move(next);
    }

    void Model::update() {
        collideAll();
        std::vector<Particle> emitted;
        for (auto &p: particles)
            if (move(p) && static_cast<int>(particles.size() + emitted.size()) < MAX_PARTICLES && emit(p, emitted))
                emissions++;
        particles.insert(particles.end(), emitted.begin(), emitted.end());
        ticks++;
    }
}
