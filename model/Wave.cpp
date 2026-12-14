//
// Wave interface + superposition of waves.
//

#include "Wave.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>

namespace qnt {
    double Wave::valueAt(const double t) const {
        return amplitude() * std::sin(frequency() * t + phase());
    }

    Superposition::Superposition(std::vector<const Wave *> waves) : waves(std::move(waves)) {
    }

    double Superposition::valueAt(const double t) const {
        double v = 0;
        for (const auto *w: waves) v += w->valueAt(t);
        return v;
    }

    double Superposition::maxAmplitude() const {
        double a = 0;
        for (const auto *w: waves) a += std::abs(w->amplitude());
        return a;
    }

    double Superposition::minFrequency() const {
        double m = std::numeric_limits<double>::max();
        for (const auto *w: waves) m = std::min(m, w->frequency());
        return m;
    }

    Vec3 Superposition::totalWavevector(const Vec3 &at) const {
        Vec3 k;
        for (const auto *w: waves) k += transport(at, w->wavevector());
        return k;
    }

    std::vector<Crest> Superposition::crests(const double window, const double threshold, const int samples) const {
        const double dt = window / (samples - 1);
        std::vector<double> v(samples);
        for (int i = 0; i < samples; i++) v[i] = valueAt(i * dt);

        // every positive local maximum (refined with a parabola through 3 samples)
        std::vector<Crest> all;
        for (int i = 1; i < samples - 1; i++) {
            if (v[i] > 0 && v[i] > v[i - 1] && v[i] >= v[i + 1]) {
                const double den = v[i - 1] - 2 * v[i] + v[i + 1];
                const double off = den != 0 ? 0.5 * (v[i - 1] - v[i + 1]) / den : 0;
                const double t = (i + off) * dt;
                all.push_back({t, valueAt(t), 0});
            }
        }

        // local frequency from spacing between neighbouring crests
        double meanOmega = 0, aSum = 0;
        for (const auto *w: waves) {
            meanOmega += w->amplitude() * w->frequency();
            aSum += w->amplitude();
        }
        meanOmega = aSum > 0 ? meanOmega / aSum : 0;
        for (size_t i = 0; i < all.size(); i++) {
            double gap = 0;
            int k = 0;
            if (i > 0) { gap += all[i].t - all[i - 1].t; k++; }
            if (i + 1 < all.size()) { gap += all[i + 1].t - all[i].t; k++; }
            all[i].omega = k ? 2 * std::numbers::pi / (gap / k) : meanOmega;
        }

        const double cut = threshold * maxAmplitude();
        std::erase_if(all, [&](const Crest &c) { return c.height < cut; });
        return all;
    }
}
