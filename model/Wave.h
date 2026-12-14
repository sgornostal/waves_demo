//
// Wave interface + superposition of waves.
//

#ifndef DEMO_ENGINE_WAVE_H
#define DEMO_ENGINE_WAVE_H

#include <vector>

#include "Vec3.h"

namespace qnt {
    // A harmonic wave  psi(t) = A * sin(omega * t + phi), travelling with wavevector k.
    // The phase phi is the wave's clock: time as a point on a circle.
    class Wave {
    public:
        virtual ~Wave() = default;

        virtual double amplitude() const = 0; // A
        virtual double frequency() const = 0; // omega, rad per tick (lab frame)
        virtual double phase() const = 0; // phi, rad
        virtual Vec3 wavevector() const = 0; // k; momentum p = HBAR * k

        double valueAt(double t) const;
    };

    // A crest (local maximum) of a superposition.
    struct Crest {
        double t; // time of the crest inside the window
        double height; // psi(t)
        double omega; // local frequency, from spacing to neighbouring crests
    };

    // Sum of several waves. Does not own them.
    class Superposition {
    public:
        explicit Superposition(std::vector<const Wave *> waves);

        double valueAt(double t) const;

        double maxAmplitude() const; // sum of |A_i|, upper bound of psi

        double minFrequency() const;

        // Sum of wavevectors, each first moved into the tangent plane at unit point `at`.
        Vec3 totalWavevector(const Vec3 &at) const;

        // All crests in [0, window] with height >= threshold * maxAmplitude().
        std::vector<Crest> crests(double window, double threshold, int samples = 512) const;

    private:
        std::vector<const Wave *> waves;
    };
}

#endif //DEMO_ENGINE_WAVE_H
