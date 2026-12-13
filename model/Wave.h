//
// Wave interface + superposition of waves.
//

#ifndef DEMO_ENGINE_WAVE_H
#define DEMO_ENGINE_WAVE_H

#include <vector>

namespace qnt {
    // A single harmonic wave  psi(t) = A * sin(omega * t + phi)
    class Wave {
    public:
        virtual ~Wave() = default;

        virtual double amplitude() const = 0; // A
        virtual double frequency() const = 0; // omega, rad per tick (lab frame)
        virtual double phase() const = 0; // phi, rad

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

        // All crests in [0, window] with height >= threshold * maxAmplitude().
        std::vector<Crest> crests(double window, double threshold, int samples = 512) const;

    private:
        std::vector<const Wave *> waves;
    };
}

#endif //DEMO_ENGINE_WAVE_H
