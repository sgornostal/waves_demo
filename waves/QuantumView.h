//
// Quantum screen of the waves lab: a particle in a box (complex wave function), measurements, statistics.
//

#ifndef DEMO_ENGINE_QUANTUM_VIEW_H
#define DEMO_ENGINE_QUANTUM_VIEW_H

#include <random>
#include <string>
#include <vector>

#include "Quantum.h"
#include "Waves.h"

namespace waves {
    class QuantumView {
    public:
        QuantumView();
        void frame(); // update + draw one frame (call between BeginDrawing / EndDrawing)

    private:
        enum class Preset { Level, Mix, Packet };

        void prepare();
        void setMessage(std::string l1, std::string l2);

        quantum::State state;
        Preset preset = Preset::Level;
        int n = 2, m = 3, speedIdx = 2;
        bool paused = false;
        double t = 0;
        NodeTracker tracker;
        int trackedFrames = 0;
        double scaleAmp = 1, scaleDen = 1;
        std::mt19937 rng{std::random_device{}()};

        // single (collapsing) measurement marker
        double lastX = -1;
        int lastXAge = 0;

        // statistics of many copies (no collapse)
        std::vector<int> posCounts, eCounts;
        int posTotal = 0, eTotal = 0;
        Samples predicted;           // |psi|^2 when the copies were measured
        std::vector<double> predictedE;

        std::string line1, line2;
    };
}

#endif //DEMO_ENGINE_QUANTUM_VIEW_H
