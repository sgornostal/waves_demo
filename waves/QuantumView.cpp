//
// Quantum screen of the waves lab. See QuantumView.h.
//

#include "QuantumView.h"

#include <algorithm>
#include <cmath>
#include <raylib.h>

#include "Ui.h"

namespace waves {
    namespace {
        using namespace quantum;

        constexpr int N = 401, PX0 = 40, PX1 = 820, BINS = 60, COPIES = 2000, LEVEL_BARS = 20;
        constexpr double SPEEDS[] = {0.25, 0.5, 1, 2, 4};
        constexpr float yPsi = 120, halfPsi = 72;       // panel 1: psi itself
        constexpr float yDen = 470, hDen = 210;         // panel 2: probability density
        constexpr float yHist = 680, hHist = 130;       // panel 3: measurement histogram

        float sx(const double x) { return PX0 + static_cast<float>(x) * (PX1 - PX0); }
        float sxi(const int i) { return sx(static_cast<double>(i) / (N - 1)); }

        Color phaseColor(const cd z, const float alpha = 1) {
            const float hue = static_cast<float>((std::arg(z) + kPi) / (2 * kPi) * 360.0);
            return Fade(ColorFromHSV(hue, 0.75f, 1.0f), alpha);
        }

        void walls(const float top, const float bottom) {
            DrawRectangle(PX0 - 6, static_cast<int>(top), 6, static_cast<int>(bottom - top), GRAY);
            DrawRectangle(PX1, static_cast<int>(top), 6, static_cast<int>(bottom - top), GRAY);
        }

        template<class F>
        void curve(F y, const float thick, const Color col) {
            for (int i = 1; i < N; i++) DrawLineEx({sxi(i - 1), y(i - 1)}, {sxi(i), y(i)}, thick, col);
        }
    }

    QuantumView::QuantumView() {
        posCounts.assign(BINS, 0);
        eCounts.assign(NMODES + 1, 0);
        prepare();
    }

    void QuantumView::setMessage(std::string l1, std::string l2) {
        line1 = std::move(l1);
        line2 = std::move(l2);
    }

    void QuantumView::prepare() {
        switch (preset) {
            case Preset::Level:
                state = level(n);
                setMessage(TextFormat("Energy level %d: a standing wave whose phase clock turns at E = n^2 E1 = %d E1. "
                                      "|psi|^2 never changes.", n, n * n),
                           TextFormat("Its %d zeros stay fixed (same count as string mode %d). The colors cycling = "
                                      "the clock; only phase moves.", n + 1, n));
                break;
            case Preset::Mix:
                state = mix(n, m);
                setMessage(TextFormat("Levels %d + %d: clocks at %d and %d E1 drift in and out of step, so |psi|^2 "
                                      "sloshes (beat %d E1).", n, m, n * n, m * m, std::abs(m * m - n * n)),
                           "Only zeros both levels share stay fixed (e.g. x = 1/2 for 2 + 4): the string's gcd rule "
                           "survives.");
                break;
            case Preset::Packet:
                state = packet(0.25, 0.05, n * kPi);
                setMessage(TextFormat("Gaussian packet: levels around %d, momentum k = %d pi. Moves like a particle "
                                      "and bounces off the walls.", n, n),
                           "Its clocks (n^2) drift apart so it spreads... at T/2 it is a mirror image, at T every "
                           "clock is back: full revival.");
                break;
        }
        t = 0;
        lastX = -1;
        tracker.reset(N);
        trackedFrames = 0;
        posTotal = eTotal = 0;
        std::fill(posCounts.begin(), posCounts.end(), 0);
        std::fill(eCounts.begin(), eCounts.end(), 0);
    }

    void QuantumView::frame() {
        using ui::button;
        using ui::stepper;

        if (IsKeyPressed(KEY_SPACE)) paused = !paused;

        const CSamples psi = sample(state, N);
        const Samples den = density(psi);
        const Samples mag = magnitude(psi);
        tracker.push(mag);
        trackedFrames++;
        const Stats st = stats(state);
        const auto probs = levelProbs(state);

        double amax = 1e-9, dmax = 1e-9;
        for (int i = 0; i < N; i++) {
            amax = std::max(amax, mag[i]);
            dmax = std::max(dmax, den[i]);
        }
        scaleAmp = std::max(amax, scaleAmp * 0.98);  // grows at once, shrinks slowly
        scaleDen = std::max(dmax, scaleDen * 0.98);

        ClearBackground(Color{18, 18, 22, 255});

        // ---- panel 1: psi = Re + i Im ----
        DrawText("Wave function psi = Re + i Im   (blue Re, orange Im, white |psi|)", PX0, 16, 18, RAYWHITE);
        DrawLine(PX0, static_cast<int>(yPsi), PX1, static_cast<int>(yPsi), Color{50, 50, 55, 255});
        walls(yPsi - halfPsi, yPsi + halfPsi);
        const auto ya = [&](const double v) { return yPsi - static_cast<float>(v / scaleAmp) * halfPsi; };
        curve([&](const int i) { return ya(mag[i]); }, 1, Fade(RAYWHITE, 0.35f));
        curve([&](const int i) { return ya(-mag[i]); }, 1, Fade(RAYWHITE, 0.35f));
        curve([&](const int i) { return ya(psi[i].imag()); }, 2, ORANGE);
        curve([&](const int i) { return ya(psi[i].real()); }, 2, SKYBLUE);

        // ---- panel 2: probability density, colored by phase ----
        const bool watched = trackedFrames > 240;
        const auto fp = tracker.fixedPoints();
        std::string title = "Probability |psi|^2   (color = phase of psi)";
        title += watched ? TextFormat("   zeros that stay fixed: %d", static_cast<int>(fp.size()))
                         : "   watching for fixed zeros...";
        DrawText(title.c_str(), PX0, static_cast<int>(yDen - hDen - 30), 18, RAYWHITE);
        walls(yDen - hDen, yDen);
        const float colW = static_cast<float>(PX1 - PX0) / (N - 1) + 1;
        for (int i = 0; i < N; i++) {
            const float h = static_cast<float>(den[i] / scaleDen) * hDen;
            DrawRectangleRec({sxi(i) - colW / 2, yDen - h, colW, h}, phaseColor(psi[i], 0.85f));
        }
        DrawLine(PX0, static_cast<int>(yDen), PX1, static_cast<int>(yDen), GRAY);
        if (watched) for (const double x: fp) DrawCircleV({sx(x), yDen}, 5, RED);
        // <x> and the spread dx
        DrawLineEx({sx(st.x), yDen - hDen}, {sx(st.x), yDen}, 1.5f, Fade(RAYWHITE, 0.7f));
        DrawLineEx({sx(st.x - st.dx), yDen + 10}, {sx(st.x + st.dx), yDen + 10}, 3, RAYWHITE);
        DrawText("<x> +- dx", static_cast<int>(sx(st.x + st.dx) + 6), static_cast<int>(yDen + 4), 14, LIGHTGRAY);
        if (lastX >= 0 && lastXAge < 180) {
            const float a = 1 - lastXAge / 180.0f;
            DrawLineEx({sx(lastX), yDen - hDen}, {sx(lastX), yDen}, 3, Fade(PINK, a));
            DrawText(TextFormat("found here: x = %.3f", lastX), static_cast<int>(sx(lastX) + 6),
                     static_cast<int>(yDen - hDen), 16, Fade(PINK, a));
            lastXAge++;
        }
        // phase legend
        for (int k = 0; k < 120; k++)
            DrawRectangle(PX1 - 160 + k, static_cast<int>(yDen - hDen - 26), 1, 12,
                          phaseColor(std::polar(1.0, -kPi + 2 * kPi * (k + 0.5) / 120)));
        DrawText("-pi   phase   +pi", PX1 - 160, static_cast<int>(yDen - hDen - 12), 12, GRAY);

        // ---- panel 3: histogram of measured positions ----
        DrawText(posTotal ? TextFormat("Positions measured on %d copies (bars) vs |psi|^2 at that moment (yellow)",
                                       posTotal)
                          : "Positions measured on many copies appear here  (button 'x on copies')",
                 PX0, static_cast<int>(yHist - hHist - 26), 18, RAYWHITE);
        DrawLine(PX0, static_cast<int>(yHist), PX1, static_cast<int>(yHist), GRAY);
        if (posTotal) {
            double pmax = 1e-9;
            for (const int c: posCounts) pmax = std::max(pmax, static_cast<double>(c) / posTotal);
            for (const double d: predicted) pmax = std::max(pmax, d / BINS);
            const float bw = static_cast<float>(PX1 - PX0) / BINS;
            for (int b = 0; b < BINS; b++) {
                const float h = static_cast<float>(posCounts[b] / (posTotal * pmax)) * hHist;
                DrawRectangleRec({PX0 + b * bw + 1, yHist - h, bw - 2, h}, Color{90, 140, 90, 255});
            }
            curve([&](const int i) { return yHist - static_cast<float>(predicted[i] / BINS / pmax) * hHist; }, 2,
                  YELLOW);
        }

        DrawText(line1.c_str(), PX0, 742, 16, LIGHTGRAY);
        DrawText(line2.c_str(), PX0, 764, 16, LIGHTGRAY);
        DrawText("hbar = 1, box width 1, E_n = n^2 E1.  Uncertainty: dx * dp is never below 1/2.", PX0, 786, 16,
                 GRAY);

        // ---- controls ----
        constexpr float cx = 870;
        DrawText("Prepare", static_cast<int>(cx), 14, 20, GREEN);
        const char *presetNames[] = {"level n", "n + m", "packet"};
        for (int i = 0; i < 3; i++)
            if (button({cx + i * 102.0f, 40, 96, 30}, presetNames[i], static_cast<int>(preset) == i)) {
                preset = static_cast<Preset>(i);
                prepare();
            }
        if (const int d = stepper(cx, 78, preset == Preset::Packet ? "k = n pi" : "n", TextFormat("%d", n))) {
            n = std::clamp(n + d, preset == Preset::Packet ? 0 : 1, preset == Preset::Packet ? 20 : 10);
            prepare();
        }
        if (preset == Preset::Mix)
            if (const int d = stepper(cx, 112, "m", TextFormat("%d", m))) {
                m = std::clamp(m + d, 1, 10);
                prepare();
            }

        DrawText("Measure", static_cast<int>(cx), 152, 20, GREEN);
        if (button({cx, 178, 150, 30}, "measure x")) {
            lastX = measurePosition(state, rng);
            lastXAge = 0;
            posTotal = eTotal = 0;
            tracker.reset(N);
            trackedFrames = 0;
            setMessage(TextFormat("Measured position x = %.3f (random, weighted by |psi|^2). psi collapsed to a "
                                  "narrow bump there.", lastX),
                       "Narrow in x means wide in p (dx * dp >= 1/2): see the level bars, many energies are "
                       "possible now.");
        }
        if (button({cx + 160, 178, 150, 30}, "measure E")) {
            const auto before = levelProbs(state);
            const int got = measureEnergy(state, rng);
            posTotal = eTotal = 0;
            tracker.reset(N);
            trackedFrames = 0;
            setMessage(TextFormat("Measured energy: level %d (it had probability %.0f%%). psi collapsed to that "
                                  "level, now stationary.", got, 100 * before[got - 1]),
                       TextFormat("Measure E again: %d every time. Measure x and the energy spreads out again.", got));
        }
        if (button({cx, 214, 150, 30}, "x on copies")) {
            std::fill(posCounts.begin(), posCounts.end(), 0);
            for (const double x: drawPositions(state, rng, COPIES)) posCounts[std::min(BINS - 1, int(x * BINS))]++;
            posTotal = COPIES;
            predicted = den;
            setMessage(TextFormat("%d copies of this state, each measured once: every single result is random,",
                                  COPIES),
                       "but together they follow |psi|^2 (the Born rule). Copies are thrown away: psi above is "
                       "untouched.");
        }
        if (button({cx + 160, 214, 150, 30}, "E on copies")) {
            std::fill(eCounts.begin(), eCounts.end(), 0);
            for (const int e: drawEnergies(state, rng, COPIES)) eCounts[e]++;
            eTotal = COPIES;
            predictedE = probs;
            setMessage(TextFormat("%d copies, energy measured on each: white ticks = fraction that gave level n,",
                                  COPIES),
                       "bars = |c_n|^2 predicted. Energy probabilities don't change in time (energy is conserved).");
        }
        if (const int d = stepper(cx, 254, "speed", TextFormat("x %.2g", SPEEDS[speedIdx])))
            speedIdx = std::clamp(speedIdx + d, 0, 4);
        if (button({cx, 288, 150, 28}, paused ? "play" : "pause", paused)) paused = !paused;
        if (button({cx + 160, 288, 150, 28}, "restart")) prepare();

        // ---- readouts ----
        float ry = 332;
        const auto row = [&](const char *txt, const Color c = RAYWHITE) {
            DrawText(txt, static_cast<int>(cx), static_cast<int>(ry), 16, c);
            ry += 22;
        };
        row(TextFormat("time  %.0f   = %.3f T   (T = revival)", t, t / T_REV));
        row(TextFormat("total probability  %.6f", st.norm));
        row(TextFormat("<x> = %.3f   dx = %.3f", st.x, st.dx));
        row(TextFormat("<p> = %+.1f   dp = %.1f", st.p, st.dp));
        row(TextFormat("dx * dp = %.3f   (>= 0.5)", st.dx * st.dp), st.dx * st.dp < 0.55 ? GOLD : RAYWHITE);
        row(TextFormat("<E> = %.2f E1", st.E / E1));

        // ---- level probabilities ----
        DrawText("Energy levels: |c_n|^2", static_cast<int>(cx), 478, 18, GREEN);
        constexpr float base = 650, bw = 14;
        double pmax = 1e-9;
        for (int k = 0; k < LEVEL_BARS; k++) pmax = std::max(pmax, probs[k]);
        if (eTotal) for (int k = 0; k < LEVEL_BARS; k++) pmax = std::max(pmax, eCounts[k + 1] / double(eTotal));
        DrawLine(static_cast<int>(cx), static_cast<int>(base), static_cast<int>(cx + LEVEL_BARS * (bw + 2)),
                 static_cast<int>(base), GRAY);
        for (int k = 0; k < LEVEL_BARS; k++) {
            const float x = cx + k * (bw + 2);
            const float h = static_cast<float>(probs[k] / pmax) * 140;
            DrawRectangleRec({x, base - h, bw, h}, phaseColor(state.c[k]));
            if (eTotal) {
                const float ho = static_cast<float>(eCounts[k + 1] / double(eTotal) / pmax) * 140;
                if (eCounts[k + 1]) DrawRectangleRec({x - 1, base - ho - 1, bw + 2, 3}, RAYWHITE);
            }
            if (k == 0 || (k + 1) % 5 == 0)
                DrawText(TextFormat("%d", k + 1), static_cast<int>(x + 2), static_cast<int>(base + 6), 12, GRAY);
        }
        DrawText("bar color = phase of c_n (each turns at its own n^2 speed)", static_cast<int>(cx),
                 static_cast<int>(base + 24), 12, GRAY);
        if (eTotal) DrawText("white ticks = measured fractions", static_cast<int>(cx), static_cast<int>(base + 40),
                             12, GRAY);

        if (!paused) {
            evolve(state, SPEEDS[speedIdx]);
            t += SPEEDS[speedIdx];
        }
    }
}
