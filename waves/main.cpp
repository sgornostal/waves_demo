// Waves lab: two standing waves on strings with fixed ends, combined with an operation.
// Shows fixed points (nodes), the mode spectrum of the result, and its rebuild from K modes.

#include <algorithm>
#include <cmath>
#include <string>
#include <vector>
#include <raylib.h>

#include "Waves.h"

using namespace waves;

namespace {
    constexpr int W = 1200, H = 820, N = 401;
    constexpr int PX0 = 40, PX1 = 820; // string x range on screen

    enum class Op { Add, Sub, Mul, Intensity, Split, Pluck };

    struct OpInfo {
        Op op;
        const char *label;
        double range; // max |result| for display scaling
        const char *line1;
        const char *line2;
    };

    const OpInfo OPS[] = {
        {Op::Add, "A + B", 2, "Superposition: values add point by point. Same mode with opposite phase cancels.",
         "Fixed points = the ones A and B share: mode n + mode m keeps gcd(n,m)+1 of them."},
        {Op::Sub, "A - B", 2, "Subtraction = adding B shifted by half a turn (phase + pi).",
         "Same fixed points as A + B. A - A is flat: every point fixed."},
        {Op::Mul, "A x B", 1, "Modulation: sin(a) sin(b) = 1/2 [cos(a-b) - cos(a+b)] -> new frequencies appear.",
         "Fixed points = all of A's plus all of B's (product is zero where either is)."},
        {Op::Intensity, "|A+B|^2", 4, "Intensity: what a detector sees. Never negative, wiggles twice as fast.",
         "Zeros are interference minima; quantum probability is this for the wavefunction."},
        {Op::Split, "split A", 1, "A standing wave is two travelling waves moving opposite ways:",
         "sin(kx) cos(wt) = 1/2 sin(kx - wt) + 1/2 sin(kx + wt). Faint lines = the two movers."},
        {Op::Pluck, "pluck", 1, "Click the result string to pluck it there. Any shape = sum of modes b_n sin(n pi x),",
         "each mode then rings at its own speed. Plucking on a node of mode n removes mode n."},
    };

    bool button(const Rectangle r, const char *label, const bool active = false) {
        const bool hover = CheckCollisionPointRec(GetMousePosition(), r);
        DrawRectangleRec(r, active ? Color{60, 90, 140, 255} : hover ? Color{55, 55, 60, 255} : Color{38, 38, 42, 255});
        DrawRectangleLinesEx(r, 1, active ? SKYBLUE : GRAY);
        const int tw = MeasureText(label, 16);
        DrawText(label, static_cast<int>(r.x + (r.width - tw) / 2), static_cast<int>(r.y + (r.height - 16) / 2), 16,
                 RAYWHITE);
        return hover && IsMouseButtonPressed(MOUSE_BUTTON_LEFT);
    }

    float sx(const int i) { return PX0 + (PX1 - PX0) * static_cast<float>(i) / (N - 1); }

    void drawCurve(const Samples &s, const float cy, const float half, const double range, const Color col,
                   const float thick = 2) {
        for (int i = 1; i < N; i++)
            DrawLineEx({sx(i - 1), cy - static_cast<float>(s[i - 1] / range) * half},
                       {sx(i), cy - static_cast<float>(s[i] / range) * half}, thick, col);
    }

    // A string panel: baseline, end posts, curve, fixed points from the tracker.
    void drawString(const char *title, const Samples &s, const float cy, const float half, const double range,
                    const Color col, const NodeTracker &tr) {
        DrawLine(PX0, static_cast<int>(cy), PX1, static_cast<int>(cy), Color{50, 50, 55, 255});
        DrawRectangle(PX0 - 6, static_cast<int>(cy - half), 6, static_cast<int>(2 * half), GRAY);
        DrawRectangle(PX1, static_cast<int>(cy - half), 6, static_cast<int>(2 * half), GRAY);
        drawCurve(s, cy, half, range, col);
        const auto fp = tr.fixedPoints();
        std::string txt = title;
        if (tr.maxAll() < 1e-9) txt += "   flat: fully cancelled, every point is fixed";
        else {
            txt += "   fixed points: " + std::to_string(fp.size());
            for (const double x: fp)
                DrawCircleV({PX0 + static_cast<float>(x) * (PX1 - PX0), cy}, 5, RED);
        }
        DrawText(txt.c_str(), PX0, static_cast<int>(cy - half - 22), 18, RAYWHITE);
    }

    // +/- control row: "label  [-] value [+]"; returns -1, 0 or +1
    int stepper(const float x, const float y, const char *label, const char *value) {
        DrawText(label, static_cast<int>(x), static_cast<int>(y + 6), 16, GRAY);
        int r = 0;
        if (button({x + 80, y, 30, 28}, "-")) r = -1;
        DrawText(value, static_cast<int>(x + 120), static_cast<int>(y + 6), 16, RAYWHITE);
        if (button({x + 200, y, 30, 28}, "+")) r = +1;
        return r;
    }

    bool editMode(Mode &m, const float x, const float y, const char *name, const Color col) {
        DrawText(name, static_cast<int>(x), static_cast<int>(y), 20, col);
        bool changed = false;
        if (const int d = stepper(x, y + 26, "mode n", TextFormat("%d", m.n))) {
            m.n = std::clamp(m.n + d, 1, 8);
            changed = true;
        }
        if (const int d = stepper(x, y + 60, "amp", TextFormat("%.2f", m.amp))) {
            m.amp = std::clamp(m.amp + 0.25 * d, 0.0, 1.0);
            changed = true;
        }
        if (const int d = stepper(x, y + 94, "phase", TextFormat("%.2f pi", m.phase / kPi))) {
            m.phase = std::fmod(m.phase + d * kPi / 4 + 4 * kPi, 2 * kPi);
            changed = true;
        }
        return changed;
    }
}

int main() {
    SetConfigFlags(FLAG_MSAA_4X_HINT);
    InitWindow(W, H, "waves lab");
    SetTargetFPS(60);

    Mode a{2, 1.0, 0.0}, b{3, 1.0, 0.0};
    int opIdx = 0, K = 6;
    bool paused = false, showRebuild = true;
    double t = 0, pluckAt = 0.5;
    NodeTracker trA, trB, trR;
    std::vector<double> pluckB;
    auto resetTrackers = [&] { trA.reset(N); trB.reset(N); trR.reset(N); };
    auto rePluck = [&] {
        const Samples shape = pluck(pluckAt, 1.0, N);
        pluckB.clear();
        for (int n = 1; n <= 40; n++) pluckB.push_back(project(shape, n));
    };
    resetTrackers();
    rePluck();

    constexpr float yA = 110, yB = 270, yR = 520, half = 55, halfR = 110;

    while (!WindowShouldClose()) {
        const OpInfo &op = OPS[opIdx];
        if (IsKeyPressed(KEY_SPACE)) paused = !paused;

        // ---- compute ----
        const Samples sa = a.sample(t, N), sb = b.sample(t, N);
        Samples r;
        switch (op.op) {
            case Op::Add: r = add(sa, sb); break;
            case Op::Sub: r = sub(sa, sb); break;
            case Op::Mul: r = mul(sa, sb); break;
            case Op::Intensity: r = square(add(sa, sb)); break;
            case Op::Split: r = sa; break;
            case Op::Pluck: {
                r.assign(N, 0.0);
                for (size_t k = 0; k < pluckB.size(); k++) {
                    const Mode m{static_cast<int>(k + 1), pluckB[k], 0.0};
                    r = add(r, m.sample(t, N));
                }
                break;
            }
        }
        trA.push(sa);
        trB.push(sb);
        trR.push(r);
        std::vector<double> coef;
        for (int n = 1; n <= 12; n++) coef.push_back(project(r, n));

        // ---- draw ----
        BeginDrawing();
        ClearBackground(Color{18, 18, 22, 255});

        drawString("Wave A", sa, yA, half, 1, SKYBLUE, trA);
        drawString("Wave B", sb, yB, half, 1, ORANGE, trB);
        DrawText(TextFormat("Result: %s", op.label), PX0, static_cast<int>(yR - halfR - 52), 22, GREEN);
        if (op.op == Op::Split) {
            drawCurve(travelling(a.n, a.amp / 2, -a.phase, +1, t, N), yR, halfR, op.range, Fade(SKYBLUE, 0.45f), 1.5f);
            drawCurve(travelling(a.n, a.amp / 2, a.phase, -1, t, N), yR, halfR, op.range, Fade(PINK, 0.45f), 1.5f);
        }
        drawString("", r, yR, halfR, op.range, GREEN, trR);
        if (showRebuild) {
            const std::vector<double> firstK(coef.begin(), coef.begin() + std::min<int>(K, coef.size()));
            drawCurve(synth(firstK, N), yR, halfR, op.range, Fade(YELLOW, 0.8f), 1.2f);
        }
        if (op.op == Op::Pluck) {
            const float px = PX0 + static_cast<float>(pluckAt) * (PX1 - PX0);
            DrawLine(static_cast<int>(px), static_cast<int>(yR - halfR), static_cast<int>(px),
                     static_cast<int>(yR + halfR), Fade(PINK, 0.5f));
            const Vector2 m = GetMousePosition();
            if (IsMouseButtonPressed(MOUSE_BUTTON_LEFT) && m.x > PX0 && m.x < PX1 && std::abs(m.y - yR) < halfR) {
                pluckAt = std::clamp((m.x - PX0) / static_cast<double>(PX1 - PX0), 0.02, 0.98);
                rePluck();
                t = 0;
                resetTrackers();
            }
        }
        DrawText(op.line1, PX0, H - 70, 16, LIGHTGRAY);
        DrawText(op.line2, PX0, H - 46, 16, LIGHTGRAY);

        // ---- controls ----
        constexpr float cx = 870;
        bool changed = false;
        if (op.op != Op::Pluck) {
            changed |= editMode(a, cx, 20, "Wave A", SKYBLUE);
            if (op.op != Op::Split) changed |= editMode(b, cx, 160, "Wave B", ORANGE);
        }
        DrawText("Operation", static_cast<int>(cx), 300, 20, GREEN);
        for (int i = 0; i < 6; i++) {
            const Rectangle rr{cx + (i % 3) * 102, 328 + (i / 3) * 36.0f, 96, 30};
            if (button(rr, OPS[i].label, i == opIdx)) {
                opIdx = i;
                t = 0;
                changed = true;
            }
        }
        if (const int d = stepper(cx, 410, "rebuild K", TextFormat("%d modes", K))) K = std::clamp(K + d, 1, 12);
        if (button({cx, 446, 140, 28}, showRebuild ? "hide rebuild" : "show rebuild", showRebuild))
            showRebuild = !showRebuild;
        if (button({cx + 150, 446, 140, 28}, paused ? "play" : "pause", paused)) paused = !paused;
        if (changed) resetTrackers();

        // ---- spectrum of the result ----
        DrawText("Mode content of result (b_n now)", static_cast<int>(cx), 494, 16, GRAY);
        const float base = 640, bw = 22;
        DrawLine(static_cast<int>(cx), static_cast<int>(base), static_cast<int>(cx + 12 * (bw + 4)),
                 static_cast<int>(base), GRAY);
        double cmax = 1e-9;
        for (const double c: coef) cmax = std::max(cmax, std::abs(c));
        cmax = std::max(cmax, op.range * 0.5);
        for (int n = 1; n <= 12; n++) {
            const float h = static_cast<float>(coef[n - 1] / cmax) * 110;
            const float x = cx + (n - 1) * (bw + 4);
            DrawRectangle(static_cast<int>(x), static_cast<int>(h > 0 ? base - h : base), static_cast<int>(bw),
                          static_cast<int>(std::abs(h)), n <= K && showRebuild ? YELLOW : GREEN);
            DrawText(TextFormat("%d", n), static_cast<int>(x + 6), static_cast<int>(base + 118), 14, GRAY);
        }
        DrawText("yellow = modes used by the rebuild line", static_cast<int>(cx), static_cast<int>(base + 140), 14,
                 GRAY);

        EndDrawing();
        if (!paused) t += 1;
    }

    CloseWindow();
    return 0;
}
