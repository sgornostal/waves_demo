#include <algorithm>
#include <raylib.h>

#include "model/Model.h"

namespace {
    constexpr Color COLORS[] = {SKYBLUE, GREEN, ORANGE};

    // Plot of the last superposition that decided a collision, crests marked with the child's color.
    void drawWavePanel(const qnt::WaveSnapshot &w, const int x, const int y, const int pw, const int ph) {
        DrawRectangle(x, y, pw, ph, Fade(BLACK, 0.75f));
        DrawRectangleLines(x, y, pw, ph, DARKGRAY);
        DrawText(w.samples.empty() ? "sum of waves: no creation yet"
                     : w.created ? "last sum of waves -> created"
                     : "last sum of waves -> cancelled (bounce)", x + 6, y + 4, 12, GRAY);
        if (w.samples.empty()) return;
        const float mid = y + ph * 0.55f, amp = ph * 0.38f;
        const float th = mid - w.threshold * amp;
        DrawLine(x, static_cast<int>(mid), x + pw, static_cast<int>(mid), DARKGRAY);
        for (int i = 0; i < pw; i += 6) DrawLine(x + i, static_cast<int>(th), x + i + 3, static_cast<int>(th), GRAY);
        const int n = static_cast<int>(w.samples.size());
        for (int i = 1; i < n; i++) {
            const float x0 = x + pw * (i - 1) / static_cast<float>(n - 1), x1 = x + pw * i / static_cast<float>(n - 1);
            DrawLineV({x0, mid - w.samples[i - 1] * amp}, {x1, mid - w.samples[i] * amp}, RAYWHITE);
        }
        for (size_t j = 0; j < w.crestAt.size(); j++) {
            const float cx = x + pw * w.crestAt[j];
            const int idx = std::clamp(static_cast<int>(w.crestAt[j] * (n - 1) + 0.5f), 0, n - 1);
            DrawCircleV({cx, mid - w.samples[idx] * amp}, 4, COLORS[w.crestType[j]]);
        }
    }
}

int main() {
    constexpr int W = 1000, H = 700;
    InitWindow(W, H, "demo_engine");
    SetTargetFPS(60);

    auto model = qnt::Model(200, W, H);
    model.init();

    bool paused = false, trails = true;

    // trails: draw into a texture and fade it a bit every frame
    RenderTexture2D canvas = LoadRenderTexture(W, H);
    BeginTextureMode(canvas);
    ClearBackground(BLACK);
    EndTextureMode();

    while (!WindowShouldClose()) {
        if (IsKeyPressed(KEY_SPACE)) paused = !paused;
        if (IsKeyPressed(KEY_R)) model.init();
        if (IsKeyPressed(KEY_T)) trails = !trails;
        if (!paused || IsKeyPressed(KEY_N)) model.update();

        BeginTextureMode(canvas);
        if (trails) DrawRectangle(0, 0, W, H, Fade(BLACK, 0.12f));
        else ClearBackground(BLACK);
        for (const auto &p: model.particles) {
            double ox, oy;
            p.displacement(ox, oy);
            const float glow = std::min(0.6f, 0.04f * static_cast<float>(p.n)); // brighter = more excited
            DrawCircleV({static_cast<float>(p.x + ox), static_cast<float>(p.y + oy)}, static_cast<float>(p.r),
                        ColorBrightness(COLORS[p.type], glow));
        }
        EndTextureMode();

        BeginDrawing();
        ClearBackground(BLACK);
        DrawTextureRec(canvas.texture, {0, 0, static_cast<float>(W), -static_cast<float>(H)}, {0, 0}, WHITE);

        int byType[qnt::PT_COUNT] = {};
        double dil = 0;
        for (const auto &p: model.particles) {
            byType[p.type]++;
            dil += 1.0 / p.gamma();
        }
        const double N = std::max<double>(1, model.particles.size());
        const double e = model.totalEnergy();
        const double drift = (e - model.initialEnergy) / model.initialEnergy * 100.0;
        DrawRectangle(0, 0, 360, 140, Fade(BLACK, 0.7f));
        DrawText(TextFormat("tick %ld   particles %d   fps %d", model.ticks,
                            static_cast<int>(model.particles.size()), GetFPS()), 8, 8, 16, RAYWHITE);
        DrawText(TextFormat("r=%d: %d   r=%d: %d   r=%d: %d", qnt::PT[0], byType[0], qnt::PT[1], byType[1],
                            qnt::PT[2], byType[2]), 8, 28, 16, RAYWHITE);
        DrawText(TextFormat("E %.3f   drift %+.1e%%", e, drift), 8, 48, 16, RAYWHITE);
        DrawText(TextFormat("avg clock rate dtau/dt %.3f", dil / N), 8, 68, 16, RAYWHITE);
        DrawText(TextFormat("create %ld emit %ld cancel %ld bounce %ld", model.creations, model.emissions,
                            model.destructive, model.bounces), 8, 88, 16, RAYWHITE);
        DrawText(paused ? "PAUSED  [N] step" : "[SPACE] pause [R] reset [T] trails", 8, 114, 14, GRAY);
        drawWavePanel(model.lastWave, 8, H - 128, 340, 120);
        EndDrawing();
    }

    UnloadRenderTexture(canvas);
    CloseWindow();
    return 0;
}
