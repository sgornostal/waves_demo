#include <algorithm>
#include <cmath>
#include <raylib.h>

#include "model/Model.h"

namespace {
    constexpr int W = 1000, H = 800;
    constexpr float CY = 410, CX_FRONT = 255, CX_BACK = 745;
    constexpr Color COLORS[] = {SKYBLUE, GREEN, ORANGE};

    struct View {
        float yaw = 0, pitch = 0.3f;

        qnt::Vec3 rotate(const qnt::Vec3 &p) const {
            const double cy = std::cos(yaw), sy = std::sin(yaw), cp = std::cos(pitch), sp = std::sin(pitch);
            const double x = p.x * cy + p.z * sy, z = -p.x * sy + p.z * cy;
            return {x, p.y * cp - z * sp, p.y * sp + z * cp};
        }

        // Screen point; front hemisphere on the left disc, back on the right disc (seen from behind).
        Vector2 project(const qnt::Vec3 &p, bool &front) const {
            const qnt::Vec3 q = rotate(p);
            front = q.z >= 0;
            return front
                       ? Vector2{CX_FRONT + static_cast<float>(q.x), CY - static_cast<float>(q.y)}
                       : Vector2{CX_BACK - static_cast<float>(q.x), CY - static_cast<float>(q.y)};
        }
    };

    void drawWavePanel(const qnt::WaveSnapshot &w, const int x, const int y, const int pw, const int ph) {
        DrawRectangle(x, y, pw, ph, Fade(BLACK, 0.75f));
        DrawRectangleLines(x, y, pw, ph, DARKGRAY);
        DrawText(w.samples.empty() ? "sum of waves: no creation yet"
                     : w.created ? "last sum of waves -> created"
                     : "last sum of waves -> no creation (bounce)", x + 6, y + 4, 12, GRAY);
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

    // The selected particle's own clock: phase as a hand on a circle, plus proper time.
    void drawClockPanel(const qnt::Particle *p, const int x, const int y, const int pw, const int ph) {
        DrawRectangle(x, y, pw, ph, Fade(BLACK, 0.75f));
        DrawRectangleLines(x, y, pw, ph, DARKGRAY);
        if (!p) {
            DrawText("click a particle to see its clock", x + 8, y + 8, 12, GRAY);
            return;
        }
        const Vector2 c{static_cast<float>(x + 58), static_cast<float>(y + ph / 2)};
        DrawCircleLinesV(c, 46, COLORS[p->type]);
        for (int i = 0; i < 12; i++) {
            const float a = i * PI / 6;
            DrawLineV({c.x + 40 * std::sin(a), c.y - 40 * std::cos(a)}, {c.x + 46 * std::sin(a), c.y - 46 * std::cos(a)},
                      GRAY);
        }
        const float a = static_cast<float>(p->phi);
        DrawLineEx(c, {c.x + 40 * std::sin(a), c.y - 40 * std::cos(a)}, 2, RAYWHITE);
        const int tx = x + 116;
        DrawText(TextFormat("#%ld  r=%d  level n=%d", p->id, qnt::PT[p->type], p->n), tx, y + 10, 12, RAYWHITE);
        DrawText(TextFormat("v/C %.3f  gamma %.3f", p->speed() / qnt::C, p->gamma()), tx, y + 28, 12, RAYWHITE);
        DrawText(TextFormat("clock: load %.3f x speed %.3f", p->alpha, 1.0 / p->gamma()), tx, y + 46, 12, RAYWHITE);
        DrawText(TextFormat("proper time tau %.0f", p->tau), tx, y + 64, 12, RAYWHITE);
        DrawText(TextFormat("omega0 %.3f  E %.3f", p->omega0(), p->energy()), tx, y + 82, 12, RAYWHITE);
        DrawText(TextFormat("mass m %.0f  mu %.3f", p->m, p->mu()), tx, y + 100, 12, RAYWHITE);
    }
}

int main() {
    InitWindow(W, H, "demo_engine");
    SetTargetFPS(60);

    auto model = qnt::Model(200);
    model.init();

    bool paused = false, trails = true, clockColors = false, loadView = false;
    View view;
    long selected = 0, lastSelected = 0;
    Vector2 pressAt{};
    bool dragging = false;

    RenderTexture2D canvas = LoadRenderTexture(W, H);
    BeginTextureMode(canvas);
    ClearBackground(BLACK);
    EndTextureMode();

    while (!WindowShouldClose()) {
        if (IsKeyPressed(KEY_SPACE)) paused = !paused;
        if (IsKeyPressed(KEY_R)) { model.init(); selected = 0; }
        if (IsKeyPressed(KEY_T)) trails = !trails;
        if (IsKeyPressed(KEY_G)) model.setGravity(!model.gravity);
        if (IsKeyPressed(KEY_C)) clockColors = !clockColors;
        if (IsKeyPressed(KEY_L)) loadView = !loadView;
        if (IsKeyPressed(KEY_RIGHT_BRACKET)) model.kLoad *= 1.5;
        if (IsKeyPressed(KEY_LEFT_BRACKET)) model.kLoad /= 1.5;

        // drag = rotate the globe, click = select a particle
        if (IsMouseButtonPressed(MOUSE_BUTTON_LEFT)) { pressAt = GetMousePosition(); dragging = false; }
        if (IsMouseButtonDown(MOUSE_BUTTON_LEFT)) {
            const Vector2 d = GetMouseDelta();
            const Vector2 m = GetMousePosition();
            if (std::abs(m.x - pressAt.x) + std::abs(m.y - pressAt.y) > 4) dragging = true;
            if (dragging) {
                view.yaw += d.x * 0.008f;
                view.pitch = std::clamp(view.pitch + d.y * 0.008f, -1.5f, 1.5f);
            }
        }
        if (IsMouseButtonReleased(MOUSE_BUTTON_LEFT) && !dragging) {
            const Vector2 m = GetMousePosition();
            float best = 14 * 14;
            selected = 0;
            for (const auto &p: model.particles) {
                bool front;
                const Vector2 s = view.project(p.drawPos(), front);
                const float d2 = (s.x - m.x) * (s.x - m.x) + (s.y - m.y) * (s.y - m.y);
                if (d2 < best) { best = d2; selected = p.id; }
            }
            if (selected) lastSelected = selected;
        }

        if (!paused || IsKeyPressed(KEY_N)) model.update();

        BeginTextureMode(canvas);
        if (trails && !dragging) DrawRectangle(0, 0, W, H, Fade(BLACK, 0.12f));
        else ClearBackground(BLACK);
        for (const auto &p: model.particles) {
            bool front;
            const Vector2 s = view.project(p.drawPos(), front);
            Color col;
            if (clockColors) {
                // clock rate alpha/gamma: 1 = blue (normal), lower = red (slow)
                const float t = std::clamp(static_cast<float>((1.0 - p.alpha / p.gamma()) / 0.5), 0.0f, 1.0f);
                col = ColorLerp(SKYBLUE, RED, t);
            } else {
                col = ColorBrightness(COLORS[p.type], std::min(0.6f, 0.04f * static_cast<float>(p.n)));
            }
            DrawCircleV(s, static_cast<float>(p.r), col);
        }
        EndTextureMode();

        BeginDrawing();
        ClearBackground(BLACK);
        DrawTextureRec(canvas.texture, {0, 0, static_cast<float>(W), -static_cast<float>(H)}, {0, 0}, WHITE);
        if (loadView) {
            // computation load per cell: where the engine works hardest
            double maxLoad = 1e-9;
            for (const auto &[k, l]: model.loadCells()) maxLoad = std::max(maxLoad, l);
            for (const auto &[k, l]: model.loadCells()) {
                const qnt::Vec3 c = qnt::Model::cellCenter(k);
                if (c.len() < 1) continue;
                bool front;
                const Vector2 s = view.project(c.normalized() * qnt::SPHERE_R, front);
                const float t = static_cast<float>(l / maxLoad);
                DrawCircleV(s, 4 + 14 * t, Fade(RED, 0.15f + 0.5f * t));
            }
        }
        DrawCircleLinesV({CX_FRONT, CY}, static_cast<float>(qnt::SPHERE_R), DARKGRAY);
        DrawCircleLinesV({CX_BACK, CY}, static_cast<float>(qnt::SPHERE_R), DARKGRAY);
        DrawText("front", static_cast<int>(CX_FRONT) - 18, static_cast<int>(CY + qnt::SPHERE_R) + 6, 14, GRAY);
        DrawText("back (seen from behind)", static_cast<int>(CX_BACK) - 80, static_cast<int>(CY + qnt::SPHERE_R) + 6,
                 14, GRAY);

        const qnt::Particle *sel = selected ? model.find(selected) : nullptr;
        if (sel) {
            bool front;
            DrawCircleLinesV(view.project(sel->drawPos(), front), static_cast<float>(sel->r) + 5, YELLOW);
        }

        int byType[qnt::PT_COUNT] = {};
        double dil = 0, minAlpha = 1e9;
        for (const auto &p: model.particles) {
            byType[p.type]++;
            dil += p.alpha / p.gamma();
            minAlpha = std::min(minAlpha, p.alpha);
        }
        const double N = std::max<double>(1, model.particles.size());
        const double e = model.totalEnergy();
        const double dE = (e - model.initialEnergy) / model.initialEnergy * 100.0;
        const double dL = (model.totalAngularMomentum() - model.initialL).len() / model.scaleL * 100.0;
        DrawRectangle(0, 0, 440, 168, Fade(BLACK, 0.7f));
        DrawText(TextFormat("tick %ld   particles %d   fps %d", model.ticks,
                            static_cast<int>(model.particles.size()), GetFPS()), 8, 8, 16, RAYWHITE);
        DrawText(TextFormat("r=%d: %d   r=%d: %d   r=%d: %d", qnt::PT[0], byType[0], qnt::PT[1], byType[1],
                            qnt::PT[2], byType[2]), 8, 28, 16, RAYWHITE);
        DrawText(TextFormat("energy drift %+.1e%%   ang.mom drift %.2f%%", dE, dL), 8, 48, 16, RAYWHITE);
        DrawText(TextFormat("load-gravity %s k=%.4f  avg clock %.3f  slowest %.3f", model.gravity ? "ON" : "off",
                            model.kLoad, dil / N, minAlpha), 8, 68, 16, RAYWHITE);
        DrawText(TextFormat("create %ld emit %ld no-fit %ld bounce %ld", model.creations, model.emissions,
                            model.destructive, model.bounces), 8, 88, 16, RAYWHITE);
        DrawText(paused ? "PAUSED  [N] step" : "[SPACE] pause [R] reset [T] trails", 8, 112, 14, GRAY);
        DrawText(TextFormat("checks/tick %.0f   [G] gravity [ ] strength [C] clocks [L] load", model.checksLastTick), 8,
                 130, 14, GRAY);
        DrawText("drag: rotate   click: particle clock", 8, 148, 14, GRAY);
        drawWavePanel(model.lastWave, 8, H - 128, 340, 120);
        if (selected && !sel && lastSelected == selected)
            DrawText("selected particle was absorbed", W - 300, H - 150, 12, GRAY);
        drawClockPanel(sel, W - 300, H - 128, 292, 120);
        EndDrawing();
    }

    UnloadRenderTexture(canvas);
    CloseWindow();
    return 0;
}
