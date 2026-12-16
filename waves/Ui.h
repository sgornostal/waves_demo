//
// Tiny immediate-mode widgets shared by the waves lab screens.
//

#ifndef DEMO_ENGINE_WAVES_UI_H
#define DEMO_ENGINE_WAVES_UI_H

#include <raylib.h>

namespace waves::ui {
    inline bool button(const Rectangle r, const char *label, const bool active = false) {
        const bool hover = CheckCollisionPointRec(GetMousePosition(), r);
        DrawRectangleRec(r, active ? Color{60, 90, 140, 255} : hover ? Color{55, 55, 60, 255} : Color{38, 38, 42, 255});
        DrawRectangleLinesEx(r, 1, active ? SKYBLUE : GRAY);
        const int tw = MeasureText(label, 16);
        DrawText(label, static_cast<int>(r.x + (r.width - tw) / 2), static_cast<int>(r.y + (r.height - 16) / 2), 16,
                 RAYWHITE);
        return hover && IsMouseButtonPressed(MOUSE_BUTTON_LEFT);
    }

    // "label  [-] value [+]"; returns -1, 0 or +1
    inline int stepper(const float x, const float y, const char *label, const char *value) {
        DrawText(label, static_cast<int>(x), static_cast<int>(y + 6), 16, GRAY);
        int r = 0;
        if (button({x + 80, y, 30, 28}, "-")) r = -1;
        DrawText(value, static_cast<int>(x + 120), static_cast<int>(y + 6), 16, RAYWHITE);
        if (button({x + 200, y, 30, 28}, "+")) r = +1;
        return r;
    }
}

#endif //DEMO_ENGINE_WAVES_UI_H
