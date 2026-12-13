# demo_engine — custom 2D particle engine visualizer

C++20 + raylib 6.0 (vendored in `libs/raylib-6.0_macos`, macOS only). Namespace `qnt`.
Exploratory project: rules evolve; keep this spec in sync with the code.

## Layout
- `main.cpp` — window, input, rendering, HUD, wave panel.
- `model/Wave.h|.cpp` — `Wave` interface (A, ω, φ) and `Superposition` (sum of waves, crest finding).
- `model/Model.h|.cpp` — `Particle : Wave`, `Model` (step, collisions, creation, emission).
- All tunable constants live at the top of `model/Model.h`.
- No raylib in `model/` — it can be compiled headless for experiments (see below).

## Build / run
CLion builds via `cmake-build-debug`. From a shell (CLion's bundled tools):
```
CMAKE=/Applications/CLion.app/Contents/plugins/cmake/bin/cmake/mac/x64/bin/cmake
$CMAKE --build cmake-build-debug && ./cmake-build-debug/demo_engine
```
Keys: SPACE pause, N single step, R reset, T toggle trails.
Headless experiment: write a small `main` that steps `qnt::Model` and prints stats; compile with
`c++ -std=c++20 -O2 -I. sim.cpp model/Model.cpp model/Wave.cpp`.

## Physics rules (v2: space-time + waves)

Units: time = ticks; length unit L = `SPEED_PX` px; velocity `(dx,dy)` in L/tick, `|v| < C`.

1. **Particle**: center `x,y`, velocity `dx,dy`, `type` → radius `r = PT[type]`, mass `m = r²`.
   It is also a **Wave**: internal quantum harmonic oscillator with level `n`, phase `φ`.
2. **Space-time** (no external field): flat space, straight lines. `γ = 1/sqrt(1-|v|²/C²)`.
   Each particle has its own clock: proper time `τ += 1/γ` per tick.
3. **Oscillator**: `ω0 = sqrt(K_SPRING/m)` (heavier = slower). Lab frequency `ω = ω0/γ`
   (time dilation). `E_osc = HBAR·ω0·(n+½)`, amplitude `A = sqrt(2E_osc/(m ω0²))`.
   The particle wobbles `A·sin φ` perpendicular to its motion, so its path draws the wave.
   The harmonic potential energy (½mω0²ξ²) lives here.
4. **Energy** `E = γ·m·C² + E_osc`. Total is conserved exactly (HUD shows drift).
5. **Walls**: specular reflection, no energy change.
6. **Collision detection (uses dx,dy)**: swept closest approach within one tick ≤ `r1+r2`
   and approaching. Clusters via union-find.
7. **Gate** (`x+dx>r || y+dy>r`): energetic if some pair has
   `|Δdx|·SPEED_PX > r_min || |Δdy|·SPEED_PX > r_min`. Otherwise → bounce.
8. **Creation = sum of waves**: sum the cluster's waves `Σ A_i sin(ω_i t + φ_i)` over
   `WINDOW_PERIODS` periods of the slowest one. Crests ≥ `CREST_THRESHOLD·ΣA` become children:
   - count = number of crests (≤ MAX_CHILDREN); weakest dropped while rest energy > E;
     zero crests (destructive interference) → bounce ("cancel" counter);
   - crest time → direction (angle from total-momentum direction);
   - crest height → relative speed weight;
   - crest spacing → local frequency ω_c; child's rest frequency `ω_c·γ_child`
     (child's clock is dilated) → nearest PT type; iterated until stable;
   - `EXCITE` share of spare energy → oscillator levels, the rest → speed (solved exactly).
9. **Emission**: at each wobble crest, if the oscillator holds k quanta ≥ rest+ground energy
   of the lightest type, with prob `EMIT_PROB` it emits one, sideways along the wobble; `n -= k`.
10. **Bounce**: classical elastic (pairs) / outward reflection (clusters), speeds rescaled
    so energy is exact; oscillator levels unchanged.
11. **Not conserved (open)**: momentum, particle count, mass.

## Observed (headless, 200 particles, 6000 ticks)
- v1 (harmonic well, random fission): steady ~180 particles, mostly light & fast.
- v2 without rule 8's γ re-typing or emission: collapses to all-heavy, energy stuck in levels.
- v2 full: ~90–115 particles, ~30% light / ~60% heavy, avg clock rate dτ/dt ≈ 0.75.
