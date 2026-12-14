# demo_engine — custom 2D particle engine visualizer

C++20 + raylib 6.0 (vendored in `libs/raylib-6.0_macos`, macOS only). Namespace `qnt`.
Exploratory project: rules evolve; keep this spec in sync with the code. Ideas & physics notes: `notes.md`.

## Layout
- `main.cpp` — window, input, rendering (two hemispheres), HUD, wave panel, clock panel.
- `model/Vec3.h` — 3D vector + tangent/transport helpers for the sphere.
- `model/Wave.h|.cpp` — `Wave` interface (A, ω, φ, k) and `Superposition` (sum, crests, total k).
- `model/Model.h|.cpp` — `Particle : Wave`, `Model` (motion, collisions, creation, bounce, emission).
- All tunable constants live at the top of `model/Model.h`.
- No raylib in `model/` — compile headless for experiments:
  `c++ -std=c++20 -O2 -I. sim.cpp model/Model.cpp model/Wave.cpp`.

## Build / run
```
CMAKE=/Applications/CLion.app/Contents/plugins/cmake/bin/cmake/mac/x64/bin/cmake
$CMAKE --build cmake-build-debug && ./cmake-build-debug/demo_engine
```
Keys: SPACE pause, N step, R reset, T trails, G gravity on/off, C color by clock rate.
Mouse: drag rotates the globe, click shows a particle's clock.

## Branches
- `main` — v3 baseline (no gravity).
- `gravity-clocks` — gravity A: gravity as clock slowdown sourced by rest mass (GR weak-field view).
- `gravity-compute` — gravity B (planned): clock slowdown sourced by local computation load.

## Physics rules (v3: sphere, four-momentum)

Units: time = ticks; length unit L = `SPEED_PX` px; velocity in L/tick, `|v| < C`.

1. **Space** = surface of a sphere, radius `SPHERE_R` px. No walls. Particles move on great circles.
   Symmetry is rotation → conserved global quantity is angular momentum about the center
   (HUD shows drift; exact only locally — see notes idea 8).
2. **Particle**: position `u` (unit vector), velocity `v` (tangent), `type` → `r = PT[type]`, bare mass `m = r²`,
   oscillator level `n`, clock phase `φ`, proper time `τ`.
3. **Own time**: the clock is a point on a circle, `φ += ω0/γ` per tick (time dilation); `τ += 1/γ`.
   `ω0 = OMEGA_PER_MASS · m` (Compton-like: heavier = faster clock).
4. **Internal energy is mass**: `E_osc = HBAR·ω0·(n+½)`, `μ = m + E_osc/C²`.
   `E = γμC²`, `p = γμv`, `E² = (μC²)² + (pC)²`.
5. **Wave**: amplitude counts quanta `A = WAVE_PX·sqrt(n+½)`, frequency `ω0/γ`, phase `φ`,
   wavevector `k = p/HBAR`. Particle is drawn wobbling `A·sin φ` across its motion.
6. **Collision detection**: swept closest approach (3D chord) ≤ `r1+r2` and approaching; union-find clusters.
7. **Gate** (`x+dx>r || y+dy>r`, rotation-invariant on the sphere): `|Δv|·SPEED_PX > r_min`. Otherwise bounce.
8. **Cluster frame**: center `c` (μ-weighted), total `E`, `P = HBAR·Σk` (moved to the tangent plane at c),
   invariant mass `M = sqrt(E² − P²C²)/C²`, frame velocity `β = P·C²/E`.
9. **Creation = sum of waves + four-momentum**:
   - crests of `Σ A_i sin(ω_i t + φ_i)` over `WINDOW_PERIODS` of the slowest wave, height ≥ `CREST_THRESHOLD·ΣA`;
   - crest spacing → local frequency → nearest type; must fit `Σ μ_child ≤ M`:
     `DOWNGRADE_CRESTS=false` drops weakest crests, `true` turns unaffordable crests lighter;
   - fewer than 2 children → no creation (one body can't take both E and p);
   - spare energy: `EXCITE` share → oscillator levels;
   - in the zero-momentum frame: directions from crest time, weights from crest height, centered so Σq = 0,
     scaled so Σ energy = Mc²; boosted back by β → E and p exact;
   - re-type by `ω_crest·γ_child` (child's clock is dilated) until stable.
10. **Bounce**: zero-momentum frame; pairs reflect across the contact normal, clusters reflect outward and
    re-solve; boosted back. E and p exact; levels unchanged.
11. **Emission with recoil**: at a wobble crest, if `n ≥ k` quanta pay for the lightest particle, with prob
    `EMIT_PROB`: two-body decay in the emitter's rest frame (`μ → μ(n−k) + μ_light`), boosted by its velocity.
13. **Gravity A (branch gravity-clocks)**:
    - potential `Φ_i = −G·Σ μ_j / sqrt(d² + ε²)`, d = chord distance in L, `ε = SOFTEN_L`;
      source is rest mass incl. internal energy (kinetic energy does not gravitate here);
    - clock rate `α = 1 + (Φ − ⟨Φ⟩)/C²` (only differences are observable on a closed sphere), floor `ALPHA_MIN`;
      clocks tick `α·ω0/γ`, `τ += α/γ`; wave frequency includes α, so gravity changes creation;
    - motion: force `−μ∇Φ` (tangent part), leapfrog: half kick, geodesic drift, half kick;
    - total energy `Σ γμC² + U_pairs`; collisions stay local (equivalence principle); creation pays the
      change in potential energy from its local budget (iterated), refuses if > 20% of the budget;
    - keep compactness `G·μ/(ε·C²)` << 0.5, otherwise deep wells run away (G=0.002, ε=1 blew up).
14. **Not conserved (open)**: particle count, bare mass; angular momentum only approximately.

## Observed (headless, 200 particles, 6000 ticks)
- v1 (flat box, harmonic well, random fission): steady ~180, mostly light & fast.
- v2 (flat box, waves, ω0 ∝ 1/sqrt(m)): ~100, 30% light / 60% heavy, emission active.
- v3 (sphere, four-momentum, ω0 ∝ m): energy exact (~1e-11%), ang. mom. drift ~0.5%.
  - drop rule: heavy kinematically stable (~55 frozen), middle dies out, light grows to ~250; no emission
    (light quanta too small to pay for a particle).
  - downgrade rule: all heavy melt into light within ~1000 ticks (~500 light); heavy never re-forms
    (light+light invariant mass ≈ 2.3 < 6.25). Matter needs a conserved charge to be stable.
- gravity A (G=0.001, ε=3 L): energy drift ~1e-3%; mild clumping (neighbours within 30px 1.1 → 1.8);
  slowest clocks α ≈ 0.85–0.95; heavy pulled together and broken up: ~15 heavy / ~400 light
  (vs ~51 / ~235 without gravity).
