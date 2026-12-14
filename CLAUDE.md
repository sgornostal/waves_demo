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
Keys: SPACE pause, N step, R reset, T trails, G gravity on/off, [ ] gravity strength, C color by clock rate,
L load overlay. Mouse: drag rotates the globe, click shows a particle's clock.

## Branches
- `main` — v3 baseline (no gravity).
- `gravity-clocks` — gravity A: clock slowdown sourced by rest mass (GR weak-field view), energy conserved.
- `gravity-compute` — gravity B (this branch): clock slowdown sourced by computation load.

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
13. **Gravity B (branch gravity-compute)**:
    - collision broad phase is local: 3D grid of `CELL_PX` cells, only neighbouring cells checked;
    - work per tick: each pair check `COST_CHECK` (half to each cell), bounce `COST_BOUNCE`,
      creation `COST_CREATE`, emission `COST_EMIT`, charged to the event's cell;
    - load = EMA of work (`LOAD_MEMORY`), smoothed with a Gaussian (`LOAD_SIGMA_PX`);
    - clock rate `α = 1 − k·(load − ⟨load⟩)`, floor `ALPHA_MIN`; clocks tick `α·ω0/γ`;
    - force toward slower clocks `F = μC²∇α` (same law as GR weak field), leapfrog;
    - creation pays the change of `μΦ`, `Φ = C²(α−1)`;
    - energy `Σ γμC² + Σ μΦ` is NOT conserved: the source is not energy and changes in time.
14. **Not conserved (open)**: particle count, bare mass; angular momentum only approximately.

## Observed (headless, 200 particles, 6000 ticks)
- v1 (flat box, harmonic well, random fission): steady ~180, mostly light & fast.
- v2 (flat box, waves, ω0 ∝ 1/sqrt(m)): ~100, 30% light / 60% heavy, emission active.
- v3 (sphere, four-momentum, ω0 ∝ m): energy exact (~1e-11%), ang. mom. drift ~0.5%.
  - drop rule: heavy kinematically stable (~55 frozen), middle dies out, light grows to ~250; no emission
    (light quanta too small to pay for a particle).
  - downgrade rule: all heavy melt into light within ~1000 ticks (~500 light); heavy never re-forms
    (light+light invariant mass ≈ 2.3 < 6.25). Matter needs a conserved charge to be stable.
- gravity B, k scan (6000 ticks): energy always grows (time-varying field pumps it).
  k=0.0003 barely visible (+9% E); k=0.001 slow build-up to the 600 cap (+67% E);
  k=0.002 heating makes heavy/middle particles; k=0.003 runaway collapse ("computational black hole":
  density² feedback, clocks at the floor, v → C).
