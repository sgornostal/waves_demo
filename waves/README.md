# Waves lab

A small sub-project for playing with wave operations, separate from the particle engine.
Everything lives on a **string fixed at both ends** (x from 0 to 1).

- `Waves.h/.cpp` — classical string math, no graphics (modes, operations, decomposition, fixed-point tracker).
- `Quantum.h/.cpp` — quantum particle in a box, no graphics (complex ψ, levels, measurement).
- `main.cpp` — visual app (target `waves`), screen "string"; `QuantumView.h/.cpp` — screen "quantum box";
  `Ui.h` — shared buttons. Switch screens with the tabs bottom right or `Q`; `waves --quantum` starts there.
- `check.cpp` — headless checks of the rules below (target `waves_check`).

```
CMAKE=/Applications/CLion.app/Contents/plugins/cmake/bin/cmake/mac/x64/bin/cmake
$CMAKE --build cmake-build-debug --target waves && ./cmake-build-debug/waves
```

## The building block: standing modes
Mode `n`:  `ψ(x,t) = A · sin(nπx) · cos(nωt + φ)`

- Shape `sin(nπx)` × a clock `cos(nωt + φ)`; mode n has n half-waves on the string.
- **Fixed points (nodes)** at `x = k/n` → mode 1 has 2 (the ends), mode 2 has 3, mode 3 has 4: **n + 1**.
- Higher modes vibrate faster (`nω`) — like a guitar string's harmonics.
- Modes are **orthogonal**: `∫ sin(nπx) sin(mπx) dx = 0` for n ≠ m. That's what lets us take any shape
  apart into modes and put it back together.

## Operations and what they do to fixed points
| Operation | Formula | Fixed points of result | Notes |
|---|---|---|---|
| Add `A + B` | `ψ_A + ψ_B` | **shared** nodes only: mode n + mode m → `gcd(n,m) + 1` | superposition; same mode with opposite phase cancels completely |
| Subtract `A − B` | `A + (B with phase + π)` | same as add | `A − A` = flat, every point fixed |
| Scale `s·A` | `s·ψ_A` | same as A | changes loudness only |
| Phase shift | `φ → φ + δ` | same as A | slides the wave's clock; decides whether a sum reinforces or cancels |
| Multiply `A × B` | `ψ_A · ψ_B` | **all** nodes of A **plus** all of B | `sin a · sin b = ½[cos(a−b) − cos(a+b)]` → creates new frequencies (sum and difference) |
| Intensity `|A+B|²` | `(ψ_A + ψ_B)²` | zeros of the sum (interference minima) | never negative; doubles the frequency; in QM this is probability |
| Split | `sin(kx)cos(ωt) = ½ sin(kx−ωt) + ½ sin(kx+ωt)` | — | a standing wave *is* two travelling waves going opposite ways |
| Decompose | `b_n = 2∫ψ(x) sin(nπx) dx` | — | "how much of mode n is in this shape" (Fourier sine series) |
| Rebuild | `Σ_{n≤K} b_n sin(nπx)` | — | more modes → closer to the shape; sharp corners need many modes |

So: **adding keeps the intersection of fixed points, multiplying takes the union.**
Checked numbers (`waves_check`): 2+4 → 3 points, 2+3 → 2, 2+6 → 3, 2×3 → 5 (0, ⅓, ½, ⅔, 1).

### Plucking
A plucked string is a triangle. Decomposing it: plucked at the middle → **no even modes**
(b₂ = b₄ = b₆ = 0); plucked at ⅓ → **no mode 3, 6, …**. Plucking on a node of mode n can't excite mode n.
Each mode then rings at its own speed, so the shape changes over time while the spectrum stays fixed.

### Multiplying makes new modes
`mode 2 × mode 3` is not a single mode: its spectrum is b₂ ≈ 0.49, b₄ ≈ 0.45, b₆ ≈ −0.24, b₈ ≈ −0.05, …
Adding never creates frequencies that weren't there; multiplying does. In physics, multiplication shows up
whenever waves interact *nonlinearly* (that's how new particles/frequencies get made).

## The app
- Wave A (blue), Wave B (orange): set mode n, amplitude, phase (steps of π/4).
- Operation buttons: `A + B`, `A − B`, `A × B`, `|A+B|²`, `split A`, `pluck` (click the string to pluck it).
- Red dots: detected fixed points (points that never move); the count is shown per string.
- Right: mode content of the result (`b_n` right now); yellow line rebuilds the result from the first K modes.

Things to try:
- A = mode 1, B = mode 1, phase of B = π, `A + B` → flat. Then `A − B` → double.
- A = 2, B = 4 vs A = 2, B = 3 with `A + B` → 3 vs 2 fixed points (gcd rule).
- A = 2, B = 3 with `A × B` → 5 fixed points, and the spectrum shows modes 2, 4, 6, 8 (no mode 3 at all).
- `pluck` at the middle → even bars stay zero; pluck at ⅓ → bar 3 stays zero.
- Lower `rebuild K` on a pluck to see how many modes a sharp corner needs.

## Quantum box (screen 2)
The same string with fixed ends is the textbook **particle in a box** — what changes:

| | String | Quantum box |
|---|---|---|
| Value at x | real height | complex `ψ(x)` (an arrow: length and phase) |
| Clock of level n | `cos(nωt)` | `e^(−iE_n t)`, a point going round a circle |
| Frequencies | `n·ω` (harmonics) | `E_n = n²·E1` |
| What you see | the height | `|ψ|²` = probability density (Born rule) |
| One mode alone | wiggles | **does not move at all** (stationary state); only its phase turns |
| Sum of modes | repeats every period | sloshes, spreads, and **revives** fully at `T = 2π/E1` (mirror image at T/2) |
| Fixed points | n+1 per mode, shared ones in sums | same counts: level n keeps n+1 zeros, a mix keeps only shared zeros (2+4 → x = ½) |

Units: ħ = 1, box width 1, `T = 1200` ticks. State = amplitudes `c_n` of levels `φ_n = √2 sin(nπx)`;
time evolution is exact (`c_n → c_n e^(−iE_n dt)`).

- **Born rule**: `|ψ(x)|²` is where it will be found, `|c_n|²` which energy level will be measured. Total = 1.
- **Uncertainty**: `Δx·Δp ≥ ½`. A Gaussian packet starts exactly at ½ (gold readout), then spreads.
- **Measure x**: random x weighted by `|ψ|²`; ψ collapses to a narrow bump → Δp large → many levels.
- **Measure E**: random level n with probability `|c_n|²`; ψ becomes that level → measuring again gives n.
- **On copies**: measure 2000 copies of the same state once each (no collapse of the shown state). Single
  results are random, the histogram follows `|ψ|²` / `|c_n|²`.

Checked (`waves_check`): stationary level (|ψ|² change 4e-16), packet `Δx·Δp = 0.5008`, norm and ⟨E⟩
constant, overlap with start 0 at T/2 (mirror, error 1e-13) and 1.0000 at T, E statistics 0.500/0.500 on
`(|2⟩+|5⟩)/√2`, x histogram matches `|ψ|²` of level 2 within noise, collapsed bump `Δx·Δp = 0.500`.

Things to try:
- `level n`: the fill keeps its shape, only the colors cycle (that's the particle's own clock, like the engine's).
- `n + m` with 1 + 2: the probability sloshes left↔right. With 2 + 4: x = ½ stays empty forever.
- `packet` with k = 8π: watch it bounce, smear into a mess, then come back whole at time 1.000 T.
- `measure E` on a packet, then `measure x`, then `measure E` again: each measurement undoes the other's certainty.
- `x on copies` on level 2: two humps and no hits at the middle, even though each single result is random.

## Link to the particle engine
- Creation sums particle waves in **time** (`Σ A_i sin(ω_i t + φ_i)`) and reads its crests — that's `A + B`.
- Spin's ± sign for identical particles (notes idea 7) is `A + B` vs `A − B`.
- Momentum as summed wavevectors (idea 4) is the "split" picture: each travelling part carries its own `k`.
- A possible next rule: creation by **multiplication** (nonlinear mixing) would naturally produce the
  sum and difference frequencies `ω₁ ± ω₂` as new particles.
