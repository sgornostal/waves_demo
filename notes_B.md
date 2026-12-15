# Gravity B — clocks slowed by computation load (branch `gravity-compute`)

Idea: time runs slower where the simulation has more work to do; things drift toward slower
clocks (same motion law as A, different source).

## Design
- Collision broad phase made local: 3D grid of 40 px cells, only neighbouring cells checked
  (also faster than the old all-pairs loop).
- Work per tick: pair check = 1 unit (half to each cell), bounce = 20, emission = 20, creation = 100,
  charged to the cell where it happens.
- Load = work averaged over time (EMA) and smoothed over space (Gaussian, σ = 40 px).
- Clock rate `α = 1 − k·(load − ⟨load⟩)`, clocks tick `α·ω0/γ`.
- Force toward slower clocks `F = μC²∇α`, leapfrog. Creation pays the change of `μΦ`, `Φ = C²(α−1)`.
- UI: `G` on/off, `[` `]` strength k, `C` clock colors, `L` load overlay (where the engine works hardest).

## Results (headless, 200 particles, 6000 ticks)
| k | Result |
|---|---|
| 0.0003 | barely visible; energy +9% |
| 0.001 (default) | slow build-up to the 600 cap; energy +67% |
| 0.002 | heating creates heavy/middle particles again (82 heavy, 214 middle) |
| 0.003 | runaway collapse: "computational black hole" — one knot, clocks at the floor, v → C |

## A vs B
| | A: mass slows clocks | B: computation slows clocks |
|---|---|---|
| Energy | conserved (~0.001% drift) | **not conserved**: always grows, even at weakest setting |
| Clumping | mild, stable | self-reinforcing: crowding → more checks → slower clocks → more crowding |
| High strength | unstable only near black-hole compactness | collapses into a "computational black hole" |
| Heavy particles | broken up (51 → ~15) | re-created once heating is strong (k ≥ 0.002) |
| Particle count | ~400 | hits the 600 cap at k ≥ 0.001 |

## What it tells us
1. **Energy conservation is the dividing line.** A's source is energy, so its field is a potential
   that gets paid back. B's source is work, not energy, so a time-varying field keeps pumping energy in
   (like a ball bouncing between moving walls). Same lesson as cosmological redshift: energy is only
   conserved when a symmetry backs it.
2. **B is self-reinforcing in a way real gravity isn't**: it grows like density² plus activity,
   so it runs away much more easily. Busy regions attract more business.
3. **B finally showed the accelerator effect**: its heating made collisions energetic enough to
   create heavy particles — neither v3 nor A did.

## Next ideas
- Make B conserve energy: charge the energy a particle gains to the load field as a debt it must
  repay. Can "computation gravity" be made physically consistent at all?
- Headless A-vs-B benchmark on `main` that prints these tables, so later changes compare fairly.
