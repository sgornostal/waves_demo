# Gravity A — gravity as clock slowdown sourced by mass (branch `gravity-clocks`)

Idea (general relativity, weak field): gravity *is* clocks running slower near energy;
things fall toward slower clocks. Locally, physics doesn't see gravity (equivalence principle).

## Design
- Potential `Φ_i = −G·Σ μ_j / sqrt(d² + ε²)`, d = chord distance (L), ε = softening.
  Source: rest mass incl. internal (oscillator) energy. Kinetic energy does **not** gravitate yet.
- Clock rate `α = 1 + (Φ − ⟨Φ⟩)/C²`, measured against the mean potential: on a closed sphere the
  uniform part is a global time dilation nobody can see (was α ≈ 0.88 everywhere before this).
- Clocks and wave frequencies tick `α·ω0/γ` → gravity changes which particles get created.
- Motion: force `−μ∇Φ` (tangent part), leapfrog (half kick, geodesic drift, half kick).
- Total energy `Σ γμC² + U_pairs`. Collisions stay local; creation pays the change of potential
  energy from its own budget (iterated); refuses (→ bounce) if the change exceeds 20% of the budget.
- UI: `G` gravity on/off, `C` color by clock rate, clock panel shows "gravity × speed".

## Results (headless, 200 particles, 6000 ticks)
| | Gravity off | Gravity on (G=0.001, ε=3 L) |
|---|---|---|
| Energy drift | 1e-11% | ~0.001% (integration error) |
| Light / heavy | ~235 / ~51 | ~400 / ~15 |
| Neighbours within 30 px | 1.1 | ~1.8 (mild clumping) |
| Slowest clock α | 1.0 | 0.85–0.95 |

- Gravity pulls heavy particles together; their collisions break them into light ones.
- First attempt (G=0.002, ε=1 L) blew up: compactness `G·μ/(ε·C²)` ≈ 0.2 is near black-hole
  territory (horizon at 0.5). More children → more binding energy released → more children.
  Keep compactness ≈ 0.03 or less.
- Cost: ~4 all-pairs passes per tick (3 gravity + 1 collisions).

## Next ideas
- Let kinetic energy gravitate (source = total energy `γμ`, as in real GR) and see if A clumps more.
- Light bending: in GR fast particles are deflected ~2× more than Newton predicts.
- Horizons: let compactness approach 0.5 on purpose and see what α → 0 does to clocks and creation.
