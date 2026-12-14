# Notes: real physics → engine

## Real physics

### Momentum and symmetry (Noether's theorem)
- Every continuous symmetry of the laws gives a conserved quantity:
  same at every **place** → momentum; every **moment** → energy; every **direction** → angular momentum.
- Force is momentum flowing between things (`F = dp/dt`); Newton's 3rd law follows from the symmetry.
- Fields carry momentum (light: `p = E/c`); an emitter recoils.
- Walls break the symmetry and absorb momentum.
- Relativity: four-momentum `(E/c, p)`, `p = γmv`, `E² = (pc)² + (mc²)²`,
  invariant mass `M = sqrt(E² − (pc)²)/c²` — the real energy budget of a collision.
- Quantum: `p = ħk` (wavevector), `E = ħω` (frequency).

### Redshift and energy
- Doppler: energy is frame-dependent, nothing lost.
- Gravitational: clocks deep in a well run slower; in a static field energy is still conserved.
- Cosmological: photons really lose energy and it goes nowhere — an expanding universe has no
  time-translation symmetry, so no global energy conservation. Local conservation still holds.

### Collisions in 2D
- Momentum is a vector: x and y conserved separately, whatever the products are.
- Products' momenta sum to the incoming total; in the zero-momentum frame they cancel
  (two products fly exactly back-to-back).
- 2 → 1 merge only works if the product's mass equals `M` exactly (resonance).
- A free particle can't emit alone; it needs a third body to absorb recoil.
- Angular momentum (a scalar in 2D) is conserved too: an off-centre hit's angular momentum
  must be carried by spin or by offset paths of the products.

### Charges interact at a distance
- An electron is point-like (< 10⁻¹⁸ m): no "direct hit", everything goes through the field.
- Coulomb force `1/r²`, infinite range: a passing charge always deflects the electron, and vice versa.
- Rutherford: `tan(θ/2) = k·q₁q₂ / (m·v²·b)`, `b` = miss distance. Larger `b` → smaller kick, never zero.
- Small deflections dominate; in matter, screening by other charges cuts off the range.
- A deflected charge radiates (bremsstrahlung) — the third-body route to emission.
- Fields just add; charges feel each other's fields (quantum: virtual photon exchange).
- Moving charges also make magnetic fields, which act on the electron's spin magnetic moment.

### Spin in collisions
- Conserved is `J = L + S`: spin and orbital motion can convert, total fixed.
- Spin limits product count: positronium spin 0 → 2 photons, spin 1 → 3 photons (photon spin = 1).
- Identical particles: outcomes' waves add with **+ or −** depending on spin
  (parallel spins subtract → avoid each other = Pauli exclusion; opposite can reinforce).
- Spin-orbit coupling: spin's magnetic moment feels fields of moving charges (weak at low speed).

### Nucleus packing
- Roughly uniform, liquid-drop-like; not sorted by mass (neutron only ~0.14% heavier than proton).
- Constant density ≈ 0.16 nucleons/fm³; radius `R ≈ 1.2 fm · A^(1/3)`.
- Woods–Saxon profile: `ρ(r) = ρ₀ / (1 + e^((r−R)/a))`, `a ≈ 0.5 fm` — flat inside, ~2 fm soft skin.
- Heavy nuclei: thin neutron skin (Pb-208 ≈ 0.3 fm, PREX). Halo nuclei (Li-11), alpha clusters,
  deformed rugby-ball shapes exist.
- Shell structure with magic numbers 2, 8, 20, 28, 50, 82, 126 (needs strong spin-orbit coupling).
- Nucleons are quantum waves spread over the nucleus moving ~0.25c: density = probability, not fixed spots.

## Engine ideas

1. **Our space is homogeneous now** (no central pull, only walls), so collisions and emission
   *should* conserve momentum. Currently they don't — the missing law.

2. **Emission needs recoil.** The emitter must get kicked back with equal and opposite momentum.

3. **Creation via four-momentum.**
   - Sum parents' `E` and `p` → invariant mass `M`.
   - Go to the zero-momentum frame: children need momenta summing to 0 and energy `Mc²`;
     crest rules can still choose count, types, angles.
   - Boost back to the lab → energy and momentum both exactly conserved.
   - Children are possible only if their rest masses fit in `M` — a physical threshold
     that could replace the `x+dx>r` gate.
   - `n = 1` children is almost never valid (needs mass == `M`).

4. **Waves could carry momentum.** Give each wave a wavevector `k` along its motion (not just `ω`).
   Summing waves then sums their `k`, so momentum conservation falls out of the wave sum.

5. **Mass–frequency direction is the opposite of nature's.** Real QM: Compton `ω = mc²/ħ`,
   heavier = faster. Ours: `ω0 = sqrt(K/m)`, heavier = slower. Flipping it means energetic
   collisions naturally make heavy particles, like in an accelerator.

6. **Interaction at a distance** instead of contact collisions: every pair interacts through a
   field; miss distance `b` decides gentle nudge vs hard hit; creation only on hard hits.
   Bent paths could trigger emission (bremsstrahlung) with the partner absorbing recoil.

7. **Spin per particle**: conserved together with orbital angular momentum; limits how many
   children are allowed; sets the ± sign when summing waves of identical particles in creation.

8. **Angular momentum conservation**: off-centre hits carry angular momentum that children must
   carry as spin or offset paths.

### Status (v3)
- Done: 1 (sphere replaces the box; momentum exact locally), 2, 3, 4, 5. Plus "own time" clock per particle.
- To discuss: 6, 7, 8.
- Finding: idea 5's accelerator effect barely shows — typical `γ ≈ 1.2`, but turning a light crest into
  a heavy child needs `γ ≈ 6`. Heavy matter is either frozen (drop rule) or melts (downgrade rule).

9. **Conserved charge** (like baryon number): a per-type number whose sum must be preserved in creation.
   Without it nothing protects heavy matter from melting into light particles. Could come from spin (7).

10. **Massless emission** (photons): with ω0 ∝ m, light particles' quanta are far too small to pay for
    a massive particle, so emission is dead. A massless type (always at C, energy = quanta) revives it.

11. **Expanding sphere**: grow `SPHERE_R` over time → momenta redshift → the world cools →
    heavy particles freeze out at some temperature (like early-universe nucleosynthesis).

12. **Gravity from clocks** (GR's view): in weak fields gravity *is* clocks running slower near
    energy; things fall toward slower clocks. Field from all energy (incl. kinetic and oscillator),
    clock rate `α = 1 + Φ/C²`, clocks tick `α·ω0/γ`, paths bend toward lower α.

13. **Gravity from computation**: source the slowdown from local computation load (collision checks /
    events per region) instead of energy. Load grows like density², so it would differ from GR —
    could run both and compare.
