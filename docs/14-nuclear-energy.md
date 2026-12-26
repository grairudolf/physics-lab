# 14. Nuclear energy — fission, criticality and E = mc²

**Keys:** `fission`, `mass-defect` · **Group:** Nuclear
**Source:** `crates/physics-sims/src/nuclear.rs`

## The model

Two simulations that answer two different questions.

`fission` asks: **what makes a chain reaction grow or die?** It tracks a
neutron population, not a reactor core — no geometry, no poisoning, no
thermal feedback. One number, `k`, decides everything, and the point of the
sim is that `k = 0.99` and `k = 1.01` look like the same machine until you
wait.

`mass-defect` asks: **where does the energy come from?** It converts a mass
defect into joules and puts the result next to gasoline, U-235 and
deuterium–tritium fusion so the comparison is a number rather than an
adjective.

## The equations

```
fission:    k = neutrons_out / neutrons_in        the multiplication factor
            N = N₀ k^(t / T_gen)                  geometric growth
            T_d = T_gen · ln2 / (k − 1)           doubling time (k ≈ 1 form)
            E = 200 MeV per fission                U-235

mass defect: E = Δm c²                            mass is energy
             1 u = 931.494 MeV                    the conversion factor
             E/A peaks at ⁵⁶Fe ≈ 8.8 MeV/nucleon  the binding energy curve
```

---

## 14.1 Fission & criticality — `fission`

| slider | range | default | what it does |
|---|---|---|---|
| `k_effective` k | 0.5 … 1.05 | 0.98 | <1 dies, =1 steady, >1 grows |
| `generation_time` T_gen | 1e−5 … 0.01 s | 0.0002 | time between generations; faster = faster excursions |
| `energy_per_fission` | 1 … 400 MeV | 200 | U-235 gives about 200 MeV |
| `start_neutrons` | 1 … 100 | 1 | one stray neutron is all it takes |
| `time_scale` | 1 … 400 × | 50 | generations are microseconds; this stretches them to watch |

**Experiments**

1. **Subcritical: it dies, exponentially, and never reaches zero.**
   Leave `k_effective = 0.98` and run 40 s:

   ```
     k effective                            0.98
     State              0  subcritical (dying out)
     Neutron population          2.7668e-37 count
     log₁₀ population                     -30
     Fissions so far            1.1528e-33 count
     Doubling time              1.0000e9 s      ← sentinel: it never doubles
     Generations elapsed    4166.666667 count
     Doublings achieved                  0 ×
     Energy released         3.6941e-44 J
   ```

   After 4167 generations the population is 0.98⁴¹⁶⁷ ≈ 1e−37 — a
   vanishingly small number that is still not zero. **That is the
   definition of subcritical:** you can wait forever and it will not grow.
   `Doubling time` reports `1e9` as a sentinel rather than a negative or
   infinite number, because a system that never doubles has no doubling
   time.

2. **Critical: exactly steady.** Set `k_effective = 1`:

   ```
     k effective                              1
     State                  0  critical (steady)
     Neutron population                1 count
     log₁₀ population                       0
     Fissions so far            1.0000e7 count
     Doublings achieved                  0 ×
     Energy released            0.00032 J
   ```

   The population started at 1 and is still 1 after 4167 generations.
   `State` says `critical`, and `Doublings achieved` is 0 — nothing moved.
   This is a reactor: not "no reaction", but a reaction held *exactly* in
   balance, where each generation replaces precisely what it consumed.
   Note that 10 million fissions still happened (the neutrons kept cycling),
   releasing 0.00032 J — a chain reaction running at zero growth is still a
   chain reaction.

3. **Supercritical: the number that ends the argument.** Set
   `k_effective = 1.05` and run 40 s:

   ```
     k effective                            1.05
     State            0  supercritical (growing)
     Neutron population            1.0000e18 count
     log₁₀ population                      18
     Fissions so far            1.0000e25 count
     Doubling time              0.002773 s
     Doublings achieved          59.794706 ×
     Energy released            3.2044e14 J
     Equivalent TNT            7.6586e7 kg
   ```

   **From one neutron to 10¹⁸ in 40 simulated seconds** — 59.8 doublings.
   The energy released is 3.2e14 J, and `Equivalent TNT` converts it:
   **76 586 tonnes**. That is a weapons-scale yield, produced by a slider
   five percent above 1.0, and the reason is that geometric growth has no
   natural scale: 1.05 seems like a small number until you raise it to the
   4167th power.

   Check the doubling time against the sim's formula
   `T_d = T_gen · ln2/(k − 1)`:

   ```
   0.0002 s × 0.693147 / 0.05 = 0.002773 s   ✔ matches the readout
   ```

   (The exact form is `T_gen·ln2/ln k`; `ln k ≈ k − 1` for k near 1, which
   is the standard one-point reactor-physics approximation — 2.5 % off at
   k = 1.05 and better as k → 1.)

4. **Same k, different speed: generation time is the whole danger.**
   Keep `k_effective = 1.05` but set `generation_time = 0.01` and
   `time_scale = 1`, then run 1 s:

   ```
     Neutron population        131.501258 count
     Generations elapsed                100 count
     Doubling time              0.138629 s
     Doublings achieved          7.038933 ×
     Energy released            8.9240e-8 J
   ```

   Only 100 generations in a full second, because each one now takes 0.01 s.
   1.05¹⁰⁰ = **131.5**, and log₂(131.5) = **7.039 doublings** ✔. Same
   reactivity, a thousand-fold slower excursion — the difference between a
   reactor scram and a detonation is largely `generation_time`, not `k`.

5. **The doubling-time formula, checked three ways.**
   Take the default k = 1.05 with `generation_time = 0.01`,
   `time_scale = 1`, run 1 s (experiment 4): `T_d` reads 0.138629 s, and
   0.01 × 0.693147/0.05 = 0.138629 ✔. Now halve k − 1 by setting
   `k_effective = 1.025` (halving k − 1): the doubling time **exactly
   doubles** to 0.277259 s, and the population after 100 generations falls
   from 131.5 to 1.025¹⁰⁰ = **11.81**. Reactivity near 1 is *linear* in
   (k − 1) — which is why reactor operators quote "percent mille" (1e−5)
   rather than raw k.

6. **Where the energy actually is.** `Energy per fission` defaults to
   200 MeV = 3.2044e−11 J. The readouts report total energy in both MeV and
   joules plus an `Equivalent TNT` line. In experiment 3, 1e25 fissions ×
   200 MeV = 2e27 MeV = 3.2e14 J = 7.66e7 kg TNT. For scale: a chemical
   explosion of the same mass would be about six orders of magnitude smaller
   — which is the same comparison `mass-defect` makes from the other
   direction.

---

## 14.2 Mass defect & E = mc² — `mass-defect`

| slider | range | default | what it does |
|---|---|---|---|
| `mass_defect` Δm | 0.001 … 5 u | 0.5 | the mass that "disappears" when nucleons bind |
| `nucleons` A | 2 … 250 | 60 | total protons + neutrons; E/A peaks near iron-56 |
| `rate` | 1 … 10000 s⁻¹ | 100 | reactions per simulated second |
| `fuel_mass` | 0.001 … 1000 kg | 1 | how much fuel the "per kilogram" comparison burns |

> **Read the first slider carefully.** `mass_defect` is the nucleus's
> **binding mass defect** — the total mass missing from the assembled
> nucleus — not the energy one reaction releases. Feeding it a real binding
> energy makes every readout match published nuclear data; feeding it a
> reaction energy does not.

**Experiments**

1. **The conversion factor, to seven digits.** Run the defaults:

   ```
     Mass defect Δm                        0.5 u
     Binding energy                  465.747051 MeV
     Binding energy                  7.4621e-11 J
     Nucleons A                            60 count
     Energy per nucleon              7.762451 MeV/nucleon
     Reactions so far                     4000 count
     Total energy released           1.8630e6 MeV
     Energy per kg (this reaction)  7.4896e14 J/kg
     c² check (J per u)           931.494102 MeV (≈931.5)
   ```

   0.5 × 931.494 = **465.747 MeV** ✔. The `c² check` readout is the sim
   computing `1 u × c²` from scratch and converting back to MeV: it gets
   931.494102, against the textbook 931.5 — agreement to **6 parts per
   million**, from `1.66053906660e−27 kg × (2.99792458e8 m/s)²`. (The
   residual is simply that 931.5 is a rounded constant.)

2. **Reproduce real nuclei.** This is the experiment that makes the
   simulation earn its keep. Set `fuel_mass = 1` (it does not affect these
   readouts) and feed in the published binding energies:

   | nucleus | `nucleons` | `mass_defect` (u) | `Binding energy` | `Energy per nucleon` | published |
   |---|---|---|---|---|---|
   | ⁴He | 4 | 0.03038 | 28.298791 MeV | **7.074698** | 7.07 |
   | ⁵⁶Fe | 56 | 0.5285 | 492.294633 MeV | **8.790976** | 8.79 |
   | ²³⁵U | 235 | 1.916 | 1784.7427 MeV | **7.59465** | 7.59 |

   Every one matches to three decimal places. And notice the middle row:
   **iron-56 has the highest energy per nucleon of all** — 8.79 MeV, above
   both helium below it and uranium above it. That single fact explains
   why stars stop burning at iron, why fission of heavy nuclei releases
   energy, and why fusion of light nuclei releases energy. The curve has a
   maximum, and both routes to the right and to the left of it go downhill.

   (There is a test asserting the U-235 row: `textbook.rs` runs this exact
   configuration through the public `Sim` trait and checks 7.59465 MeV.)

3. **Fission, in the sim's own units.** With `nucleons = 235` and
   `mass_defect = 1.916`:

   ```
     Energy per kg (this reaction)  7.3277e14 J/kg
     Chemical (gasoline) per kg     5.0000e7 J/kg
     Fission (U-235) per kg         8.2000e13 J/kg
     Nuclear ÷ chemical             1.4655e7 ×
   ```

   The `Energy per kg` figure here is the **complete conversion** of the
   fuel — every gram turned to energy — which is why it lands near 7e14
   rather than the 8.2e13 that *fission* (only 0.09 % of the mass) actually
   achieves. The three reference lines below it are the honest comparison:
   gasoline 5e7, U-235 fission 8.2e13, D-T fusion 3.4e14 J/kg.

4. **Fusion, checked the same way.** Set `mass_defect = 0.018894` and
   `nucleons = 5` — the D-T reaction releases 17.6 MeV:

   ```
     Binding energy                     17.59965 MeV
     Energy per kg (this reaction)  3.3962e14 J/kg
     Fusion (D-T) per kg            3.4000e14 J/kg
     Nuclear ÷ chemical             6.7924e6 ×
   ```

   **3.3962e14 against the reference 3.4e14** — agreement to 1 part in
   10 000. The simulation, fed only a mass defect and a nucleon count,
   reproduces the textbook D-T figure.

5. **Nuclear beats chemical by six orders of magnitude.** With the
   defaults:

   ```
     Energy per kg (this reaction)  7.4896e14 J/kg
     Chemical (gasoline) per kg     5.0000e7 J/kg
     Nuclear ÷ chemical             1.4979e7 ×
   ```

   A factor of **15 million**. Set `fuel_mass = 1` and compare the
   `Total energy released` line at `rate = 100` for 40 s: 4000 reactions
   release 2.9848e−7 J. Tiny — because 4000 nuclei is an invisible sample.
   Scale `fuel_mass` to 1000 kg and `Energy per kg` tells you what a tonne
   would do: 7.49e17 J, which at 4.184e9 J per tonne of TNT is **179
   megatonnes** — roughly ten times the largest nuclear weapon ever
   detonated, from one tonne of fuel. That is the entire promise and the
   entire problem of nuclear energy in one slider.

6. **Why the numbers are what they are.** `Nuclear ÷ chemical` is computed
   from *the reaction you have configured*, not from a fixed constant —
   change `mass_defect` or `nucleons` and it moves. Chemical bonds are
   around 1 eV; nuclear binding is around 1 MeV. A million-fold difference,
   coming from a million-fold difference in the energy scale of the two
   forces involved: electromagnetism between atoms, the strong force between
   nucleons.

## Where it lives

`nuclear.rs` contains `Fission` and `MassDefect`. Fission evolves the
population geometrically (`N₀ k^(t/T_gen)`) rather than stepping neutrons one
at a time — a real chain reaction has 10²⁵ neutrons, and simulating them
individually would be both pointless and slow; the *statistics* are what `k`
encodes. `doubling_time()` and `e_fold_time()` are public methods with the
sentinel behaviour documented in their doc comments. `MassDefect` exposes
`binding_energy_mev()`, `binding_energy_joules()`, `energy_per_nucleon()` and
`energy_per_kg()` as public functions, which is how the integration tests
assert against published nuclear data rather than against a second copy of
the same formula.
