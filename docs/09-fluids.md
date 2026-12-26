# 9. Fluids — buoyancy and Bernoulli

**Keys:** `buoyancy`, `bernoulli` · **Group:** Fluids
**Source:** `crates/physics-sims/src/fluids.rs`

## The model

Two of the three big fluid ideas, in two different states of matter.

**`buoyancy`** drops a cube into a pool from `drop_height` and lets it find
its level. The cube is one-dimensional in the vertical: depth, velocity, and
the forces on it. The fluid is not animated — only its *effect* on the cube
is computed, which is exactly what Archimedes' principle asks for.

**`bernoulli`** is a steady flow through a pipe that changes area and height.
Nothing moves; the readouts are the pressures and speeds along the pipe.

Both are deliberately idealised: no turbulence, no viscosity in the pipe, no
surface tension, incompressible fluid everywhere.

## The equations

```
buoyancy:   F_b = ρ_fluid · V_submerged · g      Archimedes
            W   = ρ_object · V · g
            floats ⟺ ρ_object < ρ_fluid
            floating draft = ρ_object / ρ_fluid   ← size cancels out

bernoulli:  A₁v₁ = A₂v₂ = Q                      continuity
            p + ½ρv² + ρgh = const                Bernoulli
            p_dynamic = ½ρv²                      the "speed steals pressure" term
```

## 9.1 Buoyancy — `buoyancy`

| slider | range | default | what it does |
|---|---|---|---|
| `object_density` | 50 … 12000 kg/m³ | 600 | ice 917, wood 600, aluminium 2700, steel 7850 |
| `fluid_density` | 50 … 14000 kg/m³ | 1000 | water 1000, seawater 1025, mercury 13546 |
| `object_size` | 0.05 … 1 m | 0.25 | cube edge — only matters through drag |
| `drag_coeff` | 0.1 … 2.5 | 1.05 | shape, not material |
| `fluid_viscosity` | 0 … 5 | 0.6 | how fast it settles |
| `gravity` | 0 … 25 m/s² | 9.80665 | |
| `drop_height` | 0 … 6 m | 1 | how high it starts above the water |

Defaults: V = 0.25³ = **0.015625 m³**, weight = 600 × 0.015625 × 9.80665 =
**91.937344 N**, density ratio **0.6**, theoretical draft **60 %**.

**Experiments**

1. **The draft is a pure density ratio.** Run 200 s and watch
   `Submerged fraction` approach its equilibrium:

   ```
     Density ratio                      0.6 <1 floats
     Submerged fraction           60.457828 %
     Floating draft (theory)           60 %
     Verdict                       0  0=floats 1=neutral 2=sinks
   ```

   It arrives from above (it was dropped in) and keeps creeping in because
   the drag is quadratic — never quite still, always within half a percent.
   Now set `object_size = 1`: the cube is 64× heavier **and** displaces 64×
   more water, and the draft does not move at all. Size cancels; only the
   ratio matters. That is why a steel hull works.

2. **Neutral buoyancy.** Set `object_density = 1000`: ratio 1, submerged
   100 %, `Net force` exactly 0, `Verdict` 1. The block hangs wherever you
   leave it — submarines do this by flooding ballast tanks.

3. **Steel sinks, and the slider now reaches it.** Set
   `object_density = 7850`:

   ```
     Density ratio                     7.85 >1 sinks
     Net force                  -1049.618008 N
     Verdict                       2  0=floats 1=neutral 2=sinks
   ```

   The range goes to 12000 kg/m³ precisely so the hint's "steel ~7850" is
   something you can actually type.

4. **Aluminium floats on mercury.** Set `object_density = 2700` and
   `fluid_density = 13546`:

   ```
     Density ratio                 0.199321 <1 floats
     Submerged fraction           20.321878 %
     Floating draft (theory)           20 %
   ```

   A third of the density, so only a fifth of the block is under. Drop
   `fluid_density` back to 1000 and the same aluminium sinks.

5. **No gravity, no buoyancy.** Set `gravity = 0`: `Weight` and
   `Buoyant force` both go to 0, `Net force` is 0, and the block just sits
   where it started. Buoyancy is a *weight* effect on both sides.

## 9.2 Bernoulli — `bernoulli`

| slider | range | default | what it does |
|---|---|---|---|
| `density` | 100 … 2000 kg/m³ | 1000 | water; denser fluid = bigger pressure swings |
| `flow_rate` Q | 0.001 … 0.5 m³/s | 0.06 | constant along the pipe (continuity) |
| `area_wide` | 0.002 … 0.2 m² | 0.02 | the fat section |
| `area_narrow` | 0.001 … 0.2 m² | 0.005 | squeeze it and the fluid speeds up |
| `height_wide`, `height_narrow` | −3 … 3 m | 0, 0 | raise one end to bring in ρgh |

Defaults: A₁ = 0.02, A₂ = 0.005 → ratio 4, so **v₁ = 3 m/s, v₂ = 12 m/s**.

**Experiments**

1. **Continuity first, then Bernoulli.** Run the defaults:

   ```
     Flow rate Q                         0.06 m³/s
     Speed (wide)                        3 m/s
     Speed (narrow)                     12 m/s
     Speed ratio                         4 = A₁/A₂
     Pressure (wide)                101325 Pa
     Pressure (narrow)              33825 Pa
     Pressure drop                   67500 Pa
     Dynamic pressure (wide)         4500 Pa
     Dynamic pressure (narrow)      72000 Pa
     Bernoulli total (wide)        105825 Pa
     Bernoulli total (narrow)      105825 Pa
     Bernoulli residual                0 Pa (should be 0)
     Area × speed check                0 m³/s (should be 0)
   ```

   Two audit readouts: the Bernoulli total is **identical** at both ends, and
   `A × v` is the same 0.06 m³/s everywhere. The speed went up 4×, so the
   dynamic pressure went up **16×** (it goes as v²), and the static pressure
   paid for all of it. The total did not move — energy was redistributed,
   not created.

2. **Squeeze the pipe and the effect scales as the square.** Set
   `area_narrow = 0.01` (ratio 2 instead of 4):

   ```
     Speed (narrow)                     6 m/s
     Pressure (narrow)              87825 Pa
     Pressure drop                   13500 Pa
   ```

   Halving the speed ratio cut the pressure drop from 67500 to 13500 Pa —
   almost exactly 1/5, because the dynamic pressure is ½ρv². Wing lift and
   the shower-curtain effect are this number.

3. **Bring in the height term.** Set `height_narrow = 1` (the narrow section
   is a metre higher). The pressure there drops by an extra ρgh = 1000 ×
   9.80665 × 1 ≈ **9807 Pa**, but the *Bernoulli total* readout stays
   identical at both ends — because it includes ρgh. Set `height_wide` to
   3 and watch which end now has the lower static pressure.

4. **A denser fluid amplifies everything.** Set `density = 2000` (double):
   every pressure difference doubles while the speeds do not change at all.
   The velocities are set by continuity alone; only the pressures know about
   density.

## Where it lives

`fluids.rs` implements both as `Sim`s. Buoyancy integrates a genuine ODE —
weight, buoyancy scaled by the submerged fraction, and quadratic drag
`½ρ C_d A |v| v` — so the block really does oscillate down through its
draft and settle, rather than teleporting to equilibrium. Bernoulli is
algebraic: it evaluates continuity and the Bernoulli constant along the pipe
and prints the residual so you can check the identity yourself. Both formulas
are also exported from `physics-core::forces` (`buoyancy`) and reused by the
integration tests in `tests/textbook.rs`.
