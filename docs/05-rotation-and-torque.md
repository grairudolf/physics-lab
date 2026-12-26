# 5. Rotation & torque

**Key:** `rotation` · **Group:** Mechanics
**Source:** `crates/physics-sims/src/rotation.rs`

## The model

A spinning platform — a figure skater, a carousel, a space station — with two
masses you can pull in and push out. There is no external torque, so angular
momentum is conserved *by construction*, and everything interesting follows
from that one line:

```
L = I ω = constant
```

Pull the masses inward and I falls, so ω must rise. The kinetic energy rises
too — and *that* energy comes from your arms, which is why pulling in is
hard work.

## The equations

```
I     = I_body + 2 m r²          torso plus two point masses
L     I ω                        conserved (no external torque)
KE    = L² / (2I)                falls out of the substitution
τ     = I α                      what a torque buys you
```

## The knobs

| slider | range | default | what it does |
|---|---|---|---|
| `arm_mass` | 0 … 20 kg | 4 | the two handheld masses |
| `arm_radius` | 0.2 … 1.5 m | 1 | reach — I grows with **r²** |
| `omega0` | 0.5 … 20 rad/s | 3 | starting spin |
| `body_inertia` | 0 … 10 kg·m² | 1.5 | the torso; the floor under I |
| `sweep_speed` | 0 … 2 Hz | 0.35 | 0 = hold the arms still (then `arm_radius` sets reach) |
| `damping` | 0 … 1 | 0 | ice friction — an *external* torque, so L leaks |

Defaults: I = 1.5 + 2×4×1² = **9.5 kg·m²**, L = 9.5 × 3 = **28.5 kg·m²/s**,
KE = L²/2I = **42.75 J**.

## Experiments

**1 — pull the arms in and the spin up, but L does not budge.**
Press play and watch `Arm radius`, `Angular velocity ω` and `L drift`
together for 30 s:

```
  Arm radius                0.15 m
  Moment of inertia I       1.68 kg·m²
  Angular velocity ω       16.96 rad/s
  L drift                     0 %
  Rotational KE           241.7 J
  KE gain                  5.65 ×
```

L stayed at 28.5 kg·m²/s the whole time (1.68 × 16.96 = 28.5), while ω went
from 3 to 17 rad/s — 5.65× faster — and the kinetic energy went up by the
same factor. Your arms did 199 J of work.

**2 — reach beats mass, because of the square.**
`I = I_body + 2 m r²`. Move `arm_radius` from 1.0 to 0.5 (halve it) with
`arm_mass = 4`: the arm term falls from 8.0 to 2.0, a factor of four. Move
`arm_mass` from 4 to 8 instead and the term only doubles. Radius is squared,
mass is not — which is why tucking in works far better than putting on
weights.

**3 — the torso is the floor.**
Set `body_inertia = 1.5` and pull to r = 0.15: I can never drop below
1.68 kg·m², so ω can never exceed L/1.68 = 16.96 rad/s. Raise `body_inertia`
to 8 and the same pull gives a much smaller speed-up. The torso is what
stops the skater from spinning infinitely fast.

**4 — a torque is exactly what breaks conservation.**
Set `damping = 0.2`, reset, run 30 s: `L drift` climbs steadily away from
0 %. Damping is an external torque (ice friction), so L is no longer
conserved — and the `KE gain` ratio shrinks with it. This is the cleanest
way to see the difference between a *constraint* (the arms moving inward,
internal) and a *force* (friction, external).

**5 — energy is not conserved here, and that is the point.**
With `damping = 0` the total energy of the platform is *not* constant: the
skater's arms supply it. Only **L** is conserved. Contrast with the
pendulum ([03-energy-and-power.md](03-energy-and-power.md)) where energy is
conserved and L is not even defined — the two conservation laws are
different tools for different symmetries.

## Where it lives

`AngularMomentum` keeps `l` and `l0` as explicit state rather than deriving
them each frame, so `L drift` is a genuine measurement of integration error,
not a tautology. `inertia()` is `body_inertia + 2·arm_mass·radius()²` and the
radius sweep is `reach × (0.575 + 0.425 cos(2π f t))`, which keeps the arms
inside the slider's range at any sweep speed.
