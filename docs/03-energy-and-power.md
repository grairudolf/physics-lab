# 3. Energy & power

**Key:** `pendulum` (and `gear` for power) · **Group:** Mechanics
**Sources:** `crates/physics-sims/src/energy.rs`, `machines.rs`

## The model

A simple pendulum: a point mass on a rigid, massless rod of length L,
swinging in a vertical plane. The equation of motion is the **exact**
nonlinear one, not the small-angle approximation:

```
θ̈ = −(g/L) sin θ − c θ̇
```

so the simulation and the textbook formula are allowed to disagree — and
that disagreement is one of the things worth measuring.

## The equations

```
E       = ½ m L² ω² + m g L (1 − cos θ)     kinetic + potential
T_small = 2π √(L/g)                          valid below ~15°
T_exact = 4 √(L/g) · K(sin(θ₀/2))           complete elliptic integral
Tension = m (g cos θ + L ω²)                 peaks at the bottom
P       = F v   ·   P = τ ω                  power (see `gear`)
```

## The knobs

| slider | range | default | what it does |
|---|---|---|---|
| `length` | 0.1 … 5 m | 1 | period grows as √L |
| `mass` | 0.1 … 20 kg | 1 | cancels out of the period |
| `gravity` | 0 … 25 m/s² | 9.80665 | stronger restoring torque, shorter period |
| `amplitude` | 1 … 175 ° | 30 | where the small-angle formula starts to fail |
| `damping` | 0 … 2 1/s | 0 | air and pivot friction — energy leaves here |

At the defaults the energy at release is entirely potential:

```
E = m g L (1 − cos 30°) = 1 × 9.80665 × 1 × 0.133975 = 1.313842 J
```

which is exactly what `Potential energy` reads at t = 0.

## Experiments

**1 — energy sloshes between two buckets, and never leaves.**
Leave `damping = 0` and watch `Kinetic energy`, `Potential energy` and
`Total energy` for 20 s. The first two swap continuously — KE max at the
bottom, PE max at the ends — while `Total energy` sits still. The
`Energy drift` readout is the honest number: **2.9e-8 %** after 20 s of
swinging. That is the integrator's finite step, not a leak — and it is the
number to compare against experiment 2.

**2 — damping is the leak.**
Set `damping = 1`, reset, run 20 s: `Total energy` collapses from 1.313842 J
to **2.5e-9 J** and `Energy drift` reads 100 %. Nothing else changed — this
is what a non-conservative force looks like on a graph, and the contrast
with 2.9e-8 % is the whole lesson.

**3 — the period does not care about mass.**
Set `mass = 1`, measure the period, then `mass = 20`. Identical. Mass
cancels between the inertia term and the restoring torque — which is exactly
why a pendulum clock keeps time regardless of its bob.

**4 — length is the only lever on the period.**
`length = 1` → T = 2.006 s. `length = 4` → T = 4.013 s. Doubling the length
does **not** double the period; √4 = 2 does. That square root is why grand
father clocks are tall.

**5 — the small-angle formula breaks.**
The readouts give you both:

| amplitude | `Period (small angle)` | `Period (exact)` | error |
|---|---|---|---|
| 5° | 2.006409 s | 2.007365 s | 0.05 % |
| 30° | 2.006409 s | 2.041338 s | 1.7 % |
| 90° | 2.006409 s | **2.368246 s** | **18 %** |

Run the pendulum at 90° and count zero-crossings of `Angular speed` with a
stopwatch: you will get 2.37 s, not 2.01 s. Below about 15° the formula is
good to 0.5 %.

**6 — tension peaks at the bottom.**
At release (`ω = 0`) `String tension` reads m·g·cos θ = **8.493 N** for the
defaults (8.503 N after one step, since the angle has barely moved). Let it
swing to the bottom and it climbs to **12.083 N**: the rod must supply the
centripetal term m L ω² as well as the weight.

**7 — where does "power" come in?**

Power is the *rate* of energy transfer, P = F·v. In this project it appears
in the gear train, where `Input power` and `Output power` are both shown:

```
P = τ ω = 10 N·m × 6 rad/s = 60 W
```

Set the gear's `efficiency` below 1 and `Output power` falls below 60 W
while `Input power` does not — the difference is friction heating the teeth.
See [06-simple-machines.md](06-simple-machines.md).

## Where it lives

`energy.rs` contains `small_angle_period`, `exact_period` (a series expansion
of the complete elliptic integral K(k), summed until the terms drop below
1e-16) and the `EnergyBook` drift measurement — all public, all tested
against each other: `exact_period` must converge to `small_angle_period` as
θ₀ → 0, and it does to within 1e-6.
