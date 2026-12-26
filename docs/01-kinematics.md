# 1. Kinematics — projectile motion

**Key:** `projectile` · **Group:** Mechanics
**Source:** `crates/physics-sims/src/kinematics.rs`

## The model

A single point mass launched from the origin under gravity, with an optional
quadratic air drag. Nothing else: no Magnus effect, no wind, no spin, no
coriolis. That deliberate thinness is what makes the vacuum case exactly
solvable — and therefore makes *drag* the thing you can actually see.

State vector: `[x, y, vₓ, v_y]`, integrated with RK4 at 1/60 s.

## The equations

```
R       = v₀² sin(2θ) / g            range in a vacuum
H       = v₀² sin²θ / (2g)           peak height
t_flight= 2 v₀ sinθ / g              time of flight
F_drag  = −k |v| v                   quadratic drag, k in kg/m
v_term  = √(mg/k)                    terminal velocity
```

## The knobs

| slider | range | what it does |
|---|---|---|
| `speed` | 1 … 120 m/s | muzzle speed v₀ — range grows with **v₀²** |
| `angle` | 0 … 90 ° | launch angle; 45° is optimal only in a vacuum |
| `gravity` | 0 … 25 m/s² | surface gravity (default 9.80665) |
| `drag` | 0 … 0.05 kg/m | quadratic drag coefficient; **0 = perfect vacuum** |
| `mass` | 0.05 … 20 kg | only matters when drag ≠ 0 (through k/m) |

Defaults: v₀ = 25 m/s at 45°, no drag. The formulas give
**R = 63.732263 m, H = 15.933066 m, t = 3.605 s**, and the `Vacuum …
(theory)` readouts print exactly those. The simulation itself lands at
**63.750096 m** after 3.60625 s — 0.03 % high, which is the integrator's
finite step of 1/60 s and nothing more. A student can watch the two numbers
converge by shrinking `--dt`.

## Experiments

**1 — 45° really is best, and complements are equal.**
Run `angle=30` and `angle=60`:

```
$ physics-lab run projectile --set angle=30 --duration 8 --no-plot --no-world
  Range at landing           55.209119 m
  Flight time                     2.55 s
$ physics-lab run projectile --set angle=60 --duration 8 --no-plot --no-world
  Range at landing           55.208333 m
  Flight time                 4.416667 s
```

Identical range (sin 60° = sin 120°), very different flight times. Now try
45° → 63.73 m, the maximum.

**2 — speed is squared.**
Set `speed=50`: `Vacuum range (theory)` reads **254.929053 m** and the shot
lands at 255.000383 m — exactly 4× the 63.73 m of `speed=25`. Double the
speed, quadruple the distance — that is why the readout is labelled "range
grows with v₀²".

**3 — drag costs range, and mass is what you can change about it.**
With v₀ = 40 m/s at 45°:

| drag k | mass | range | vacuum |
|---|---|---|---|
| 0 | 1 kg | — | 163.15 m |
| 0.02 | 1 kg | **54.26 m** | 163.15 m |
| 0.02 | 5 kg | **110.98 m** | 163.15 m |

Same shape, five times the mass, twice the range: drag enters only as *k/m*.
A heavy shot keeps its speed because it has more inertia for the same
retarding force. Turn `drag` up to 0.05 and watch the trajectory go from a
parabola to a lopsided curve that falls almost vertically.

**4 — set gravity to 0.**
The projectile sails off forever and the peak height never stops growing.
Then set `angle=0` with `gravity=0` for a perfectly flat line: horizontal
and vertical motion really are independent.

**5 — terminal velocity.**
With `drag > 0` a `Terminal velocity` readout appears: √(mg/k). Drop the
projectile straight down (`angle=0`) and the speed approaches it — the same
number a skydiver's parachute is designed around.

## Where it lives

`ProjectileSys` implements the engine's `System` trait in five lines — its
`deriv` *is* the free-body diagram. `vacuum_range`, `vacuum_peak` and
`vacuum_flight_time` are public functions used by the readouts **and** by the
integration tests, so the "theory" column and the test suite can never drift
apart.
