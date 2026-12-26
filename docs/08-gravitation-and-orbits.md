# 8. Gravitation & orbits

**Key:** `orbit` · **Group:** Gravitation
**Source:** `crates/physics-sims/src/gravitation.rs`

## The model

One body of mass m orbiting a fixed central mass M. The central mass does not
move (it is infinitely heavy by construction), there is no third body, no
oblateness, no atmospheric drag, no relativity. Newton's inverse-square law
alone, in a plane.

The launch is controlled by **how fast you set it going compared with the
circular speed at that radius** — a single slider, `speed_fraction`, which
turns out to control everything:

```
s < 1        ellipse with r₀ as the apoapsis (you launched too slow)
s = 1        perfect circle
1 < s < √2   ellipse with r₀ as the periapsis (you launched too fast)
s = √2       parabola — exactly unbound
s > √2       hyperbola — leaves forever
```

## The equations

```
F       = G M m / r²
v_circ  = √(GM/r)              circular speed
v_esc   = √(2GM/r) = √2·v_circ escape speed at the same radius
ε       = v²/2 − GM/r          specific energy: <0 bound, =0 parabola, >0 open
a       = 1 / (2/r − v²/μ)     semi-major axis, from vis-viva (μ = GM)
T       = 2π √(a³/GM)          Kepler's third law
```

A handy consequence the sim demonstrates directly: launching tangentially at
speed `s·v_circ` from radius r₀ gives

```
a = r₀ / (2 − s²)
```

which you can verify against the `Semi-major axis` readout in experiment 2.

## The knobs

| slider | range | default | what it does |
|---|---|---|---|
| `central_mass` M | 1e11 … 5e13 kg | 5e12 | bigger M = faster orbits at every radius |
| `radius` r₀ | 5 … 80 m | 20 | launch distance (units are scaled so orbits fit on screen) |
| `speed_fraction` s | 0.3 … 1.6 | 1.0 | **the whole experiment lives here** |
| `tangential` | 0 … 360 ° | 90 | 90° = purely sideways; 0° = straight up |
| `trail_length` | 100 … 8000 | 3000 | how much path is kept on screen |

Defaults: M = 5e12 kg, r = 20 m → **v_circ = 4.084819 m/s**,
**v_esc = 5.776807 m/s**, ε = **−8.342875 J/kg**, T = **30.763589 s**.

## Experiments

**1 — a circle, and the three numbers that define it.**
Run the defaults for 60 s (about two orbits):

```
  Speed                     4.084819 m/s
  Circular speed here       4.084819 m/s
  Escape speed here         5.776807 m/s
  v / v_circ                       1
  Specific energy          -8.342875 J/kg
  Orbit type                       0  0=bound 1=parabola 2=escape
  Semi-major axis                 20 m
  Periapsis                       20 m
  Apoapsis                        20 m
  Period                   30.763589 s
  Vis-viva check            0 J/kg (should be 0)
```

`Vis-viva check` is the sim auditing its own arithmetic: ε computed from the
live state minus ε from the vis-viva relation. Zero means they agree.

**2 — launch too slow and you get an ellipse with a matching formula.**
Set `speed_fraction = 1.2`:

```
  Semi-major axis          35.714286 m
  Periapsis                     20 m
  Apoapsis                51.428571 m
  Period                   73.409955 s
  Specific energy          -4.67201 J/kg
```

Check the formula: `a = r₀/(2 − s²) = 20/(2 − 1.44) = 20/0.56 = 35.714 m`. ✔
And Kepler: `T ∝ a^1.5`, so `30.76 × (35.714/20)^1.5 = 73.4 s`. ✔ Two
textbook laws, verified against two readouts.

**3 — too slow, and you fall.**
Set `speed_fraction = 0.5`: `a = 20/1.75 = 11.43 m`, `T = 13.29 s`, and the
body swings down to a periapsis of **2.857145 m** (check: `e = r_a/a − 1 =
0.75`, `r_p = a(1−e) = 2.857 m`) before climbing back. Set it to 0.3 and the
orbit becomes a needle: `a = 10.47 m`, periapsis **0.943053 m**, period
11.654053 s — a near-total plunge that still conserves energy perfectly.
Energy is what decides whether you come back, not how close you get.

**4 — escape, exactly.**
Set `speed_fraction = 1.4142135623730951` (√2 to machine precision):

```
  Specific energy         ≈0 J/kg
  Orbit type                       1  ← parabola
  Period                1e18 s (no period)
  Semi-major axis     1e18 m (open orbit)
```

Push slightly above √2 and `Orbit type` flips to 2. **Read those last two
carefully:** an open orbit has no period and no finite semi-major axis, so
rather than printing `inf` (which would break tables and CSV files) the sim
prints a sentinel and says so *in the unit*. That is a deliberate contract —
there is a test that sweeps every slider to both ends and asserts no readout
is ever `NaN` or infinite.

**5 — gravity does no work in a closed orbit.**
Watch `Speed` and `Radius` together on any ellipse: the body is fastest at
periapsis, slowest at apoapsis, and `Specific energy` never moves. The
potential energy is doing all the trading. Turn on the `energy` chart in the
GUI and it is a flat line while speed oscillates.

**6 — escape speed is √2 × circular, always.**
Read the two numbers in experiment 1: 5.776807 / 4.084819 = 1.414214. It does
not depend on the radius, the mass or the shape of the orbit — because
escaping means going from ε = −GM/r to ε = 0, and the kinetic energy must
double, not the speed.

## Where it lives

`gravitation.rs` integrates the inverse-square acceleration with RK4 and
derives every orbit readout from the instantaneous state (vis-viva for a,
Kepler for T, energy for the classification) rather than from stored
geometry — so the numbers are always self-consistent with the position and
velocity you are looking at. `periapsis`/`apoapsis` are tracked from the
running minimum and maximum of r. The physics constants come from
`physics_core::vec::constants::G`.
