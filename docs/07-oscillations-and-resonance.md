# 7. Oscillations & resonance

**Keys:** `resonance`, `pendulum` · **Group:** Mechanics
**Sources:** `crates/physics-sims/src/oscillations.rs`, `energy.rs`

## The model

Two oscillators, two lessons.

`resonance` is a **driven, damped harmonic oscillator** — a mass on a spring
being pushed sideways:

```
ẍ + 2ζω₀ẋ + ω₀²x = (F₀/m) cos ω_d t
```

`pendulum` is the same physics in disguise (for small swings) but with the
**exact nonlinear** equation `θ̈ = −(g/L) sin θ − c θ̇`, so it is the place to
see where the textbook's approximation stops being true.

## The equations

```
ω₀    = √(k/m)                                  natural frequency
A     = (F₀/m) / √((ω₀² − ω_d²)² + (2ζω₀ω_d)²)  steady-state amplitude
Q     = 1/(2ζ)                                  sharpness of the peak
T₀    = 2π/ω₀                                   period of the drive-matched swing
```

At resonance (`ω_d = ω₀`) the square root collapses to `2ζω₀²`, so

```
A_resonance = F₀ / (2ζ k)         ← the only place damping appears
```

## The knobs

| slider | range | default | what it does |
|---|---|---|---|
| `stiffness` k | 1 … 500 N/m | 100 | sets ω₀ = √(k/m) |
| `mass` | 0.1 … 20 kg | 1 | heavier = slower |
| `damping` ζ | 0 … 1.5 | 0.05 | 0 = undamped (grows forever), 1 = critically damped |
| `drive_force` F₀ | 0 … 60 N | 5 | how hard you push each cycle; 0 = free oscillation |
| `drive_freq` ω_d | 0.1 … 30 rad/s | 10 | push *here* |

Defaults give ω₀ = √(100/1) = **10 rad/s**, ω_d = **10 rad/s**, ratio **1**,
Q = 1/(2 × 0.05) = **10**, and

```
A = 5 / (2 × 0.05 × 10 × 10) = 0.500 m
```

## Experiments

**1 — tune the drive onto the natural frequency.**
Leave everything at its defaults and run 40 s:

```
  ω₀ natural                         10 rad/s
  ω_d drive                          10 rad/s
  Frequency ratio ω_d/ω₀              1
  Resonance?                          1  1=yes 0=no
  Amplitude (theory)                0.5 m
  Amplitude (measured)         0.499998 m
  Quality factor Q                   10
```

Measured and theory agree to 4 parts in a million. Now move `drive_freq` to
20 rad/s (twice ω₀): the theory drops to **0.01663 m** — thirty times
smaller. You do not have to push hard at the right frequency, you have to
push at *the* frequency.

**2 — damping sets the peak height, and Q tells you how sharply.**
At resonance `A = F₀/(2ζk)`. Set `damping = 0.01`:

```
  Quality factor Q                   50
  Amplitude (theory)                2.5 m
  Amplitude (measured)         2.493506 m
```

ζ fell by 5×, so the amplitude rose by exactly 5× (0.5 → 2.5) and Q rose by
5× (10 → 50). This is why a wine glass shatters: Q in the thousands means a
tiny push at the right frequency builds a huge swing.

**3 — undamped resonance grows without limit.**
Set `damping = 0` and `drive_freq = 10`, and let it run. The amplitude keeps
climbing — there is nothing to remove the energy you keep adding. The readout
reports `1e9` as a sentinel (an honest "unbounded", not a `NaN`) and the
`Quality factor` does the same.

**4 — how to read `Amplitude (measured)`.**
It is the **largest |x| seen since you pressed reset** — not a running
average. That is why off-resonance it reads *higher* than the steady-state
theory (0.0309 m vs 0.0166 m at ω_d = 20): the startup transient overshoots
once before settling, and the peak keeps it. At resonance the transient is at
the same frequency as the steady state, so nothing is missed and the two
numbers coincide. Press **r** (GUI) or re-run the CLI to measure again.

**5 — the pendulum, where the approximation breaks.**
Pendulum readouts give you *both* periods:

| amplitude | `Period (small angle)` | `Period (exact)` | error |
|---|---|---|---|
| 5° | 2.006409 s | 2.007365 s | 0.05 % |
| 30° | 2.006409 s | 2.041338 s | 1.7 % |
| 90° | 2.006409 s | **2.368246 s** | **18 %** |

`Period (exact)` is `4√(L/g)·K(sin(θ₀/2))`, with K evaluated by series. Run
the pendulum at 90° and time it: 2.37 s, not 2.01 s. The small-angle
formula is a *linearisation*, and this is what it costs you.

**6 — Q is a bandwidth, not just a height.**
Halve `damping` and the peak doubles in height *and* narrows by 2×. Sweep
`drive_freq` by hand around 10 rad/s at ζ = 0.05 and you will find the
amplitude stays above 0.35 m (i.e. above A/√2) for roughly
`ω₀/Q = 1 rad/s` — that is the definition of Q as a quality factor.

## Where it lives

`oscillations.rs` drives the engine's `HarmonicOscillator` system, so the
integrator is the same one used by every other topic. The theory amplitude
is computed in `steady_amplitude()` inside `physics-core`, and
`Resonance::observe` prints both it and the measured peak side by side — the
comparison *is* the lesson. The pendulum's elliptic-integral period lives in
`energy.rs::exact_period`, which the integration suite checks converges to
`small_angle_period` as θ₀ → 0.
