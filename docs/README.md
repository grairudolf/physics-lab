# Physics Lab — the notes

These pages explain **what each simulation is modelling, which equations it is
running, and what to do with the sliders**. They are written for a student who
has the equations from a lecture and wants to see them move.

Everything here is produced by code that ships in this repository: no data
files, no downloads, no network. If you can build the project, you can read
every number on this page in the source.

## Running things

```bash
cargo build --release

# the terminal front-end
./target/release/physics-lab topics                 # the curriculum
./target/release/physics-lab list                   # every simulation
./target/release/physics-lab info pendulum          # equations, knobs, readouts
./target/release/physics-lab run pendulum --set length=2 --duration 30
./target/release/physics-lab run pendulum --csv pendulum.csv

# the graphical front-end
./target/release/physics-gui
```

In the GUI: **space** plays/pauses, **r** resets, **s** steps one frame,
**n**/**p** switch simulation, the mouse wheel scrolls the sidebar, and every
slider is draggable.

## The fourteen topics

| # | Topic | Simulations | Notes |
|---|---|---|---|
| 1 | Kinematics | `projectile` | [01-kinematics.md](01-kinematics.md) |
| 2 | Newton's laws & friction | `newton` | [02-newton-forces.md](02-newton-forces.md) |
| 3 | Energy & power | `pendulum` (+ `gear` for power) | [03-energy-and-power.md](03-energy-and-power.md) |
| 4 | Momentum & collisions | `collisions` | [04-momentum-and-collisions.md](04-momentum-and-collisions.md) |
| 5 | Rotation & torque | `rotation` | [05-rotation-and-torque.md](05-rotation-and-torque.md) |
| 6 | Simple machines | `inclined-plane`, `lever`, `pulley`, `gear` | [06-simple-machines.md](06-simple-machines.md) |
| 7 | Oscillations & resonance | `resonance` (+ `pendulum`) | [07-oscillations-and-resonance.md](07-oscillations-and-resonance.md) |
| 8 | Gravitation & orbits | `orbit` | [08-gravitation-and-orbits.md](08-gravitation-and-orbits.md) |
| 9 | Fluids | `buoyancy`, `bernoulli` | [09-fluids.md](09-fluids.md) |
| 10 | Waves & interference | `interference` | [10-waves-and-interference.md](10-waves-and-interference.md) |
| 11 | Thermodynamics | `carnot`, `kinetic-gas` | [11-thermodynamics.md](11-thermodynamics.md) |
| 12 | Electricity | `circuit`, `magnetic-deflection` | [12-electricity.md](12-electricity.md) |
| 13 | Radioactivity | `decay` | [13-radioactivity.md](13-radioactivity.md) |
| 14 | Nuclear energy | `fission`, `mass-defect` | [14-nuclear-energy.md](14-nuclear-energy.md) |

And one page about the machinery underneath all of them:
**[engine.md](engine.md)** — integrators, forces, collisions, and how a new
topic gets added in two lines.

## How a page is organised

Each topic page has the same shape:

* **The model** — what is being simulated and what is being left out.
* **The equations** — exactly the ones the code evaluates.
* **The knobs** — every slider, with its range and what it controls.
* **Experiments** — things to try, with the numbers you should see. Those
  numbers are real: they come from running the commands shown.
* **Where it lives** — the source file, so you can read the physics itself.

## A word on accuracy

Every simulation is checked against the closed-form textbook answer by
`crates/physics-sims/tests/textbook.rs` (44 integration tests), and no
readout is ever allowed to be `NaN` or infinite — the two sweep tests at the
bottom of that file drag every slider to both ends and check. So the numbers
on these pages are the numbers the engine produces, and the engine is
expected to agree with the textbook to about 1 % (the residual is the
integrator's finite step of 1/60 s).
