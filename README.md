# physics-lab

A physics engine and machine simulator written in **Rust**, built to help
students understand different topics in physics by *running the equations*.

Everything runs **offline**: no network, no services, no data files. The
engine, the simulations and the terminal front-end depend on nothing outside
the Rust standard library; the GUI adds exactly one crate (`macroquad`),
which sits in the local cargo registry cache.

```bash
cargo build --release
./target/release/physics-lab list          # 21 simulations, grouped by topic
./target/release/physics-gui               # the interactive window
```

## Why it is built this way

Most "physics simulator" projects wrap an existing engine (Rapier, Box2D,
PhysX). That gives you a great game, but it hides the exact thing a student is
supposed to learn — *how* the equations become motion.

So this project writes its own small engine instead:

* **`f64` everywhere** — these sims exist to show `9.80665`, not to be fast.
* **Five integrators** (Euler, symplectic Euler, Verlet, RK4, adaptive RK45) so
  you can run the *same* problem under each and watch energy conservation
  change. That comparison is the single most instructive thing in the project.
* **Zero dependencies in the engine** — pure numerics, fully headless.
* **Tests assert against textbook values**, not just "it didn't crash".

## Workspace layout

```
physics-lab/
├── crates/
│   ├── physics-core/     the engine: vectors, integrators, bodies,
│   │                     forces, energy, collision, constraints/machines
│   ├── physics-sims/     one module per physics topic, behind a common Sim trait
│   │   └── tests/        textbook.rs — integration tests through the Sim trait
│   ├── physics-cli/      terminal front-end (binary: physics-lab)
│   └── physics-gui/      graphical front-end (binary: physics-gui)
└── docs/                 the per-topic notes (start at docs/README.md)
```

| crate | depends on | what it does |
|---|---|---|
| `physics-core` | *(nothing)* | the engine — 79 tests |
| `physics-sims` | `physics-core` | the 21 simulations — 150 unit + 44 integration tests |
| `physics-cli` | core + sims | headless runner, tables, ASCII plots, CSV — 10 tests |
| `physics-gui` | core + sims + `macroquad` | interactive window — 7 tests |

**290 tests, no warnings.**

The `Sim` trait in `physics-sims` is the seam: a topic describes its own
parameters, numbers and shapes, and *both* front-ends get it for free.

> The integration tests live in `crates/physics-sims/tests/`, not at the
> repository root — the root manifest is a *virtual* workspace, so a `tests/`
> directory there would never be compiled.

## Topics

**Mechanics** — kinematics · forces & Newton's laws · energy & power ·
momentum & collisions · rotation & torque · simple machines (lever, pulley,
inclined plane, gear) · oscillations & resonance · gravitation & orbits

**Fields & continua** — fluids (Bernoulli, buoyancy) · waves & interference ·
thermodynamics (Carnot, kinetic theory) · electricity (circuits, RC, magnetic
deflection)

**Nuclear** — radioactivity (half-life, decay chains) · nuclear energy
(mass defect, `E = mc²`, fission/fusion, criticality)

That is **14 curriculum topics, 21 simulations**. The CLI's `topics` command
prints them in seven display groups (Mechanics 10, Gravitation 1, Fluids 2,
Waves 1, Thermodynamics 2, Electricity 2, Nuclear 3); the docs split the same
simulations into the 14 pages listed below, because that is how a syllabus
usually runs.

## Documentation

Every topic has a page in [`docs/`](docs/README.md) explaining the model, the
exact equations the code evaluates, every slider, and a set of experiments
with the numbers you should see — those numbers come from running the
commands shown:

| | | |
|---|---|---|
| [01 kinematics](docs/01-kinematics.md) | [02 Newton & friction](docs/02-newton-forces.md) | [03 energy & power](docs/03-energy-and-power.md) |
| [04 momentum](docs/04-momentum-and-collisions.md) | [05 rotation](docs/05-rotation-and-torque.md) | [06 simple machines](docs/06-simple-machines.md) |
| [07 oscillations](docs/07-oscillations-and-resonance.md) | [08 gravitation](docs/08-gravitation-and-orbits.md) | [09 fluids](docs/09-fluids.md) |
| [10 waves](docs/10-waves-and-interference.md) | [11 thermodynamics](docs/11-thermodynamics.md) | [12 electricity](docs/12-electricity.md) |
| [13 radioactivity](docs/13-radioactivity.md) | [14 nuclear energy](docs/14-nuclear-energy.md) | [the engine](docs/engine.md) |

## Building

```bash
cargo build --release          # engine + CLI + GUI
cargo test                     # the whole test suite (290 tests)
cargo run -p physics-cli -- list
```

The engine and CLI have **no external dependencies at all**, so `cargo build
-p physics-cli` works with no network access.

## A tour

```bash
# what exists, and what each one is for
./target/release/physics-lab topics
./target/release/physics-lab info pendulum

# run one, with the knobs you care about
./target/release/physics-lab run projectile --set angle=30 --duration 8
./target/release/physics-lab run resonance   --set drive_freq=20 --duration 60
./target/release/physics-lab run orbit --set speed_fraction=1.2 --csv orbit.csv

# the GUI: space = play/pause, r = reset, s = step, n/p = next/prev,
# wheel = scroll the sidebar, every slider is draggable
./target/release/physics-gui
```

## License

MIT
