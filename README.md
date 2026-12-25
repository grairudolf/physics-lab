# physics-lab

A physics engine and machine simulator written in **Rust**, built to help
students understand different topics in physics by *running the equations*.

Everything runs **offline**: no network, no services, no runtime dependencies
beyond the Rust standard library (the optional GUI uses one crate, vendored
into the local cargo cache once built).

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
│   ├── physics-cli/      terminal front-end (binary: physics-lab)
│   └── physics-gui/      graphical front-end (binary: physics-gui)
├── docs/                 per-topic explanation notes
└── tests/                cross-crate integration tests
```

| crate | depends on | what it does |
|---|---|---|
| `physics-core` | *(nothing)* | the engine |
| `physics-sims` | `physics-core` | the 14 topic simulations |
| `physics-cli` | core + sims | headless runner, tables, ASCII plots, CSV |
| `physics-gui` | core + sims + `macroquad` | interactive window |

The `Sim` trait in `physics-sims` is the seam: a topic describes its own
parameters, numbers and shapes, and *both* front-ends get it for free.

## Topics

**Mechanics** — kinematics · forces & Newton's laws · energy & power ·
momentum & collisions · rotation & torque · simple machines (lever, pulley,
inclined plane, gear) · oscillations & resonance · gravitation & orbits

**Fields & continua** — fluids (Bernoulli, buoyancy) · waves & interference ·
thermodynamics (Carnot, kinetic theory) · electricity (circuits, RC, magnetic
deflection)

**Nuclear** — radioactivity (half-life, decay chains) · nuclear energy
(mass defect, `E = mc²`, fission/fusion, criticality)

## Building

```bash
cargo build --release          # engine + CLI + GUI
cargo test                     # the whole test suite
cargo run -p physics-cli -- list
```

The engine and CLI have **no external dependencies at all**, so `cargo build
-p physics-cli` works with no network access.

## License

MIT
