# The engine

Everything in this project rests on four small crates. This page explains what
each one does and — more importantly — *why it is shaped that way*.

```
physics-core      zero dependencies: pure numerics, no I/O at all
physics-sims      one module per topic, all behind a 7-method trait
physics-cli       binary `physics-lab`  — tables, ASCII plots, CSV
physics-gui       binary `physics-gui`  — an interactive window
```

`physics-core` and `physics-sims` and `physics-cli` depend on **nothing**
outside the Rust standard library, so `cargo build -p physics-cli` works with
the network unplugged. The GUI adds exactly one crate, `macroquad`, which
renders the window.

---

## 1. Why not use an existing physics engine?

Wrapping Rapier or Box2D gives you a great game and hides the thing a student
is supposed to learn: *how an equation becomes motion*. So the engine is
written here, in about 2 000 lines you can read in an afternoon.

Three deliberate choices follow from that:

* **`f64` everywhere.** These simulations exist to display `9.80665`, not to
  run at 240 Hz.
* **Flat `f64` state vectors.** A system is a slice of numbers, not a graph
  of objects. That is what lets one integrator run any problem.
* **Tests assert textbook values**, not "it didn't crash".

---

## 2. Vectors and constants

`physics_core::Vec2` is a pair of `f64` with the usual arithmetic, plus
`dot`, `cross`, `perp`, `length`, `normalized`, and a `Vec3` for
three-dimensional forces (the magnetic deflection uses it).

`physics_core::vec::constants` holds the SI values used everywhere —
`G0 = 9.80665`, `G = 6.67430e-11`, `K_B`, `E_CHARGE`, `M_P`, `M_E`,
`EPSILON_0`, `SIGMA`, and so on. No simulation hard-codes a physical
constant; they all come from there.

---

## 3. Integrators

The heart of the crate. A system is anything that implements:

```rust
pub trait System {
    fn dim(&self) -> usize;                                  // state length
    fn deriv(&self, t: f64, y: &[f64], out: &mut [f64]);     // dy/dt
}
```

`y` is `[q…, v…]` — positions then velocities — and `deriv` fills `out` with
`[v…, a…]`. Five methods advance it:

| `Method` | order | symplectic? | behaviour |
|---|---|---|---|
| `Euler` | 1 | no | energy drifts upward — the classic bug, kept on purpose |
| `Symplectic` | 1 | yes | energy bounded, cheap; the standard game-loop choice |
| `Verlet` | 2 | yes | excellent for conservative systems |
| `Rk4` | 4 | no | very accurate per step, but not energy-preserving |
| `Rk45` | 4(5) | no | adaptive step size, error-controlled |

The pedagogical payoff: run the *same* pendulum under `Euler` and `Verlet`
and watch the first one gain energy forever while the second does not. That
comparison is the single most instructive thing in the project.

`step(&system, method, t, &mut y, dt)` returns a `StepReport`; `integrate_n`
runs a whole trajectory. RK45 additionally exposes `rk45_step_with_retries`
with `MAX_RETRIES = 40`, because a stiff problem should slow down rather than
silently produce garbage.

---

## 4. Bodies, forces, energy, collisions

* **`bodies`** — `Particle` (mass, position, velocity, force accumulator) and
  `RigidBody` (adds orientation, angular velocity, inertia, torque) with
  helpers like `disc()` and `from_box()`.
* **`forces`** — one function per force: `gravity_uniform`, `gravity_pair`,
  `central_acceleration`, `spring`, `drag_linear`, `drag_quadratic`,
  `terminal_velocity`, `coulomb`, `lorentz_magnetic`, `cyclotron_radius`,
  `cyclotron_period`, `buoyancy`, `kinetic_friction`, `friction_opposing`,
  `orbital_velocity`, `escape_velocity`, `lorentz_factor`,
  `relativistic_energy`.
* **`energy`** — `Energy { kinetic, potential, … }` and `EnergyBook`, which
  tracks the initial energy and reports *drift as a percentage*. That number
  is what the pendulum and resonance readouts show.
* **`collision`** — `circle_circle`, `circle_floor`, `circle_aabb` return an
  optional `Contact` carrying normal, penetration and restitution;
  `Contact::resolve` applies an impulse (with `combine_restitution` and
  `inelastic_energy_loss` alongside it for the momentum topic).

---

## 5. Constraints and machines

`constraints.rs` is where the "machines" half of the project lives, and it is
shared between the engine and the topic modules:

```rust
DistanceConstraint, Spring,
AtwoodMachine,          // two masses over a pulley
Lever,                  // moments: effort × arm = load × arm
Pulley,                 // block_and_tackle(strands).with_efficiency(η)
GearTrain,              // speed ratio, torque ratio, mesh efficiency
InclinedPlane,          // MA = csc θ, angle of repose = arctan μ
```

They are *analytic* — they return the ideal mechanical advantage, the effort
for a load, the rope distance for a lift — and the simulations animate them.
That keeps the number a student reads identical to the number in the
textbook.

---

## 6. The `Sim` trait — the seam

`physics-sims/traits.rs` defines the contract every topic implements:

```rust
pub trait Sim {
    fn meta(&self) -> SimMeta;                 // title, topic, equations, takeaways
    fn params(&mut self) -> &mut [Param];      // the sliders
    fn step(&mut self, dt: f64);
    fn reset(&mut self);
    fn observe(&self) -> Observation;          // readouts + time series
    fn draw(&self) -> Vec<BodyView> { … }      // shapes in world coordinates
    fn bounds(&self) -> (Vec2, Vec2) { … }     // world box the camera fits
    fn time(&self) -> f64 { 0.0 }
    fn default_speed(&self) -> f64 { 1.0 }
}
```

`Param` carries `key`, `label`, `value`, `min`, `max`, `unit`, `hint` and a
`fraction()`/`set_fraction()` pair, so a front-end only ever sees a 0..1
position for a slider. `Readout` is `(label, value, unit)`. `BodyView` is
`Circle`, `Line`, `Point` or `Path` — the GUI draws them with OpenGL, the CLI
draws them with Bresenham in ASCII.

**A topic never mentions a screen, a file or a terminal.** It only says what
it is, what its knobs are, what its numbers are and what shapes it makes.

---

## 7. The registry

`registry.rs` is the single place that knows every simulation:

```rust
pub fn all_metas() -> Vec<SimMeta>   // menu order
pub fn keys() -> Vec<&'static str>   // CLI keys
pub fn build(key: &str) -> Option<Box<dyn Sim>>
pub fn topics() -> Vec<String>       // curriculum groups
```

**Adding a topic is: implement `Sim`, then two lines in `build` plus one line
in `all_metas`.** Both front-ends pick it up automatically — the sidebar, the
`list` command, the `info` page, the tables, the plots, the CSV header.

Unknown keys return `None`, which the CLI turns into a Levenshtein
"did you mean `pendulum`?" message.

---

## 8. The front-ends

**CLI** (`physics-lab`) has no argument-parsing dependency: a hand-rolled
parser, and a `struct Error { message, usage }` so only usage mistakes dump
the help text. It offers `list`, `topics`, `info <key>` and `run <key>` with
`--dt`, `--steps`, `--duration`, `--set k=v`, `--interval`, `--csv`,
`--csv-every`, `--no-world`, `--no-table`, `--no-plot`. The world renderer is
Bresenham line drawing; the charts are ASCII, and a series that is flat to
within 1e-9 is reported as `constant at … (no drift over N samples)` instead
of amplifying round-off into a fake wobble.

**GUI** (`physics-gui`) is a single `main.rs` that knows nothing about any
particular topic: it asks the registry for a simulation, asks *that* for its
parameters, numbers and shapes, and draws whatever comes back. It letterboxes
the simulation's own world bounds over a nice-stepped grid, overlays the
readout table, and draws up to three time-series charts along the bottom.
Text prefers a system font (probed locally — DejaVu and friends — never
fetched) because macroquad's bundled bitmap font has no Greek or math glyphs;
failing that it transliterates Greek and maths to ASCII so nothing renders as
tofu.

---

## 9. Testing

```bash
cargo test --workspace        # 290 tests
```

| suite | what it covers |
|---|---|
| `physics-core` (79) | integrator order and energy behaviour, vectors, impulses, machines |
| `physics-sims` (150) | per-topic unit tests, one module at a time |
| `physics-sims/tests/textbook.rs` (44) | every simulation against the closed-form answer, **through the public trait** |
| `physics-cli` (10) | argument parsing, formatting, ASCII rendering |

The integration suite is the interesting one: it drives `build(key)` exactly
the way the CLI and GUI do, so a regression in a default, in the registry or
in an integrator shows up there. Two of its tests sweep every slider to both
ends and assert that no readout is ever `NaN` or infinite — the invariant
that tables, plots and CSV files depend on.
