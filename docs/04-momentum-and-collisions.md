# 4. Momentum & collisions

**Key:** `collisions` · **Group:** Mechanics
**Source:** `crates/physics-sims/src/momentum.rs`

## The model

Two discs on a line, moving toward each other, meeting head-on. The impulse
solver is the engine's own `Contact::resolve` — the same code that handles
every collision in `physics-core` — so what you watch here is what the engine
really does, not an animation of it.

One number controls everything: the **coefficient of restitution** e.

* `e = 1` — perfectly elastic: all kinetic energy survives.
* `e = 0` — perfectly inelastic: they stick and move off together.
* in between — the usual real world: momentum survives, energy does not.

## The equations

```
p       = m₁v₁ + m₂v₂                 total momentum — always conserved
e       = |v₁′ − v₂′| / |v₁ − v₂|     coefficient of restitution
v_common= (m₁v₁ + m₂v₂) / (m₁ + m₂)   what an e = 0 collision ends at
```

## The knobs

| slider | range | default | what it does |
|---|---|---|---|
| `mass1`, `mass2` | 0.2 … 20 kg | 2, 4 | heavier bodies carry more momentum |
| `speed1` | −20 … 20 m/s | 6 | sign matters — head-on means opposite signs |
| `speed2` | −20 … 20 m/s | −4 | |
| `restitution` | 0 … 1 | 0.7 | 0 = stick, 1 = bounce perfectly |

Defaults give **p = 2×6 + 4×(−4) = −4 kg·m/s** and
**KE = ½·2·36 + ½·4·16 = 68 J** before anything happens.

## Experiments

**1 — momentum never moves, whatever you do.**
Run with `restitution` = 0, 0.5, 0.7 and 1. In every case:

```
  Momentum before             -4 kg·m/s
  Momentum after              -4 kg·m/s
  Momentum change               0 kg·m/s (must be 0)
```

That readout exists precisely so you can check it. Conservation of momentum
does not depend on what the objects are made of — it follows from Newton's
third law and nothing else.

**2 — energy only survives at e = 1.**
With the defaults (e = 0.7) some energy is lost. Force it:

```
$ physics-lab run collisions --set restitution=0 --duration 6 --no-plot --no-world
  KE before                   68 J
  KE after                 1.333333 J
  KE lost                  66.666667 J
  KE lost                   98.039216 %
  Velocity 1                -0.666667 m/s
  Velocity 2                -0.666667 m/s
```

Both bodies now move at −0.667 m/s — the common velocity
(−4 kg·m/s ÷ 6 kg). Nearly all the 68 J became heat, sound and deformation.
Now set `restitution = 1`: `KE lost` reads exactly 0 J.

**3 — equal masses swap velocities.**
`mass1 = mass2 = 3`, `speed1 = 5`, `speed2 = −3`, `restitution = 1`:

```
  Velocity 1   -3 m/s      ← what body 2 had
  Velocity 2    5 m/s      ← what body 1 had
  KE lost       0 J
```

This is the Newton's-cradle result and the reason a light ball overtakes a
heavy one: try `mass1 = 0.2`, `mass2 = 20` and watch the light body rebound
at nearly its incoming speed while the heavy one barely notices.

**4 — where did the energy go?**
`KE lost` appears twice — once in joules, once as a percentage. They are the
same number: the joules are what became internal energy of the two bodies.
Nothing is unaccounted for; the momentum ledger is simply kept separately
from the energy ledger.

## Where it lives

`Collisions::step` advances both bodies, asks `circle_circle` for a contact,
builds two throwaway `RigidBody`s, calls `contact.resolve`, and writes the
velocities back. The `before`/`after` snapshots are taken on the first impact
only, which is why the "momentum before / after" pair refers to that one
collision rather than to whatever happened most recently. The bodies recycle
once both have left the stage, so the simulation loops forever.
