# 2. Newton's laws & friction

**Key:** `newton` · **Group:** Mechanics
**Source:** `crates/physics-sims/src/newton.rs`

## The model

A block at rest on a rough horizontal surface, pushed by a constant force.
One dimension. The interesting part is not the motion — it is the *switch*
between two regimes:

* **static friction** matches your push exactly, up to a maximum, so the
  block does not move at all;
* **kinetic friction** is a smaller constant that takes over the instant it
  slides.

Because μₖ < μₛ, friction *drops* when the block breaks free. That single
fact is why objects lurch when they start to move.

## The equations

```
F_net  = m a                    Newton's second law
N      = m g                    normal force on a horizontal surface
f_s    ≤ μₛ N                   static: whatever it needs, up to the limit
f_k    = μₖ N                   kinetic: fixed, and smaller
```

## The knobs

| slider | range | default | what it does |
|---|---|---|---|
| `applied` | −100 … 100 N | 10 | your push; negative pushes the other way |
| `mass` | 0.5 … 50 kg | 5 | Newton's second law: a ∝ 1/m for fixed F |
| `mu_static` | 0 … 1.5 | 0.5 | grip at rest |
| `mu_kinetic` | 0 … 1.5 | 0.3 | sliding friction |
| `gravity` | 0 … 25 m/s² | 9.80665 | sets N = mg, and with it both limits |

With the defaults: N = 49.033 N, **μₛN = 24.517 N**, **μₖN = 14.710 N**.

## Experiments

**1 — below the limit, friction equals your push exactly.**
Leave `applied = 10` and press play for a couple of seconds:

```
  Applied force                   10 N
  Friction                       −10 N      ← exactly cancels the push
  Net force                        0 N
  Acceleration                     0 m/s²
  State                            1        ← 1 = held static
```

Friction is *reactive*: it is not a fixed number, it is whatever the situation
demands, capped at 24.517 N. It is also reported **signed** — −10 N here,
because the push points the +x way and friction points the other way. Now
nudge `applied` up one notch past 24.517.

**2 — breaking free makes friction drop.**
Set `applied = 100`:

```
  Friction                       −14.71 N   ← μₖ N, and it opposes the push
  Net force                       85.29 N
  Acceleration                   17.058 m/s²
  State                            0        ← sliding
```

Compare 24.517 N of resistance before with 14.710 N after — a 40 % drop the
instant the block starts to slide. The `F = m·a check` readout is the
simulation auditing itself: `m·a − F_net`, always 0.

**3 — mass halves the acceleration.**
Keep `applied = 100` and move `mass` from 5 to 10 kg:

```
a = (100 − 0.3 × 10 × 9.80665) / 10 = 7.058 m/s²
```

Note it is *not* exactly half, because the friction term also grew with
mass — set `mu_kinetic = 0` and it becomes exactly half.

**4 — make the block a hockey puck.**
Set both μ sliders to 0: friction disappears, a = F/m for any push, however
tiny. Then set them equal (`μₛ = μₖ = 0.5`): the lurch is gone, because
there is no longer a drop to fall off.

**5 — no gravity, no friction.**
Set `gravity = 0`: N = 0, so both limits are 0 no matter what μ says, and a
10 N push on a 5 kg block gives the textbook a = 2 m/s². Friction needs a
normal force; a normal force needs weight.

## Where it lives

`BlockOnSurface` decides between the two regimes with a `static_hold` flag,
and the `State` readout exposes it (`1 = static, 0 = sliding`) so a plot of
it is a clean step function. The friction helper `friction_opposing(μ, N, v)`
lives in `physics-core::forces` and is reused by the inclined plane.
