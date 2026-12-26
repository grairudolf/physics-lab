# 6. Simple machines — lever, pulley, inclined plane, gear

**Keys:** `lever`, `pulley`, `inclined-plane`, `gear` · **Group:** Mechanics
**Source:** `crates/physics-sims/src/machines.rs` (analytic parts in
`physics-core/src/constraints.rs`)

## The one idea behind all four

A machine does not create energy. It **trades force against distance**, and
the trade is exactly even:

```
mechanical advantage × distance ratio = 1
```

Each of the four simulations reports that product as a readout labelled
`(always 1)`. If you ever see something else, either the machine has
efficiency losses or there is a bug — which is a rather good way to grade
yourself.

```
lever:           F_e · d_e = F_l · d_l        MA = d_e / d_l
pulley:          F = W / n                    rope pulled = n × lift
inclined plane:  MA = 1 / sin θ               a = g (sin θ − μ cos θ)
gear:            ω_out = ω_in · N_in/N_out    τ_out = τ_in · N_out/N_in
```

---

## 6.1 Inclined plane — `inclined-plane`

A block on a ramp: the classic "force and distance traded off" example.

Defaults: θ = 30°, m = 5 kg, μ = 0.15, base = 8 m.

```
  Ramp length                 9.237604 m
  Ramp height                 4.618802 m
  Mechanical advantage               2 ×      ← csc 30° = 2
  Effort to push up          24.516625 N      ← mg sin θ
  Weight down the slope      24.516625 N
  Normal force                42.464040 N      ← mg cos θ
  Acceleration                3.629404 m/s²    ← g(sin θ − μ cos θ)
  Angle of repose             8.530766 °      ← arctan 0.15
```

**Experiments**

1. **MA × height/length = 1.** 2 × 4.6188/9.2376 = 1 exactly. Halve the
   angle and the MA doubles — but the block now travels twice as far to
   reach the same height.
2. **The angle of repose.** Below 8.53° the block will not slide at all:
   `Sliding?` reads 0 and `Acceleration` is 0 no matter how long you wait.
   Above it, it slides. That angle depends only on μ, not on mass — check it
   by changing `mass`.
3. **Mass cancels out of the acceleration.** Set `mass = 5` then
   `mass = 50`: `Acceleration` does not move (3.629404 m/s² both times),
   because both the driving force mg sin θ and the friction μ mg cos θ scale
   with m. Heavy and light blocks go down the ramp together.
4. **Friction can beat the ramp.** Set `friction = 0.9` (> tan 30° = 0.577)
   and the block sticks. Set it to 0 and `a = g sin θ = 4.903 m/s²`.

---

## 6.2 Lever — `lever`

A bar on a pivot. Balance is about **moments**, not forces.

Defaults: effort arm 2 m, load arm 0.5 m, effort 50 N, load 50 N.

```
  Mechanical advantage               4 ×      ← 2 / 0.5
  Moment (effort)              100 N·m        ← 50 × 2
  Moment (load)                 25 N·m        ← 50 × 0.5
  Net torque                    75 N·m
  Effort needed to balance      12.5 N        ← 50 × 0.5 / 2
  Load that effort can lift     200 N
  Distance ratio                 0.25 ×
  MA × distance ratio              1 (always 1)
```

**Experiments**

1. **Balance means equal moments.** Set `effort = 12.5`: now
   12.5 × 2 = 50 × 0.5 = 25 N·m, `Balanced?` reads 1 and `Net torque` is 0.
   Note the forces are *not* equal (12.5 N vs 50 N) — that is the whole
   trick.
2. **Four times the force, four times the travel.** MA = 4 means your hand
   moves 4× as far as the load. `MA × distance ratio` stays at 1 however you
   move the arms.
3. **The pivot carries the rest.** The effort plus the load is 62.5 N but
   the bar only lifts 50 N — the extra 12.5 N goes into the pivot. Levers
   redirect force, they do not remove it.
4. **Watch it oscillate.** `damping` defaults to 0.6 so the bar settles;
   set it to 0 and the lever rings forever, which is a nice bridge to
   [07-oscillations-and-resonance.md](07-oscillations-and-resonance.md).

---

## 6.3 Pulley & block and tackle — `pulley`

Rope strands share the load.

Defaults: 3 strands, 30 kg load, η = 0.9.

```
  Mechanical advantage              2.7 ×      ← 3 × 0.9
  Load weight                 294.1995 N
  Ideal effort                  98.0665 N      ← W / n
  Actual effort                108.962778 N    ← W / (n η)
  Efficiency                        90 %
  Rope pulled                       3 m        ← 3 × 1 m lift
  Rope ÷ lift                       3 = strands
  Ideal MA × (lift/rope)             1 (always 1)
```

**Experiments**

1. **Each strand adds one to the MA.** Set `strands = 1`: MA = 1, and the
   readout tells you a single fixed pulley only changes the *direction* you
   pull — it is not a force multiplier at all. At 6 strands the ideal effort
   is W/6.
2. **Force gained, distance paid.** `Rope ÷ lift` always equals `strands`.
   Raise the load 1 m with a 6-strand tackle and you must haul 6 m of rope.
3. **Efficiency only ever makes it worse.** Set `efficiency = 0.5`: the real
   MA halves (2.7 → 1.5) and `Actual effort` rises above `Ideal effort`.
   The `Ideal MA × (lift/rope)` readout stays at 1 — losses do not break the
   conservation of energy, they just mean you pay more force for the same
   distance.
4. **The load falls when you stop pulling.** `effort` defaults to 120 N
   against an ideal requirement of 98 N; with η = 0.9 you actually need
   109 N, so it still rises. Drop `effort` below 109 N and watch it sink.

---

## 6.4 Gear train — `gear`

Speed and torque trade places. Power does not.

```
P = τ ω
ω_out = ω_in × (N_in / N_out)
τ_out = τ_in × (N_out / N_in) × η
```

Defaults: 12-tooth driver, 36-tooth driven, 6 rad/s, 10 N·m, η = 1.

```
  Speed ratio                0.333333 ×      ← 12 / 36
  Torque ratio                      3 ×
  Input speed                  6 rad/s
  Output speed                 2 rad/s
  Input torque                10 N·m
  Output torque               30 N·m
  Input power                  60 W
  Output power                 60 W
  Speed × torque ratio            1 (always 1)
```

**Experiments**

1. **The trade is exact.** Speed ÷ 3, torque × 3, and `Speed × torque
   ratio` is 1. You cannot have both.
2. **Power is the invariant.** 10 × 6 = 60 W in, 30 × 2 = 60 W out. Now set
   `efficiency = 0.9`: `Output power` drops to 54 W while `Input power`
   stays at 60 W, and `Power lost` reads 10 %. Friction in the mesh is the
   only place the missing6 W can go.
3. **The driven gear turns the other way.** Watch the two circles in the
   viewport — that reversal is why an odd number of gears between the pedal
   and the wheel makes you pedal forward to go forward.
4. **A bicycle's climbing gear.** Set `driven_teeth = 60`,
   `driver_teeth = 12`: output speed ÷ 5, torque × 5. That is the gear you
   pick for a hill — you spin the pedals slowly and the wheel turns slowly
   but forcefully.

---

## Where it lives

`machines.rs` holds the four `Sim` implementations; the arithmetic itself is
in `physics-core::constraints` as `Lever`, `Pulley::block_and_tackle`,
`GearTrain` and `InclinedPlane`. Those types return the *ideal* quantities
(`mechanical_advantage`, `effort_for`, `rope_distance`, `angle_of_repose`,
`speed_ratio`, `torque_ratio`) and the simulations animate them, which is
why the readouts match the textbook formulas to machine precision — the
integration tests in `tests/textbook.rs` assert each one of them.
