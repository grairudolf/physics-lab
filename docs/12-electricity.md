# 12. Electricity — circuits and magnetic deflection

**Keys:** `circuit`, `magnetic-deflection` · **Group:** Electricity
**Source:** `crates/physics-sims/src/electricity.rs`

## The model

`circuit` is a lumped DC circuit: a battery, three resistors you can rewire
three ways, and a capacitor you can charge and hold. Nothing is animated
except the charge on the capacitor — the wires are assumed ideal, the
battery is assumed to have no internal resistance, and the switch is
instantaneous.

`magnetic-deflection` is a single charged particle crossing a finite region
of uniform magnetic field. It is the cleanest possible demonstration of the
Lorentz force, because there is nothing else in the universe of the sim: no
gravity, no electric field, no radiation reaction.

## The equations

```
circuit:  V = I R                              Ohm's law
          R_series = R₁ + R₂ + R₃              series resistances add
          1/R_parallel = 1/R₁ + 1/R₂ + 1/R₃    parallel conductances add
          τ = R_eq C                           charging time constant
          V_c(t) = V (1 − e^{−t/τ})            the charging curve
          ΣV around any loop = 0                Kirchhoff's loop rule

magnet:   F = q v × B                          Lorentz force — always ⊥ v
          r = m v / |qB|                       gyroradius
          T = 2π m / |qB|                      cyclotron period (speed-independent)
          W = F · s · cos 90° = 0               a magnetic field does no work
```

---

## 12.1 DC circuits — `circuit`

| slider | range | default | what it does |
|---|---|---|---|
| `voltage` | 0.5 … 240 V | 12 | the emf; everything scales with it |
| `r1`, `r2`, `r3` | 0 … 500 Ω | 10, 20, 30 | the three resistors |
| `topology` | 0 … 2 | 0 | 0 = all series, 1 = R₂∥R₃ in series with R₁, 2 = all parallel |
| `capacitance` | 0 … 1 F | 0.02 | 0 = plain resistive circuit; τ = R·C |
| `switch` | 0 … 1 | 1 | 1 = closed (charging), 0 = open |

**Experiments**

1. **Series resistances add — and Kirchhoff agrees.** Leave `topology = 0`
   and run one step:

   ```
     Equivalent resistance                  60 Ω      ← 10 + 20 + 30
     Current                          0.197241 A
     V across R₁                      1.972414 V
     V across R₂                      3.944828 V
     V across R₃                      5.917243 V
     Capacitor voltage                0.165515 V
     Voltage loop check                     0 V (should be 0)
   ```

   Add the four voltages: 1.972414 + 3.944828 + 5.917243 + 0.165515 =
   **12.000000 V**. That is Kirchhoff's loop rule printed as an audit
   readout. The current is slightly under 12/60 = 0.2 A because the
   capacitor has already taken 0.166 V in the first 1/60 s.

2. **Parallel conductances add.** Set `topology = 2`:

   ```
     Equivalent resistance            5.454545 Ω
     Current                           1.888305 A
     V across R₁                           12 V
     V across R₂                           12 V
     V across R₃                           12 V
   ```

   Check: 1/(1/10 + 1/20 + 1/30) = 1/0.18333 = **5.4545 Ω**. ✔ Every
   resistor sees the full battery voltage, and the total current is the sum
   of the three branch currents (1.2 + 0.6 + 0.4 = 2.2 A at t = 0). Note
   the contrast with experiment 1: in series the voltages *split*, in
   parallel the currents *split*. Never mix the two rules.

3. **The mixed topology.** Set `topology = 1` (R₂∥R₃, in series with R₁):

   ```
     Equivalent resistance                  22 Ω      ← 10 + (20·30)/(20+30)
   ```

   10 + 12 = 22 Ω. ✔ This is the case students get wrong most often: you
   cannot just add all three.

4. **The charging curve, and where 0.69 comes from.** Keep the defaults
   (τ = 60 Ω × 0.02 F = **1.2 s**) and stop at t = 0.8317 s:

   ```
     Time constant τ                       1.2 s
     t / τ                            0.694444
     Capacitor voltage                6.007779 V
     Capacitor voltage (theory)       6.007779 V
     Charged                     50.064821 % of V
     Current                           0.09987 A
   ```

   At t = 0.693τ = τ ln 2 the capacitor is **half** charged — which is where
   the "half-life" of an RC circuit comes from. The simulated and theoretical
   voltages agree to all seven digits shown, because the sim integrates the
   ODE and then evaluates the closed form next to it for comparison.

   Run to 40 s (33.3 τ) and it is done:

   ```
     Capacitor voltage                       12 V      ← fully charged
     Charge on capacitor                   0.24 C     ← C·V
     Stored energy                         1.44 J     ← ½CV²
     Dissipated in resistors           1.440093 J
     Current                        1.0658e-15 A      ← zero, to rounding
   ```

   **Stored 1.44 J, dissipated 1.440093 J — exactly half and half.** That is
   the classic result: charging a capacitor through a resistor wastes half
   the battery's energy no matter how big R or C is. The current has fallen
   to 1e−15 A, i.e. zero.

5. **Open the switch and nothing happens.** Set `switch = 0` and run 40 s:
   `Current` = 0, `Capacitor voltage` = 0 V, `Charged` = 0 %. The battery is
   disconnected at t = 0, so the capacitor never charged in the first place.
   In the **GUI** you can do the more interesting version: let it charge with
   the switch closed, then flip the switch open mid-run and watch
   `Capacitor voltage` freeze while `Current` drops to 0 — the charge has
   nowhere to go.

6. **Turn off the capacitor.** Set `capacitance = 0`: τ becomes a `1e18`
   sentinel (there is no capacitor to charge, so the "time constant" is
   meaningless — but it must not be `inf`, or `t/τ` would be 0/0 = NaN and
   every table would break). The circuit is now purely resistive, and
   `V_c` stays at 0 forever.

---

## 12.2 Magnetic deflection — `magnetic-deflection`

| slider | range | default | what it does |
|---|---|---|---|
| `charge` | −3 … 3 ×e | 1 | sign flips the bend: protons one way, electrons the other |
| `mass` | 1e−31 … 3e−26 kg | 1.67e−27 | proton; electron 9.11e−31, alpha 6.65e−27 |
| `b_field` | −2 … 2 T | 0.5 | stronger field = tighter circle, r = mv/qB |
| `speed` | 1e5 … 1e7 m/s | 2e6 | faster particles make wider arcs |
| `field_width` | 1 … 12 m | 4 | the region where B ≠ 0; outside it the particle flies straight |

Defaults: proton, v = 2e6 m/s, B = 0.5 T →
**r = mv/qB = (1.67e−27 × 2e6)/(1.602e−19 × 0.5) = 0.041693 m**,
**T = 2πm/qB = 1.3098e−7 s**, f = **7.6346e6 Hz**.

**Experiments**

1. **The magnetic force does no work.** Run 40 s:

   ```
     Speed                           2.0000e6 m/s
     Speed (initial)                 2.0000e6 m/s
     Speed change                   0 m/s (should be 0)
     Kinetic energy                  0.020847 MeV
     Gyroradius r                    0.041693 m
     Gyroradius (theory mv/qB)       0.041693 m
     Cyclotron period T             1.3098e-7 s
     Path length                    7.9967e7 m
     Deflection y                  -7.2387e7 m
   ```

   The particle travelled **80 000 km** and its speed did not change by a
   single measurable amount. `Speed change` is the readout to stare at:
   F = qv × B is always perpendicular to v, so F·v = 0 and the field can
   only ever turn the particle, never push it. That is a completely different
   creature from the electric circuit above, where the field does work on
   every charge it moves.

2. **Double the field, halve the radius and the period.** Set
   `b_field = 1`:

   ```
     Gyroradius r                    0.020847 m      ← half of 0.041693
     Cyclotron period T             6.5492e-8 s      ← half of 1.3098e-7
     Speed change                  2.3283e-10 m/s    ← still zero
   ```

   Both scale as 1/B. The residual `2.3e−10 m/s` after 40 s of stepping is
   floating-point noise on a 2e6 m/s quantity — a relative error of 1e−16,
   which is one part in the last digit of f64.

3. **Reverse the charge, reverse the bend.** Set `charge = −1`:

   ```
     Deflection y                   7.2387e7 m      ← was −7.2387e7
     Gyroradius r                    0.041693 m      ← unchanged
   ```

   The magnitude of the deflection is identical; only the sign flipped. That
   is why a mass spectrometer can separate isotopes and charge states: same
   speed, same field, opposite or different bends.

4. **The period does not care about speed — that is the cyclotron.** Set
   `speed = 1e7` (5× faster): the gyroradius grows 5× (wider circle) but
   `Cyclotron period T` stays at 1.3098e−7 s. A faster particle takes a
   bigger loop but finishes it in the same time. This is precisely why a
   cyclotron can drive particles with a fixed-frequency alternating voltage
   — they arrive back at the dee gap every T, whatever speed they have
   reached.

5. **Heavier particles make wider circles.** Set `mass` to its maximum
   3e−26 kg (about 18 proton masses):

   ```
     Gyroradius r                    0.748981 m      ← 18× the proton's
     Cyclotron period T             2.3530e-6 s      ← 18× longer
   ```

   r ∝ m and T ∝ m, both linearly. Charge-to-mass ratio is what a magnetic
   field actually measures — which is the whole operating principle of the
   mass spectrometer.

6. **B = 0 means no field at all.** Set `b_field = 0`:

   ```
     Gyroradius r                  1.0000e18 m
     Deflection y                            0 m
     Speed change                   0 m/s (should be 0)
   ```

   The particle flies dead straight. Note the radius readout: with no field
   the radius really is infinite, but the sim prints the `1e18` sentinel and
   keeps going — an `inf` in a readout would poison every CSV file and ASCII
   table the front-ends produce. There is a test that drags every slider to
   both ends and asserts this never regresses.

7. **The field has an edge.** `field_width` sets how far the field region
   extends. Outside it the particle stops turning and travels in a straight
   line — which is exactly how a real spectrometer works: bend the beam, let
   it drift, then detect where it landed. The `In field?` readout tells you
   which side of the boundary the particle is on.

## Where it lives

`electricity.rs` implements both sims. The circuit's `equivalent_resistance`
switches on the `topology` slider (with an explicit guard for the degenerate
case R₂ + R₃ = 0, which would otherwise divide by zero), and the charging
curve is integrated rather than evaluated, with the closed form printed
alongside as `Capacitor voltage (theory)` so the two can be compared every
frame. The magnetic sim carries a 2-D position and velocity, applies
`lorentz_magnetic` only while `in_field()` is true, and reports gyroradius
and period from `physics_core::forces::{cyclotron_radius, cyclotron_period}`
— the same functions the integration tests assert against.
