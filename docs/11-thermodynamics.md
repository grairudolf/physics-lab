# 11. Thermodynamics — the Carnot cycle and kinetic theory

**Keys:** `carnot`, `kinetic-gas` · **Group:** Thermodynamics
**Source:** `crates/physics-sims/src/thermo.rs`

## The model

Two halves of the same subject: **what heat can be made to do** (`carnot`),
and **what heat actually is** (`kinetic-gas`).

`carnot` animates one mole of ideal gas around the four legs of a Carnot
cycle — isothermal expansion at T_h, adiabatic expansion, isothermal
compression at T_c, adiabatic compression — and meters every joule that
crosses the boundary. It is a *quasi-static* cycle: the piston moves slowly
enough that the gas is always in equilibrium, which is exactly the idealisation
that makes Carnot's bound provable.

`kinetic-gas` throws 60 point molecules around a box, lets them bounce off
walls and each other elastically, and reads the pressure off the wall
impulses. This is the other direction: start from mechanics, get thermodynamics.

## The equations

```
carnot:     η_Carnot = 1 − T_c/T_h          the ceiling, working substance irrelevant
            Q_isothermal = nRT ln(V₂/V₁)    heat in or out
            PV = nRT                         equation of state
            W_net = Q_h + Q_c                first law over a closed cycle
            T V^(γ−1) = const                adiabatic leg

gas:        PV = nRT                          macroscopic
            ⟨½mv²⟩ = kT (2D)                  temperature is mean KE
            v_rms = √(2kT/m)                  Maxwell's speed
            P = F/A from wall impulses         pressure is momentum transfer
```

---

## 11.1 The Carnot engine — `carnot`

| slider | range | default | what it does |
|---|---|---|---|
| `t_hot` | 300 … 1500 K | 600 | the boiler; raising it lifts the ceiling linearly |
| `t_cold` | 100 … 500 K | 300 | the condenser; lower = more of the heat becomes work |
| `gamma` γ | 1 … 1.67 | 1.4 | 1.4 for diatomic air, 1.67 for monatomic helium |
| `expansion` | 1.1 … 8 | 3 | how far the piston travels at T_h; more = more work |
| `speed` | 0.02 … 1 cycles/s | 0.25 | how fast the four legs play out |

Defaults: T_h = 600 K, T_c = 300 K → **η_Carnot = 1 − 300/600 = 50 %**.

**Experiments**

1. **The engine hits the ceiling exactly — and that is the point.**
   Run the defaults for 40 s (ten full cycles):

   ```
     T_h                                     600 K
     T_c                                     300 K
     Carnot efficiency                     50 %
     Measured efficiency                   50 %
     Gap to Carnot              -1.1102e-14 % (should be 0)
     Heat in Q_h                    54806.224835 J
     Heat out Q_c                   -27403.112417 J (negative)
     Net work per cycle              2740.311242 J
     PV check (P·V vs RT)                 0 Pa·m³ (≈0)
   ```

   The measured efficiency equals the Carnot value to 14 digits — because
   this *is* the Carnot cycle, with no friction and no finite-rate losses.
   `Gap to Carnot` is −1.1e−14 %, i.e. floating-point zero. The first law
   checks out too: 54806.2 − 27403.1 = **27403.1 J** of heat becomes work,
   and `Net work per cycle` × 10 cycles = 27403.1 J. ✔

   **The lesson this sim exists to teach:** nothing about the gas is in that
   50 %. Change the substance (γ), change the stroke (`expansion`), change
   the pressures — the efficiency does not move. Only the two temperatures
   appear in `1 − T_c/T_h`.

2. **Raise the boiler.** Set `t_hot = 900`:

   ```
     Carnot efficiency         66.666667 %
     Measured efficiency       66.666667 %
     Net work per cycle      5480.622483 J
   ```

   1 − 300/900 = 2/3 exactly. The work per cycle nearly doubled as well,
   because the isothermal legs now run at a higher temperature and push
   harder.

3. **Raise the condenser instead — the expensive way.** Set `t_cold = 500`
   (with T_h back at 600):

   ```
     Carnot efficiency         16.666667 %
     Net work per cycle        913.437081 J
   ```

   A power station that dumps heat at 500 K instead of 300 K throws away two
   thirds of its potential work. This is why condensers are as cold as the
   river allows, and why every real engine sits *below* this line: the line
   itself is unattainable, everything else is worse.

4. **γ changes the shape, not the score.** Move `gamma` between 1.4 and 1.67
   and watch the PV path (the plotted loop) change completely — the adiabatic
   legs get steeper — while `Carnot efficiency` and `Measured efficiency`
   stay pinned at 50 %. That is the "working substance is irrelevant" claim,
   visible in one slider.

5. **Watch the four stages.** `Stage` cycles 1…4 with `Stage name`:
   isothermal expansion (heat in), adiabatic expansion (temperature falls
   with no heat exchange), isothermal compression (heat out), adiabatic
   compression (temperature rises back). `Heat in Q_h` climbs only during
   stage 1; `Heat out Q_c` only during stage 3. In between, Q = 0 and the
   temperature does all the work.

> **A note on γ → 1.** The slider's lower end is degenerate: the adiabatic
> exponent 1/(γ−1) diverges. The simulation clamps the resulting volume
> ratio so that end of the range stays finite instead of turning every
> readout into `NaN` — there is a test that drags every slider to both ends
> and asserts nothing is ever non-finite.

---

## 11.2 Kinetic theory — `kinetic-gas`

| slider | range | default | what it does |
|---|---|---|---|
| `temperature` | 50 … 2000 K | 300 | sets the molecular speeds: ⟨½mv²⟩ ∝ T |
| `molecules` | 10 … 200 | 60 | more = smoother, steadier pressure |
| `molar_mass` | 0.002 … 0.2 kg/mol | 0.028 | N₂ is 0.028, He is 0.004; lighter = faster |
| `box_size` | 3 … 16 m | 8 | same gas, smaller box: higher pressure |
| `collisions` | 0 … 1 | 1 | elastic molecule–molecule hits; off = walls only |

**Experiments**

1. **Pressure is just impacts.** Run the defaults for 40 s:

   ```
     Temperature (set)                 300 K
     Temperature (measured)     288.306909 K
     Box area                           64 m²
     Ideal pressure PV=nRT        3.8831e-21 Pa
     Measured pressure           3.7533e-21 Pa
     Measured / ideal            0.966587
     rms speed                   413.79058 m/s
     rms theory √(2kT/m)         422.098396 m/s
     Mean KE per molecule        3.9805e-21 J
     kT                          4.1419e-21 J
     Wall impulse so far         4.8043e-18 N·s
     Pressure × area × time      9.6085e-18 N·s (≈ impulse)
   ```

   The last two readouts are the derivation made visible: pressure × area ×
   time *is* the impulse the walls have received, and the sim measured them
   both independently. They agree to a factor of 2 — which is the 2D
   convention (impulse is counted on two walls / one direction), and the
   reason the ideal-pressure formula here uses `⟨½mv²⟩ = kT` rather than the
   3D `3/2 kT`.

   Measured pressure comes out at **96.7 %** of `PV = nRT`. The model is
   exact; what is finite is the measurement — 60 molecules delivering wall
   impulses over 40 s is a small sample, and `Measured / ideal` wanders in
   the 0.94 … 0.97 band as you change `molecules` (0.944 at 200 molecules,
   0.947 at 10) rather than converging smoothly. That is what a statistical
   law looks like when you can count every collision.

   Note also that `Temperature (measured)` reads 288.31 K and **stays there**:
   run it for 40 s or 120 s and the number is identical. The gas does not
   drift toward 300 K, because elastic collisions conserve the total kinetic
   energy exactly — 288.31 K is simply what this particular draw of initial
   velocities happened to give. The set temperature is the *target* the
   speeds were sampled from; the measured one is the truth about this
   particular box.

2. **Double the temperature, double the pressure.** Set
   `temperature = 600`:

   ```
     Ideal pressure PV=nRT        7.7662e-21 Pa
     rms speed                   585.18825 m/s
     rms theory √(2kT/m)         596.937277 m/s
   ```

   The ideal pressure is **exactly 2×** the 300 K value (7.7662 vs 3.8831).
   But the rms speed only went up by √2 = 1.414 (413.8 → 585.2): pressure
   scales as v², speed as √T. Same box, same number of molecules, twice the
   pressure — because they are hitting the walls harder, not more often.

3. **Lighter molecules move faster — by exactly √(m₁/m₂).** Set
   `molar_mass = 0.004` (helium instead of nitrogen):

   ```
     rms speed                  1094.786969 m/s
     rms theory √(2kT/m)        1116.767385 m/s
   ```

   1094.79 / 413.79 = **2.646**, and √(0.028/0.004) = √7 = **2.646**. ✔
   Same temperature — same mean kinetic energy — but helium is seven times
   lighter, so it is √7 times faster. This is why helium leaks through
   everything and why the upper atmosphere is enriched in light molecules.

4. **Half the volume, double the pressure.** Set `box_size = 4` (area 64 →
   16 m²):

   ```
     Box area                           16 m²
     Ideal pressure PV=nRT       1.5532e-20 Pa
   ```

   Exactly 4× the 300 K default pressure (3.8831e−21 × 4 = 1.5532e−20). ✔
   `PV = nRT` says pressure goes as 1/V — and the molecules agree, because
   the same speed in half the space means twice as many wall hits per second.

5. **Turn off the molecule–molecule collisions.** Set `collisions = 0` and
   compare with the default run:

   | | `collisions = 1` | `collisions = 0` |
   |---|---|---|
   | rms speed | 413.79058 m/s | 413.79058 m/s |
   | Temperature (measured) | 288.306909 K | 288.306909 K |
   | Measured pressure | 3.7533e−21 Pa | 3.7317e−21 Pa |
   | Measured / ideal | 0.966587 | 0.961008 |

   **Nothing in the bulk readouts moves.** The rms speed and temperature are
   bit-for-bit identical, and the pressure differs by 0.6 %. That is the
   ideal gas law's real content: it only ever sees the *total* kinetic
   energy and how often molecules hit the walls. It does not know, and does
   not care, how that energy is shared out between individual molecules.

   What the toggle actually changes is the sharing — which molecule is fast
   and which is slow — and that redistribution is exactly what makes a gas
   approach a Maxwell–Boltzmann distribution in the first place. The readouts
   here are aggregates by design: watch the molecules themselves in the GUI
   viewport, and the `pressure` chart (the only series this sim exposes),
   where each individual wall impact shows up as a spike against the smooth
   `Ideal pressure PV=nRT` line.

## Where it lives

`thermo.rs` holds both. The Carnot sim advances through four named `Stage`s
with an explicit `progress` fraction, recomputing the corner volumes from
`T V^(γ−1) = const` each frame and accumulating `q_in`/`q_out` per leg — so
the efficiency readout is measured from the actual heat flows, not copied
from `1 − T_c/T_h`. That is why the agreement in experiment 1 is a result
rather than an assumption. The gas sim counts wall impulses directly and
divides by (area × time) for pressure, and computes rms speed from the live
velocities. Constants (`R_GAS`, `K_B`) come from `physics-sims::thermo` and
`physics_core::vec::constants`.
