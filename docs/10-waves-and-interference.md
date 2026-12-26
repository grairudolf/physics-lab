# 10. Waves & interference

**Key:** `interference` · **Group:** Waves
**Source:** `crates/physics-sims/src/waves.rs`

## The model

Two point sources in phase, a screen some distance away, and the pattern they
paint. Nothing is simulated particle-by-particle: the intensity at every
point on the screen comes from adding the two wave amplitudes as **complex
numbers** (or, here, as amplitudes with a phase difference) and squaring:

```
E = E₁ + E₂ e^{iφ},   φ = 2π Δr/λ
I = |E|² = I₀ (1 + cos φ)          for two equal sources
```

The path difference `Δr = d sin θ` is the only thing that changes from point
to point, so the whole pattern is a function of one number measured in
wavelengths.

`coherence` is the realism knob: at 1 the sources maintain a fixed phase
relationship (sharp fringes); at 0 the phase wanders and the pattern washes
out to a uniform glow — which is what happens if you use a bulb instead of a
laser or a filtered star.

## The equations

```
Δr      = d sin θ                       path difference
I       = I₀ (1 + cos(2πΔr/λ))         two-source intensity
bright  : Δr = mλ        m = 0, ±1, ±2 …
dark    : Δr = (m + ½)λ
fringe spacing on the screen = λL/d     small-angle spacing
max order visible = ⌊d/λ⌋              beyond this, sin θ > 1
```

## The knobs

| slider | range | default | what it does |
|---|---|---|---|
| `wavelength` λ | 0.05 … 2 m | 0.5 | smaller λ packs the fringes closer |
| `separation` d | 0.2 … 8 m | 2 | wider spacing spreads the pattern out (∝ 1/d) |
| `screen_distance` L | 2 … 40 m | 12 | the pattern grows linearly with L |
| `coherence` | 0 … 1 | 1 | 1 = sharp fringes, 0 = washed out |
| `frequency` | 0.2 … 10 Hz | 2 | animates the travelling wavefronts |

Defaults: λ = 0.5 m, d = 2 m, L = 12 m.

## Experiments

**1 — the fringe spacing is λL/d, and it is right there.**
Run the defaults:

```
  Wavelength λ                         0.5 m
  Separation d                           2 m
  Screen distance L                     12 m
  Fringe spacing                         3 m
  λ/d                                  0.25
  Intensity at centre          2 × single source
  Intensity at first dark        0.000602
  Contrast (max−min)            1.999398
  Max order visible                   4 count
  Bright angle, m=1            14.477512 °
```

Check it by hand: `λL/d = 0.5 × 12 / 2 = 3 m`. ✔

Now the intensity scale. The sim plots `I = 1 + cos(2πΔr/λ)`, normalised so
that **one source on its own reads 1.0**, giving a range of 0 … 2. So the
centre reading `2 × single source` means full constructive interference, and
`Intensity at first dark` = 0.000602 means the two waves have almost
perfectly cancelled. (`Contrast (max−min)` is simply 2 − 0.000602 =
**1.999398**, the full possible swing; the tiny residue is the screen being
sampled at 241 points rather than landing exactly on the dark fringe.)

Physically, amplitudes add at the centre: two equal amplitudes E give
(2E)² = 4E², four times one source. The 2.0 ceiling is this sim's
normalisation of that 4cos²(Δφ/2) down by half, so a lone source sits at 1.0
— what matters is the *ratio*, and the ratio is right.

**2 — halve the separation, double the spacing.**
Set `separation = 1`:

```
  Fringe spacing                         6 m
  Max order visible                   2 count
  Bright angle, m=1                   30 °
```

Spacing doubled (3 → 6 m) and the number of visible fringes halved (4 → 2),
because `max order = ⌊d/λ⌋ = ⌊1/0.5⌋ = 2`. The first bright fringe moved
from 14.478° to exactly 30° (sin θ = λ/d = 0.5). Both are the same law:
the pattern scales as λ/d.

**3 — the screen distance is a straight multiplier.**
Set `screen_distance = 24`: spacing goes 3 → 6 m, angles unchanged. Nothing
about the *pattern* moved — you just unrolled it over twice the distance.
This is the "move the slit further away" trick in every lab.

**4 — wavelength is the other half of the ratio.**
Set `wavelength = 1` (double): spacing 3 → 6 m, `Max order visible` 4 → 2,
first bright angle 14.478° → 30°. Identical to experiment 2 — because only
the ratio λ/d appears in `sin θ = mλ/d`. Then push λ to 2 with d = 2:

```
  Fringe spacing                        12 m
  λ/d                                    1
  Max order visible                   1 count
  Bright angle, m=1                   90 °
```

The first-order fringe has been pushed out to exactly 90° — the edge of the
screen — so all you can see is the central band. λ/d ≥ 1 means no orders at
all fit in the visible range.

**5 — destroy the coherence and the fringes vanish.**
Set `coherence = 0`:

```
  Intensity at centre            1 × single source
  Intensity at first dark                  1
  Contrast (max−min)                      0
  Coherence                               0
```

Every point on the screen now reads exactly 1.0: two sources, no fringes,
zero contrast. Nothing was absorbed — the energy is still there, just spread
evenly. The implementation makes the mechanism obvious:

```rust
1.0 + coherence * (raw − 1.0)      // coherence slides between 1 and the mean
```

Coherence does not remove light, it scales the *modulation depth* around the
mean. Set it to 0.5 and `Contrast` lands near 1.0, half the full swing —
partial coherence gives partial fringes, which is why starlight (thermal,
short coherence length) needs a narrow slit but a laser does not.

**6 — watch the wavefronts.**
Leave `frequency` at 2 Hz and watch the viewport: circular wavefronts leave
each source, and the fringes are the loci where crests meet crests. Bright
bands are where the two arrival times differ by a whole number of periods;
dark bands are where a crest meets a trough. Turn `coherence` down and watch
the fixed geometric pattern dissolve while the waves keep travelling.

## Where it lives

`waves.rs` builds the intensity scan once per parameter change and caches it
(`self.scan`), then samples it for the readouts and the drawing. The public
helpers `bright_fringe_angle(order, λ, d)` and `fringe_positions(orders, λ,
d, L)` clamp impossible orders to 90° rather than producing `NaN` — an order
too high to exist is *impossible*, not undefined — and both are covered by
unit tests in the module. The `min_intensity` used by `Contrast` folds over
the whole scan, so it is a real measurement of the pattern, not a formula.
