# 13. Radioactivity — half-life and decay chains

**Key:** `decay` · **Group:** Nuclear
**Source:** `crates/physics-sims/src/nuclear.rs`

## The model

A sample of parent nuclei that decays into a daughter, which decays in turn.
No source term, no external radiation, no chemical environment: just two
populations and two decay constants.

The key thing the model encodes — and the thing students reliably get wrong
— is that decay is **memoryless**. Each nucleus has a fixed probability per
unit time of decaying, independent of how long it has existed. Nothing ages.
Nothing is "about to decay". The exponential is not an approximation chosen
because it fits; it is the only curve that a memoryless process can produce.

## The equations

```
N(t)      = N₀ e^{−λt}                    parent population
λ         = ln2 / T½                       decay constant
A = λN                                     activity, becquerels
N/N₀ = ½ after exactly one half-life       the defining property

daughter: dN_d/dt = λ_p N_p − λ_d N_d      Bateman equation
```

The daughter equation is the interesting one: it has a **source** (parents
decaying into it) and a **sink** (itself decaying away). Those two compete,
and the daughter population rises, peaks, then falls — or settles into a
plateau if it decays much faster than it is fed.

## The knobs

| slider | range | default | what it does |
|---|---|---|---|
| `half_life` T½ | 0.1 … 60 s | 5 | time for half the sample to go |
| `initial` N₀ | 100 … 1e6 | 10000 | activity scales linearly with how much you have |
| `daughter_half_life` | 0.1 … 60 s | 2 | the daughter's own decay |
| `speed` | 0.5 … 30 × | 4 | simulated seconds per real second |

Defaults: T½ = 5 s → **λ = ln2/5 = 0.138629 s⁻¹**, N₀ = 10000.

## Experiments

**1 — one half-life is exactly half, and the sim proves it.**
Run 25 s with the defaults — exactly 5 half-lives:

```
  Elapsed half-lives                     5 T½
  Parent nuclei                      312.5 count
  Parent (theory N₀e^{−λt})          312.5 count
  Relative error                3.4561e-12 %
  Fraction remaining               0.03125
  Decays counted                     9692 count
  Activity A = λN                43.321699 Bq
  N/N₀ after 1 T½ (theory)             0.5 always exactly ½
```

10000 → 5000 → 2500 → 1250 → 625 → **312.5**, which is 10000 × ½⁵ = 312.5
exactly. ✔ The simulation's exponential and the closed-form `N₀e^{−λt}`
agree to 3.5e−12 % — they are different code paths computing the same
physics, and `Relative error` exists so you can watch them not drift.

Note `Decays counted` = 9692, and 10000 − 312.5 = 9687.5. The counter
reports *integer* decays (you cannot decay a third of a nucleus) while the
population is kept continuous — that small discrepancy is the model being
honest about which quantities are discrete.

**2 — activity follows the sample, not the clock.**
Run 40 s (8 half-lives):

```
  Parent nuclei                   39.0625 count
  Activity A = λN                5.415212 Bq
  Fraction remaining                 0.003906
```

At t = 0 the activity was λN₀ = 0.138629 × 10000 = **1386.09 Bq** (the
first-step readout shows 1383.1 Bq, one step in). After 8 half-lives it is
5.42 Bq — a factor of 256 smaller, exactly matching the population. The
activity is *not* a fixed property of the sample; it is λ times whatever is
left. This is why a "half-life" is not a countdown timer: the sample never
runs out, it just gets quieter.

**3 — double the sample, double the activity, same curve shape.**
Set `initial = 100000` and run 20 s (4 half-lives):

```
  Parent nuclei                       6250 count
  Activity A = λN                866.433976 Bq
  Decays counted                     93748 count
  Fraction remaining                 0.0625
```

100000 × ½⁴ = 6250. ✔ Activity is 866.43 Bq = λ × 6250. Every *fraction*
is identical to experiment 1 at the same elapsed time; every *absolute*
number is 10× bigger. A gram of a short-lived isotope is a serious hazard
and a gram of a long-lived one is not — same mass, different λ, and the
slider is `half_life`.

**4 — shorten the half-life and the sample burns out faster.**
Set `half_life = 1` and run 5 s: after 5 half-lives the fraction is again
0.03125, but it took 5 s instead of 25 s. `Activity A = λN` starts at
6931 Bq instead of 1386 Bq. Short half-life means *more active per nucleus*
— which is exactly the trade: a short-lived isotope is intensely radioactive
but soon gone, a long-lived one is mild but persists for millennia.

**5 — the daughter builds up, then decays in step.**
Set `daughter_half_life = 0.5` (much shorter than the parent's 5 s) and run
30 s — 6 parent half-lives:

```
  Elapsed half-lives                     6 T½
  Parent nuclei                      156.25 count
  Daughter nuclei                  17.361188 count
```

The daughter has reached **transient equilibrium**: it is being produced at
λ_p N_p = 0.138629 × 156.25 = 21.66 nuclei/s and destroying itself at
λ_d N_d = 1.386294 × 17.361 = 24.07 nuclei/s — close enough that the
population is stable relative to the parent. The analytic Bateman ratio is

```
N_d / N_p = λ_p / (λ_d − λ_p) = 0.138629 / (1.386294 − 0.138629) = 0.1111
```

and 17.361188 / 156.25 = **0.11111**. ✔ This is why some daughter
isotopes in a decay chain are present in fixed proportion to their parent —
and why ingrowth means a sample can become *more* radioactive shortly after
it is produced before settling down.

**6 — the daughter decays away entirely.**
Set `daughter_half_life = 20` (much *slower* than the parent) and run 60 s —
12 parent half-lives:

```
  Elapsed half-lives                    12 T½
  Parent nuclei                   2.441406 count
  Daughter nuclei              1663.411643 count
```

The parent has all but gone (10000 × ½¹² = 2.44), but the daughter is still
sitting at **1663 nuclei** — it was produced faster than it can destroy
itself, so it has been piling up the whole time. Swap the slider back to
0.5 and the same run gives `Daughter nuclei = 0.27`: a fast daughter is
consumed as fast as it arrives and never accumulates.

So the two regimes are:

| `daughter_half_life` vs parent | behaviour | at 60 s |
|---|---|---|
| 0.5 s (much faster) | transient equilibrium, tracks the parent | 0.27 nuclei |
| 20 s (much slower) | steady accumulation, outlives the parent | 1663 nuclei |

Both are visible in the `Daughter nuclei` readout, and both are real: the
first is how a short-lived tracer sits in equilibrium with its source, the
second is how a long-lived daughter poisons a sample long after the parent
has gone.

**7 — temperature cannot touch it.**
There is no temperature slider, and that is deliberate. Nothing in this sim
depends on anything except λ and N. Heating, cooling, pressure, chemistry —
none of them appear in `N = N₀e^{−λt}`, which is why radiocarbon dating works
in a furnace or a freezer alike. Half-life is a property of the nucleus.

## Where it lives

`nuclear.rs` holds the `Decay` sim. The parent population is updated with an
**exact exponential per step** (`N ← N e^{−λ dt}`) rather than by Euler
integration, which is why landing exactly on a whole number of half-lives
gives machine-precision agreement with the closed form instead of the drift
a finite-difference scheme would show — the `Relative error` readout is a
deliberate demonstration of that. The daughter uses the same treatment with
the Bateman source term, and `theoretical_parent(t)` is public so the
integration tests can assert against it directly. `lambda()` and
`lambda_daughter()` are `ln2 / T½`, exposed as readouts so the student can
verify `A = λN` themselves.
