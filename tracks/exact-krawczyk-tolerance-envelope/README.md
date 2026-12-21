# What a corner check misses in CFRP flexure

**VERIFIED.** All four corners of a thickness and modulus box clear
406.86 kip-ft. The weakest corner gives 406.861749 kip-ft. At the
midpoint the same calculation gives **406.858669 kip-ft**. Steel strain
exceeds 0.005 in all five cases, so a change in the strength reduction
factor cannot explain this miss.

This companion reworks [Track 1](../track-1-flexure-example.md) in
rational intervals. It leaves the locked checker, example and recorded
result intact. The numbers below describe that model and synthetic
variations on it. They cannot establish the safety of a beam.

## Reproduce the comparisons

From the repository root, with Python 3.11 or later and a Linux C11
compiler with the address and undefined behaviour sanitizers, run

```sh
sh tracks/exact-krawczyk-tolerance-envelope/check.sh
make verify
```

The first command compares the two C outputs byte for byte, runs the tests
and regenerates [expected.txt](expected.txt) under `-I -B`, `-I -O -B`
and `-I -B -W error`. The report rounds both endpoints outwards. Only
the test harness runs the original checker in a separate process.
The repository workflow runs the second command. It does not run this
directory's checks.

## What agrees with the example

**KNOWN.** [Track 1 inputs](../track-1/input.json) and [printed
values](../track-1/expected.json) come from the Simpson Strong-Tie CSS
example (2020) as recorded here. The method follows the repository's
reading of [ACI 440.2R-17](https://www.concrete.org/store/productdetail.aspx?ItemID=440217),
Chapter 10 and Eq. (9.2), and ACI 318-14 for the existing section.
See the [source notices](../../NOTICE) and [audit](../../docs/audit.md).
The 2017 guide has since been superseded.

**VERIFIED.** All ten intervals fit inside the printed tolerances, including
the wider allowance for the cracked section factor. The trial strains
at 6 in also agree. For the example and the two test variants (thin fabric
and heavy steel), the tests compare the common numeric outputs to the
locked script within $10^{-11}$ in their respective units and check
the regimes. These are comparisons against software. Publisher
confirmation of the converged depth and moments remains open.

| Quantity | Track 1 calculation, rounded |
| --- | ---: |
| Neutral axis | 7.492687123 in |
| Steel strain, also the extreme tension strain | 0.005267788465 |
| FRP strain at debonding | 0.004925143882 |
| Nominal moment | 535.265206 kip-ft |
| Design moment at φ = 0.90 | 481.738686 kip-ft |
| Factored demand | 457.812500 kip-ft |
| Existing design moment / strengthening limit demand | 386.621849 / 330.078125 kip-ft |
| Steel / FRP service stress | 46.131044 / 8.615777 ksi |

**VERIFIED.** The service concrete stress from cracked-section curvature
is **3.379428 ksi**, above the 2.40 ksi threshold in the track notes.
The original five checks pass. This additional screen fails.

## Why the enclosure works

**PROVEN for the stated equations.** Fix any real parameter vector in
a cell. Write $u=0.003$, $y=\varepsilon_{fd}+\varepsilon_{bi}$,
$p=1.7 f'_c/E_c$ and $r=\varepsilon_c/p$. For $0<c<d<d_f$
the curvature is the smaller of $u/c$ and $y/(d_f-c)$.
Multiplying out the two concrete block factors gives
$C=b f'_c c r(1-r/3)$. Write $F=C-T_s-T_f$.
Steel strain decreases on both branches because $d<d_f$. Capping its
stress at yield preserves this ordering. FRP strain is constant then
decreasing. On the crushing branch $C$ is linear with positive slope.
On the other branch

$$
\frac{C'}{b f'_c r}=1-r/3+(1-2r/3)(1+\varepsilon_c/y).
$$

For $R=u/\inf p$, a lower bound is
$1-R/3+\min(0,1-2R/3)(1+u/\inf y)$.
[section.py](section.py) requires this bound to be positive, which also
gives $R<3$. Continuity at the joins now makes $F$ strictly
increasing throughout the section. Hence there can be at most one root.

For existence, rational bisection proposes a depth interval $X$.
For its midpoint $m$, a positive scalar inverse estimate $Y$ and a
slope enclosure $J$, the [Krawczyk operator](NOTICE) gives

$$
 K=m-YF(m)+(1-YJ)(X-m).
$$

The derivative hull contains every secant slope, since a secant across
a join is a weighted average of the one-sided secants. Consequently
$c-YF(c)$ maps $X$ into $K$ and has Lipschitz constant at most
$q=\sup |1-YJ|$. Strict inclusion in $X$ and $q<1$ give a fixed
point, hence a root in $K$. This argument holds for every parameter
vector because the residual and slopes enclose the whole cell.
[Interval operations](intervals.py) use fractions. For a non-square
radicand $z$, integer square root gives
$n^2\le 2^{240}z<(n+1)^2$, so division of the bounding integers
by $2^{120}$ brackets the root.

[envelope.py](envelope.py) accepts a cell only with classified branches
and nonnegative lower margins. Otherwise it tests the rational centre
for a strictly negative upper margin and bisects a longest remaining
relative side if needed. The closed children cover their parent.
Induction on the splits gives the least leaf lower bound as a lower
bound everywhere. Budget exhaustion or an unresolved point raises
`Unresolved`. A failed inclusion alone says nothing about safety.

## Two boundaries and two misses

**VERIFIED.** [cases.py](cases.py) gives all input changes in inches,
ksi, kips and kip-ft. [replay.py](replay.py) checks the following.

* At 12 in strip width, $c=8$ in gives 504 kips on each side,
  $\varepsilon_c=0.003$ and $\varepsilon_{fe}=\varepsilon_{fd}=0.006$.
  At 11.99 and 12.01 in the roots lie on the debonding and crushing
  branches respectively.
* At steel yield, $c=15$ in balances 945 kips. The left and right
  slopes are 87 and 219.5 kip/in. The midpoint inverse on
  $[14.8,15.1]$ gives $|1-Y\,219.5|>1.5$. That attempted contraction
  fails even with the true right derivative. Splitting the steel law
  and extending each smooth expression over the same interval gives
  strict inclusion and $q<1/50$ twice. Both roots equal 15 exactly,
  the common endpoint of the physical pieces. This obstruction depends
  on the chosen inverse.
* For $t_f\in[0.065,0.077]$ in and $E_f\in[14000,14400]$ ksi,
  increasing fabric stiffness also lowers the uncapped debonding strain.
  The neutral axis and lever arms move. The four passing vertices fail
  to bound the capacity at $(0.071,14200)$.
* A separate precision test places the soffit strain between
  $0.0014375-9\cdot10^{-20}$ and $0.0014375+3\cdot10^{-20}$.
  The locked binary64 solve reports φ = 0.90 and a pass at both ends
  and the centre. Exact midpoint steel strain is below 0.005 and
  capacity is below 572.697 kip-ft by about $1.53\cdot10^{-15}$.
  This deliberately tiny perturbation tests arithmetic classification.
  It has no field precision interpretation.

## Which retrofits survive the box

**VERIFIED.** The synthetic catalogue changes concrete strength and
modulus to 6 and 4400 ksi. Dead and live line loads of 1.222 and
2.746 kip/ft give 310 kip-ft at service and retain the original factored
demand. The installation strain stays an independent input. The grid
crosses one to three plies, integer widths 4 through 14 in, and two
systems $(t_f,E_f,f^*_{fu})$ of (0.08, 14200, 128) and
(0.06, 17000, 153). The last index switches a hypothetical multiplier
of 1 or 1.10 on the raw debonding limit before the cap. All 15 winning
rows use the multiplier 1.10. This is a sensitivity study with no
anchor mass or anchorage qualification.

| Independently varying input | Symmetric half-width |
| --- | ---: |
| Concrete strength | 0.02 ksi |
| Steel yield stress | 0.2 ksi |
| Fabric modulus | 40 ksi |
| Ply thickness | 0.0002 in |
| Installation strain | 0.000008 |
| Steel depth | 0.08 in |
| Steel area | 0.016 in² |

[sweep.c](sweep.c) uses binary64 for the fast screen and integers for
area and gain ordering. The independent Python replay checks each of
132 rows, including rejections. It proves each true nominal gain lies
in its proposed bin of width one millionth of a kip-ft and rejects
ambiguous orderings. Of 57 nominal passes, 54 pass throughout their
boxes. Every accepted box stays tension controlled under the debonding
limit. Three interior design failures leave the same 15 nondominated
designs as the nominal screen.

**PROVEN for disjoint gains.** A nominal failure excludes the whole
design from a requirement to pass everywhere because the centre belongs
to the box. Among the remaining certified designs, scan in decreasing
nominal gain. An earlier design dominates the current one exactly when
its area is no larger. A later one has strictly lower gain. Retaining
each new minimum area therefore gives the exact frontier on this grid.

**VERIFIED.** At common density, fibre fraction and length, nominal area
orders carbon mass. The least area is 0.360 in² with a certified design
margin of at least 0.124711 kip-ft. The least area per nominal kip-ft
gained is about 0.00579762 in² at 0.660 in². The report lists continuous
lower bounds on capacity and gain separately. The ranking uses nominal
gain subject to feasibility everywhere. The C benchmark repeats the
fixed sweep and dominance comparisons 2,000 times, excluding printing
and rational certification.

The calculation here builds on the Track 1 work credited in
[CONTRIBUTORS.md](../../CONTRIBUTORS.md). The [local notice](NOTICE)
credits the interval method. The synthetic cases and comparison code
are confined to this directory.

## Engineering limits

**KNOWN from the [audit](../../docs/audit.md) and [track notes](../track-1-flexure-example.md).**
This companion was written against the first Track 1 checker. It keeps
that checker's parabolic block even for crushing, a yielding Whitney
calculation for the existing beam, and the single 1.2D + 1.6L
combination. The current checker uses the Whitney block in crushing, a
strain-compatible existing section, and 1.4D as well. In crushing, this
model therefore gives a higher strength than the checker, and the tests
assert that. Every strength quoted here is in the debonding mode, where
the two agree. This companion screens for existing yield. The FRP limit
cannot exceed 0.9 times the design rupture strain, so an independent
rupture branch is unreachable. The service screens use 0.80 fy,
0.55 ffu at full service and the track's 0.60 f'c assumption
(Sections 10.2.8–10.2.9). They do not settle the open checker issues.

**VERIFIED only as a conditional reserve.** With no FRP contribution,
compare a supplied fraction of the existing nominal moment with the
larger of D + L and 1.2D + 0.5L, in moment units with no snow.
Track 1 would require about 79.11% retention. The synthetic assumption
of 80% passes and 79% fails. The locked input contains no temperature
history or hot material properties. No fire rating follows from this
calculation. See [ACI's fire resistance note](https://www.concrete.org/store/productdetail.aspx?ItemID=4401021).

No check here resolves bond preparation, pull-off strength, development,
shear, sustained loading, deflection or fire endurance. A design needs
the full applicable provisions and the engineer of record.
