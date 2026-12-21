# Track 1 result: flexure checks for the worked example beam

## Statement

For the beam in tracks/track-1/input.json, the checker in this repo
reproduces the published worked example it was tested against, on the
ten quantities listed under Evidence below. That match is the result.
What the checker then computes for design strength on this beam is
stated separately, as checker output, in the same section.

The beam: 14 in wide, 27 in deep, 4 No. 9 bars, concrete 4,000 psi, one
ply of carbon fabric on the soffit. Source of every input: Simpson
Strong-Tie, Composite Strengthening Systems (CSS), Flexural
Strengthening Design Example, 2020. See NOTICE.

## Evidence and labels

VERIFIED, by finite check: ten quantities the example prints. The
checker, run from the input file alone, matches each one inside the
tolerance in tracks/track-1/expected.json. verify.py in this folder
replays the match. The ten: design FRP strength, debonding strain, FRP
stress, existing design strength, strengthening limit demand, minimum
steel, cracked section factor k, kd, service steel stress, service FRP
stress. One of the ten needs its note: the FRP stress is the capped
stress, Ef times the debonding strain. The example prints it at a trial
depth. The cap makes it the same value at the converged depth, and the
match is a match of that capped stress.

Computed by that checker, and labelled as checker output, not as
printed values: the converged section and the strengthened strength.
The parts of the example read so far do not print them. The open
obligation to confirm them against the publisher copy stays open in
tracks/track-1-flexure-example.md, and this result does not depend on
closing it, because the match above stands on the printed values alone.

KNOWN: the method. ACI 440.2R-17, by ACI Committee 440. Nothing in this
result is a new method, and nothing here claims novelty.

## Numbers

From certificate.json in this folder. Reproduce with verify.py.

| Quantity | Value | Label |
|---|---|---|
| Design FRP strength ffu | 108.8 ksi | VERIFIED, printed |
| Debonding strain efd | 0.0049, limit 0.0069 | VERIFIED, printed |
| Neutral axis c | 7.49 in | checker output |
| Governing mode | FRP debonding controls | checker output |
| Capped FRP stress ffe | 69.9 ksi | VERIFIED, printed 70 at a trial depth |
| Existing design strength | 386.6 kip-ft | VERIFIED, printed 387 |
| Strengthening limit demand | 330.1 kip-ft | VERIFIED, printed 330 |
| Minimum steel As,min | 1.12 sq in | VERIFIED, printed |
| Strengthened nominal Mn | 535.3 kip-ft | checker output |
| Strengthened design phi Mn | 481.7 kip-ft | checker output |
| Design demand Mu | 457.8 kip-ft | from printed loads |
| Service steel stress | 46.1 ksi, limit 48 | VERIFIED, printed |
| Service FRP stress | 8.6 ksi, limit 59.8 | VERIFIED, printed |
| Service concrete stress | 3.38 ksi, limit 2.40, **fails** | checker output |

The design verdict for this beam is FAIL. It passes six checks and fails
one, each with its source:

| Check | Source | Outcome |
|---|---|---|
| Service concrete stress | ACI 440.2R-17, Section 10.2.8 | **FAIL**, 3.38 ksi against 2.40 |
| Design strength, phi Mn against Mu | ACI 440.2R-17, Chapter 10 | pass |
| Service steel stress | ACI 440.2R-17, Section 10.2.8 | pass |
| Service FRP stress | ACI 440.2R-17, Section 10.2.9 | pass |
| Minimum steel | ACI 318, as the example cites it | pass |
| Strengthening limit | ACI 440.2R-17, Eq. (9.2); ACI 562-16 Section 5.5.2 is the same with S = 0 | pass |
| Substrate strength, f'c at least 2,500 psi | ACI 440.2R-17, Section 1.2.1.4 | pass |

The combination the example computes for the strengthening limit is
1.1 dead + 0.75 live, which is Eq. (9.2). The example text cites
ACI 562-16, Section 5.5.2 for the check, and that citation is
consistent. ACI's provisional text of ACI 562-16 gives Eq. (5.5.2) as
phi Rn >= 1.1D + 0.75L + 0.2S; ACI's webinar slides give Section 5.5.2
as Eqs. (5.5.2a) 1.1D + 0.5L + 0.2S and (5.5.2b) 1.1D + 0.75L. The
example's computation carries no snow load, so in either form it is a
Section 5.5.2 combination. The 1.2D + 0.5L + 0.2S form is the extraordinary-event
combination, ACI 562-16 Section 5.5.3 (ACI 562-13 Eq. 5.5.1), a
different case. An earlier version of this file compared it with the
printed 330 and said the example mis-cites Section 5.5.2. That was
wrong; see #9. Section 5.5.2.1 raises the live load factor to
1.0 for sustained live load. The checker applies it when the input marks
the live load as sustained, and this example does not. Track 2 covers the fire case and the rest of
Section 9.2.

The debonding strain is a definition, not an eighth check: the formula
value, capped at 0.9 times the design rupture strain. The replay asserts
the cap is applied, and a unit test drives an input whose uncapped
strain runs far past the cap to prove the cap holds.

## How the numbers are derived

The checker follows the example's own steps. Design FRP values take the
environmental factor 0.85 off the reported strength and rupture strain.
The debonding strain uses the ACI 440.2R-17 formula and is capped at
0.9 times the design rupture strain. The section is solved by bisection
on the neutral axis: strain compatibility gives the FRP, steel, and
concrete strains at each trial depth, the strain-based stress block
gives the compression, and the depth settles where compression and
tension agree. Moment strength adds the steel part and the FRP part,
with the 0.85 factor on the FRP part, then the strength reduction
factor from the steel strain. Existing strength uses the plain Whitney
block with no FRP. Service stresses use the cracked section factor and
the example's closed form, which carries the initial soffit strain,
0.0013, on the FRP force.

Full formulas and limits are in the checker, src/flexure440.py, whose
hash is locked in the track file and in certificate.json.

## Scope

Rectangular section, tension steel only, one fabric system on the
soffit. No shear, no anchorage, no deflection, no fire design. One beam,
one published example. A match on one example shows the checker follows
the method on that example. It does not show the checker is right on
beams unlike this one, and it is not a design for any real structure.

This beam does not meet every limit. Section 10.2.8 also limits concrete
compressive stress under service loads. From the cracked section
(kd = 8.90 in, service steel stress 46.1 ksi) the checker gets 3.38 ksi,
above the ACI 440.2R-17 limit, 0.60 f'c = 2.40 ksi. The 2008 edition's
0.45 f'c, 1.80 ksi, is lower still. The parts of the example read so far
do not print this check. The certificate records the failure, and this
result does not claim serviceability.

The first certificate came from an earlier checker with known defects on
beams other than this one. They are fixed in the locked checker, and none
of them changed a printed match or a strength on this beam. See
docs/audit.md, issue #4 and issue #8.

## Reproduce

```
python3 results/track-1-flexure/verify.py
make verify
```

## Open obligations

- Confirm on the publisher copy whether the example checks service
  concrete stress (Section 10.2.8).
- Confirm the strengthened phi Mn and converged c against the publisher
  copy of the example, and record the pages.
- Confirm the exposure statement behind the factor 0.85.
- Add page citations for the printed values.
