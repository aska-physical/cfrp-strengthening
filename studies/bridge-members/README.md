# Carbon on bridge members: what holds, what does not, and what is not known

**We tested nothing. Every measured number here comes from someone else's published test.** The calculations are ours. This is not a design and not a design rule.

## The answer

1. **Truck-hit prestressed girders.** Bonded carbon can bring back the bending strength lost with a few cut strands. How many depends on the girder, the sheet and how the sheet is held. In our example girder the soft wet-layup sheet makes up for one of 16 strands within three layers. Its strength then climbs slowly, because each added layer lets go at a lower strain. Once ACI's strength factors are applied, a second layer that can let go makes the design strength go **down**, because the girder fails before its strands have stretched much. Held down until it breaks, three layers would pass with four strands cut. The simple formula gets total strength about right and the part added by the carbon only within a wide band.
2. **Cracked steel.** Carbon plates that were clamped and tensioned, with no glue at the crack, stopped a fatigue crack in one published plate test. The force needed on a real flange is large, but it has a ceiling that does not depend on crack length.
3. **Carbon glued to steel.** Cold makes the glue brittle, and cold plus load that puts the plated face in compression is the bad pairing. A stiffer plate cuts live stress more and stresses its own end more. Bare carbon must not touch steel.

**Before any of this:** if the damaged member cannot carry its loads with the carbon gone, do not rely on carbon alone.

Short of time? Read this section, the *Bare margin* note in section 1 and the *Direction* note in section 3. The rest is the evidence.

Labels are defined in [CONTRIBUTING.md](../../CONTRIBUTING.md). Algebra written out from stated assumptions is called a derivation, not a proof.

## 1. Prestressed girders with cut strands

The model cuts the section into thin strips and balances forces. No constant was fitted, but the tests were already published, so this is a check against known results and not a forecast. It gives two answers per girder:

- **Full section:** the carbon stays on until the concrete crushes or the carbon breaks.
- **Debonding limit:** the carbon lets go at the ACI 440.2R debonding strain.

Predicted over measured. Above 1.00 the prediction is on the unsafe side.

| Test | Measured | Full section | Debonding limit |
|---|---|---|---|
| **With carbon** | | | |
| AASHTO2 | 597 kN (134.1 kip) | 1.02 | 0.94 |
| AASHTO3 | 646 kN (145.3 kip) | 1.05 | 0.93 |
| PS-3 | 401 kN (90.1 kip) | 0.90 | 0.86 |
| PS-4 | 377 kN (84.8 kip) | 0.96 | 0.92 |
| PS-5 | 351 kN (78.9 kip) | 1.03 | 0.98 |
| PS-6 | 449 kN (100.9 kip) | 0.95 | 0.85 |
| PS-7 | 464 kN (104.4 kip) | 0.92 | 0.82 |
| PS-8 | 441 kN (99.2 kip) | 0.97 | 0.87 |
| PS-9 | 344 kN (77.3 kip) | 1.05 | 1.01 |
| PS-10 | 390 kN (87.7 kip) | 0.93 | 0.89 |
| CAIT-3 | 4800 kN m (3540 kip-ft) | 1.02 | 0.99 |
| G07 | 867 kN (194.9 kip) | 1.23 | 1.04 |
| G08 | 819 kN (184.1 kip) | 1.37 | 1.05 |
| **No carbon** | | | |
| PS-1 | 337 kN (75.9 kip) | 0.89 | 0.89 |
| PS-2 | 275 kN (61.9 kip) | 0.89 | 0.89 |
| G02 | 704 kN (158.3 kip) | 0.89 | 0.89 |
| G03 | 525 kN (118.0 kip) | 0.89 | 0.89 |
| G04 | 325 kN (73.0 kip) | 0.94 | 0.94 |
| G14 | 845 kN (190.0 kip) | 0.95 | 0.95 |
| CAIT-1 | 4370 kN m (3223 kip-ft) | 1.02 | 1.02 |

AASHTO: NC State. PS: half-scale, ElSafty and others. CAIT: Virginia Tech. G: Missouri. CAIT-1 did not fail (the load frame ran out), so it is left out of the averages. CAIT-3 was stopped as crushing began.

- 13 with carbon, debonding limit: mean 0.93, standard deviation 0.07, range 0.82 to 1.05.
- 13 with carbon, full section: mean 1.03, standard deviation 0.13, range 0.90 to 1.37.
- 6 without carbon: mean 0.91, standard deviation 0.03, range 0.89 to 0.95.

**A harder check: the part the carbon added.** The strands carry most of the load, and the model is 5 to 11 percent low on bare girders, which hides error in the carbon. For the ten girders with a bare twin (two by interpolation), predicted over measured gain is:

- debonding limit: mean 0.98, standard deviation 0.25, range 0.73 to 1.48;
- full section: mean 1.27, standard deviation 0.32, range 0.93 to 1.71.

**VERIFIED** only as "matches these published results with these ratios". It is not validated for other girders, and the debonding limit is not always safe.

**What the tests say that the model does not.**

- **Wraps broke.** On G07 and G08 the U-wraps tore and the carbon let go. The full-section answer missed by 23 and 37 percent.
- **Closer wraps did not give more strength** in the ElSafty series. Strength in kN (kip), one girder per box:

| Soffit layers | Wraps 914 mm (36 in) apart | 508 mm (20 in) | 305 mm (12 in) |
|---|---|---|---|
| 2 | 401 (90.1) | 377 (84.8) | 351 (78.9) |
| 3 | 449 (100.9) | 464 (104.4) | 441 (99.2) |

  Fully wrapped girders gave 344 kN (77.3 kip) with butted wraps and 390 kN (87.7 kip) with lapped wraps. One girder each, so this may be scatter. It is no reason to leave wraps out.
- **Right load, wrong strain.** Carbon strain at failure, calculated against measured: 0.0068 against 0.0046 (AASHTO2) and 0.0071 against 0.0058 (AASHTO3).
- **Fatigue.** Three repaired ElSafty girders lasted 296,000 to 635,000 cycles of a deliberate overload; 2 million were planned. A repaired NC State girder with one cut strand reached 2 million at service load.
- **Tests we could not model.** In Florida tests (2005) four repaired girders reached 91, 92, 95 and 107 percent of the undamaged strength. The first peeled at its end. Only the summary opened.

**A choice that moves the result.** NC State prints a layer thickness that would make the sheet about twice as stiff as its fiber allows (our estimate). We used the maker's values. With the printed ones the full-section ratios are 1.14 and 1.17. Tests left out, and why, are in data.json.

### How much carbon for how many strands

One made-up example: AASHTO Type II girder, 15.24 m (50 ft) span, 1.83 m (6 ft) spacing, 190 mm (7.5 in) deck, girder concrete 34 MPa (5 ksi), 16 strands of 1/2 in 270 ksi, wet layup 406 mm (16 in) wide, 1.0 mm (0.04 in) per layer. Strands are cut from the bottom row.

- *Bare margin* = 0.9 times strength with no carbon, over 1.1 dead + 0.75 live (Florida: one girder repaired in a span with at least four similar ones) or 1.1 dead + 1.0 live (Florida: several girders repaired). The 0.9 is our choice. **Below 1.00, do not use carbon alone.**
- *Design load* = 1.25 times dead plus 1.75 times live, against the design strength: phi times (strand part + 0.85 times carbon part). Phi follows ACI 440.2R-17 for bonded strands: 0.65 up to a strand strain of 0.010, 0.90 from 0.013. The carbon's rupture strain is cut by ACI's outdoor factor, 0.85. Florida and AASHTO have their own rules, not worked here. An earlier version of this table used a flat 0.9 and neither 0.85, which was too kind to every repaired row.
- *Bend left* = curvature at failure as a share of the undamaged girder.

| Strands cut | Bare strength, kN m (kip-ft) | Bare margin, one girder | Bare margin, several | Layers for design load, debonding limit | Layers for design load, perfect hold-down | Layers for full strength, debonding limit | Carbon strain | Bend left | Layers for full strength, perfect hold-down | Bend left |
|---|---|---|---|---|---|---|---|---|---|---|
| 0 (0%) | 2524 (1861) | 1.91 | 1.62 | 0 | 0 | 0 | n/a | 100% | 0 | 100% |
| 1 (6%) | 2342 (1727) | 1.77 | 1.51 | 0 | 0 | 1 | 0.0077 | 26% | 1 | 33% |
| 2 (12%) | 2159 (1592) | 1.63 | 1.39 | none up to 12 | 1 | 4 | 0.0039 | 13% | 2 | 33% |
| 3 (19%) | 1975 (1457) | 1.49 | 1.27 | none up to 12 | 2 | 11 | 0.0023 | 8% | 2 | 33% |
| 4 (25%) | 1791 (1321) | 1.36 | 1.15 | none up to 12 | 3 | none up to 12 | n/a | n/a | 2 | 33% |
| 5 (31%) | 1606 (1185) | 1.22 | 1.03 | none up to 12 | 3 | none up to 12 | n/a | n/a | 3 | 34% |
| 6 (38%) | 1420 (1048) | 1.07 | 0.91 | none up to 12 | 4 | none up to 12 | n/a | n/a | 3 | 34% |
| 7 (44%) | 1234 (910) | 0.93 | 0.79 | none up to 12 | 4 | none up to 12 | n/a | n/a | 4 | 34% |
| 8 (50%) | 1048 (773) | 0.79 | 0.67 | none up to 12 | 5 | none up to 12 | n/a | n/a | 4 | 34% |

- **Three layers is Florida's cap for wet layup, except at anchorages (KNOWN).** Within it, this example regains full strength for one cut strand. With ACI's factors, no number of layers brings back the design load once two strands are cut. One layer over two cut strands comes within about 2 percent.
- With four strands cut, the first layer adds 230 kN m (170 kip-ft). The next eleven together add 405 kN m (299 kip-ft).
- **A second layer can hurt.** Design strength with four strands cut, in kN m (kip-ft), for 0, 1, 2 and 3 layers: 1612 (1189), 1751 (1292), 1457 (1075), 1350 (996) if the carbon lets go at the ACI strain, and 1612 (1189), 1809 (1334), 2075 (1531), 2341 (1726) if it works to rupture. The design load is 2107 (1554). Real strength does not fall with the second layer; the warning before failure does, and the code charges for that. The stiffer Missouri sheet with stronger concrete shows the same drop.
- "Perfect hold-down" is an upper bound. Some wrapped test girders did break their carbon or crush the concrete first (ElSafty and others report both, and AASHTO3 crushed with no sign of the carbon letting go). Others with similar wraps let go. No test we found shows how to get it every time.
- **It depends on the inputs.** Give the same girder the Missouri sheet (2.2 times stiffer per layer) and 78 MPa (11.3 ksi) concrete, and three layers over four cut strands go from 86 to 112 percent of undamaged strength.
- Strengths are nominal except in the design-load columns. Florida, like ACI, asks for a 0.85 factor on carbon strength for weather and for wraps no farther apart than the member depth.

**Give before failure (KNOWN).** Tests disagree. Deflection at peak load against the undamaged girder was 23 to 39 percent for eight ElSafty girders and 89 and 77 percent for G07 and G08. Plan for less warning.

**Published limits (KNOWN).** NCHRP 20-07/307, second-hand: bonded carbon can make up for about 3.4 half-inch strands in a Type II girder. MoDOT 2025: three layers restored a 33 percent strand loss with 16 percent to spare; above 33 percent do not use carbon alone.

## 2. Stopping a crack in steel without glue

K = stress x sqrt(pi a) x sqrt(sec(pi a / w)), counting only the part of the cycle still in tension after the clamped carbon squeezes the plate. Units: N/mm^1.5.

Empa test: one 150 x 10 mm plate, half crack about 8.6 mm, 110.8 kN (24.9 kip) of prestress, lowest over highest stress 0.2, load raised in steps.

| Stress range, MPa | K range, no carbon | K range, with carbon | Same, with CNR closure rule | In the test |
|---|---|---|---|---|
| 75 | 393 | 104 | 70 | stopped |
| 91 | 477 | 209 | 139 | stopped |
| 105 | 550 | 301 | 200 | grew |

**VERIFIED** only as "reproduces the authors' own calculation". They used this method on this plate and put the threshold between 200 and 285. One plate loaded in rising steps cannot prove the formula. It does show that the squeeze matters: with no carbon every row is far above any threshold.

**Thresholds (KNOWN).** CNR-DT 202 gives 90 to 190, and 100 for design, for a range already reduced by its closure rule. Our count is larger, so comparing it with 100 is cautious. It would have flagged both stopped runs as growing.

**Not for glued patches.** Wang and others (2024) glued memory-alloy strips, most with carbon, over cracks. With their closure factor of 0.9, our formula gives 432 for the bare plate (theirs 453). For seven patched runs ours gives 423 to 508, all "grows", yet one stopped. Glue holds the crack faces together locally, and the formula does not see that.

### The ceiling (derivation)

Assume the crack closes fully under compression, the squeeze is uniform, the net section does not yield and no prestress is lost. Let F = sqrt(pi a sec(pi a / w)), S the highest stress, K_th the threshold.

- With squeeze p at or above the lowest stress, the K range is F (S - p). Setting it equal to K_th gives p = S - K_th / F, which is below S for every crack length.
- With p below the lowest stress, p drops out. On this count a small squeeze does nothing until it cancels the dead load tension. (Lower mean stress also slows growth; that is not counted.)

Made-up plate girder: 400 x 30 mm bottom flange, dead load 70 MPa (10.2 ksi) plus live 45 MPa (6.5 ksi), threshold 100, carbon at 1000 MPa (145 ksi).

| Half crack, mm | Squeeze needed, MPa | Carbon force, kN (kip) | Carbon area, mm2 |
|---|---|---|---|
| 10 | 97 | 1459 (328) | 1459 |
| 40 | 106 | 1596 (359) | 1596 |
| 120 | 111 | 1667 (375) | 1667 |

The ceiling is 115 MPa and 1727 kN (388 kip): at least 13 plates of 100 x 1.4 mm. Only four fit side by side under that flange, so this is a heavy repair. A 30 C drop takes about 61 MPa out of the carbon. Fracture and yield of the cracked flange, clamp slip and top flange stress are separate checks not made here.

## 3. Carbon glued to steel

**End stress.** CNR-DT 202 formula, 1.4 mm plate, 1 mm glue, 30 C change: 5.4 MPa shear for a 165 GPa plate and 8.9 MPa for 440 GPa. The formula is **KNOWN**; the numbers are ours and depend on an assumed glue shear modulus of 944 MPa. Two separate numerical solutions agree within 4 percent on shear and 12 percent on peel.

**Direction.** Cooling and tension load pull the plate end opposite ways. Warming and tension add. Cooling and compression add.

**Energy at the plate end** (derivation: G = E t e^2 / 2 for stiff steel, e = mismatch strain). Bonded at 20 C, live stress 50 MPa. Shares are of the lowest fracture energy in Guo and others 2022: one glue, very few beams.

| Temperature, C | Fracture energy, N/mm | 165 GPa, live load in tension only | 440 GPa, tension only | 165 GPa, live load reverses | 440 GPa, reverses |
|---|---|---|---|---|---|
| -20 | 0.34 | 8% | 22% | 18% | 49% |
| 0 | 0.44 | 2% | 4% | 6% | 17% |
| 30 | 2.02 | 1% | 2% | 1% | 2% |
| 45 | 2.91 | 1% | 3% | 1% | 3% |

In a continuous girder at -20 C the stiff plate can use 49 percent of the bond's energy. This is shear only, at a clean end, with no fatigue, water or defects. It is not a safety factor.

**Does load follow energy?** Partly. If it goes with the square root of fracture energy, predicted over measured change from 30 C in Guo's beams has mean 0.94, standard deviation 0.13 for the load at first debonding, but mean 0.78, standard deviation 0.28 for the largest load. The energies came from strain readings on the same beams, so this is a consistency check, not validation.

**Corrosion (KNOWN, Tavakkolizadeh and Saadatmanesh 2001).** Corrosion current of steel in seawater, microamps per cm2: alone 3.9; touching bare carbon 377; through 0.25 mm of epoxy 18. In deicing salt: 8.5, 469 and 20. Epoxy helped a lot and still left 2 to 5 times the rate of steel alone. Seal the edges and keep a real barrier.

**High-modulus plate.** On the made-up girder, one 1.4 mm layer over the full flange lowers live soffit stress by 2.8 percent at 165 GPa and 7.1 percent at 440 GPa.

## 4. What works on which member

All rows are **KNOWN** (published by others, few tests each) unless marked.

| Member | Best evidence found |
|---|---|
| Girder, bending | Section 1. **VERIFIED** for the listed tests only |
| Girder, shear | UC Davis 2025: bars glued into drilled holes +53% and +30%; bars in surface grooves +25%, +4%, +2% |
| Web to flange inside corner | NC State: a girder with four strands cut near the support, repaired with diagonal sheets, soffit sheets and corner hold-down strips, reached 1985 kN (446 kip); an undamaged one with no carbon, 1840 kN (414 kip). One pair. What the strips added was not measured |
| Dapped ends | Huang and Nanni 1999: one layer peeled at 35 and 45 kip per stem; two layers with a grooved anchor broke at 54; steel-reinforced end 46. Double tees, not bridge half joints |
| Pier caps and columns | Utah 2003: a full bent met its goal of doubling displacement ductility. The footing was strengthened too |
| Deck overhangs | Caltrans memo 16.9 (2026): carbon bars in grooves for barrier loads |
| Corroded steel girder ends | Pittsburgh 2022: bolted steel and concrete worked; glued glass plates let go at 42% of the sound girder's load |
| Steel web gaps | Kansas 2015: bolted carbon and epoxy blocks, no measurable crack growth in 1.2 million cycle trials, one girder |
| Curved soffits and right-angle corners | See [../curved-soffits/](../curved-soffits/) and [../square-corners/](../square-corners/) |

**Field failures (KNOWN).**
- Castlewood Canyon arch, Colorado (second-hand): voids found went from 3 to 28 in eight years.
- Foulk Road, Delaware, after about 26 years: pull-off strength ran from zero to 409 psi on girders from the same job, and carbon coupons were 44 percent below their specified strength. Those pulls failed inside the carbon sheet, which the report puts down to poor wetting or weathering. On a third girder, repaired later with another product on a date nobody recorded, the glue let go of the concrete at 138 to 637 psi. There was no reading from day one on any of them. The carbon did not stop the concrete from decaying.

**Checking the bond with the carbon itself.** Hong and Harichandran (2005) used carbon sheet on concrete as an electrode; capacitance tracked the debonded length. **CONJECTURE:** the same could work on steel, with the glue as the insulator. For a 50 mm plate, 1 mm glue and an assumed permittivity of 4, 100 mm of open bond would remove up to 0.18 nF of 1.8 nF per meter. Water may hide it. One plate with known debonds, measured dry and wet, would settle it. We found no such test on steel in the searches listed in SOURCES.md; an aluminum to carbon joint has been checked this way.

## 5. What is open, and three tests worth running

1. **Hold-down.** Type II girders, four of 16 strands cut, three layers, with the hold-down as the only change and **at least two girders of each kind**. The model says 2160 kN m (1593 kip-ft) if the carbon lets go at the ACI strain and 2963 kN m (2185 kip-ft) if it works to rupture. Measure carbon strain at each wrap.
2. **Clamped carbon under dead load.** The Empa plate, with lowest stress at 0.6 of the highest. The count above says a squeeze below the lowest stress will not stop the crack. If it does, the count is too cautious.
3. **Cold plate ends.** Plates of 165 and 440 GPa on steel, cycled at -20 C and 20 C with the load reversing, and the carbon wired as an electrode.

Also open: fatigue of wraps, and field records that start with a baseline.

## Run it

```
python3 model.py            # print the results
python3 model.py --check    # recompute and compare with certificate.json
python3 -m unittest test_study -v
```

Python 3 standard library only, under 30 seconds each. data.json holds the published data, how each source was read, and where sources disagree with themselves. SOURCES.md lists prior art.
