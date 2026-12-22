# Carbon past square corners

Nothing in this study was physically tested by us. It is published test data,
geometry and simple statics. It is not a design. An engineer has to size and
approve any use on a structure.

## The answer

**Your chamfer already holds most of a round corner.** A 45 degree chamfer with
20 mm (0.8 in) legs has an arc of 34<!--c:nose/chamfer_to_arc/2/radius_mm:0--> mm radius hidden in it. To reach that arc,
grind only the two edges of the chamfer, 2.8<!--c:nose/chamfer_to_arc/2/edge_grind_mm:1--> mm (0.11 in) off each. For other sizes
the radius is 1.7 times the leg and the grind is 0.14 times the leg. The sheet then
runs around one curve instead of two sharp edges. Check cover to the steel first.
This is geometry. We found no test of a flat chamfer against an arc, so we cannot say how
much strength it adds.

If the corner must stay square, **build out instead of grinding.** Bond a stiff
rounded nose over the corner. A 50 mm (2 in) radius needs 14.6<!--c:nose/table/5/standoff_min_mm:1--> mm (0.58 in) of
stand-off on each face at the very least, and 18.2<!--c:nose/table/5/standoff_tip5_mm:1--> mm (0.72 in) with a 5 mm tip.
Grinding the same radius bites 20.7<!--c:nose/table/5/grind_bite_mm:1--> mm (0.82 in) into the corner. The nose must be
bonded to both faces, or the sheet splits it over the corner (section 3).

**Inside corners are a different problem.** There the sheet pulls away from the
concrete. Fill the corner and anchor the sheet end, or tie the corner down. A bigger
radius spreads the pull but does not reduce it.

| Option | Standing | Main open point |
|---|---|---|
| Grind the two chamfer edges to an arc | Tomorrow, if cover allows | Gain over a plain chamfer not measured |
| Inside corner: fill, plus end anchor | Tomorrow, with an engineer | Few specimens |
| Inside corner: anchors on the bisecting line | Tomorrow, one-layer strips, with an engineer | Concrete breakout. Texas DOT warns its details did poorly with several layers |
| Mortar or precast pads over the whole face | Tomorrow for columns, with an engineer | One program, one column per case, prestressed strips |
| Thin 50 mm nose with run-outs on a beam | Needs a bench test | Splitting at the tip, foot peel, creep |
| Easement shape, slippery skin | Needs a bench test | Gain unknown |
| Rope through a 45 degree hole, outside corner | Still an idea | Many holes, mouth bend, corner left bare |
| Slipping plies, 2 to 4 | Drop it | At most about 5<!--c:split_plies/nose_gain/5/gain_max:pct0-->% to gain on a 25 mm corner, likely less |

Labels: PROVEN means a written proof is given. VERIFIED means a check ran and
matched the published results named. KNOWN means cited. CONJECTURE means not
checked. Plain statics written out here is called a derivation.

## 1. What breaks the carbon

The trade often says the corner "shears" the sheet. The published corner tests
describe something else: the fibers break in tension. Yang and others 2004 blame stress
concentration at the corner and the strain of bending the sheet around it (KNOWN).
Pressure through the thickness acts there too. How much each one adds has not been separated.

Derivation, for sheet tension T per unit width, with no friction:

- On a curve of radius r the pressure is p = T / r. Halve the radius, double the pressure.
- Where the sheet turns by an angle, the total push is 2 T sin(angle / 2).
- A square corner takes 1.414<!--c:forces/square_corner_over_T:3--> T. A flat chamfer splits that into two 45 degree
  edges of 0.765<!--c:forces/chamfer_edge_over_T:3--> T each. If those edges are sharp, r is close to zero there.

Here is what that means at 0.4% strain, the limit ACI 440.2R-17 sets for full wraps in shear:

| One ply, dry fiber | T at 0.4% | p at 13 mm (0.5 in) | p at 25 mm (1 in) | p at 50 mm (2 in) |
|---|---|---|---|---|
| A: 0.167 mm, 238 GPa | 159<!--c:forces/plies/0/t_work_n_mm:0--> N/mm | 12.2<!--c:forces/plies/0/p_work_mpa/13:1--> MPa | 6.4<!--c:forces/plies/0/p_work_mpa/25:1--> MPa | 3.2<!--c:forces/plies/0/p_work_mpa/50:1--> MPa |
| B: 0.165 mm, 264 GPa | 174<!--c:forces/plies/1/t_work_n_mm:0--> N/mm | 13.4<!--c:forces/plies/1/p_work_mpa/13:1--> MPa | 7.0<!--c:forces/plies/1/p_work_mpa/25:1--> MPa | 3.5<!--c:forces/plies/1/p_work_mpa/50:1--> MPa |
| C: 0.113 mm, 240 GPa | 108<!--c:forces/plies/2/t_work_n_mm:0--> N/mm | 8.3<!--c:forces/plies/2/p_work_mpa/13:1--> MPa | 4.3<!--c:forces/plies/2/p_work_mpa/25:1--> MPa | 2.2<!--c:forces/plies/2/p_work_mpa/50:1--> MPa |

1 N/mm is 1 kN per meter of width, or 5.7 lb/in. 1 MPa is 145 psi. The examples
below use two plies of A at 0.4%: T = 318<!--c:forces/t2_n_mm:0--> N/mm (1,816 lb/in). These are working forces.
A sheet pulled to its rated strength pulls 3.8<!--c:forces/plies/0/break_over_work:1--> to 4.6<!--c:forces/plies/2/break_over_work:1--> times harder. The engineer
sets the force the nose and the anchors must hold.

## 2. How much radius is enough

The tests do not agree, and we do not have a number to give you.

**Yang and others 2004** pulled strips over aluminum corners with no bond
(KNOWN). Share of flat-coupon strength reached:

| Radius | 0 | 6 mm | 13 mm | 19 mm | 25 mm | 38 mm | 51 mm |
|---|---|---|---|---|---|---|---|
| One ply | 0.35<!--c:radius_tests/yang/0/ratio_1:2--> | 0.42<!--c:radius_tests/yang/1/ratio_1:2--> | 0.49<!--c:radius_tests/yang/2/ratio_1:2--> | 0.54<!--c:radius_tests/yang/3/ratio_1:2--> | 0.56<!--c:radius_tests/yang/4/ratio_1:2--> | 0.58<!--c:radius_tests/yang/5/ratio_1:2--> | 0.69<!--c:radius_tests/yang/6/ratio_1:2--> |
| Two plies | 0.32<!--c:radius_tests/yang/0/ratio_2:2--> | 0.53<!--c:radius_tests/yang/1/ratio_2:2--> | 0.52<!--c:radius_tests/yang/2/ratio_2:2--> | 0.67<!--c:radius_tests/yang/3/ratio_2:2--> | 0.64<!--c:radius_tests/yang/4/ratio_2:2--> | 0.72<!--c:radius_tests/yang/5/ratio_2:2--> | 0.69<!--c:radius_tests/yang/6/ratio_2:2--> |

From 25 mm up, the breaks moved off the corner to the flat, yet strength was
still well below the coupon.

**Teng and others 2009** wrapped beams over 25 mm corners. With the sides
unbonded, peak strain averaged 0.89<!--c:radius_tests/teng_unbonded_share:2--> of the coupon. With bond it was 0.71<!--c:radius_tests/teng_bonded_share:2--> (KNOWN).
The paper's own Table 3 averages 0.92<!--c:radius_tests/teng_table3_unbonded_mean_share:2--> for the unbonded beams, and one of those three failed in the concrete.

**Texas DOT 0-6306-1** used 13 mm formed corners with anchors. One beam with no
bond at all gained 44%, the same as a bonded beam in the series, and its
strips broke at a peak gauge strain 1.2<!--c:radius_tests/txdot_unbonded_over_maker:1--> times the maker's value. That was the second try. The first
unbonded beam gained only 12% because its anchors broke. The report blames poor
installation. It also had smaller anchors and a 6 mm hole mouth instead of 13 mm (KNOWN).

These are not like for like. Yang reports average stress on a narrow strip over
metal. The others report the highest gauge on a beam, away from the corner, and
the Texas team could not get reliable coupons.

What follows, and what does not:

- In Yang's data strength climbs fastest up to about 25 mm. After that the corner
  is no longer where it breaks, and two plies gain little more.
- The missing strength at 25 to 50 mm may come from the curve, the rig, or
  uneven load across the strip. Yang's authors point to the spot where the curve
  starts. Nobody in the sources we read has separated these causes.
- At 0.4% strain, ply B uses 0.24<!--c:radius_tests/working_strain_share_of_yang_coupon:2--> of its coupon strain. Yang's dead-sharp corners
  averaged 0.35<!--c:radius_tests/yang/0/ratio_1:2--> and 0.32<!--c:radius_tests/yang/0/ratio_2:2-->, but the average minus two standard deviations is about 0.26<!--c:radius_tests/sharp_mean_minus_2sd_1:2-->.
  That is no margin, on smooth metal, from three pulls. **This is not a case for sharp corners.**
- ACI 440.2R-17 asks for at least 13 mm (1/2 in) on outside corners. We did not
  check the 2023 edition.

## 3. Build out: the bonded nose

**Least stand-off (PROVEN, below).** For a sharp 90 degree corner the
stand-off on each face is r (1 - 1/sqrt 2) = 0.293<!--c:nose/standoff_over_r:3--> r. That leaves zero thickness at
the tip. For tip thickness t the stand-off is 0.293 r + 0.707 t.

| Radius | Stand-off, zero tip | Stand-off, 5 mm tip | Grinding bite on the diagonal | Pressure, two plies |
|---|---|---|---|---|
| 13 mm (0.5 in) | 3.8<!--c:nose/table/0/standoff_min_mm:1--> mm | 7.3<!--c:nose/table/0/standoff_tip5_mm:1--> mm | 5.4<!--c:nose/table/0/grind_bite_mm:1--> mm | 24.5<!--c:nose/table/0/pressure_2ply_mpa:1--> MPa |
| 20 mm (0.8 in) | 5.9<!--c:nose/table/1/standoff_min_mm:1--> mm | 9.4<!--c:nose/table/1/standoff_tip5_mm:1--> mm | 8.3<!--c:nose/table/1/grind_bite_mm:1--> mm | 15.9<!--c:nose/table/1/pressure_2ply_mpa:1--> MPa |
| 25 mm (1 in) | 7.3<!--c:nose/table/2/standoff_min_mm:1--> mm | 10.9<!--c:nose/table/2/standoff_tip5_mm:1--> mm | 10.4<!--c:nose/table/2/grind_bite_mm:1--> mm | 12.7<!--c:nose/table/2/pressure_2ply_mpa:1--> MPa |
| 30 mm (1.2 in) | 8.8<!--c:nose/table/3/standoff_min_mm:1--> mm | 12.3<!--c:nose/table/3/standoff_tip5_mm:1--> mm | 12.4<!--c:nose/table/3/grind_bite_mm:1--> mm | 10.6<!--c:nose/table/3/pressure_2ply_mpa:1--> MPa |
| 38 mm (1.5 in) | 11.1<!--c:nose/table/4/standoff_min_mm:1--> mm | 14.7<!--c:nose/table/4/standoff_tip5_mm:1--> mm | 15.7<!--c:nose/table/4/grind_bite_mm:1--> mm | 8.4<!--c:nose/table/4/pressure_2ply_mpa:1--> MPa |
| 50 mm (2 in) | 14.6<!--c:nose/table/5/standoff_min_mm:1--> mm | 18.2<!--c:nose/table/5/standoff_tip5_mm:1--> mm | 20.7<!--c:nose/table/5/grind_bite_mm:1--> mm | 6.4<!--c:nose/table/5/pressure_2ply_mpa:1--> MPa |
| 75 mm (3 in) | 22.0<!--c:nose/table/6/standoff_min_mm:1--> mm | 25.5<!--c:nose/table/6/standoff_tip5_mm:1--> mm | 31.1<!--c:nose/table/6/grind_bite_mm:1--> mm | 4.2<!--c:nose/table/6/pressure_2ply_mpa:1--> MPa |

**A chamfer helps here too.** Over a 20 mm chamfer, a 50 mm nose with a 5 mm tip
needs 8.2<!--c:nose/over_chamfer20_r50/standoff_mm:1--> mm of stand-off instead of 18.2<!--c:nose/table/5/standoff_tip5_mm:1--> mm. The thinnest spot is then
2.8<!--c:nose/over_chamfer20_r50/edge_cover_mm:1--> mm, over the chamfer edges.

**Run-out.** The stand-off has to come back to the concrete. At 1 in 10 the taper
for the 50 mm nose is 182<!--c:nose/runout_r50/2/length_mm:0--> mm (7.2 in) long, or 82<!--c:nose/over_chamfer20_r50/runout_1in10_mm:0--> mm over the chamfer. Its foot is a small
inside kink of 5.7<!--c:nose/runout_r50/2/kink_deg:1--> degrees, where the sheet pulls outward with 32<!--c:nose/runout_r50/2/pull_n_mm:0--> N/mm at two
plies. That is 9.5<!--c:nose/runout_r50/2/pull_per_300mm_kn:1--> kN (2,140 lb) for every 300 mm (12 in) along the member. Put
a row of anchors there, or blend the foot into a wide curve. To keep the pull
under 1.5 MPa (218 psi) the blend radius must be over 212<!--c:nose/foot_radius_for_1p5mpa_mm:0--> mm. 1.5 MPa is the
minimum pull-off strength one maker asks for, so that radius has no safety
margin. A pad over the whole face needs no taper. The tested columns used that.

The sheet meets the nose already tilted by the taper. So with 1 in 10 run-outs the nose
must turn it 101<!--c:nose/runout_r50/2/nose_turn_deg:0--> degrees, not 90. Carry the arc on until it meets the taper. If you stop
the arc at 90 degrees you leave a small sharp ridge at the top of each taper.

**The sheet tries to split the nose (derivation).** The nose sits on the corner like a saddle. Cut
it on the diagonal. The sheet presses each half into its face with 0.71<!--c:nose/split_over_T/into_face_n_mm:2--> T and pushes it
along the face, away from the corner, with 0.29<!--c:nose/split_over_T/along_face_n_mm:2--> T. Something must hold that push:

- **Bond or friction on the faces.** That takes a friction coefficient of 0.41<!--c:nose/split_over_T/friction_needed:2--> or bond.
  For the two-ply 50 mm nose the shear averages 2.9<!--c:nose/split_r50_shortest_leg/face_shear_mpa:1--> MPa on the shortest leg and 1.2<!--c:nose/split_r50_leg75/face_shear_mpa:1--> MPa on 75 mm legs.
- **Or the tip, as a tie of 0.41<!--c:nose/split_over_T/tip_tie_n_mm:2--> T.** On a 5 mm tip that is 26<!--c:nose/split_r50_shortest_leg/tip_stress_mpa:0--> MPa (3,820 psi) of
  tension. Plain mortar cracks far below that.

So roughen and bond both faces. Never set a nose loose or on a slippery bed. A slippery
skin belongs only between the nose and the sheet. Expect a mortar tip to crack, and test
whether that matters.

**Bearing under the nose.** Each leg presses on its face with 0.71<!--c:nose/split_over_T/into_face_n_mm:2--> T if the faces hold the nose, and
with T if the tip does. With the full T, the average over the shortest leg is 10.0<!--c:nose/bearing_shortest_leg_r50_mpa:1--> MPa for the
50 mm nose, and 4.2<!--c:nose/bearing_leg75_r50_mpa:1--> MPa over 75 mm legs. Peaks will be higher. We did not compute them.
The nose needs full bedding, with no voids.

**How stiff.** If the nose squashes, the sheet goes slack. Two plies, 50 mm
radius, 5 mm tip, 300 mm of free strip. Moduli marked * are assumed round values.

| Nose | Modulus | Squash | Strip stretch lost |
|---|---|---|---|
| Reactive powder concrete | 41 GPa | 0.002<!--c:nose/materials/0/squash_mm:3--> mm | 0.3<!--c:nose/materials/0/slack_share:pct1-->% |
| Repair mortar * | 25 GPa | 0.004<!--c:nose/materials/1/squash_mm:3--> mm | 0.5<!--c:nose/materials/1/slack_share:pct1-->% |
| Filled or chopped-carbon epoxy * | 6 GPa | 0.015<!--c:nose/materials/2/squash_mm:3--> mm | 2.0<!--c:nose/materials/2/slack_share:pct1-->% |
| Printed polymer, new * | 2.5 GPa | 0.036<!--c:nose/materials/3/squash_mm:3--> mm | 4.8<!--c:nose/materials/3/slack_share:pct1-->% |
| Printed polymer after creep * | 0.83 GPa | 0.110<!--c:nose/materials/4/squash_mm:3--> mm | 14.3<!--c:nose/materials/4/slack_share:pct1-->% |
| Polystyrene | 0.0128 GPa | crushes | pressure is 18<!--c:nose/materials/5/pressure_over_strength:0--> times its strength |

The 300 mm is an example. A shorter free strip loses more, in proportion. To lose no more than 5%, this nose needs about 2379<!--c:nose/table/5/modulus_needed_mpa:0--> MPa (345 ksi). Mortar passes easily. Plain
plastic only just passes, and only when new and cool. Caltrans tried polystyrene build-ups, on
the long column faces and not as corner pieces, and got +2.7% against +11.7%
for a direct wrap (KNOWN). That is two columns, at -5.0% and +10.4%. It fits the table but does not test it.

**Shape.** An arc gives the least stand-off for a given tightest radius. Proof:
let the sheet follow a convex curve and turn from one face to the other with radius of curvature never
below R. At the point where it has turned 45 degrees, its depth below the first
face line is the integral of (radius x sin angle) from 0 to 45 degrees, so at
least R (1 - 1/sqrt 2). The same holds from the other face. The tangent there
must pass outside the concrete corner, so the two stand-offs add up to at least
2 R (1 - 1/sqrt 2). Equality needs radius R all the way, which is the arc. PROVEN.

The arc starts its curve suddenly, and that is where Yang's analysis put the
peak stress. An easement starts gently but costs space. If half the turn is easement
(clothoid), the stand-off grows by 1.087<!--c:nose/shape/clothoid/2/standoff_ratio_same_min_radius:3--> times at the same tightest radius.
A superellipse of power 2.5 costs 1.157<!--c:nose/shape/superellipse/2/standoff_ratio_same_min_radius:3--> times. Whether an easement makes the
sheet stronger is CONJECTURE. The test in section 7 would settle it.

**What is already known.** This idea is not ours.

- Wang and others 2020: square columns with 30 mm pads bonded over every face carried 1360 and
  1510 kN. Columns with ground 25 mm corners carried 1363 and 1490 kN. Both had the same 25 mm
  radius. One column per case, prestressed strips, mechanical anchors (KNOWN). It shows
  that a stiff bonded pad can equal grinding. It does not test a thin nose.
- US 6,511,727 (Sika) describes a rounding piece, "preferably of plastic",
  seated on the corner edge. Its claims cover preformed corner strips. Google
  Patents lists it as expired.
- CN106522577B (Guilin) covers corner arc blocks with a slippery skin under prestressed cloth. It was
  listed as active in China. Get legal advice before selling that there.
- US 9,085,898 (Fyfe) is listed as active in the United States. It covers sheet on a column beside a
  wall, held by fiber anchors at the wall. Get legal advice before using that layout.
- JP3571496B2 (Nippon Steel) fits split frames so corners need no chamfer. Listed as expired.

**What a test must still show:** that a thin nose with run-outs stays bonded on
a beam, that a cracked tip does no harm, that the foot does not peel, and that a 50 mm nose beats a 13 mm ground
corner. Yang's strips gained 1.40<!--c:nose/yang_gain_13_to_50/1:2--> times (one ply) and 1.31<!--c:nose/yang_gain_13_to_50/2:2--> times (two plies)
between those radii, over aluminum.

## 4. Split the plies

A bonded stack on a tight curve loads its inner ply most. If plies can slip,
they share. We modeled the stack as a stiff ring with the thesis values for
stiffness and single-ply strength, and nothing tuned to the bonded results.

- **Bonded straps, Winistoerfer 1999.** The model matches nine averages (5 to 15
  plies, 15 to 75 mm radius) with mean error 3.6<!--c:split_plies/laminated_mean_abs_error:pct1-->% and worst error 8.0<!--c:split_plies/laminated_worst_error:pct1-->%. Assuming no
  ply effect at all gives 10.8<!--c:split_plies/constant_guess_mean_abs_error:pct1-->%. The best single number fitted to the nine gives 8.7<!--c:split_plies/best_fitted_constant_mean_abs_error:pct1-->%.
  VERIFIED against these nine numbers only. On the 75 mm pins the model has the trend backward: it
  predicts a small loss with more plies, and the tests rose overall.
- **Slipping straps.** Equal sharing is too hopeful by 10<!--c:split_plies/separate_mean_error:pct0-->% on average. At 15 plies
  slipping gained 1.28<!--c:split_plies/separate_over_laminated_r15/2/measured_gain:2--> times. At 5 plies it gained nothing (0.91<!--c:split_plies/separate_over_laminated_r15/0/measured_gain:2-->).
- **Empa patent US 6,209,279.** The same strap went from 23.3 to 46.2 kN when
  split into eight layers, a gain of 1.98<!--c:split_plies/empa_measured_gain:2--> times. Our model gives only 1.25<!--c:split_plies/empa_model_gain:2-->. **The model misses this one.**
  The patent does not print the total thickness of the eight-layer
  loop. We assumed the same 2 mm. If it held more carbon, the comparison is not a fair one.

For wet lay-up on a corner the model gives this best-case gain from slipping:

| Radius | 2 plies | 3 plies | 4 plies |
|---|---|---|---|
| 13 mm | 3.5<!--c:split_plies/nose_gain/0/gain_max:pct1-->% | 7.9<!--c:split_plies/nose_gain/1/gain_max:pct1-->% | 13.2<!--c:split_plies/nose_gain/2/gain_max:pct1-->% |
| 25 mm | 1.4<!--c:split_plies/nose_gain/3/gain_max:pct1-->% | 3.2<!--c:split_plies/nose_gain/4/gain_max:pct1-->% | 5.2<!--c:split_plies/nose_gain/5/gain_max:pct1-->% |
| 50 mm | 0.6<!--c:split_plies/nose_gain/6/gain_max:pct1-->% | 1.3<!--c:split_plies/nose_gain/7/gain_max:pct1-->% | 2.1<!--c:split_plies/nose_gain/8/gain_max:pct1-->% |

Given the Empa miss, treat this table as CONJECTURE. The likely gain is smaller still. In
a simple estimate, friction alone holds the plies together in all nine cases, even with
a slippery film (coefficient 0.1). That estimate is rough: it says a ten-layer strap could not slip
either, and Winistoerfer measured only a 9% strain difference there where our bonded model gives 20<!--c:split_plies/inner_over_outer_10_plies_r15_bonded_excess:pct0-->%.
His thesis says loose layers beat bonded ones only above ten layers.

## 5. Do not turn it: rope through the corner

Stop the sheet on each face. Splay a carbon rope into it, and run the rope
through a 45 degree hole behind the corner bar.

- **It still turns.** The rope bends 45 degrees at each hole mouth. The mouth takes
  0.765<!--c:forces/chamfer_edge_over_T:3--> of the rope force. The bend is moved, not removed. The gain is that it bears
  on concrete behind the bar, not on the corner.
- **The hole is long.** With 40 mm cover, a 10 mm stirrup, a 20 mm bar and a 14 mm hole,
  it starts 158<!--c:rope/setback_mm:0--> mm (6.2 in) from the corner and runs 224<!--c:rope/hole_length_mm:0--> mm (8.8 in). The corner outside it
  is not strengthened.
- **Ropes must be close.** Two plies at 0.4% and 28 mm2 ropes at 150 mm (6 in) put
  48<!--c:rope/per_spacing_2ply/1/force_kn:0--> kN in each rope, 0.44<!--c:rope/per_spacing_2ply/1/share_of_straight_strength:2--> of its straight strength. A rule written for bent bars allows about 0.36<!--c:rope/bend_factor_jsce:2-->
  at a 13 mm mouth radius, so 150 mm is already too far apart. The Texas DOT rule of twice the sheet's fiber gives 42<!--c:rope/spacing_by_area_2ply_mm:0--> mm spacing for two
  plies and 84<!--c:rope/spacing_by_area_1ply_mm:0--> mm for one. That is a lot of drilling. Bigger ropes are needed.
- **Mouth pressure** is 367<!--c:rope/per_spacing_2ply/1/mouth_pressure_mpa:0--> MPa at 150 mm spacing. For scale, the Texas DOT anchors that broke their
  strips saw about 267<!--c:rope/txdot_mouth_pressure_mpa:0--> MPa by the same sum, with twice the fiber.
- **Fan length** is about 2 T / bond: 184<!--c:rope/fan_length_2ply_mm:0--> mm (7.3 in) at the 3.45 MPa (500 psi) limit Texas DOT used.
  Its guide asks for at least 152 mm (6 in) and a 60 degree fan.

Who did the pieces: Kim, Ghannoum, Jirsa and others at Texas (anchors on the
bisecting line of inside corners); Hiotakis, Lau and Londono at Carleton (a
pipe in the inside corner, bolted at 45 degrees, US 7,246,473 and CA 2,463,363); US 6,330,776
(fiber anchors through walls and slabs, with a built-up slope at the corner);
Valerio, Ibell and Darby, and Mofidi and Chaallal (bars through the section:
average shear gain 60%, against 23% for U-jackets without anchors); Chalioris
and others (rope stirrups, 140 to 182 kN and 194 to 221 kN).

The closest test we found is Yardim and others 2023: carbon anchors in blind holes drilled at 42
degrees into one face, with the fan lapped around the outside corner. On small wrapped columns they
added 16 to 18% over the plain wrap (KNOWN). There the carbon still turned the corner.
A rope that runs through behind an **outside** corner and ends on both faces was not found in the
searches listed in SOURCES.md. That does not mean nobody did it. That it works is CONJECTURE.

## 6. Inside corners: fill or pin

Here T / r is a pull. One ply at 0.4% pulls 6.4<!--c:inside/peel_1ply_mpa/25:1--> MPa at 25 mm and 3.2<!--c:inside/peel_1ply_mpa/50:1--> MPa at 50 mm. To get
under 1.5 MPa takes a 106<!--c:inside/radius_for_1p5mpa_1ply_mm:0--> mm (4.2 in) radius, with no margin. Total pull does not change with radius:

| Turn | One ply | Two plies | Anchor spacing, one ply | Two plies |
|---|---|---|---|---|
| 45 degrees | 122<!--c:inside/tie_kn_per_m/45/1:0--> kN/m | 243<!--c:inside/tie_kn_per_m/45/2:0--> kN/m | 310<!--c:inside/pin_spacing_mm_at_txdot_anchor_force/45/1:0--> mm | 155<!--c:inside/pin_spacing_mm_at_txdot_anchor_force/45/2:0--> mm |
| 90 degrees | 225<!--c:inside/tie_kn_per_m/90/1:0--> kN/m | 450<!--c:inside/tie_kn_per_m/90/2:0--> kN/m | 168<!--c:inside/pin_spacing_mm_at_txdot_anchor_force/90/1:0--> mm | 84<!--c:inside/pin_spacing_mm_at_txdot_anchor_force/90/2:0--> mm |

**Do not design from the spacing columns.** They only check the carbon: each anchor holds 38<!--c:rope/txdot_anchor_force_kn:0--> kN (8,500 lb),
the rated strength of the strip that one Texas DOT anchor broke, loaded differently. The concrete can
let go first. In 28 MPa (4,000 psi) concrete a row of 152 mm (6 in) deep anchors breaks out at about
152<!--c:inside/breakout_row_kn_per_m:0--> kN/m by the ACI 318-19 cone rule, before any safety factor and however close the anchors are.
Only one ply at 45 degrees is under that, at 0.80<!--c:inside/one_ply_45_over_breakout:2--> of it, and a normal strength reduction factor
uses up that margin. Heavier pulls need deeper anchors, or ties that run
right through the web and hold the sheets on both sides, as in Yaqub's corner spikes.

What tests show (KNOWN):

- **Yaqub, Czaderski and Matthys 2024**, two plies on I-shaped slices, sheet turning 55 degrees, one
  specimen per case. Plain sheet 86.0 kN. Spikes through the web at the corner 36<!--c:inside/yaqub_gain/I_spikes:pct0-->% more. Corner filled with
  concrete 11<!--c:inside/yaqub_gain/fill_none:pct0-->% more. Filled, with spikes at the sheet end, 53<!--c:inside/yaqub_gain/fill_spikes:pct0-->% more. So the fill needs the end anchor.
- At full scale the same team is quoted as finding +40% for fill plus end spikes and +12% for
  corner spikes. We could not open that paper, so this is second-hand.
- The plain sheet carried 1.08<!--c:inside/yaqub_plain_over_flat_debond:2--> times what a common formula (Chen and Teng 2001) gives for a
  long flat sheet. That suggests the gains came mostly from anchoring, not from curing a weak corner. CONJECTURE.
- **Texas DOT I-girders.** Strips with corner anchors that stopped below the top flange gained 2%. Two-way sheets run past the
  corner to the top gained 36 to 38%. But they also had two to four times the carbon, so
  the corner is not the only difference.

ACI 440.2R-17 says not to turn sheet around inside corners in one place, and that they may need special
detailing in another.

## 7. First tests

**First test: a Yang-type rig.** Two concrete blocks, one strip around both,
pulled apart. Coupons from the same batch. No bond on the first set, then bonded.
Five repeats each:

1. Aluminum, 50 mm radius. If this does not land near Yang's result, fix the rig first.
2. Concrete, 20 mm chamfer, edges sharp.
3. Same chamfer, edges ground to the arc.
   *Killed if* it is not better than 2.
4. Square concrete, 50 mm mortar nose, 1 in 10 run-out, foot anchored.
   *Killed if* it falls below 1 by more than the scatter, or the foot lifts or the tip splits open under 0.4% strain.
   Run one set with the nose unbonded, to check the splitting force in section 3.
5. As 4, printed polymer. *Killed if* it loses over 5% after 1000 hours of held load.
6. As 4, clothoid shape at equal stand-off. *Killed if* it is not better than 4.
7. Rope through a 45 degree hole. *Killed if* it breaks at the mouth below 0.4% sheet strain.
8. Two plies, bonded against slip film. *Killed if* the gain is under 5%.

With Yang's scatter, five repeats can tell apart averages that differ by about 144<!--c:test_plan/detect_r50_n5_mpa:0--> MPa at 50 mm, but
only about 599<!--c:test_plan/detect_r13_n5_mpa:0--> MPa at 13 mm. The 13 to 50 mm step in Yang was 864<!--c:test_plan/yang_step_13_to_50_mpa:0--> MPa. Small gains in tests 6 and 8 will need more repeats.

Then repeat 3 and 4 on small beams, with wet-dry and heat cycles before anyone relies on them.

## Not covered

Fire, heat, fatigue, creep of real products, sheet laps, columns under axial load,
circular or skewed corners, concrete pull-out at anchors, and codes other than those named.
The nose model is linear and lets each slice of nose act alone. It leaves out bending of the tip. The ring model has no friction.
Column tests of corner radius (many exist) are not used here, because they mix the corner with confinement of the concrete.

## Run it

```
python3 model.py --check
python3 -m unittest test_study
```

Python 3 standard library only. `model.py --write` rebuilds `certificate.json`.
Hidden marks after numbers in this file let the tests compare each one with
the certificate. Sources and searches are in SOURCES.md.
