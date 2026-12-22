# Carbon on hollow curves

Nothing in this study was physically tested by us. It is published test data,
mechanics written out below, and a small numerical model. It is not a design
rule. An engineer has to size and approve any use on a structure.

## The answer

**Can a crew that only works flat bond carbon to a hollow curve, such as an arch
soffit? Yes, in one of these ways, in this order:**

1. **Fill the hollow flat first**, then bond as usual. ACI 440.2R asks for this
   first when a hollow is longer than 1.0 m (40 in) with a rise of 5 mm (0.2 in)
   (KNOWN). UK rule CD 371 bars bonding to any hollow profile without
   rigorous analysis or tests (KNOWN).
2. **Follow the curve and anchor along the whole length.** ACI allows it and gives no
   spacing. In one test, on a three-ply wet-laid sheet, glass-fiber spikes every 500 mm (20 in) brought the strength
   back (KNOWN: Eshwar and others 2003). One beam is thin evidence.
3. **If neither is possible, do not bond there.** A small average pull is no reason to rely on glue alone.

**Why the average pull misleads.** A tight strip wants to run straight, so it pulls
off the hollow. The usual check divides strip tension by radius and compares the
result with the concrete. In published beams curved 20 mm per meter (1/4 in per foot),
plates let go at about 30% less strain than on flat beams while the average pull was
0.22<!--c:usual_check/radial_pull_mpa;2;--> MPa (32<!--c:usual_check/radial_pull_mpa;0;psi--> psi). The concrete was good for 3.5<!--c:usual_check/concrete_tensile_strength_mpa;1;--> MPa in tension. (Those beams also had weaker
concrete, which explains part of the drop.)

**This study looks at a length to worry about.** If a spot of strip is already loose, theory
says it sits still while short and runs by itself once longer than

    a_c = R x sqrt(8 G / N)

R is the curve radius. N is strip tension per mm of width: 1,000 N/mm is a 1.4 mm,
165 GPa plate at 0.43% strain. G is the energy needed to peel 1 mm2. For G = 0.10 N/mm
(0.57 lb/in), a middle value for concrete:

| Radius (rise over 1 m) | N = 500 N/mm (2,855 lb/in) | N = 1,000 (5,710) | N = 2,000 (11,420) |
|---|---|---|---|
| 3 m, 10 ft (42 mm) | 120<!--c:spacing_table_mm/R_3_m/N_500;0;--> mm, 4.7<!--c:spacing_table_mm/R_3_m/N_500;1;in--> in | 85<!--c:spacing_table_mm/R_3_m/N_1000;0;--> mm, 3.3<!--c:spacing_table_mm/R_3_m/N_1000;1;in--> in | 60<!--c:spacing_table_mm/R_3_m/N_2000;0;--> mm, 2.4<!--c:spacing_table_mm/R_3_m/N_2000;1;in--> in |
| 6.25 m, 21 ft (20 mm) | 250<!--c:spacing_table_mm/R_6.25_m/N_500;0;--> mm, 9.8<!--c:spacing_table_mm/R_6.25_m/N_500;1;in--> in | 177<!--c:spacing_table_mm/R_6.25_m/N_1000;0;--> mm, 7.0<!--c:spacing_table_mm/R_6.25_m/N_1000;1;in--> in | 125<!--c:spacing_table_mm/R_6.25_m/N_2000;0;--> mm, 4.9<!--c:spacing_table_mm/R_6.25_m/N_2000;1;in--> in |
| 12.5 m, 41 ft (10 mm) | 500<!--c:spacing_table_mm/R_12.5_m/N_500;0;--> mm, 19.7<!--c:spacing_table_mm/R_12.5_m/N_500;1;in--> in | 354<!--c:spacing_table_mm/R_12.5_m/N_1000;0;--> mm, 13.9<!--c:spacing_table_mm/R_12.5_m/N_1000;1;in--> in | 250<!--c:spacing_table_mm/R_12.5_m/N_2000;0;--> mm, 9.8<!--c:spacing_table_mm/R_12.5_m/N_2000;1;in--> in |
| 25 m, 82 ft (5 mm) | 1,000<!--c:spacing_table_mm/R_25_m/N_500;0;--> mm, 39.4<!--c:spacing_table_mm/R_25_m/N_500;1;in--> in | 707<!--c:spacing_table_mm/R_25_m/N_1000;0;--> mm, 27.8<!--c:spacing_table_mm/R_25_m/N_1000;1;in--> in | 500<!--c:spacing_table_mm/R_25_m/N_2000;0;--> mm, 19.7<!--c:spacing_table_mm/R_25_m/N_2000;1;in--> in |

**These are not anchor spacings.** With weak concrete (G = 0.06) every length is 0.77<!--c:table_factor_if_G_is_0.06;2;--> times
as long. At 3 m radius our numerical model gives shorter lengths for a 1.4 mm plate:
121<!--c:numerical_table_row_R_3_m_mm/N_500;0;-->, 79<!--c:numerical_table_row_R_3_m_mm/N_1000;0;--> and 48<!--c:numerical_table_row_R_3_m_mm/N_2000;0;--> mm.

**How sure is this?** The formula is sound arithmetic from old peeling theory. No beam
test we found confirms it. Published tests agree with it in places and
disagree in others (section 3). The test in section 6 could settle whether loose length matters. It
would not settle how a cracked beam fails.

Labels: PROVEN means a written proof. VERIFIED means a check ran and matched what
is named. KNOWN means cited. CONJECTURE means not checked. Mechanics written out
from stated assumptions is called a derivation.

## 1. The formula (derivation)

Assume a strip with no bending stiffness, equal tension N on both sides of the loose
spot, rigid concrete, a gentle curve, and one peel energy G.

- Loose over a length a, the strip leaves the arc and lies on the chord.
- The arc is longer than the chord by a^3 / (24 R^2). Taking up that slack, the
  tension does work N a^3 / (24 R^2).
- Growth by da adds N a^2 / (8 R^2) da. So the energy offered per area is
  **G = N a^2 / (8 R^2)**. It is the ordinary peel formula N x angle^2 / 2 with the end angle a / 2R.
- Set that equal to the peel energy: a_c = R sqrt(8 G / N).

Strip stiffness D = E t^3 / 12 makes a_c longer by roughly 2 sqrt(D / N). The full form is
G = D (u coth u - 1)^2 / (2 R^2) with u = (a/2) sqrt(N / D).

**The weak assumption is equal tension on both sides.** At a crack in a beam it is not equal.
A step of only 215<!--c:sliding/tension_step_n_per_mm_plate_1.4_G_0.10;0;--> N/mm across the edge of a 1.4 mm plate offers, by sliding alone, all the energy a loose spot needs to run.
The strip leaves the concrete at under one degree (0.8<!--c:sliding/pocket_end_angle_deg_N_1000_G_0.10;1;--> at N = 1,000), and at angles that small
sliding often rules (KNOWN: Yu and others 2017, for a strip pulled from one end).

**A sagging beam flattens its own hollow.** Its bending curvature comes off the hollow's
curvature. A 260 mm (10 in) deep lab beam at 0.87% carbon strain bends to a radius
of 24<!--c:beam_bending_radius_m/260 mm deep at 8700 ue;0;--> m, enough to cancel a 25 m hollow. A 1.5 m (5 ft) deep girder at 0.4% bends to 300<!--c:beam_bending_radius_m/1500 mm deep at 4000 ue;0;--> m
and cancels only 8<!--c:beam_bending_radius_m/share_of_a_25_m_hollow_1500_deep;pct0;-->% of it. **So shallow lab beams can make a hollow look safer than it is on a deep bridge.**
Only load added after bonding counts. A hollow measured on site already includes the sag from dead load.

## 2. Numerical check

The model in model.py is a chain of small beam elements with large rotations on springs
that break. It solves for balance and does not use the formula, but it shares the assumption of
one peel energy. So it checks our mathematics, not real concrete.
VERIFIED for 32<!--c:numerical_sweep/cases;0;--> cases (radius 2.5 to 50 m, a plate and a sheet, G 0.06 and 0.15 N/mm):

- At 25 and 50 m radius the running tension is 0.96<!--c:numerical_sweep/ratio_min_R_25m_up;2;--> to 1.02<!--c:numerical_sweep/ratio_max_R_25m_up;2;--> times the formula.
- Over all cases it is 0.73<!--c:numerical_sweep/ratio_min;2;--> to 1.02<!--c:numerical_sweep/ratio_max;2;--> times. **The formula is unsafe by up to 27%** in tension for
  short pockets on tight curves.
- It fails outright for very short pockets. At 25 m and 100 mm it says 50,000<!--c:short_pockets_R_25m_plate/100/pocket_formula_n_per_mm;0;--> N/mm; the model says 23,542<!--c:short_pockets_R_25m_plate/100/numerical_n_per_mm;0;-->.

## 3. Against published tests

| Test | What happened | What it says about the idea |
|---|---|---|
| Eshwar and others 2005, 5 mm/m hollow | 1 m long: no harm. 3 m and 5 m: lost strength (KNOWN, abstract only) | Fits. a_c for their plate is 710<!--c:critical_pocket_mm_by_case/Eshwar beam 4, plate, 5 m hollow, lost load/by_toughness/0.10;0;--> mm, or 1,069<!--c:hollow_left_at_failure/Eshwar beam 4 plate 5 mm/m/critical_pocket_mm_midspan_G_0.10;0;--> mm at midspan after flattening. Plate thickness assumed 1.4 mm |
| Al-Ghrery and others 2026, 5 mm/m, 2 m long | No loss | **Says nothing.** The hollow was 20<!--c:hollow_left_at_failure/Al-Ghrery plate 5 mm/m/hollow_depth_mm;0;--> mm deep and the beams had sagged 22<!--c:hollow_left_at_failure/Al-Ghrery plate 5 mm/m/midspan_sag_mm/0;0;--> to 24<!--c:hollow_left_at_failure/Al-Ghrery plate 5 mm/m/midspan_sag_mm/1;0;--> mm. By our estimate 5<!--c:hollow_left_at_failure/Al-Ghrery plate 5 mm/m/fraction_left/1;pct0;--> to 10<!--c:hollow_left_at_failure/Al-Ghrery plate 5 mm/m/fraction_left/0;pct0;-->% of it was left |
| Same program, 20 mm/m | About 30% less strain in plates, 16% in sheets | Right direction. Weaker concrete explains part |
| Their computer beams, 50 mm/m | Kept 0.79<!--c:against_their_finite_elements/by_rise/50/plate_finite_element;2;--> of the flat strain | Disagrees with the loss formula below, which says 0.31<!--c:against_their_finite_elements/by_rise/50/plate_model;2;--> |
| Eshwar's plated beam | Lost 29<!--c:eshwar_needs/plate_load_loss;pct0;-->% of its load at about the same strain as the flat beam | Disagrees. The loss formula says 0.8<!--c:eshwar_needs/loss_the_fitted_pocket_gives_at_R_25m;pct1;-->% |
| Hollow brick, epoxy-bonded carbon (Rotunno 2018) | Radius 1.5 m kept 0.96<!--c:against_curved_masonry/measured_ratio_R1500_to_R3000;2;--> of the 3 m load | Disagrees. The loss formula says 0.74<!--c:against_curved_masonry/model_ratio_R1500_to_R3000;2;--> |
| Same shapes, PBO mesh in mortar (Rotunno 2023) | Kept 0.71<!--c:against_curved_masonry/mortar_mesh_measured_ratio_R1500_to_R3000;2;--> | Close to that number, but a different material |
| Humps, 0.8 m radius (Buildings 2023) | One ply gained 1.07<!--c:against_convex_tests/1 ply/measured;2;--> times | Right direction, wrong size: sign flipped, the loss formula says 2.7<!--c:against_convex_tests/1 ply/model_sign_flipped;1;--> |

ACI's 1.0 m and 5 mm trigger is a 25<!--c:radius_m_by_rise_mm_per_m/5;0;--> m radius. At N = 500 N/mm and G = 0.10 the formula gives
1.0 m there too. But G is uncertain: weak concrete can give 0.06, and one peel program on bonded carbon measured 0.5 to
0.9 (KNOWN: Yamaguchi and others 1999, mostly sliding, so likely high for this). Treat the match as a coincidence.

**The loss formula does not hold up.** We tried giving every cracked beam the same
starting pocket a0, so that strain drops as (e/e0)^2 + a0^2 E t e / (8 R^2 G) = 1
(small-angle form of an equation De Lorenzis and Zavarise published in 2009).
Fitted to ten plate beams, a0 comes out 82<!--c:curvature_loss_fit/ratio of the paper's own flat FE beams/start_pocket_mm;0;--> to 98<!--c:curvature_loss_fit/none/start_pocket_mm;0;--> mm depending on how the weaker concrete is
corrected. It then gives 0.77<!--c:curvature_loss_fit/ratio of the paper's own flat FE beams/sheet_predicted/20;2;--> to 0.91<!--c:curvature_loss_fit/none/sheet_predicted/20;2;--> for the sheets at 20 mm/m, where the test gave 0.84<!--c:curvature_loss_fit/none/sheet_measured/20;2;-->. That looks good and
means little:

- With the paper's own concrete correction, assuming no curvature effect at all does
  better on the sheets (rms error 0.075<!--c:curvature_loss_fit/ratio of the paper's own flat FE beams/sheet_rms_no_curvature;3;--> against 0.083<!--c:curvature_loss_fit/ratio of the paper's own flat FE beams/sheet_rms_model;3;-->).
- Without the two weaker-concrete plate beams the curvature effect is not statistically visible
  (F = 3.6<!--c:plates_without_the_48_mpa_beams/f_ratio_against_no_curvature;1;-->, needs 6.0<!--c:plates_without_the_48_mpa_beams/f_ratio_needed_for_95pct;1;-->).
- Allowing for flattening moves a0 to 115<!--c:curvature_loss_fit_with_sagging/start_pocket_mm;0;--> mm (middle correction). A number that moves like that is a fit, not a property.

Do not size anything with it.

## 4. Anchors

If a whole bay lets go, the next anchor carries P = T s / R, for strip force T and
spacing s (derivation). For Eshwar's spikes at 500<!--c:anchors_eshwar_beam_6/spacing_mm;0;--> mm we estimate 2.5<!--c:anchors_eshwar_beam_6/statics route/pull_per_spike_kn;1;--> to 4.4<!--c:anchors_eshwar_beam_6/strain route/pull_per_spike_kn;1;--> kN each
(558<!--c:anchors_eshwar_beam_6/statics route/pull_per_spike_kn;0;lbf--> to 989<!--c:anchors_eshwar_beam_6/strain route/pull_per_spike_kn;0;lbf--> lbf). They pulled out of small blocks at 36<!--c:anchors_eshwar_beam_6/pull_out_test_kn;0;--> kN. The spacing was 0.67<!--c:anchors_eshwar_beam_6/spacing_over_critical_pocket_min_max/0;2;--> to 1.05<!--c:anchors_eshwar_beam_6/spacing_over_critical_pocket_min_max/1;2;--> of a_c, so this beam
cannot show whether spikes stop a running pocket or simply hold the strip on.

CONJECTURE: anchors at half of a_c or closer, each good for the full T s / R with the engineer's
safety factor, stop a pocket. A pin through the middle of the test in section 6 would check it. We did not find
this spacing idea in the searches listed in SOURCES.md. That does not make it new.
Drilling through a plate cuts its fibers. The engineer has to count that.

## 5. Layout and installation

Derivations unless marked.

- **For the same force, go thinner and wider.** 50 kN (11.2 kip) at 10 m radius: a 50 x 1.4 mm plate has
  a_c = 283<!--c:options_50kN_R_10m/plate 50 x 1.4 mm;0;--> mm, 100 x 0.7 mm has 400<!--c:options_50kN_R_10m/strip 100 x 0.7 mm;0;--> mm, 200 x 0.35 mm has 566<!--c:options_50kN_R_10m/strip 200 x 0.35 mm;0;--> mm.
- **Fill in flat facets moves the pull to the kinks.** 500 mm facets at 10 m need 3.1<!--c:options_50kN_R_10m/flat fill in 500 mm facets/fill_depth_mm;1;--> mm of fill, and
  each kink pulls 2.5<!--c:options_50kN_R_10m/flat fill in 500 mm facets/pull_at_each_corner_kn;1;--> kN off for that 50 kN. Only one straight run removes it.
  The fill has to be bonded as well as sound concrete, because the strip now hangs on it.
- **Bending a strip to the curve is easy.** A 1.2 mm strip at 3 m radius sees 0.02<!--c:installation_100x1.2_strip/bend_strain_percent/R_3_m;2;-->% strain.
  Its ends still spring back, and fresh adhesive cannot hold them. Prop or pad the full length until cured.
- **Do not count on pushing the ends to clamp the strip.** Thrust does press it against the hollow, but a bump
  can grow and snap it off. With 950 N on a 100 x 1.2 mm strip at 3 m radius, a bump 13<!--c:installation_100x1.2_strip/thrust_R_3m/950 N/bump_height_mm;0;--> mm high does it,
  and the last 104<!--c:installation_100x1.2_strip/thrust_R_3m/950 N/end_gap_mm;0;--> mm at each free-turning end never touches.
- **Vaults and saddles.** A barrel vault is straight along its length. A saddle has a
  direction with no hollow, 45<!--c:saddle_R5m_R5m/straight_line_angle_deg;0;--> degrees when both radii are equal. A strip on that line is not
  pulled off. A dome has no such line.
- **Camber.** An 18.4 m girder with 60 mm camber has a 705<!--c:camber_empa/radius_m;0;--> m radius. Empa leveled it with shotcrete first
  (KNOWN: Michels and others 2014). At full strip strength the pull is 0.0044<!--c:camber_empa/radial_pull_mpa;4;--> MPa and a_c is 11<!--c:camber_empa/critical_pocket_m_G_0.10;0;--> m.
  CONJECTURE: camber that slight may not need leveling for peel. It would take a loaded girder with
  planted loose spots to show it.

## 6. A cheap test that could kill the idea

1. Cast blocks 1.2 m long with a 3 m (10 ft) radius hollow, 42<!--c:test_plan_R_3m/block_hollow_depth_mm;0;--> mm deep over 1 m. Measure G on them with a small peel test.
2. Tape out one loose spot per block: 60, 120 or 240 mm (2.4, 4.7 or 9.4 in), three of each.
3. Bed a 50 x 1.4 mm plate in wet adhesive under sliding pads (at least 6.7<!--c:test_plan_R_3m/pressing_force_kn_per_m;1;--> kN per meter). Line the
   jacks up with the ends of the curve, 9.6<!--c:test_plan_R_3m/end_angle_deg;1;--> degrees off level.
4. **While the adhesive is wet**, pull to 20 kN (4.5 kip) and hold that load until cured. Tension added after
   curing never reaches the loose spot. Tension added first, between fixed jacks, is worse: pressing the
   strip in would stretch it 4.7<!--c:test_plan_R_3m/stretch_if_pressed_in_late_mm;1;--> mm and add about 27<!--c:test_plan_R_3m/added_load_if_jacks_fixed_2m_strip_kn;0;--> kN to a 2 m strip.
5. Load still on, take the pads off by remote release. A tight strip can whip, so keep people clear and shield it.
6. If a spot holds, lengthen it with a wire saw on a long handle, 5 mm at a time, until it runs. Write down the length.
7. Repeat with new 60 mm spots at 40 kN (9 kip).

For G = 0.10 the numerical model says 240 mm runs at once, 60 mm holds, 120 mm just holds, and they run at
about 139<!--c:test_plan_R_3m/numerical_critical_pocket_mm;0;--> mm (5.5<!--c:test_plan_R_3m/numerical_critical_pocket_mm;1;in--> in) at 20 kN and 91<!--c:test_plan_R_3m/numerical_critical_pocket_mm_double_tension;0;--> mm (3.6<!--c:test_plan_R_3m/numerical_critical_pocket_mm_double_tension;1;in--> in) at 40 kN. The usual check says none ever runs: the pull at 20 kN is 0.13<!--c:test_plan_R_3m/radial_pull_mpa;2;--> MPa.
Redo the numbers with the G you measure.

**The idea is wrong if** length makes no clear difference, if doubling the tension does not shorten the
running length by roughly 35<!--c:test_plan_R_3m/length_drop_on_doubling_tension;pct0;-->%, or if a spot twice the length worked out from the measured G sits still.

## 7. What this leaves out

Fatigue, creep of the adhesive, heat, moisture, corrosion, fire, concrete that is weak at the skin,
uneven tension at cracks, and whether a loose spot forms at all. A curved soffit also changes the beam:
in one program bare beams hollowed 50 mm per meter lost 12% (KNOWN: Saud and Habra 2025). Two papers most likely to
hold an earlier or better theory could not be opened (Porter and others 2003; Yuan and Li 2010). See SOURCES.md.

## Run it

    python3 model.py --check      about 20 seconds
    python3 test_study.py         about 30 seconds
