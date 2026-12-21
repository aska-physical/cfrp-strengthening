# Audit: what each check does and does not show

## The unit tests, tests/test_track1.py

They show the checker reproduces ten numbers printed in one published
worked example, inside stated tolerances, and that the beam passes six
design checks and fails one, service concrete stress. Two cap tests call the debonding
strain formula directly, one on a synthetic input to show the 0.9 cap
is applied, and one on the Track 1 input to show it is not applied when
the formula stays under it. No test runs the full solve on a beam where
the cap binds. They also run one internal
variant, heavy steel on the same beam, only to show the solver's
concrete crushing path balances forces. That variant is not a published
result. On that path the checker uses the Whitney block, and a test pins
the block factors and phi.

They do not show the checker is correct on other sections, other
concrete strengths, compression steel, T-beams, or continuous beams.
None of those have a test set yet.

## The result replay, results/track-1-flexure/verify.py

It shows the numbers in the result certificate replay from the input
file with the locked checker, and that the ten printed values still
match. Locked means the replay compares the checker's hash with the
hash recorded in the track file, and fails on any difference, in replay
and in certificate writing alike. The replay keeps two verdicts apart. RESULT says whether the numbers replay.
DESIGN says whether the beam meets every limit checked. This beam's
design verdict is FAIL, on service concrete stress. That one failure is
named in verify.py and recorded in the certificate. Any other failing
check, or that check starting to pass, stops both replay and writing. It does not
re-derive the ACI method, and it does not check the input file against
the publisher copy. That check is a human obligation, listed in the
track file.

## The design checks inside the checker

Each check compares one computed value with one code limit, for the
input beam only. The sources differ by check, and the result's PROOF.md
names them: three from ACI 440.2R-17, minimum steel from ACI 318, the
strengthening limit from ACI 440.2R-17 Eq. (9.2), which with no snow
load is the same combination as ACI 562-16 Section 5.5.2, the section
the example cites. A pass
means the arithmetic, as the checker implements it, is satisfied for
those inputs. It is not a design approval, not a field instruction, and
not a substitute for the engineer of record.

## Known weak points, stated

- The service steel stress depends on the worked example's closed form,
  which carries the initial soffit strain on the FRP force. A plain
  transformed section gives a lower, wrong-for-this-method value. The
  failed attempt is logged in the track file.
- Tolerances in expected.json are half the precision the example
  prints, value by value, with one stated exception. For the cracked
  section factor k, the checker computes 0.37080 from unrounded ratios
  and the example prints 0.3709. The reason given in expected.json,
  rounded intermediates in the example, is CONJECTURE: rounding all four
  ratios gives 0.3709, but rounding only the steel ratio, the one
  intermediate the track file records, gives 0.3707. The k tolerance is
  0.001, written in the file itself; kd's tolerance of 0.005 in already
  binds k more tightly, because kd = k d. Every other value matches
  inside its half precision.
- None of the ten matched values depends on the strengthened-section
  solve: not on the converged neutral axis, the stress block, the FRP
  reduction factor psi_f, phi, or Mn. While debonding controls, the
  effective FRP stress is Ef times efd at any depth. The match does not
  exercise that part of the checker. See #11.
- The service stresses fs,s and ff,s match the printed values only with
  the example's initial soffit strain, 0.0013, taken as an input. Derived
  by the cracked-section method from the recorded dead load, it is about
  0.00125, and ff,s then falls outside its tolerance. See #11.
- The strengthened design strength, 481.7 kip-ft, is checker output. No
  printed value for it has been read yet. See the result's PROOF.md.
- The two routes to the service concrete stress disagree. Strain
  compatibility, which the checker uses, gives 3.38 ksi. Force
  equilibrium gives 3.09 ksi. Both exceed the Section 10.2.8 limit,
  0.60 f'c = 2.40 ksi. See #4.
- The factor 0.60 rests on published secondary material, listed in
  NOTICE, not on the guide text.

The earlier checker had seven known defects that could overstate strength
or pass a beam that should fail (#4 items 2, 3, 4 and 7, #8 items 1 to 3).
The current checker addresses each one: the Whitney block in crushing, a
strain-compatible existing section, 1.4D, a root and balance check, a
substrate strength gate, the sustained live load factor, and input
validation. Two of them depend on the input saying so. Pull-off strength
is checked only when it is given, and the 1.0 live load factor applies
only when the live load is marked as sustained. The printed output lists
missing pull-off strength as NOT CHECKED.

Validation cannot catch a wrong unit that stays inside the allowed range.
A 0.08 in ply entered as 2.03 (millimetres) is accepted. On the beam in #8
item 3 it now fails, but only through the service concrete stress check.

A PASS is still a calculation aid on one published method. It is not a
design approval.
