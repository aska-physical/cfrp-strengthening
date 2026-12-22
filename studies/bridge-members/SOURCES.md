# Sources and prior art

How each source was read is recorded in data.json under "sources". Files were read as text and page images. Nothing was copied beyond short facts and numbers.

## What is used from each source

| Key in data.json | Used for |
|---|---|
| ncdot | AASHTO2 and AASHTO3 girders, carbon strain at failure, corner-held shear repair pair, one fatigue girder |
| elsafty | PS-1 to PS-10, wrap spacing, strand formula, deflections, three fatigue girders |
| cait, liesen | CAIT tests 1 and 3, copy of the NCHRP table |
| modot | G02, G03, G04, G07, G08, G14, the 33 percent limit. This is the full final report |
| nchrp307 | Strand-loss limits, second-hand |
| fdot | Two bare-girder checks (one girder repaired, or several), three-layer cap, 0.85 factor, wrap spacing. January 2016 and January 2018 editions read; look for a newer one before use |
| fdot_bc354 | Four more repaired girders, percent of undamaged strength only |
| empa, empa_journal, wang | Crack tests |
| empa_mode1, empa_clamp | Prior art, abstracts only |
| cnr | End shear and peel (Eqs. 4.6 to 4.22), closure rule and thresholds (section 7.3) |
| guo | Fracture energy, expansion, debonding loads |
| tavak | Galvanic currents |
| ghafoori2016 | Beam fatigue lives, second-hand |
| ucd, dapped, utah, bdm169, pitt, ynu, ku, izadi | Member table |
| foulk, castlewood | Field records |
| hong, al_cfrp_eis, pzt_steel | Electrode idea and its neighbors |

ACI 440.2R supplies the debonding strain formula. It is cited, not copied.

## Methods that are not ours

- Strain compatibility for prestressed sections: standard practice.
- Concrete curve: Popovics (1973), with constants by Thorenfeldt and others and by Collins and Mitchell.
- Strand curve: Ramberg and Osgood (1943), and the PCI design formula.
- K for a center crack with the secant width factor: Feddersen (1966).
- Counting only the tension part of the cycle, and prestressing carbon to get below the threshold: Hosseini, Ghafoori and Motavalli (Empa), and CNR-DT 202 section 7.3.3. Hosseini and others (Composite Structures 178, 2017, abstract read) give a model for the prestress needed to stop a crack; our ceiling may already be in it.
- Plate-end energy: ordinary fracture mechanics of bonded plates. That warming lowers the plate-end debonding load of a plate in tension, and cooling raises it, is in Guo's Hong Kong Polytechnic thesis (abstract read): https://theses.lib.polyu.edu.hk/handle/200/12238
- Warm glue on steel beams: Stratford and Bisby, J. Composites for Construction 16(3), 2012 (abstract read), found slip above about 40 C. Our energy table stops at 45 C and does not cover it.

These classic references are named from general knowledge and were not reopened for this study.

## Prior art to respect

| Idea | Who | Reference |
|---|---|---|
| Carbon band anchored at both ends on a steel girder, then pushed away from the steel to tension it | Motavalli, Ghafoori; S&P Clever Reinforcement Company | EP 2997197, priority May 14, 2013. Claims 1 to 4 read in machine translation. Google Patents shows it as granted |
| Swiss priority patent for the same | S&P Clever Reinforcement Company | CH 706630. Did not open. Earlier notes list it as ceased |
| Friction clamps with hard toothed plates for unbonded carbon | Hosseini, Ghafoori, Motavalli, Nussbaumer, Al-Mahaidi, Terrasi | SMAR 2017 paper 67 |
| Memory-alloy strip with carbon patch, no jacks | Wang, Su, Jiang, Li, Motavalli, Ghafoori | 2024, doi 10.1016/j.conbuildmat.2024.137690 |
| Hold-down strips at the web to flange corner, as part of a shear repair | Rizkalla, Rosenboom and others | NCDOT 2006-10 |
| Clamped tensioned carbon on a riveted railway bridge (Münchenstein) | Ghafoori, Motavalli, Prinz, Nussbaumer and others | EPFL record 184026, abstract read |
| Bars glued in drilled web holes for shear | Earlier embedded-bar researchers; Kunnath and others | CA 25-3303 |
| Sheet end anchored in a groove | Khalifa, Nanni and others; Huang and Nanni | CIES 99-15 |
| Composite anchor bonded in a slot over the strip | Hemphill; Garland Industries | US 9,194,140 B2, from earlier notes, not read here |
| Wedge anchor for FRP plate | Al-Mayah | US 11,326,347 B2, from earlier notes, not read here |
| Cast fiber and epoxy block at a web gap | Bun, Bonet, Matamoros, Bennett, Li, Rolfe | KU-11-5 |
| Soft polyurea layer under carbon on steel | Wakabayashi, Miyashita, Okuyama and others | cited in the Yokohama paper |
| Carbon sheet as electrode for bond checks on concrete | Hong and Harichandran | doi 10.1061/(ASCE)1090-0268(2005)9:6(515) |
| Impedance of an aluminum to carbon glued joint before and after corrosion | authors in the paper | Materials Transactions 63(8), 2022 |
| Impedance checks of carbon plate on a steel beam with piezoelectric patches | authors in the paper | Sensors 19(10), 2296, 2019 |

No freedom-to-operate search was done. Ask a patent attorney before building any anchored or tensioned system.

## Searches behind "not found"

"Not found" in this study means not found in these places: the sources above and their reference lists, and web searches (standard, December 2026) on repaired prestressed girders and bare-girder load rules, on unbonded tensioned carbon and field uses, on plate-end energy and temperature, on carbon plate bond checks by impedance on steel, on fatigue of steel beams with high-modulus plates, and on the Castlewood Canyon inspection. It never means new.

## Sources that did not open

- The US DOT repository (Castlewood Canyon 2013, Horsetail Creek, the MoDOT summary, the first edition of KU-11-5) refused automated reading. The Kansas and MoDOT reports were read from their universities' repositories instead.
- NCHRP 20-07/307 at TRB: connection failed, tried twice.
- FDOT BC354-55 full report (only the summary opened).
- The AASHTO guide for bonded FRP on concrete bridge elements (2nd edition, 2023). It has its own rule for the bare member. Check it; we could not.
- EPFL repository (Ghafoori 2015 and 2016) and the Michigan State thesis by Hong: robot check.
- The secure address for CAIT-UTC-035 gave a robot check. The plain http address on the same site served the report.
