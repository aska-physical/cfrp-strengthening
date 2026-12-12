# Flexure, debonding and the balanced strip width

**VERIFIED for this numerical study.** For a 50 mm strip and 2,100 mm² of
steel, the first false pass at 400 kN·m occurs at **13 plies** if the
intermediate-crack (IC) check is dropped. At **35 plies**, the same omission
changes the prediction from debonding before steel yield to tension-controlled
crushing. A separate full-width sweep first crushes before yield at **26 plies**.

This is an analytical stress test of selected ACI 440.2R-17 flexural checks.
The synthetic SI sections deliberately include extreme amounts of reinforcement.
They are independent of the locked customary-unit example. Acceptance certifies
the stated equations, **including failing cases**. It gives no approval for
construction. Substrate condition, pull-off, development, load history, service,
creep, shear, fire, detailing and product qualification need separate evaluation.
[ACI PRC-440.2-23 supersedes the 2017 guide](https://www.concrete.org/Portals/0/Files/PDF/Previews/440.2-23_preview.pdf).

## Replay

Run here with Python 3 and a C11 compiler supporting signed 128-bit integers
and checked arithmetic builtins.

~~~sh
sha256sum -c SHA256SUMS
python3 -I -B verify.py --generate | cmp - cert.txt
python3 -I -B verify.py cert.txt
gcc -std=c11 -O3 -Wall -Wextra -Werror verify.c -o /tmp/verify-flexure
/tmp/verify-flexure --self-test
/tmp/verify-flexure cert.txt
python3 -I -B test.py
~~~

The test runs both verifiers on the same valid and corrupted bytes. It checks
three identical stdout replays, four isolated Python modes, optimized C and
C with address and undefined-behavior sanitizers. A rejection counts only with status 1,
empty stdout and the specified diagnostic. The mutation set includes
a consistent no-IC solution substituted under a bonded label. The manifest checks the
bytes against recorded hashes. Trust in those hashes requires a trusted
copy of the commit.

## What is being solved

**KNOWN method.** See [sources](NOTICE), ACI 440.2R-17 Eq. 10.1.1,
§§10.2.5–10.2.7 and 10.2.10, and the parabolic block in the
[repository checker](../../src/flexure440.py). Variables below use N, mm,
MPa and **per mille** for strains $e=1000\varepsilon$.

| Input | Value |
|---|---|
| Width $b$, steel depth $d$, FRP depth $H$ | 340, 500, 550 mm |
| $f'_c$, $E_c$ | $483/17$, 19,320 MPa |
| $E_s=E_f$, $f_y$ | 200,000 and 400 MPa |
| Initial substrate strain $i$, crushing strain | 0.5 and 3 per mille |
| Design rupture strain, ply thickness | 10 per mille and 0.2 mm |
| Variables | ply count $n$, strip width $w$, steel area $A_s$ |

In dimensionless strain the SI rule is
$\varepsilon_{fd}=\min(0.41\sqrt{f'_c/(n E_f t_f)},0.9\varepsilon_{fu})$.
In per mille the raw limit is $r=410\sqrt{f'_c/(n E_f t_f)}$. The usable limit
$L=\min(r,9)$ includes the 90% cap. For all fixed cases, $r^2=811923/(6800n)$.
The integer $k$ must satisfy
$6800n k^2 < 811923(10^8)^2 < 6800n(k+1)^2$.
Thus $r$ lies strictly between $k/10^8$ and $(k+1)/10^8$.
The supplied cases have no exact grid tie. The 90% cap binds at $n=1$
and IC governs the limit from $n=2$. Crushing can preempt either.

For a neutral axis above the steel ($0<c<d$), compatibility gives

$$f=\min(L,3(H-c)/c-i),\qquad s=(f+i)(d-c)/(H-c),\qquad
e_c=(f+i)c/(H-c).$$

Here $f,s$ are FRP and steel **strains**. At equilibrium

$$C=9660c\,q=T_s+T_f,\qquad
T_s=200 A_s\min(s,2),\qquad T_f=40nwf.$$

Only the steel **stress** saturates. For $e_c<3$, put
$x=e_c/(1700 f'_c/E_c)=2e_c/5$,
$q=x-x^2/3$ and $\beta=(4-x)/(6-2x)$.
At crushing use $\beta=0.85-0.05(f'_c-28)/7=72/85$ and $q=0.85\beta=18/25$.
The eccentric concrete resultant acts at $z=\beta c/2$ from the top.

$$\phi=\frac{13}{20}+\frac{\min(5,\max(2,s))-2}{12},\qquad
\phi M_n=\phi[T_s(d-z)+0.85T_f(H-z)].$$

The 0.85 reduction on the FRP moment enters **after** equilibrium.
The moment formula gives N·mm. The certificate reports N·m.

## Why the root brackets work

**PROVEN for these inputs.** The unusual concrete constants make the two
force laws meet exactly. At $e_c=3$, $x=6/5$ and $x-x^2/3=18/25$.
This removes a potential spurious sign change at a stress-block jump.
Other materials need their own continuity or branch analysis.

On the FRP-limited branch let $u=H-c$, $p=2(L+i)/5$ and $x=pc/u$.
Multiplying the residual by $3u^2$ gives a cubic

$$9660 c[3pcu-p^2c^2]-3u^2(T_s+40nwL).$$

Here $uT_s=200A_s\min(2u,(L+i)(d-c))$. On the crushing branch,
multiplication by $c$ gives the quadratic

$$\frac{34776}{5}c^2-200 A_s\min(2c,3(d-c))-40nw(1650-7c/2).$$

Both cleared factors are positive. For the certified domain $0<c\le400$,
the FRP stays in tension. On the limited branch $x$ increases with $c$
and $q$ increases on $0<x\le6/5$. Compression grows strictly on both
branches. Both tensile strains are nonincreasing with depth. The continuous
residual therefore has at most one zero. Python proposes a grid cell by
bisection. C checks the cleared polynomials without solving for the root.

Both implementations require the **whole** depth and cap box to lie on
one branch. For the left sign they compare maximum compression to minimum
tension at the left endpoint, reversing the bounds at the right endpoint.
They require strict opposite signs or an exact singleton root. Strains
are nonincreasing with depth and increase weakly with the cap. Within a branch the
centroid increases with depth and weakly with the cap. Each verifier rounds
outward, using the larger centroid for the lower moment. Any unresolved
yield, tension-control or demand decision fails verification.

## Finite counterexamples and switchovers

**VERIFIED.** Each integer search starts at one and includes every smaller
positive ply count. The control drops only IC and retains $L=9$.
These are minima within the specified families.

| $w$, $A_s$ | Event | Adjacent witnesses |
|---|---|---|
| 50, 2100 | leaves tension control | $n=4$ has $\phi=0.90$, $n=5$ has $0.875674\le\phi\le0.875675$ |
| 50, 2100 | first false pass | $n=12$ control upper bound 399747, $n=13$ control 403564–403568 versus bonded 293986–293988 N·m |
| 50, 2100 | debonds before yield | $n=34$ has $s\ge2.023821$, $n=35$ has $s\le1.999818$ while the control has $s\ge5.400866$ |
| 340, 3500 | crushes before yield | $n=25$ has $s\ge2.008297$, $n=26$ has $s\le1.986321$ |
| 25, 3247 | exact upper transition | $n=1$, $c=187.5$, $s=5$, $\phi=0.90$ |
| 27, 5211 | exact lower transition | $n=1$, $c=300$, $s=2$, $\phi=0.65$ |

The last two rows also test steel areas 1 mm² above and below each value. Steel can yield
in the transition region without reaching tension control. A one-ply
20 mm strip reaches $f=9$ under the bonded rule. Only a separate ideal
load-transfer comparison with both design caps removed reaches rupture
at $f=10$. No anchorage performance is inferred.

## Why a cusp exists and what it optimizes

**PROVEN under the stated objective.** Hold $n=2$ and $A_s=2100$ fixed.
Let $r=\sqrt{811923/13600}$. At the common limit $f=r$, $e_c=3$,
the steel is already tension-controlled. The unique balanced solution is

$$c_*=\frac{1650}{7/2+r},\qquad
w_*=\frac{(34776/5)c_*-840000}{80r},\qquad
\rho_f^*=\frac{nt_fw_*}{bd}=\frac{w_*}{425000}.$$

The first certificate row encloses $w_*$ in **(294.79842, 294.79844) mm**
and $\rho_f^*$ in **(0.0006936433, 0.0006936434)**. Width decreases with the
assumed cap in this formula, so rational endpoint substitution suffices.

Why balance the limits? For the objective
$U(w)=\min(e_c/3,f/r)$, the best possible value is one.
Increasing $w$ at fixed $c$ adds tension. The unique equilibrium therefore
moves deeper. Left of $w_*$, the FRP is at its limit and $e_c$ increases.
Right of it, concrete is at its limit and $f$ decreases. The one-sided
slopes have opposite signs, giving a unique cusp maximum for $U$.

**A strength optimum would be a different claim.** Even though the force
matches, $\beta$ changes from $7/9$ to $72/85$ at crushing. The resultant
moves down by $53c_*/1530$. This idealization causes a jump in the predicted
moment. At widths 294, 295 and 340 mm the certified moments are respectively
403329–403330, 398964–398968 and 405798–405801 N·m. The left limit at
balance is also below the 340 mm result. Substituting $c_*>146$ and
$T_f<183000$ into the left-hand expression gives an upper bound of
$0.9[840000(500-7(146)/18)+0.85(183000)(550-7(146)/18)]/1000 = 404124.645$ N·m.
Changing thickness instead of width changes $r$ itself.

## Why stronger fiber can still debond

1. **Section.** A flexural crack opens while the laminate bridges it.
   The change in laminate tension must pass through the bond. A tensile
   coupon measures a different failure mechanism.
2. **Interface.** Per unit width the axial stiffness is $K=nE_ft_f$.
   A force change requires interfacial traction, $|d(K\varepsilon)/dx|=|\tau|$.
   Bond slip concentrates that transfer near cracks. Increasing coupon
   rupture stress alone leaves the traction–slip law unchanged.
3. **Energy.** For a long strip, rigid substrate, one loaded end and
   pure shear, let $u$ be slip. Multiplying $Ku''=\tau(u)$ by $u'$ and
   integrating from the unstressed end gives
   $K\varepsilon^2/2=\int_0^u\tau(v)\,dv$. The total work of separation
   per area is $G_c$. At complete separation this idealization gives

$$\varepsilon_{\rm bond}=\sqrt{2G_c/K},\qquad
T_{\rm bond}/w=\sqrt{2G_cK}.$$

4. **Scaling.** At fixed $G_c$, quadrupling thickness halves usable strain
   and doubles transferable force per width. The SI empirical IC expression
   has the same exponents. Its implied energy scale is
   $0.41^2 f'_c/2$ in N/mm with the coefficient carrying SI calibration.
   It does not measure $G_c$. At 35 plies the empirical bound uses less
   than 18.5% of design rupture strain. Thin strips can instead hit the
   90% cap. Neighboring crack forces, short development, substrate
   compliance and mixed-mode peel can change the energy balance.

## File contract

The single fixed certificate uses canonical ASCII decimal integers, a single
space between fields and LF after every row. Each verifier accepts one or
more paths, exits 0 on full verification and 1 on rejection.

- Row 1 has tag 0, ply count 2, steel area 2100, policy 0, width bounds
  in $10^{-5}$ mm and ratio bounds in $10^{-10}$.
- Each remaining row gives $n,w,A_s$, policy, raw $k$, mode, then lower
  and upper bounds for $c$ (µm), $f,s$ (each in $10^{-6}$ per mille),
  $\phi$ (millionths) and design moment (N·m). The last three bits are
  $s\ge2$, $s\ge5$ and $\phi M_n\ge400000$ N·m.
- Policies 0, 1 and 2 mean bonded, omit IC only, and ideal tensile control.
  Modes 1 through 4 mean IC, 90% cap, rupture and crushing.
- The 107 rows comprise 35 bonded/control pairs, 26 full-width sections,
  three widths around and beyond balance, two steel triplets and the
  two rupture comparison cases, in the order in `cases()`.
