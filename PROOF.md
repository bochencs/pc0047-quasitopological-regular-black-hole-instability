# Unbounded inner curvature from two smooth radiation streams in quasi-topological collapse

## 1. Result

An arbitrarily weak incident tail and an arbitrarily weak outgoing pulse can drive the Kretschmann scalar above **every** fixed bound in the black-hole interior, while the mass function and areal radius at the observation points converge to finite positive limits. The key is to follow the **beginning** of the outgoing pulse. Its local luminosity there can be large enough after blueshift to force curvature growth, with its integrated effect on the mass still small. This separates two quantities that a bound on the static core curvature cannot control simultaneously.

Two crossing fluxes are the classical mechanism of Poisson and Israel [5]. Brady, Núñez and Sinha [10] already showed that curvature can diverge at bounded mass in perturbed Reissner–Nordström–de Sitter spacetime. In the higher-curvature setting, calculations with colliding shells [6] raise issues of both scale and junction conditions [7,4]. The generalized Ori model [8] also leaves the effect of continuous fluxes open. Geodesic incompleteness under a trapped-surface hypothesis [9] does not by itself force curvature growth. We solve for the geometry of two smooth fluxes and obtain a scalar lower bound from the mixed spacetime curvature, at points chosen before any large change of the mass function is needed.

Here is the instability theorem. Set \(D=n+2\), \(n\ge2\), and use the asymptotically flat spherical quasi-topological equations specified in §2, including their four-dimensional non-polynomial realization. Write the vacuum function as
\[
 F(r,m)=1-r^2 h^{-1}(2m/r^{n+1}).
\]
Use the positive branch with \(h(0)=0,\ h'(0)=1,\ h'>0\), smooth on \(0\le\psi<\ell^{-2}\), diverging to positive infinity at its upper endpoint. We take \(h\) analytic on the interior of this interval, as for the convergent towers. Only smooth local invertibility along the construction is needed when the horizons are simple.

**Theorem.** Consider a collapse with a contracting timelike surface and vacuum exterior of mass parameter \(M>0\), after the surface has entered an open trapped band \(F(r,M)<0\). Fix a slice as constructed in §4 with a vacuum annulus in that band exterior to the matter. There are arbitrarily small perturbations of the data on this slice by two separately conserved, minimally coupled, smooth radial null dusts with the following properties.

1. The outgoing luminosity has compact support in the annulus. The incoming luminosity in advanced time \(v\) is integrable with a positive power-law tail. Both can be made small in every fixed finite derivative order, with the geometry unchanged near the collapsing matter and with asymptotically flat falloff at the outer end.
2. In the future development of the exterior data there are smooth, trapped points \(P_V\) with \(v=V\) arbitrarily large. Along these points the Kretschmann scalar tends to positive infinity, while
   \[
   r(P_V)\longrightarrow r_-,\qquad m(P_V)\longrightarrow M_f.
   \]
   Here \(M_f\) is the final exterior mass parameter and \(r_-\) is the inner boundary of its trapped band containing the starting radius of the pulse. It is a simple zero, selected by arbitrarily small changes of the incident energy if necessary. The leading outgoing ray approaches this boundary in finite affine length. The transverse affine separation of \(P_V\) from that ray tends to zero in a parallel frame.
3. The divergence holds for every nonzero smooth nonnegative outgoing profile as above and every sufficiently small smooth incoming profile with an integrable positive power-law tail, whenever the leading ray starts trapped and the indicated final root is simple. There is no restriction on the order of vanishing at the front or a correlation of pulse shapes. For simple background horizons the two amplitudes can vary independently in a sufficiently small positive interval.

The statement applies in particular to the dust stars and the timelike shell exteriors discussed in §4. A construction starting on an untrapped slice is also given there. The result uses the explicit instability alternative. It excludes stability as a regular end state under the allowed perturbations. It does not assert blow-up along every outgoing ray, a divergent mass, a density theorem in the unrestricted space of nonspherical data, or ill-posedness of any particular evolution gauge. Even an evolution that is well posed without spherical symmetry and respects the stated spherical equations cannot make the regular outcome stable in a neighborhood containing these data.

## 2. Equations and matter

Write \(ds^2=\gamma_{ab}dx^a dx^b+r^2d\Omega_n^2\), with \(a,b\) base indices in this section, \(D_a\) the covariant derivative of \(\gamma\), \(H_{ab}=D_a D_b r,\ X=|Dr|^2,\ \psi=(1-X)/r^2\), and
\[
 Q(r,X)=r^{n+1}h(\psi), \qquad B=-Q_X=r^{n-1}h'(\psi).
\]
A subscript on a function of two arguments means partial differentiation holding its other argument fixed. The exact spherical metric equations are
\[
 \mathcal E_{ab}=\frac n{r^n}
 \left[B(\gamma_{ab}\Box r-H_{ab})-\tfrac12 Q_r\gamma_{ab}\right]
 = 8\pi G\,T_{ab}. \tag{1}
\]
The angular equation follows from covariant conservation when \(dr\ne0\). These are the equations of the spherical reductions of the collapse models [1–4]. We recall the derivation to specify the dynamics even at a horizon.

With the unit sphere area factored out, the reduced gravitational action is \(n/(16\pi G)\) times the integral with volume form \(d\mathrm{vol}_\gamma\) of
\[
 Q_r-2A_r\Box r + A\mathcal R
        -2 A_X\big((\Box r)^2-H_{ab}H^{ab}\big),\qquad A_r=-Q_X ,
\]
where \(\mathcal R\) is the scalar curvature of the base. The relation for \(A\) allows a smooth primitive locally. On \(X\ne0\), put \(Y^a=D^ar\,\Box r-H^a{}_b D^br\) and \(J=(\Box r)^2-H_{ab}H^{ab}\). Commuting derivatives in two dimensions gives \(D_aY^a=J-\mathcal R X/2\). The two-by-two characteristic identity for \(H^a{}_b\) gives \(D_a X\, Y^a=XJ\). Integrating the divergence term in \(A\mathcal R\) by parts thus reduces the integrand modulo a divergence to
\[
 Q_r+ (Q_X/X)D^a r\,D_a X .
\]
Indeed the \(J\) terms cancel, leaving \(2A_r D_a r\,Y^a/X\) in addition to the first two terms of the original integrand. Varying the inverse metric with \(r\) fixed and integrating the derivative of \(\delta X\) by parts gives the coefficient
\[
 -\tfrac12\gamma_{ab}Q_r+\frac{Q_X}{X}
 \left[r_{(a}X_{b)}-r_a r_b\Box r
       -\tfrac12\gamma_{ab}D^c r\,D_c X\right].
\]
Here \(r_a=D_a r,\ X_a=D_a X\). In a frame with one axis along \(Dr\), the bracket is \(X(H_{ab}-\gamma_{ab}\Box r)\), proving (1). The resulting identity is smooth at \(X=0\) by the original integrand and continuity in the metric and radius jets.

Diffeomorphism invariance on the base, or the divergence in the warped product, gives
\[
 D^a(r^n\mathcal E_{ab})=r^{n-1}r_b\,g^{ij}\mathcal E_{ij}
\]
with \(i,j\) angular. The same formula holds for conserved matter. The mixed angular components vanish by symmetry and the angular block is a multiple of the angular metric. Thus (1) suffices wherever \(dr\ne0\).

In four dimensions the defining spherical reduction uses the regular spherical limit of the non-polynomial densities, as in [2, Eqs. (13)–(27), (33)–(34)]. The reduced couplings give \(h(\psi)=\psi+\sum_{p\ge2}(2-p)\alpha_p\psi^p\). In higher dimensions the coefficient is \((D-2p)\alpha_p/(D-2)\) in the normalization of [4]. All calculations below are inside the branch of this reduction. In particular no analytic continuation beyond a pole of \(h\) is being used.

The order of reduction and variation matters because the raw rational expressions may have zero denominators even on the background, and in a dynamical region a Weyl invariant can pass through zero. The regular spherical limit is used everywhere, before variation. At spherical metrics where the full action admits first variation, its rotation invariance equates that variation to its value on the rotation average of the perturbation, which is spherical. This proves agreement with the spherical equations for any differentiable realization with the prescribed restriction. Equivalently, any continuous covariant field tensor agreeing with the reduction on the dense set of ordinary spherical jets agrees on its closure. For the rational densities the excluded denominators are polynomials in spherical curvature components and are not identically zero on general spherical jets. For example in the notation of [2, Eqs. (7)–(12)], with traceless Ricci eigenvalues \(-\Theta\pm b,\Theta,\Theta\), contraction with the Weyl sectional components \(\Omega/2,\Omega/2,-\Omega/4\) (the last fourfold) gives the common denominator \(-9\Omega^3 b^2\). The base scalar curvature and the trace-free base Hessian can be freely varied at a point to make both factors nonzero. The tower on the spherical sector converges locally with its differentiated series for the models below. This argument makes no claim about existence of a differentiable action on a whole nonspherical neighborhood.

Define \(2m=Q(r,X)\), so that \(X=F(r,m)\). Below we use \(B=B(r,m)\) evaluated at \(X=F(r,m)\). Implicit differentiation gives
\[
 F_m=-2/B,\qquad F_r=Q_r/B . \tag{2}
\]
For two radial streams use
\[
 \gamma=-2a\,du\,dv,\quad a>0,\qquad
 T=\frac{n}{8\pi G\,r^n}\big(g(u)\,du^2+j(v)\,dv^2\big),\quad g,j\ge0. \tag{3}
\]
Both coordinates increase toward the future along timelike curves. The functions \(g,j\) denote luminosities. Each null gradient generates affinely parametrized geodesics by differentiation of its eikonal equation. The divergence of \(r^{-n}g(u)\nabla u\) vanishes since the volume density contains \(ar^n\) and \(\nabla u=-a^{-1}\partial_v\). The other stream has the analogous property. Hence this is conserved, positive-energy matter satisfying its own transport equations throughout the interaction. The base trace vanishes, so (1) is equivalent to
\[
 \Box r=F_r,\qquad H_{uu}=-g/B,\quad H_{vv}=-j/B,\quad H_{uv}=-aF_r/2 . \tag{4}
\]

## 3. A characteristic system without division by the horizon function

Normalize \(v\) by the exterior ingoing Eddington–Finkelstein coordinate ahead of the outgoing pulse and \(u\) by \(r(u,0)=R-u\) across the pulse. Let \(u=0\) be the first point of its support. Define
\[
 L=-r_u>0,\qquad k=\frac{a}{2L}>0.
\]
Then \(X=-2r_u r_v/a=F\) implies \(r_v=kF\). The only nonzero base Christoffel symbols are \(\Gamma^u_{uu}=a_u/a,\ \Gamma^v_{vv}=a_v/a\). The \(uv\) and \(uu\) equations in (4) give \(L_v=kLF_r\) and \(L k_u/k=-g/B\). Substitution in \(H_{vv}\) leaves \(kF_m m_v=-j/B\). Differentiating \(r_v=kF\) in \(u\) and using \(r_{uv}=-L_v\) gives the last constraint below. Thus the evolution and constraints read
\[
 \begin{aligned}
 r_v&=kF,\qquad L_v=kLF_r,\qquad m_v=j/(2k),\\
 k(u,v)&=\tfrac12\exp\!\left(-\int_0^u
           \frac{g(s)}{B(r(s,v),m(s,v)) L(s,v)}\,ds\right).
 \end{aligned} \tag{5}
\]
\[
 r_u=-L,\qquad m_u=-gF/(2L). \tag{6}
\]
The normalization \(k(0,v)=1/2\) follows also by changing variables from \(u,v\) to \(r,v\), where the base metric is \(4k\,dr\,dv-4k^2 F\,dv^2\). For \(u<0\) with \(g=0\), (5)–(6) give precisely
\[
 \gamma=2\,dr\,dv-F(r,m_0(v))\,dv^2,\qquad
 m_0(v)=m(0,0)+\int_0^v j(t)\,dt . \tag{7}
\]

Conversely, solve (5) with (6) imposed only at \(v=0\). Let \(C=r_u+L,\ E=m_u+gF/(2L)\). One obtains
\[
 \begin{aligned}
 E_v&=-\frac{j k_u}{2k^2}
       +\frac g{2L}\left(kF_rF+F_m\frac j{2k}-FkF_r\right)=0,\\
 C_v&=k_u F+kF_r r_u+kF_m m_u+kLF_r=kF_r C+kF_m E.
 \end{aligned}
\]
Both constraints propagate. This proves all of (4), including the identity defining \(m\), and \(r_u<0\) makes the angular equation automatic. No null-shell junction conditions occur.

For completeness, on a fixed compact \(u\)-interval \([0,d]\) the three evolved functions form an ordinary differential equation in \(C([0,d])^3\). On a compact range in \(r,m,L\) with \(r,m,L,B>0\) in the smooth branch, subtraction of the integrands in (5) gives a uniform Lipschitz constant times \(d\) times the sup norm of the difference. Exponentiation and the remaining operations are locally Lipschitz and \(k\) is bounded below there. On a short \(v\)-interval, integrating (5) thus maps a closed sup-norm ball around the data into itself and is a contraction by taking length less than the reciprocal of the Lipschitz constant. This yields existence and uniqueness, also backwards. A finite endpoint with range in such a compact set is extendible by the same uniform time step, assuming \(j\) smooth there. Smooth data give smooth solutions. In detail, the construction works initially in each \(C^p\). The \(p\)-th \(u\) derivative of the integral in (5) involves derivatives of the unknowns at most of order \(p-1\). The \(p\)-th derivatives in the three evolution equations therefore satisfy linear equations with coefficients and inhomogeneities controlled inductively on every compact time interval where the zeroth order range stays compact. The integrating-factor estimate for the norm precludes derivative blow-up there. The equations supply all \(v\) derivatives. The same argument for differences, starting with the sup-norm estimate, gives continuous dependence in every fixed finite derivative order. Restricting the upper limit \(d\) commutes with evolution by uniqueness and the one-sided integral. This last feature will allow the solution to be constructed on overlapping rectangles of different widths.

## 4. Realization by perturbations of collapse

### 4.1 Backgrounds

Concrete theories with the required branch, in every dimension at issue, are
\[
 h(\psi)=\frac{\psi}{[1-(\ell^2\psi)^q]^{1/q}},\qquad
 F(r,m)=1-\frac{2mr^2}{[r^{q(n+1)}+(2m\ell^2)^q]^{1/q}},
 \quad
 q=\begin{cases}1&D\ \text{odd},\\ D/2&D\ \text{even}.\end{cases} \tag{8}
\]
The binomial series has orders \(1+iq\), \(i=0,1,\ldots\), so the forbidden order \(D/2\) in even dimension is absent. These include the explicit four-dimensional theory of [2, Eqs. (51)–(53)] and the higher-dimensional examples of [3]. The radial function approaches \(1-r^2/\ell^2+O(r^{2+q(n+1)})\) at the origin and \(1-2m/r^{n-1}+o(r^{1-n})\) at large radius. The logarithmic derivative of \(1-F\), multiplied by \(r\), is
\[
 2-(n+1)\frac{r^{q(n+1)}}{r^{q(n+1)}+(2m\ell^2)^q}.
\]
It decreases strictly from \(2\) to \(1-n\), so \(F\) has a unique minimum. At any fixed \(r>\ell\), taking \(m\) large makes \(F<0\), giving two simple horizons. The vacuum curvature is bounded. For example the squared Riemann tensor is
\[
 F_{rr}^2+2n(F_r/r)^2+2n(n-1)((1-F)/r^2)^2 ,
\]
as follows also from §6.

One regular center realization uses the homogeneous dust star. In the interior take
\[
 ds^2=-d\tau^2+b(\tau)^2(d\chi^2+\sin^2\chi\,d\Omega_n^2),
 \quad 0\le\chi\le\chi_b<\pi/2,\qquad s=\sin\chi_b>0 .
\]
Writing \(r=b\sin\chi\), one has \(\psi=(1+\dot b^2)/b^2\), \(H_{\tau\tau}=\ddot b\sin\chi\), \(H_{\tau\chi}=0\), \(H_{\chi\chi}=-r(1+\dot b^2)\). Substitution in (1) gives the dust equations
\[
 h(\psi)=\frac{16\pi G\rho}{n(n+1)}
         =\frac{2M}{(bs)^{n+1}},\qquad
 2h'(\psi)(\ddot b/b-\psi)+(n+1)h(\psi)=0 ,
\]
the latter by differentiation of the first away from a turn and by smooth continuation there. The density satisfies dust conservation and the comoving flow is geodesic. The surface radius \(R_b=bs\) obeys \(\dot R_b^2+F(R_b,M)=1-s^2\). Match to its radial timelike geodesic in the vacuum with energy \(\sqrt{1-s^2}\). The induced metrics coincide, both normal derivatives of \(r\) equal \(\sqrt{1-s^2}\), and the proper-time component of each extrinsic curvature vanishes by geodesic motion. Thus the metric and its first derivatives agree in Gaussian coordinates, with no surface source. The equations hold on the two sides with the ordinary dust density step. In particular (1) has no distributional second derivative at the join, and neither does the angular equation, which involves base curvature and products of second derivatives as in [4, Eq. (17)]. For (8) the two simple turns at \(F=1-s^2\) lie respectively outside the outer and inside the inner horizon. Integration on the contracting branch crosses the trapped band in finite proper time. At either turn \(\ddot R_b=-F_r/2\) gives the smooth reversal. This constructs an unperturbed collapse with a regular bounce.

The subsequent construction uses only the smooth vacuum region outside the contracting surface. It therefore applies unchanged to the timelike shell of [1,2]. To see explicitly that such a surface can enter the band, on the branch with outward normal derivatives positive the timelike shell junction law for flat inside and mass \(M\) outside is
\[
 \mu=R_b^{n-1}\int_{\sqrt{\dot R_b^2+F(R_b,M)}}^{\sqrt{\dot R_b^2+1}}
 h'\!\left(\frac{1+\dot R_b^2-z^2}{R_b^2}\right)dz
 =\int_0^M \frac{dm'}{\sqrt{\dot R_b^2+F(R_b,m')}} .
\]
Here \(\mu=(8\pi G/n)R_b^n\sigma\) is constant for surface rest density \(\sigma\). The first equality is the pressureless timelike matching condition of [2, §IV.3] and [4]. In Gaussian normal distance, the tangential proper-time component of (1) has singular part \(-n B\,\partial_{\rm normal}z/R_b^n\), where \(z\) is the normal derivative of radius and \(X=z^2-\dot R_b^2\). Its primitive in \(z\) gives exactly the integral displayed above when the normal points from flat space to the exterior. The second follows from (2).

We verify that this junction law actually admits a bouncing shell. Write \(x=R_b\), \(F_M(x)=F(x,M)\) and \(y=\dot R_b^2\). Choose the mass in (8) so that
\[
 1<C_*:=\max_{x>0}(1-F_M(x))<4.
\]
This is possible since rescaling \(x=(2M\ell^2)^{1/(n+1)}t\) shows that the maximum is a positive constant times \((2M/\ell^{n-1})^{2/(n+1)}\). For fixed \(x\), \(F(x,m')\) decreases strictly and is convex in \(m'\), by (2) and \(h''\ge0\). Hence
\[
 0\le F(x,m')-F_M(x)\le (1-m'/M)(1-F_M(x)),\qquad 0\le m'\le M.
\]
At \(F_M(x)\le0\), the integral in the junction law decreases strictly from a limiting value at \(y=-F_M(x)\) of at least \(2M/\sqrt{C_*}\) to zero as \(y\) grows. The endpoint singularity is integrable because \(F_m(x,M)<0\).

On each of the two open intervals where \(F_M>0\), define
\[
 S(x)=\int_0^M F(x,m')^{-1/2}\,dm' .
\]
It is analytic there by (8) and local uniform positivity over the compact mass interval. It exceeds \(M\), tends to \(M\) at zero and at large radius by the bounds \(F_M\le F(x,m')\le1\), and extends continuously to each horizon with value at least \(2M/\sqrt{C_*}\). For continuity, the integrand near the horizon is bounded by a constant times \((M-m')^{-1/2}\) by (2). Thus neither analytic branch is constant. Their critical points are isolated and their critical values form a countable set. Choose
\(M<\mu<2M/\sqrt{C_*}\)
outside this set. Starting at each horizon and moving into its adjacent untrapped region, the first crossing of \(S=\mu\) is simple. Between these two crossings the junction integral therefore determines a unique \(y>\max(0,-F_M)\). It is smooth by strict negativity of the integral's \(y\) derivative. At each crossing this derivative is still finite and strictly negative, so \(y\) has a simple zero there. The proper-time integral of \(1/\sqrt y\) is finite at both ends. Solving \(\ddot R_b=y'(R_b)/2\) gives a smooth reversal, preserving the first integral through the turn. Both normal derivatives stay positive, and the angular pressure equation follows by differentiating the conserved shell mass along the motion and by continuity at the turns. This gives a contracting shell from rest outside the outer horizon with a positive minimum radius inside the inner horizon. No collision junction law enters the perturbation argument.

The mass choice in this example only supplies an explicit background. The argument below works on the incoming leg of any of the stated collapse backgrounds with the required trapped annulus.

### 4.2 A fixed spacelike slice and small data

Fix an open vacuum annulus strictly between the collapsing surface and the outer edge of its trapped band. Choose \(R\) inside the annulus and \(d>0\) small with \([R-d,R]\) in the annulus. On \(v=0\) prescribe \(r=R-u,\ L=1\) for \(0\le u\le d\). Take \(g\ge0\) smooth, supported in \([0,d/2]\), nonzero arbitrarily close to \(0\) on the right, and zero on the left. A positive multiple of \(\exp(-1/u-1/(d/2-u))\) on \((0,d/2)\), extended by zero, suffices. Solve
\[
 \frac{d}{du}m(u,0)=-\tfrac12 g(u)F(R-u,m(u,0)),
 \qquad m(d,0)=M. \tag{9}
\]
For small \(g\) this stays near \(M\) by integration on the compact interval. In particular \(F<0\) there and \(m(0,0)<M\). This sign is forced by the trapped constraint and both luminosities are nonnegative. The vacuum collar \(d/2<u\le d\) has its original mass. Take \(j\ge0\) smooth, zero for \(v\le1\), with \(j(v)=\eta(1+v)^{-p}\) for \(v\ge2\), using a smooth nonnegative cutoff, \(\eta>0,\ p>1\). Two-sided comparable tails suffice for the growth argument. For derivative falloff of the data one may use the displayed profile or impose \(|j^{(i)}(v)|\le C_i\eta(1+v)^{-p-i}\) for each order used. The limiting mass
\[
 M_f=m(0,0)+\int_{\mathbb R}j(v)\,dv
\]
can be made arbitrarily close to \(M\), or equal to it if desired when the root is simple.

Here is an explicit passage from the two null data sets to a spacelike perturbation. In a short strip \(v\le0\) solve (5) backwards across the pulse. This strip can be chosen uniformly for small amplitudes by §3. Where \(u>d/2\) in it, \(m=M\), \(k\) depends on \(v\) alone, and \(d\bar v=2k(v)dv\) gives the original vacuum metric \(2\,dr\,d\bar v-F(r,M)d\bar v^2\). Attach that metric and the original collapsing interior here. At \(u=0\) all derivatives match (7) by smoothness of the data extended by \(g=0\) and uniqueness in (5).

In a neighborhood of the pulse take the slice \(v=\lambda(r-R)\) with fixed small \(\lambda>0\). It intersects every pulse ray once, since
\[
 \frac{dv}{du}=\frac{-\lambda L}{1-\lambda kF}<0 .
\]
For small \(\lambda\) it stays in the strip, since \(r,L,kF\) are bounded there. In the metric in \(r,v\) coordinates the radial squared length coefficient is \(4k\lambda(1-kF\lambda)>0\). In the inner vacuum collar continue the graph using \(\bar v\), interpolating its positive slope smoothly to the unperturbed slope while in \(F<0\). An additive constant of \(\bar v\) fixes the value at the inner end of the interpolation. For instance use a fixed smooth cutoff on a smaller common interval of radii in the collar, and integrate the interpolated slope from that inner end. Thus the slice and data can be taken identical to the original ones near and inside the surface. On the outer side use (7), increasing the slope smoothly from \(\lambda\) to \(1\) at large radius. The graph is spacelike since \(F<1\). This constructs the slice simultaneously for the background and perturbations, identifying them by \(r\) in the exterior. The unperturbed graph can be continued through the collapsing material by any spacelike slice agreeing in the collar, for instance one meeting the dust surface orthogonally and extending at constant comoving time. This local adjustment uses the freedom to choose a spacelike slicing in the vacuum annulus.

The data have the prescribed smallness. On compact intervals the constraints, the strip solution, coordinate changes and smooth interpolations converge with all fixed finite derivative orders to their background versions as the amplitudes tend to zero. Near the star or shell the change vanishes. At large radius the difference from the vacuum \(F\) is \(O((\eta+\sup |g|)r^{1-n})\) by (2), with an additional inverse radius per radial derivative along the graph for the chosen tail. The incoming stress is \(O(\eta r^{-n-p})\). These bounds also give small induced metric and extrinsic curvature perturbations in asymptotically Cartesian coordinates, with the latter acquiring one additional inverse radius from differentiation or the angular connection. One may take \(p\) arbitrarily large. The outgoing profile can have fixed support and shape in this construction.

The rectangles below belong to the development from this slice. In the two-stream region past causal curves have nonincreasing \(u,v\), hence the entire part of their past with \(u,v\ge0\) lies in the rectangle used to construct a point. Across \(v=0\) the short strip reaches the spacelike graph. Across \(u=0\) the whole region up to that graph is supplied by (7). More explicitly, outside the leading ray \(r=r_0(v)\), a past continuation with \(v\ge0\) and above the graph stays between \(r_0(v)>0\) and the finite inverse graph radius at that \(v\). It cannot cross back to the inside of the ray, since along future causal curves \(dr/dv\le F/2\) with the ingoing direction at fixed \(v\) pointing to smaller \(r\). As \(v\) decreases to zero these bounds meet at \(R\). A past causal curve with a positive lower limit of \(v\) has a radius limit by the one-sided speed bound on this compact range and an angular limit by the causal inequality \(r^2|d\omega/dv|^2\le F-2\,dr/dv\) and Cauchy–Schwarz. It is therefore extendible unless it reaches the graph. Inside the compact strip or any finite regular rectangle the same conclusion follows by monotonicity of both null coordinates and \(r^2|d\omega|^2\le2a\,du\,dv\). These arguments include radial segments of constant null coordinate.

There is no extra incoming boundary condition. The exterior \(g=0\) fixes \(k=k(v)\) by (5), removable by reparametrizing \(v\), and the tail on the graph fixes (7). For uniqueness from the graph itself one can also work in null coordinates labeled on the graph. In these coordinates (3) fixes \(g,j\) by transport and the graph fixes \(r,L,k,m\) by its first metric data and null normalizations. Integrate the first line of (5) at fixed \(u\) from the graph and integrate \((\log k)_u=-g/(BL)\) at fixed \(v\) from the graph. On short causal triangles the same Lipschitz estimate as in §3 is a contraction for these four integral equations. The graph has strictly decreasing \(v\) as \(u\) increases. A finite subdivision into small null rectangles and triangles on compact past domains gives uniqueness there by iteration. Thus the construction does not require postulating a late-time inner horizon, or continuing the perturbed interior through a bounce or any earlier obstruction elsewhere. In the original asymptotic end large radii outside the final outer root admit escaping outgoing rays by (7). The leading ray stays bounded as shown below, and the outgoing null barrier separates the pulse from this escape region. In fact, at any finite \(v\) after capture, the leading ray lies strictly below the final outer root. An outgoing radial ray launched above that root escapes, since there \(F(r,m_0(v))\ge F(r,M_f)>0\) and \(F(r,M_f)\) tends to one at large radius. Uniqueness for the radial equation orders these rays. No causal curve from the pulse can cross the leading outgoing ray towards the original exterior, since the latter is null and outgoing. Thus the unbounded curvature occurs on the black-hole side relative to the original asymptotic end.

### 4.3 An initially untrapped version

For (8) one can also put the streams on a slice before any trapped round sphere has appeared on that slice. This variant illustrates capture from the outside. Write \(r_+=r_+(M)\) for the simple outer root. Let \(j=\eta J\) with the preceding cutoff profile \(J\) of unit amplitude. Choose \(R=r_++c\eta\) and \(d=c\eta/2\) for a fixed small \(c>0\). Use a fixed smooth nonnegative bump in \(u/d\) with first support at zero and last support at most \(1/2\), multiplied by \(\exp(-1/\eta)\). Formula (9) still applies with \(m(d,0)=M\), now with \(F>0\). The mass offset is smaller than every power of \(\eta\). The strip is regular uniformly since (5) has no divisor \(F\). On a slice as above, taking \(\lambda\) small gives \(r\ge r_++c\eta/3\) through the pulse and into the inner collar. This follows from \(|r(u,v)-(R-u)|\le C|v|\) with \(C\) uniform, and \(v=\lambda(r-R)\). The collar has width comparable to \(d\) since \(L\) stays near one. The smooth changes of slope needed solely to remove the vacuum time reparametrization are smaller than every power even after differentiation of cutoffs scaled by \(d\).

Place the contracting star surface at \(R_b=r_++c\eta/4\). One may use a graph with slope \(1/(2E^2)\) at the horizon in the limit, where \(E=\sqrt{1-s^2}\), choosing \(s\) small. In detail, in the inner vacuum use the slope
\[
 \frac{d\bar v}{dr}=\frac{1}{E(E+\sqrt{E^2-F(r,M)})}
\]
near the surface. This is the radial normal to the infalling surface trajectory, as follows from \(\dot{\bar v}=1/(E+\sqrt{E^2-F})\) and \(n^r=E\). Continue the **same smooth slope function** through the annulus in the \(v\)-coordinate with graph value zero at \(R\), interpolating only the negligible reparametrization change in the vacuum collar. The preceding radius bound still holds since \(kF=O(\eta)\) on the resulting \(O(\eta)\) strip, by smoothness of \(F\) at the root and bounded slope. This slice joins constant comoving time inside. There \(X=1-(1+\dot b^2)\sin^2\chi\) is positive since its surface value is positive. In the vacuum gap and pulse \(F>0\), and in the exterior end one can keep the slope positive and at most one (take \(E^2>1/2\) near one). The first incoming luminosity occurs at \(v>1\), at radii separated from \(r_+\) by a fixed positive distance on the graph, so that the entire initial exterior is untrapped for small \(\eta\). The backgrounds in this version are slices of the same collapse approaching horizon crossing. The preceding fixed-slice construction avoids any varying support or limiting-slice issue.

To verify capture, \(r_0(v)=r(0,v)\) solves \(r_0'=F(r_0,m_0(v))/2,\ r_0(0)=R\). At fixed finite \(v_1>2\), differentiation at \(\eta=0\) gives
\[
 \left.\partial_\eta r_0(v_1)\right|_0
 =e^{\kappa_+ v_1}
 \left[c+\tfrac12 F_m(r_+,M)
     \int_0^{v_1}e^{-\kappa_+ t}\!\int_0^t J(z)\,dz\,dt\right],
 \quad \kappa_+=F_r(r_+,M)/2>0.
\]
The bracket is negative for \(c>0\) sufficiently small by (2). Thus the leading ray enters the trapped band by \(v_1\), as the outer root has moved outwards. No outgoing dust need be created inside an already trapped star.

## 5. The shrinking characteristic rectangles

Let \(r_0\) be the leading ray of §4. At a time \(v_*\ge0\) at which it is trapped, \(F(r_0,m_0)<0\). This remains strict at all later finite times. Indeed, on the ray
\[
 \frac{dF}{dv}=\tfrac12 F_r F+F_m j ,
\]
and \(F_m j\le0\), so an integrating factor preserves strict negativity. Since \(F(r,M_f)\le F(r,m_0(v))\), the decreasing ray stays in the component of \(F(\cdot,M_f)<0\) containing \(r_0(v_*)\), bounded below by its left endpoint \(r_->0\). Its limit must be \(r_-\), since at any larger limit in that interval the limiting derivative would be strictly negative. This proves existence for every finite \(v\) on the ray, including \(L(0,v)>0\) by (5). The simple final inner root has
\[
 \kappa=-F_r(r_-,M_f)/2>0 .
\]
The required simplicity is available for all masses in the two-horizon range of (8). More generally horizons occur at \(m=\frac12 r^{n+1}h(1/r^2)\) for \(r>\ell\). This is a nonconstant analytic function growing without bound at both ends. In the preimage of a compact positive mass interval, its derivative has only finitely many zeros by analyticity and compactness. Varying the small incoming energy avoids those critical values. This argument perturbs a tuned mass when necessary, without invoking a blueshift estimate at a degenerate zero.

In fixed units for length and luminosity, choose for each large \(V\) the first \(u_V>0\) at which
\[
 g(u_V)=\exp(-3\kappa V/2).
 \tag{10}
\]
Continuity and the first-support property give \(u_V\to0\) and \(0\le g(u)\le g(u_V)\) on \([0,u_V]\). This choice is made **within one and the same solution for a fixed perturbation**. No lower estimate on the integrated outgoing energy is needed.

Choose a compact rectangular neighborhood \(N\) of \((r_-,M_f)\) inside the smooth positive branch, small enough that
\[
 -9\kappa/8\le F_r/2\le-15\kappa/16,\qquad
 0<B_{\min}\le B\le B_{\max}.
 \tag{11}
\]
Take \(v_0\ge v_*\) so that the leading ray lies in the concentric half-sized rectangle for \(v\ge v_0\). The solution exists on some uniform positive width adjacent to \(u=0\) up to this fixed \(v_0\). To see this directly, choose a compact tube about the leading trajectory \((r_0,L(0,v),m_0)\) for \(0\le v\le v_0\), with \(L,B,r,m\) bounded away from zero. On width \(d'\) in the tube, \(k-1/2=O(d')\) by (5). The supremum of the trajectory differences from the leading one is initially \(O(d')\) by (9), and is bounded by
\(C d'+C\int_0^v\sup_{0\le u\le d'}|\text{difference}(u,t)|dt\).
Integration of this inequality gives \(O(d'e^{Cv_0})\), preventing exit when \(d'\) is sufficiently small. Apply continuation from §3. In particular on \([0,u_V]\) at \(v_0\), \(L\) lies between fixed strictly positive constants for all large \(V\).

Consider the solution from \(v_0\) up to \(V\) on this width, while \((r,m)\in N\). Constants below may depend on the fixed perturbation and \(v_0\) but are independent of \(V\). Because \(0<2k\le1\), integration of \(L_v/L=kF_r\) gives
\[
 c_1 e^{-9\kappa v/8}\le L(u,v)\le C_1 .
\]
Consequently, by (5), (6) and (10),
\[
 \begin{aligned}
 0\le-\log(2k)&\le C_2 u_V e^{-3\kappa V/2+9\kappa v/8}
                  \le C_2 u_V e^{-3\kappa V/8},\\
 |m(u,v)-m_0(v)|&\le C_3 u_V e^{-3\kappa V/8},\\
 |r(u,v)-r_0(v)|&\le C_1 u_V .
 \end{aligned} \tag{12}
\]
The second line uses the boundedness of \(F\) in \(N\). The third integrates \(r_u=-L\). These bounds keep the solution strictly inside \(N\) for all large \(V\). For each finite \(V\) the lower bound on \(L\) stays positive, so the continuation criterion proves existence on the full rectangle. By uniqueness and restriction in §3 these rectangles agree on every overlap. Each upper corner also has an open solution neighborhood by finite-time continuous dependence (one may first extend the data a little in \(u\), keeping them close to their endpoint values, and use the same finite-time tube argument on the extra width). Thus one is evaluating curvature at ordinary interior points.

The first line of (12) gives \(2k\ge14/15\) for all sufficiently large \(V\). Inserting this into (11) yields the improved bounds
\[
 L(u,v)\le C_4 e^{-7\kappa v/8},\qquad
 a(u,v)=2kL\le C_4 e^{-7\kappa v/8}. \tag{13}
\]
At \(P_V=(u_V,V)\) the limits for \(r,m\) follow from (12). These points are trapped. In the fixed-slice case \(F<0\) starts on the whole initial width and persists by \(F_v=kF_r F+F_m j/(2k)\). In the initially untrapped variant start the same argument on the narrow strip at \(v_*\), where strict negativity holds by continuity.

## 6. Curvature and location

With unit sphere metric \(\sigma\), the mixed connection coefficients are \(\Gamma^a_{ij}=-rD^a r\,\sigma_{ij}\) and \(\Gamma^i_{aj}=r_a\delta^i_j/r\). Substitution gives the base curvature of \(\gamma\), mixed components \(R_{aibj}=-rH_{ab}\sigma_{ij}\), and angular components \(\psi(g_{ik}g_{jl}-g_{il}g_{jk})\). Summing the squares with multiplicity four for the mixed block gives
\[
 K:=R_{\alpha\beta\gamma\delta}R^{\alpha\beta\gamma\delta}
 =\mathcal R^2+\frac{4n}{r^2}H_{ab}H^{ab}+2n(n-1)\psi^2 .
\]
The signature requires a sign check. In the coordinates of (3),
\[
 H_{ab}H^{ab}=\frac{2}{a^2}(H_{uu}H_{vv}+H_{uv}^2)
       =\frac{2gj}{a^2 B^2}+\frac{F_r^2}{2}.
\]
All terms are nonnegative. In particular
\[
 K(P_V)\ \ge\ \frac{8n\,g(u_V)j(V)}{(rBa)^2\big|_{P_V}}
 \ \ge\ c_5 j(V)\exp(\kappa V/4) . \tag{14}
\]
Here (10) contributes \(-3/2\) and the inverse square of (13) contributes \(7/4\) to the exponent in units of \(\kappa V\). Any fixed positive power-law tail as specified eventually dominates \(c_6\exp(-\kappa V/8)\), so the lower bound diverges. In particular it crosses every multiple of \(\ell^{-4}\) at finite advanced time. The same proof works with just that weaker exponential lower bound and finite total incoming energy. The construction remains inside the positive, regular branch of \(h\) even as these values grow. The static cap on \(\psi\) cannot suppress this mixed Hessian contribution.

To locate the diverging sequence geometrically, along \(u=0\) an affine tangent is \(a(0,v)^{-1}\partial_v\). Its future affine length is finite by (13). The vector \(\partial_u\) is parallel along this ray and has pairing \(-1\) with that tangent. At \(v=V\) launch the transverse radial null geodesic with initial tangent \(\partial_u\). Its affine parameter at \(P_V\) equals
\[
 \int_0^{u_V} \frac{a(u,V)}{a(0,V)}\,du .
\]
The ratio is uniformly bounded. Indeed \(L(0,0)=L(u,0)=1\) and the difference of their logs is the integral of
\(kF_r(r,m)-F_r(r_0,m_0)/2\) in \(v\). Up to \(v_0\) it is uniformly bounded. Afterwards (12), (13) and integration of \(r_u=-L\) bound the absolute integrand by
\[
 C u_V \big(e^{-7\kappa v/8}+e^{-3\kappa V/8}\big).
\]
Its integral stays bounded since \(V e^{-3\kappa V/8}\) does. The asserted bound now follows from \(a=2kL\). Thus the transverse affine parameter goes to zero. There is also a direct tidal measurement. With \(T=a(0,v)^{-1}\partial_v\) and \(E\) a unit angular vector obtained by dividing a fixed unit-sphere vector by \(r\), both \(T\) and \(E\) are parallel along the leading ray. The mixed curvature gives \(R(T,E,T,E)=j/(a^2 B r)\), which itself diverges on that ray. The two-stream estimate (14) gives the additional divergence of a scalar invariant at the nearby points.

In any \(C^2\) extension in which the leading ray continues regularly through its finite affine endpoint, its tangent and the parallel vector extend there. Local continuous dependence of the geodesic equation then puts \(P_V\) at the same limit point, contradicting curvature continuity by (14). Independently of extension terminology, (14) already supplies the unbounded scalar in the interior at the limiting inner-horizon radius.

This proves the theorem. The amplification depends on local overlap of two smooth stress tensors. The argument concerns the exact resummed classical equations. The shrinking transverse distances do not justify an extrapolation of a truncated effective theory below its resolution scale. All incoming and outgoing energies were specified before that overlap. A putative stability bound for the regular collapse products allowing these fluxes, even if formulated for an enlarged class including nonspherical perturbations, would restrict to a bound on these solutions and fails.

## References

1. P. Bueno, P. A. Cano, R. A. Hennigar and Á. J. Murcia, [Dynamical Formation of Regular Black Holes](https://arxiv.org/abs/2412.02742).
2. P. Bueno, P. A. Cano, R. A. Hennigar and Á. J. Murcia, [Regular black hole formation in four-dimensional non-polynomial gravities](https://arxiv.org/abs/2509.19016).
3. P. Bueno, P. A. Cano, R. A. Hennigar, Á. J. Murcia and A. Vicente-Cano, [Regular black holes from Oppenheimer-Snyder collapse](https://arxiv.org/abs/2505.09680).
4. P. Bueno, P. A. Cano, R. A. Hennigar, Á. J. Murcia and A. Vicente-Cano, [Thin shells in Lovelock and Quasi-topological gravities](https://arxiv.org/abs/2610.18977).
5. E. Poisson and W. Israel, [Internal structure of black holes](https://doi.org/10.1103/PhysRevD.41.1796).
6. V. P. Frolov and A. Zelnikov, [Regular Black Holes in Quasitopological Gravity — Null Shells and Mass Inflation](https://arxiv.org/abs/2601.01861).
7. F. Di Filippo, D. Kubizňák and A. Srinivasan, [Mass inflation and thin shells in quasi-topological gravity](https://arxiv.org/abs/2604.27980).
8. J. Borissova, [On mass inflation and late-time divergences in limiting-curvature regular black holes](https://arxiv.org/abs/2611.04618).
9. F. Di Filippo, [A Singularity Theorem for Quasi-Topological Gravities](https://arxiv.org/abs/2611.02190).
10. P. R. Brady, D. Núñez and S. Sinha, [Cauchy horizon singularity without mass inflation](https://arxiv.org/abs/gr-qc/9211026).
