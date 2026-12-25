# Velocity occupancy and smooth continuation for periodic hard spheres

Bo Chen · University of Hong Kong · 2026

## 1. Context and contribution

The question is which velocity concentrations must accumulate before a smooth solution can break down at a finite time. We estimate growth along transport by the occupancy of individual velocity balls. Two averages over perpendicular directions allow a small part of the gain to be charged to the loss and leave a potential controlled by occupancy.

Imbert–Silvestre–Villani (arXiv:2409.01183, Theorem 1.1 and Proposition 9.11) study homogeneous Fisher information dissipation. Pointwise application in space addresses the collision contribution; differentiating the velocity Fisher information under free transport also produces $-2\int f\nabla_v\log f\cdot\nabla_x\log f\,dx\,dv$ for positive data, since velocity differentiation of transport produces a spatial derivative.

Yuzhe Zhu, *Unconditional pointwise bounds for the hard-sphere Boltzmann equation in space dimension one* (arXiv:2612.02164, December 1, 2026, §§2–4, Lemma 4.1, (4.1)–(4.2)), works with **three velocity dimensions**. The Carleman orthogonal-ray pairing with coefficient $1/\pi$, low/high decomposition, low-input absorption and ordered-ray square estimate used below are already in Zhu's argument. The one-dimensional spatial interaction estimates are separate from this pointwise collision lemma.

In the notation of §2, Zhu's lemma for $p>6$ bounds $R(v)^p Q^+$ by the local weighted supremum times $(1-\eta)\nu+C_p h_{\eta,e}$, where by rotation any unit direction is allowed and

$$h_{\eta,e}=\int_{R(w)\ge\eta R(v)} |(w-v)\cdot e| f(w)\,dw.$$

Choose $e\perp(v-z)$, arbitrarily if $v=z$. The projection equals $(w-z)\cdot e$ before taking absolute values. Thus $h_{\eta,e}\le J_z(f)$ uniformly in the chosen direction. Taking the infimum after the estimate and using the loss at contact immediately gives $M_p'\le C_p\sup_x J(f)M_p$, in particular the bound for $M=M_{64}$. No direction is differentiated or selected as a measurable field.

Our new step relative to this comparison is to **average a second time**: we split the exact Funk-square kernel $1/(2\pi^2\sin\theta)$ into near and far parts, then optimize a layer-cake bound for the remaining Riesz potential. This replaces the centered moment by the strictly weaker occupancy test and gives a weak velocity exponent below one.

He–Jiang–Kim–Lee–Park, *A Kinetic Concentration Criterion for Large-Data Boltzmann Dynamics* (arXiv:2610.12093v3, December 5, 2026, (1.2), Theorems 1.8, 1.16, 1.20 and Remarks 1.18–1.19), include hard spheres in three space dimensions. Their Theorems 1.8 and 1.16 impose uniform-in-time mixed controls of the form $\sup_{t\ge0}\int w(v)\sup_x F(t,x,v)\,dv$ with stretched-exponential and polynomial weights respectively. They treat global mild solutions, allowing rough data, with conclusions including uniqueness among dissipative mild solutions, physical admissibility and exponential relaxation. The polynomial theorem also uses an initial lower profile. Remarks 1.18–1.19 discuss the role of this profile and the homogeneous moment comparison. Theorem 1.20 gives relaxation using $\sup_{t\ge0}\int R^2\sup_x F\,dv$ and a sufficiently high weighted supremum bounded on **each** finite interval, without that initial lower profile. Here we take the velocity statistic **before** the spatial supremum and integrate in time up to a prospective finite endpoint. We continue a smooth rapidly decreasing solution through that endpoint. Neither result subsumes the other's full conclusions.

## 2. Equation, theorem and strict profile comparisons

On $[0,T)\times\mathbb T^3\times\mathbb R^3$ set $D_t=\partial_t+v\cdot\nabla_x$ and consider

$$D_t f=Q(f,f)=Q^+(f,f)-f\nu,\qquad \nu=\nu_f,\qquad
\nu_g(v)=\int_{\mathbb R^3}|v-w|g(w)\,dw.$$

At fixed time and position, with $dS$ area measure on $\mathbb S^2$,

$$Q^+(h,g)(v)=\int_{\mathbb R^3}\int_{\mathbb S^2}|v-w|h(v')g(w')\,\frac{dS(\sigma)}{4\pi}\,dw,
\qquad v',w'=\frac{v+w}{2}\pm\frac{|v-w|}{2}\sigma.$$

The outgoing direction has uniform probability law. Area measure instead multiplies both gain and loss by $4\pi$, leaving their ratio unchanged and multiplying the growth constant by $4\pi$. Write $Q(h,g)=Q^+(h,g)-h\nu_g$.

Let $R(v)=(1+|v|^2)^{1/2}$, $\|h\|_p=\sup_{x,v}R(v)^p|h(x,v)|$, $M_p(t)=\|f(t)\|_p$ and $M=M_q$. These subscripts indicate **weights**. Rapid decay means all such seminorms of every mixed spatial and velocity derivative are finite uniformly on compact time intervals, including at the datum. Fix

$$q=64,\quad D=8^{64},\quad s=(16D)^{-2},\quad
\delta=\left(\frac{s^2}{10000D}\right)^3,\qquad C=3200D s^{-3/2}.$$

For a nonnegative velocity profile use Lebesgue volume and define

$$K(h)=\sup\{\lambda r^4: |B(z,r)\cap\{h>\lambda\}|>\delta r^3,\ z\in\mathbb R^3,\ r,\lambda>0\},\qquad k(t)=\sup_x K(f(t,x,\cdot)).$$

An empty supremum is zero. For continuous profiles depending continuously on spacetime, the intersection indicator is lower semicontinuous in all parameters. Fatou's lemma gives the same for its integral, hence strict eligibility is open. Dense countable choices of centers, levels, radii and spatial points suffice, giving measurability.

**Theorem 2.1 (occupancy continuation).** Every nonnegative smooth rapidly decreasing solution satisfies

$$\boxed{M(t)\le M(0)\exp\!\left(C\int_0^t\sup_{x\in\mathbb T^3}K(f(a,x,\cdot))\,da\right)}\qquad(0\le t<T).$$

If $T$ is finite and $\int_0^T k(t)\,dt<∞$, the solution extends uniquely past $T$ in the rapidly decreasing $C^{∞}(\mathbb T^3\times\mathbb R^3)$ class, smoothly in time. Any uniform initial Gaussian lower bound persists with adjusted positive constants. No hydrodynamic density lower bound, entropy bound, energy bound or $L^1_v$ mass upper bound is required as continuation input.

**Corollary 2.2.** It suffices that $\int_0^T\sup_x\|f(t,x,\cdot)\|_{L^{3/4,∞}_v}\,dt<∞$. Indeed, write

$$W(h)=\sup_{\lambda>0}\lambda |\{h>\lambda\}|^{4/3},\quad
J_z(h)=\int |u-z|h(u)\,du,\quad J(h)=\inf_z J_z(h).$$

Every eligible ball yields $\lambda r^4\le\delta^{-4/3}W(h)$. For any radius $a>0$, splitting at that distance from $z$ bounds the level volume by $(4\pi/3)a^3+J_z/(\lambda a)$. Taking $a=(J_z/\lambda)^{1/4}$, raising to $4/3$, multiplying by $\lambda$ and optimizing gives

$$K\le\delta^{-4/3} W,\qquad W\le(4\pi/3+1)^{4/3}J.$$

A zero moment forces vanishing almost everywhere; an infinite one imposes no restriction. Rapid decay therefore gives local finiteness. Level volumes for the corollary are measurable by the same open-set argument.

**Strictness on profiles: $K\ll W\ll J$.** Take a smooth radial cutoff $0\le\phi\le1$ equal to one on the half-unit ball and zero outside the unit ball.

1. For $h_N=R^{-4}\phi(u/N)$, every positive level lies inside radius $\lambda^{-1/4}$, uniformly bounding $W$. The function $z\mapsto J_z$ is convex and even, hence minimized at zero. The integral $4\pi\int_0^{N/2}t^3(1+t^2)^{-2}\,dt$ equals $4\pi\log N+O(1)$; the remaining shell costs at most $4\pi\log 2$ for $N\ge2$.
2. Sum $N$ translates of $\phi$ with center separations greater than $2(4\pi N/(3\delta))^{1/3}+2$. By total support volume any eligible radius is below $(4\pi N/(3\delta))^{1/3}$, so its ball meets at most one support. Then $r^3<4\pi/(3\delta)$ and $\lambda<1$, uniformly bounding $K$. Disjointness multiplies each level volume by $N$, so $W=N^{4/3}W(\phi)$.
3. For $h_\varepsilon=\varepsilon^{-4}\phi(u/\varepsilon)$, scaling gives $W=W(\phi)$ and mass $\varepsilon^{-1}\int\phi$. Thus even the sufficient weak norm allows arbitrarily large mass.

## 3. Growth at a weighted maximum

Fix $t,x,v$ and abbreviate $R=R(v)$, $m=MR^{-64}$. In the Carleman representation,

$$Q^+(h,g)(v)=\frac1\pi\int\frac{h(u)}{|u-v|}\int_{y\perp(u-v)}g(v+y)\,d^2y\,du.$$

Indeed put $a=w-v$, $b=(a+|a|\sigma)/2$. Probability on the sphere in $b$ is $dS_b/(\pi|a|^2)$. The defining function $b\cdot(b-a)$ has gradient length $|a|$ there, so coarea converts speed times probability into $\delta_0(b\cdot(b-a))\,db/\pi$ with Dirac mass $\delta_0$. Change $a$ to $y=a-b$ with unit Jacobian. Integration against $\delta_0(b\cdot y)$ gives plane measure divided by $|b|$, with $u=v+b$. Interchanging $b,y$ proves gain symmetry; the zero displacements carry no atom. Replacing speed by $\min(|a|,N)$ inserts $\min(1,N/|b+y|)$; denote the resulting operators by subscripts $N$.

### 3.1. A low input

For $p\ge64$ call $u$ low if $R(u)<R/\sqrt p$. Set $d=|u-v|$, $e=(u-v)/d$. Lipschitz continuity gives $d\ge(1-1/\sqrt p)R$. The minimum squared bracket on the plane is

$$H=1+(v\cdot e)^2=R^2-|u_\perp|^2\ge(1-1/p)R^2,$$

since $u,v$ have identical tangential projections. Centering polar coordinates at the minimizing point gives

$$2\pi\int_0^{∞}\rho(H+\rho^2)^{-p/2}d\rho=\frac{2\pi}{p-2}H^{1-p/2}.$$

If $|g|\le GR(\cdot)^{-p}$, putting low $f$ outside and using $1/d=d/d^2$ yields

$$2Q^+(f_{\rm low},|g|)\le c_p GR^{-p}\nu,\qquad
c_p=\frac4{p-2}(1-1/p)^{1-p/2}(1-1/\sqrt p)^{-2}.$$

The middle factor is at most $\exp((p/2-1)/(p-1))<2$, so $c_p\le8(8/7)^2/62<1/4$. In particular $c_{64}=4(64/63)^{31}(8/7)^2/62$. Orthogonality gives $|b+y|^2=d^2+|y|^2$, so the truncation factor is bounded by $\min(1,N/d)$ and the same estimate holds with $\nu_{N,f}$. For equal inputs the factor two covers both possible low positions by symmetry.

### 3.2. Two high inputs and the second average

For this output fix $F(u)=f(u)\mathbf1_{R(u)\ge R/8}$, so $F\le B=Dm$. On the sphere use area measure $de$ and define

$$A(e)=\int_0^{∞}rF(v+re)\,dr,\qquad
(TA)(e)=\frac1{2\pi}\int_{\mathbb S^2\cap e^\perp} A(\omega)\,d\ell(\omega).$$

Outer polar measure divided by distance gives $r\,dr\,de$ and plane polar measure gives $\rho\,d\rho\,d\ell$. Hence $Q^+(F,F)=2\langle A,TA\rangle$. With $X=\|A\|_{L^2(de)}$, $Y=\|A\|_{L^1(de)}$, ordering the radii gives

$$A(e)^2=2\int_0^{∞}rF(v+re)\int_0^r\rho F(v+\rho e)\,d\rho\,dr
\le B\int_0^{∞}r^3 F(v+re)\,dr,\qquad X^2\le B\nu.$$

The rotation-invariant law of ordered perpendicular pairs is exchangeable, so $T$ is self-adjoint. After one draw the next circle contains the original pole. The final cosine relative to that pole is $\cos\varphi$ for $\varphi$ uniform on $[0,2\pi)$, giving polar angle density $1/\pi$ on $[0,\pi]$. Rotational invariance gives uniform conditional azimuth. Dividing by the area Jacobian yields the kernel of $T^2$:

$$\mathcal K(\theta)=\frac1{2\pi^2\sin\theta}.$$

The two caps $\sin\theta<s$ together have row and column mass $2\arcsin(s)/\pi\le s$ by convexity and the endpoint chord. On these caps use $2ab\le a^2+b^2$ in the quadratic form; elsewhere $\mathcal K\le1/s$. Consequently

$$\|TA\|_{L^2}^2=\langle A,T^2A\rangle\le sX^2+s^{-1}Y^2,$$

$$Q^+(F,F)\le 2\sqrt s X^2+2s^{-1/2}XY\le3\sqrt s B\nu+s^{-3/2}Y^2.$$

### 3.3. Occupancy and the potential

By polar coordinates $Y=\int F(u)/|u-v|\,du$. Write $K=K(f)$. Within radius $L$ of $v$ the volume $V_\lambda$ of $\{F>\lambda\}$ satisfies

$$V_\lambda\le\delta L^3+(4\pi/3)(K/\lambda)^{3/4}.$$

Indeed if the first term is exceeded then $\lambda L^4\le K$ and the second bounds the whole ball. Among sets of volume $V$ the nearest ball maximizes the integral of inverse distance: exchanged exterior points have no larger integrand than the missing interior points. Its integral is $2\pi(3V/(4\pi))^{2/3}$. Integrate this estimate over $0<\lambda<B$ using layer cake and subadditivity of the power $2/3$. The two coefficients are $2\pi(3/(4\pi))^{2/3}<10$ and $4\pi<20$ since $\int_0^B\lambda^{-1/2}d\lambda=2\sqrt B$. Outside the ball use $1/d\le d/L^2$. Thus

$$Y\le10\delta^{2/3}BL^2+20\sqrt{BK}+\nu/L^2.$$

If $B\nu=0$ the gain vanishes. Otherwise take $L^2=\delta^{-1/3}\sqrt{\nu/B}$, giving $Y\le11\delta^{1/3}\sqrt{B\nu}+20\sqrt{BK}$ and

$$Y^2\le242\delta^{2/3}B\nu+800BK.$$

Combining the parts,

$$Q^+(f,f)\le(c_{64}+3D\sqrt s+242Ds^{-3/2}\delta^{2/3})m\nu+800Ds^{-3/2}mK
\le\tfrac12m\nu+CmK.$$

Indeed the last two absorption terms are $3/16$ and $242s^{5/2}/(10^8D)$, respectively.

### 3.4. Contact and integration

Maximize $R^{64} f(t,x+tv,v)$. Its time derivative is bounded on compact classical intervals by the equation and higher weights (see §4.1). The maximum is locally Lipschitz and positive maxima stay locally in compact velocity sets by uniform tails. For forward increments take maximizers at the later times, subtract the earlier value at the same points and pass to a converging subsequence. The upper right derivative is at most the largest derivative at active points. There $f=m$ and loss is $m\nu$, giving $M'\le CkM$ almost everywhere. Total mass is constant: transport integrates to zero and in center and relative polar variables interchanging incoming and outgoing directions equates integrated gain and loss. Zero mass therefore means the zero solution. Integration by Grönwall proves the displayed bound of Theorem 2.1.

## 4. Construction, propagation and restart

Constants with subscripts may change between estimates. Except where $N$ is indicated they apply equally to full speed and truncated speed. All thresholds here are $R/\sqrt p$ for the **target** weight $p\ge64$.

### 4.1. Bilinear estimates

For $a\ge64$ the high part satisfies

$$\int_{R(u)\ge R/\sqrt p}\frac{|h(u)|}{|u-v|}\,du\le C_{p,a}\|h\|_a R^{2-a}.$$

For $d<R$ use the cap $(\sqrt p/R)^a\|h\|_a$ times $2\pi R^2$. For $d\ge R$ use $1/R$ times the weight tail: if $R/\sqrt p\ge2$ then $|u|\ge R/(2\sqrt p)$ and radial integration gives $C_{p,a}R^{3-a}$; otherwise enlarge the constant using integrability. On the plane of §3.1 the restricted integral of the weight is

$$\frac{2\pi}{a-2}\max(H,R^2/p)^{1-a/2}\le C_{p,a} R^{2-a},$$

by integrating from squared bracket $\max(H,R^2/p)$. Without restriction it is bounded by $2\pi/(a-2)$. Thus two high inputs of weights $a,b\ge64$ cost at most $C_{p,a,b}\|h\|_a\|g\|_b R^{4-a-b}$. The inserted truncation factor is at most one.

Also $|u-v|\le2R(u)R$, so $|\nu_g|\le C_p R\|g\|_p$. In particular

$$\|Q(h,g)\|_p\le C_p\|h\|_{p+2}\|g\|_{p+2}.$$

For this last bound, put low $|h|$ outside and use the plane estimate with exponent $p+2$ and $H\ge(1-1/p)R^2$. This gives $C_p R^{-p-2}\|g\|_{p+2}\nu_{|h|}$. For high $|h|$ use its potential of weight $p+2$ and the unrestricted plane for $|g|$. The loss uses the frequency bound. These arguments apply to signed inputs by absolute values.

### 4.2. Fixed speed truncation

Let $X_p$ consist of continuous functions for which $R^p h$ vanishes uniformly as $|v|\to∞$, with norm $\|\cdot\|_p$. This is a Banach space. For fixed $N$ we have the persistence estimate

$$\boxed{\|Q_N(h,g)\|_p\le C_{N,p}\big(\|h\|_{64}\|g\|_p+\|g\|_{64}\|h\|_p\big).}$$

Indeed $\nu_{N,|h|}\le N\int |h|\,du\le C N\|h\|_{64}$ controls loss and the outer low input of §3.1, and gain symmetry handles the other low position. With both high, use $a=64,b=p$ in §4.1. Compact velocity inputs give compact velocity output by $|v|^2+|w|^2=|v'|^2+|w'|^2$, and continuity follows by dominated convergence in the scattering formula. Approximation by cutoffs and the bound give closure in $X_p$.

The free group $S(t)h(x,v)=h(x-tv,v)$ is isometric and strongly continuous there by compact approximation. In $C([0,\tau];X_{64})$ solve

$$f(t)=S(t)f_0+\int_0^t S(t-b)Q_N(f,f)(b)\,db.$$

On a closed ball of radius $A>\|f_0\|_{64}$ the nonlinear integral has norm at most $C_N\tau A^2$ and Lipschitz constant at most $2C_N\tau A$. Choose $\tau$ for invariance and contraction. To preserve positivity replace $S(t)$ by $e^{-Lt}S(t)$ and the source by $Q_N(f,f)+Lf$, with $L\ge C N A$ bounding every truncated frequency in the ball. This equivalent variation-of-constants map preserves the positive cone and remains contractive and invariant after reducing $\tau$ (add $\tau L$ to the Lipschitz bound and $\tau LA$ to the size bound). Iteration from zero gives nonnegativity. Restarting with a time depending only on the base norm and $N$ gives the finite-endpoint norm blowup alternative.

For smooth rapidly decreasing data the solution persists in every $X_p$ on the base lifespan: solve first in $X_p$, identify by base uniqueness, then use the boxed estimate and Grönwall with coefficient $2C_{N,p}M$ on compact base intervals. For derivatives use the Banach norm given by the sum of $X_p$ norms through any fixed order $n$ in $x,v$. The free group is bounded by $C_n(1+|t|)^n$ by the chain rule, and strongly continuous by the same formula. Simultaneous velocity translation of both inputs translates the output, as is seen by shifting $w$ in the scattering integral. Spatial translations have the same covariance. Difference quotients and bilinearity therefore give the ordinary multi-index product rule without differentiating the speed cutoff. This proves boundedness of the bilinear map in each finite derivative space and gives local existence there by the same contraction. On bounded time intervals the differentiated integral inequality has top terms bounded by a constant times $M_p$ times the order-$n$ norm and remaining terms by products of lower norms, using the boxed bound and $\|h\|_{64}\le\|h\|_p$. Induction and Grönwall extend each such solution throughout the base lifespan. The equation now gives classical time derivatives with extra weights available. This construction precedes all uniform maximum estimates.

### 4.3. Uniform estimates and uniqueness

At contact for $M_p$ the low contributions of §3.1 use at most one quarter of the diagonal loss. For the two high inputs the bound of §4.1 gives $C_p M M_p R^{4-64-p}$, using the same $p$-dependent threshold on both. After weighting the power $R^{4-64}$ is bounded. Thus for a constant $A_{64}>0$,

$$D^+ M\le A_{64}M^2,\qquad D^+ M_p\le C_p M M_p,$$

where $D^+$ denotes upper right derivative. These estimates use the matching truncated loss for finite $N$, not the full-speed angular identity.

Let $g=\partial_x^\alpha\partial_v^\beta f$ have order $n=|\alpha|+|\beta|>0$, $G=\|g\|_p$, and let $G_{n,p}$ be the largest such norm. Suppress truncation indices. The product rule above gives

$$D_tg=2Q^+(f,g)-\nu g-f\nu_g
-\sum_{j:\beta_j>0}\beta_j\partial_x^{\alpha+e_j}\partial_v^{\beta-e_j}f+\mathcal R,$$

where $\mathcal R$ sums $\binom{(\alpha,\beta)}{\gamma}Q(\partial^\gamma f,\partial^{(\alpha,\beta)-\gamma}f)$ over componentwise subindices of orders $1$ through $n-1$. The commutator costs only order $n$. For low $f$ both top gains together cost at most $\nu G R^{-p}/4$. For high $f$, the weight $p+2$ potential and unrestricted $g$ plane give $C_p M_{p+2}G R^{-p}$. The other loss satisfies explicitly

$$|\nu_g|\le C_p RG,\qquad R^p|f\nu_g|\le C_p M_{p+1}G\le C_p M_{p+2}G.$$

At either sign of absolute contact, $-\nu g$ contributes $-\nu G$ after weighting and taking the sign. The remainder uses the $p+2$ bilinear estimate of §4.1. Taking the maximum over the finite derivative family gives

$$D^+G_{n,p}\le C_{n,p}(1+M_{p+2})G_{n,p}
+C_{n,p}\sum_{j=1}^{n-1}G_{j,p+2}G_{n-j,p+2}.$$

At zero norm take the norm of the source along transport directly. Induct in order for **all** weights at once: the undifferentiated bounds supply $M_{p+2}$, and every product involves only earlier orders. Grönwall bounds each seminorm on intervals of bounded $M$ uniformly in $N$.

For two solutions put $a=(f_1+f_2)/2$, $d=f_1-f_2$. Polarization gives exactly $D_t d=2Q^+(a,d)-\nu_a d-a\nu_d$. Since $a\ge0$, the identical absorption yields $D^+\|d\|_p\le C_p\|a\|_{p+2}\|d\|_p$. The coefficient is locally bounded, hence equality of data gives equality throughout the common interval.

### 4.4. Limit, continuation and Gaussian floor

For $M(0)>0$ take $\tau=1/(2A_{64}M(0))$. The Riccati bound $M(t)\le M(0)/(1-A_{64}M(0)t)$ and fixed-$N$ blowup alternative give existence through $\tau$ with $M\le2M(0)$ for every truncation. For zero data take the zero solution. All spatial and velocity seminorms are uniformly bounded on this common interval. Repeated time differentiation of $\partial_t f=-v\cdot\nabla_x f+Q_N(f,f)$ bounds each time derivative by induction: transport spends one weight and a spatial derivative, and each differentiated bilinear term uses §4.1 with two extra weights on earlier time derivatives.

On each compact velocity ball these bounds give uniform boundedness and equicontinuity of every derivative. Arzelà–Ascoli and diagonal extraction over balls and derivative orders as $N\to∞$ give local uniform convergence of all derivatives, which are derivatives of the limit by integration along coordinate segments. Higher weights make each lower weighted tail uniformly small. For bounded output velocities, energy conservation yields

$$R(v')^2 R(w')^2\ge 1+|v|^2+|w|^2.$$

Thus for arbitrarily large $P$ the gain integrand including speed is dominated by $C_P(1+|w|)R(w)^{-P}$, and so is the loss, uniformly on compact output sets. Dominated convergence passes the equation to full speed. The limit is nonnegative, attains the datum and has the asserted smoothness and decay.

Under the integral hypothesis §3 bounds $M$ uniformly up to $T$. The lifespan just proved therefore has a common positive lower bound for restarts before $T$. Choose a restart closer to $T$ than that bound; uniqueness glues the solutions across the overlap.

Finally, if $f_0\ge a e^{-b|v|^2}$ with $a,b>0$, retain only the free attenuated term in Duhamel along characteristics. Since $\nu\le C_{64}RM$, with $H(t)=C_{64}\int_0^t M(u)\,du$ this gives

$$f(t,x,v)\ge a e^{-b|v|^2-H(t)R}\ge a e^{-H(t)}e^{-(b+H(t))|v|^2}.$$

On any compact interval through the restart replace $H(t)$ by its endpoint value. A shifted initial Maxwellian also dominates a centered Gaussian by $|v-u|^2\le2|v|^2+2|u|^2$. This proves Theorem 2.1.

## 5. Sharpness of the instantaneous weak exponent

**Theorem 5.1.** For $0<p<3/4$ no locally bounded function of $\|h\|_{L^{p,∞}_v}=\sup_{\lambda>0}\lambda|\{h>\lambda\}|^{1/p}$ alone bounds $Q(h,h)(0)/h(0)$ from above for all smooth positive rapidly decreasing profiles with $R^{64}h$ maximal at zero.

For $h=A\mathbf1_{|u|<r}$, loss at zero is $4\pi A^2\int_0^r t^3dt=\pi A^2r^4$. At speed $t$ the squared outgoing speeds are $t^2(1\pm\mu)/2$ with $\mu$ uniform on $[-1,1]$. The admissible fraction is one below $r$, $2r^2/t^2-1$ between $r$ and $\sqrt2 r$, and zero above. The shell adds $4\pi A^2\int_r^{\sqrt2r}(2r^2t-t^3)dt=\pi A^2r^4$ to the inner gain. Thus the net is $\pi A^2r^4$.

Take a smooth radial cutoff $0\le\chi_\eta\le1$ equal to one through radius one and zero beyond $1+\eta$, and put $b_r=A R^{-64}\chi_\eta(u/r)$ with $\eta=r\downarrow0$. After scaling $w$ by $r$ the normalized gain and loss converge by dominated convergence to the ball integrals: the gain support in scaled speed is at most $\sqrt2(1+\eta)$ by energy, weights tend to one and boundary equalities are null. Thus $Q(b_r,b_r)(0)=(\pi+o(1))A^2r^4$.

Set $h=b_r+g$ with $g=e^{-40|u|^2}$. Since $R^{64}g\le e^{-8|u|^2}$, the weighted maximum is at zero, of height $A+1$. Additional gains are nonnegative; additional loss divided by $A+1$ is $\nu_g(0)+\nu_{b_r}(0)/(A+1)=O(1)+O(r^4)$. Choose $A=r^{-3/p}$. On the radius-$r$ ball $b_r\ge A/2$ for small $r$, while its support has volume $O(r^3)$ and its height is at most $A$. The weak quasi-norm is bounded above and away from zero, also after adding $g$ by splitting levels at $\lambda/2$ and using Gaussian decay. Yet the ratio is at least $(\pi+o(1))r^{4-3/p}-O(1)$, tending to positive infinity. Local boundedness on the compact interval containing the quasi-norms is impossible for such a majorant. For homogeneous initial data the forward growth of the weighted supremum is at least the derivative at any active point, in particular zero. This establishes sharpness for the instantaneous estimate.
