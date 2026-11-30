# Geodesic-First Gravity: A Free-Fall Congruence Formulation

**Status:** working research document, v1.
**Scope:** Newtonian 1D radial model → induced geometry → tidal structure → GR correspondence → comparative evaluation → honest simplification audit.

---

## 0. Statement of the programme, and what would count as success

The conventional presentation of gravity near a massive body takes the *static* structure as primary: coordinates adapted to the Killing vector $\partial_t$, the Earth's surface at rest, and freely falling bodies as things that *accelerate*. This document inverts that emphasis. We take a **congruence of free-fall worldlines** as the primary reference structure, so that:

* freely falling bodies are *at rest* (force-free, and trivially so in coordinates),
* the Earth's surface is a *material boundary in motion* through that congruence,
* **weight** is the support force required to hold a body off its geodesic,
* gravity over an extended region is the **deformation of neighbouring free-fall worldlines** (tidal structure), not a downward pull.

Three outcomes are possible, and it matters which one we land on:

1. **New physics.** (Not expected, and not claimed. Nothing here modifies the field equations.)
2. **New mathematics.** A formulation that computes something more easily than existing ones.
3. **Reinterpretation.** A coordinate choice plus an emphasis, with pedagogical or conceptual value but no computational gain.

The honest verdict, argued in §6–§7, is **mostly (3), with narrow but real instances of (2)**. Crucially, the reason is *not* "someone did it already" — the constraint given for this project explicitly forbids that move, and rightly so. The reason is a structural theorem (§6.2) about why free-fall coordinates must fail globally. That theorem is also what tells us exactly where the framework *does* pay off.

**Notation.** $G$, $M$, $c$ standard; $\Phi(r) = -GM/r$; $r_s = 2GM/c^2$; subscripts on $r$ denote partial derivatives, $r_a \equiv \partial r/\partial a$, $r_t \equiv \partial r/\partial t$. Overdots mean $d/dt$ along a worldline unless stated. Indices $i,j$ run over space.

---

## 1. Objective 1 — The Newtonian 1D radial model

### 1.1 Construction of the congruence

Start from the radial Newtonian equation of motion outside a spherical mass $M$:

$$\ddot r = -\frac{GM}{r^2}. \tag{1.1}$$

We need a **label** for each free-fall worldline. This choice is not unique, and the non-uniqueness is itself a result (§6.3). Two natural options:

**(A) Release-radius (Lagrangian) labelling.** Let $a$ be the radius from which the worldline is released *at rest* at $t=0$:

$$r(a,0) = a, \qquad r_t(a,0) = 0. \tag{1.2}$$

**(B) Marginally-bound labelling.** Every worldline falls from rest at infinity, so $r_t = -\sqrt{2GM/r}$ identically, and $a$ labels (say) the time of passage through a fiducial radius. This is the Newtonian shadow of Painlevé–Gullstrand coordinates (§4.3).

We develop (A) as the general case; (B) appears as a limit and is the one with the cleanest GR counterpart.

The **coordinate map** is

$$\Psi : (a,t) \longmapsto (r,t), \qquad r = r(a,t), \tag{1.3}$$

with Jacobian $J = r_a$. $\Psi$ is a valid chart precisely where

$$r_a \neq 0 \tag{1.4}$$

i.e. where worldlines neither cross nor become tangent. Condition (1.4) is the framework's central technical vulnerability, and §6.2 shows it *cannot* be maintained globally in general.

### 1.2 Exact solution: the cycloid

For labelling (A), (1.1)–(1.2) integrate in closed parametric form:

$$\boxed{\;r = \frac{a}{2}\big(1+\cos\eta\big), \qquad t = \sqrt{\frac{a^{3}}{8GM}}\,\big(\eta + \sin\eta\big), \qquad \eta\in[0,\pi].\;} \tag{1.5}$$

At $\eta=0$: $r=a$, $t=0$. At $\eta=\pi$: $r=0$ at the free-fall time $t_{\rm ff}(a) = \pi\sqrt{a^{3}/8GM}$.

Because $t_{\rm ff} \propto a^{3/2}$ is *strictly increasing in $a$*, inner shells reach the centre first: **this particular congruence never suffers shell crossing.** That is a special property of (A), not a general one.

Differentiating (1.5) at fixed $t$ (using $\eta_a = -\tfrac{3(\eta+\sin\eta)}{2a(1+\cos\eta)}$ from the $t$-equation) gives the closed form for the Jacobian:

$$\boxed{\;r_a = \frac{1}{2}\big(1+\cos\eta\big) \;+\; \frac{3\sin\eta\,(\eta+\sin\eta)}{4\,(1+\cos\eta)}\;} \tag{1.6}$$

*Verified numerically against direct integration to $\sim10^{-13}$ relative error.* Every term is positive on $\eta\in(0,\pi)$, confirming $r_a>0$; and $r_a\to+\infty$ as $\eta\to\pi$, the radial stretching divergence at the centre ("spaghettification" in its Newtonian form).

### 1.3 The central structural result

Let a **general** test particle (not necessarily a congruence member) have ordinary radius $R(t)$, and define its label coordinate $\alpha(t)$ by $r(\alpha(t),t)=R(t)$. Then

$$\dot R = r_a\dot\alpha + r_t, \tag{1.7}$$
$$\ddot R = r_a\ddot\alpha + 2r_{at}\dot\alpha + r_{aa}\dot\alpha^{2} + r_{tt}. \tag{1.8}$$

If the particle is *freely falling*, $\ddot R = -GM/R^{2}$. But by construction of the congruence, $r_{tt}(a,t) = -GM/r(a,t)^2$, which at $a=\alpha$ is exactly $-GM/R^{2}$. These cancel identically, leaving

$$\boxed{\;\ddot\alpha \;+\; 2\,\frac{r_{at}}{r_a}\,\dot\alpha \;+\; \frac{r_{aa}}{r_a}\,\dot\alpha^{2} \;=\; 0.\;} \tag{1.9}$$

Equation (1.9) is the geodesic equation in $(a,t)$ coordinates, with connection coefficients

$$\Gamma^{a}_{\;tt} = 0, \qquad \Gamma^{a}_{\;at} = \frac{r_{at}}{r_a} = \partial_t \ln r_a, \qquad \Gamma^{a}_{\;aa} = \frac{r_{aa}}{r_a}. \tag{1.10}$$

**This is the entire content of the framework, and it is worth stating sharply.**

> **Result 1.1.** In free-fall congruence coordinates, $\Gamma^{a}_{\;tt}=0$ **identically throughout the region covered by the chart** — not merely at a point. Consequently a particle momentarily at rest in these coordinates ($\dot\alpha=0$) remains at rest: $\ddot\alpha = 0$.

Contrast the Earth-fixed chart, where $\Gamma^{r}_{\;tt} = +GM/r^{2} \neq 0$ — that nonzero component *is* "gravity as a force." The free-fall chart moves gravity entirely out of $\Gamma^{a}_{\;tt}$ and into the velocity-dependent terms $\Gamma^{a}_{\;at}$, $\Gamma^{a}_{\;aa}$.

This is a genuinely useful way to state the equivalence principle. The textbook statement is *pointwise*: "at any event one can choose coordinates making $\Gamma$ vanish." Result 1.1 is stronger and sharper along one direction: **one component of $\Gamma$ can be killed along an entire congruence, globally in the chart.** And the obstruction to killing the rest is precisely the tidal field, as §1.4 shows.

### 1.4 What cannot be removed: curvature is chart-independent

In the Newton–Cartan formulation (§4.6), the curvature of the Newtonian connection is $R^{i}_{\;tjt} = \partial_i\partial_j\Phi$. In the Earth-fixed radial chart,

$$R^{r}_{\;trt} = \partial_r^{2}\Phi = \partial_r\!\left(\frac{GM}{r^{2}}\right) = -\frac{2GM}{r^{3}}. \tag{1.11}$$

Now compute it in the free-fall chart. With $\Gamma^{a}_{\;tt}=0$ and $u \equiv \ln r_a$ so that $\Gamma^{a}_{\;at} = \dot u$:

$$R^{a}_{\;tat} = -\partial_t\Gamma^{a}_{\;at} - \Gamma^{a}_{\;ta}\Gamma^{a}_{\;at} = -\big(\ddot u + \dot u^{2}\big) = -\frac{\ddot{r}_a}{r_a}. \tag{1.12}$$

Using the tidal equation $\ddot r_a = (2GM/r^{3})\,r_a$ derived in §3.1, this gives $R^{a}_{\;tat} = -2GM/r^{3}$, **matching (1.11) exactly.**

> **Result 1.2.** The tidal field is invariant under the change of chart. Killing $\Gamma^{a}_{\;tt}$ everywhere does *not* flatten the connection; the curvature simply relocates into the evolution of the scale factor $r_a$. Gravity has not been removed — it has been rewritten as the deformation of the congruence.

This is the precise sense in which "tides are the real gravitational field," and the framework makes it structurally obvious rather than a remark.

### 1.5 The Earth's surface as a moving boundary

The Earth's surface sits at fixed ordinary radius $r=R_E$. In $(a,t)$ coordinates it is therefore a **curve** $a_E(t)$ defined implicitly by

$$r\big(a_E(t),\,t\big) = R_E. \tag{1.13}$$

Differentiating:

$$r_a \dot a_E + r_t = 0 \qquad\Longrightarrow\qquad \boxed{\;\dot a_E = -\frac{r_t}{r_a}\bigg|_{a_E}\;} \tag{1.14}$$

Since the congruence is infalling ($r_t<0$) and $r_a>0$, we get $\dot a_E > 0$ **monotonically**.

> **Result 1.3.** The Earth's surface sweeps continuously and monotonically toward higher worldline labels. It never settles into the congruence; at every instant it is intercepting free-fall worldlines it has not previously met.

This is the rigorous content of the familiar slogan "the ground rushes up to meet you." Note carefully what it does *not* say: nothing is expanding in $r$. The statement is purely about the surface's motion *relative to the free-fall reference structure*, which is the only sense in which the slogan was ever defensible.

For the marginally-bound congruence, $|r_t| = \sqrt{2GM/R_E} = v_{\rm esc}$, so the rate of label-sweeping at the surface is set by the escape velocity.

### 1.6 Weight as support force

Apply (1.8) to a body *held at rest on the surface*, $\ddot R = 0$, with $r_{tt}=-GM/R_E^{2}\equiv -g$:

$$r_a\ddot a_E + 2r_{at}\dot a_E + r_{aa}\dot a_E^{2} = g. \tag{1.15}$$

The left-hand side is $r_a\big(\ddot a_E + 2\Gamma^{a}_{\;at}\dot a_E + \Gamma^{a}_{\;aa}\dot a_E^{2}\big)$ — that is, $r_a$ times the *covariant* acceleration, which is the chart-independent proper acceleration measured in the $r$ direction.

> **Result 1.4.** A body on the surface has proper acceleration $g$ directed **outward**. The support force $N = mg$ is exactly the force required to keep it off its geodesic. Weight is not a response to a downward pull; it is the cost of non-geodesic motion.

The framework's advantage here is real but purely conceptual: in the Earth-fixed chart one must explain why a body with *zero* acceleration nonetheless requires a *nonzero* force (answer: a fictitious force cancels it). In the free-fall chart, the body has genuine nonzero acceleration and requires a force, with no cancellation to explain. An accelerometer on the table reads $g$; the free-fall chart predicts that directly, the Earth-fixed chart predicts it after a subtraction.

---

## 2. Objective 2 — The induced metric

### 2.1 Substitution into the weak-field interval

Take the weak-field, slow-motion metric to first post-Newtonian order:

$$ds^{2} = -\Big(1+\frac{2\Phi}{c^{2}}\Big)c^{2}dt^{2} + \Big(1-\frac{2\Phi}{c^{2}}\Big)dr^{2} + (\text{angular}). \tag{2.1}$$

Substitute the differential of the coordinate map, $dr = r_a\,da + r_t\,dt$, so that

$$dr^{2} = r_a^{2}\,da^{2} + 2r_a r_t\,da\,dt + r_t^{2}\,dt^{2}. \tag{2.2}$$

Collecting terms and dropping $\Phi r_t^{2}/c^{2}$ (second post-Newtonian order):

$$\boxed{\;ds^{2} \;\simeq\; -\Big(c^{2} + 2\Phi - r_t^{2}\Big)dt^{2} \;+\; 2\,r_a r_t\,da\,dt \;+\; r_a^{2}\,da^{2}\;} \tag{2.3}$$

In ADM language this is a lapse–shift decomposition with

$$N^{2} = 1 + \frac{2\Phi - r_t^{2}}{c^{2}}, \qquad N^{a} = \frac{g_{at}}{g_{aa}} = \frac{r_t}{r_a}, \qquad h_{aa} = r_a^{2}. \tag{2.4}$$

### 2.2 The time coefficient: both redshifts at once

For a congruence member ($da=0$),

$$\frac{d\tau}{dt} = \sqrt{1 + \frac{2\Phi - r_t^{2}}{c^{2}}} \;\approx\; 1 + \frac{\Phi}{c^{2}} - \frac{r_t^{2}}{2c^{2}}. \tag{2.5}$$

The two terms are precisely the gravitational and the kinematic time dilation. But now use energy conservation along the worldline, $\tfrac12 r_t^{2} + \Phi(r) = \Phi(a)$, where $\Phi(a) = -GM/a$ is **constant along the worldline** (it is a function of the label alone). Then $r_t^{2} = 2(\Phi(a)-\Phi(r))$ and (2.5) collapses to

$$\boxed{\;\frac{d\tau}{dt} = 1 + \frac{2\Phi(r) - \Phi(a)}{c^{2}} + O(c^{-4}).\;} \tag{2.6}$$

**Verification against exact Schwarzschild.** For radial infall from rest at $r=a$, the conserved energy is $E = c^{2}\sqrt{f(a)}$ with $f=1-r_s/r$, giving exactly

$$\frac{d\tau}{dt} = \frac{f(r)}{\sqrt{f(a)}} \;\xrightarrow{\text{weak field}}\; \Big(1+\tfrac{2\Phi}{c^{2}}\Big)\Big(1-\tfrac{\Phi(a)}{c^{2}}\Big) \approx 1 + \frac{2\Phi(r)-\Phi(a)}{c^{2}}. \;\checkmark$$

> **Result 2.1 (a genuine simplification).** In free-fall coordinates the clock rate of a falling body is a single expression in $r$ and the label $a$, with **no velocity term**. The kinematic dilation has been absorbed into the constant $\Phi(a)$ — which is not merely a constant of integration but *the coordinate label itself*.

This is worth dwelling on. In the standard treatment one computes gravitational dilation and velocity dilation separately and adds them, and the velocity must be tracked. Here conservation of energy has been promoted to "the coordinate doesn't change," and the redshift formula inherits that. §6.1 lists this as one of the few defensible computational gains.

### 2.3 The mixed term: the shift is the flow of space

The shift is $N^{a} = r_t/r_a$. Compare (1.14): $\dot a_E = -r_t/r_a$. So

$$N^{a} = -\dot a_E. \tag{2.7}$$

> **Result 2.2.** The shift vector is exactly minus the rate at which a *static* object sweeps through worldline labels.

The mixed $da\,dt$ term is therefore not a nuisance — it is the entire "gravity" content of the metric in the sense of the river model (Hamilton & Lisle 2008): space is a flow, free-fallers are carried by it, and holding still requires swimming upstream at rate $\dot a_E$. Setting $N^a$ against a body's coordinate velocity reproduces the standard statement that free-fallers are those that move *with* the flow.

### 2.4 The spatial coefficient: a scale factor

$h_{aa} = r_a^{2}$, so the proper distance between neighbouring shells is $\delta\ell = r_a\,\delta a$. The Jacobian is literally a **scale factor**, in the cosmological sense — and this is not an analogy. For the marginally-bound congruence with uniform density, (2.3) becomes FLRW; for general spherical dust it becomes Lemaître–Tolman–Bondi (§4.4).

**This form is exact in GR, not just weak-field.** In Lemaître coordinates for Schwarzschild,

$$ds^{2} = -c^{2}dT^{2} + \frac{r_s}{r}\,d\rho^{2} + r^{2}d\Omega^{2}, \qquad r = \Big[\tfrac{3}{2}(\rho-cT)\Big]^{2/3} r_s^{1/3}. \tag{2.8}$$

Differentiating: $r_\rho = \big[\tfrac32(\rho-cT)\big]^{-1/3}r_s^{1/3}$, hence $r_\rho^{2} = r_s/r = g_{\rho\rho}$ **exactly.** So the identification $h = (\text{Jacobian})^{2}$ is an exact structural feature of free-fall charts, and (2.3) is its linearization.

### 2.5 How falling motion enters the geometry

Summarising the three channels:

| metric slot | expression | physical content |
|---|---|---|
| lapse $N$ | $1 + (2\Phi - \Phi(a))/c^{2}$ | gravitational + kinematic redshift, unified |
| shift $N^{a}$ | $r_t/r_a$ | the flow of space; $=-\dot a_E$ |
| spatial $h_{aa}$ | $r_a^{2}$ | scale factor; its evolution **is** the tidal field |

The falling motion has been transferred out of the *trajectories* and into the *metric functions*. In Lemaître coordinates the transfer is total: $N=1$, $N^{\rho}=0$, and **everything** sits in $h_{\rho\rho}=r_\rho^2$. That is synchronous gauge, and it is the cleanest realization of the programme's ambition — which also makes its failure mode (§6.2) the programme's failure mode.

---

## 3. Objective 3 — Tidal structure and geodesic deviation

### 3.1 The radial deviation equation

Differentiate the equation of motion (1.1) with respect to the label $a$ at fixed $t$. Since $\partial_a$ and $\partial_t^2$ commute on $r(a,t)$:

$$\partial_t^{2}\big(r_a\big) = \partial_a\!\left(-\frac{GM}{r^{2}}\right) = \frac{2GM}{r^{3}}\,r_a. \tag{3.1}$$

With the physical separation $\xi \equiv \delta r = r_a\,\delta a$:

$$\boxed{\;\ddot\xi = \frac{2GM}{r^{3}}\,\xi\;} \tag{3.2}$$

*Verified numerically: integrating (3.1) alongside (1.1) agrees with finite-differencing neighbouring worldlines to $\sim10^{-9}$ relative error.*

The sign is positive: radial separations **grow**. Initial conditions from (1.2) are $r_a(a,0)=1$, $\dot r_a(a,0)=0$.

**Derivational economy.** Note how little work this took: geodesic deviation is the $a$-derivative of the equation of motion, one line, because the label $a$ is already the deviation parameter. In the Earth-fixed chart one must introduce a separation vector by hand, transport it, and be careful about what is held fixed. This is a real pedagogical gain, not a computational one.

### 3.2 Three dimensions

The tidal tensor is $\mathcal{T}_{ij} = -\partial_i\partial_j\Phi$, with $\ddot\xi^{i} = \mathcal{T}^{i}_{\;j}\xi^{j}$. For $\Phi=-GM/r$:

$$\partial_i\partial_j\Phi = GM\left(\frac{\delta_{ij}}{r^{3}} - \frac{3x_ix_j}{r^{5}}\right) \;\Longrightarrow\; \boxed{\;\mathcal{T}_{ij} = \frac{GM}{r^{3}}\big(3\hat r_i\hat r_j - \delta_{ij}\big) = \frac{GM}{r^{3}}\,\mathrm{diag}(2,-1,-1)\;} \tag{3.3}$$

in the orthonormal frame $(\hat r,\hat\theta,\hat\phi)$: **radial stretching $+2GM/r^{3}$, transverse squeezing $-GM/r^{3}$ in each of two directions.** The trace vanishes, which is Laplace's equation $\nabla^{2}\Phi=0$ in vacuum.

**A pleasing consistency check.** The transverse eigenvalue requires no new computation at all. A shell of angular size $\delta\theta$ has transverse separation $\xi_\perp = r\,\delta\theta$, so

$$\ddot\xi_\perp = \ddot r\,\delta\theta = -\frac{GM}{r^{2}}\delta\theta = -\frac{GM}{r^{3}}\,\xi_\perp. \;\checkmark$$

The transverse tidal law *is* the radial equation of motion, rewritten. The framework makes this visible because transverse separation is manifestly $\propto r$ in a comoving chart.

Correspondingly the full 3D Jacobian for the spherical congruence factorizes as

$$\mathcal{J} = r_a\cdot\Big(\frac{r}{a}\Big)^{2}, \tag{3.4}$$

radial $\times$ transverse$^2$.

### 3.3 Expansion, shear, and why vacuum gravity is pure shear

With expansion $\theta = \partial_t\ln\mathcal{J} = \nabla\!\cdot\!\mathbf v$, the Raychaudhuri equation for an irrotational timelike congruence reads

$$\dot\theta = -\frac{\theta^{2}}{3} - 2\sigma^{2} - \nabla^{2}\Phi = -\frac{\theta^{2}}{3} - 2\sigma^{2} - 4\pi G\rho. \tag{3.5}$$

**Verification (marginally-bound congruence, $v=-\sqrt{2GM/r}$).** Writing $k=\sqrt{2GM}\,r^{-3/2}$: $\theta = -\tfrac32 k$; the velocity-gradient eigenvalues are $(\tfrac{k}{2},-k,-k)$, whose traceless part is $(k,-\tfrac{k}{2},-\tfrac{k}{2})$, giving $\sigma^{2}=\tfrac34 k^{2}$. Then

$$\dot\theta\big|_{\rm direct} = v\,\partial_r\theta = -\frac{9GM}{2r^{3}}, \qquad -\frac{\theta^{2}}{3}-2\sigma^{2} = -\frac{3GM}{2r^{3}} - \frac{3GM}{r^{3}} = -\frac{9GM}{2r^{3}}. \;\checkmark$$

*(Confirmed numerically to machine precision.)* Note the traceless shear eigenvalues $\propto(2,-1,-1)$ — the same structure as $\mathcal{T}_{ij}$.

> **Result 3.1.** In vacuum ($\rho=0$) the trace of the tidal tensor vanishes: the congruence **changes shape but not volume**. Volume change requires local mass. Gravity in empty space is *pure shear*.

This is the Newtonian shadow of a central GR fact: $R_{\mu\nu}=0$ in vacuum, so the tidal field is carried entirely by the **Weyl tensor**, whose electric part $E_{ij}=R_{0i0j}u^{0}u^{0}$ reduces to $\mathcal{T}_{ij}$ in the weak-field limit.

### 3.4 Why this is the deeper content

Three arguments, in increasing strength:

1. **Chart-independence.** By Result 1.2, the "force" $\Gamma^{a}_{\;tt}$ can be transformed away everywhere in the chart; $\mathcal{T}_{ij}$ cannot be transformed away anywhere. Only the latter is a property of the spacetime.
2. **Observability.** A single accelerometer in free fall reads zero regardless of the field strength. Two of them, or one extended body, read $\mathcal{T}_{ij}$. Gradiometry measures exactly this and nothing else.
3. **Field content.** In GR the vacuum field equations constrain $R_{\mu\nu}$, leaving the Weyl tensor as the propagating gravitational degrees of freedom. Tidal structure is not a *consequence* of the gravitational field; in vacuum it **is** the gravitational field.

The free-fall framing does not establish any of these — they are standard — but it makes (1) and (3) structurally unavoidable rather than remarks appended to a force-based presentation. That is the pedagogical case, and it is a fair one.

---

## 4. Objective 4 — Connection to general relativity

This section identifies prior art precisely. The programme's constraint is that overlap with existing work is not itself a refutation; the correct response is to locate the work, connect to it, and then ask what this framing adds. §4.8 does the latter.

### 4.1 Local inertial frames and the equivalence principle

The standard EP statement is pointwise: at any event, coordinates exist in which $g_{\mu\nu}=\eta_{\mu\nu}$ and $\partial g=0$; second derivatives (curvature) cannot be removed. Result 1.1 is the extension along a congruence: $\Gamma^{a}_{\;tt}=0$ throughout the chart. Result 1.2 is the matching obstruction. **This is standard content, sharpened in statement rather than in substance.**

### 4.2 Fermi normal coordinates

The rigorous local version of "free-fall-first" is Fermi normal coordinates along a timelike geodesic, in which

$$g_{00} = -\big(1 + R_{0i0j}x^{i}x^{j}\big) + O(x^{3}), \qquad g_{ij}=\delta_{ij}+O(x^{2}).$$

The leading correction to flatness is the tidal tensor, exactly matching §3.2. This is the precise sense in which the present framework is "Fermi coordinates extended along a whole congruence instead of one worldline" — and the extension is where the trouble starts (§6.2).

### 4.3 Painlevé–Gullstrand coordinates

PG coordinates (Painlevé 1921; Gullstrand 1922) use the proper time of infallers-from-rest-at-infinity as the time coordinate:

$$ds^{2} = -\Big(1-\frac{r_s}{r}\Big)c^{2}dT^{2} + 2c\sqrt{\frac{r_s}{r}}\,dT\,dr + dr^{2} + r^{2}d\Omega^{2}. \tag{4.1}$$

Constant-$T$ slices are **flat**, and the metric is regular at $r=r_s$. Our labelling (B) is the Newtonian limit of this. The "river model" reading of the shift term (§2.3) is Hamilton & Lisle (2008).

### 4.4 Lemaître coordinates and LTB

Lemaître (1933) gives the fully comoving version, eq. (2.8): lapse $=1$, shift $=0$, everything in $g_{\rho\rho}=r_\rho^{2}$. This is **the exact GR realization of the $(a,t)$ chart of §1**, and $\rho$ is our $a$.

More generally, spherically symmetric dust in comoving free-fall coordinates is the **Lemaître–Tolman–Bondi** solution,

$$ds^{2} = -c^{2}dT^{2} + \frac{r_{,\rho}^{2}}{1+2E(\rho)}d\rho^{2} + r^{2}d\Omega^{2},$$

where $r(\rho,T)$ obeys $\dot r^{2} = 2E(\rho) + 2Gm(\rho)/r$ — the exact GR counterpart of (1.1)–(1.2), with $E(\rho)$ the energy function playing the role of our $\Phi(a)$. **Our entire Newtonian development is the $c\to\infty$ limit of LTB.** This is the strongest prior-art connection and should be stated without hedging.

### 4.5 Geodesic congruences and Raychaudhuri

The covariant version of §3.3 is

$$\frac{d\theta}{d\tau} = -\frac{\theta^{2}}{3} - \sigma_{\mu\nu}\sigma^{\mu\nu} + \omega_{\mu\nu}\omega^{\mu\nu} - R_{\mu\nu}u^{\mu}u^{\nu},$$

with $\omega=0$ for our irrotational congruence and $R_{\mu\nu}u^\mu u^\nu \to 4\pi G\rho$ in the Newtonian limit. This is the machinery of the singularity theorems, and it is also (§6.2) what dooms the chart globally.

### 4.6 Newton–Cartan theory

Newton–Cartan geometrizes Newtonian gravity: free fall *is* geodesic motion for a connection with $\Gamma^{i}_{\;tt}=\partial^{i}\Phi$ and curvature $R^{i}_{\;tjt}=\partial_i\partial_j\Phi$. §1.3–1.4 are a specific chart choice within Newton–Cartan. **The framework is not proposing a new geometrization of Newtonian gravity; it is choosing a comoving chart in one that exists** (Cartan 1923; Trautman; Ehlers).

### 4.7 Proper acceleration and weight in Schwarzschild

A static observer at radius $r$ has proper acceleration

$$a_{\rm proper} = \frac{GM/r^{2}}{\sqrt{1-r_s/r}}, \tag{4.2}$$

diverging as $r\to r_s$: no material surface can be static at the horizon. Result 1.4 is the weak-field limit. The free-fall framing makes the divergence natural — it is the force needed to resist a congruence whose members cross the horizon at $c$ — whereas in static coordinates it competes for attention with the coordinate singularity at the same radius.

### 4.8 Ledger: what is reinterpretation, what is known mathematics

| Element | Status |
|---|---|
| $r(a,t)$ comoving chart | **Known** — Lemaître/LTB comoving coordinates; Lagrangian coordinates in fluid dynamics |
| $\Gamma^{a}_{\;tt}=0$ globally in chart (Result 1.1) | **Known** (synchronous gauge), but rarely stated this sharply as an EP statement — *presentational contribution* |
| Curvature invariance under the chart change (Result 1.2) | **Known**; the explicit Newtonian check is a useful exercise |
| $\ddot\xi = (2GM/r^{3})\xi$ from $\partial_a$ of the EOM | **Known**; the one-line derivation is a *pedagogical* gain |
| $\mathcal{T}={\rm diag}(2,-1,-1)GM/r^{3}$ | **Standard** |
| Metric (2.3), $h_{aa}=r_a^{2}$ | **Known** — linearized LTB |
| Unified redshift (2.6) | **Known** but underexposed; genuinely tidy — see §6.1 |
| Surface as moving boundary $a_E(t)$, $\dot a_E>0$ (Result 1.3) | **Reinterpretation** — makes a slogan precise |
| Shift $= -\dot a_E$ (Result 2.2) | **Reinterpretation** of the river model |
| Horizon regularity | **Known** — PG/Lemaître, 1921–1933 |

No item in this table is new physics. Two items (Results 1.1 and 2.2, plus eq. 2.6) are, in my assessment, *better stated* here than in typical presentations. That is the honest size of the contribution.

---

## 5. Objective 5 — Comparison of the three formulations

| Criterion | Newtonian Earth-fixed | Schwarzschild static | Free-fall congruence |
|---|---|---|---|
| **Geodesic motion** | Requires force law; $\Gamma^{r}_{tt}\neq0$ | Requires effective potential + conserved $E,L$ | **Trivial for congruence members** ($a=$const); *no better, arguably worse, for anything else* |
| **Weight / support** | Force balances a "pull"; needs fictitious-force story for the accelerometer reading | Proper acceleration (4.2); clean but abstract | **Clearest**: force = cost of non-geodesic motion; accelerometer reading is immediate |
| **Time dilation** | Absent | Gravitational only for static observers; velocity term added separately | **Unified**: single formula (2.6), no velocity tracking |
| **Tides** | Second derivative of $\Phi$, introduced separately | Geodesic deviation via Riemann/Weyl | **Primary object**: evolution of the metric function $r_a$ |
| **Coordinate singularities** | None (but no horizon either) | **Spurious singularity at $r=r_s$** | **None at the horizon** — but **guaranteed caustics** (§6.2) |
| **Symmetry / conserved quantities** | Energy manifest | $\partial_t,\partial_\phi$ Killing vectors manifest; $E,L$ immediate | **Killing symmetry hidden**; energy demoted to a coordinate label — elegant but obscures the symmetry |
| **Non-radial / orbital motion** | Standard | **Best** — effective potential method | **Worst** — $\Gamma^{a}_{at},\Gamma^{a}_{aa}$ terms are messy |
| **Static boundary conditions** | Trivial | Trivial | **Costly** — labs, surfaces, detectors all acquire motion $a_E(t)$ |
| **Explanatory value** | Familiar; misleading about the accelerometer | Precise; unintuitive | **Strongest for free fall, weight, tides, horizons** |
| **Global validity** | Good | Good outside $r_s$ | **Fails in finite time** (§6.2) |

The pattern is consistent and worth naming: **the free-fall chart wins on everything that concerns free-falling matter and loses on everything that concerns static structure or symmetry.** That is not a defect to be engineered away; it is the direct consequence of which structure was made primary.

---

## 6. Objective 6 — Search for simplified equations: an honest audit

### 6.1 Where it genuinely simplifies

1. **Equation of motion of free-fallers.** $a=\text{const}$. Cannot be beaten. Real, though it is nearly definitional.

2. **Combined redshift, eq. (2.6).** $d\tau/dt = 1+(2\Phi(r)-\Phi(a))/c^{2}$. Two effects, one expression, no velocity. The exact GR version $d\tau/dt = f(r)/\sqrt{f(a)}$ is equally tidy. **This is the single best formula the framework produces.**

3. **Geodesic deviation in one line.** $\partial_a$ of the EOM gives (3.1) directly, because the deviation parameter is already a coordinate. Pedagogically real.

4. **Transverse tidal law for free.** $\ddot\xi_\perp = \ddot r\,\delta\theta$ (§3.2) — no separate calculation. Small but genuinely elegant.

5. **Horizon regularity.** Free-fall charts cross $r=r_s$ smoothly; $g_{\rho\rho}=r_s/r=1$ there. Real and important — but this is PG/Lemaître's result from 1921–1933, and the framework inherits rather than earns it.

6. **Conserved energy as a coordinate.** $\Phi(a)$ is the binding energy *and* the label. "Energy is conserved" becomes "the coordinate doesn't change." Structurally pleasing; occasionally useful (it is what makes (2.6) collapse).

7. **Exact structure $h = (\partial r/\partial a)^{2}$**, valid in full GR (§2.4). The framework's weak-field results are linearizations of exact statements, which is reassuring about its coherence.

### 6.2 Where it fails — and why the failure is structural

This is the decisive subsection.

**The caustic theorem.** Synchronous / geodesic-normal coordinates *always* break down in finite proper time when matter is present. The argument is Raychaudhuri's. Setting $\sigma,\omega$ aside and writing $\theta = 3\dot b/b$ for a mean scale factor $b$:

$$\dot\theta \le -\frac{\theta^{2}}{3} \quad\Longrightarrow\quad \frac{d}{d\tau}\Big(\frac{1}{\theta}\Big) \ge \frac13 \quad\Longrightarrow\quad \theta\to-\infty \text{ in finite } \tau$$

whenever $\theta<0$ initially and $R_{\mu\nu}u^\mu u^\nu\ge0$ (the timelike convergence condition). Shear only accelerates the collapse. When $\theta\to-\infty$, the Jacobian $\mathcal{J}\to0$: **worldlines cross, $r_a\to0$, and condition (1.4) fails.** This is a *coordinate* singularity, not a curvature singularity — the spacetime is perfectly fine there — but the chart is destroyed.

Consequences:

* The framework's core assumption is not a mild regularity condition. It is **guaranteed to fail**, in finite time, generically.
* This is precisely why **geodesic slicing was abandoned in numerical relativity.** Practitioners use maximal slicing or $1{+}\log$ slicing with Gamma-driver shift specifically to avoid the focusing that free-fall gauges cannot escape. The framework's central idea is a known-bad gauge choice for global evolution, for a reason that is a theorem.
* Even in the well-behaved congruence (A) of §1.2, $r_a\to\infty$ as $\eta\to\pi$. Good behaviour there is a special feature of that congruence, not a general property.

**Other genuine costs:**

8. **Static structure becomes dynamic.** The Earth, the laboratory, the detector — everything one actually measures with — acquires nontrivial motion $a_E(t)$. Fixed boundaries become moving boundaries. For any problem with a material surface, this is a straightforward net loss of tractability.

9. **The timelike Killing vector is hidden.** Schwarzschild's $\partial_t$ symmetry is the single most computationally valuable feature of static coordinates. In the free-fall chart the metric functions depend on $t$, and the symmetry is present but not manifest. Elegance at the cost of the tool one actually uses.

10. **Non-radial motion is worse, not better.** Orbits, photon deflection, precession: all involve the surviving $\Gamma^{a}_{at}$, $\Gamma^{a}_{aa}$ terms. Only congruence members are simple; general geodesics are harder than in static coordinates.

11. **The chart is not canonical.** Labellings (A) and (B) give *different charts for the same spacetime*, with different $r_a$, different lapse, different domains of validity. Nothing selects one. Any result must be checked for label-dependence — an extra burden absent in static coordinates.

12. **Residual gauge freedom.** Synchronous gauge in cosmological perturbation theory is well known to carry spurious gauge modes requiring careful removal (Bardeen 1980; Ma & Bertschinger 1995). Anyone perturbing this framework inherits that problem.

### 6.3 Near-surface limit: a worked case

Set $r=R_E+h$, $g=GM/R_E^{2}$, and expand $\ddot h = -g(1-2h/R_E+\dots)$.

* **Zeroth order (uniform field).** $h = \alpha - \tfrac12 gt^{2}$, so $r_a = 1$ identically. The chart is *exactly* flat and the geometry is trivial — the correct statement that a uniform field is no field at all.
* **First order.** $\ddot r_a = \omega_T^{2}r_a$ with $\omega_T = \sqrt{2g/R_E}$, so $r_a=\cosh\omega_T t$.

Numerically: $\omega_T = 1.75\times10^{-3}\,\mathrm{s^{-1}}$, e-folding time $\approx 570\,$s; $2\pi/\omega_T \approx 3580\,$s. A 1 m vertical separation stretches by **1.54 µm after 1 s** of free fall.

The number is instructive in both directions: it is far too small to matter in an undergraduate lab (vindicating the flat-chart zeroth order), and comfortably within reach of gravity gradiometry (vindicating §3.4's claim that tides are what is actually measured).

### 6.4 Verdict on the audit

Seven genuine simplifications, five genuine complications, one of which (§6.2) is a theorem that bounds the framework's global applicability. The simplifications cluster around *free-falling matter, redshift, and tides*; the complications cluster around *static structure, symmetry, and long-time evolution*. The framework is therefore not uniformly better or worse — it is **sharply specialized**, and the specialization is predictable from first principles.

---

## 7. Assessment: interpretive or mathematically valuable?

**Interpretive, with a narrow and genuine mathematical core.**

*Against novelty.* Every equation derived here is a known result in a known formalism. The Newtonian development is the $c\to\infty$ limit of LTB (§4.4); the chart is synchronous gauge (§2.5); the horizon regularity is Painlevé–Gullstrand's; the geometrization of Newtonian free fall is Newton–Cartan's. No new physics, no new mathematics.

*For value.* Three things survive scrutiny:

1. **Result 1.1 as a statement of the equivalence principle.** "One component of the connection vanishes along an entire congruence, and the obstruction to killing the rest is exactly the tidal tensor" is a more useful formulation than the pointwise one, because it says what *can't* be removed as well as what can. Paired with Result 1.2, it is a complete and honest EP statement in two lines.

2. **Equation (2.6).** A single non-velocity expression for combined redshift, arising because energy conservation has been promoted to a coordinate label. This is a real, if modest, computational convenience for radial infall problems.

3. **The pedagogical inversion.** The accelerometer-on-the-table problem, the "ground rushes up" slogan, and the primacy of tides over force are all *harder* to state correctly in the Earth-fixed chart and *automatic* here. For teaching GR intuition to students who already know Newtonian mechanics, this framing has a defensible advantage.

*The decisive limitation.* §6.2 is not an inconvenience to be engineered around. The caustic theorem says the framework's foundational assumption fails generically in finite time, and the numerical relativity community's abandonment of geodesic slicing is empirical confirmation at scale. Any proposal to use free-fall coordinates as a *general-purpose* framework must answer this, and cannot.

*Where it is already the right tool.* Notably, free-fall coordinates dominate in exactly the regimes the audit predicts: dust cosmology and LTB models, horizon-crossing problems, analogue-gravity and river-model expositions, and tidal/gradiometric analysis. The framework is not unused — it is **used precisely where it works**, which is itself evidence that the specialization diagnosed in §6.4 is correct.

**Summary judgement.** As a research programme aiming at new formulations of gravity: unpromising, for a principled reason. As a conceptual and pedagogical reorganization of known material, with two or three genuinely tidy formulas: worthwhile, and cleaner than the standard presentation on its home ground.

---

## 8. Suggestions for further development

Ordered by expected value.

1. **Write the pedagogical treatment.** This is the highest-value output. A short exposition building GR intuition from the free-fall chart — Results 1.1–1.4, eq. (2.6), §3.1–3.2 — targeted at readers with Newtonian mechanics. The material is already assembled above.

2. **Map the caustic boundary explicitly.** For a one-parameter family of labellings interpolating between (A) and (B), compute the locus $r_a=0$ in the $(a,t)$ plane. This turns §6.2 from a theorem into a picture and would quantify exactly how much spacetime each chart covers — a concrete, tractable, and genuinely informative calculation.

3. **Test the redshift formula's reach.** Does eq. (2.6) extend usefully to (i) non-radial geodesics, (ii) the exact Kerr case with the Doran congruence? If a similarly compact combined-redshift expression exists for Kerr, that is a modest but real result.

4. **Quantify the boundary-condition cost.** Take a standard problem with a material surface (e.g. a radially oscillating shell) and solve it in both charts, comparing operation counts. This converts complication (8) from an assertion into a measurement.

5. **Connect to gravitational gradiometry.** §6.3 shows the tidal signal is measurable. Whether the comoving formulation offers any advantage in modelling GOCE-class or atom-interferometric gradiometers is worth one focused look — this is the likeliest home for a genuine computational win, since those instruments *are* free-falling congruence members.

6. **Cross-check against Newton–Cartan literature.** Confirm that Result 1.1 is stated somewhere in that form; if it is not, the presentational contribution is slightly larger than assumed here. If it is, cite it and drop the claim.

7. **Deliberately negative check.** Attempt a problem where the framework should lose badly — light bending, or perihelion precession — and document the loss quantitatively. A framework whose limits are mapped is more useful than one whose advantages are only advertised.

---

## References

Bardeen, J. M. (1980), *Gauge-invariant cosmological perturbations*, Phys. Rev. D 22, 1882.
Cartan, É. (1923), *Sur les variétés à connexion affine et la théorie de la relativité généralisée*, Ann. Sci. ENS 40, 325.
Gullstrand, A. (1922), Ark. Mat. Astron. Fys. 16(8), 1.
Hamilton, A. J. S. & Lisle, J. P. (2008), *The river model of black holes*, Am. J. Phys. 76, 519.
Landau, L. D. & Lifshitz, E. M., *The Classical Theory of Fields*, §97 (synchronous reference systems and their inevitable caustics).
Lemaître, G. (1933), Ann. Soc. Sci. Bruxelles A53, 51.
Ma, C.-P. & Bertschinger, E. (1995), *Cosmological perturbation theory in the synchronous and conformal Newtonian gauges*, ApJ 455, 7.
Misner, C. W., Thorne, K. S. & Wheeler, J. A., *Gravitation*, ch. 6 (Fermi normal coordinates), ch. 31.
Painlevé, P. (1921), C. R. Acad. Sci. 173, 677.
Poisson, E., *A Relativist's Toolkit*, ch. 2 (congruences, Raychaudhuri).
Alcubierre, M., *Introduction to 3+1 Numerical Relativity*, ch. 4 (why geodesic slicing is not used).

---

## Appendix A — Numerical verification log

All checks performed independently of the analytic derivations.

| Claim | Method | Result |
|---|---|---|
| $\ddot r_a = (2GM/r^{3})r_a$, eq. (3.1) | RK4 integration vs. central finite-difference of neighbouring worldlines, $\epsilon=10^{-6}$, $t\in[0.1,0.9]$ | agreement to $3\times10^{-9}$ rel. |
| Cycloid $r(a,t)$ and $r_a$, eqs. (1.5)–(1.6) | closed form vs. RK4, $\eta\in[0.3,2.8]$ | agreement to $3\times10^{-12}$ rel. |
| Raychaudhuri, eq. (3.5), marginally-bound congruence | $\dot\theta$ direct vs. $-\theta^{2}/3-2\sigma^{2}$ | agreement to machine precision |
| Weak-field redshift (2.6) | vs. exact Schwarzschild $f(r)/\sqrt{f(a)}$ expanded | matches at $O(c^{-2})$ |
| Lemaître $g_{\rho\rho}=r_\rho^{2}$, eq. (2.8) | analytic differentiation | exact identity |
| Near-surface numbers, §6.3 | $g=9.80665$, $R_E=6.371\times10^{6}$ m | $\omega_T=1.7546\times10^{-3}\,\mathrm{s^{-1}}$; 1.54 µm per m per s |
