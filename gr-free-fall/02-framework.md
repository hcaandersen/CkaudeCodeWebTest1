# 2. Mathematical specification of the trajectory-first framework

Status labels used throughout: **[E]** established result (reference in `01-literature-review.md`),
**[D]** derivation done in this project (checked numerically where stated), **[C]** conjecture,
**[S]** speculation, **[L]** demonstrated limitation.

Conventions: signature (−,+,+,+), c = 1, spacetime dimension n = 4 unless stated.

---

## 2.1 Primitive data

**Primitive T0.** A pair (M, F): a set M of *events* and a family F of subsets of M, the *free-fall
worldlines*. The only primitive relation is incidence: "event x lies on worldline γ".

Nothing else is primitive: no metric, no connection, no clocks, no light signals, no distances.

**Regularity assumptions (unavoidable in this continuum version).**

- **R1 (manifold).** M is a smooth 4-manifold and the worldlines are smooth embedded curves.
  This is an assumption about the *kind* of structure, not a geometric structure; it is the one
  item I could not derive from incidence. (Discrete approaches, e.g. causal sets, replace R1 by a
  counting measure and try to recover the manifold as an approximation; that is a different
  programme.)
- **R2 (universality of free fall).** At each event x the set C_x of tangent directions of
  worldlines through x is a non-empty open subset of the projectivised tangent space, and there is
  exactly one worldline through x for each direction in C_x, depending smoothly on (x, direction).
  This is the weak equivalence principle stated without reference to mass, force or geometry:
  *which* path a test body follows depends only on where it starts and in which direction.

R2 is the physical heart of the proposal: it says the trajectories are properties of the world,
not of the bodies. Everything after this is either a *derived structure* or a *testable condition*
on (M, F).

---

## 2.2 The reconstruction ladder

Each rung states what is derived and which condition on (M, F) is needed. Conditions are empirical
claims that could fail; when they fail, the trajectory framework still makes sense but describes
something other than a Lorentzian metric.

### Rung 1: projective structure (condition P)

In any chart, parametrise worldlines through x by x⁰ = t, with w^i = dx^i/dt. R2 gives
d²x^i/dt² = f^i(x, w), a "path geometry" **[E: Douglas 1928]**.

**Condition P (cubic law).** f^i is a polynomial of degree ≤ 3 in w of the special form

  d²x^i/dt² = −Π^i_ab v^a v^b + w^i Π^0_ab v^a v^b,  v = (1, w),

with Π^a_bc symmetric and trace-free (Π^a_ab = 0): 36 functions.

P holds iff the worldlines are the geodesics of some torsion-free affine connection; Π are the
Thomas symbols of the projective class **[E: Thomas 1925, Douglas 1928]**. P is chart-independent
and directly testable from trajectory shapes (Experiment 1). It fails, for example, for charged
particles in an electromagnetic field (Experiment 1 control), and for Finsler-type free fall.

Because the law is polynomial in w, data on the open set C_x fixes Π completely, including the
behaviour of paths in directions outside C_x. *The timelike paths already contain the
would-be null and spacelike geodesics.*

### Rung 2: causal structure (condition Q)

Define x ~ y iff some worldline contains both. In a small neighbourhood U of x, the set
{y : y ~ x} is a double cone with apex x; its boundary is the light cone. Equivalently, the
boundary ∂C_x of the set of free-fall directions is the set of null directions.

**Condition Q.** ∂C_x is a non-degenerate quadric cone of Lorentzian signature.

Q yields a conformal class [g] (9 of the 10 metric components per event) **[E: this is the EPS
"light" structure obtained from particles instead of light; cf. Woodhouse 1973; the fact that
the chronological relation determines the conformal structure is Hawking–King–McCarthy 1976,
Malament 1977]**. If ∂C_x is a non-quadric convex cone one lands in Finsler spacetimes **[E]**.

Light rays are not primitive here. They are *predicted*: null geodesics of [g] lying in ∂C.

### Rung 3: Weyl structure (condition W)

**Condition W (compatibility).** The paths of Π tangent to ∂C_x stay in ∂C (null geodesics of
[g] are limits of free-fall worldlines).

Then there is a unique Weyl connection belonging to both the projective class Π and the conformal
class [g] **[E: Weyl 1921; Ehlers–Pirani–Schild 1972; Matveev–Scholz 2020 for the precise
statement]**. Note that W is a condition on F alone, because both Π and [g] came from F.

### Rung 4: metric (condition I) and the redundancy of clocks

**Condition I (integrability).** The Weyl connection's length curvature vanishes; equivalently Π
is *metrisable*: the linear overdetermined system

  D_a σ^{bc} − (1/5)(δ_a^b D_d σ^{dc} + δ_a^c D_d σ^{db}) = 0

for a symmetric σ^{bc} (D = the connection with symbols Π) has a non-degenerate solution
**[E: Sinjukov; Eastwood–Matveev 2008]**. Then g^{bc} = σ^{bc} |det σ|.

Two routes exist and they are logically different:

- **Route A (cone + paths):** Q + W + I. Gives g up to a constant factor, always **[E: Weyl]**.
- **Route B (paths only):** solve the metrisability system for Π. The solution space has dimension
  m ("degree of mobility", 1 ≤ m ≤ 15). If m = 1 the metric is fixed up to a constant by the
  unparametrised worldlines alone, and Q, W become *predictions* rather than inputs. Generic
  metrics have m = 1; 4D Lorentzian Einstein metrics of non-constant curvature have m = 1 apart
  from special families **[E: Matveev 2012; Kiosak–Matveev; Hall–Lonie]**. Experiment 2 computes m
  for the standard spacetimes.

**Derived: proper time.** Once g is fixed up to a constant, proper time along every worldline is
fixed up to a single global unit. *Clocks are redundant as primitives.* The statement that atomic
clocks read this parameter (the clock hypothesis) becomes an empirical law connecting matter to
(M, F), not part of the definition of geometry. **[E in substance: EPS; Marzke–Wheeler;
Perlick 1987]**

**What is not determined [L].**
1. The global unit of length/time (one constant).
2. Time orientation (the relation ~ is symmetric).
3. When m > 1 (Route B only): the metric itself. The exceptions are physically important:
   maximally symmetric spacetimes (m = 15), FLRW (m = 2), pp-waves. See §3 of
   `03-derivations-examples.md`. Route A resolves all of them, so the cone ∂C is *not* redundant
   in exactly the most symmetric cases.
4. Global topology beyond what the worldlines probe.

### Minimal primitive set — verdict

| Candidate primitive | Status |
|---|---|
| Free-fall worldlines + incidence | **necessary and (given R1, R2, P, Q, W, I) sufficient** |
| Events | needed as the carrier of incidence; in §2.3 they become derived objects ("skies") |
| Proper time | **redundant** (derived up to a global unit) |
| Light signals | **redundant** (cone = boundary of free-fall directions), but the cone itself is needed when m > 1 |
| Relative motion of neighbours | not independent: it *is* the first/second-order content of F |

None of this is new: it is the EPS programme with the particle axioms doing more of the work.
What the project adds is the dual formulation below and the bookkeeping of which rung each
physical phenomenon lives on.

---

## 2.3 Dual picture: the space of trajectories

Let **P** be the set of free-fall worldlines themselves (assume it is a manifold; true for globally
hyperbolic spacetimes, false in general **[L]**). dim P = 2n − 2 = 6.

- An event x is represented by its **sky** S_x = {γ ∈ P : x ∈ γ}, a 3-dimensional submanifold.
- Spacetime is the 4-parameter family {S_x} of 3-submanifolds of a 6-manifold.
- x ~ y iff S_x ∩ S_y ≠ ∅. Causal structure is the intersection pattern of skies.
- A tangent vector to P at γ is a normal Jacobi field along γ (an infinitesimally neighbouring
  free-fall worldline). T_γP is 6-dimensional.
- Along γ, the tangent spaces of the skies of its own events form a curve
  τ ↦ Λ_γ(τ) = T_γ S_{γ(τ)} = {Jacobi fields vanishing at γ(τ)} in the Grassmannian Gr(3, T_γP).
  This is the **Jacobi curve** of γ **[E as mathematics: Agrachev–Gamkrelidze, Agrachev–Zelenko]**.

Everything so far uses only (M, F). Two further facts need the metric:

- P carries a symplectic form ω(J₁, J₂) = g(J₁, ∇_u J₂) − g(∇_u J₁, J₂) (the conserved
  Wronskian) **[E: Souriau; Khesin–Tabachnikov]**.
- Every sky is **Lagrangian** for ω (two Jacobi fields vanishing at the same event have zero
  Wronskian) **[E]**.

So the metric-level structure can be packaged as a triple **(P, ω, {S_x})**: a symplectic
6-manifold with a 4-parameter family of Lagrangian submanifolds. For the analogous statement in
the *Finsler* category this packaging is an equivalence (Álvarez Paiva's solution of Hilbert's
fourth problem in symplectic terms **[E]**); so "ω with Lagrangian skies" is exactly a (generally
Finslerian) clock, and the quadratic/Lorentzian restriction is an additional condition.

For the null analogue (space of light rays, contact structure, Legendrian skies) see Low,
Bautista–Ibort–Lafuente, Chernov–Nemirovski **[E]**. The timelike/symplectic version as a
*foundation* for GR is, as far as I could determine, not developed (see `05-assessment.md` for
the confidence attached to that statement).

---

## 2.4 Curvature as the Schwarzian of the curve of skies

Fix γ, a Darboux basis of T_γP given by initial data (q, p) = (J(0), J̇(0)) in a parallel
orthonormal triad. Let A(τ), B(τ) be the 3×3 solutions of the Jacobi equation J̈ = −K J
(K_ab = R_{a u b u}, the tidal matrix) with A(0) = 1, Ȧ(0) = 0, B(0) = 0, Ḃ(0) = 1.
The sky of γ(τ) is the graph p = S(τ) q with

  **S(τ) = −B(τ)⁻¹ A(τ)** (symmetric).

Define the matrix Schwarzian Sch_τ(S) = ½ [ Ṡ⁻¹ S⃛ − (3/2)(Ṡ⁻¹ S̈)² ].

**Proposition 1 [D].** Ṡ = (BᵀB)⁻¹ > 0 and **Sch_τ(S) = Bᵀ K B⁻ᵀ**. Hence the eigenvalues of the
Schwarzian of the curve of skies are the tidal eigenvalues, and tr Sch_τ(S) = R_ab u^a u^b.

*Proof.* Ṡ = B⁻¹(ḂB⁻¹A − Ȧ) = B⁻¹B⁻ᵀ(ḂᵀA − BᵀȦ) = B⁻¹B⁻ᵀ, using symmetry of ḂB⁻¹ and the
Wronskian ḂᵀA − BᵀȦ = 1. With G = BᵀB: Ṡ⁻¹S̈ = −ĠG⁻¹ = −2BᵀΘB⁻ᵀ (Θ = ḂB⁻¹),
Ṡ⁻¹S⃛ = −G̈G⁻¹ + 2(ĠG⁻¹)², G̈ = 2ḂᵀḂ − 2BᵀKB. Substituting, the Θ² terms cancel and
Sch = BᵀKB⁻ᵀ. ∎ (Checked to 10⁻¹¹ in `experiments/exp0_schwarzian_identities.py`; checked against
actual neighbouring geodesics in Experiment 3.)

**Proposition 2 [D].** (a) A change of Darboux basis acts by S ↦ (aS+b)(cS+d)⁻¹ and conjugates
Sch; the spectrum is a symplectic invariant of the curve of skies. (b) Under reparametrisation
τ = τ(p): Sch_p(S) = τ′(p)² Sch_τ(S) + ½{τ, p}·1.

*Proof of (a).* Any Darboux basis corresponds to another symplectic pair (A′, B′) of solutions;
the proof of Prop. 1 used only the Wronskian normalisation. (b) is the Schwarzian cocycle
(checked numerically, exp0). ∎

Consequences:

1. **Trace-free tidal structure needs no clock.** By (b) a change of parameter shifts Sch by a
   multiple of the identity. The trace-free part of the tidal matrix (eigen-directions and
   eigenvalue *differences*, up to an overall positive factor) is determined by the unparametrised
   curve of skies, i.e. by (M, F) alone. This is the projective Weyl curvature seen along γ.
2. **Projective clock.** There is a parameter p, unique up to fractional-linear maps, in which
   tr Sch_p = 0. It is Thomas's projective parameter **[E]**, here obtained as the natural
   parameter of the curve of skies. It is built from neighbouring *paths* only.
3. **Ricci focusing = mismatch of two clocks [D, reformulation].** Proper time τ and the
   projective clock p are related by

   **{p, τ} = (2/3) R_ab u^a u^b.**

   So Raychaudhuri's focusing term is the Schwarzian derivative of the projective clock with
   respect to the metric clock. In vacuum (Λ = 0) proper time *is* a projective parameter:
   an atomic clock in free fall ticks, up to a Möbius map, at the rate defined by the paths of
   its neighbours.

---

## 2.5 Field equations in trajectory form

**Kinematic identity [E].** For a small ball of test worldlines initially at relative rest around
γ, V̈/V |₀ = −tr K(u) = −R_ab u^a u^b. The right-hand side is *automatically* a quadratic form in u.

**Postulate F (ultralocal focusing).** The focusing rate at an event is determined by the matter
present at that event: R_ab = S_ab[matter].

**Derivation [E; folklore, essentially Einstein 1915; Baez–Bunn 2005 give the ball form].**
The contracted Bianchi identity (an integrability condition of the path structure, not a
dynamical law) gives ∇^a(S_ab − ½ S g_ab) = 0. If the only identically conserved symmetric
tensor built ultralocally from matter is T_ab (plus the metric), then
S_ab − ½ S g_ab = κ T_ab − Λ g_ab, i.e.

  **R_ab u^a u^b = 4πG (ρ + 3P)_u − Λ for every free-fall direction u.**

Inputs beyond (M, F): Postulate F, existence and uniqueness of the conserved T_ab, and the
Newtonian limit to fix κ. For dust *made of free-fall worldlines* conservation is automatic
(geodesic motion + conservation of worldline number), so in a universe of dust the equation is a
statement about trajectories only: the focusing of test trajectories with direction u equals
4πG m n (2γ² − 1) − Λ, where n is the proper density of matter worldlines and γ their Lorentz
factor relative to u.

**Sky form [D, reformulation].** Combining with §2.4:

  **{p, τ} = (8πG/3)(ρ + 3P)_u − (2/3)Λ along every free-fall worldline.**

Vacuum GR (Λ = 0): *for every free-fall worldline, the curve of skies in the Lagrangian
Grassmannian has trace-free Schwarzian in proper time.* de Sitter check: {p, τ} = −2H², solved by
p = tanh(Hτ). ✓

**What this does not do [L].**

- It does not derive Postulate F. Jacobson's thermodynamic argument is the best available
  candidate for a *reason* for F, and it uses null, not timelike, congruences; it then leaves Λ
  as an integration constant. In the timelike form R_ab u^a u^b determines R_ab completely, so Λ
  cannot be an integration constant; it has to appear as a coupling in the source law. In the
  present language: null focusing is blind to the trace part, timelike focusing is not.
- The trace condition is 1 equation per direction u; holding for all u it gives the 10 Einstein
  equations. The remaining 10 curvature components (Weyl) are unconstrained locally. Their
  evolution is governed by the Bianchi identities, which couple a worldline to its neighbours
  through spatial derivatives (curl of the magnetic part). **A rule that evolves the tidal field
  along each worldline using only data on that worldline cannot be general** (silent-universe
  literature; Experiment 4, step 4).
- The magnetic part of the Weyl tensor is invisible to a single irrotational congruence at one
  event; it appears in K(u) for boosted u. A single family of non-intersecting worldlines is
  therefore an incomplete probe; the full set F (all directions at each event) is needed.
  Experiment 3D measures how many directions are required.

**Closed evolution law for one congruence [E, restated].** Label the worldlines of an
irrotational congruence by comoving coordinates y^i, with deviation matrix J^a_i (frame components
of ∂/∂y^i) and Gram matrix h_ij = δ_ab J^a_i J^b_j (the mutual separations). Then in vacuum

  J̈ = −J (³Ric[h] + θΘ − Θ²),  Θ = J⁻¹J̇ (mixed components),

plus two constraints on initial data. This is Einstein's equations in synchronous (Gaussian
normal) gauge, and for dust it is the relativistic Lagrangian formulation of Buchert–Ostermann.
It is a genuinely trajectory-only dynamics ("relative acceleration of neighbours is fixed by the
intrinsic geometry of their mutual separations"), and it is tested, including its failure modes,
in Experiment 4.

**Gauge = choice of congruence [D, interpretive].** The evolution law refers to one congruence;
physical statements must not. Spacetime geometry is the part of the description that is the same
for all congruences drawn from F. Caustics of a particular congruence are coordinate artefacts
of that choice, which is the trajectory-language reason why a metric-free single-congruence
description cannot be the whole story.

---

## 2.6 Summary of assumptions

| # | Assumption | Kind | Could it fail? |
|---|---|---|---|
| R1 | events form a smooth 4-manifold | structural | yes (discreteness); not testable within the framework |
| R2 | one free-fall path per (event, direction) | physical (WEP) | yes; tested to ~10⁻¹⁵ by MICROSCOPE-type experiments |
| P | cubic law (paths are geodesics of a connection) | physical | yes (Finsler, velocity-dependent forces) |
| Q | boundary of free-fall directions is a Lorentzian quadric | physical | yes (Finsler / modified dispersion) |
| W | null paths are limits of free-fall paths | physical | yes |
| I | metrisability / no second clock effect | physical | yes (non-integrable Weyl geometry) |
| F | focusing is fixed ultralocally by matter | physical (dynamics) | yes (any modified gravity) |
| — | T_ab unique conserved source; Newtonian limit | physical | — |

The kinematic half (R1–I) is a reconstruction: no new physics, fewer primitives.
The dynamical half (F) is a postulate in this framework exactly as it is in standard GR.
