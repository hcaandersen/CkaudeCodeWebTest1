# 1. Literature review

**How the references were checked.** Three search agents checked every citation below against
publisher, ADS, Springer, APS, Numdam and similar records. arXiv and INSPIRE could not be opened
directly from the sandbox, so checks relied on search-result snippets of those records.
Markers: no marker = bibliographic details confirmed by at least one record;
**(?)** = some detail (pages, journal reference, or author list) could not be confirmed;
**(snippet)** = the paper's existence and content are known only from search snippets and
should be opened and read before being relied on. Statements about what a paper *contains* are
from my own knowledge of the literature unless marked.

---

## 1.1 What is already established

### A. Curvature is relative acceleration of free-fall worldlines
- Geodesic deviation as the operational meaning of the Riemann tensor: Pirani 1956 [1].
  Measuring all 20 components with test bodies: Szekeres 1965 [2] ("gravitational compass"),
  Synge 1960 [3], Ciufolini–Demiański 1986 [4] (≥ 4 particles in vacuum, ≥ 6 in general).
- Congruence kinematics: Raychaudhuri 1955 [5]; Ehlers 1961 [6]; Sachs 1961 [7] (null case);
  Ellis 1971 [8] (1+3 covariant formalism: expansion, shear, vorticity, electric and magnetic Weyl).
- Tidal-tensor language for the whole field: Maartens–Bassett 1998 [9], Costa–Herdeiro 2008 [10],
  Owen et al. 2011 [11] (tendex/vortex lines).

### B. Einstein's equation as a statement about free-fall balls
- Baez–Bunn 2005 [12]: the full equation is equivalent to V̈/V|₀ = −4πG(ρ + P_x + P_y + P_z) for
  a small ball of initially comoving test particles, in every local frame. This is the user's
  intuition stated as a theorem, twenty years ago.
- Schmid 2016 [13] **(snippet, apparently unpublished)**: Einstein's equations from Newton's law
  for relative acceleration plus Lorentz covariance, Bianchi identity and conservation.
- Uniqueness of the left-hand side: Lovelock 1971/72 [14]. Alternative uniqueness route from the
  hypersurface-deformation algebra: Hojman–Kuchař–Teitelboim 1976 [15] (?).

### C. Geometry reconstructed from trajectories and signals
- **Ehlers–Pirani–Schild 1972** [16]: light rays → conformal structure; free particles →
  projective structure; compatibility → Weyl structure; an extra axiom → Lorentzian metric.
  Underlying mathematics: Weyl 1921 [17] (projective + conformal fix a Weyl connection).
- Path structures and when they are geodesics of a connection: Douglas 1928 [18], Thomas 1925
  [19], Ehlers–Köhler 1977 [20], Coleman–Korté 1980, 1984 [21].
- Refinements: Woodhouse 1973 [22]; proof of the EPS compatibility step: Matveev–Trautman 2014
  [23], Matveev–Scholz 2020 [24]. Modern reconstructions and critique: Linnemann–Read 2021 and
  Adlam–Linnemann–Read 2022–2025 [25]; J. T. Wheeler 2025 [26] **(snippet)** (EPS with torsion
  and non-metricity).
- Clocks from light and particles: Marzke–Wheeler 1964 [27], Kundt–Hoffmann 1962 [28] (?),
  Perlick 1987 [29] (?). Chronometric alternative (clocks primitive): Synge 1960 [3].
- Closing the Weyl → Riemann gap needs an extra input in every known version: EPS's Riemann
  axiom; quantum matter (Audretsch 1983 [30]; Audretsch–Gähler–Straumann 1984 [31]);
  absence of a second clock effect (Perlick [29]; Lämmerzahl 2001 [32]).
- Causal structure alone gives the conformal metric: Kronheimer–Penrose 1967 [33],
  Hawking–King–McCarthy 1976 [34], Malament 1977 [35]. Discrete version: causal sets [36].
- If the quadratic-cone assumption is dropped: Finsler spacetimes (Tavakol–Van den Bergh 1985
  [37]; Lämmerzahl–Perlick 2018 [38]).

### D. Unparametrised geodesics alone almost determine the metric
- Matveev 2012 [39]: generic 4D metrics are fixed (up to a constant) by their unparametrised
  geodesics; algorithm to reconstruct; classification of the exceptions.
- Kiosak–Matveev 2009 [40]; Hall–Lonie 2007–2011 [41]: Einstein spaces are geodesically rigid
  unless of constant curvature; vacuum exception: pp-waves; generic FLRW metrics belong to a
  projectively related family of FLRW metrics.
- The linear metrisability system: Sinjukov 1979 [42] (?), Eastwood–Matveev 2008 [43],
  Bryant–Dunajski–Eastwood 2009 [44] (?).
- **Cosmological consequence already drawn:** Nurowski 2010 [45]: FLRW metrics that are not
  isometric share the same geodesics, one being pure dust and the others dust plus a
  cosmological-constant-type term, so geodesics alone cannot detect dark energy.
  Reply: Gibbons–Warnick 2010 [46]: redshifts and distances are not projectively invariant.
  Related: Gibbons–Warnick–Werner 2008 [47] (?), Casey–Dunajski–Gibbons–Warnick 2011 [48].

### E. The space of geodesics
- Symplectic structure on the space of timelike geodesics, contact on null: Souriau 1970 [49],
  Khesin–Tabachnikov 2009 [50], Beem–Low–Parker 1996 [51]; Iglesias-Zemmour 2025 [52] **(snippet)**.
- Null case as a reconstruction programme: Low 1989, 2001 [53]; Chernov–Nemirovski 2010 [54];
  Bautista–Ibort–Lafuente 2014 onward [55] (events as "skies", spacetime recovered as the space
  of skies); LeBrun 1983 [56] (complex case).
- Jacobi curves in the Lagrangian Grassmannian and their curvature: Agrachev–Gamkrelidze 1997
  [57], Agrachev–Zelenko 2002 [58], Agrachev–Barilari–Rizzi [59]; Lagrangian Schwarzian:
  Ovsienko 1993 [60].
- **Directly relevant recent work (snippet-level only, must be read):** Holland–Sparling,
  "Sachs equations and plane waves" I–VI, 2024–26 [61] (plane-wave curvature as the Schwarzian
  of a curve in the Lagrangian Grassmannian; Raychaudhuri as its trace); Bautista et al. 2025
  [62] (Jacobi curves of light rays built from tangent spaces of skies, conformal curvatures).
- Finsler metrics with prescribed geodesics ⇔ symplectic forms on the space of lines with
  Lagrangian point-sets: Álvarez Paiva 2005 [63].

### F. Field equations without a fundamental metric, and emergent gravity
- Purely affine and connection formulations: Eddington 1921 [64], Schrödinger 1950 [65],
  Kijowski–Werpachowski 2007 [66], Krasnov 2011 [67] (?).
- Curvature/frame-based evolution systems: Friedrich 1996 [68], Estabrook–Robinson–Wahlquist
  1997 [69], van Elst–Uggla 1997 [70], Buchman–Bardeen 2003 [71].
- Lagrangian (comoving-coframe) formulation of Einstein–dust, where the deformation of the
  matter worldlines is the only dynamical variable: Kasai 1995 [72], Buchert–Ostermann 2012 [73].
- Thermodynamic/entanglement derivations: Jacobson 1995, 2016 [74]; Padmanabhan 2010 [75];
  Verlinde 2011 [76]; Sakharov 1967 [77]; Van Raamsdonk 2010 [78]; Parikh–Svesko 2018 [79].
  Λ as an integration constant and the link to unimodular gravity: Padmanabhan–Paranjape 2007,
  Alonso-Serrano–Liška 2020–22, Ellis et al. 2011 [80]. Limits of small-ball arguments:
  Bueno et al. 2016 [81].
- Newton–Cartan theory, where free fall defines a connection that no metric determines:
  Cartan 1923 [82], Friedrichs 1928 [83], Trautman 1963 [84], Malament 2012 [85].
- Geodesic motion as a theorem rather than a postulate: Geroch–Jang 1975 [86] (?),
  Ehlers–Geroch 2004 [87], Weatherall 2011, 2019 [88].

### G. Philosophy
- Dynamical/functionalist views of spacetime: Brown 2005 [89], Knox 2013, 2014 [90].
- Ontic structural realism: Ladyman 1998 [91], Esfeld–Lam 2008 [92].
- Relational dynamics: Barbour–Bertotti 1982 [93], shape dynamics [94]. Operational GR: Hardy
  2016 [95]. Schild's redshift argument [96] (?) and its critics.

---

## 1.2 What has been tried and did not work

1. **Purely local evolution along worldlines ("silent universes").** Matarrese–Pantano–Sáez 1994
   [97] and Bruni–Matarrese–Pantano 1995 [98] dropped the magnetic Weyl tensor so that each dust
   worldline evolves by ODEs. Bertschinger–Hamilton 1994 [99] and Kofman–Pogosyan 1995 [100]
   showed the dropped term is non-zero even in the Newtonian limit; van Elst et al. 1997 [101]
   showed the truncation is consistent only for special (Petrov D, Szekeres-type) solutions.
   *Lesson: trajectory-local rules are not enough; neighbours must exchange information.*
2. **Single-congruence (synchronous) evolution as a general method.** Caustics form generically
   (Penrose 1965 [102] for plane waves; Bondi–Pirani–Robinson 1959 [103]), and the second-order
   ADM system with unit lapse is only weakly hyperbolic (Kreiss–Ortiz 2002 [104]; Frittelli 2004
   [105] (?); Nagy–Ortiz–Reula 2004 [106]).
3. **Deriving the non-linear field equations from small-ball/thermodynamic arguments.** They
   yield the equation of state form but rest on assumptions that do not obviously extend
   (Bueno et al. [81]); Λ stays undetermined in the null versions.
4. **Closing the Weyl → Riemann gap from trajectories alone.** Not achieved; every closure adds
   an axiom (§1.1 C).
5. **"Dark energy is meaningless" from projective equivalence.** Rebutted by Gibbons–Warnick [46].

---

## 1.3 Where openings might exist

Stated with the confidence the searches justify (moderate at best; arXiv full texts were not
readable from here):

- **(a)** No paper was found that derives the Lorentzian metric from free-fall worldlines *alone*,
  with the light cone obtained as the boundary of free-fall directions and no clocks or light
  rays as primitives. The ingredients are all published (C, D above). This is a gap in
  *presentation and bookkeeping*, probably not in mathematics.
- **(b)** No paper was found that takes the symplectic space of *timelike* geodesics with
  Lagrangian skies as the axiomatic starting point, or that writes the *general* Einstein
  equations as a Schwarzian condition on curves of skies. The null/plane-wave versions exist
  ([55], [61], [62]) and are strong partial prior art.
- **(c)** No explicit contrast was found between null focusing (Λ an integration constant) and
  timelike focusing (Λ a coupling in the source law), although each half is well known.
- **(d)** A Lorentzian analogue of Álvarez Paiva's theorem (which symplectic forms on the space
  of timelike paths correspond to Lorentz–Finsler clocks) was not found.

---

## References

[1] F. A. E. Pirani, Acta Phys. Polon. 15, 389–405 (1956); repr. Gen. Rel. Grav. 41, 1215 (2009).
[2] P. Szekeres, J. Math. Phys. 6, 1387–1391 (1965).
[3] J. L. Synge, *Relativity: The General Theory* (North-Holland, 1960).
[4] I. Ciufolini, M. Demiański, Phys. Rev. D 34, 1018 (1986); erratum 35, 773 (1987).
[5] A. K. Raychaudhuri, Phys. Rev. 98, 1123–1126 (1955).
[6] J. Ehlers, Akad. Wiss. Lit. Mainz Abh. Math.-Nat. Kl. 11 (1961) (?pages); transl. Gen. Rel. Grav. 25, 1225–1266 (1993).
[7] R. K. Sachs, Proc. R. Soc. A 264, 309–338 (1961).
[8] G. F. R. Ellis, in *General Relativity and Cosmology* (Varenna Course 47, 1971) 104–182; repr. Gen. Rel. Grav. 41, 581–660 (2009).
[9] R. Maartens, B. A. Bassett, Class. Quantum Grav. 15, 705–717 (1998), arXiv:gr-qc/9704059.
[10] L. F. O. Costa, C. A. R. Herdeiro, Phys. Rev. D 78, 024021 (2008), arXiv:gr-qc/0612140.
[11] R. Owen et al., Phys. Rev. Lett. 106, 151101 (2011), arXiv:1012.4869.
[12] J. C. Baez, E. F. Bunn, Am. J. Phys. 73, 644–652 (2005), arXiv:gr-qc/0103044.
[13] C. Schmid, arXiv:1607.08661, arXiv:1609.02195 (2016) (snippet).
[14] D. Lovelock, J. Math. Phys. 12, 498–501 (1971); 13, 874–876 (1972).
[15] S. A. Hojman, K. Kuchař, C. Teitelboim, Ann. Phys. 96, 88 (1976) (?pages).
[16] J. Ehlers, F. A. E. Pirani, A. Schild, in *General Relativity: Papers in Honour of J. L. Synge* (Clarendon, 1972) 63–84; repr. Gen. Rel. Grav. 44, 1587 (2012).
[17] H. Weyl, Nachr. Ges. Wiss. Göttingen, Math.-Phys. Kl. 1921, 99–112.
[18] J. Douglas, Ann. of Math. 29, 143–168 (1927–28).
[19] T. Y. Thomas, Proc. Natl. Acad. Sci. USA 11, 199–203 (1925).
[20] J. Ehlers, E. Köhler, J. Math. Phys. 18, 2014–2018 (1977).
[21] R. A. Coleman, H. Korté, J. Math. Phys. 21, 1340–1351 (1980); J. Math. Phys. 25, 3513 (1984).
[22] N. M. J. Woodhouse, J. Math. Phys. 14, 495–501 (1973).
[23] V. S. Matveev, A. Trautman, Commun. Math. Phys. 329, 821–825 (2014), arXiv:1302.2329.
[24] V. S. Matveev, E. Scholz, Gen. Rel. Grav. 52 (2020), arXiv:2001.01494.
[25] N. Linnemann, J. Read, arXiv:2112.14063; E. Adlam, N. Linnemann, J. Read, arXiv:2211.05672, arXiv:2208.07249; *Constructive Axiomatics for Spacetime Physics* (OUP, 2025).
[26] J. T. Wheeler, arXiv:2404.03815; Gen. Rel. Grav. 57:31 (2025) (snippet).
[27] R. F. Marzke, J. A. Wheeler, in *Gravitation and Relativity*, eds. Chiu & Hoffmann (Benjamin, 1964) 40–64.
[28] W. Kundt, B. Hoffmann, in *Recent Developments in General Relativity* (Pergamon, 1962) (?).
[29] V. Perlick, Gen. Rel. Grav. 19, 1059 (1987) (?end page).
[30] J. Audretsch, Phys. Rev. D 27, 2872–2884 (1983).
[31] J. Audretsch, F. Gähler, N. Straumann, Commun. Math. Phys. 95, 41–51 (1984).
[32] C. Lämmerzahl, Gen. Rel. Grav. 33, 815–831 (2001), arXiv:gr-qc/0103047.
[33] E. H. Kronheimer, R. Penrose, Proc. Camb. Phil. Soc. 63, 481–501 (1967).
[34] S. W. Hawking, A. R. King, P. J. McCarthy, J. Math. Phys. 17, 174–181 (1976).
[35] D. B. Malament, J. Math. Phys. 18, 1399–1404 (1977).
[36] L. Bombelli, J. Lee, D. Meyer, R. D. Sorkin, Phys. Rev. Lett. 59, 521–524 (1987).
[37] R. K. Tavakol, N. Van den Bergh, Phys. Lett. A 112, 23–25 (1985).
[38] C. Lämmerzahl, V. Perlick, Int. J. Geom. Methods Mod. Phys. 15, 1850166 (2018), arXiv:1802.10043.
[39] V. S. Matveev, J. Geom. Phys. 62, 675–691 (2012), arXiv:1101.2069.
[40] V. Kiosak, V. S. Matveev, Commun. Math. Phys. 289, 383–400 (2009), arXiv:0806.3169.
[41] G. S. Hall, D. P. Lonie, Class. Quantum Grav. 24, 3617–3636 (2007); J. Math. Phys. 49, 022502 (2008); Class. Quantum Grav. 26, 125009 (2009); J. Geom. Phys. 61, 381–399 (2011); review: Class. Quantum Grav. 28, 083101 (2011).
[42] N. S. Sinyukov, *Geodesic Mappings of Riemannian Spaces* (Nauka, Moscow, 1979, in Russian) (?).
[43] M. Eastwood, V. Matveev, IMA Vol. Math. Appl. 144, 339–350 (2008), arXiv:0806.3998.
[44] R. Bryant, M. Dunajski, M. Eastwood, J. Differential Geom. 83 (2009), arXiv:0801.0300 (?pages).
[45] P. Nurowski, Rend. Sem. Mat. Univ. Politec. Torino 68, 361–367 (2010), arXiv:1003.1503.
[46] G. W. Gibbons, C. M. Warnick, Phys. Lett. B 688, 337–340 (2010), arXiv:1003.3845.
[47] G. W. Gibbons, C. M. Warnick, M. C. Werner, Class. Quantum Grav. 25, 245009 (2008) (?), arXiv:0808.3074.
[48] S. Casey, M. Dunajski, G. Gibbons, C. Warnick, Phys. Rev. D 83 (2011), arXiv:1101.4375.
[49] J.-M. Souriau, *Structure des systèmes dynamiques* (Dunod, 1970).
[50] B. Khesin, S. Tabachnikov, Adv. Math. 221, 1364–1396 (2009), arXiv:math/0608620.
[51] J. K. Beem, R. J. Low, P. E. Parker, Geom. Dedicata 59, 51–64 (1996).
[52] P. Iglesias-Zemmour, arXiv:2510.05155 (2025) (snippet).
[53] R. J. Low, J. Math. Phys. 30, 809–811 (1989); Nonlinear Anal. 47, 3005–3017 (2001).
[54] V. Chernov, S. Nemirovski, Geom. Funct. Anal. 19, 1320–1333 (2010), arXiv:0810.5091.
[55] A. Bautista, A. Ibort, J. Lafuente, Class. Quantum Grav. 31, 075020 (2014), arXiv:1309.7774; 32, 105002 (2015); survey arXiv:2206.04964.
[56] C. LeBrun, Trans. Amer. Math. Soc. 278, 209–231 (1983).
[57] A. Agrachev, R. Gamkrelidze, J. Dynam. Control Systems 3, 343–389 (1997).
[58] A. Agrachev, I. Zelenko, J. Dynam. Control Systems 8, 93–140 and 167–215 (2002).
[59] A. Agrachev, D. Barilari, L. Rizzi, "Curvature: a variational approach", Mem. AMS, arXiv:1306.5318.
[60] V. Ovsienko, Ann. Fac. Sci. Toulouse (6) 2, 73–96 (1993).
[61] J. Holland, G. Sparling, "Sachs equations and plane waves" I–VI, arXiv:2402.07036, 2405.12748, 2412.10990, 2503.12503, 2603.28206, 2604.17524 (snippet).
[62] A. Bautista et al., "On the classification of Jacobi curves and their conformal curvatures", arXiv:2509.15679 (2025) (snippet).
[63] J. C. Álvarez Paiva, J. Differential Geom. 69, 353–378 (2005).
[64] A. S. Eddington, Proc. R. Soc. A 99, 104 (1921).
[65] E. Schrödinger, *Space-Time Structure* (CUP, 1950).
[66] J. Kijowski, R. Werpachowski, Rep. Math. Phys. 59, 1 (2007), arXiv:gr-qc/0406088.
[67] K. Krasnov, Phys. Rev. Lett. 106, 251103 (2011) (?), arXiv:1103.4498.
[68] H. Friedrich, Class. Quantum Grav. 13, 1451–1469 (1996).
[69] F. B. Estabrook, R. S. Robinson, H. D. Wahlquist, Class. Quantum Grav. 14, 1237–1247 (1997), arXiv:gr-qc/9703072.
[70] H. van Elst, C. Uggla, Class. Quantum Grav. 14, 2673 (1997), arXiv:gr-qc/9603026.
[71] L. T. Buchman, J. M. Bardeen, Phys. Rev. D 67, 084017 (2003), arXiv:gr-qc/0301072.
[72] M. Kasai, Phys. Rev. D 52, 5605–5611 (1995).
[73] T. Buchert, M. Ostermann, Phys. Rev. D 86, 023520 (2012), arXiv:1203.6263.
[74] T. Jacobson, Phys. Rev. Lett. 75, 1260 (1995), arXiv:gr-qc/9504004; Phys. Rev. Lett. 116, 201101 (2016), arXiv:1505.04753.
[75] T. Padmanabhan, Rep. Prog. Phys. 73, 046901 (2010), arXiv:0911.5004.
[76] E. Verlinde, JHEP 04 (2011) 029, arXiv:1001.0785.
[77] A. D. Sakharov, Dokl. Akad. Nauk SSSR 177, 70–71 (1967); repr. Gen. Rel. Grav. 32, 365 (2000).
[78] M. Van Raamsdonk, Gen. Rel. Grav. 42, 2323–2329 (2010), arXiv:1005.3035.
[79] M. Parikh, A. Svesko, Phys. Rev. D 98, 026018 (2018), arXiv:1712.08475.
[80] T. Padmanabhan, A. Paranjape, Phys. Rev. D 75, 064004 (2007); A. Alonso-Serrano, M. Liška, Phys. Rev. D 102, 104056 (2020), arXiv:2008.04805, and arXiv:2112.06301; G. F. R. Ellis, H. van Elst, J. Murugan, J.-P. Uzan, Class. Quantum Grav. 28, 225007 (2011).
[81] P. Bueno, V. S. Min, A. J. Speranza, M. R. Visser, arXiv:1612.04374.
[82] É. Cartan, Ann. Sci. ENS 40, 325–412 (1923); 41, 1–25 (1924).
[83] K. Friedrichs, Math. Ann. 98, 566–575 (1928).
[84] A. Trautman, C. R. Acad. Sci. Paris 257, 617–620 (1963).
[85] D. B. Malament, *Topics in the Foundations of General Relativity and Newtonian Gravitation Theory* (Chicago, 2012).
[86] R. Geroch, P. S. Jang, J. Math. Phys. 16, 65 (1975).
[87] J. Ehlers, R. Geroch, Ann. Phys. 309, 232 (2004), arXiv:gr-qc/0309074.
[88] J. O. Weatherall, J. Math. Phys. 52, 032502 (2011); Stud. Hist. Phil. Mod. Phys. 67, 144 (2019).
[89] H. R. Brown, *Physical Relativity* (OUP, 2005).
[90] E. Knox, Stud. Hist. Phil. Mod. Phys. 44 (2013); Brit. J. Phil. Sci. 65, 863–880 (2014).
[91] J. Ladyman, Stud. Hist. Phil. Sci. 29, 409–424 (1998).
[92] M. Esfeld, V. Lam, Synthese 160, 27–46 (2008).
[93] J. B. Barbour, B. Bertotti, Proc. R. Soc. A 382, 295–306 (1982).
[94] H. Gomes, S. Gryb, T. Koslowski, Class. Quantum Grav. 28, 045005 (2011), arXiv:1010.2481.
[95] L. Hardy, arXiv:1608.06940 (2016).
[96] A. Schild, in *Relativity Theory and Astrophysics I* (AMS, 1967) 1–105; in *Evidence for Gravitational Theories* (Academic Press, 1962) (?).
[97] S. Matarrese, O. Pantano, D. Sáez, Phys. Rev. Lett. 72, 320–323 (1994).
[98] M. Bruni, S. Matarrese, O. Pantano, Astrophys. J. 445, 958–977 (1995).
[99] E. Bertschinger, A. J. S. Hamilton, Astrophys. J. 435, 1 (1994).
[100] L. Kofman, D. Pogosyan, Astrophys. J. 442, 30–38 (1995).
[101] H. van Elst, C. Uggla, W. M. Lesame, G. F. R. Ellis, R. Maartens, Class. Quantum Grav. 14, 1151–1162 (1997).
[102] R. Penrose, Rev. Mod. Phys. 37, 215–220 (1965).
[103] H. Bondi, F. A. E. Pirani, I. Robinson, Proc. R. Soc. A 251, 519–533 (1959).
[104] H.-O. Kreiss, O. E. Ortiz, Lect. Notes Phys. 604 (2002), arXiv:gr-qc/0106085.
[105] S. Frittelli, arXiv:gr-qc/0404071 (?journal).
[106] G. Nagy, O. E. Ortiz, O. A. Reula, Phys. Rev. D 70, 044012 (2004), arXiv:gr-qc/0402123.
[107] P.-M. Zhang, C. Duval, G. W. Gibbons, P. A. Horvathy, Phys. Lett. B 772, 743–746 (2017); Phys. Rev. D 96, 064013 (2017).
[108] K. A. Khan, R. Penrose, Nature 229, 185–186 (1971).
