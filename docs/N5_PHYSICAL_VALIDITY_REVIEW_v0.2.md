# N5 — Physical validity and feasibility of the corrected dispersive c4 bridge

Date: 2026-12-26. Version 0.2 — reviewed analytical result; NOT REGISTERED. 
Revision from v0.1: record the separately supplied review, quantify truncation error and the limits of the sensitivity check, explicitly separate mean-field validity from laboratory qualification, and cross-check bibliographic metadata. The original v0.1 is preserved. No new BdG numerical runs have been performed for this revision.
Scope: N3 mean-field Raman-SOC model only. No N3 rerun, no new data, no frozen-protocol modification. No Git operation. The illustrative point below is chosen analytically, not a pre-registered test or an experimental specification.

## 1. Definitions and exact sign boundary

Use N3 (commit d412e07), map v0.6: delta=0, g_uu=g_dd=g_ud=g>0, uniform stationary lower-band state, total density n, T=0. Omega denotes an energy (not angular frequency). Define u=gn, E_R=hbar^2 k_R^2/(2m), x=Omega/(4E_R)>1, gamma=u/E_R>0, M=m x/(x-1), c^2=u/M, xi=hbar/(Mc). In quasi-1D g and n are the effective 1D coupling and line density.

The corrected result is
```
Lambda_2 = (xi^2/4) [1 + gamma/(2x(x-1)^2)
                        - gamma(gamma+2x)/(4x^2(x-1))].
```
Lambda_2 has units length squared. Multiplication of the bracket by the positive 4x^2(x-1)^2 leaves
```
F = 4x^2(x-1)^2 + 2x(2-x)gamma - (x-1)gamma^2.
```
F has one positive and one negative root. The positive root is
```
gamma_crit = x/(x-1) [2-x + sqrt((2-x)^2 + 4(x-1)^3)].
```
Lambda_2 is positive below this curve and negative above it. At gamma=2x, F=4x^2(x-2)^2 >= 0. Therefore gamma_crit >= 2x, with equality only at x=2. A necessary (not generally sufficient) condition for negative Lambda_2 is gn/Omega>1/2. This rules out the weak-interaction-to-Raman-gap limit for the negative sign; it does NOT rule out the full two-band mean-field theory.

## 2. Stability in the specified ideal model

For p!=0, the lower one-particle dispersion has its unique minimum at p=0 because
```
E_-(p)-E_-(0) = t + Omega/2 - sqrt(Omega^2/4 + 4 E_R t),
t=p^2/(2m).
```
Squaring the two positive quantities shows that the difference is strictly positive when t>0 and Omega>4E_R: t^2+(Omega-4E_R)t>0. At fixed particle number the one-body energy is bounded below by the minimum band energy times N, and the repulsive spin-independent contact term is bounded below by g N^2/(2V), attained at uniform density. The uniform lower eigenstate attains both bounds. Thus it is a global GP energy minimum in the homogeneous finite periodic system. At nonzero momentum the quadratic Hessian is positive definite: its noninteracting part is positive, and the density interaction adds a nonnegative quadratic form. The BdG generator JH is similar to the Hermitian matrix H^(1/2) J H^(1/2) when H>0. Its eigenvalues are real. At p=0 the spectrum contains the Goldstone zero pair and the spin gap +/-Omega. Negative quartic curvature does not imply a dynamical instability; a truncated polynomial must not be extrapolated to arbitrary momentum.

## 3. Exact two-band dispersion and truncation check

In the condensate/upper-spin basis set s=(k/k_R)^2, z=(hbar omega/E_R)^2. The BdG characteristic polynomial is z^2-Az+B=0:
```
A = 16x^2 + (2gamma+8x+8)s + 2s^2
B = s(s+4x-4)[s^2+(4x+2gamma-4)s+8gamma*x].
z_low = 2B/(A+sqrt(A^2-4B)).
```
The latter is the gapless root, written without subtractive cancellation. This follows by evaluating half the trace of the squared BdG matrix and its determinant; the determinant factors into [t(t+Omega)-d^2][(t+2u)(t+Omega)-d^2], with d^2=4E_R t. In dimensionless variables both factors are strictly positive for s>0.

For z_low=a1*s+a2*s^2+a3*s^3+..., coefficient matching gives
```
a1 = 2gamma(x-1)/x
a2 = [a1^2-(2gamma+8x+8)*a1 + B2]/(16x^2)
B2 = (4x-4)(4x+2gamma-4)+8gamma*x
a3 = [(2a1-2gamma-8x-8)*a2-2a1+8x+2gamma-8]/(16x^2)
Lambda_2*k_R^2 = a2/a1.
```
These equations reproduce the N3 coefficient algebraically. The sixth-order term is derived here only as an analytical diagnostic for the validity of the quartic approximation, outside the original N3 scope.

Illustrative point x=2, gamma=6: a1=6, a2=-5/16, a3=31/128; Lambda_2*k_R^2=-5/96. At k/k_R=0.2, k*xi≈0.0816, hbar*omega/Omega≈0.061 (leading order). Leading relative frequency change from the linear phonon is approximately -0.104%; the sixth-order contribution to omega^2 is approximately 3.1% of the quartic contribution. These are illustrative model calculations, not a claim about a real instrument or a measurement-power result.

### 3.1. Independent review record (reported results, not rerun here)

The review supplied by the project owner reports construction of an independent BdG matrix under the homogeneous SU(2)-symmetric, zero-detuning assumptions. The reviewer did not inspect the repository or commits. The reported comparison at 200 randomly selected points in x in [1.1,5], gamma in [0.2,15] agrees with the exact characteristic polynomial to approximately 1e-13, with real spectra in those tested points. The review also reports exact symbolic agreement of the quartic coefficient, sign boundary and illustrative series. The review code, seed, momentum distribution and raw outputs have not been supplied; the numerical statement is therefore attributed to the reviewer, not a registered or independently reproduced run in this document. The general stability statement in Section 2 rests on the analytic proof, not sampling.

At x=2, gamma=6, the reviewer reports:

| k/k_R | Full BdG frequency deviation from ck | Quartic frequency deviation (rounded) | Relative overestimate of absolute deviation |
|---|---:|---:|---:|
| 0.2 | -0.101% | -0.104% | about 3% |
| 0.3 | -0.22% | -0.235% | about 7% |
| 0.5 | -0.53% | -0.653% | about 22–23% |

The full-curve values and approximate error estimates are reviewer-reported; quartic values follow directly from the stated coefficient. They are illustrative model values, not instrument measurements. Do not select k_max from the magnitude of the effect alone. Use the full BdG curve and pre-specify the permissible truncation bias in the context of a measurement design.

## 4. Physical consistency and laboratory conditions

Necessary for the targeted hydrodynamic expansion: k*xi << 1, |hbar omega| << Omega, |hbar omega| << gn, and |hbar k_R p/m| << Omega/2. In addition require |Lambda_2| k^2 << 1 for the perturbative law and compare the actual full BdG root with its quartic truncation across any proposed measurement band. Near Lambda_2=0, relative quartic truncation error and sign-identification power can be poor; the sixth-order contribution cannot be ignored merely because k*xi is small.

For a 3D homogeneous dilute parent with g=4 pi hbar^2 a_s/m, n a_s^3 = gamma (k_R a_s)^2/(8 pi). Large gamma is not equivalent to a large dilute-gas parameter. SOC modifies depletion and beyond-mean-field corrections; the usual 3D dilute-gas parameter alone does not establish accuracy of Lambda_2. For strict quasi-1D use the effective coupling, not the 3D density formula. Away from a confinement-induced resonance, a_s/a_perp <<1 and g_1D≈2 hbar omega_perp a_s. Need gn, k_B T << hbar omega_perp, transverse decoupling (conservatively also E_R, Omega << hbar omega_perp), and M g_1D/(hbar^2 n_1D) <<1 as a low-energy weak-interaction indicator at fixed x away from the critical point. In a finite gas verify phase coherence and small depletion; there is no assumption of true condensation in the infinite 1D system. Use a dimensionally appropriate correction, not a transplanted 3D LHY term.

Formal compatibility example: hold x=2, gamma=6, a_s>0, and H=hbar omega_perp/E_R much larger than 8 fixed; decrease k_R with Omega and omega_perp proportional to k_R^2. Then g_1D scales as k_R^2, n_1D=gamma E_R/g_1D stays finite, M is fixed, M g_1D/(hbar^2 n_1D) tends to zero, and a_s/a_perp tends to zero. At fixed sufficiently large L*k_R, the finite system's size grows, and temperature and spectral resolution must scale down. This is a formal scale hierarchy, not proof that an available Raman apparatus can implement it. Residual differences of scattering lengths, detuning, higher spin levels, heating, finite trap, transverse corrections and density calibration must be checked in that apparatus.

Measurement feasibility: choose nonzero momenta with k_min~2 pi/L sufficiently smaller than k_max. Fit the full calibrated BdG curve and test whether a quartic-only representation is valid over the selected band. Distinguish sound-speed uncertainty, density inhomogeneity and momentum/frequency calibration from curvature. Propagate uncertainty in x,gamma (including their covariance), unequal interactions and detuning; require a sign-resolving uncertainty interval and a successful pre-analysis synthetic gate. Do not assign arbitrary instrument precision or a physical acceptance criterion after seeing residuals. The illustrative ~0.1% frequency shift alone is not a detection threshold.

### 4.1. Interaction and detuning sensitivity — scope and outstanding checks

| Conditions | Lambda_2 k_R^2 | Evidence / limitation |
|---|---:|---|
| x=2, gamma=6, g_ud/g=1, delta=0 | -5/96 | Exact N3/N5 symmetric mean-field result |
| x=2, gamma=6, g_ud/g=0.9, delta=0 | approximately -0.048 | Reviewer-reported finite-difference diagnostic (reported relative error about 0.2%); convention and raw outputs to be independently verified |
| delta!=0 | not evaluated | Requires re-solving the stationary condensate and expanding both propagation directions; no symmetric-quartic-law assumption |
| Joint unequal couplings and detuning | not evaluated | Separate sensitivity study if required for a specified apparatus |

When comparing unequal interactions specify what is held fixed: the two intraspecies couplings, total density and recoil energy or, alternatively, the density-channel coupling. The reported two-point comparison does not establish a general tolerance interval, realistic scattering-length uncertainty, or detuning robustness. Nonzero detuning can break k-reflection symmetry and move the condensate minimum. Refit the background, sound velocities and odd terms; a single even quartic coefficient need not describe the laboratory-frame branches. No new sensitivity grid is authorized or executed here.

### 4.2. Beyond-mean-field correction — principal open physics gate

The reviewer illustrates a 3D parent gas with gamma=6 and k_R a_s=0.02–0.04, giving n a_s^3 approximately 9.5e-5–3.8e-4. These are assumed dimensionless scales, not parameters verified for a particular apparatus. Their square roots are about 0.010–0.020. For an ordinary 3D scalar gas the leading chemical-potential LHY correction relative to gn is 32/(3 sqrt(pi))*sqrt(n a_s^3), approximately 6–12% on this illustrative interval. This is a scale estimate only: neither that ordinary-gas formula nor a fixed percentage of the total energy bounds the SOC-induced correction to the k^4 coefficient. In particular a percentage change in the equation of state cannot be directly compared with a 0.1–0.5% frequency residual; part of the change affects the sound speed, and momentum-dependent self-energy contributions can affect curvature separately. A local equation-of-state-only correction is not sufficient unless the omitted gradient/dynamic terms are bounded.

A future laboratory qualification must specify dimensionality (3D or quasi-1D), compute or bound beyond-mean-field changes in the phonon coefficients and include interaction/detuning/confinement and calibration uncertainties. A sufficient condition for sign preservation at a specified configuration is a justified combined bound |Delta Lambda_total| < |Lambda_MF| (or an uncertainty interval excluding zero under the proposed model and coverage rule). This is a mathematical condition, not an empirically validated tolerance. No physical PASS is assigned. Do not treat the illustrative assumed 10% correction as a bound.

## 5. Verdict

- Sign curve and necessary interaction ratio: analytically established.
- Energetic and linear dynamical stability: established within the homogeneous SU(2)-symmetric repulsive GP model, x>1.
- Controlled low-momentum negative-curvature regime: formally nonempty within that model; example and scale hierarchy provided.
- Quantitative beyond-mean-field validity and experimental reachability for a specified species/apparatus: NOT QUALIFIED; requires lab parameters and uncertainty budget.
- No physical support for a gravitational Lambda, B4 operator matching, or equality of nonlinear and dispersive Lambda. N3/N4 and Stage 2 frozen results stay unchanged.
- Independent review: supplied report confirms the symmetric-model algebra and gives numerical diagnostics; code and raw output not received. No registered replication has been executed in this revision.
- Proposed status: ANALYTICAL CORE REVIEWED / LAB FEASIBILITY NOT QUALIFIED. Analytical closeout only; registration awaits owner approval. Do not reopen N3, N4 or Stage 2.
- A synthetic recovery benchmark using the full BdG curve is an optional separate method test, not a condition for this analytical result and not started here. No Shammass R1 or astrophysical data are accessed.

## References

1. Kretski, B4-BEC-Lambda-Bridge, N3 result v0.2 and independent extraction map v0.6, commit d412e07, https://github.com/Kretski/B4-BEC-Lambda-Bridge
2. Li, Martone & Stringari, *Bose-Einstein condensation with spin-orbit coupling*, arXiv:1410.5526v2, https://arxiv.org/abs/1410.5526; published chapter DOI 10.1142/9789814667746_0005.
3. Martone et al., *Anisotropic dynamics of a spin-orbit-coupled Bose-Einstein condensate*, Phys. Rev. A 86, 063621 (2012), https://doi.org/10.1103/PhysRevA.86.063621
4. Zheng et al., *Properties of Bose gases with the Raman-induced spin–orbit coupling*, J. Phys. B 46, 134007 (2013), https://doi.org/10.1088/0953-4075/46/13/134007
5. Olshanii, *Atomic Scattering in the Presence of an External Confinement and a Gas of Impenetrable Bosons*, Phys. Rev. Lett. 81, 938 (1998), https://doi.org/10.1103/PhysRevLett.81.938
6. Petrov et al., *Regimes of Quantum Degeneracy in Trapped 1D Gases*, Phys. Rev. Lett. 85, 3745 (2000), https://doi.org/10.1103/PhysRevLett.85.3745
7. Khamehchi et al., *Measurement of collective excitations in a spin-orbit-coupled Bose-Einstein condensate*, Phys. Rev. A 90, 063624 (2014), https://doi.org/10.1103/PhysRevA.90.063624 (experimental Bragg technique, not verification of the N5 regime).

Bibliographic metadata for references 2–7 checked against the public arXiv record and publisher-indexed records on 2026-12-26. Full-text verification of each cited physical claim is not asserted.
