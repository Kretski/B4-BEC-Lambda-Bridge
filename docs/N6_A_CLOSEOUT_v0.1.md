# N6-A — Analytical closeout and scope decision

Date: 2026-12-26 | Version 0.1 | Owner decision recorded; draft for repository review, not registered.

## Decision

Close the analytical density-only EOS diagnostic N6-A. Defer the full renormalized one-loop computation N6-B as a separate future BEC research task. Prioritize a separate synthetic test of quantitative dispersion recovery using the exact N3/N5 two-band BdG spectrum. Neither the frozen B2 protocol nor its verdict changes. N3, N4, Stage 2, Shammass R0/R1 and the GW D-series are outside this action.

## Reviewed mathematical result

In the homogeneous symmetric repulsive Raman-SOC mean-field model (zero detuning, x=Omega/(4 E_R)>1, gamma=gn/E_R>0), replace the interaction energy density by a local spin-independent e(n). The stationary chemical potential removes e'(n) from the linearized equation; the density-channel stiffness is n e''(n). Keep all gradients and the spin/Raman Hamiltonian unchanged. Define

    eta = n e''(n)/(gn) - 1
    gamma_eff = gamma (1+eta) > 0
    lambda = Lambda_disp k_R^2
    lambda_local = (x-1)/(2*x*gamma_eff)
                   + 1/(4*x^2*(x-1))
                   - (gamma_eff+2*x)/(8*x^3).

Its derivative with respect to gamma_eff is strictly negative. At the fixed example x=2, gamma=6,

    lambda_local = 1/(4 gamma_eff) - gamma_eff/64
    lambda_MF = -5/96
    d lambda_local/d eta |_(eta=0) = -13/96
    lambda_local < 0 iff eta > -1/3  (gamma_eff > 0).

These are exact identities inside this local functional only. In the illustrative scalar 3D no-SOC EOS with g=4 pi hbar^2 a_s/m, eta=16 sqrt(n a_s^3)/sqrt(pi). Using n a_s^3=gamma(k_R a_s)^2/(8 pi) for the stated 3D comparison scales gives eta approximately 0.044, 0.088, 0.176 at k_R a_s=0.01, 0.02, 0.04, respectively. These are control estimates, not the SOC one-loop correction or a quasi-1D prediction.

The supplied independent review confirms the identities and scalar EOS derivative. No registered N6 simulation or loop integral was run. The review does not certify momentum-dependent corrections.

## Outstanding research (deferred, not passed)

A real quantum SOC calculation must include frequency/momentum dependent retarded self-energy, spin and gradient corrections, condensate/chemical-potential consistency, renormalization and Ward identity, gapless-pole extraction, possible nonanalytic terms and numerical uncertainty. A scalar 3D LHY formula must not be transplanted into a quasi-1D gas. The local sign threshold is NOT a robustness bound on the actual quantum correction. Laboratory feasibility remains NOT QUALIFIED.

Archive the proposed N6-B work in N6_BEYOND_MEAN_FIELD_SPEC_v0.1.md; before any later run, review the diagram list, conventions, scalar control and published SOC sound-speed reproduction, weak-gas scaling and numerical gates. Define a finite time budget and a stop rule before implementation. This closeout does not authorize or certify those gates.

## Status

- N6-A: LOCAL DIAGNOSTIC REVIEWED / ANALYTICALLY CLOSED.
- N6-B: DEFERRED / NOT ESTABLISHED.
- Full beyond-mean-field sign: OPEN.
- Laboratory feasibility: NOT QUALIFIED.
- No new physical evidence for B4 or gravitational Lambda.
- Frozen B2 remains V4 (detection, sign and shape, not quantitative).
- No repository file or tag changed; no commit/push performed.

Sources: N6_BEYOND_MEAN_FIELD_SPEC_v0.1.md (SHA-256 0b93830e7a94a531c8e95a33fc2b4c7c668f555dda4aa22f778a6d7eef146b2f); N5_PHYSICAL_VALIDITY_REVIEW_v0.2.md (owner-reported commit 1e7ca7c); N3 result (d412e07); supplied independent N6-A review; B2_RESULTS.md at commit edaf625db72b74d01442abd7bd3f1e350bae3845 in residual-first-framework.
