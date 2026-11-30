# N3 — Symbolic audit of the c₄ bridge — result v0.2

**Changes from v0.1 (review of 2026-11-30, N3 accepted at model level):** (1) a new section gives the analytic k = 0 factorisation of P(ω, k), which shows that the gapless branch is unique; (2) one sentence of the proposed map edit is reworded ("strictly greater" instead of "overestimates"). The run, the script, the outputs, the hashes and the verdict are unchanged. No new run was made. v0.1 is kept unchanged.

**Verdict (spec §4): BRIDGE CORRECTED (model level).**
Inside the mean-field Raman-SOC model (δ = 0, g↑↓ = g, single-minimum phase x > 1, T = 0) only. This is not physical support for Λ and not a link between type (A) and type (B). The count of independent physical support for Q stays zero.

## Protocol record

| item | value |
|---|---|
| spec | `N3_H_BRIDGE_SYMBOLIC_SPEC_v0.4.md`, sha256 `79097f31df72abe81dce05c9ed4d47e8d6992aaa80c2defc8733317b3f83cda7` (v0.3 + the two edits of the final review) |
| script | `n3_h_bridge_symbolic.py`, sha256 `a03217dbf9303b5e067fbf82d04be1dcc6e6d0528a96e9a93044a8505730e4b0`, recorded in `HASHES_BEFORE_RUN.txt` before the run |
| run | one run, 2026-11-30, `python -I n3_h_bridge_symbolic.py --out n3_out.json`, sympy 1.14.0, exit 0, 0.5 s |
| outputs | `n3_out.json` sha256 `a2184c8527f8b405d41806911b21f293ab55d8dc60e828d5a1de9201dc70cb04`; `n3_run_stdout.txt` sha256 `2dfeb46b56703876a5e8bf67b794b43346202fe85052a0d10df85503f564c327` |
| criteria | unchanged after the result; no numerical fitting, no parameter conditions added |

## Results by check

| check | result |
|---|---|
| S0 plain-BEC limit | PASS |
| S1 band expansion (m/M = 1 − 1/x, c₄ = 4E_R²/(m²Ω³)) | PASS |
| S2 Q forms | PASS (spot points 0 ×5) |
| S3 single-band claim (ξ²/4)(1 + Q) | PASS |
| S4 dimensions | PASS |
| S5a stationary GP | PASS |
| S5b Goldstone (det 𝓛(0) = 0) and P(ω, k) = P(−ω, −k) | PASS |
| S5 α₁² roots | one root, positive on x > 1, γ > 0: α₁² = (gn/E_R)(1 − 1/x)·E_R/m = gn/M; unique, so the branch is established |
| S5c α₂ | **α₂ = 0** exactly; the canonical law applies, and Λ_2band is defined |
| S5 Δc² | **0** exactly (spot points 0 ×5): the two-band sound speed equals gn/M |
| S5 ΔΛ | **non-zero** (spot points non-zero ×5, consistent) |
| S5 outcome | **DIFFERENCE** |

## The difference, exactly

ΔΛ = Λ_2band − Λ_1band = − ħ⁴k_R²(Ω + 2gn) / (m²Ω³)

In dimensionless form, with x = Ω/(4E_R) and γ = gn/E_R:

ΔΛ / (ħ²/(mE_R)) = − (γ + 2x) / (16x³).

**Sign (spec §3d sign rule).** The factors γ + 2x and x are each positive on the whole domain x > 1, γ > 0. So **ΔΛ < 0 on the whole admissible domain.**

Δc² = 0, so ξ = ħ/(Mc) is unchanged and the two-band result can be written in the bridge's own variables:

**Λ_2band = (ξ²/4)(1 + Q) + ΔΛ = (ξ²/4)·[1 + Q − γ(γ + 2x)/(4x²(x − 1))].**

This rewrite is algebraic post-processing of the printed expressions, not a new check; it was verified with `cancel` to a zero difference.

## Uniqueness of the Goldstone branch (analytic; added in v0.2)

The script checks det 𝓛(0) = 0, the symmetry P(ω, k) = P(−ω, −k), and that the lowest-order equation has one positive root α₁². det 𝓛(0) = 0 alone does not prove that the gapless mode is unique. The k = 0 structure below closes that gap.

At k = 0, h₀(0) − μ = (Ω/2)(σ_x + 1) − gn. In the spin basis of the lower and upper eigenvectors of σ_x, χ₀ = (1, −1)/√2 and χ₁ = (1, 1)/√2, applied to both the u and the v blocks, 𝓛(0) splits into two independent 2×2 blocks:

- **χ₀ (condensate) channel:** [[gn, gn], [−gn, −gn]]. It is nilpotent (its square is zero), so it has eigenvalue 0 with algebraic multiplicity 2 and a single eigenvector: one Goldstone pair, a Jordan block.
- **χ₁ (upper-spin) channel:** [[Ω, 0], [0, −Ω]], with eigenvalues ±Ω.

Hence

P(ω, 0) = det(𝓛(0) − ħω𝟙) = ħ²ω²(ħ²ω² − Ω²).

- For Ω > 0 there is exactly **one Goldstone pair** (the double root ħω = 0). The other two modes are **gapped** at ħω = ±Ω.
- Only the double zero can produce a branch with ω → 0 as k → 0⁺. That double zero splits into ω ≃ ±α₁k, with the single positive root α₁² = gn/M found in the run.
- So the phonon branch selected in §3c is the unique gapless branch.

This is an analytic statement. Its algebra was confirmed with sympy (the factorisation, and the block form after the change of basis) as a separate check outside the registered script; the script was not changed or re-run.

## Diagnostic, labelled separately (does not enter the verdict)

The total two-band coefficient is

Λ_2band / (ħ²/(mE_R)) = [4x²(x − 1)² − 2γx(x − 2) − γ²(x − 1)] / [16γx³(x − 1)].

- Unlike the single-band Λ_disp, which is positive for every Q ≥ 0 (spec §2), the two-band Λ_2band is **not of one sign** on the whole domain.
- The numerator becomes negative at large γ; for example, at x = 2 it is 16 − γ², so it is negative for γ > 4.
- The statement in spec §2, "Λ_disp > 0 for every Q ≥ 0", holds for the single-band projection only.
- No mechanism is attributed here. Whether the large-γ region lies inside the validity of mean field and of the expansion is not assessed.

## Proposed edit of the map (for review, not applied)

`LAMBDA_INDEPENDENT_EXTRACTION_MAP_v0.5.md` §7, c₄ bridge entry:

- **current:** Λ_disp = (ξ²/4)(1 + Q), an unverified hypothesis (single-band projection).
- **proposed:** In the two-band mean-field Raman-SOC BdG model (δ = 0, g↑↓ = g, x > 1), N3 gives c² = gn/M exactly, α₂ = 0, and
  Λ_disp = (ξ²/4)(1 + Q) − ħ⁴k_R²(Ω + 2gn)/(m²Ω³) = (ξ²/4)[1 + Q − γ(γ + 2x)/(4x²(x − 1))].
  The single-band coefficient is strictly greater than the two-band coefficient throughout the admissible domain (ΔΛ < 0 for x > 1, γ > 0). A model-level statement, not physical support.

The registered map v0.4 and v0.5 are not changed by this note.

## Full printed output

```
N3 symbolic audit -- spec N3_H_BRIDGE_SYMBOLIC_SPEC_v0.4.md -- sympy 1.14.0 -- seed 20261130
========================================================================
S0 plain-BEC limit c4->0, M->m gives hbar^2/(4 m^2 c^2): True; (xi^2/4)(1+Q) == hbar^2/(4M^2c^2)+2c4 hbar^2 M: True  -> PASS
S1 band expansion: p^2 coeff = (Omega*m - 2*hbar**2*k_R**2)/(2*Omega*m**2); == 1/(2M): True; m/M = 1-1/x: True
   p^4 coeff = hbar**4*k_R**4/(Omega**3*m**4); == 4E_R^2/(m^2 Omega^3): True; constant/odd terms zero: True  -> PASS
S2 8gnM^2c4 == (gamma/2)/(x(x-1)^2): True; spot ['0', '0', '0', '0', '0']  -> PASS
S3 single-band: k^2 coeff of E^2/hbar^2 == gn/M: True; k^4/(hbar^2 c^2) == (xi^2/4)(1+Q): True  -> PASS
   Lambda_1band = hbar**2*(8*M**2*c_4*g*n + 1)/(4*M*g*n)
S4 dimensions: every term of Lambda_disp in m^2: True; c4 in energy/momentum^4: True  -> PASS
S5a Psi0 = sqrt(n)(1,-1)/sqrt2 solves stationary GP with mu = E_R - Omega/2 + gn: True  -> PASS
BdG L(k) built (Nambu order u_up, u_dn, v_up, v_dn).
   characteristic polynomial P(omega,k): 17 terms [0.1s]
S5b Goldstone det L(0) = 0: True; P(w,k) = P(-w,-k): True  -> PASS
S5 lowest order of P(omega(k),k) in k: k^2 [0.2s]
   alpha1^2 root: g*n*(Omega*m - 2*hbar**2*k_R**2)/(Omega*m**2)   [in E_R/m: (gamma*x - gamma)/x]  -> positive
S5c alpha2 = 0 + (0)*alpha1 ; alpha2 == 0: True [0.3s]
   c^2_2band = alpha1^2 = g*n*(Omega*m - 2*hbar**2*k_R**2)/(Omega*m**2)
   Delta c^2 = c^2_2band - gn/M = 0  (zero: True)
   Delta c^2 / (E_R/m) = 0
   Lambda_2band = 2 alpha3/alpha1 = -hbar**2*(-Omega**4*m**2 + 4*Omega**3*hbar**2*k_R**2*m + 4*Omega**2*g*hbar**2*k_R**2*m*n - 4*Omega**2*hbar**4*k_R**4 + 8*Omega*g**2*hbar**2*k_R**2*m*n**2 - 16*Omega*g*hbar**4*k_R**4*n - 16*g**2*hbar**4*k_R**4*n**2)/(4*Omega**3*g*m**2*n*(Omega*m - 2*hbar**2*k_R**2)) + (0)*alpha1
   Delta Lambda = Lambda_2band - Lambda_1band = -hbar**4*k_R**2*(Omega + 2*g*n)/(Omega**3*m**2)  (zero: False)
   Delta Lambda / (hbar^2/(m E_R)) = -(gamma + 2*x)/(16*x**3)
S5 -> DIFFERENCE
   sign[Delta_c2] over x>1, gamma>0: {"sign": "0", "boundary": null, "factors": []}
   sign[Delta_Lambda] over x>1, gamma>0: {"sign": "-", "boundary": null, "factors": [{"factor": "gamma + 2*x", "exp": 1, "sign_on_domain": 1}, {"factor": "x", "exp": -3, "sign_on_domain": 1}]}
   spot[Delta_c2] (cross-check only): ['0', '0', '0', '0', '0']
   spot[Delta_Lambda] (cross-check only): ['-721/46080', '-41081/28697814', '-3525/1024', '-687447/17500', '-2908/151263']
========================================================================
VERDICT: BRIDGE CORRECTED (model level)   [0.5 s]
Statement inside the mean-field Raman-SOC model (delta=0, g_ud=g, x>1, T=0) only; not physical support for Lambda.
```
