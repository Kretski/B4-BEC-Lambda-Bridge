# N3 — Symbolic audit of the c₄ bridge Λ_disp = (ξ²/4)(1 + Q) — specification v0.4

**Status:** specification only. No symbolic or numerical run has been made for N3. Approved by review on 2026-11-30 subject to the two edits listed below, which this version applies.
**Changes from v0.3 (final review, 2026-11-30):** (1) if α₂ ≠ 0, the normalised k⁴ coefficient is reported as a diagnostic C₄^norm and is not called a canonical Λ; no corrected Λ formula is written in that case (§3c, §3d, §4); (2) signs of Δc², ΔΛ (and C₄^norm) are determined over the whole admissible domain x > 1, γ > 0, not over x > 1 alone (§3d).
**Changes from v0.2 (second review, 2026-11-30):** (A) the phonon branch is chosen as the gapless branch from the Goldstone mode, with α₁² derived, not matched to gn/M; (B) S5 has three outcomes, and a difference in the sound speed is reported separately as Δc²; the expansion is for k → 0⁺; S5b separates the Goldstone check from the (ω, k) ↔ (−ω, −k) spectral symmetry.
**Changes from v0.1 (review of 2026-11-30):** explicit Hamiltonian and condensate spinor (§3a); full 4×4 BdG matrix and Nambu ordering (§3b); phonon-branch selection and coefficient extraction through the characteristic polynomial, without relying on `simplify()` (§3c); S1 and S2 made exact (energy reference, momentum, relations between M, x, γ); a DIFFERENCE in S5 is no longer attributed in advance to spinor overlap.
**Task (`LAMBDA_INDEPENDENT_EXTRACTION_MAP_v0.5.md` §8, item 2):** a symbolic check of Λ_disp = (ξ²/4)(1 + Q), and a comparison with the full two-band Bogoliubov spectrum at δ = 0. Note → review → permission → one run. No physical conclusion before data.
**Scope:** the dispersive (type-B) Λ of the canonical law ω² = c²k²(1 + Λk²) in the Raman-SOC BEC model of `SOC_BEC_QUARTIC_NOTE_v0.3.md` §1–2. It does not touch the nonlinear (type-A) Λ, R = 1 + 12Q, the GP test, or any other sector.

## 1. Objects and definitions to be fixed before the run (D1–D5)

| id | object | definition used (from the repo) | to be checked |
|---|---|---|---|
| D1 | lower band | Ẽ(q) = q²/(2M) + c₄q⁴ + O(q⁶), q = ħk a momentum; M ≡ m* with m/M = 1 − 1/x, x = Ω/(4E_R), E_R = ħ²k_R²/(2m) | the expansion from the two-level band E₋(q) at δ = 0 |
| D2 | quartic band coefficient | c₄ = 4E_R²/(m²Ω³) > 0 (note v0.3 §2; units energy/momentum⁴) | the Taylor coefficient and its units |
| D3 | contact parameter | Q ≡ 8 g n M² c₄ (detuning note v0.1; at δ = 0: Q = (γ/2)/(x(x − 1)²), γ = gn/E_R) | equivalence of the two forms |
| D4 | sound speed and length | c² = gn/M; ξ ≡ ħ/(Mc) (Paper 3 convention, map §3; **not** ħ/(√2 Mc)) | consistency with the map's Λ_BEC = ħ²/(4m²c_s²) at c₄ = 0, M = m |
| D5 | canonical Λ | ω² = c²k²(1 + Λk²) with k in m⁻¹, Λ in m² (convention map) | Λ extracted as the k⁴ coefficient of ω² divided by c² |

## 2. The claim under audit (hand derivation, single-band projection)

Single-band Bogoliubov with an arbitrary band: E² = Ẽ(Ẽ + 2gn). With D1, ħω = E:

- E² = (gnħ²/M)k² + ħ⁴k⁴[1/(4M²) + 2gn c₄] + O(k⁶).
- Hence c² = gn/M and **Λ_disp = ħ²/(4M²c²) + 2c₄ħ²M = (ξ²/4)(1 + 8gnM²c₄) = (ξ²/4)(1 + Q).**

Observations to be stated, not proved by the run:
- In this model Λ_disp > 0 for every Q ≥ 0 (c₄ > 0). The threshold Q > 1 of the SOC note belongs to the **nonlinear** Λ (type A, Λ ∝ −C). The dispersive Λ_disp has no threshold. The two are different quantities (map §0) and must not share a symbol in any output.
- At c₄ = 0 and M = m the formula reduces to the plain BEC value Λ_BEC = ħ²/(4m²c²) (check S0 below).

## 3. Checks for the run (S0–S5)

All checks are symbolic (sympy, exact rationals), with ħ, m, M, g, n, k_R, Ω kept as symbols; no numerical grids.

| id | check | PASS condition |
|---|---|---|
| S0 | plain-BEC limit: c₄ → 0, M → m | Λ_disp = ħ²/(4m²c²) exactly |
| S1 | D1–D2: Taylor expansion of the lower band E₋(p) of §3a at δ = 0 about its minimum p = 0, after subtracting E₋(0) = E_R − Ω/2; q ≡ p is the kinetic momentum measured from the minimum | coefficients equal m/M = 1 − 1/x and c₄ = 4E_R²/(m²Ω³) exactly |
| S2 | D3: Q forms, using only x = Ω/(4E_R), M = m x/(x − 1) (from m/M = 1 − 1/x), γ = gn/E_R | the numerator of 8gnM²c₄ − (γ/2)/(x(x − 1)²), brought to one fraction, expands to the zero polynomial |
| S3 | §2 single-band claim | the numerator of [k⁴ coefficient of E²/(ħ²c²)] − (ξ²/4)(1 + Q), as one fraction, expands to the zero polynomial |
| S4 | dimensions | every term of Λ_disp carries m² (checked with explicit unit symbols) |
| S5 | **two-band comparison:** the BdG problem of §3a–§3b; phonon branch and coefficients extracted as in §3c | three outcomes, see §3d: **PASS-EXACT**, **DIFFERENCE** (with Δc² and ΔΛ), or **EXTRACTION FAILURE** |

Why S5 is the substantive check (stated now, so the outcome cannot steer it): the two-band problem keeps the upper band and the spin structure that the single-band projection drops. A DIFFERENCE is therefore a possible, legitimate outcome. It is a finding about the bridge, not a failure of the run. **No mechanism is attributed to a DIFFERENCE in advance.** Any explanation (for example the overlap of lower-band spinors at k and k + q) may be offered only as a separately labelled diagnostic in the result note, derived from the expansion itself, and it does not enter the verdict.

## 3a. Model, fixed

- **One dimension** along the SOC axis x; the transverse directions are frozen (quasi-1D, as in the SOC note V7).
- **Single-particle Hamiltonian** (Li, Martone and Stringari, arXiv:1410.5526, Eq. 1, with δ = 0), acting on the spinor (ψ↑, ψ↓):
  h₀(p) = (p − ħk_R σ_z)²/(2m) + (Ω/2) σ_x, with p = −iħ∂ₓ, Ω > 0, E_R = ħ²k_R²/(2m), x = Ω/(4E_R) > 1.
- **Bands:** E±(p) = p²/(2m) + E_R ± √((ħk_R p/m)² + Ω²/4). In the notation of the SOC note, a = Ω/2 and b = ħk_R/m.
- **Interaction,** written out: (1/2)[g↑↑|ψ↑|⁴ + g↓↓|ψ↓|⁴ + 2g↑↓|ψ↑|²|ψ↓|²] with **g↑↑ = g↓↓ = g↑↓ = g > 0**, i.e. (g/2)(|ψ↑|² + |ψ↓|²)².
- **Condensate:** the uniform state at p = 0 in the lower band (the single-minimum phase for x > 1), Ψ₀ = √n χ₀, with **χ₀ = (1, −1)/√2** (the lower eigenvector of (Ω/2)σ_x; real). n is the total density.
- **Chemical potential:** μ = E₋(0) + gn = E_R − Ω/2 + gn.
- The run first checks that Ψ₀ solves the stationary GP equation [h₀(0) + g|Ψ₀|²]Ψ₀ = μΨ₀ exactly (check S5a, must pass before S5).

## 3b. BdG matrix, fixed

- **Fluctuation ansatz:** ψ = e^{−iμt/ħ}[Ψ₀ + u e^{i(kx−ωt)} + v* e^{−i(kx−ωt)}], with u = (u↑, u↓), v = (v↑, v↓).
- **Nambu ordering:** (u↑, u↓, v↑, v↓).
- **Blocks** (all real, since Ψ₀ is real):
  - A(k) = h₀(ħk) − μ + g(n·𝟙 + Ψ₀Ψ₀ᵀ),
  - B = g Ψ₀Ψ₀ᵀ,
  - Ā(k) = h₀(−ħk) − μ + g(n·𝟙 + Ψ₀Ψ₀ᵀ) (the v-block carries momentum −ħk; h₀ is real, so no extra conjugation).
- **BdG equation:** ħω (u; v) = 𝓛(k) (u; v), with 𝓛(k) = [[A(k), B], [−B, −Ā(k)]].
- The check S5b verifies, before any extraction, two separate things:
  - **Goldstone:** 𝓛(0) has a zero eigenvalue;
  - **BdG spectral symmetry:** P(ω, k) = P(−ω, −k) for the characteristic polynomial of §3c (the particle–hole relation of the BdG problem).
  - This is **not** a claim that each positive branch is an even function of k, and no such claim is used.

## 3c. Extraction of the phonon coefficients, fixed

1. **Characteristic polynomial:** P(ω, k) = det(𝓛(k) − ħω 𝟙₄), expanded as a polynomial in ω and k with exact symbolic coefficients. No diagonalisation and no closed-form roots.
2. **Phonon branch:** the expansion is for **k → 0⁺**; the positive phonon branch behaves as ω ≃ c|k|, and only the side k > 0 is used.
   - The phonon branch is the **unique gapless branch that continues the Goldstone zero mode** of 𝓛(0) (S5b). It is selected by the ansatz ħω = α₁ħk + α₂ħk² + α₃ħk³ + O(k⁴) with α₁ > 0, substituted into P and solved order by order in k.
   - **α₁² is derived from the characteristic polynomial, with no target value.** All roots of the lowest-order equation for α₁² are listed. If more than one root is real, positive and continues a zero mode of 𝓛(0), the branch is not unique and the outcome is EXTRACTION FAILURE.
   - The comparison with gn/M is made **only after** the extraction (§3d).
3. **Coefficients:** ω² = α₁²k² + 2α₁α₂k³ + (α₂² + 2α₁α₃)k⁴ + O(k⁵) for k → 0⁺. Hence c₂band² = α₁². The odd coefficient α₂ is reported (check S5c: α₂ = 0 is expected at δ = 0).
   - **If α₂ = 0:** the canonical law ω² = c²k²(1 + Λk²) holds to this order and **Λ_2band = 2α₃/α₁** (= (α₂² + 2α₁α₃)/α₁² at α₂ = 0). ΔΛ = Λ_2band − Λ_1band is formed.
   - **If α₂ ≠ 0:** ω² has a non-zero k³ term and the canonical law does not apply. The normalised coefficient **C₄^norm ≡ (α₂² + 2α₁α₃)/α₁²** is reported as a separately labelled **diagnostic only**. It is **not** called Λ_2band, it is not interpreted as a canonical Λ, and no ΔΛ is formed from it. The outcome is DIFFERENCE with the k³ term (2α₁α₂) stated.
4. **Comparison rule:** two expressions are declared equal only if the numerator of their difference, after bringing to one fraction over polynomials in the symbols, expands to the zero polynomial. `simplify()` is not used as a criterion. As an independent cross-check (not a criterion), the difference is also evaluated at 5 fixed rational parameter points (seed listed in the script) and must be exactly 0 there if the identity holds.
5. Parameter constraints imposed throughout: ħ, m, k_R, Ω, g, n > 0 and x > 1.

## 3d. Outcomes of S5, fixed

| outcome | condition | what is reported |
|---|---|---|
| **PASS-EXACT** | extraction succeeds; Δc² = c₂band² − gn/M has a zero numerator polynomial; ΔΛ = Λ_2band − Λ_1band has a zero numerator polynomial; α₂ = 0 | the identities |
| **DIFFERENCE** | extraction succeeds, and Δc² ≠ 0, or ΔΛ ≠ 0, or α₂ ≠ 0 | Δc² as an exact rational function; if α₂ = 0, ΔΛ as an exact rational function; if α₂ ≠ 0, the k³ coefficient 2α₁α₂ and the diagnostic C₄^norm instead of ΔΛ (§3c.3). Signs: see the sign rule below |
| **EXTRACTION FAILURE** | the Goldstone branch or the needed coefficients cannot be established uniquely (S5b fails, the α₁² root is not unique, or the order-by-order solution does not close) | the step that failed |

A difference in the sound speed is a model deviation in its own right. It is not hidden behind a comparison of the k⁴ term only.

**Sign rule.** Each reported quantity (Δc², ΔΛ, α₂, C₄^norm) is written in the dimensionless variables x = Ω/(4E_R) and γ = gn/E_R (times its natural unit). Its sign is determined over the **whole admissible domain x > 1, γ > 0**:
- if the numerator and denominator are each of one sign on that domain (shown exactly, e.g. all coefficients of one sign after the substitution x = 1 + s, s > 0), the sign is stated;
- otherwise the sign is **not** stated globally: the result gives the boundary on which the numerator vanishes, as an exact expression, if it can be found; if not, the sign is reported as undetermined in the general case.
No global sign is inferred from x > 1 alone.

## 4. Verdicts (fixed before the run)

- **BRIDGE CONFIRMED (model level):** S0–S4 PASS, S5a–S5b PASS, and S5 PASS-EXACT (which includes α₂ = 0).
- **BRIDGE CORRECTED (model level):** S0–S4 PASS, S5a–S5b PASS, and S5 DIFFERENCE: the extraction succeeds, but the speed or the dispersion deviates.
  - If α₂ = 0: the proposed replacement (for review, not applied) is c² = gn/M + Δc² (if Δc² ≠ 0) and Λ_disp = Λ_1band + ΔΛ, with ξ then defined from the two-band c.
  - If α₂ ≠ 0: the canonical Λ is **not defined** through ω² = c²k²(1 + Λk²) in this model at this order. No corrected Λ formula is written; the result reports Δc², the k³ term and C₄^norm (diagnostic), and the map entry is proposed to state that the single-band bridge does not hold in canonical form.
- **EXTRACTION FAILURE:** S0–S4 PASS but S5 cannot be extracted uniquely. Reported with the failing step; no statement about the bridge is made.
- **AUDIT FAILED:** any of S0–S4 fails, or S5a fails (Ψ₀ is not a stationary solution). The definitions are reported and fixed in a new spec version before anything else; S5 is not interpreted. (A failure of S5b gives EXTRACTION FAILURE; α₂ ≠ 0 in S5c gives DIFFERENCE, §3d.)

In every case:
- the result is a statement **inside the mean-field Raman-SOC model** (δ = 0, g↑↓ = g, single-minimum phase x > 1, T = 0);
- it is **not** physical support for Λ, and not a link between type (A) and type (B) (map §0, §7);
- the count of independent physical support for Q stays zero until there are data.

## 5. Explicitly out of scope

- δ ≠ 0, g↑↓ ≠ g (open in the SOC note §5);
- the k⁶ term and beyond;
- quantum (LHY) and finite-temperature corrections;
- R = 1 + 12Q and the GP test (on hold, pre-registered at f18065a);
- any numerical value of Λ_disp for a concrete experiment.

## 6. Deliverables of the run (after permission)

1. One script, `n3_h_bridge_symbolic.py`, hashed before the run; printing S0–S4, S5a–S5c and S5 with PASS/FAIL, the exact Δc², and the exact ΔΛ (α₂ = 0) or C₄^norm (α₂ ≠ 0).
2. One results note, `N3_H_BRIDGE_RESULT_v0.1.md`, with the verdict of §4 and the printed output.
3. If BRIDGE CORRECTED: a proposed edit of map §7, for review, not applied.

## Sources for the definitions

- `docs/SOC_BEC_QUARTIC_NOTE_v0.3.md` §1–2 (bands, m/M, c₄, C);
- `docs/SOC_DETUNING_TOLERANCE_NOTE_v0.1.md` (Q ≡ 8gnM²c₄′);
- `docs/LAMBDA_INDEPENDENT_EXTRACTION_MAP_v0.5.md` §0, §3, §7 (canonical law, ξ convention, the bridge as an unverified hypothesis);
- Li, Martone and Stringari, arXiv:1410.5526 (two-component Raman-SOC Bogoliubov framework, Eq. 3 and Eq. 5).
