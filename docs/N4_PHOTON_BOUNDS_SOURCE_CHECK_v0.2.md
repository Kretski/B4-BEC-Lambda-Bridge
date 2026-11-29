# N4 — Photon-sector bounds on the dispersive Λ: primary-source check — v0.2

**Status:** literature check only (no computation beyond unit conversion, no run). Draft for review; not registered.
**Changes from v0.1 (review of 2026-11-29):** (A) photon splitting is no longer called a threshold process; (B) the two signed bounds are no longer written as one interval; (C) the LHAASO 2024 row states how the sign assignment was checked.
**Task (from `LAMBDA_INDEPENDENT_EXTRACTION_MAP_v0.4.md` §8, item 1):** check the primary sources (LHAASO, HAWC, Fermi), including the sign of each bound and the conversion to the canonical Λ.

## 1. Convention used for the conversion

- **Canonical law (this project):** ω² = c²k²(1 + Λk²), i.e. E² = p²c²(1 + Λp²/ħ²).
  - Group velocity v = c(1 + 3Λk²/2). **Λ > 0 is superluminal, Λ < 0 is subluminal.**
- **Time-of-flight papers** (Fermi-LAT 2013, LHAASO 2024, Yang–Bi–Yin 2024) use E² ≃ p²c²[1 − s(E/E_QG,2)²], with s = +1 subluminal and s = −1 superluminal.
  - Velocity v ≃ c[1 − s·(3/2)(E/E_QG,2)²], with the (n+1)/2 = 3/2 factor.
  - Hence **Λ = −s (ħc/E_QG,2)²**, as already recorded in `LAMBDA_SECTOR_AND_CONVENTION_MAP.md`. Confirmed against each source's own Eq. 1.
- **High-energy propagation and photon-instability papers** (HAWC 2020, LHAASO 2022) use E² − p² = ±|α_n| p^(n+2), with + superluminal and E_LIV^(n) = α_n^(−1/n).
  - For n = 2 this is E² = p²(1 + p²/E_LIV²), so **Λ = +(ħc/E_LIV^(2))²**.
  - Two different mechanisms, both possible only for the superluminal sign, so both bound **Λ > 0 only**:
    - **photon decay** (γ → e⁺e⁻) is a **threshold** constraint: above a kinematic threshold the decay is fast, so photons observed at that energy exclude a lower threshold;
    - **photon splitting** (γ → 3γ) has **no kinematic threshold**; the bound comes from the **decay rate and the propagation distance** to the source.
- **Constant:** ħc = 1.9733×10⁻¹⁶ GeV·m. All limits are 95% CL lower limits on the energy scale, hence upper limits on |Λ|.

## 2. Results

| Source | Method / data | E-scale limit (GeV) | Sign bounded | \|Λ\| upper limit (m²) |
|---|---|---|---|---|
| Vasileiou et al., PRD 87, 122001 (2013), arXiv:1305.3463 | Fermi-LAT ToF, GRB 090510, SMM (headline) | 1.3×10¹¹ | Λ < 0 | 2.3×10⁻⁵⁴ |
| same | GRB 090510, best superluminal (likelihood) | 9.4×10¹⁰ | Λ > 0 | 4.4×10⁻⁵⁴ |
| same | GRB 090902B, best superluminal (SMM) | 3.5×10¹⁰ | Λ > 0 | 3.2×10⁻⁵³ |
| same | GRB 090902B, best subluminal (PairView) | 0.8×10¹⁰ | Λ < 0 | 6.1×10⁻⁵² |
| LHAASO Collab., arXiv:2402.06009 v3 (2024/2026) | ToF, GRB 221009A, ML (MINOS) | 6.9×10¹¹ (sub) / 7.0×10¹¹ (sup) ᵃ | both | 8.2×10⁻⁵⁶ / 7.9×10⁻⁵⁶ |
| Yang, Bi & Yin, arXiv:2312.09079 | ToF, GRB 221009A, pair view | 2.07×10¹² (sub) / 9.9×10¹¹ (sup) | both | 9.1×10⁻⁵⁷ / 4.0×10⁻⁵⁶ |
| Piran & Ofengeim, arXiv:2308.03031 | ToF, GRB 221009A (public LHAASO data) | 5.8×10⁻⁸ E_Pl (sub) / 4.6×10⁻⁸ E_Pl (sup) | both | 7.8×10⁻⁵⁶ / 1.2×10⁻⁵⁵ |
| HAWC Collab., PRL 124, 131101 (2020), arXiv:1911.08070 | photon decay (threshold), 4 sources combined | 8.0×10¹³ | Λ > 0 | 6.1×10⁻⁶⁰ |
| same | photon splitting (rate/distance), eHWC J1825−134 | 1.2×10¹⁵ | Λ > 0 | 2.7×10⁻⁶² |
| LHAASO Collab., PRL 128, 051102 (2022), arXiv:2106.12350 | photon decay (threshold), J2032+4102 (1.4 PeV) | 1.27×10¹⁵ | Λ > 0 | 2.4×10⁻⁶² |
| same | photon splitting (rate/distance), J2032+4102 | 2.21×10¹⁶ | Λ > 0 | 8.0×10⁻⁶⁵ |

ᵃ The source's text assigns 6.9×10¹¹ GeV to the subluminal and 7.0×10¹¹ GeV to the superluminal case, while its Table I column order implies the reverse. The assignment here follows the text, and the sign of Λ was derived from the paper's Eq. 1–2 (s = +1 lowers the speed), not copied from the column headers. The two values differ by about 1%, so the choice affects no conclusion.

## 3. Comparison with what the repository records

| Recorded in §6 of the map | Finding |
|---|---|
| Λ_γ ≲ 2e-53 m², Fermi GRB 090902B (Paper 1) | **Order of magnitude right for GRB 090902B superluminal (3.2e-53), but not the strongest Fermi bound.** GRB 090510 gives 2.3e-54 (Λ < 0) and 4.4e-54 (Λ > 0). The "≲ 1e-53" in `LAMBDA_SECTOR_AND_CONVENTION_MAP.md` is outdated and has no sign attached. |
| 1e-55 to 7e-57 m², LHAASO GRB 221009A ToF | **Confirmed as a range: about 1.2e-55 to 9.1e-57**, depending on paper and method. The collaboration's own result is about 8e-56 for either sign. |
| 6e-60 m², photon decay, "review arXiv:2109.09072" | **Number confirmed (6.1e-60), but the primary source is HAWC 2020 (combined photon decay).** Cite HAWC, not the review. |
| 4e-62 / 1e-64 m², photon splitting, HAWC / LHAASO | **Close.** HAWC splitting gives 2.7e-62 at its best source; 4e-62 matches a weaker HAWC source. LHAASO splitting gives 8.0e-65. **LHAASO photon decay (2.4e-62) is missing from the table.** |

## 4. The sign result (main finding of N4)

- **Λ > 0 (superluminal, the sign the Lambda-model keeps):** bounded by photon-instability constraints to **Λ ≲ 8e-65 m²** (LHAASO photon splitting, rate/distance) or ≲ 2.4e-62 m² (LHAASO photon decay, threshold). This is about **9 orders stronger** than any time-of-flight bound.
- **Λ < 0 (subluminal):** photon decay and splitting say nothing. Only time of flight applies: **|Λ| ≲ 1e-56 to 1e-55 m²** (GRB 221009A).
- The registered single number "Λ_γ ≲ 1e-53 m²" hides this asymmetry. It should be replaced by two separate signed statements.
- The two statements come from different analyses with different assumptions. **They are not a joint 95% confidence interval** and must not be merged into one.

## 5. Caveats that must travel with these numbers

- **Photon-instability bounds (decay and splitting) are more model-dependent than time of flight.**
  - Photon decay assumes no compensating Lorentz violation for electrons/positrons. With electron LIV the threshold moves; see the photon–electron parameter-plane analyses (e.g. arXiv:2308.02021).
  - Photon splitting depends on the assumed decay rate (matrix element) and the propagation distance.
- **Time-of-flight bounds** assume no conspiracy between source-intrinsic delays and propagation; Vasileiou et al. give weaker numbers when intrinsic effects are modelled (their Table V).
- **LHAASO 2402.06009 v3:** the text gives 6.9×10¹¹ GeV subluminal and 7.0×10¹¹ superluminal, while the table column order implies the reverse. The difference does not matter at this precision.
- All bounds are for **photons** (Λ_γ). By the registered sector decision they say nothing about Λ_GW unless a UV theory links the sectors.
- Conversions here assume E ≈ pc at the energies used. Correction is negligible.

## 6. Proposed changes (for review; nothing edited)

1. In §6 of the extraction map: replace the four rows by the table of §2, with primary sources and the sign column.
2. In `LAMBDA_SECTOR_AND_CONVENTION_MAP.md`: replace "Λ_gamma ≲ 1e-53 m²" by two separate statements, each with its method, and a pointer to this note:
   - Λ_γ < 0: |Λ_γ| ≲ 1e-56 m² (time of flight, GRB 221009A; 95% CL as quoted by each source);
   - Λ_γ > 0: Λ_γ ≲ 8e-65 m² (LHAASO photon splitting, rate/distance, model-dependent), or ≲ 2.4e-62 m² (photon decay, threshold, assumes no electron LIV);
   - not a joint confidence interval.
3. Mark the N4 item in §8 as done after review.

## Sources (opened for this note)

- Vasileiou et al. 2013, arXiv:1305.3463 (Eq. 1, Eq. 3, Tables IV–V)
- LHAASO Collaboration 2024, arXiv:2402.06009 v3 (Eq. 1–3, Table I)
- Yang, Bi & Yin 2024, arXiv:2312.09079
- Piran & Ofengeim 2024, arXiv:2308.03031 (abstract)
- HAWC Collaboration 2020, arXiv:1911.08070 (Eq. 1, Tables II and VI)
- LHAASO Collaboration 2022, arXiv:2106.12350 v2 (Eq. 1, Table I)
