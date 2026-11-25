# Shammass 2012 BEC dispersion test (R0) — pointer

**Status:** closed. Synthetic gate verdict `NOT_TESTABLE` for both series. No experiment-minus-GPE residual computed. No value of Λ or ΔΛ estimated.

**Where:** `Kretski/residual-first-framework`, folder `realdata/shammass2012/`, commit `f5fb009ffad2295b993a15b07eb8a34351c83803`, tag `shammass-r0-v1.0.3-not-testable`:
https://github.com/Kretski/residual-first-framework/tree/shammass-r0-v1.0.3-not-testable/realdata/shammass2012

## What was tested

Whether the digitized Figure 2 of Shammass et al. (arXiv:1207.3440v2; Phys. Rev. Lett. 109, 195301, 2012) can detect and identify an excess dispersion of the dispersive-Λ form beyond the published 2D Gross–Pitaevskii curve. To first order, \(\omega^2=\omega_{\rm GPE}^2(1+\Delta\Lambda k^2)\) gives an excess \(\tfrac12\Delta\Lambda k^2 F(k)\). This is the primary target of `docs/LAMBDA_INDEPENDENT_EXTRACTION_MAP_v0.4.md`.

The standard Bogoliubov \(k^4\) term (\(\xi^2k^2/4\) in \(\omega^2\)) is already inside the GPE curve. Only an excess over it could be tested.

## Result

A pre-registered synthetic power/identifiability gate (spec v1.0.3) was run before any residual was opened. False-positive control passed (G1). Power and shape identification failed for both the large (N = 16) and the small (N = 9) condensate (G2). The target template is nearly collinear with a sound-speed mismatch and with neighbouring powers over the observed k range. Statement: *not testable with available data.*

## What this does and does not mean for the Λ line

- It is **not** evidence for or against a non-zero Λ or ΔΛ in BEC dispersion.
- It does not change any B4 result or the EXT-1 status.
- A post-gate design calculation in the same folder shows that a successor test would need numerical source data (measured frequencies with SEM, GPE output as numbers) and a pre-fixed error-covariance model. Even then, the shape F·k² cannot be separated from neighbouring powers; only an excess with a significant projection on it can be tested.
- Numerical data have been requested from the authors (2026-11-25).

Recorded deviations (spec not formally approved before the gate run; run code committed after the run) are in `realdata/shammass2012/audit/` and do not affect the verdict.
