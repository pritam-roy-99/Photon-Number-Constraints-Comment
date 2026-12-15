# Photon-number-constrained BPSK randomness

Reproducibility code for a Comment on C. Roch i Carceller *et al.*, Phys. Rev. Lett. **135**, 140802 (2025), DOI: 10.1103/glty-kkbp.

The model concerns two preparations, one measurement, classical shared side information, and a symmetric average vacuum lower bound. The exact guessing-probability optimization is an SOCP; the implementation uses adaptive LP outer bounds and high-precision feasible attacks.

## Run

```sh
python -m pip install -r requirements.txt
python verify_rational_certificate.py
python verify_explicit_certificate.py
python corrected_bpsk_min_entropy.py --mu 0.236061950059453 --bins 8
python plot_results.py
```

For the complete archive audit, download the [original repository at commit b363eaa](https://github.com/chalswater/Energy_restricted_QRNG/archive/b363eaa1db475f884677631d1e244fef0d679ee9.zip) as `original.zip`:

```sh
python corrected_bpsk_min_entropy.py --archive original.zip --csv corrected_results.csv
python check_archive.py original.zip
python check_shannon_attacks.py original.zip
```

- `verify_rational_certificate.py`: **rigorous, solver-free verifier** using only Python standard-library fractions and integers. Certifies exact symbolic marginals, nonnegativity, fidelity margin, and H_min < 0.023097 bits. Optional original ZIP validates the archive entry.
- `audit_grid_counts.py`: exact-decimal matching of all 90 archive rows and classification; optional rerun CSV verifies reproducibility.
- `verify_explicit_certificate.py`: solver-independent construction of an explicit eight-bin feasible strategy (80 decimal digits).
- `corrected_bpsk_min_entropy.py`: numerical lower and upper bounds on the exact-model min-entropy. **Use the lower bound for entropy certification.**
- `corrected_results.csv`: all 90 archived min-entropy points, bounds and convergence diagnostics. 79 meet the default guessing-probability gap tolerance; 11 retain wider brackets.
- `eight_bin_certificate.json`: optimized candidate at the example point; distinct from the explicit rational-entry certificate.
- `plot_results.py`: reproduces the comparison figure.
- `check_archive.py`, `check_shannon_attacks.py`, `recompute.py`: complementary archive diagnostics; the Shannon check is a feasible-strategy check, not a Shannon optimization. The older floating-point routine is used only for those diagnostics.
- `archive_interpolation.csv`, `shannon_attack_checks.csv`: complementary outputs.

## Interpretation

For the symmetric binning specified in Appendix D and implemented in the released code, the explicit candidate gives an entropy upper bound of 0.02309699177 bits at mu = 0.236061950059453. The archived value is 0.02537755854 bits. The improved numerical bracket is [0.02308967834, 0.02309032589] bits. The archive run configuration has not been independently established; comparison to a particular historical run assumes the same probability vectors. The explicit certificate is now rigorously enclosed by rational interval arithmetic; the full-grid numerical brackets remain high-precision rather than formally interval-certified. All 90 archive pairs and classifications were reproduced on a fresh run (byte-identical CSV). For eight bins, 13 lie above the numerical upper endpoint and 13 below the lower endpoint by more than 1e-5 bits; four lie within tolerance. All six eight-bin instances failing the guessing-probability gap target lie below the numerical lower endpoint; their wider brackets limit quantitative interpretation. For four bins, one lies below; for two bins, all are within tolerance.

Archive columns derive from the original authors' MIT-licensed repository, commit b363eaa1db475f884677631d1e244fef0d679ee9. See UPSTREAM_LICENSE.txt.

## Final manuscript source

[Latest REVTeX submission source ZIP](manuscript/PRL_Official_Audit_REVTeX_Source.zip) includes the final Comment, Supplemental Material, comparative figures, build instructions, and standalone verification scripts and outputs. The rigorous certificate remains distinct from the conditional historical archive comparison.

## Published Appendix D cross-check

Run `python audit_appendix_d.py original.zip corrected_bpsk_min_entropy.py` (NumPy, SciPy, mpmath). The pinned upstream probability functions agree with the integrated published wavefunction on all 90 archived grid points to 1.11e-16 absolute difference. The three printed errors (nonvacuum exponent, binary sign, repeated eight-bin threshold) are absent in the released probability code. Direct numerical quadrature at the certificate point agrees with the corrected probabilities. See `appendix_d_audit_output.txt`. Run `python verify_rational_certificate.py original.zip` separately for the solver-free exact rational interval certificate. The historical archive configuration remains conditional.
