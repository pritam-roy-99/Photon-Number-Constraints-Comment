# Photon-Number Constraints in Prepare-and-Measure Scenarios

Pritam Roy  
S. N. Bose National Centre for Basic Sciences, Kolkata, India

Numerical codes and data for the Comment on C. Roch i Carceller et al., [Phys. Rev. Lett. **135**, 140802 (2025)](https://doi.org/10.1103/glty-kkbp).

## Run the codes

```bash
python -m pip install -r requirements.txt
python verify_rational_certificate.py
python corrected_bpsk_min_entropy.py --mu 0.236061950059453 --bins 8
python plot_results.py
```

## Codes

| File | Purpose |
|---|---|
| [verify_rational_certificate.py](verify_rational_certificate.py) | Rigorous eight-bin counterexample using rational arithmetic |
| [verify_explicit_certificate.py](verify_explicit_certificate.py) | Explicit physical strategy and high-precision verification |
| [corrected_bpsk_min_entropy.py](corrected_bpsk_min_entropy.py) | Numerical bounds on the exact min-entropy |
| [plot_results.py](plot_results.py) | Comparison plots |
| [audit_grid_counts.py](audit_grid_counts.py) | Comparison of the 90 numerical data points |
| [audit_appendix_d.py](audit_appendix_d.py) | Verification of the BPSK probabilities |
| [check_archive.py](check_archive.py) | Comparison with the original numerical data |
| [check_shannon_attacks.py](check_shannon_attacks.py) | Feasible-strategy checks for Shannon entropy |
| [recompute.py](recompute.py) | Supporting numerical calculations |

## Data

The numerical results for two, four and eight outcomes are in [corrected_results.csv](corrected_results.csv). The eight-bin numerical strategy is in [eight_bin_certificate.json](eight_bin_certificate.json). Additional results are in [archive_interpolation.csv](archive_interpolation.csv) and [shannon_attack_checks.csv](shannon_attack_checks.csv).

At mean photon number 0.236061950059453, the rational certificate establishes a min-entropy below 0.023097 bits, compared with the archived value of 0.02537755854 bits. The comparison assumes the probability model stated in the original work. The full-grid numerical bounds are not rationally certified; use the lower numerical endpoint for entropy certification. The Shannon calculations are feasible-strategy checks, not an exact entropy optimisation.

## Comparison with the original data

Download the [original repository archive](https://github.com/chalswater/Energy_restricted_QRNG/archive/b363eaa1db475f884677631d1e244fef0d679ee9.zip) as `original.zip`.

```bash
python verify_rational_certificate.py original.zip
python corrected_bpsk_min_entropy.py --archive original.zip --csv corrected_results.csv
python check_archive.py original.zip
python check_shannon_attacks.py original.zip
python audit_appendix_d.py original.zip corrected_bpsk_min_entropy.py
```

The original data are distributed under the MIT licence; see [UPSTREAM_LICENSE.txt](UPSTREAM_LICENSE.txt). The historical numerical configuration has not been independently established.
