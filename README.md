# Photon-Number Constraints in Prepare-and-Measure Scenarios

Pritam Roy  
S. N. Bose National Centre for Basic Sciences, Kolkata, India

Codes and data accompanying the Comment on [Phys. Rev. Lett. **135**, 140802 (2025)](https://doi.org/10.1103/glty-kkbp).

## Run the codes

```bash
python -m pip install -r requirements.txt
python verify_rational_certificate.py
python verify_explicit_certificate.py
python corrected_bpsk_min_entropy.py --mu 0.236061950059453 --bins 8
python plot_results.py
```

Download the [original repository archive](https://github.com/chalswater/Energy_restricted_QRNG/archive/b363eaa1db475f884677631d1e244fef0d679ee9.zip) as `original.zip` for the full calculations:

```bash
python verify_rational_certificate.py original.zip
python corrected_bpsk_min_entropy.py --archive original.zip --csv corrected_results.csv
python audit_grid_counts.py corrected_results.csv original.zip
python audit_appendix_d.py original.zip corrected_bpsk_min_entropy.py
python check_archive.py original.zip
python check_shannon_attacks.py original.zip
python plot_results.py
```

## Codes

| File | Purpose |
|---|---|
| corrected_bpsk_min_entropy.py | Min-entropy bounds |
| verify_rational_certificate.py | Rigorous eight-bin certificate |
| verify_explicit_certificate.py | High-precision physical strategy |
| plot_results.py | Min-entropy comparison figure |
| audit_grid_counts.py | Full-grid classifications |
| audit_appendix_d.py | BPSK probability comparison |
| check_archive.py | Discrimination and entropy interpolation; comparison figure |
| check_shannon_attacks.py | Feasible-strategy Shannon entropy calculations |
| recompute.py | Supporting numerical solver used for Shannon entropy calculations |

## Data

- [corrected_results.csv](corrected_results.csv): 90 min-entropy points.
- [eight_bin_certificate.json](eight_bin_certificate.json): numerical eight-bin strategy.
- [archive_interpolation.csv](archive_interpolation.csv): entropy rates at mean photon number 0.1.
- [shannon_attack_checks.csv](shannon_attack_checks.csv): Shannon entropy comparisons.

The full-grid bounds are numerical, not rigorous interval certificates. The Shannon calculations give feasible-strategy upper bounds, not an exact Shannon entropy optimisation. The archive comparison assumes the published probability model. Original data are distributed under the [MIT licence](UPSTREAM_LICENSE.txt).
