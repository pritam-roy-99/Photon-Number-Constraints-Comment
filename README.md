# Photon-Number Constraints in Prepare-and-Measure Scenarios

Pritam Roy  
S. N. Bose National Centre for Basic Sciences, Kolkata, India

Codes and numerical data accompanying the Comment on [Phys. Rev. Lett. **135**, 140802 (2025)](https://doi.org/10.1103/glty-kkbp).

## Run the codes

```bash
python -m pip install -r requirements.txt
python verify_rational_certificate.py
python corrected_bpsk_min_entropy.py --mu 0.236061950059453 --bins 8
python plot_results.py
```

| Code | Purpose |
|---|---|
| [corrected_bpsk_min_entropy.py](corrected_bpsk_min_entropy.py) | Min-entropy calculations |
| [verify_rational_certificate.py](verify_rational_certificate.py) | Rigorous eight-bin certificate |
| [verify_explicit_certificate.py](verify_explicit_certificate.py) | Explicit physical strategy |
| [plot_results.py](plot_results.py) | Comparison figure |

The numerical results are in [corrected_results.csv](corrected_results.csv), and the numerical eight-bin strategy is in [eight_bin_certificate.json](eight_bin_certificate.json).

To reproduce the full grid, download the [original data archive](https://github.com/chalswater/Energy_restricted_QRNG/archive/b363eaa1db475f884677631d1e244fef0d679ee9.zip) as `original.zip` and run:

```bash
python corrected_bpsk_min_entropy.py --archive original.zip --csv corrected_results.csv
```

The full-grid bounds are numerical; the separate rational certificate is rigorous. The comparison assumes the published probability model. Original data are distributed under the [MIT licence](UPSTREAM_LICENSE.txt).
