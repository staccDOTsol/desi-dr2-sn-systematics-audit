# Support independent formalization work (one-time or monthly): https://github.com/sponsors/staccDOTsol

# desi-dr2-sn-systematics-audit

Standalone, reproducible full-covariance audit comparing `LCDM` against `CPL (w0, wa)` across `DESI DR1` / `DR2` BAO combined with three public Type Ia supernova compilations: `Union3`, `DES-Dovekie` (recalibrated `DES-SN5YR`), and `Pantheon+SH0ES`.

Author: **Jarett Dunn** (`@staccoverflow`)

## AI Disclosure

This code and audit summary were drafted and cross-checked with AI assistance. Every numeric claim in [`SUMMARY.md`](SUMMARY.md) and [`results.json`](results.json) is generated directly by [`run_audit.py`](run_audit.py) from SHA-256-verified public upstream files listed in [`DATA_MANIFEST.md`](DATA_MANIFEST.md), and independently replayed with pure NumPy/SciPy.

## Key Findings (Summary)

- **`DESI DR2 + Union3` (`n=35`):** `dchi2 = 10.031` (`p = 0.00663`, `dBIC = +2.92`, `e_VW = 6.14`, `w0 = -0.696, wa = -1.006`).
- **`DESI DR2 + DES-Dovekie [STAT+SYS]` (`n=1,833`):** `dchi2 = 7.158` (`p = 0.02790`, `dBIC = -7.87`, `e_VW = 2.99`, `w0 = -0.843, wa = -0.536`); `STATONLY` gives `dchi2 = 21.398` (`p = 2.26e-5`). Excluding `201` DES candidates with `PROBCC_BEAMS >= 0.01` leaves `dchi2 = 7.100` (`p = 0.02872`).
- **Shared external low-`z` anchor step (`197` SNe, `z = 0.025..0.087`, `191/197 = 97.0%` CID overlap with `Pantheon+SH0ES`):**
  - Floating one scalar offset `dM_ext` between external low-`z` surveys (Foundation `117`, CfA `72`, CSP `8`) and DES (`IDSURVEY = 10`, `1,623` SNe) lowers `SN`-only `Om` from `0.3303` to `0.3004` (`dM_ext = +0.0361 +/- 0.0121 mag`, same direction across all three low-`z` surveys).
  - With `DESI DR2`, `LCDM + 1 ext_offset` (2 parameters, `chi2 = 1636.785`) beats 3-parameter `CPL` (`1638.120`) by `dchi2 = 1.335` with one fewer parameter, and post-offset `CPL` drops `94.4%` (`dchi2 = 0.399`, `p = 0.819`).
  - `DES_only` (`n = 1,623`, sliced `STAT+SYS` covariance) gives `SN-Om = 0.3055 [0.286, 0.326]` and `+DR2` `CPL dchi2 = 0.618` (`p = 0.734`).
  - **Important caveat:** `DR2+Dov CPL` stays within `+0.85` of `LCDM(0.300)` on `DES_only`, whereas `DR2+U3 CPL` is disfavored by `+5.48` on `DES_only` and `+5.98` on `ALL + extOff`. The data therefore do not distinguish a shared low-`z` anchor systematic / local void from mild `w(z)`, while disfavoring large `Union3`-scale `(w0 = -0.70, wa = -1.01)` evolution.
- **`HOST_LOGMASS` split and joint `g0 + d(gamma)/dz * z` check:**
  - `DES-Dovekie (+DR2)` shows stronger `CPL` pull in `HOST_LOGMASS <= 10` (`dchi2 = 11.521`, `p = 0.00315`) than `> 10` (`4.850`, `p = 0.0885`), persisting inside `DES_only` (`5.155` vs `0.690`).
  - Fitting `g0` and `d(gamma)/dz` jointly (`gamma = mu_obs(HI) - mu_obs(LO)`) gives the same positive sign in both samples, attenuated below `1 sigma` in recalibrated `DES-Dovekie` (`+0.0229 +/- 0.0248 mag/z`, `+0.92 sigma`) vs `Pantheon+(z > 0.01)` (`+0.0642 +/- 0.0309 mag/z`, `+2.07 sigma`).

See [`SUMMARY.md`](SUMMARY.md) for the complete tables and caveats.

## Reproduce

Requires Python 3 with `numpy`, `pandas`, and `scipy`.

```bash
python3 download_data.py   # fetches ~41.6 MB of public upstream data into ./data/ and checks SHA-256
python3 run_audit.py       # writes ./results.json (~45-60s on CPU)
shasum -a 256 -c SHA256SUMS.txt
```

## License

MIT for code and documentation in this repository; see [`LICENSE`](LICENSE). All upstream astronomical datasets remain governed by their respective collaboration releases listed in [`DATA_MANIFEST.md`](DATA_MANIFEST.md).
