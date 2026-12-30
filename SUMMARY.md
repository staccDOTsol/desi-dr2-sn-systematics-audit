# Full-Covariance DESI DR1/DR2 + Union3 / DES-Dovekie / Pantheon+SH0ES Audit

Author: Jarett Dunn (`@staccoverflow`)
All numbers below match [`results.json`](results.json) produced by [`run_audit.py`](run_audit.py) from SHA-256-verified public upstream files ([`DATA_MANIFEST.md`](DATA_MANIFEST.md)).

## 1. Data Integrity and Overlap Diagnostics

- `DES-Dovekie` (`n = 1,820`, recalibrated `DES-SN5YR`):
  - `HD` vs `Metadata` CID merge: `max|dzHD| = 0.0`, `max|dMU| = 0.0`, `same_IDSURVEY = true`.
  - `STAT+SYS.npz` unpacked as upper-triangular inverse covariance per `DES-Dovekie-SN_Likelihood.py:78-84`: `sym_err = 0.0`, `eig_min = 4.5655e-06`, `eig_max = 271.8407` (strictly SPD).
  - Survey composition: `IDSURVEY = 10` (`DES`, `n = 1,623`, `zHD = 0.07334..1.14418`, `med = 0.51882`) and external low-`z` (`n = 197`, `zHD = 0.02509..0.08704`, `med = 0.03818`: Foundation `150: 117`, CfA `63: 16, 64: 31, 65: 22, 66: 3` [`72` total], CSP `5: 8`).
  - `PROBCC_BEAMS >= 0.01`: `201` SNe (all inside `DES`).
  - **CID overlap with `Pantheon+SH0ES`:** `339` total CIDs, including **`191 / 197` (`97.0%`)** of `DES-Dovekie`'s external low-`z` anchor SNe. The two compilations are not independent at `z < 0.1`.

## 2. Headline `LCDM` vs `CPL (w0, wa)` (Full Covariance, Marginalized `M` and `r_d H0 / c`)

| Pair | `n_tot` | `LCDM Om` | `CPL (Om, w0, wa)` | `dchi2` | `p` | `dBIC` | `e_VW = 0.5/sqrt(p)` |
|---|---:|---:|---|---:|---:|---:|---:|
| DR1 + Union3 | 34 | 0.3102 | `(0.338, -0.638, -1.521)` | 8.915 | 0.01159 | +1.86 | 4.64 |
| DR2 + Union3 | 35 | 0.3037 | `(0.331, -0.696, -1.006)` | 10.031 | 0.00663 | +2.92 | 6.14 |
| DR1 + Dovekie [STATONLY] | 1832 | 0.3315 | `(0.331, -0.717, -1.353)` | 16.666 | 2.40e-4 | +1.64 | 32.25 |
| DR2 + Dovekie [STATONLY] | 1833 | 0.3190 | `(0.322, -0.776, -0.829)` | 21.398 | 2.26e-5 | +6.37 | 105.25 |
| DR1 + Dovekie [STAT+SYS] | 1832 | 0.3126 | `(0.323, -0.789, -1.051)` | 6.467 | 0.03942 | -8.56 | 2.52 |
| DR2 + Dovekie [STAT+SYS] | 1833 | 0.3060 | `(0.314, -0.843, -0.536)` | 7.158 | 0.02790 | -7.87 | 2.99 |
| DR2 + Dovekie [`PROBCC<0.01`] | 1632 | n/a | `(0.315, -0.838, -0.586)` | 7.100 | 0.02872 | -7.69 | 2.95 |

Note: `SN`-only `LCDM` gives `Om = 0.3487 [0.3377, 0.3599]` (`STATONLY`, `chi2 = 1689.185`) and `Om = 0.3303 [0.3152, 0.3458]` (`STAT+SYS`, `chi2 = 1631.421`).

## 3. External Low-`z` Anchor Offset vs `CPL` (`DES-Dovekie [STAT+SYS]`)

- **SN-only `LCDM` (no DESI):**
  - No offset: `chi2 = 1631.421`, `Om = 0.3303`.
  - `+1 ext_offset` (`IDSURVEY != 10`): `chi2 = 1626.495`, `Om = 0.3004`, `dM_ext = +0.0361 +/- 0.0121 mag` (`dchi2 = 4.926`).
  - `+3 survey-group offsets`: `chi2 = 1626.279` (`dchi2 = 5.142` for 3 dof): Foundation `+0.0400 +/- 0.0157`, CfA `+0.0334 +/- 0.0162`, CSP `+0.0195 +/- 0.0450 mag` (same sign across all three surveys).
- **`+DESI DR2`:**
  - `LCDM` (no offset): `1645.278` (`Om = 0.3060`) | `CPL` (no offset, 3 params): `1638.120` (`dchi2 = 7.158`, `p = 0.02790`).
  - `LCDM + 1 ext_offset` (2 params): **`1636.785`** (`Om = 0.2979`, `dM_ext = +0.0374 +/- 0.0121 mag`, `dchi2 = 8.493`, `p = 0.00356`). Beats 3-param `CPL` by `dchi2 = 1.335` with one fewer parameter.
  - Post-offset `CPL`: `1636.386` (**`dchi2 = 0.399`, `p = 0.819`**, `Om = 0.2915, w0 = -0.991, wa = +0.142`, **94.4% collapse**).
- **Sliced full-covariance subsets (`+DR2`):**
  - `DES_only` (`n = 1,623`): `SN-Om = 0.3055 [0.2860, 0.3259]`, `LCDM = 1427.102`, `CPL = 1426.484` (**`dchi2 = 0.618`, `p = 0.7341`, `dBIC = -14.18`**).
  - `zHD > 0.10` (`n = 1,619`): `SN-Om = 0.3062 [0.2865, 0.3267]`, **`dchi2 = 0.626`, `p = 0.7313`, `dBIC = -14.17`**.
- **Benchmark comparison (avoiding false exclusion):**
  - `LCDM(0.300)`: `DR2 + DES_only = 1427.126`, `DR2 + ALL = 1645.913`, `DR2 + ALL + extOff = 1636.853` (`dM_ext = +0.0363 +/- 0.0121`).
  - `DR2 + Dov CPL (0.314, -0.843, -0.536)`: `DR2 + DES_only = 1427.972` (`+0.845` vs `LCDM`), `DR2 + ALL = 1638.120`, `DR2 + ALL + extOff = 1637.744` (`dM_ext = +0.0074 +/- 0.0121`).
  - `DR2 + U3 CPL (0.331, -0.696, -1.006)`: `DR2 + DES_only = 1432.602` (`+5.475` vs `LCDM`), `DR2 + ALL = 1646.052`, `DR2 + ALL + extOff = 1642.831` (`+5.978` vs `LCDM + extOff`, `dM_ext = -0.0216 +/- 0.0121`).
- **`Pantheon+SH0ES` cross-check (`+DR2`):**
  - `z > 0.01` (`n = 1,590`): no-offset `dchi2 = 4.860` (`p = 0.08804`); floating `z < 0.10` offset gives `dM = +0.0171 +/- 0.0105 mag` (`dchi2 = 2.460`), post-offset `CPL dchi2 = 2.410` (`p = 0.2996`).
  - `z > 0.10` (`n = 960`): `Om = 0.3016`, `dchi2 = 3.212` (`p = 0.2007`).

## 4. `HOST_LOGMASS` Split and Joint `g0 + d(gamma)/dz * z` Fits

| `DES-Dovekie` subset (`+DR2`) | `n` | `SN-Om [1-sigma]` | `dchi2` | `p` | `dBIC` | `e_VW` | Post-`extOff` `dchi2 (p)` |
|---|---:|---|---:|---:|---:|---:|---|
| `HOST_LOGMASS > 10` | 1226 | `0.3270 [0.3076, 0.3470]` | 4.850 | 0.08847 | -9.39 | 1.68 | `0.381 (0.8267)` |
| `HOST_LOGMASS <= 10` | 594 | `0.3736 [0.3425, 0.4060]` | 11.521 | 0.00315 | -1.30 | 8.91 | `4.735 (0.09373)` |
| `DES_only` (`HI > 10`) | 1091 | `0.2951 [0.2717, 0.3196]` | 0.690 | 0.70808 | -13.32 | 0.59 | n/a |
| `DES_only` (`LO <= 10`) | 532 | `0.3377 [0.2969, 0.3818]` | 5.155 | 0.07595 | -7.45 | 1.81 | n/a |

Joint `g0 + (dgamma/dz) * z` fit (`mu_obs - mu_th = c0 + g0 * is_hi + (dgamma/dz) * (is_hi * z)`, so `gamma = mu_obs(HI) - mu_obs(LO)`):

| Sample | `n` | `LCDM Om` | `g0` (mag) | `dgamma/dz` (mag/z) | `z`-score |
|---|---:|---:|---:|---:|---:|
| `Pantheon+ (z > 0.01)` | 1590 | 0.3513 | `-0.00780 +/- 0.01116` | `+0.06413 +/- 0.03093` | `+2.07 sigma` |
| `DES-Dovekie ALL` | 1820 | 0.3418 | `-0.01506 +/- 0.01317` | `+0.02287 +/- 0.02477` | `+0.92 sigma` |
| `DES-Dovekie DES_only` | 1623 | 0.3205 | `-0.01705 +/- 0.01688` | `+0.02623 +/- 0.03037` | `+0.86 sigma` |

Note: the sign is positive (`mu_HI - mu_LO` rising with `z`) in both compilations, attenuated below `1 sigma` in recalibrated `DES-Dovekie`. Note also that fitting `is_hi * z` without `g0` would confound the constant step and slope; all values in this table fit `g0` and `dgamma/dz` jointly.
