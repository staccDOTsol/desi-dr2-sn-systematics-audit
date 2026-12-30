#!/usr/bin/env python3
"""
Full-covariance DESI DR1/DR2 BAO + {Union3, DES-Dovekie, Pantheon+SH0ES}
LCDM vs CPL (w0, wa) and SN systematics audit.

Author: Jarett Dunn (@staccoverflow)
Run:
    python3 download_data.py
    python3 run_audit.py
Outputs:
    results.json
"""
import json
import math
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.stats import chi2 as chi2_dist

DATA_DIR = Path(__file__).resolve().parent / "data"
OUT_JSON = Path(__file__).resolve().parent / "results.json"


def e_vw(p: float) -> float:
    return 0.5 / math.sqrt(max(p, 1e-300))


def ez_cpl(z: np.ndarray, om: float, w0: float, wa: float) -> np.ndarray:
    zp = 1.0 + z
    de = (zp ** (3.0 * (1.0 + w0 + wa))) * np.exp(-3.0 * wa * z / zp)
    return np.sqrt(np.maximum(om * zp**3 + (1.0 - om) * de, 1e-30))


def dm_over_dh0(z_arr: np.ndarray, om: float, w0: float, wa: float, ngrid: int = 1600) -> np.ndarray:
    zmax = float(np.max(z_arr))
    zg = np.linspace(0.0, zmax * 1.001, ngrid)
    inv_e = 1.0 / ez_cpl(zg, om, w0, wa)
    dz = zg[1] - zg[0]
    cum = np.zeros_like(zg)
    cum[1:] = np.cumsum(0.5 * (inv_e[:-1] + inv_e[1:]) * dz)
    return np.interp(z_arr, zg, cum)


def load_desi(tag: str):
    zs, vals, qtypes = [], [], []
    with open(DATA_DIR / f"desi_{tag}_mean.txt") as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            p = line.split()
            zs.append(float(p[0]))
            vals.append(float(p[1]))
            qtypes.append(p[2])
    cov = np.loadtxt(DATA_DIR / f"desi_{tag}_cov.txt")
    return np.array(zs), np.array(vals), qtypes, cov, np.linalg.inv(cov)


def desi_chi2(desi, om: float, w0: float, wa: float) -> float:
    z, val, qtypes, _, ic = desi
    dm = dm_over_dh0(z, om, w0, wa, ngrid=1000)
    ez = ez_cpl(z, om, w0, wa)
    t = np.array([
        dm[i] if qt == "DM_over_rs" else (1.0 / ez[i] if qt == "DH_over_rs" else (z[i] * dm[i]**2 / ez[i])**(1.0 / 3.0))
        for i, qt in enumerate(qtypes)
    ])
    it = ic @ t
    s = float(val @ it) / float(t @ it)
    r = val - s * t
    return float(r @ (ic @ r))


def sn_chi2_nuis(zcmb, zhel, mu_obs, ic, om: float, w0: float, wa: float, X_nuis=None):
    dm = dm_over_dh0(zcmb, om, w0, wa, ngrid=1600)
    # Equivalent to 5 log10((1+zcmb)(1+zhel) D_A(zcmb)) + const, per DES-Dovekie-SN_Likelihood.py:112
    mu_th = 5.0 * np.log10((1.0 + zhel) * dm)
    d = mu_th - mu_obs
    X = np.ones((len(d), 1)) if X_nuis is None else np.column_stack([np.ones(len(d)), X_nuis])
    IX = ic @ X
    XtIX = X.T @ IX
    beta = np.linalg.solve(XtIX, IX.T @ d)
    r = d - X @ beta
    return float(r @ (ic @ r)), beta, np.linalg.inv(XtIX)


def fit_model(desi, zcmb, zhel, mu, ic, cpl: bool = False, X_nuis=None):
    def obj(p):
        if cpl:
            om, w0, wa = p
            if not (0.05 < om < 0.7 and -3.0 < w0 < 1.0 and -6.0 < wa < 4.0):
                return 1e12
        else:
            om = p[0]
            w0, wa = -1.0, 0.0
            if not (0.05 < om < 0.7):
                return 1e12
        c = desi_chi2(desi, om, w0, wa) if desi is not None else 0.0
        sc, _, _ = sn_chi2_nuis(zcmb, zhel, mu, ic, om, w0, wa, X_nuis)
        return c + sc

    if cpl:
        starts = [[0.30, -1.0, 0.0], [0.31, -0.8, -0.7], [0.33, -0.7, -1.2], [0.35, -0.5, -2.0]]
        best = min(
            (minimize(obj, s, method="Nelder-Mead", options={"xatol": 1e-4, "fatol": 1e-4, "maxiter": 2000}) for s in starts),
            key=lambda r: r.fun,
        )
        best = minimize(obj, best.x, method="Powell", options={"xtol": 1e-5, "ftol": 1e-5})
        om, w0, wa = [float(x) for x in best.x]
    else:
        best = min(
            (minimize(obj, [s], method="Nelder-Mead", options={"xatol": 1e-5, "fatol": 1e-5}) for s in [0.28, 0.31, 0.35]),
            key=lambda r: r.fun,
        )
        om, w0, wa = float(best.x[0]), -1.0, 0.0

    sc, beta, cov_b = sn_chi2_nuis(zcmb, zhel, mu, ic, om, w0, wa, X_nuis)
    dc = desi_chi2(desi, om, w0, wa) if desi is not None else 0.0
    return float(best.fun), dc, sc, [om, w0, wa], beta, cov_b


def fit_sn_only_lcdm(zcmb, zhel, mu, ic):
    def obj(p):
        om = p[0]
        if not (0.05 < om < 0.85):
            return 1e12
        sc, _, _ = sn_chi2_nuis(zcmb, zhel, mu, ic, om, -1.0, 0.0)
        return sc

    best = min(
        (minimize(obj, [s], method="Nelder-Mead", options={"xatol": 1e-5, "fatol": 1e-5}) for s in [0.25, 0.32, 0.42]),
        key=lambda r: r.fun,
    )
    om = float(best.x[0])
    c0 = float(best.fun)

    def bound(sign: int) -> float:
        lo, hi = om, (0.85 if sign > 0 else 0.05)
        for _ in range(30):
            mid = 0.5 * (lo + hi)
            if obj([mid]) - c0 < 1.0:
                lo = mid
            else:
                hi = mid
        return 0.5 * (lo + hi)

    return om, bound(-1), bound(1), c0


def load_union3():
    df = pd.read_csv(DATA_DIR / "union3_lcparam_full.txt", sep=r"\s+")
    raw = np.loadtxt(DATA_DIR / "union3_mag_covmat.txt")
    n = int(raw[0])
    cov = raw[1:].reshape(n, n)
    return df["zcmb"].to_numpy(), df["zhel"].to_numpy(), df["mb"].to_numpy(), np.linalg.inv(cov)


def unpack_dovekie_inv_cov(filename: str) -> np.ndarray:
    d = np.load(DATA_DIR / filename)
    n = int(d[d.files[0]][0])
    ic = np.zeros((n, n))
    ic[np.triu_indices(n)] = d[d.files[1]]
    i_lo = np.tril_indices(n, -1)
    ic[i_lo] = ic.T[i_lo]
    return ic


def load_dovekie():
    hd = pd.read_csv(DATA_DIR / "DES-Dovekie_HD.csv", comment="#", sep=r"\s+")
    meta = pd.read_csv(DATA_DIR / "DES-Dovekie_Metadata.csv", sep=r"\s+")
    mm = meta.drop_duplicates("CID").set_index("CID")
    for col in ["zHD", "zHEL", "MU", "IDSURVEY", "HOST_LOGMASS", "x1", "c", "PROBCC_BEAMS"]:
        hd[f"M_{col}"] = hd["CID"].map(mm[col]).to_numpy()
    assert hd["M_HOST_LOGMASS"].notna().all()
    ic_sys = unpack_dovekie_inv_cov("DES-Dovekie_STAT+SYS.npz")
    ic_stat = unpack_dovekie_inv_cov("DES-Dovekie_STATONLY.npz")
    eigs = np.linalg.eigvalsh(ic_sys)
    diagnostics = {
        "n": int(len(hd)),
        "max_abs_dzHD": float(np.max(np.abs(hd["zHD"] - hd["M_zHD"]))),
        "max_abs_dMU": float(np.max(np.abs(hd["MU"] - hd["M_MU"]))),
        "same_IDSURVEY": bool((hd["IDSURVEY"] == hd["M_IDSURVEY"]).all()),
        "sym_err": float(np.max(np.abs(ic_sys - ic_sys.T))),
        "eig_min": float(eigs[0]),
        "eig_max": float(eigs[-1]),
        "idsurvey_counts": {int(k): int(v) for k, v in hd["IDSURVEY"].value_counts().sort_index().items()},
    }
    return hd, ic_sys, ic_stat, diagnostics


def load_pantheon():
    df = pd.read_csv(DATA_DIR / "Pantheon+SH0ES.dat", sep=r"\s+")
    raw = np.loadtxt(DATA_DIR / "Pantheon+SH0ES_STAT+SYS.cov")
    n = int(raw[0])
    cov = raw[1:].reshape(n, n)
    return df, cov


def gamma_joint_fit(zcmb, zhel, mu, hi, ic):
    """Joint fit mu_obs - mu_th = c0 + g0 * is_hi + (dgamma/dz) * (is_hi * z)."""
    def obj(p):
        om = p[0]
        if not (0.05 < om < 0.7):
            return 1e12
        y = mu - 5.0 * np.log10((1.0 + zhel) * dm_over_dh0(zcmb, om, -1.0, 0.0, ngrid=1600))
        X = np.column_stack([np.ones(len(y)), hi, hi * zcmb])
        IX = ic @ X
        b = np.linalg.solve(X.T @ IX, IX.T @ y)
        r = y - X @ b
        return float(r @ (ic @ r))

    om = float(minimize(obj, [0.30], method="Nelder-Mead", options={"xatol": 1e-5}).x[0])
    y = mu - 5.0 * np.log10((1.0 + zhel) * dm_over_dh0(zcmb, om, -1.0, 0.0, ngrid=1600))
    X = np.column_stack([np.ones(len(y)), hi, hi * zcmb])
    IX = ic @ X
    XtIX = X.T @ IX
    b = np.linalg.solve(XtIX, IX.T @ y)
    se = np.sqrt(np.diag(np.linalg.inv(XtIX)))
    return {
        "n": int(len(y)),
        "om": om,
        "g0": float(b[1]),
        "g0_se": float(se[1]),
        "dgamma_dz": float(b[2]),
        "dgamma_dz_se": float(se[2]),
        "z_score": float(b[2] / se[2]),
    }


def main():
    dr1 = load_desi("dr1")
    dr2 = load_desi("dr2")
    out = {}

    # 1. Union3
    uzc, uzh, umb, uic = load_union3()
    for tag, d in [("DR1", dr1), ("DR2", dr2)]:
        cl, _, _, pl, _, _ = fit_model(d, uzc, uzh, umb, uic, cpl=False)
        cc, _, _, pc, _, _ = fit_model(d, uzc, uzh, umb, uic, cpl=True)
        dc2 = cl - cc
        p = float(chi2_dist.sf(max(dc2, 0.0), 2))
        ntot = len(d[0]) + len(uzc)
        out[f"{tag}_Union3"] = dict(
            n=ntot, chi2_lcdm=cl, p_lcdm=pl, chi2_cpl=cc, p_cpl=pc,
            dchi2=dc2, p=p, dBIC=dc2 - 2.0 * math.log(ntot), e_vw=e_vw(p),
        )

    # 2. DES-Dovekie diagnostics + CID overlap with Pantheon+
    hd, d_ic, d_ic_stat, diag = load_dovekie()
    pp, pp_cov = load_pantheon()
    d_cov = np.linalg.inv(d_ic)
    zc = hd["zHD"].to_numpy()
    zh = hd["zHEL"].to_numpy()
    mu = hd["MU"].to_numpy()
    surv = hd["IDSURVEY"].to_numpy()
    mass = hd["M_HOST_LOGMASS"].to_numpy()
    probcc = hd["M_PROBCC_BEAMS"].to_numpy()
    is_ext = (surv != 10).astype(float)
    hi = (mass > 10.0).astype(float)
    pp_cids = set(pp["CID"].astype(str))
    diag["n_des"] = int((surv == 10).sum())
    diag["n_ext"] = int((surv != 10).sum())
    diag["ext_z_min_med_max"] = [float(zc[surv != 10].min()), float(np.median(zc[surv != 10])), float(zc[surv != 10].max())]
    diag["des_z_min_med_max"] = [float(zc[surv == 10].min()), float(np.median(zc[surv == 10])), float(zc[surv == 10].max())]
    diag["cid_overlap_all"] = int(len(set(hd["CID"].astype(str)).intersection(pp_cids)))
    diag["cid_overlap_ext"] = int(len(set(hd.loc[surv != 10, "CID"].astype(str)).intersection(pp_cids)))
    diag["probcc_ge_001_total"] = int((probcc >= 0.01).sum())
    diag["probcc_ge_001_des"] = int((probcc[surv == 10] >= 0.01).sum())
    out["dovekie_diagnostics"] = diag

    # 3. DES-Dovekie STATONLY & STAT+SYS with DR1 & DR2
    for label, ic in [("STATONLY", d_ic_stat), ("STAT+SYS", d_ic)]:
        om_s, lo_s, hi_s, c_s = fit_sn_only_lcdm(zc, zh, mu, ic)
        out[f"Dovekie_{label}_SNonly"] = dict(om=om_s, lo=lo_s, hi=hi_s, chi2=c_s)
        for tag, d in [("DR1", dr1), ("DR2", dr2)]:
            cl, _, _, pl, _, _ = fit_model(d, zc, zh, mu, ic, cpl=False)
            cc, _, _, pc, _, _ = fit_model(d, zc, zh, mu, ic, cpl=True)
            dc2 = cl - cc
            p = float(chi2_dist.sf(max(dc2, 0.0), 2))
            ntot = len(d[0]) + len(zc)
            out[f"{tag}_Dovekie_{label}"] = dict(
                n=ntot, chi2_lcdm=cl, p_lcdm=pl, chi2_cpl=cc, p_cpl=pc,
                dchi2=dc2, p=p, dBIC=dc2 - 2.0 * math.log(ntot), e_vw=e_vw(p),
            )

    # 4. External low-z offset tests (SN-only and +DR2)
    c0_sn, _, _, p0_sn, _, _ = fit_model(None, zc, zh, mu, d_ic, cpl=False)
    c1_sn, _, _, p1_sn, b1_sn, cb1_sn = fit_model(None, zc, zh, mu, d_ic, cpl=False, X_nuis=is_ext)
    X_grp = np.column_stack([
        (surv == 150).astype(float),
        np.isin(surv, [63, 64, 65, 66]).astype(float),
        (surv == 5).astype(float),
    ])
    cg_sn, _, _, pg_sn, bg_sn, cbg_sn = fit_model(None, zc, zh, mu, d_ic, cpl=False, X_nuis=X_grp)
    out["Dovekie_ext_offset_SNonly"] = {
        "no_off_chi2": c0_sn, "no_off_om": p0_sn[0],
        "one_off_chi2": c1_sn, "one_off_om": p1_sn[0],
        "dM_ext": float(-b1_sn[1]), "dM_ext_se": float(math.sqrt(cb1_sn[1, 1])),
        "dchi2_1off": c0_sn - c1_sn,
        "grp_chi2": cg_sn, "grp_dchi2": c0_sn - cg_sn,
        "grp_dM": {
            nm: [float(-bg_sn[i + 1]), float(math.sqrt(cbg_sn[i + 1, i + 1]))]
            for i, nm in enumerate(["Foundation_150", "CfA_63_66", "CSP_5"])
        },
    }

    cl0, _, _, pl0, _, _ = fit_model(dr2, zc, zh, mu, d_ic, cpl=False)
    cc0, _, _, pc0, _, _ = fit_model(dr2, zc, zh, mu, d_ic, cpl=True)
    cl1, _, _, pl1, b1, cb1 = fit_model(dr2, zc, zh, mu, d_ic, cpl=False, X_nuis=is_ext)
    cc1, _, _, pc1, _, _ = fit_model(dr2, zc, zh, mu, d_ic, cpl=True, X_nuis=is_ext)
    out["DR2_Dovekie_ext_offset"] = {
        "no_off_lcdm": cl0, "no_off_cpl": cc0, "no_off_dchi2": cl0 - cc0,
        "one_off_lcdm": cl1, "one_off_lcdm_om": pl1[0],
        "dM_ext": float(-b1[1]), "dM_ext_se": float(math.sqrt(cb1[1, 1])),
        "dchi2_nuis_lcdm": cl0 - cl1, "p_nuis_lcdm": float(chi2_dist.sf(max(cl0 - cl1, 0.0), 1)),
        "one_off_cpl": cc1, "one_off_cpl_params": pc1,
        "post_off_dchi2": cl1 - cc1, "post_off_p": float(chi2_dist.sf(max(cl1 - cc1, 0.0), 2)),
    }

    # 5. Benchmark cosmologies on DES_only vs ALL+extOff
    m_des = surv == 10
    ic_des = np.linalg.inv(d_cov[np.ix_(m_des, m_des)])
    bench = {}
    for bname, (om, w0, wa) in [
        ("LCDM_0.300", (0.300, -1.0, 0.0)),
        ("DR2_Dov_CPL", tuple(pc0)),
        ("DR2_U3_CPL", tuple(out["DR2_Union3"]["p_cpl"])),
    ]:
        cd = desi_chi2(dr2, om, w0, wa)
        cs_des, _, _ = sn_chi2_nuis(zc[m_des], zh[m_des], mu[m_des], ic_des, om, w0, wa)
        cs_all, _, _ = sn_chi2_nuis(zc, zh, mu, d_ic, om, w0, wa)
        cs_ext, be, cbe = sn_chi2_nuis(zc, zh, mu, d_ic, om, w0, wa, is_ext)
        bench[bname] = {
            "params": [om, w0, wa],
            "DR2_plus_DES_only": cd + cs_des,
            "DR2_plus_ALL": cd + cs_all,
            "DR2_plus_ALL_extOff": cd + cs_ext,
            "dM_ext": float(-be[1]), "dM_ext_se": float(math.sqrt(cbe[1, 1])),
        }
    out["benchmarks"] = bench

    # 6. Subsets (sliced full STAT+SYS cov)
    subsets = {}
    for sname, m in [
        ("DES_only", surv == 10),
        ("zHD_gt_0.10", zc > 0.10),
        ("PROBCC_lt_0.01", probcc < 0.01),
        ("HOST_LOGMASS_gt_10", mass > 10.0),
        ("HOST_LOGMASS_le_10", mass <= 10.0),
        ("DES_only_HI_gt_10", (surv == 10) & (mass > 10.0)),
        ("DES_only_LO_le_10", (surv == 10) & (mass <= 10.0)),
    ]:
        sic = np.linalg.inv(d_cov[np.ix_(m, m)])
        om_s, lo_s, hi_s, _ = fit_sn_only_lcdm(zc[m], zh[m], mu[m], sic)
        cl, _, _, pl, _, _ = fit_model(dr2, zc[m], zh[m], mu[m], sic, cpl=False)
        cc, _, _, pc, _, _ = fit_model(dr2, zc[m], zh[m], mu[m], sic, cpl=True)
        dc2 = cl - cc
        p = float(chi2_dist.sf(max(dc2, 0.0), 2))
        ntot = len(dr2[0]) + int(m.sum())
        row = dict(
            n=int(m.sum()), sn_om=om_s, sn_lo=lo_s, sn_hi=hi_s,
            chi2_lcdm=cl, chi2_cpl=cc, p_cpl=pc, dchi2=dc2, p=p,
            dBIC=dc2 - 2.0 * math.log(ntot), e_vw=e_vw(p),
        )
        if sname in ("HOST_LOGMASS_gt_10", "HOST_LOGMASS_le_10"):
            cl_e, _, _, _, _, _ = fit_model(dr2, zc[m], zh[m], mu[m], sic, cpl=False, X_nuis=is_ext[m])
            cc_e, _, _, _, _, _ = fit_model(dr2, zc[m], zh[m], mu[m], sic, cpl=True, X_nuis=is_ext[m])
            row["post_extOff_dchi2"] = cl_e - cc_e
            row["post_extOff_p"] = float(chi2_dist.sf(max(cl_e - cc_e, 0.0), 2))
        subsets[sname] = row
    out["dovekie_subsets"] = subsets

    # 7. Pantheon+SH0ES cross-check (z > 0.01 and z > 0.10)
    mp = pp["zHD"].to_numpy() > 0.01
    p_zc = pp["zHD"].to_numpy()[mp]
    p_zh = pp["zHEL"].to_numpy()[mp]
    p_mu = pp["m_b_corr"].to_numpy()[mp]
    p_hi = (pp["HOST_LOGMASS"].to_numpy()[mp] > 10.0).astype(float)
    p_ic = np.linalg.inv(pp_cov[np.ix_(mp, mp)])
    p_loz = (p_zc < 0.10).astype(float)
    pcl0, _, _, _, _, _ = fit_model(dr2, p_zc, p_zh, p_mu, p_ic, cpl=False)
    pcc0, _, _, _, _, _ = fit_model(dr2, p_zc, p_zh, p_mu, p_ic, cpl=True)
    pcl1, _, _, _, pb1, pcb1 = fit_model(dr2, p_zc, p_zh, p_mu, p_ic, cpl=False, X_nuis=p_loz)
    pcc1, _, _, _, _, _ = fit_model(dr2, p_zc, p_zh, p_mu, p_ic, cpl=True, X_nuis=p_loz)
    mp1 = pp["zHD"].to_numpy() > 0.10
    p_ic1 = np.linalg.inv(pp_cov[np.ix_(mp1, mp1)])
    pclz, _, _, pplz, _, _ = fit_model(dr2, pp["zHD"].to_numpy()[mp1], pp["zHEL"].to_numpy()[mp1], pp["m_b_corr"].to_numpy()[mp1], p_ic1, cpl=False)
    pccz, _, _, ppcz, _, _ = fit_model(dr2, pp["zHD"].to_numpy()[mp1], pp["zHEL"].to_numpy()[mp1], pp["m_b_corr"].to_numpy()[mp1], p_ic1, cpl=True)
    out["pantheon_crosscheck"] = {
        "z_gt_0.01_n": int(mp.sum()),
        "no_off_dchi2": pcl0 - pcc0, "no_off_p": float(chi2_dist.sf(max(pcl0 - pcc0, 0.0), 2)),
        "dM_zlt01": float(-pb1[1]), "dM_zlt01_se": float(math.sqrt(pcb1[1, 1])),
        "dchi2_nuis_lcdm": pcl0 - pcl1,
        "post_off_dchi2": pcl1 - pcc1, "post_off_p": float(chi2_dist.sf(max(pcl1 - pcc1, 0.0), 2)),
        "z_gt_0.10_n": int(mp1.sum()), "z_gt_0.10_om": pplz[0],
        "z_gt_0.10_dchi2": pclz - pccz, "z_gt_0.10_p": float(chi2_dist.sf(max(pclz - pccz, 0.0), 2)),
    }

    # 8. Joint g0 + d(gamma)/dz * z fits (gamma = mu_obs(HI) - mu_obs(LO))
    out["gamma_joint_fits"] = {
        "Pantheon+_z_gt_0.01": gamma_joint_fit(p_zc, p_zh, p_mu, p_hi, p_ic),
        "Dovekie_ALL": gamma_joint_fit(zc, zh, mu, hi, d_ic),
        "Dovekie_DES_only": gamma_joint_fit(zc[m_des], zh[m_des], mu[m_des], hi[m_des], ic_des),
    }

    OUT_JSON.write_text(json.dumps(out, indent=2) + "\n")
    print(f"Wrote {OUT_JSON}")
    print(f"DR2+Union3 dchi2={out['DR2_Union3']['dchi2']:.3f} p={out['DR2_Union3']['p']:.5g}")
    print(f"DR2+Dovekie[STAT+SYS] dchi2={out['DR2_Dovekie_STAT+SYS']['dchi2']:.3f} p={out['DR2_Dovekie_STAT+SYS']['p']:.5g}")
    eo = out["DR2_Dovekie_ext_offset"]
    print(f"DR2+Dovekie+extOff LCDM={eo['one_off_lcdm']:.3f} CPL={eo['one_off_cpl']:.3f} post_dchi2={eo['post_off_dchi2']:.3f} p={eo['post_off_p']:.4g} dM_ext={eo['dM_ext']:+.4f}+/-{eo['dM_ext_se']:.4f}")
    print(f"DES_only dchi2={out['dovekie_subsets']['DES_only']['dchi2']:.3f} p={out['dovekie_subsets']['DES_only']['p']:.4g}")
    for k, v in out["gamma_joint_fits"].items():
        print(f"gamma[{k}] g0={v['g0']:+.5f}+/-{v['g0_se']:.5f} dgamma/dz={v['dgamma_dz']:+.5f}+/-{v['dgamma_dz_se']:.5f} ({v['z_score']:+.2f} sigma)")


if __name__ == "__main__":
    main()
