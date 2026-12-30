#!/usr/bin/env python3
"""Download and SHA-256-verify all public upstream datasets into ./data/."""
import hashlib
from pathlib import Path
import sys
import urllib.request

DATA_DIR = Path(__file__).resolve().parent / "data"
HDR = {"User-Agent": "desi-dr2-sn-systematics-audit/0.1"}

FILES = [
    ("desi_dr1_mean.txt", "dd2873a0b88459a491af3c0c0307ba059f62df9211d5b976760f310565a1be68",
     "https://raw.githubusercontent.com/CobayaSampler/bao_data/master/desi_2024_gaussian_bao_ALL_GCcomb_mean.txt"),
    ("desi_dr1_cov.txt", "bbafa9074b51cf1a45e0d10e4f37db8c0e80a5d1d1788857abb7fc49fb21abcc",
     "https://raw.githubusercontent.com/CobayaSampler/bao_data/master/desi_2024_gaussian_bao_ALL_GCcomb_cov.txt"),
    ("desi_dr2_mean.txt", "9ac154ab583ce759c0f7eef3c978c7c70a6ead2d18774caceadf1a350a640585",
     "https://raw.githubusercontent.com/CobayaSampler/bao_data/master/desi_bao_dr2/desi_gaussian_bao_ALL_GCcomb_mean.txt"),
    ("desi_dr2_cov.txt", "252a143274c8a07c78694c119617d36594f6d7965d00319ca611c6ffb886e509",
     "https://raw.githubusercontent.com/CobayaSampler/bao_data/master/desi_bao_dr2/desi_gaussian_bao_ALL_GCcomb_cov.txt"),
    ("Pantheon+SH0ES.dat", "1cb0fc379ef066afdc2ffd1857681cc478024570d8a3eba284fb645775198cf8",
     "https://raw.githubusercontent.com/PantheonPlusSH0ES/DataRelease/main/Pantheon%2B_Data/4_DISTANCES_AND_COVAR/Pantheon%2BSH0ES.dat"),
    ("Pantheon+SH0ES_STAT+SYS.cov", "abf806d966485e64afdb359c87bffc0ecc00d05eff0a31ced66f247385df0fdc",
     "https://raw.githubusercontent.com/PantheonPlusSH0ES/DataRelease/main/Pantheon%2B_Data/4_DISTANCES_AND_COVAR/Pantheon%2BSH0ES_STAT%2BSYS.cov"),
    ("DES-Dovekie_HD.csv", "2f57019d783eaa976df80a41b0054171a2d994ee9808d715ce850c2df5720aaf",
     "https://raw.githubusercontent.com/des-science/DES-SN5YR/main/4_DISTANCES_COVMAT/DES-Dovekie_HD.csv"),
    ("DES-Dovekie_Metadata.csv", "45ad71f8470eaecfe2b386699ef66b26b0717c50f445d5f32941988d32c75388",
     "https://raw.githubusercontent.com/des-science/DES-SN5YR/main/4_DISTANCES_COVMAT/DES-Dovekie_Metadata.csv"),
    ("DES-Dovekie_STAT+SYS.npz", "ffd3124b32148b1372bd95fda9299269f0352a9f8eee02d416c610e38495463b",
     "https://raw.githubusercontent.com/des-science/DES-SN5YR/main/4_DISTANCES_COVMAT/STAT+SYS.npz"),
    ("DES-Dovekie_STATONLY.npz", "ba596d4f035530e53bf5bf2c24359e2dc00ef6449661a30c83bdbe50ae26f6b2",
     "https://raw.githubusercontent.com/des-science/DES-SN5YR/main/4_DISTANCES_COVMAT/STATONLY.npz"),
    ("DES-Dovekie-SN_Likelihood.py", "78526c0e6013619e3586a5509be504f0bc5f0461d1e55a3d5bec0154353645ff",
     "https://raw.githubusercontent.com/des-science/DES-SN5YR/main/4_DISTANCES_COVMAT/DES-Dovekie-SN_Likelihood.py"),
    ("union3_full_long.dataset", "f114d65692615d6bc89274c9d4e755d2a522f1545c439950966cec0d71f7cc1d",
     "https://raw.githubusercontent.com/CobayaSampler/sn_data/master/Union3/full_long.dataset"),
    ("union3_lcparam_full.txt", "a840fe71c606bda11b869dbfcacc21c0199a5dc393f3790d10a7b58de97deae7",
     "https://raw.githubusercontent.com/CobayaSampler/sn_data/master/Union3/lcparam_full.txt"),
    ("union3_mag_covmat.txt", "64c79abd24bf5154bc1e38ad0c031e31dd6247cdcc5ca930829698169809a146",
     "https://raw.githubusercontent.com/CobayaSampler/sn_data/master/Union3/mag_covmat.txt"),
]


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def main() -> int:
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    ok = True
    for name, expected, url in FILES:
        dest = DATA_DIR / name
        if dest.exists():
            got = sha256_bytes(dest.read_bytes())
            if got == expected:
                print(f"SKIP_OK {name} ({dest.stat().st_size}B)")
                continue
        req = urllib.request.Request(url, headers=HDR)
        with urllib.request.urlopen(req, timeout=60) as resp:
            data = resp.read()
        got = sha256_bytes(data)
        if got != expected:
            print(f"SHA_MISMATCH {name}: got {got}, expected {expected}", file=sys.stderr)
            ok = False
            continue
        dest.write_bytes(data)
        print(f"DOWNLOAD_OK {name} ({len(data)}B)")
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
