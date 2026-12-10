"""Download the public supplementary tables from Davies et al. 2017 (HRDetect).

Davies H, et al. "HRDetect is a predictor of BRCA1 and BRCA2 deficiency based on
mutational signatures." Nature Medicine 23, 517-525 (2017). doi:10.1038/nm.4292

Files land in data/raw/ (gitignored). SHA-256 hashes are written to
results/data_manifest.json so a rerun can confirm it used the same files.
"""

import hashlib
import json
import sys
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"
BASE = "https://static-content.springer.com/esm/art%3A10.1038%2Fnm.4292/MediaObjects/41591_2017_BFnm4292_MOESM{n}_ESM.xlsx"

# Supplementary table number -> ESM file number on the journal site
FILES = {
    "MOESM9.xlsx": (9, "Supp. Table 1: 560 breast WGS, features and BRCA1/2 status"),
    "MOESM11.xlsx": (11, "Supp. Table 3: final HRDetect weights and published scores"),
    "MOESM14.xlsx": (14, "Supp. Table 6: same 560 genomes down-sampled to 10x"),
    "MOESM15.xlsx": (15, "Supp. Table 7: same 560 tumors, exome-only features"),
    "MOESM16.xlsx": (16, "Supp. Table 8: ovarian and pancreatic WGS"),
}


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    h.update(path.read_bytes())
    return h.hexdigest()


def main() -> int:
    RAW.mkdir(parents=True, exist_ok=True)
    manifest = {}
    for name, (n, what) in FILES.items():
        dest = RAW / name
        if not dest.exists():
            url = BASE.format(n=n)
            req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
            with urllib.request.urlopen(req, timeout=60) as r:
                dest.write_bytes(r.read())
            print(f"downloaded {name}")
        if dest.read_bytes()[:2] != b"PK":
            print(f"{name} is not an xlsx file (blocked download?)", file=sys.stderr)
            return 1
        manifest[name] = {"what": what, "url": BASE.format(n=n), "sha256": sha256(dest)}
    out = ROOT / "results" / "data_manifest.json"
    out.parent.mkdir(exist_ok=True)
    out.write_text(json.dumps(manifest, indent=2))
    print(f"wrote {out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
