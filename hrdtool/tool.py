"""An HRD tool written in the same shape as the tools in the open-source Biomni agent:
a plain function that takes file paths, writes its outputs to a folder, and returns
a readable research log. The matching description dict is TOOL_DESCRIPTION.

The main idea: the tool only gives a confident "not HRD" in the setting the model
was validated in (full-coverage whole genomes with all six features). Anywhere
else, a low score comes back as "inconclusive", with the reason.
"""

from __future__ import annotations

import math
from pathlib import Path

import pandas as pd

from . import hrdetect

DATA_TYPES = {
    "wgs": "whole genome, 30x or more",
    "wgs_low_coverage": "whole genome, under about 15x",
    "exome": "exome or gene panel",
}

REASONS = {
    "wgs_low_coverage": "low-coverage genome: fewer mutations are called, so a low score can come from missing data",
    "exome": "exome data: there are no rearrangement or copy-number features, and only a few dozen substitutions per tumor",
}


def _is_missing(v) -> bool:
    return v is None or (isinstance(v, float) and math.isnan(v))


def call_sample(features: dict, data_type: str = "wgs") -> dict:
    """Score one sample and decide HRD / not HRD / inconclusive."""
    if data_type not in DATA_TYPES:
        raise ValueError(f"data_type must be one of {sorted(DATA_TYPES)}")
    clean = {f: (None if _is_missing(features.get(f)) else float(features.get(f))) for f in hrdetect.FEATURES}
    missing = [f for f, v in clean.items() if v is None]
    p = hrdetect.score(clean)
    contrib = hrdetect.contributions(clean)
    if p >= hrdetect.CUTOFF:
        call, reason = "HRD", ""
    elif data_type == "wgs" and not missing:
        call, reason = "not HRD", ""
    else:
        call = "inconclusive"
        parts = []
        if data_type != "wgs":
            parts.append(REASONS[data_type])
        if missing:
            parts.append("missing features: " + ", ".join(missing))
        reason = "; ".join(parts)
    top = max(hrdetect.FEATURES, key=lambda f: contrib[f])
    return {"score": p, "call": call, "reason": reason, "missing": missing, "top_feature": top, **{f"contrib.{k}": v for k, v in contrib.items()}}


def score_hrd_from_genome_features(features_path: str, data_type: str = "wgs", output_dir: str = "./hrd_results") -> str:
    """Score homologous recombination deficiency (HRD) for tumors from six genome features,
    using the published HRDetect model (Davies et al. 2017), and refuse to call a tumor
    "not HRD" when the data type can't support that.

    Args:
        features_path: CSV or TSV with a 'Sample' column and any of these columns:
            del.mh.prop (share of deletions with microhomology), e.3 (Signature 3
            substitution count), SV3 and SV5 (rearrangement signature counts), hrd
            (copy-number HRD index), e.8 (Signature 8 substitution count).
        data_type: 'wgs', 'wgs_low_coverage' or 'exome'.
        output_dir: folder for hrd_calls.csv.

    Returns:
        A research log describing each step and the calls.
    """
    log = ["# HRD scoring (HRDetect model, Davies et al. 2017)", ""]
    path = Path(features_path)
    sep = "\t" if path.suffix.lower() in (".tsv", ".txt") else ","
    df = pd.read_csv(path, sep=sep)
    if "Sample" not in df.columns:
        return "\n".join(log + ["ERROR: the file needs a 'Sample' column."])
    present = [f for f in hrdetect.FEATURES if f in df.columns and df[f].notna().any()]
    log.append(f"Step 1: read {len(df)} samples from {path.name}. Data type: {DATA_TYPES.get(data_type, data_type)}.")
    log.append(f"Step 2: features found: {', '.join(present) or 'none'}. Missing ones count as the training average.")
    rows = []
    for _, r in df.iterrows():
        feats = {f: r.get(f) for f in hrdetect.FEATURES}
        res = call_sample(feats, data_type)
        rows.append({"Sample": r["Sample"], **res, "missing": ";".join(res["missing"])})
    out = pd.DataFrame(rows)
    outdir = Path(output_dir)
    outdir.mkdir(parents=True, exist_ok=True)
    out_path = outdir / "hrd_calls.csv"
    out.to_csv(out_path, index=False)
    counts = out["call"].value_counts().to_dict()
    log.append(
        f"Step 3: scored with cutoff {hrdetect.CUTOFF}. HRD: {counts.get('HRD', 0)}, "
        f"not HRD: {counts.get('not HRD', 0)}, inconclusive: {counts.get('inconclusive', 0)}."
    )
    if counts.get("inconclusive", 0):
        log.append("Inconclusive means the score is low but this data can't rule HRD out. Reasons:")
        for reason, n in out.loc[out["call"] == "inconclusive", "reason"].value_counts().items():
            log.append(f"  - {n} samples: {reason}")
    log.append(f"Saved per-sample scores, calls and feature contributions to {out_path}.")
    return "\n".join(log)


# Same schema as the entries in biomni/tool/tool_description/*.py
TOOL_DESCRIPTION = {
    "name": "score_hrd_from_genome_features",
    "description": (
        "Score homologous recombination deficiency (HRD, the BRCA1/BRCA2-type DNA repair defect) "
        "from six tumor genome features with the published HRDetect model. Returns HRD, not HRD, "
        "or inconclusive; a confident 'not HRD' is only given for full-coverage whole genomes."
    ),
    "required_parameters": [
        {
            "name": "features_path",
            "type": "str",
            "default": None,
            "description": "CSV or TSV with a Sample column and columns del.mh.prop, e.3, SV3, SV5, hrd, e.8 (any missing are treated as the training average)",
        }
    ],
    "optional_parameters": [
        {
            "name": "data_type",
            "type": "str",
            "default": "wgs",
            "description": "'wgs' (30x+ whole genome), 'wgs_low_coverage', or 'exome' (also use for gene panels)",
        },
        {
            "name": "output_dir",
            "type": "str",
            "default": "./hrd_results",
            "description": "Folder where hrd_calls.csv is written",
        },
    ],
}
