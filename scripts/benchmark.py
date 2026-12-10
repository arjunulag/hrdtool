"""Run the whole benchmark and write results/summary.json and results/per_sample.csv.

Questions:
1. Does my code reproduce the published HRDetect scores?
2. How well does each scoring approach find BRCA1/2-null tumors in full-coverage
   genomes, 10x genomes and exomes of the same 560 breast tumors?
3. What does the tool say about the BRCA1/2-null tumors the score misses?
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from hrdtool import data, hrdetect  # noqa: E402
from hrdtool.tool import call_sample  # noqa: E402

RESULTS = ROOT / "results"
RNG = np.random.default_rng(20261209)
N_BOOT = 2000


def single_sample_scores(df: pd.DataFrame) -> pd.Series:
    """Score each tumor on its own with the published (full-coverage) constants."""
    return df.apply(lambda r: hrdetect.score({f: r.get(f) for f in hrdetect.FEATURES}), axis=1)


def cohort_scores(df: pd.DataFrame) -> pd.Series:
    """The paper's approach for other data types: re-standardize each feature using
    the mean and sd of the whole cohort sequenced the same way, then apply the same
    weights. Needs the whole cohort, not one sample."""
    z = np.full(len(df), hrdetect.INTERCEPT)
    for f in hrdetect.FEATURES:
        lx = np.log1p(df[f].astype(float))
        z = z + hrdetect.WEIGHTS[f] * ((lx - lx.mean()) / lx.std()).fillna(0).to_numpy()
    return pd.Series(1 / (1 + np.exp(-z)), index=df.index)


def auc_ci(y: np.ndarray, s: np.ndarray) -> dict:
    auc = roc_auc_score(y, s)
    boots = []
    pos, neg = np.where(y == 1)[0], np.where(y == 0)[0]
    for _ in range(N_BOOT):
        idx = np.concatenate([RNG.choice(pos, len(pos)), RNG.choice(neg, len(neg))])
        boots.append(roc_auc_score(y[idx], s[idx]))
    lo, hi = np.percentile(boots, [2.5, 97.5])
    return {"auc": round(float(auc), 3), "ci95": [round(float(lo), 3), round(float(hi), 3)]}


def evaluate(df: pd.DataFrame, s: pd.Series) -> dict:
    keep = df["y"].notna()
    y = df.loc[keep, "y"].astype(int).to_numpy()
    sc = s[keep].astype(float).fillna(0).to_numpy()
    pos = y == 1
    return {
        **auc_ci(y, sc),
        "brca_null": int(pos.sum()),
        "no_brca": int((~pos).sum()),
        "caught_at_0.7": int((sc[pos] >= hrdetect.CUTOFF).sum()),
        "false_alarms_at_0.7": int((sc[~pos] >= hrdetect.CUTOFF).sum()),
    }


def single_feature_aucs(df: pd.DataFrame) -> dict:
    keep = df["y"].notna()
    y = df.loc[keep, "y"].astype(int).to_numpy()
    out = {}
    for f in hrdetect.FEATURES:
        x = df.loc[keep, f].astype(float)
        if x.notna().sum() == 0:
            out[f] = None
            continue
        out[f] = auc_ci(y, x.fillna(0).to_numpy())
    return out


def tool_calls(df: pd.DataFrame, data_type: str) -> dict:
    calls = df.apply(lambda r: call_sample({f: r.get(f) for f in hrdetect.FEATURES}, data_type)["call"], axis=1)
    out = {}
    for name, mask in [("brca_null", df["y"] == 1), ("no_brca", df["y"] == 0)]:
        out[name] = {k: int(v) for k, v in calls[mask].value_counts().items()}
    return out, calls


def main() -> int:
    RESULTS.mkdir(exist_ok=True)
    wgs, low, exo = data.breast_wgs(), data.breast_10x(), data.breast_exome()
    ov, pa = data.ovarian_wgs(), data.pancreatic_wgs()
    summary: dict = {"labels": "1 = BRCA1/2 biallelic loss; 0 = no BRCA1/2 finding; one-copy-only tumors left out"}

    # 1. reproduction
    rep = {}
    for name, df, fn in [
        ("breast_wgs", wgs, single_sample_scores),
        ("ovarian_wgs", ov, single_sample_scores),
        ("pancreatic_wgs", pa, single_sample_scores),
        ("breast_10x_cohort", low, cohort_scores),
        ("breast_exome_cohort", exo, cohort_scores),
    ]:
        pub = df["HRDetect.score"] if "HRDetect.score" in df else df["predictorProb"]
        diff = (fn(df) - pub.astype(float)).abs()
        rep[name] = {"samples": int(len(df)), "max_abs_diff": float(diff.max()), "within_1e-5": int((diff < 1e-5).sum())}
    summary["reproduction"] = rep

    # 2. performance
    s_wgs, s_low_single, s_low_cohort = single_sample_scores(wgs), single_sample_scores(low), cohort_scores(low)
    s_exo_single, s_exo_cohort = single_sample_scores(exo), cohort_scores(exo)
    perf = {
        "breast_wgs": evaluate(wgs, s_wgs),
        "breast_10x_one_at_a_time": evaluate(low, s_low_single),
        "breast_10x_cohort_restandardized": evaluate(low, s_low_cohort),
        "breast_exome_one_at_a_time": evaluate(exo, s_exo_single),
        "breast_exome_cohort_restandardized": evaluate(exo, s_exo_cohort),
        "breast_exome_published_exome_model": evaluate(exo, exo["exome.class.score"].astype(float)),
        "ovarian_wgs": evaluate(ov, single_sample_scores(ov)),
        "pancreatic_wgs": evaluate(pa, single_sample_scores(pa)),
    }
    summary["performance"] = perf
    summary["single_feature_auc"] = {
        "breast_wgs": single_feature_aucs(wgs),
        "breast_10x": single_feature_aucs(low),
        "breast_exome": single_feature_aucs(exo),
    }

    # How much smaller the features get at 10x (medians among BRCA-null tumors)
    pos = wgs["y"] == 1
    shrink = {}
    for f in hrdetect.FEATURES:
        a, b = wgs.loc[pos, f].astype(float).median(), low.set_index("Sample").loc[wgs.loc[pos, "Sample"], f].astype(float).median()
        shrink[f] = {"wgs_median": round(float(a), 3), "10x_median": round(float(b), 3)}
    shrink["substitutions_total"] = {
        "wgs_median": float(data.substitution_total(wgs)[pos].median()),
        "10x_median": float(data.substitution_total(low)[low["y"] == 1].median()),
        "exome_median": float(data.substitution_total(exo)[exo["y"] == 1].median()),
    }
    shrink["exome_brca_null_with_zero_signature3"] = int(((exo["y"] == 1) & (exo["e.3"].fillna(0) == 0)).sum())
    summary["feature_medians_brca_null"] = shrink

    # 3. tool calls (one sample at a time, which is how an agent calls a tool)
    tc = {}
    per = []
    for name, df, dt, s in [
        ("breast_wgs", wgs, "wgs", s_wgs),
        ("breast_10x", low, "wgs_low_coverage", s_low_single),
        ("breast_exome", exo, "exome", s_exo_single),
        ("ovarian_wgs", ov, "wgs", single_sample_scores(ov)),
        ("pancreatic_wgs", pa, "wgs", single_sample_scores(pa)),
    ]:
        counts, calls = tool_calls(df, dt)
        # what a plain score would have said for the same tumors
        plain_missed = int(((df["y"] == 1) & (s < hrdetect.CUTOFF)).sum())
        tc[name] = {"data_type": dt, "calls": counts, "brca_null_plain_score_says_not_hrd": plain_missed,
                    "brca_null_tool_says_not_hrd": counts["brca_null"].get("not HRD", 0)}
        per.append(pd.DataFrame({"dataset": name, "Sample": df["Sample"], "label": df["y"], "score_one_at_a_time": s.round(6), "tool_call": calls}))
    summary["tool_calls"] = tc

    pd.concat(per).to_csv(RESULTS / "per_sample.csv", index=False)
    (RESULTS / "summary.json").write_text(json.dumps(summary, indent=2))
    print(json.dumps(summary, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
