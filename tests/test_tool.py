import inspect

import pandas as pd
import pytest

from hrdtool import TOOL_DESCRIPTION, call_sample, score_hrd_from_genome_features

STRONG = {"del.mh.prop": 0.45, "e.3": 4000, "SV3": 60, "SV5": 40, "hrd": 25, "e.8": 1500}
WEAK = {"del.mh.prop": 0.10, "e.3": 0, "SV3": 0, "SV5": 2, "hrd": 3, "e.8": 100}


def test_strong_tumor_is_hrd_on_any_data_type():
    for dt in ("wgs", "wgs_low_coverage", "exome"):
        assert call_sample(STRONG, dt)["call"] == "HRD"


def test_weak_tumor_is_not_hrd_only_on_full_genome():
    assert call_sample(WEAK, "wgs")["call"] == "not HRD"
    for dt in ("wgs_low_coverage", "exome"):
        res = call_sample(WEAK, dt)
        assert res["call"] == "inconclusive"
        assert res["reason"]


def test_missing_feature_blocks_confident_negative():
    partial = {k: v for k, v in WEAK.items() if k != "hrd"}
    res = call_sample(partial, "wgs")
    assert res["call"] == "inconclusive"
    assert "hrd" in res["missing"]


def test_bad_data_type():
    with pytest.raises(ValueError):
        call_sample(WEAK, "rna")


def test_description_matches_function_signature():
    # Same check Biomni's registry relies on: every described parameter exists, and
    # required/optional match the function's defaults.
    sig = inspect.signature(score_hrd_from_genome_features)
    assert TOOL_DESCRIPTION["name"] == score_hrd_from_genome_features.__name__
    req = [p["name"] for p in TOOL_DESCRIPTION["required_parameters"]]
    opt = {p["name"]: p["default"] for p in TOOL_DESCRIPTION["optional_parameters"]}
    for name, param in sig.parameters.items():
        if param.default is inspect.Parameter.empty:
            assert name in req
        else:
            assert opt[name] == param.default
    assert set(req) | set(opt) == set(sig.parameters)


def test_tool_writes_calls_and_returns_log(tmp_path):
    f = tmp_path / "features.csv"
    pd.DataFrame([{"Sample": "A", **STRONG}, {"Sample": "B", **WEAK}]).to_csv(f, index=False)
    log = score_hrd_from_genome_features(str(f), "exome", str(tmp_path / "out"))
    out = pd.read_csv(tmp_path / "out" / "hrd_calls.csv")
    assert list(out["call"]) == ["HRD", "inconclusive"]
    assert "inconclusive: 1" in log


def test_tool_handles_missing_sample_column(tmp_path):
    f = tmp_path / "bad.csv"
    pd.DataFrame([{"x": 1}]).to_csv(f, index=False)
    assert "ERROR" in score_hrd_from_genome_features(str(f))
