import math

import numpy as np
import pytest

from hrdtool import hrdetect
from hrdtool.data import RAW

needs_data = pytest.mark.skipif(not (RAW / "MOESM9.xlsx").exists(), reason="run scripts/fetch_data.py first")


def test_training_average_gives_intercept_only():
    # A tumor sitting exactly at the training mean of every feature scores sigmoid(intercept).
    avg = {f: math.expm1(hrdetect.NORM[f][0]) for f in hrdetect.FEATURES}
    assert hrdetect.score(avg) == pytest.approx(1 / (1 + math.exp(-hrdetect.INTERCEPT)))


def test_missing_features_count_as_average():
    assert hrdetect.score({}) == pytest.approx(1 / (1 + math.exp(-hrdetect.INTERCEPT)))
    assert hrdetect.normalise("e.3", float("nan")) == 0.0


def test_more_signature3_raises_score():
    base = {"del.mh.prop": 0.2, "e.3": 100, "SV3": 2, "SV5": 5, "hrd": 8, "e.8": 50}
    more = dict(base, **{"e.3": 3000})
    assert hrdetect.score(more) > hrdetect.score(base)


def test_weights_match_paper_order():
    # del.mh.prop has the biggest weight, Signature 8 the smallest.
    w = hrdetect.WEIGHTS
    assert max(w, key=w.get) == "del.mh.prop"
    assert min(w, key=w.get) == "e.8"


@needs_data
def test_reproduces_published_scores_for_560_breast_genomes():
    from hrdtool import data

    df = data.breast_wgs()
    mine = df.apply(lambda r: hrdetect.score({f: r.get(f) for f in hrdetect.FEATURES}), axis=1)
    diff = np.abs(mine - df["predictorProb"].astype(float))
    assert len(df) == 560
    assert diff.max() < 1e-5


@needs_data
def test_labels_match_paper_counts():
    from hrdtool import data

    y = data.breast_wgs()["y"]
    assert (y == 1).sum() == 77  # the paper's 77 BRCA1/2-null tumors
    assert (y == 0).sum() == 469
    assert y.isna().sum() == 14  # one copy hit only

