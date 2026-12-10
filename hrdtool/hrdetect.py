"""HRDetect score from six genome features.

The model is the published one from Davies et al. 2017 (Nature Medicine,
Supplementary Table 3a). Each feature is log-transformed as log(1 + x), then
standardized with the mean and sd of the 560 training genomes, multiplied by its
lasso weight, summed with the intercept, and passed through a logistic function.

The published tables give the weights but not the mean and sd. I recovered them by
fitting log(1 + raw) against the published "normalised" columns. The fit is exact
(max error about 1e-14), and tests/test_hrdetect.py checks that this module
reproduces the published probabilities for all 560 genomes.
"""

from __future__ import annotations

import math
from typing import Mapping

# feature -> lasso weight (Supplementary Table 3a)
WEIGHTS = {
    "del.mh.prop": 2.397734,  # share of deletions with microhomology at the breakpoint
    "e.3": 1.611430,  # substitutions assigned to Signature 3
    "SV3": 1.153182,  # rearrangement signature 3 (small tandem duplications)
    "SV5": 0.846709,  # rearrangement signature 5 (deletions)
    "hrd": 0.666545,  # copy-number HRD index (LOH + TAI + LST)
    "e.8": 0.090619,  # substitutions assigned to Signature 8
}
INTERCEPT = -3.364199

# feature -> (mean, sd) of log(1 + x) in the 560 training genomes
NORM = {
    "del.mh.prop": (0.2181071505728891, 0.09046232980025277),
    "e.3": (2.096041676199132, 3.554585560364083),
    "SV3": (1.2604563218320477, 1.6573162614019747),
    "SV5": (1.9353002665922288, 1.4829338686564895),
    "hrd": (2.1946073411482443, 0.7495348338413238),
    "e.8": (4.39017005995576, 3.179072917893921),
}

FEATURES = list(WEIGHTS)
CUTOFF = 0.7  # the paper's threshold for calling a tumor HRD


def normalise(feature: str, value: float | None) -> float:
    """Standardized log(1 + x). A missing value maps to 0, the training mean."""
    if value is None or (isinstance(value, float) and math.isnan(value)):
        return 0.0
    mean, sd = NORM[feature]
    return (math.log1p(float(value)) - mean) / sd


def contributions(features: Mapping[str, float | None]) -> dict[str, float]:
    """Each feature's contribution to the log-odds, plus the intercept."""
    out = {"intercept": INTERCEPT}
    for f in FEATURES:
        out[f] = WEIGHTS[f] * normalise(f, features.get(f))
    return out


def score(features: Mapping[str, float | None]) -> float:
    """HRDetect probability between 0 and 1."""
    z = sum(contributions(features).values())
    return 1.0 / (1.0 + math.exp(-z))
