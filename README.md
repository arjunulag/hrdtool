# hrdtool

An HRD scoring tool for AI agents that says "inconclusive" when the data can't answer the question, tested on public BRCA1/2-labeled tumors.

## Why I built this

My research is on detecting homologous recombination deficiency (HRD), the DNA repair defect behind BRCA1/2-type cancers, from mutational signatures. HRD matters because these tumors respond to PARP inhibitors and platinum drugs.

I've been reading about AI agents that run biology analyses. Agents call tools one sample at a time, and they trust what comes back. So I wondered what an HRD tool should say when someone hands it an exome or a low-coverage genome instead of the full-coverage genome the model was built on. A plain score below the cutoff reads as "not HRD", even when the data never had a chance to show the signal.

## What it does

- Scores HRD with the published HRDetect model (Davies et al. 2017) from six features: deletions with microhomology, Signature 3 and Signature 8 substitutions, two rearrangement signatures, and a copy-number HRD index.
- Returns **HRD**, **not HRD** or **inconclusive** for each tumor. It only says "not HRD" for full-coverage genomes with all six features. Otherwise a low score comes back as inconclusive, with the reason.
- It's written as a plain function with a description dict, in the same shape as the tools in the open-source [Biomni](https://github.com/snap-stanford/Biomni) agent, so an agent can call it.
- `scripts/benchmark.py` tests it on the paper's public data: 560 breast tumors as full genomes, the same tumors down-sampled to 10x, and as exomes, plus 73 ovarian and 96 pancreatic genomes.

## How it works

1. Each feature is transformed as log(1 + x) and standardized with the training mean and sd. The paper gives the weights but not the means and sds, so I recovered them from the published normalized values. The fit is exact.
2. The weighted sum goes through a logistic function, giving a probability between 0 and 1. The paper's cutoff for HRD is 0.7.
3. Score ≥ 0.7 → HRD. Score < 0.7 on a full-coverage genome with all features → not HRD. Anything else → inconclusive.

## Results

From `results/summary.json` (run on my laptop). "BRCA1/2-null" means both copies of BRCA1 or BRCA2 are knocked out: 77 of the breast tumors.

- **Reproduction:** my code matches the paper's published scores for all 560 breast, 73 ovarian and 96 pancreatic genomes (largest difference 3e-7).
- **Full genomes:** AUROC 0.946. 76 of 77 BRCA1/2-null tumors scored ≥ 0.7. Ovarian: 30 of 30. Pancreatic: 5 of 5.
- **Exomes of the same tumors:** a plain score called **37 of 77 BRCA1/2-null tumors "not HRD"** (AUROC 0.712). The tool calls those 37 inconclusive. The cost: it's also inconclusive for 403 of 469 tumors with no BRCA1/2 finding. Exome data mostly can't rule HRD out. The paper's exome-retrained model does better (56 of 77, AUROC 0.901), but exomes still miss a lot.
- **10x genomes:** the overall AUROC barely moves (0.945), but 8 of 77 BRCA1/2-null tumors drop below the cutoff. The tool calls those inconclusive too.
- **The surprise:** at 10x, the copy-number HRD index alone falls from AUROC 0.880 to 0.725, the biggest drop of the six features. The share of deletions with microhomology doesn't drop at all (0.920 → 0.947). My guess is that it's a ratio, so calling fewer deletions doesn't change it much. In exomes, the median BRCA1/2-null tumor has only 90 substitutions (vs 8,170 in its full genome), and 29 of 77 have zero Signature 3 substitutions.

The full table, with 95% bootstrap confidence intervals, is in `public/index.html`.

## Honest limitations

- I didn't sequence anything or call any mutations. The inputs are the paper's per-tumor summary features, not raw data. The 10x and exome features are the paper's own down-sampling.
- HRDetect was trained on these same 560 breast genomes, so the full-genome breast numbers are in-sample. Ovarian and pancreatic are separate cohorts, but small (30 and 5 BRCA1/2-null tumors).
- "Scored HRD with no BRCA1/2 finding" (47 of 469 breast genomes) isn't the same as a false alarm. HRD has other causes, and I can't tell which of those are real.
- The inconclusive rule depends on the data type the caller passes in, not on anything measured from the sample. It's a simple rule, and it makes the tool inconclusive for most exomes by design.
- For exomes, I couldn't exactly reproduce the paper's cohort-level scores (largest difference 0.046), so the exome numbers use my own calculation, plus the paper's published exome-model scores.
- I haven't run it inside an agent with a real model yet. That needs an API key.

## How to run it

```
python -m venv .venv
.venv/Scripts/pip install -r requirements.txt   # on Mac/Linux: .venv/bin/pip
.venv/Scripts/python scripts/fetch_data.py      # downloads the paper's supplementary tables
.venv/Scripts/python -m pytest                  # 13 tests
.venv/Scripts/python scripts/benchmark.py       # about 3 minutes (bootstrap CIs)
.venv/Scripts/python scripts/report.py          # writes public/index.html
```

Use it as a function:

```python
from hrdtool import score_hrd_from_genome_features
print(score_hrd_from_genome_features("examples/five_breast_exomes.csv", data_type="exome"))
```

`results/example_log.txt` shows the output for five real tumors.

Adding it to a Biomni agent should be `agent.add_tool(score_hrd_from_genome_features)`. I haven't run that yet because it needs an LLM key.

## Data and privacy

The data is the public supplementary tables of Davies H. et al., "HRDetect is a predictor of BRCA1 and BRCA2 deficiency based on mutational signatures", *Nature Medicine* 23, 517–525 (2017), [doi:10.1038/nm.4292](https://doi.org/10.1038/nm.4292). These are summary features per tumor with study sample IDs, with no names or clinical records. The downloaded files aren't in this repo. `scripts/fetch_data.py` gets them, and `results/data_manifest.json` records their SHA-256 hashes.
