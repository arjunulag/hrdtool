"""Build the static report at public/index.html from results/summary.json."""

from __future__ import annotations

import html
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
S = json.loads((ROOT / "results" / "summary.json").read_text())
OUT = ROOT / "public" / "index.html"

CSS = """
.viz-root{color-scheme:light;--surface-1:#ffffff;--surface-2:#f6f6f4;--text-primary:#191919;--text-secondary:#666666;--grid:#e4e4e4;
--series-1:#257de0;--series-2:#f47230;--series-3:#00b894}
@media (prefers-color-scheme: dark){:root:where(:not([data-theme="light"])) .viz-root{color-scheme:dark;--surface-1:#191919;--surface-2:#222222;--text-primary:#efefef;--text-secondary:#9c9c9c;--grid:#333333;
--series-1:#338ced;--series-2:#e76624;--series-3:#00a888}}
body{margin:0}
.viz-root{background:var(--surface-1);color:var(--text-primary);font:15px/1.55 system-ui,-apple-system,Segoe UI,sans-serif;min-height:100vh}
main{max-width:860px;margin:0 auto;padding:32px 20px 64px}
h1{font-size:26px;margin:0 0 6px} h2{font-size:19px;margin:36px 0 8px} .sub{color:var(--text-secondary);margin:0 0 20px}
table{border-collapse:collapse;width:100%;font-size:14px;margin:8px 0 4px} th,td{text-align:left;padding:6px 8px;border-bottom:1px solid var(--grid)}
th{color:var(--text-secondary);font-weight:600} td.n,th.n{text-align:right;font-variant-numeric:tabular-nums}
.legend{display:flex;gap:18px;flex-wrap:wrap;font-size:13px;color:var(--text-secondary);margin:6px 0}
.sw{display:inline-block;width:12px;height:12px;border-radius:3px;margin-right:6px;vertical-align:-1px}
svg text{fill:var(--text-primary);font:13px system-ui,sans-serif} svg .muted{fill:var(--text-secondary)}
svg rect.mark:hover{opacity:.8} .note{color:var(--text-secondary);font-size:13px}
details{margin-top:6px} summary{cursor:pointer;color:var(--text-secondary);font-size:13px}
code{font-size:13px}
"""

CALLS = [("HRD", "--series-1", "called HRD"), ("not HRD", "--series-2", "called not HRD (a confident miss)"), ("inconclusive", "--series-3", "inconclusive")]


def legend() -> str:
    return '<div class="legend">' + "".join(
        f'<span><span class="sw" style="background:var({v})"></span>{html.escape(lbl)}</span>' for _, v, lbl in CALLS
    ) + "</div>"


def stacked_chart() -> str:
    """The 77 BRCA1/2-null breast tumors: what a plain score says vs what the tool says."""
    tc = S["tool_calls"]
    rows = []
    for key, name in [("breast_wgs", "Full genome"), ("breast_10x", "10x genome"), ("breast_exome", "Exome")]:
        n = sum(tc[key]["calls"]["brca_null"].values())
        missed = tc[key]["brca_null_plain_score_says_not_hrd"]
        plain = {"HRD": n - missed, "not HRD": missed, "inconclusive": 0}
        tool = {k: tc[key]["calls"]["brca_null"].get(k, 0) for k, _, _ in CALLS}
        rows.append((f"{name}, plain score", plain, n))
        rows.append((f"{name}, this tool", tool, n))
    W, left, bar_h, gap, top = 820, 170, 22, 16, 14
    plot_w = W - left - 20
    H = top + len(rows) * (bar_h + gap) + 24
    parts = [f'<svg viewBox="0 0 {W} {H}" width="100%" role="img" aria-label="Calls for 77 BRCA1/2-null tumors by data type">']
    for i, (label, counts, n) in enumerate(rows):
        y = top + i * (bar_h + gap) + (8 if i % 2 == 0 and i else 0) * 0
        parts.append(f'<text x="{left - 10}" y="{y + bar_h / 2 + 4}" text-anchor="end">{html.escape(label)}</text>')
        x = left
        for k, var, lbl in CALLS:
            c = counts[k]
            if not c:
                continue
            w = plot_w * c / n
            parts.append(
                f'<rect class="mark" x="{x:.1f}" y="{y}" width="{max(w - 2, 1):.1f}" height="{bar_h}" rx="4" style="fill:var({var})">'
                f"<title>{html.escape(label)}: {c} of {n} {html.escape(lbl)}</title></rect>"
            )
            if w > 26:
                parts.append(f'<text x="{x + 6:.1f}" y="{y + bar_h / 2 + 4}" style="fill:#fff;font-weight:600">{c}</text>')
            else:
                parts.append(f'<text class="muted" x="{x - 4:.1f}" y="{y - 3}" text-anchor="end">{c} {html.escape(k)}</text>')
            x += w
    ax = top + len(rows) * (bar_h + gap) + 14
    for t in (0, 25, 50, 77):
        parts.append(f'<text class="muted" x="{left + plot_w * t / 77:.1f}" y="{ax}" text-anchor="middle">{t}</text>')
    parts.append("</svg>")
    return "".join(parts)


def feature_table() -> str:
    names = {
        "del.mh.prop": "Deletions with microhomology (share)",
        "e.3": "Signature 3 substitutions",
        "SV3": "Rearrangement signature 3",
        "SV5": "Rearrangement signature 5",
        "hrd": "Copy-number HRD index",
        "e.8": "Signature 8 substitutions",
    }
    sf = S["single_feature_auc"]
    out = ["<table><tr><th>Feature, on its own</th><th class=n>Full genome</th><th class=n>10x genome</th><th class=n>Exome</th></tr>"]
    for f, nm in names.items():
        cells = []
        for k in ("breast_wgs", "breast_10x", "breast_exome"):
            v = sf[k][f]
            cells.append(f"<td class=n>{v['auc']:.3f}</td>" if v else "<td class=n>not available</td>")
        out.append(f"<tr><td>{nm}</td>{''.join(cells)}</tr>")
    out.append("</table>")
    return "".join(out)


def perf_table() -> str:
    P = S["performance"]
    rows = [
        ("Breast, full genome (560)", "breast_wgs"),
        ("Breast, 10x genome, one tumor at a time", "breast_10x_one_at_a_time"),
        ("Breast, 10x genome, re-standardized on the whole cohort (paper's method)", "breast_10x_cohort_restandardized"),
        ("Breast, exome, one tumor at a time", "breast_exome_one_at_a_time"),
        ("Breast, exome, re-standardized on the whole cohort", "breast_exome_cohort_restandardized"),
        ("Breast, exome, paper's exome-retrained model (published scores)", "breast_exome_published_exome_model"),
        ("Ovarian, full genome (73)", "ovarian_wgs"),
        ("Pancreatic, full genome (96)", "pancreatic_wgs"),
    ]
    out = ["<table><tr><th>Data</th><th class=n>AUROC (95% CI)</th><th class=n>BRCA1/2-null scored ≥ 0.7</th><th class=n>No BRCA1/2 finding, scored ≥ 0.7</th></tr>"]
    for nm, k in rows:
        p = P[k]
        out.append(
            f"<tr><td>{html.escape(nm)}</td><td class=n>{p['auc']:.3f} ({p['ci95'][0]:.2f}–{p['ci95'][1]:.2f})</td>"
            f"<td class=n>{p['caught_at_0.7']} / {p['brca_null']}</td><td class=n>{p['false_alarms_at_0.7']} / {p['no_brca']}</td></tr>"
        )
    out.append("</table>")
    return "".join(out)


def main() -> None:
    tc = S["tool_calls"]
    rep = S["reproduction"]
    med = S["feature_medians_brca_null"]
    ex = tc["breast_exome"]
    lo = tc["breast_10x"]
    body = f"""
<h1>When should an HRD tool say "I can't tell"?</h1>
<p class="sub">The published HRDetect model, rebuilt as an agent tool and tested on public BRCA1/2-labeled tumors as full genomes, 10x genomes and exomes. All numbers are from my own run on the paper's public tables.</p>

<h2>The 77 BRCA1/2-null breast tumors</h2>
<p>Every one of these tumors has lost both copies of BRCA1 or BRCA2, so they should all come back HRD. A plain score below 0.7 reads as "not HRD". The tool only gives that answer for full-coverage genomes with all six features. Otherwise it says "inconclusive".</p>
{legend()}
{stacked_chart()}
<p class="note">On exomes, the plain score would have called {ex['brca_null_plain_score_says_not_hrd']} of 77 BRCA1/2-null tumors "not HRD". The tool calls them inconclusive. The cost: it also says inconclusive for {ex['calls']['no_brca'].get('inconclusive', 0)} of 469 tumors with no BRCA1/2 finding. In other words, exome data mostly can't rule HRD out.</p>
<details><summary>Table view</summary>
<table><tr><th>Data</th><th class=n>Plain score: "not HRD"</th><th class=n>Tool: HRD</th><th class=n>Tool: not HRD</th><th class=n>Tool: inconclusive</th></tr>
{''.join(f"<tr><td>{nm}</td><td class=n>{tc[k]['brca_null_plain_score_says_not_hrd']}</td><td class=n>{tc[k]['calls']['brca_null'].get('HRD',0)}</td><td class=n>{tc[k]['calls']['brca_null'].get('not HRD',0)}</td><td class=n>{tc[k]['calls']['brca_null'].get('inconclusive',0)}</td></tr>" for nm,k in [('Full genome','breast_wgs'),('10x genome','breast_10x'),('Exome','breast_exome')])}
</table></details>

<h2>Which signals survive cheaper data</h2>
<p>AUROC for each feature alone (1.0 = perfect separation of BRCA1/2-null from no BRCA1/2 finding, 0.5 = coin flip). At 10x, the copy-number HRD index drops the most. The share of deletions with microhomology doesn't drop at all, probably because it's a ratio: fewer deletions get called, but the share stays about the same. Exomes have no rearrangement or copy-number features, and a median of {med['substitutions_total']['exome_median']:.0f} substitutions per BRCA1/2-null tumor (vs {med['substitutions_total']['wgs_median']:,.0f} in full genomes). {med['exome_brca_null_with_zero_signature3']} of the 77 have zero Signature 3 substitutions in their exome.</p>
{feature_table()}

<h2>Full results</h2>
{perf_table()}
<p class="note">"No BRCA1/2 finding, scored ≥ 0.7" isn't the same as a false alarm. HRD has other causes (other genes, for example), so some of these tumors may really be HRD. HRDetect was trained on the full-coverage breast genomes, so that row is in-sample. The ovarian and pancreatic rows are separate cohorts.</p>

<h2>Checks</h2>
<ul>
<li>My code reproduces the paper's published scores for all {rep['breast_wgs']['samples']} breast, {rep['ovarian_wgs']['samples']} ovarian and {rep['pancreatic_wgs']['samples']} pancreatic genomes (largest difference {max(rep[k]['max_abs_diff'] for k in ('breast_wgs','ovarian_wgs','pancreatic_wgs')):.1e}).</li>
<li>For 10x genomes, the paper re-standardized each feature across the whole 10x cohort. I reproduce that too (largest difference {rep['breast_10x_cohort']['max_abs_diff']:.1e}). For exomes I get close but not exact (largest difference {rep['breast_exome_cohort']['max_abs_diff']:.3f}), so the exome rows use my own calculation plus the paper's published exome-model scores.</li>
<li>At 10x, scoring one tumor at a time caught {S['performance']['breast_10x_one_at_a_time']['caught_at_0.7']} of 77, and the cohort method caught {S['performance']['breast_10x_cohort_restandardized']['caught_at_0.7']}. Same AUROC.</li>
</ul>

<h2>Data</h2>
<p class="note">Davies H. et al., "HRDetect is a predictor of BRCA1 and BRCA2 deficiency based on mutational signatures", Nature Medicine 23, 517–525 (2017), supplementary tables 1, 3, 6, 7 and 8. These are summary features per tumor (signature exposures, deletion counts, rearrangement signatures, copy-number index), not raw sequencing data. No patient-identifying data is used.</p>
"""
    OUT.parent.mkdir(exist_ok=True)
    OUT.write_text(
        f'<!DOCTYPE html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">'
        f"<title>HRD tool benchmark</title><style>{CSS}</style></head><body><div class=\"viz-root\"><main>{body}</main></div></body></html>",
        encoding="utf-8",
    )
    print(f"wrote {OUT}")


if __name__ == "__main__":
    main()
