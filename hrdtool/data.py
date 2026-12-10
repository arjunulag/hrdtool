"""Load the HRDetect supplementary tables into tidy data frames."""

from __future__ import annotations

from pathlib import Path

import pandas as pd

RAW = Path(__file__).resolve().parents[1] / "data" / "raw"


def _read(file: str, sheet: str) -> pd.DataFrame:
    """Read a sheet whose header row is the first row starting with 'Sample'."""
    raw = pd.read_excel(RAW / file, sheet_name=sheet, header=None)
    first = raw.iloc[:, 0].astype(str).str.strip().str.lower()
    header_row = int(first[first == "sample"].index[0])
    df = raw.iloc[header_row + 1 :].copy()
    df.columns = [str(c).strip() for c in raw.iloc[header_row]]
    df = df.rename(columns={"sample": "Sample"})
    df = df[df["Sample"].notna()].reset_index(drop=True)
    for c in df.columns:
        if c not in ("Sample", "Gene", "ER status"):
            try:
                df[c] = pd.to_numeric(df[c])
            except (ValueError, TypeError):
                pass
    return df


def label(df: pd.DataFrame) -> pd.Series:
    """1 = both copies of BRCA1 or BRCA2 knocked out, 0 = no BRCA1/2 finding,
    NaN = only one copy hit (left out, as in the paper)."""
    gene = df["Gene"].astype(str).str.upper()
    has_brca = gene.isin(["BRCA1", "BRCA2"])
    mono = df["isBrcaMonoallelic"].astype(str).str.lower() == "true"
    y = pd.Series(0.0, index=df.index)
    y[has_brca] = 1.0
    y[has_brca & mono] = float("nan")
    return y


def _with_published(data: pd.DataFrame, pred: pd.DataFrame, cols: list[str]) -> pd.DataFrame:
    out = data.merge(pred[["Sample", *cols]], on="Sample", how="left")
    out["y"] = label(out)
    return out


def breast_wgs() -> pd.DataFrame:
    """560 breast cancer genomes at full coverage (Supp. Tables 1 and 3b)."""
    return _with_published(
        _read("MOESM9.xlsx", "Data"), _read("MOESM11.xlsx", "b.Predictor"), ["predictorProb"]
    )


def breast_10x() -> pd.DataFrame:
    """The same genomes down-sampled to 10x coverage (Supp. Table 6)."""
    return _with_published(
        _read("MOESM14.xlsx", "a.Data"), _read("MOESM14.xlsx", "b.Predictor"), ["predictorProb"]
    )


def breast_exome() -> pd.DataFrame:
    """The same tumors restricted to exome data (Supp. Table 7).
    No rearrangement or copy-number features exist here."""
    return _with_published(
        _read("MOESM15.xlsx", "a.Data"),
        _read("MOESM15.xlsx", "b.Predictor"),
        ["HRDetect.score", "exome.class.score"],
    )


def ovarian_wgs() -> pd.DataFrame:
    return _with_published(
        _read("MOESM16.xlsx", "a.Ovarian_data"),
        _read("MOESM16.xlsx", "c.Ovarian_predictor"),
        ["predictorProb"],
    )


def pancreatic_wgs() -> pd.DataFrame:
    return _with_published(
        _read("MOESM16.xlsx", "d.Pancreatic_data"),
        _read("MOESM16.xlsx", "f.Pancreatic_predictor"),
        ["predictorProb"],
    )


SBS_COLS_PREFIX = "e."
DEL_COLS = ["del.mh.count", "del.rep.count", "del.none.count"]


def substitution_total(df: pd.DataFrame) -> pd.Series:
    cols = [c for c in df.columns if c.startswith(SBS_COLS_PREFIX)]
    return df[cols].astype(float).fillna(0).sum(axis=1)


def deletion_total(df: pd.DataFrame) -> pd.Series:
    return df[DEL_COLS].astype(float).fillna(0).sum(axis=1)
