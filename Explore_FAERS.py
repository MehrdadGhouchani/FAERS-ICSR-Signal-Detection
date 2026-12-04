"""FAERS report-level disproportionality screening."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd

COLS = {
    "demo": ["primaryid", "caseid", "caseversion", "fda_dt", "event_dt",
             "age", "age_cod", "sex", "reporter_country"],
    "drug": ["primaryid", "role_cod", "drugname", "prod_ai"],
    "reac": ["primaryid", "pt"],
}

def load_table(root, prefix):
    paths = sorted(p for p in Path(root).rglob("*")
                   if p.is_file() and p.suffix.lower() == ".txt"
                   and p.name.lower().startswith(prefix)
                   and "delete" not in p.name.lower())
    if not paths:
        raise FileNotFoundError(f"No {prefix} tables in {root}")
    frames = []
    for path in paths:
        frame = pd.read_csv(path, sep="$", dtype=str, encoding="latin-1",
                            usecols=lambda c: c.lower() in COLS[prefix],
                            on_bad_lines="warn")
        frame.columns = frame.columns.str.lower()
        frames.append(frame)
    return pd.concat(frames, ignore_index=True)

def get_deleted_caseids(root):
    deleted = set()
    for path in Path(root).rglob("*"):
        if path.is_file() and path.suffix.lower() == ".txt" and "delete" in path.name.lower():
            for line in path.read_text(encoding="latin-1").splitlines():
                token = line.strip()
                if token.isdigit():
                    deleted.add(token)
    return deleted

def normalize_text(series):
    return series.fillna("").str.lower().str.strip().str.replace(r"\s+", " ", regex=True)

def get_all_ror05_signals(data_dir, roles=None, date_col="fda_dt",
                          start_date=None, end_date=None, min_a=3,
                          min_ror05=1.0, drug=None, pt=None):
    """Screen pairs, or inspect a targeted pair without screening thresholds."""
    roles = ["PS", "SS"] if roles is None else roles
    if (drug is None) != (pt is None):
        raise ValueError("Provide both drug and pt for a targeted query")
    if min_a < 1:
        raise ValueError("min_a must be positive")
    demo, drugs, reac = (load_table(data_dir, p) for p in ("demo", "drug", "reac"))
    demo = demo.dropna(subset=["caseid", "primaryid"]).copy()
    demo = demo[~demo["caseid"].isin(get_deleted_caseids(data_dir))].copy()
    demo["_date"] = pd.to_datetime(demo["fda_dt"], format="%Y%m%d", errors="coerce")
    demo["_pid"] = pd.to_numeric(demo["primaryid"], errors="coerce").fillna(-1)
    # Retain the latest report before applying the analysis date window.
    demo = demo.sort_values(["caseid", "_date", "_pid"], na_position="first")
    demo = demo.drop_duplicates("caseid", keep="last")
    dates = pd.to_datetime(demo[date_col], format="%Y%m%d", errors="coerce")
    if start_date:
        demo = demo[dates >= pd.Timestamp(start_date)]
    if end_date:
        demo = demo[dates.loc[demo.index] <= pd.Timestamp(end_date)]
    valid = set(demo["primaryid"])
    ingredient = normalize_text(drugs["prod_ai"]) if "prod_ai" in drugs else pd.Series("", index=drugs.index)
    name = normalize_text(drugs["drugname"])
    drugs["drug_norm"] = ingredient.where(ingredient.ne(""), name)
    role_ok = drugs["role_cod"].fillna("").str.strip().str.upper().isin(
        {r.strip().upper() for r in roles})
    ds = drugs.loc[drugs["primaryid"].isin(valid) & role_ok & drugs["drug_norm"].ne(""),
                   ["primaryid", "drug_norm"]].drop_duplicates()
    reac["pt_norm"] = normalize_text(reac["pt"])
    rs = reac.loc[reac["primaryid"].isin(valid) & reac["pt_norm"].ne(""),
                  ["primaryid", "pt_norm"]].drop_duplicates()
    universe = set(ds["primaryid"]) & set(rs["primaryid"])
    ds, rs = ds[ds["primaryid"].isin(universe)], rs[rs["primaryid"].isin(universe)]
    n = len(universe)
    if not n:
        raise ValueError("No eligible reports in analysis universe")
    print(f"Analysis universe: {n:,} reports")
    dt = ds.groupby("drug_norm")["primaryid"].nunique().rename("drug_total")
    rt = rs.groupby("pt_norm")["primaryid"].nunique().rename("pt_total")
    if drug is not None:
        drug, pt = normalize_text(pd.Series([drug, pt])).tolist()
        dp = set(ds.loc[ds["drug_norm"].eq(drug), "primaryid"])
        rp = set(rs.loc[rs["pt_norm"].eq(pt), "primaryid"])
        if not dp or not rp:
            raise ValueError("Drug or PT not found by exact normalized match")
        df = pd.DataFrame([dict(drug_norm=drug, pt_norm=pt, a=len(dp & rp),
                                drug_total=len(dp), pt_total=len(rp))])
    else:
        pairs = ds.merge(rs, on="primaryid")
        df = pairs.groupby(["drug_norm", "pt_norm"])["primaryid"].nunique().rename("a").reset_index()
        df = df[df["a"] >= min_a].merge(dt, on="drug_norm").merge(rt, on="pt_norm")
    df["b"] = df["drug_total"] - df["a"]
    df["c"] = df["pt_total"] - df["a"]
    df["d"] = n - df["a"] - df["b"] - df["c"]
    cells = df[["a", "b", "c", "d"]].to_numpy(dtype=float)
    corrected = (cells == 0).any(axis=1)
    A, B, C, D = (cells + 0.5 * corrected[:, None]).T
    ror = A * D / (B * C)
    se = np.sqrt(1/A + 1/B + 1/C + 1/D)
    df["ror"] = ror
    df["ror05"] = np.exp(np.log(ror) - 1.96 * se)
    df["ror95"] = np.exp(np.log(ror) + 1.96 * se)
    df["continuity_corrected"] = corrected
    df["passes_screen"] = (df["a"] >= min_a) & (df["ror05"] > min_ror05)
    if drug is None:
        df = df[df["passes_screen"]]
    return df.sort_values(["ror05", "a"], ascending=False).reset_index(drop=True)

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-dir", required=True, type=Path)
    parser.add_argument("--output", type=Path, default=Path("faers_signals.csv"))
    parser.add_argument("--start-date")
    parser.add_argument("--end-date")
    parser.add_argument("--min-a", type=int, default=3)
    parser.add_argument("--min-ror05", type=float, default=1.0)
    parser.add_argument("--drug")
    parser.add_argument("--pt")
    args = parser.parse_args()
    result = get_all_ror05_signals(args.data_dir, start_date=args.start_date,
        end_date=args.end_date, min_a=args.min_a, min_ror05=args.min_ror05,
        drug=args.drug, pt=args.pt)
    result.to_csv(args.output, index=False)
    print(result.head(25).to_string(index=False))
    print(f"Saved {len(result):,} pairs to {args.output}")

if __name__ == "__main__":
    main()
