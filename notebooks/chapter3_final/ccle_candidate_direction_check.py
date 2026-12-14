"""
CCLE check: do DepMap's own AsPC-1 and SUIT-2 profiles reproduce the Chapter 3
candidate directions?  Independent stocks, independent lab, bulk RNA-seq.

PRECOMMITTED (written before running):
  - Effectors (Tier 1-2): "reproduces" = AsPC-1 higher than SUIT-2 by >= 1 log2(TPM+1)
    (i.e. >= ~2-fold).  "same sign only" = higher but by < 1.  "opposite" = SUIT-2 higher.
  - KLF12 (regulator): expected SUIT-2 higher; same thresholds, mirrored.
  - LINC02864 is non-coding and absent from the protein-coding file -> reported as
    "not quantified", never as a failure.
  - Whatever comes out is reported as is; no threshold changes after looking.

Run on the HPC:  python ccle_candidate_direction_check.py
"""
from pathlib import Path
import pandas as pd

D = Path("/scratche/slow/fmlab/blake01/gdsc_external_support/gdsc_validation_data")
EXPR = D / "OmicsExpressionTPMLogp1HumanProteinCodingGenes.csv"
MODEL = D / "Model.csv"
ASPC1, SUIT2 = "ACH-000222", "ACH-000652"
EFFECTORS = ["PDZK1IP1", "PTGIS", "PRSS21", "KLK11", "KLK10",
             "LUM", "NR0B2", "CDKN2B", "LINC02864"]
REGULATOR = ["KLF12"]
GENES = EFFECTORS + REGULATOR
MIN_DIFF = 1.0

# read only the needed columns (columns look like 'PTGIS (5740)')
header = pd.read_csv(EXPR, nrows=0).columns.tolist()
sym = {c: c.split(" (")[0] for c in header}
meta = [c for c in header if c in ("ModelID", "IsDefaultEntryForModel")]
keep = [c for c in header if sym[c] in GENES]
ex = pd.read_csv(EXPR, usecols=list(dict.fromkeys((meta or [header[0]]) + keep)))
if "IsDefaultEntryForModel" in ex.columns:
    ex = ex[ex["IsDefaultEntryForModel"].astype(str).str.lower().isin(["yes", "true", "1"])]
ex = ex.set_index("ModelID" if "ModelID" in ex.columns else ex.columns[0])[keep]
ex.columns = [sym[c] for c in ex.columns]
assert {ASPC1, SUIT2} <= set(ex.index), "AsPC-1 or SUIT-2 missing from the expression file"

model = pd.read_csv(MODEL)
panc = set(model.loc[model["OncotreeLineage"].astype(str).str.lower() == "pancreas", "ModelID"]) & set(ex.index)

rows = []
for g in GENES:
    if g not in ex.columns:
        rows.append({"gene": g, "role": "regulator" if g in REGULATOR else "effector",
                     "verdict": "not quantified"})
        continue
    a, s = ex.at[ASPC1, g], ex.at[SUIT2, g]
    d = a - s if g in EFFECTORS else s - a          # + = expected direction
    pv = ex.loc[list(panc), g]
    rows.append({
        "gene": g, "role": "regulator" if g in REGULATOR else "effector",
        "AsPC1_log2TPM1": round(a, 2), "SUIT2_log2TPM1": round(s, 2),
        "diff_in_expected_direction": round(d, 2),
        "AsPC1_panc_percentile": round(100 * (pv < a).mean()),
        "SUIT2_panc_percentile": round(100 * (pv < s).mean()),
        "verdict": "reproduces" if d >= MIN_DIFF else ("same sign only" if d > 0 else "opposite"),
    })
out = pd.DataFrame(rows)
print(f"pancreatic lines in panel: {len(panc)}\n")
print(out.to_string(index=False))
q = out[out.role == "effector"]["verdict"]
print(f"\neffectors reproduced: {(q == 'reproduces').sum()}/{(q != 'not quantified').sum()} quantified")
out.to_csv(D.parent / "ccle_candidate_direction_check.csv", index=False)
