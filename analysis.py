from pathlib import Path
import os, json, re, sys, warnings
from datetime import datetime, timezone
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.stats import mannwhitneyu, spearmanr
from statsmodels.stats.multitest import multipletests
import statsmodels.formula.api as smf
import statsmodels

try:
    from IPython.display import display
except ImportError:
    display = print

import hashlib, argparse, importlib.metadata as md
from scipy.stats import chi2_contingency
from pathlib import Path

plt.switch_backend("Agg")
cli = argparse.ArgumentParser()
cli.add_argument("--project", type=Path, default=Path.cwd())
cli.add_argument(
    "--scores",
    type=Path,
    help="For downstream audit only. Skips expression reconstruction.",
)
args = cli.parse_args()
BASE = args.project.resolve()
HERE = Path(__file__).resolve().parent
OUT = BASE / "release_runs" / datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")


def require(ok, message):
    if not ok:
        raise ValueError(message)


RAW = BASE / "data" / "raw"
EXPR_FILE = RAW / "OmicsExpressionTPMLogp1HumanProteinCodingGenes.csv"
MODEL_FILE = RAW / "Model.csv"
DRUG_FILE = RAW / "GDSC2_fitted_dose_response_27Oct23.xlsx"

TABLES = OUT / "tables"
FIGURES = OUT / "figures"
for path in (TABLES, FIGURES):
    path.mkdir(parents=True, exist_ok=False)
inputs = json.loads((HERE / "inputs.json").read_text())


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


checked = {}
for name, expected in inputs.items():
    if args.scores and name == EXPR_FILE.name:
        continue
    checked[name] = digest(RAW / name)
    require(checked[name] == expected, "Unexpected file or release " + name)
if args.scores:
    checked["archived_scores"] = digest(args.scores)
(OUT / "verified.json").write_text(json.dumps(checked, indent=2))
print("Run directory", OUT)

SEED = 2026
MIN_GROUP_N = 15
N_BOOT = 1000
REFERENCE_DRUG = "Osimertinib"

with open(OUT / "run_information.json", "w") as file:
    json.dump(
        {
            "run_utc": datetime.now(timezone.utc).isoformat(),
            "source_files": [str(f) for f in (EXPR_FILE, MODEL_FILE, DRUG_FILE)],
            "python": sys.version,
            "pandas": pd.__version__,
            "numpy": np.__version__,
            "statsmodels": statsmodels.__version__,
            "seed": SEED,
            "min_group_n": MIN_GROUP_N,
            "bootstrap_replicates": N_BOOT,
            "reference_drug": REFERENCE_DRUG,
            "mode": "scores" if args.scores else "raw",
            "packages": {
                p: md.version(p) for p in ["scipy", "openpyxl", "matplotlib", "patsy"]
            },
        },
        file,
        indent=2,
    )
print("Results folder:", OUT)

if args.scores:
    expr = pd.DataFrame({"ModelID": []})
else:
    expr = pd.read_csv(EXPR_FILE, low_memory=False)
    require(
        expr.shape == (1775, 19221) and expr.ModelID.nunique() == 1719,
        "Unexpected expression dimensions",
    )
    flags = (
        expr.IsDefaultEntryForModel.astype(str).str.lower().isin(["true", "yes", "1"])
    )
    expr[["ModelID"]].assign(selected_default=flags).to_csv(
        TABLES / "profile_selection.csv", index=False
    )
model = pd.read_csv(MODEL_FILE, low_memory=False)
drug = pd.read_excel(DRUG_FILE)
for table in (expr, model, drug):
    table.columns = table.columns.astype(str).str.strip()

required_expr = {"ModelID"}
required_model = {"ModelID", "SangerModelID", "OncotreeLineage"}
required_drug = {"SANGER_MODEL_ID", "DRUG_ID", "DRUG_NAME", "Z_SCORE"}
for name, df, fields in [
    ("expression", expr, required_expr),
    ("model metadata", model, required_model),
    ("GDSC2", drug, required_drug),
]:
    missing = fields - set(df.columns)
    if missing:
        raise ValueError(f"{name} is missing columns: {sorted(missing)}")
    print(f"{name}: {df.shape[0]:,} rows x {df.shape[1]:,} columns")

# Some DepMap releases include multiple expression profiles per ModelID.
# Use the explicitly flagged default profile when available; otherwise STOP
# rather than silently duplicating a model.
if expr["ModelID"].duplicated().any():
    if "IsDefaultEntryForModel" not in expr.columns:
        raise ValueError(
            "Duplicate expression ModelIDs without default-entry flag; inspect dataset release."
        )
    keep = (
        expr["IsDefaultEntryForModel"]
        .astype(str)
        .str.strip()
        .str.lower()
        .isin(["true", "yes", "1"])
    )
    expr = expr.loc[keep].copy()
    print("Selected default expression profiles:", len(expr))
if expr["ModelID"].duplicated().any():
    raise ValueError(
        "Expression still has duplicate ModelID; inspect before proceeding."
    )
if model["ModelID"].duplicated().any():
    raise ValueError(
        "Model.csv has duplicate ModelID; inspect metadata before proceeding."
    )


# Do not treat missing IDs as literal strings such as 'nan'.
def clean_id(series):
    s = series.astype("string").str.strip()
    return s.str.replace(r"\.0$", "", regex=True).replace("", pd.NA)


expr["ModelID"] = clean_id(expr["ModelID"])
model["ModelID"] = clean_id(model["ModelID"])
model["SangerModelID"] = clean_id(model["SangerModelID"])
drug["SANGER_MODEL_ID"] = clean_id(drug["SANGER_MODEL_ID"])
drug["DRUG_ID"] = clean_id(drug["DRUG_ID"])
model["OncotreeLineage"] = (
    model["OncotreeLineage"].astype("string").str.strip().replace("", pd.NA)
)

drug["Z_SCORE"] = pd.to_numeric(drug["Z_SCORE"], errors="coerce")
if "LN_IC50" in drug.columns:
    drug["LN_IC50"] = pd.to_numeric(drug["LN_IC50"], errors="coerce")
if "PATHWAY_NAME" not in drug.columns:
    warnings.warn(
        "No PATHWAY_NAME column: need a separately documented compound-annotation file."
    )
    drug["PATHWAY_NAME"] = pd.NA
if "PUTATIVE_TARGET" not in drug.columns:
    drug["PUTATIVE_TARGET"] = pd.NA

print(
    "Missing ID counts:",
    {
        "expression_ModelID": int(expr["ModelID"].isna().sum()),
        "model_ModelID": int(model["ModelID"].isna().sum()),
        "model_SangerModelID": int(model["SangerModelID"].isna().sum()),
        "GDSC_SANGER_MODEL_ID": int(drug["SANGER_MODEL_ID"].isna().sum()),
    },
)
epithelial_genes = ["CDH1", "EPCAM", "OCLN", "KRT8", "KRT18", "CLDN1"]
mesenchymal_genes = ["VIM", "FN1", "ZEB1", "ZEB2", "SNAI1", "SNAI2", "TWIST1", "CDH2"]

if args.scores:
    emt_scores = pd.read_csv(
        args.scores,
        usecols=[
            "ModelID",
            "EMT_score",
            "EMT_score_median",
            "epithelial_score",
            "mesenchymal_score",
            "EMT_group",
        ],
    )
    q25, q75 = emt_scores.EMT_score.quantile([0.25, 0.75])
else:

    def symbol_from_header(col):
        # e.g. 'VIM (7431)' -> 'VIM'; does not accidentally change other metadata.
        return re.sub(r"\s+\(\d+\)$", "", str(col))

    symbol_to_cols = {}
    for col in expr.columns:
        symbol_to_cols.setdefault(symbol_from_header(col), []).append(col)

    all_requested = epithelial_genes + mesenchymal_genes
    found, missing = {}, []
    for gene in all_requested:
        matches = symbol_to_cols.get(gene, [])
        if len(matches) == 1:
            found[gene] = matches[0]
        elif len(matches) == 0:
            missing.append(gene)
        else:
            raise ValueError(f"Ambiguous expression columns for {gene}: {matches}")
    print("Found epithelial markers:", [g for g in epithelial_genes if g in found])
    print("Found mesenchymal markers:", [g for g in mesenchymal_genes if g in found])
    print("Missing markers:", missing)
    if missing:
        raise ValueError(
            "Too many missing EMT markers; inspect gene header formatting."
        )

    present_epi = [g for g in epithelial_genes if g in found]
    present_mes = [g for g in mesenchymal_genes if g in found]
    selected = expr[["ModelID"] + [found[g] for g in found]].copy()
    selected = selected.rename(columns={found[g]: g for g in found})
    for gene in found:
        selected[gene] = pd.to_numeric(selected[gene], errors="coerce")

    before = len(selected)
    selected = selected.dropna(subset=["ModelID"] + list(found)).copy()
    print(
        f"Expression models excluded for missing ID/EMT genes: {before - len(selected)}"
    )

    means = selected[list(found)].mean()
    stds = selected[list(found)].std(ddof=1)
    if (stds <= 0).any():
        raise ValueError(f"Zero-variance EMT genes: {stds[stds <= 0].index.tolist()}")
    z = selected[list(found)].sub(means).div(stds)

    emt_scores = pd.DataFrame({"ModelID": selected["ModelID"].to_numpy()})
    emt_scores["epithelial_score"] = z[present_epi].mean(axis=1).to_numpy()
    emt_scores["mesenchymal_score"] = z[present_mes].mean(axis=1).to_numpy()
    # HIGH = mesenchymal-like; LOW = epithelial-like.
    emt_scores["EMT_score"] = (
        emt_scores["mesenchymal_score"] - emt_scores["epithelial_score"]
    )

    q25, q75 = emt_scores["EMT_score"].quantile([0.25, 0.75])
    emt_scores["EMT_group"] = "Middle"
    emt_scores.loc[emt_scores["EMT_score"] >= q75, "EMT_group"] = "EMT-high"
    emt_scores.loc[emt_scores["EMT_score"] <= q25, "EMT_group"] = "EMT-low"

    # Alternative EMT signature aggregation for robustness (MEDIAN vs MEAN).
    emt_scores["EMT_score_median"] = (
        z[present_mes].median(axis=1) - z[present_epi].median(axis=1)
    ).to_numpy()

    pd.DataFrame({"mean": means, "sd": stds}).to_csv(TABLES / "scaler.csv")
require(
    len(emt_scores) == 1719
    and emt_scores.ModelID.nunique() == 1719
    and not emt_scores.isna().any().any(),
    "Incomplete score cohort",
)
np.testing.assert_allclose(
    [q25, q75], [-1.199263841364726, 1.0529268348957568], rtol=0, atol=1e-10
)
np.testing.assert_allclose(
    emt_scores.EMT_score,
    emt_scores.mesenchymal_score - emt_scores.epithelial_score,
    atol=1e-12,
)
require(
    (
        emt_scores.EMT_group
        == np.select(
            [emt_scores.EMT_score <= q25, emt_scores.EMT_score >= q75],
            ["EMT-low", "EMT-high"],
            default="Middle",
        )
    ).all(),
    "Group error",
)
meta_fields = ["ModelID", "SangerModelID", "OncotreeLineage"]
for extra in ["OncotreePrimaryDisease", "CellLineName"]:
    if extra in model.columns:
        meta_fields.append(extra)

emt = emt_scores.merge(
    model[meta_fields], on="ModelID", how="left", validate="one_to_one"
)
print("All expression models scored:", len(emt_scores))
print("EMT group counts:")
print(emt["EMT_group"].value_counts())
print("EMT quartile cutoffs:", round(q25, 4), round(q75, 4))
print("Models missing Sanger ID:", emt["SangerModelID"].isna().sum())
emt.to_csv(TABLES / "01_emt_scores_annotated.csv", index=False)


if not args.scores:
    # Markers are components of the score; their correlations are a consistency
    # check, NOT independent validation of EMT biology.
    marker_correlations = pd.DataFrame(
        {
            "gene": list(found),
            "spearman_rho_vs_EMT": [
                spearmanr(emt_scores["EMT_score"], z[g]).statistic for g in found
            ],
        }
    )
    display(marker_correlations)
    marker_correlations.to_csv(TABLES / "01_marker_correlations.csv", index=False)

fig, ax = plt.subplots(figsize=(8, 5))
ax.hist(emt["EMT_score"], bins=40, edgecolor="black", linewidth=0.4)
ax.axvline(q25, linestyle="--", label=f"25th percentile: {q25:.2f}")
ax.axvline(q75, linestyle="--", label=f"75th percentile: {q75:.2f}")
ax.set(
    xlabel="EMT score (mesenchymal minus epithelial)",
    ylabel="Cell models",
    title="Figure 1. Distribution of EMT expression scores",
)
ax.legend()
fig.tight_layout()
fig.savefig(FIGURES / "Figure1_EMT_distribution.png", dpi=300)
plt.close()
# Keep IDs distinct; no numeric conversion of SIDM identifiers.
if emt["SangerModelID"].dropna().duplicated().any():
    repeats = emt.loc[
        emt["SangerModelID"].duplicated(keep=False), ["ModelID", "SangerModelID"]
    ].head(12)
    display(repeats)
    raise ValueError("Two DepMap models have the same Sanger ID; fix ID mapping first.")

# Drop response rows with absent IDs or values.
drug_valid = drug.dropna(subset=["SANGER_MODEL_ID", "DRUG_ID", "Z_SCORE"]).copy()
merged = drug_valid.merge(
    emt.dropna(subset=["SangerModelID"]),
    left_on="SANGER_MODEL_ID",
    right_on="SangerModelID",
    how="inner",
    validate="many_to_one",
)

# One record per cell line per compound is needed for independent observations.
dup_mask = merged.duplicated(["SANGER_MODEL_ID", "DRUG_ID"], keep=False)
if dup_mask.any():
    problem = merged.loc[
        dup_mask, ["SANGER_MODEL_ID", "DRUG_ID", "DRUG_NAME", "Z_SCORE"]
    ]
    problem.to_csv(TABLES / "04_DUPLICATES_REQUIRING_REVIEW.csv", index=False)
    display(problem.head(20))
    raise ValueError(
        "Duplicated cell line/drug responses; inspect file and review replicates BEFORE continuing."
    )

# Verify consistent pathway annotations per drug.
conflicting_paths = merged.groupby("DRUG_ID")["PATHWAY_NAME"].nunique(dropna=True)
if (conflicting_paths > 1).any():
    raise ValueError(
        "Conflicting pathway labels for a DRUG_ID; resolve before class comparison."
    )

matched_ids = merged["SANGER_MODEL_ID"].nunique()
matched_drugs = merged["DRUG_ID"].nunique()
print("Matched distinct cell lines:", matched_ids)
print("Matched compounds:", matched_drugs)
print("Usable drug-response observations:", len(merged))
print("Matched EMT group counts (unique models):")
print(
    merged[["SANGER_MODEL_ID", "EMT_group"]]
    .drop_duplicates()["EMT_group"]
    .value_counts()
)
print("Missing lineage among observations:", merged["OncotreeLineage"].isna().sum())

# Sanity-check Z_SCORE direction against log(IC50) within compounds.
if "LN_IC50" in merged.columns:
    checks = []
    for did, d in merged.groupby("DRUG_ID"):
        usable = d[["LN_IC50", "Z_SCORE"]].dropna()
        if len(usable) >= 20 and usable["LN_IC50"].nunique() > 2:
            checks.append(usable["LN_IC50"].corr(usable["Z_SCORE"]))
    if checks:
        print(
            "Median within-drug Pearson correlation: LN_IC50 vs Z_SCORE =",
            round(float(np.median(checks)), 5),
        )
        if min(checks) < 0.95:
            raise ValueError(
                "Z_SCORE direction check failed; inspect the release documentation."
            )

merged.to_csv(TABLES / "04_merged_model_drug_responses.csv", index=False)
pd.DataFrame(
    [
        {
            "n_scored_models": len(emt),
            "n_matched_models": matched_ids,
            "n_matched_drugs": matched_drugs,
            "n_response_rows": len(merged),
            "n_lineages": merged["OncotreeLineage"].nunique(),
        }
    ]
).to_csv(TABLES / "04_merge_audit.csv", index=False)
# Primary endpoint: within-drug standardized LN_IC50 (Z_SCORE), HIGHER =
# higher relative resistance to that compound. Each Mann-Whitney comparison
# tests the distribution of responses; bootstrap CIs are for MEAN differences.
rng = np.random.default_rng(SEED)
rows = []
for did, d in merged.groupby("DRUG_ID", sort=True):
    high = d.loc[d["EMT_group"].eq("EMT-high"), "Z_SCORE"].dropna().to_numpy(float)
    low = d.loc[d["EMT_group"].eq("EMT-low"), "Z_SCORE"].dropna().to_numpy(float)
    if len(high) < MIN_GROUP_N or len(low) < MIN_GROUP_N:
        continue
    u, p = mannwhitneyu(high, low, alternative="two-sided", method="asymptotic")
    mean_diff = high.mean() - low.mean()
    # Rank-biserial correlation for high versus low: + = higher in EMT-high.
    rank_biserial = (2 * u / (len(high) * len(low))) - 1
    boots = np.empty(N_BOOT)
    for b in range(N_BOOT):
        h = rng.choice(high, size=len(high), replace=True)
        l = rng.choice(low, size=len(low), replace=True)
        boots[b] = h.mean() - l.mean()
    rows.append(
        {
            "DRUG_ID": did,
            "DRUG_NAME": d["DRUG_NAME"].iloc[0],
            "PATHWAY_NAME": d["PATHWAY_NAME"].iloc[0],
            "PUTATIVE_TARGET": d["PUTATIVE_TARGET"].iloc[0],
            "n_EMT_high": len(high),
            "n_EMT_low": len(low),
            "mean_z_high": high.mean(),
            "mean_z_low": low.mean(),
            "mean_difference_high_minus_low": mean_diff,
            "mean_diff_CI_low": np.percentile(boots, 2.5),
            "mean_diff_CI_high": np.percentile(boots, 97.5),
            "rank_biserial": rank_biserial,
            "p_two_sided": p,
        }
    )

unadjusted = pd.DataFrame(rows)
if unadjusted.empty:
    raise ValueError(
        "No compound met the minimum high/low group sizes. Examine merge coverage."
    )
unadjusted["FDR_two_sided"] = multipletests(unadjusted["p_two_sided"], method="fdr_bh")[
    1
]
unadjusted["association"] = np.select(
    [
        (unadjusted["FDR_two_sided"] < 0.05)
        & (unadjusted["mean_difference_high_minus_low"] > 0),
        (unadjusted["FDR_two_sided"] < 0.05)
        & (unadjusted["mean_difference_high_minus_low"] < 0),
    ],
    ["Higher response Z in EMT-high", "Lower response Z in EMT-high"],
    default="Not FDR-significant",
)
unadjusted = unadjusted.sort_values("FDR_two_sided")
unadjusted.to_csv(TABLES / "05_unadjusted_per_drug.csv", index=False)
print(f"Compounds tested: {len(unadjusted)}")
print(unadjusted["association"].value_counts())
display(unadjusted.head(12))
# Use all EMT scores (not just extreme quartiles). The primary regression is:
# Z_SCORE ~ EMT_score + lineage fixed effects, fitted separately for each drug.
# Small lineages (<5 models for that drug) are OMITTED, not combined into an
# artificial biological category.
adjusted_rows, skipped_rows = [], []
for did, d0 in merged.groupby("DRUG_ID", sort=True):
    d = d0.dropna(subset=["EMT_score", "Z_SCORE", "OncotreeLineage"]).copy()
    counts = d["OncotreeLineage"].value_counts()
    d = d[d["OncotreeLineage"].isin(counts[counts >= 5].index)].copy()
    if len(d) < 50 or d["OncotreeLineage"].nunique() < 2:
        skipped_rows.append(
            {"DRUG_ID": did, "reason": "Insufficient lineage coverage", "n": len(d)}
        )
        continue
    if d["EMT_score"].std() < 1e-8:
        skipped_rows.append({"DRUG_ID": did, "reason": "No EMT variation", "n": len(d)})
        continue
    try:
        fit = smf.ols("Z_SCORE ~ EMT_score + C(OncotreeLineage)", data=d).fit(
            cov_type="HC3"
        )
        require(fit.model.rank == fit.model.exog.shape[1], "Rank deficient")
        beta = float(fit.params["EMT_score"])
        p = float(fit.pvalues["EMT_score"])
        ci = fit.conf_int().loc["EMT_score"]
        if not np.isfinite([beta, p, ci.iloc[0], ci.iloc[1]]).all():
            skipped_rows.append(
                {"DRUG_ID": did, "reason": "Nonfinite regression result", "n": len(d)}
            )
            continue
        rho, rho_p = spearmanr(d["EMT_score"], d["Z_SCORE"])
        adjusted_rows.append(
            {
                "DRUG_ID": did,
                "DRUG_NAME": d["DRUG_NAME"].iloc[0],
                "PATHWAY_NAME": d["PATHWAY_NAME"].iloc[0],
                "PUTATIVE_TARGET": d["PUTATIVE_TARGET"].iloc[0],
                "n_used": len(d),
                "n_lineages": d["OncotreeLineage"].nunique(),
                "EMT_beta": beta,
                "EMT_beta_SE": float(fit.bse["EMT_score"]),
                "CI_low": float(ci.iloc[0]),
                "CI_high": float(ci.iloc[1]),
                "p_value": p,
                "unadjusted_spearman_rho": rho,
                "unadjusted_spearman_p": rho_p,
                "R_squared": fit.rsquared,
            }
        )
    except (ValueError, np.linalg.LinAlgError) as exc:
        skipped_rows.append({"DRUG_ID": did, "reason": str(exc), "n": len(d)})

adjusted = pd.DataFrame(adjusted_rows)
if adjusted.empty:
    raise ValueError("No compound yielded an eligible lineage-adjusted model.")
adjusted["FDR"] = multipletests(adjusted["p_value"], method="fdr_bh")[1]
adjusted["direction"] = np.select(
    [
        (adjusted["FDR"] < 0.05) & (adjusted["EMT_beta"] > 0),
        (adjusted["FDR"] < 0.05) & (adjusted["EMT_beta"] < 0),
    ],
    [
        "Higher relative resistance with higher EMT",
        "Lower relative resistance with higher EMT",
    ],
    default="Not FDR-significant",
)
adjusted = adjusted.sort_values("FDR")
adjusted.to_csv(TABLES / "06_lineage_adjusted_per_drug.csv", index=False)
pd.DataFrame(skipped_rows, columns=["DRUG_ID", "reason", "n"]).to_csv(
    TABLES / "06_skipped_drugs.csv", index=False
)
print(f"Adjusted per-compound models: {len(adjusted)}")
print(adjusted["direction"].value_counts())
display(adjusted.head(12))
# GDSC's PATHWAY_NAME is the source-provided annotation; a mechanism
# classification, not necessarily a clinically approved treatment class.
class_data = adjusted.copy()
class_data["PATHWAY_NAME"] = class_data["PATHWAY_NAME"].fillna("Unannotated")
class_summary = (
    class_data.groupby("PATHWAY_NAME")
    .agg(
        n_compounds=("DRUG_ID", "nunique"),
        median_EMT_beta=("EMT_beta", "median"),
        positive_compounds=("EMT_beta", lambda x: int((x > 0).sum())),
        negative_compounds=("EMT_beta", lambda x: int((x < 0).sum())),
        FDR_significant_positive=(
            "direction",
            lambda x: int((x == "Higher relative resistance with higher EMT").sum()),
        ),
        FDR_significant_negative=(
            "direction",
            lambda x: int((x == "Lower relative resistance with higher EMT").sum()),
        ),
    )
    .reset_index()
)
class_summary = class_summary.sort_values(
    ["n_compounds", "median_EMT_beta"], ascending=[False, False]
)
class_summary.to_csv(TABLES / "07_pathway_descriptive_summary.csv", index=False)
display(class_summary.head(20))
# Define reference-resistant as positive reference-drug Z_SCORE, a *relative*
# resistance definition, NOT clinical resistance. Compare selected EMT-high
# models with other EMT-high models measured for the SAME reference drug.
reference_choices = merged.loc[
    merged["DRUG_NAME"].astype(str).str.casefold().eq(REFERENCE_DRUG.casefold()),
    ["DRUG_ID", "DRUG_NAME"],
].drop_duplicates()
if len(reference_choices) != 1:
    print("Matching reference drug IDs:")
    display(reference_choices)
    raise ValueError(
        "Reference drug must resolve to exactly one DRUG_ID. Change REFERENCE_DRUG."
    )
ref_id = reference_choices.iloc[0]["DRUG_ID"]
reference = (
    merged.loc[
        (merged["DRUG_ID"] == ref_id) & (merged["EMT_group"] == "EMT-high"),
        ["SANGER_MODEL_ID", "Z_SCORE"],
    ]
    .rename(columns={"Z_SCORE": "reference_Z_SCORE"})
    .copy()
)
reference["ref_resistant"] = (reference["reference_Z_SCORE"] > 0).astype(int)
print("Reference:", REFERENCE_DRUG, "/", ref_id)
print("EMT-high reference-tested models:", len(reference))
print("Relative reference-resistant (Z > 0):", int(reference["ref_resistant"].sum()))
print(
    "Relative reference-sensitive (Z <= 0):",
    int((reference["ref_resistant"] == 0).sum()),
)
if reference["ref_resistant"].nunique() < 2:
    raise ValueError(
        "Reference split has only one group; choose a different reference compound."
    )

candidates = merged.loc[
    (merged["DRUG_ID"] != ref_id) & (merged["EMT_group"] == "EMT-high")
].merge(reference, on="SANGER_MODEL_ID", how="inner", validate="many_to_one")

candidate_rows = []
for did, d0 in candidates.groupby("DRUG_ID", sort=True):
    d = d0.dropna(subset=["Z_SCORE", "OncotreeLineage"]).copy()
    cross = pd.crosstab(d["OncotreeLineage"], d["ref_resistant"]).reindex(
        columns=[0, 1], fill_value=0
    )
    # Retain lineages with at least 3 reference-resistant and 3 other models.
    valid_lineages = cross.index[(cross[0] >= 3) & (cross[1] >= 3)]
    d = d[d["OncotreeLineage"].isin(valid_lineages)].copy()
    n_res = int((d["ref_resistant"] == 1).sum())
    n_other = int((d["ref_resistant"] == 0).sum())
    if n_res < 8 or n_other < 8 or len(d) < 20:
        continue
    try:
        fit = smf.ols("Z_SCORE ~ ref_resistant + C(OncotreeLineage)", data=d).fit(
            cov_type="HC3"
        )
        ci = fit.conf_int().loc["ref_resistant"]
        beta, p = float(fit.params["ref_resistant"]), float(
            fit.pvalues["ref_resistant"]
        )
        if not np.isfinite([beta, p, ci.iloc[0], ci.iloc[1]]).all():
            raise ValueError("Nonfinite alternative model")
        candidate_rows.append(
            {
                "DRUG_ID": did,
                "DRUG_NAME": d["DRUG_NAME"].iloc[0],
                "PATHWAY_NAME": d["PATHWAY_NAME"].iloc[0],
                "n_reference_resistant": n_res,
                "n_reference_other": n_other,
                "n_lineages_with_both_groups": len(valid_lineages),
                "mean_candidate_Z_ref_resistant": d.loc[
                    d["ref_resistant"] == 1, "Z_SCORE"
                ].mean(),
                "mean_candidate_Z_ref_other": d.loc[
                    d["ref_resistant"] == 0, "Z_SCORE"
                ].mean(),
                "adjusted_difference_resistant_minus_other": beta,
                "CI_low": float(ci.iloc[0]),
                "CI_high": float(ci.iloc[1]),
                "p_value": p,
            }
        )
    except (ValueError, np.linalg.LinAlgError):
        raise

alternative = pd.DataFrame(candidate_rows)
if not alternative.empty:
    alternative["FDR"] = multipletests(alternative["p_value"], method="fdr_bh")[1]
    alternative["candidate_signal"] = (
        (alternative["FDR"] < 0.05)
        & (alternative["adjusted_difference_resistant_minus_other"] < 0)
        & (alternative["mean_candidate_Z_ref_resistant"] < 0)
    )
    alternative = alternative.sort_values("adjusted_difference_resistant_minus_other")
    print("Alternative compounds evaluated:", len(alternative))
    print(
        "Candidate lower-response associations (exploratory):",
        int(alternative["candidate_signal"].sum()),
    )
    display(alternative.head(15))
    alternative.to_csv(
        TABLES / "08_alternative_sensitivity_exploratory.csv", index=False
    )
else:
    print("No candidate drugs met overlapping within-lineage sample thresholds.")
    print(
        "This is a valid negative feasibility result; do not relax rules only to manufacture findings."
    )
    pd.DataFrame(columns=["DRUG_ID", "DRUG_NAME", "p_value"]).to_csv(
        TABLES / "08_alternative_sensitivity_exploratory.csv", index=False
    )

median_rows = []
for did in adjusted["DRUG_ID"]:
    d0 = merged[merged["DRUG_ID"] == did]
    d = d0.dropna(subset=["EMT_score_median", "OncotreeLineage", "Z_SCORE"]).copy()
    counts = d["OncotreeLineage"].value_counts()
    d = d[d["OncotreeLineage"].isin(counts[counts >= 5].index)].copy()
    if len(d) < 50 or d["OncotreeLineage"].nunique() < 2:
        continue
    fit = smf.ols("Z_SCORE ~ EMT_score_median + C(OncotreeLineage)", data=d).fit(
        cov_type="HC3"
    )
    coef, p = fit.params.get("EMT_score_median", np.nan), fit.pvalues.get(
        "EMT_score_median", np.nan
    )
    if np.isfinite(coef) and np.isfinite(p):
        median_rows.append(
            {"DRUG_ID": did, "median_score_beta": coef, "median_score_p": p}
        )
robust = (
    adjusted.merge(pd.DataFrame(median_rows), on="DRUG_ID", how="left")
    if median_rows
    else adjusted.copy()
)
if median_rows:
    robust["median_score_FDR"] = multipletests(
        robust["median_score_p"].fillna(1), method="fdr_bh"
    )[1]
    both = robust.dropna(subset=["median_score_beta"])
    print(
        "Mean vs median EMT effect sign concordance:",
        round(
            float(
                (np.sign(both["EMT_beta"]) == np.sign(both["median_score_beta"])).mean()
            ),
            3,
        ),
    )
    print(
        "Effect coefficient correlation:",
        round(float(both["EMT_beta"].corr(both["median_score_beta"])), 3),
    )
    fig, ax = plt.subplots(figsize=(7, 6))
    ax.scatter(both["EMT_beta"], both["median_score_beta"], alpha=0.6)
    ax.axhline(0, linestyle="--", linewidth=1)
    ax.axvline(0, linestyle="--", linewidth=1)
    ax.set(
        xlabel="Mean-based EMT score: adjusted coefficient",
        ylabel="Median-based EMT score: adjusted coefficient",
        title="Figure 4. Sensitivity to EMT scoring method",
    )
    fig.tight_layout()
    fig.savefig(FIGURES / "Figure4_robustness_EMT_scoring.png", dpi=300)
    plt.close()
robust.to_csv(TABLES / "09_EMT_score_robustness.csv", index=False)

from prism import cross_screen
from display_results import plots

prism = cross_screen(RAW, emt, model, merged, adjusted, TABLES)
ct = pd.crosstab(emt.EMT_group, emt.ModelID.isin(merged.ModelID))
ct.to_csv(TABLES / "coverage.csv")
chi, pval, *_ = chi2_contingency(ct)
require(
    merged.groupby("DRUG_ID").DRUG_NAME.nunique().eq(1).all(),
    "Ambiguous compound identity",
)
require(
    len(robust) == 295 and robust.median_score_beta.notna().all(),
    "Incomplete median fits",
)
require(
    not skipped_rows and len(unadjusted) == 295 and len(alternative) == 278,
    "Review analysis families",
)
require(
    len(merged) == 181742
    and merged.ModelID.nunique() == 717
    and merged.DRUG_NAME.nunique() == 286,
    "Cohort changed",
)
require(
    np.isfinite(merged.Z_SCORE).all() and len(checks) == 295,
    "Response check incomplete",
)
require(
    not prism.loc[prism.subset == "disjoint", "shared_patients"].any(),
    "Patient overlap",
)
for frame, pcol, qcol in [
    (adjusted, "p_value", "FDR"),
    (alternative, "p_value", "FDR"),
    (unadjusted, "p_two_sided", "FDR_two_sided"),
    (robust, "median_score_p", "median_score_FDR"),
]:
    require(
        frame.DRUG_ID.is_unique and frame[pcol].between(0, 1).all(),
        "Invalid p or duplicate",
    )
    from scipy.stats import false_discovery_control

    np.testing.assert_allclose(
        false_discovery_control(frame[pcol]), frame[qcol], rtol=1e-9, atol=1e-12
    )
plots(adjusted, robust, prism, FIGURES)
summary = dict(
    mode="scores" if args.scores else "raw",
    matched=int(matched_ids),
    rows=len(merged),
    coverage_chi2=chi,
    coverage_p=pval,
    significant=int((adjusted.FDR < 0.05).sum()),
    positive=int(((adjusted.EMT_beta > 0) & (adjusted.FDR < 0.05)).sum()),
    unadjusted=int((unadjusted.FDR_two_sided < 0.05).sum()),
    alternative_min_q=float(alternative.FDR.min()),
    agreement=int(
        (np.sign(robust.EMT_beta) == np.sign(robust.median_score_beta)).sum()
    ),
    correlation=robust.EMT_beta.corr(robust.median_score_beta),
    prism_counts={
        s + "_" + g: int((d.q < 0.05).sum())
        for (s, g), d in prism.groupby(["screen", "subset"])
    },
)
(OUT / "summary.json").write_text(json.dumps(summary, indent=2))
print(OUT, summary)
