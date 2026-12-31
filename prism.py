"""Post-discovery cross-screen analysis. No response-based match selection."""

import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from statsmodels.stats.multitest import multipletests


def cross_screen(raw, scores, model, merged, adjusted, tables):
    path = raw / "external_validation" / "prism_secondary"
    curves = pd.read_csv(
        path / "secondary-screen-dose-response-curve-parameters.csv",
        usecols=[
            "depmap_id",
            "broad_id",
            "screen_id",
            "auc",
            "name",
            "passed_str_profiling",
        ],
    )
    treatments = pd.read_csv(
        path / "secondary-screen-replicate-collapsed-treatment-info.csv"
    )
    cells = pd.read_csv(path / "secondary-screen-cell-line-info.csv")
    targets = adjusted.loc[
        adjusted.PATHWAY_NAME.eq("EGFR signaling"), ["DRUG_ID", "DRUG_NAME"]
    ].copy()
    targets["key"] = (
        targets.DRUG_NAME.str.strip().str.casefold().replace({"sapitinib": "azd8931"})
    )
    curves["key"] = curves.name.str.strip().str.casefold()
    targets["available"] = targets.key.isin(curves.key)
    targets.to_csv(tables / "prism_mapping.csv", index=False)
    if (
        len(targets) != 7
        or targets.loc[~targets.available, "key"].tolist() != ["azd3759"]
        or "zorifertinib" in set(curves.key)
    ):
        raise ValueError("Recheck drug aliases and coverage")
    profiles = scores.merge(
        model[["ModelID", "PatientID"]], validate="1:1", how="left", on="ModelID"
    )
    discovery = profiles[profiles.ModelID.isin(merged.ModelID)]
    if profiles.PatientID.isna().any() or discovery.PatientID.nunique() != 717:
        raise ValueError("Check patient linkage")
    rows = []
    for screen in ["MTS010", "HTS002"]:
        for t in targets[targets.available].sort_values("DRUG_NAME").itertuples():
            c = curves[(curves.key == t.key) & (curves.screen_id == screen)]
            if (
                c.broad_id.nunique() != 1
                or not c.broad_id.isin(
                    treatments.loc[treatments.screen_id == screen, "broad_id"]
                ).all()
            ):
                raise ValueError("Unresolved treatment batch")
            ok = c.loc[
                c.passed_str_profiling.eq(True)
                & c.depmap_id.notna()
                & np.isfinite(c.auc)
            ]
            if not ok.depmap_id.isin(cells.depmap_id).all():
                raise ValueError("Missing cell annotation")
            y = ok.groupby("depmap_id", as_index=False).auc.median()
            full = profiles.merge(
                y, left_on="ModelID", right_on="depmap_id", validate="1:1"
            ).dropna(subset=["OncotreeLineage", "EMT_score"])
            # Keep one model per patient if there are multiple. Stable, outcome-blind order.
            full = full.sort_values("ModelID").drop_duplicates("PatientID")
            new = full.loc[~full.PatientID.isin(discovery.PatientID)]
            for group, sub in [("all", full), ("disjoint", new)]:
                d = sub[
                    sub.groupby("OncotreeLineage").ModelID.transform("size") >= 5
                ].copy()
                if d.OncotreeLineage.nunique() < 2 or len(d) < 50:
                    raise ValueError(
                        f"Insufficient coverage {screen} {group} {t.key} n={len(d)}"
                    )
                d["response"] = (d.auc - d.auc.mean()) / d.auc.std(ddof=0)
                fit = smf.ols("response ~ EMT_score + C(OncotreeLineage)", d).fit(
                    cov_type="HC3"
                )
                lo, hi = fit.conf_int().loc["EMT_score"]
                if (
                    fit.model.rank != fit.model.exog.shape[1]
                    or not np.isfinite([lo, hi, fit.pvalues.EMT_score]).all()
                ):
                    raise ValueError("Unstable fit")
                rows.append(
                    dict(
                        screen=screen,
                        subset=group,
                        drug=t.DRUG_NAME,
                        DRUG_ID=t.DRUG_ID,
                        broad_id=c.broad_id.iloc[0],
                        raw=len(c),
                        usable=len(ok),
                        before_lineage=len(sub),
                        n=len(d),
                        shared_patients=int(
                            d.PatientID.isin(discovery.PatientID).sum()
                        ),
                        lineages=d.OncotreeLineage.nunique(),
                        beta=fit.params.EMT_score,
                        low=lo,
                        high=hi,
                        p=fit.pvalues.EMT_score,
                    )
                )
    results = pd.DataFrame(rows)
    results["q"] = results.groupby(["screen", "subset"]).p.transform(
        lambda x: multipletests(x, method="fdr_bh")[1]
    )
    results["q_all24"] = multipletests(results.p, method="fdr_bh")[1]
    results.to_csv(tables / "prism.csv", index=False)
    return results
