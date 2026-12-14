"""Construct NHANES cohorts and calculate fibrosis scores."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
RAW_PRE = ROOT / "data" / "raw_2017_2020"
RAW_POST = ROOT / "data" / "raw"
PROCESSED = ROOT / "data" / "processed"
OUT = ROOT / "outputs" / "masld_kidney"


def read_xpt(folder: Path, name: str, columns: list[str]) -> pd.DataFrame:
    path = folder / f"{name}.xpt"
    if not path.exists():
        raise FileNotFoundError(path)
    data = pd.read_sas(path, format="xport")
    missing = sorted(set(columns) - set(data.columns))
    if missing:
        raise KeyError(f"{name}: missing columns {missing}")
    return data[columns]


def merge_module(base: pd.DataFrame, folder: Path, name: str, columns: list[str]) -> pd.DataFrame:
    other = read_xpt(folder, name, ["SEQN", *columns])
    if other.SEQN.duplicated().any():
        raise ValueError(f"{name} is not participant-level")
    return base.merge(other, on="SEQN", how="left", validate="one_to_one")


def derive_common(d: pd.DataFrame, period: str, weight_name: str) -> pd.DataFrame:
    out = d.copy()
    out["period"] = period
    out["analysis_weight"] = out[weight_name]
    out["adult20"] = (out.RIDAGEYR >= 20).astype(int)

    # Strict, reproducible VCTE quality criterion used in both periods.
    out["vcte_reliable"] = (
        (out.LUAXSTAT == 1)
        & (out.LUANMVGP >= 10)
        & (out.LUXSIQRM < 30)
        & out.LUXSMED.notna()
        & out.LUXCAPM.notna()
    ).astype(int)

    # Cardiometabolic criteria from the 2023 MASLD nomenclature.
    female = out.RIAGENDR == 2
    asian = out.RIDRETH3 == 6
    overweight = np.where(asian, out.BMXBMI >= 23, out.BMXBMI >= 25)
    waist_high = np.where(female, out.BMXWAIST >= 80,
                          np.where(asian, out.BMXWAIST >= 90, out.BMXWAIST >= 94))
    out["cmrf_adiposity"] = (overweight | waist_high).astype(int)
    out["diabetes"] = ((out.DIQ010 == 1) | (out.LBXGH >= 6.5)).astype(int)
    out["cmrf_dysglycemia"] = ((out.DIQ010.isin([1, 3])) | (out.LBXGH >= 5.7)).astype(int)
    out["mean_sbp"] = out[["BPXOSY1", "BPXOSY2", "BPXOSY3"]].mean(axis=1, skipna=True)
    out["mean_dbp"] = out[["BPXODI1", "BPXODI2", "BPXODI3"]].mean(axis=1, skipna=True)
    out["cmrf_bp"] = ((out.mean_sbp >= 130) | (out.mean_dbp >= 85) | (out.BPQ020 == 1)).astype(int)
    out["cmrf_tg"] = (out.LBXSTR >= 150).astype(int)
    out["cmrf_hdl"] = np.where(female, out.LBDHDD <= 50, out.LBDHDD <= 40).astype(int)
    out["cmrf_any"] = out[[
        "cmrf_adiposity", "cmrf_dysglycemia", "cmrf_bp", "cmrf_tg", "cmrf_hdl"
    ]].max(axis=1)

    # Average alcohol consumption from drinking frequency and drinks/day.
    days_per_year = {0: 0, 1: 365, 2: 300, 3: 182, 4: 104, 5: 52,
                     6: 30, 7: 12, 8: 9, 9: 4.5, 10: 1.5}
    out["drink_days_year"] = out.ALQ121.map(days_per_year)
    out["alcohol_g_day"] = out.drink_days_year * out.ALQ130.where(out.ALQ130.between(0, 30)) * 14 / 365
    abstainer = (out.ALQ111 == 2) | (out.ALQ121 == 0)
    out.loc[abstainer, "alcohol_g_day"] = 0
    out["alcohol_classifiable"] = out.alcohol_g_day.notna().astype(int)
    out["masld_alcohol"] = np.where(
        out.alcohol_g_day.notna(),
        np.where(female, out.alcohol_g_day < 20, out.alcohol_g_day < 30).astype(int),
        np.nan,
    )

    # Exclude active HBV/HCV while retaining antibody-negative persons who were
    # not eligible for reflex HCV RNA testing.
    out["active_hbv"] = np.where(out.LBDHBG.isin([1, 2]), (out.LBDHBG == 1).astype(int), np.nan)
    hcv_known_negative = (out.LBDHCI == 2) | out.LBXHCR.isin([2, 3])
    out["active_hcv"] = np.where(out.LBXHCR == 1, 1,
                                  np.where(hcv_known_negative, 0, np.nan))
    out["no_active_viral"] = np.where(
        out.active_hbv.notna() & out.active_hcv.notna(),
        ((out.active_hbv == 0) & (out.active_hcv == 0)).astype(int), np.nan,
    )

    for cap in (248, 274, 285):
        out[f"steatosis_{cap}"] = np.where(out.LUXCAPM.notna(), (out.LUXCAPM >= cap).astype(int), np.nan)
        out[f"masld_{cap}"] = (
            (out[f"steatosis_{cap}"] == 1)
            & (out.cmrf_any == 1)
            & (out.masld_alcohol == 1)
            & (out.no_active_viral == 1)
        ).astype(int)
    out["masld"] = out.masld_248

    # 2021 race-free CKD-EPI creatinine equation.
    sex_female = (out.RIAGENDR == 2).astype(int)
    kappa = np.where(sex_female == 1, 0.7, 0.9)
    alpha = np.where(sex_female == 1, -0.241, -0.302)
    ratio = out.LBXSCR / kappa
    out["egfr_2021"] = (
        142 * np.minimum(ratio, 1) ** alpha * np.maximum(ratio, 1) ** -1.2
        * 0.9938 ** out.RIDAGEYR * np.where(sex_female == 1, 1.012, 1)
    )
    egfr_abnormal = out.egfr_2021 < 60
    acr_abnormal = out.URDACT >= 30
    either_abnormal = egfr_abnormal | acr_abnormal
    both_measured = out.egfr_2021.notna() & out.URDACT.notna()
    out["kidney_abnormal"] = np.where(
        either_abnormal, 1, np.where(both_measured, 0, np.nan)
    )
    # Relaxed definition is retained as a sensitivity analysis only.
    any_measured = out.egfr_2021.notna() | out.URDACT.notna()
    out["kidney_abnormal_relaxed"] = np.where(any_measured, either_abnormal.astype(int), np.nan)
    # The 2021-2023 urine albumin method read approximately 6.2% higher than
    # the earlier method. A threshold of 31.86 mg/g is therefore used as a
    # conservative cross-period bridging sensitivity analysis.
    bridge_acr_threshold = 31.86 if period == "August 2021-August 2023" else 30.0
    bridge_abnormal = egfr_abnormal | (out.URDACT >= bridge_acr_threshold)
    out["kidney_abnormal_uacr_bridge"] = np.where(
        bridge_abnormal, 1, np.where(both_measured, 0, np.nan)
    )
    out["kidney_egfr_only"] = (egfr_abnormal & out.URDACT.notna() & ~acr_abnormal).astype(int)
    out["kidney_acr_only"] = (acr_abnormal & out.egfr_2021.notna() & ~egfr_abnormal).astype(int)
    out["kidney_both"] = (egfr_abnormal & acr_abnormal).astype(int)
    out["kidney_other_marker_missing"] = (
        (egfr_abnormal & out.URDACT.isna()) | (acr_abnormal & out.egfr_2021.isna())
    ).astype(int)

    # VCTE screening-reference outcomes.
    out["lsm_ge8"] = np.where(out.LUXSMED.notna(), (out.LUXSMED >= 8).astype(int), np.nan)
    out["lsm_ge12"] = np.where(out.LUXSMED.notna(), (out.LUXSMED >= 12).astype(int), np.nan)

    # Fixed, published first-line tests. No coefficients or thresholds are
    # estimated from NHANES.
    valid_fib4 = (out.LBXSATSI > 0) & (out.LBXSASSI > 0) & (out.LBXPLTSI > 0)
    out["fib4"] = np.where(
        valid_fib4,
        out.RIDAGEYR * out.LBXSASSI / (out.LBXPLTSI * np.sqrt(out.LBXSATSI)),
        np.nan,
    )
    out["fib4_fixed_positive"] = np.where(out.fib4.notna(), (out.fib4 >= 1.3).astype(int), np.nan)
    out["fib4_age_positive"] = np.where(
        out.fib4.notna(),
        np.where(out.RIDAGEYR >= 65, out.fib4 >= 2.0, out.fib4 >= 1.3).astype(int),
        np.nan,
    )
    out["fib4_high"] = np.where(out.fib4.notna(), (out.fib4 > 2.67).astype(int), np.nan)

    globulin = out.LBXSTP - out.LBXSAL
    valid_safe = (
        out.BMXBMI.notna() & out.diabetes.notna() & (out.LBXSASSI > 0)
        & (out.LBXSATSI > 0) & (globulin > 0) & (out.LBXPLTSI > 0)
    )
    bmi_capped = np.minimum(out.BMXBMI, 40)
    out["safe"] = np.where(
        valid_safe,
        2.97 * out.RIDAGEYR + 5.99 * bmi_capped + 62.85 * out.diabetes
        + 154.85 * np.log(out.LBXSASSI) - 58.23 * np.log(out.LBXSATSI)
        + 195.48 * np.log(globulin) - 141.61 * np.log(out.LBXPLTSI) - 75,
        np.nan,
    )
    out["safe_positive"] = np.where(out.safe.notna(), (out.safe >= 0).astype(int), np.nan)
    out["safe_high"] = np.where(out.safe.notna(), (out.safe >= 100).astype(int), np.nan)

    valid_nfs = (
        out.BMXBMI.notna() & out.LBXSAL.notna() & (out.LBXSATSI > 0)
        & (out.LBXSASSI > 0) & (out.LBXPLTSI > 0)
    )
    out["nfs"] = np.where(
        valid_nfs,
        -1.675 + 0.037 * out.RIDAGEYR + 0.094 * out.BMXBMI
        + 1.13 * out.cmrf_dysglycemia + 0.99 * out.LBXSASSI / out.LBXSATSI
        - 0.013 * out.LBXPLTSI - 0.66 * out.LBXSAL,
        np.nan,
    )
    out["nfs_fixed_positive"] = np.where(out.nfs.notna(), (out.nfs >= -1.455).astype(int), np.nan)
    out["nfs_age_positive"] = np.where(
        out.nfs.notna(),
        np.where(out.RIDAGEYR >= 65, out.nfs >= 0.12, out.nfs >= -1.455).astype(int),
        np.nan,
    )

    out["apri"] = np.where(
        (out.LBXSASSI > 0) & (out.LBXPLTSI > 0),
        100 * (out.LBXSASSI / 40) / out.LBXPLTSI,
        np.nan,
    )
    out["apri_positive"] = np.where(out.apri.notna(), (out.apri >= 0.5).astype(int), np.nan)

    out["age65"] = (out.RIDAGEYR >= 65).astype(int)
    out["sex"] = out.RIAGENDR.map({1: "Male", 2: "Female"})
    out["female"] = (out.RIAGENDR == 2).astype(int)
    out["race_hispanic"] = out.RIDRETH3.isin([1, 2]).astype(int)
    out["race_nh_white"] = (out.RIDRETH3 == 3).astype(int)
    out["race_nh_black"] = (out.RIDRETH3 == 4).astype(int)
    out["race_nh_asian"] = (out.RIDRETH3 == 6).astype(int)
    out["race_other"] = (out.RIDRETH3 == 7).astype(int)
    out["self_reported_chf"] = np.where(
        out.MCQ160B.isin([1, 2]), (out.MCQ160B == 1).astype(int), np.nan
    )
    out["analysis_universe"] = (
        (out.adult20 == 1)
        & (out.analysis_weight > 0)
        & out.SDMVSTRA.notna()
        & out.SDMVPSU.notna()
    ).astype(int)
    out["base_masld"] = (
        (out.analysis_universe == 1) & (out.vcte_reliable == 1) & (out.masld == 1)
    ).astype(int)
    return out


def build_pre() -> pd.DataFrame:
    d = read_xpt(RAW_PRE, "P_DEMO", [
        "SEQN", "RIAGENDR", "RIDAGEYR", "RIDRETH3", "WTMECPRP",
        "SDMVSTRA", "SDMVPSU", "INDFMPIR",
    ])
    modules = {
        "P_LUX": ["LUAXSTAT", "LUANMVGP", "LUXSMED", "LUXSIQRM", "LUXCAPM"],
        "P_BMX": ["BMXBMI", "BMXWAIST"],
        "P_BPXO": ["BPXOSY1", "BPXODI1", "BPXOSY2", "BPXODI2", "BPXOSY3", "BPXODI3"],
        "P_BPQ": ["BPQ020"],
        "P_DIQ": ["DIQ010"],
        "P_GHB": ["LBXGH"],
        "P_HDL": ["LBDHDD"],
        "P_BIOPRO": ["LBXSATSI", "LBXSASSI", "LBXSAL", "LBXSCR", "LBXSTP", "LBXSTR"],
        "P_CBC": ["LBXPLTSI"],
        "P_ALB_CR": ["URDACT"],
        "P_ALQ": ["ALQ111", "ALQ121", "ALQ130"],
        "P_HEPBD": ["LBDHBG"],
        "P_HEPC": ["LBXHCR", "LBDHCI"],
        "P_MCQ": ["MCQ160B"],
    }
    for name, cols in modules.items():
        d = merge_module(d, RAW_PRE, name, cols)
    return derive_common(d, "2017-March 2020", "WTMECPRP")


def build_post() -> pd.DataFrame:
    d = read_xpt(RAW_POST, "DEMO_L", [
        "SEQN", "RIAGENDR", "RIDAGEYR", "RIDRETH3", "WTMEC2YR",
        "SDMVSTRA", "SDMVPSU", "INDFMPIR",
    ])
    modules = {
        "LUX_L": ["LUAXSTAT", "LUANMVGP", "LUXSMED", "LUXSIQRM", "LUXCAPM"],
        "BMX_L": ["BMXBMI", "BMXWAIST"],
        "BPXO_L": ["BPXOSY1", "BPXODI1", "BPXOSY2", "BPXODI2", "BPXOSY3", "BPXODI3"],
        "BPQ_L": ["BPQ020"],
        "DIQ_L": ["DIQ010"],
        "GHB_L": ["LBXGH"],
        "HDL_L": ["LBDHDD"],
        "BIOPRO_L": ["WTPH2YR", "LBXSATSI", "LBXSASSI", "LBXSAL", "LBXSCR", "LBXSTP", "LBXSTR"],
        "CBC_L": ["LBXPLTSI"],
        "ALB_CR_L": ["URDACT"],
        "ALQ_L": ["ALQ111", "ALQ121", "ALQ130"],
        "HEPBD_L": ["LBDHBG"],
        "HEPC_L": ["LBXHCR", "LBDHCI"],
        "MCQ_L": ["MCQ160B"],
    }
    for name, cols in modules.items():
        d = merge_module(d, RAW_POST, name, cols)
    return derive_common(d, "August 2021-August 2023", "WTPH2YR")


def main() -> None:
    PROCESSED.mkdir(parents=True, exist_ok=True)
    OUT.mkdir(parents=True, exist_ok=True)
    pre = build_pre()
    post = build_post()
    data = pd.concat([pre, post], ignore_index=True, sort=False)
    data.to_csv(PROCESSED / "masld_kidney.csv", index=False)

    flow: list[dict[str, object]] = []
    for period, g in data.groupby("period", sort=False):
        base = g.base_masld == 1
        kd = base & (g.kidney_abnormal == 1)
        kn = base & (g.kidney_abnormal == 0)
        flow.append({
            "period": period,
            "all_participants": int(len(g)),
            "adult_positive_weight": int(((g.adult20 == 1) & (g.analysis_weight > 0)).sum()),
            "reliable_vcte": int(((g.adult20 == 1) & (g.vcte_reliable == 1)).sum()),
            "masld_cap248": int(base.sum()),
            "masld_kidney_abnormal": int(kd.sum()),
            "masld_no_kidney_abnormal": int(kn.sum()),
            "kidney_abnormal_fib4_complete": int((kd & g.fib4.notna()).sum()),
            "kidney_abnormal_lsm8_events": int((kd & (g.lsm_ge8 == 1)).sum()),
            "kidney_abnormal_lsm12_events": int((kd & (g.lsm_ge12 == 1)).sum()),
        })
    pd.DataFrame(flow).to_csv(OUT / "flow_counts.csv", index=False)

    manifest = []
    for folder in (RAW_PRE, RAW_POST):
        for path in sorted(folder.glob("*.xpt")):
            manifest.append({
                "file": str(path.relative_to(ROOT)),
                "bytes": path.stat().st_size,
                "sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
            })
    pd.DataFrame(manifest).to_csv(OUT / "source_manifest.csv", index=False)

    definitions = {
        "primary_MASLD": "CAP >=248 dB/m, >=1 cardiometabolic risk factor, alcohol <20 g/day women or <30 g/day men, no active HBV/HCV",
        "kidney_abnormal": "single-measurement 2021 CKD-EPI eGFR <60 mL/min/1.73m2 or UACR >=30 mg/g; both markers required to classify a negative",
        "VCTE_quality": "complete exam (LUAXSTAT=1, fasting >=3 h), >=10 valid measures, LSM IQR/median <30%, nonmissing CAP and LSM",
        "primary_weight_pre": "WTMECPRP",
        "primary_weight_post": "WTPH2YR",
        "fixed_strategies": {
            "FIB4_fixed": ">=1.3",
            "FIB4_age_adjusted": ">=1.3 if age <65; >=2.0 if age >=65",
            "SAFE": ">=0",
            "NFS_fixed": ">=-1.455",
            "NFS_age_adjusted": ">=-1.455 if age <65; >=0.12 if age >=65",
            "APRI": ">=0.5 using AST ULN 40 U/L",
        },
    }
    (OUT / "definitions.json").write_text(json.dumps(definitions, indent=2), encoding="utf-8")
    print(pd.DataFrame(flow).to_string(index=False))


if __name__ == "__main__":
    main()
