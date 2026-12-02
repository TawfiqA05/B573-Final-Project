#!/usr/bin/env python3
"""02. Build the TCGA-BRCA count matrix and sample sheet.

Reads the GDC archives in data/raw/tcga and the saved GDC metadata, applies the
sample rules from analysis_plan.md, and writes:

  data/processed/tcga_counts.tsv.gz     raw `unstranded` counts, genes x samples
  data/processed/tcga_samples.tsv       one row per kept sample
  data/processed/tcga_genes.tsv         gene_id, gene_name, gene_type (from the GDC files)
  data/processed/tcga_all_files_qc.tsv  every downloaded file, with read totals and whether it was kept
  data/processed/tcga_clinical.tsv      age and stage per patient (for describing the cohort)
  results/tables/tcga_filter_steps.tsv  sample counts after each filter
  results/numbers/02_tcga_samples.json  the numbers we report

Sample rules: sample type 01 or 11, female, one file per patient per sample
type (the one with the most reads assigned to genes).
"""
import hashlib
import io
import json
import tarfile
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw" / "tcga"
PROV = ROOT / "data" / "provenance"
OUT = ROOT / "data" / "processed"
TABLES = ROOT / "results" / "tables"
NUMBERS = ROOT / "results" / "numbers"

TYPE_CODE = {"Primary Tumor": "01", "Solid Tissue Normal": "11", "Metastatic": "06"}
CONDITION = {"01": "tumor", "11": "normal"}


def case_sex(case):
    demo = (case or {}).get("demographic") or {}
    return demo.get("gender") or demo.get("sex_at_birth")


def file_table(meta):
    """One row per STAR - Counts file in the GDC answer, with its sample labels."""
    by_case = {c["case_id"]: c for c in meta["cases"]}
    rows = []
    for h in meta["hits"]:
        case = h["cases"][0]
        sample = case["samples"][0]
        aliquots = [a["submitter_id"] for p in sample.get("portions", [])
                    for an in p.get("analytes", []) for a in an.get("aliquots", [])]
        assert len(h["cases"]) == 1 and len(case["samples"]) == 1 and len(aliquots) == 1, h["file_id"]
        barcode = sample["submitter_id"]            # e.g. TCGA-A8-A09E-01A
        aliquot = aliquots[0]                       # e.g. TCGA-A8-A09E-01A-11R-A00Z-07
        code = barcode.split("-")[3][:2]
        # the code in the barcode must agree with the sample type GDC reports
        assert TYPE_CODE.get(sample["sample_type"]) == code, (barcode, sample["sample_type"])
        rows.append({
            "file_id": h["file_id"], "file_name": h["file_name"], "md5sum": h["md5sum"],
            "patient": case["submitter_id"], "sample": barcode, "aliquot": aliquot,
            "sample_type": sample["sample_type"], "sample_type_code": code,
            "sex": case_sex(by_case.get(case["case_id"])) or case_sex(case) or "not recorded",
            "tss": barcode.split("-")[1], "plate": aliquot.split("-")[5],
        })
    return pd.DataFrame(rows)


def read_counts(meta, wanted):
    """Read the unstranded counts of every wanted file straight from the archives."""
    md5 = {h["file_id"]: h["md5sum"] for h in meta["hits"]}
    genes, columns, qc = None, {}, {}
    def read_archive(arc):
        nonlocal genes
        with tarfile.open(arc, "r:gz") as tar:
            for member in tar:
                if not member.isfile() or member.name == "MANIFEST.txt":
                    continue
                file_id = member.name.split("/")[0]
                if file_id not in wanted:
                    continue
                raw = tar.extractfile(member).read()
                assert hashlib.md5(raw).hexdigest() == md5[file_id], f"md5 mismatch: {member.name}"
                assert file_id not in columns, f"file appears twice: {file_id}"
                df = pd.read_csv(io.BytesIO(raw), sep="\t", comment="#",
                                 usecols=["gene_id", "gene_name", "gene_type", "unstranded"])
                is_stat = df["gene_id"].str.startswith("N_")
                qc[file_id] = dict(zip(df.loc[is_stat, "gene_id"], df.loc[is_stat, "unstranded"].astype(int)))
                df = df.loc[~is_stat].reset_index(drop=True)
                if genes is None:
                    genes = df[["gene_id", "gene_name", "gene_type"]].copy()
                else:
                    # every file must list the same genes in the same order
                    assert df["gene_id"].equals(genes["gene_id"]), f"gene order differs: {file_id}"
                columns[file_id] = df["unstranded"].to_numpy(dtype=np.int64)

    for arc in sorted(RAW.glob("*.tar.gz")):
        try:
            read_archive(arc)
        except EOFError:
            # A cut-off download (reported by 01_download_data.py). Every file read
            # before the cut passed its md5 check; the rest must come from another
            # archive, or the completeness check below stops the script.
            print(f"note: {arc.name} is cut off; using only its md5-verified files")
    missing = wanted - set(columns)
    assert not missing, f"{len(missing)} selected files are not in the archives"
    return genes, columns, qc


def main():
    meta = json.loads((PROV / "gdc_tcga_brca_metadata.json").read_text())
    files = file_table(meta)
    steps = []

    def record(step, df):
        steps.append({"step": step, "files": len(df),
                      "tumor": int((df.sample_type_code == "01").sum()),
                      "normal": int((df.sample_type_code == "11").sum()),
                      "other": int((~df.sample_type_code.isin(["01", "11"])).sum()),
                      "patients": df.patient.nunique()})

    record("0. all TCGA-BRCA STAR - Counts files", files)
    s1 = files[files.sample_type_code.isin(["01", "11"])]
    record("1. sample type 01 (primary tumor) or 11 (solid tissue normal)", s1)
    s2 = s1[s1.sex == "female"]
    record("2. female patients", s2)
    dropped_sex = s1[s1.sex != "female"].groupby("sex").agg(files=("file_id", "size"),
                                                            patients=("patient", "nunique"))

    # the downloaded set must be exactly the files that pass steps 1 and 2
    assert set(s2.file_id) == set(meta["selection"]["file_ids"])
    genes, columns, qc = read_counts(meta, set(s2.file_id))

    s2 = s2.copy()
    s2["assigned_reads"] = s2.file_id.map(lambda f: int(columns[f].sum()))
    for stat in ["N_unmapped", "N_multimapping", "N_noFeature", "N_ambiguous"]:
        s2[stat] = s2.file_id.map(lambda f: qc[f].get(stat))

    # one file per patient per sample type: keep the one with the most assigned reads
    s2 = s2.sort_values(["patient", "sample_type_code", "assigned_reads", "file_id"],
                        ascending=[True, True, False, True])
    s2["kept"] = ~s2.duplicated(["patient", "sample_type_code"], keep="first")
    s3 = s2[s2.kept].copy()
    record("3. one file per patient per sample type (most assigned reads)", s3)

    s3["condition"] = s3.sample_type_code.map(CONDITION)
    per_patient = s3.groupby("patient").condition.nunique()
    paired_patients = set(per_patient[per_patient == 2].index)
    s3["paired"] = s3.patient.isin(paired_patients)
    assert s3.groupby(["patient", "condition"]).size().max() == 1
    assert s3["sample"].is_unique and set(s3.sex) == {"female"}
    assert set(s3.sample_type_code) <= {"01", "11"}
    s3 = s3.sort_values(["condition", "sample"]).reset_index(drop=True)

    OUT.mkdir(parents=True, exist_ok=True)
    TABLES.mkdir(parents=True, exist_ok=True)
    NUMBERS.mkdir(parents=True, exist_ok=True)

    matrix = np.column_stack([columns[f] for f in s3.file_id])
    assert matrix.max() < 2**31
    counts = pd.DataFrame(matrix.astype(np.int32), index=genes.gene_id, columns=s3["sample"])
    counts.to_csv(OUT / "tcga_counts.tsv.gz", sep="\t", compression={"method": "gzip", "compresslevel": 4})
    genes.to_csv(OUT / "tcga_genes.tsv", sep="\t", index=False)
    s3.drop(columns=["kept"]).to_csv(OUT / "tcga_samples.tsv", sep="\t", index=False)
    s2.to_csv(OUT / "tcga_all_files_qc.tsv", sep="\t", index=False)
    pd.DataFrame(steps).to_csv(TABLES / "tcga_filter_steps.tsv", sep="\t", index=False)

    # clinical fields for describing the cohort (kept patients only)
    clin = []
    for c in meta["cases"]:
        if c["submitter_id"] not in set(s3.patient):
            continue
        dx = [d for d in (c.get("diagnoses") or []) if d.get("classification_of_tumor") in (None, "primary")] \
            or (c.get("diagnoses") or [{}])
        d = dx[0]
        age_days = d.get("age_at_diagnosis")
        clin.append({"patient": c["submitter_id"],
                     "age_at_diagnosis_years": round(age_days / 365.25, 1) if age_days else None,
                     "ajcc_pathologic_stage": d.get("ajcc_pathologic_stage"),
                     "primary_diagnosis": d.get("primary_diagnosis"),
                     "race": (c.get("demographic") or {}).get("race"),
                     "ethnicity": (c.get("demographic") or {}).get("ethnicity")})
    clin = pd.DataFrame(clin).sort_values("patient")
    clin.to_csv(OUT / "tcga_clinical.tsv", sep="\t", index=False)

    dup = s2[~s2.kept]
    numbers = {
        "tcga.files_all": steps[0]["files"],
        "tcga.files_all_tumor": steps[0]["tumor"],
        "tcga.files_all_normal": steps[0]["normal"],
        "tcga.files_all_metastatic": steps[0]["other"],
        "tcga.files_01_11": steps[1]["files"],
        "tcga.files_female": steps[2]["files"],
        "tcga.files_female_tumor": steps[2]["tumor"],
        "tcga.files_female_normal": steps[2]["normal"],
        "tcga.files_dropped_male": int(dropped_sex.files.get("male", 0)),
        "tcga.patients_dropped_male": int(dropped_sex.patients.get("male", 0)),
        "tcga.files_dropped_sex_not_recorded": int(dropped_sex.files.get("not recorded", 0)),
        "tcga.duplicate_files_removed": int(len(dup)),
        "tcga.patients_with_duplicates": int(dup.patient.nunique()),
        "tcga.samples_final": int(len(s3)),
        "tcga.tumor_final": int((s3.condition == "tumor").sum()),
        "tcga.normal_final": int((s3.condition == "normal").sum()),
        "tcga.patients_final": int(s3.patient.nunique()),
        "tcga.matched_pairs": int(len(paired_patients)),
        "tcga.genes_in_files": int(len(genes)),
        "tcga.tissue_source_sites": int(s3.tss.nunique()),
        "tcga.plates": int(s3.plate.nunique()),
        "tcga.assigned_reads_median_millions": round(float(s3.assigned_reads.median()) / 1e6, 1),
        "tcga.assigned_reads_min_millions": round(float(s3.assigned_reads.min()) / 1e6, 1),
        "tcga.age_median_years": (round(float(clin.age_at_diagnosis_years.median()), 1)
                                  if clin.age_at_diagnosis_years.notna().any() else None),
        "tcga.age_n": int(clin.age_at_diagnosis_years.notna().sum()),
    }
    (NUMBERS / "02_tcga_samples.json").write_text(json.dumps(numbers, indent=1))
    print(pd.DataFrame(steps).to_string(index=False))
    print(json.dumps(numbers, indent=1))


if __name__ == "__main__":
    main()
