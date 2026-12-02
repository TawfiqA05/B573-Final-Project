#!/usr/bin/env python3
"""01. Download the raw data and verify it.

What this does
  1. Asks the GDC API which TCGA-BRCA "STAR - Counts" files exist, and saves the
     full answer (release, query, file and case records) as provenance.
  2. Selects the files we need: female patients, Primary Tumor (01) or
     Solid Tissue Normal (11).
  3. Downloads those files from GDC in batches (tar.gz archives).
  4. Downloads GSE15852 (raw CEL archive and series matrix) from the GEO file
     server, and the KEGG human pathway lists.
  5. Verifies every GDC file against the md5 in the GDC metadata, and records
     sizes and md5s of everything else.

Usage
  python scripts/01_download_data.py                # query, download, verify
  python scripts/01_download_data.py --verify-only  # only verify files already in data/raw

Why --verify-only exists: our own download was done over HTTPS outside this
script (see deviations.md, D2), with the same queries, and then verified with
this script. Verification is the part that protects the analysis, so it is
kept separate and always run.
"""
import argparse
import hashlib
import json
import sys
import tarfile
import time
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"
PROV = ROOT / "data" / "provenance"
NUMBERS = ROOT / "results" / "numbers"

GDC = "https://api.gdc.cancer.gov"
GEO_BASE = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE15nnn/GSE15852"
GEO_FILES = {
    "GSE15852_RAW.tar": f"{GEO_BASE}/suppl/GSE15852_RAW.tar",
    "GSE15852_series_matrix.txt.gz": f"{GEO_BASE}/matrix/GSE15852_series_matrix.txt.gz",
}
KEGG = "https://rest.kegg.jp"

FILE_FILTERS = {
    "op": "and",
    "content": [
        {"op": "in", "content": {"field": "cases.project.project_id", "value": ["TCGA-BRCA"]}},
        {"op": "in", "content": {"field": "data_category", "value": ["Transcriptome Profiling"]}},
        {"op": "in", "content": {"field": "data_type", "value": ["Gene Expression Quantification"]}},
        {"op": "in", "content": {"field": "analysis.workflow_type", "value": ["STAR - Counts"]}},
        {"op": "in", "content": {"field": "experimental_strategy", "value": ["RNA-Seq"]}},
    ],
}
FILE_FIELDS = ",".join([
    "file_id", "file_name", "md5sum", "file_size", "data_format", "access",
    "analysis.workflow_type", "cases.case_id", "cases.submitter_id",
    "cases.project.project_id", "cases.demographic.gender", "cases.demographic.sex_at_birth",
    "cases.samples.sample_type", "cases.samples.sample_type_id", "cases.samples.submitter_id",
    "cases.samples.tissue_type", "cases.samples.portions.analytes.aliquots.submitter_id",
])
CASE_FILTERS = {"op": "in", "content": {"field": "project.project_id", "value": ["TCGA-BRCA"]}}
KEEP_SAMPLE_TYPES = ("Primary Tumor", "Solid Tissue Normal")
BATCH = 150  # files per GDC download request


def post_json(url, payload):
    req = urllib.request.Request(url, data=json.dumps(payload).encode(),
                                 headers={"Content-Type": "application/json"})
    with urllib.request.urlopen(req, timeout=300) as r:
        return json.load(r)


def md5_of(path, chunk=1 << 20):
    h = hashlib.md5()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(chunk), b""):
            h.update(block)
    return h.hexdigest()


def case_sex(case):
    """Sex as recorded by GDC (older releases call it gender)."""
    demo = (case or {}).get("demographic") or {}
    return demo.get("gender") or demo.get("sex_at_birth")


def select_files(hits, cases):
    """Female patients, tumor (01) or normal (11). Sorted so batches are stable."""
    by_case = {c["case_id"]: c for c in cases}
    keep = []
    for h in hits:
        case = h["cases"][0]
        sample_type = case["samples"][0]["sample_type"]
        sex = case_sex(by_case.get(case["case_id"])) or case_sex(case)
        if sex == "female" and sample_type in KEEP_SAMPLE_TYPES:
            keep.append(h["file_id"])
    return sorted(keep)


def query_gdc():
    with urllib.request.urlopen(f"{GDC}/status", timeout=60) as r:
        status = json.load(r)
    files = post_json(f"{GDC}/files", {"filters": FILE_FILTERS, "fields": FILE_FIELDS,
                                       "format": "JSON", "size": 5000})
    cases = post_json(f"{GDC}/cases", {"filters": CASE_FILTERS, "expand": "demographic,diagnoses",
                                       "fields": "case_id,submitter_id,primary_site,disease_type",
                                       "format": "JSON", "size": 3000})
    meta = {
        "status": status,
        "query": {"endpoint": "POST /files", "filters": FILE_FILTERS, "fields": FILE_FIELDS,
                  "size": 5000, "queried_at": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())},
        "pagination": files["data"]["pagination"],
        "hits": files["data"]["hits"],
        "cases_query": {"endpoint": "POST /cases", "filters": CASE_FILTERS,
                        "expand": "demographic,diagnoses", "size": 3000},
        "cases_pagination": cases["data"]["pagination"],
        "cases": cases["data"]["hits"],
    }
    ids = select_files(meta["hits"], meta["cases"])
    meta["selection"] = {"rule": "female; sample_type Primary Tumor (01) or Solid Tissue Normal (11)",
                         "n": len(ids), "file_ids": ids}
    return meta


def download_gdc(ids, outdir):
    outdir.mkdir(parents=True, exist_ok=True)
    for i in range(0, len(ids), BATCH):
        part = ids[i:i + BATCH]
        out = outdir / f"gdc_download_batch_{i // BATCH + 1:02d}.tar.gz"
        if out.exists():
            continue
        req = urllib.request.Request(f"{GDC}/data", data=json.dumps({"ids": part}).encode(),
                                     headers={"Content-Type": "application/json"})
        with urllib.request.urlopen(req, timeout=3600) as r, open(out, "wb") as f:
            for block in iter(lambda: r.read(1 << 20), b""):
                f.write(block)
        print(f"downloaded {out.name} ({len(part)} files)")


def download_url(url, out):
    if out.exists():
        return
    out.parent.mkdir(parents=True, exist_ok=True)
    with urllib.request.urlopen(url, timeout=3600) as r, open(out, "wb") as f:
        for block in iter(lambda: r.read(1 << 20), b""):
            f.write(block)
    print(f"downloaded {out.name}")


def download_kegg(out):
    if out.exists():
        return
    def get(path):
        with urllib.request.urlopen(f"{KEGG}{path}", timeout=300) as r:
            return r.read().decode()
    rec = {"source": "rest.kegg.jp",
           "fetched_at": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
           "info_pathway": get("/info/pathway"), "info_hsa": get("/info/hsa"),
           "link_pathway_hsa": get("/link/pathway/hsa"), "list_pathway_hsa": get("/list/pathway/hsa")}
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(rec))


def verify_gdc(meta, tcga_dir):
    """md5 of every counts file inside the archives vs the md5 GDC reports."""
    expected = {h["file_id"]: h for h in meta["hits"]}
    wanted = set(meta["selection"]["file_ids"])
    seen, bad, truncated = {}, [], []
    archives = sorted(tcga_dir.glob("*.tar.gz"))
    for arc in archives:
        try:
            with tarfile.open(arc, "r:gz") as tar:
                for member in tar:
                    if not member.isfile() or member.name == "MANIFEST.txt":
                        continue
                    file_id = member.name.split("/")[0]
                    digest = hashlib.md5(tar.extractfile(member).read()).hexdigest()
                    rec = expected.get(file_id)
                    ok = rec is not None and digest == rec["md5sum"] and member.size == rec["file_size"]
                    if not ok:
                        bad.append((arc.name, member.name, digest))
                    if file_id in seen:
                        bad.append((arc.name, member.name, "duplicate of " + seen[file_id]))
                    seen[file_id] = arc.name
        except (EOFError, tarfile.ReadError, OSError) as err:
            # A download that was cut off. The files read before the cut were
            # each checked against their md5 above, so they are safe to use.
            # The archive is reported, and verification still fails below
            # unless every selected file is found intact in some archive.
            truncated.append((arc.name, repr(err)))
    missing = sorted(wanted - set(seen))
    extra = sorted(set(seen) - wanted)
    n_ok = len((set(seen) & wanted) - {b[1].split("/")[0] for b in bad})
    result = {
        "truncated_archives": truncated,
        "archives": [{"name": a.name, "bytes": a.stat().st_size, "md5": md5_of(a)} for a in archives],
        "files_expected": len(wanted), "files_found": len(seen), "files_md5_ok": n_ok,
        "missing": missing, "extra": extra, "bad": bad,
    }
    print(f"MD5_OK {n_ok}/{len(wanted)}  missing={len(missing)} extra={len(extra)} bad={len(bad)} truncated_archives={len(truncated)}")
    return result


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--verify-only", action="store_true")
    args = ap.parse_args()

    meta_path = PROV / "gdc_tcga_brca_metadata.json"
    if args.verify_only:
        meta = json.loads(meta_path.read_text())
        # the selection is recomputed from the saved records, not trusted
        recomputed = select_files(meta["hits"], meta["cases"])
        assert recomputed == sorted(meta["selection"]["file_ids"]), "saved selection does not match the rule"
    else:
        PROV.mkdir(parents=True, exist_ok=True)
        meta = query_gdc()
        meta_path.write_text(json.dumps(meta))
        download_gdc(meta["selection"]["file_ids"], RAW / "tcga")
        for name, url in GEO_FILES.items():
            download_url(url, RAW / "geo" / name)
        download_kegg(RAW / "reference" / "kegg_hsa_pathways.json")

    gdc = verify_gdc(meta, RAW / "tcga")
    other = {}
    for p in [RAW / "geo" / "GSE15852_RAW.tar", RAW / "geo" / "GSE15852_CEL_files.tar",
              RAW / "geo" / "GSE15852_series_matrix.txt.gz",
              RAW / "reference" / "kegg_hsa_pathways.json", RAW / "reference" / "msigdb.2026.1.zip"]:
        if p.exists():
            other[p.name] = {"bytes": p.stat().st_size, "md5": md5_of(p)}
    report = {"gdc_release": meta["status"]["data_release"],
              "gdc_queried_at": meta["query"]["queried_at"],
              "gdc_files_total": meta["pagination"]["total"], "gdc": gdc, "other_files": other}
    (PROV / "download_verification.json").write_text(json.dumps(report, indent=1))

    NUMBERS.mkdir(parents=True, exist_ok=True)
    (NUMBERS / "01_download.json").write_text(json.dumps({
        "data.gdc_release": meta["status"]["data_release"],
        "data.gdc_query_date": meta["query"]["queried_at"][:10],
        "data.tcga_star_count_files_total": meta["pagination"]["total"],
        "data.tcga_cases_total": meta["cases_pagination"]["total"],
        "data.tcga_files_selected": gdc["files_expected"],
        "data.tcga_files_md5_ok": gdc["files_md5_ok"],
    }, indent=1))
    if gdc["missing"] or gdc["extra"] or gdc["bad"] or gdc["files_md5_ok"] != gdc["files_expected"]:
        sys.exit("VERIFY_FAILED: see data/provenance/download_verification.json")
    print("VERIFY_PASSED")


if __name__ == "__main__":
    main()
