#!/usr/bin/env python3
"""TCGA/CGGA acquisition. Python 3.12 + requests/pandas. Offline dry-run by default.
See 05_docs/codex_tcga_cgga_guide.md for field and version semantics.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import importlib.metadata
import json
import math
import os
from pathlib import Path
import re
import shutil
import sys
import time
from datetime import datetime, timezone
from urllib.parse import quote

GDC = "https://api.gdc.cancer.gov"
CGGA = "http://www.cgga.org.cn/download.jsp"
XENA = "https://gdc.xenahubs.net"
PROJECTS = ("TCGA-GBM", "TCGA-LGG")
DEFAULT_OUTDIR = Path(__file__).resolve().parents[2] / "01_data" / "clinical"
TCGA_BARCODE = re.compile(r"^TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}(?:-\d{2}[A-Z]?(?:-.*)?)?$")
ENSEMBL = re.compile(r"^(ENSG\d+)(?:\.(\d+))?$")
MISSING = {"", "na", "n/a", "nan", "null", "none", "--", "[not available]",
           "[not applicable]", "not reported", "unknown", "not available"}
# Candidate legacy datasets. Execution requires each dataset's JSON metadata.
XENA_TEMPLATES = {
    "expression": XENA + "/download/{cohort}.htseq_fpkm.tsv.gz",
    "clinical": XENA + "/download/{cohort}.GDC_phenotype.tsv.gz",
    "survival": XENA + "/download/{cohort}.survival.tsv.gz",
}
FIELD_ALIASES = {
    "idh_status": ("idh_status", "IDH_mutation_status", "IDH.mutation.status", "IDH_status", "IDH"),
    "mgmt_status": ("mgmt_status", "MGMTp_methylation_status", "MGMT.promoter.methylation.status", "MGMT_status", "MGMT"),
    "age_years": ("age_years", "age_at_initial_pathologic_diagnosis", "age_at_diagnosis", "age_at_diagnosis.diagnoses", "Age", "age"),
    "sex": ("sex", "gender", "gender.demographic", "Gender"),
    "grade": ("grade", "tumor_grade", "neoplasm_histologic_grade", "tumor_grade.diagnoses", "Grade"),
    "histology": ("histology", "primary_diagnosis", "Histology", "histological_type", "primary_diagnosis.diagnoses"),
    "disease_status": ("disease_status", "PRS_type"),
}
CLINICAL_COLUMNS = [
    "cohort", "source", "sample_id", "sample_barcode", "patient_id", "sample_type_code",
    "os_time_days", "os_event", "idh_status", "mgmt_status", "age_years", "sex", "grade",
    "histology", "disease_status", "clinical_match", "survival_match",
    "idh_raw", "mgmt_raw", "os_time_raw", "os_event_raw",
]


def now():
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def clean(value):
    text = str(value).strip()
    return "" if text.lower() in MISSING else text


def select_field(columns, aliases):
    for alias in aliases:
        if alias in columns:
            return alias
    for alias in aliases:
        normalized = re.sub(r"[^a-z0-9]", "", alias.lower())
        matches = [c for c in columns if re.sub(r"[^a-z0-9]", "", c.lower()) == normalized]
        if len(matches) > 1:
            raise ValueError(f"Ambiguous field {alias}: {matches}")
        if matches:
            return matches[0]
    return None


def number(value):
    text = clean(value)
    if not text:
        return None
    try:
        result = float(text)
    except ValueError:
        return None
    return result if math.isfinite(result) and result >= 0 else None


def event(value):
    text = clean(value).lower()
    if text in {"1", "1.0", "dead", "deceased", "1:deceased", "1:dead"}:
        return 1
    if text in {"0", "0.0", "alive", "living", "0:living", "0:alive"}:
        return 0
    return None


def idh(value):
    text = clean(value).lower().replace("_", " ").replace("-", " ")
    if text in {"mutant", "mut", "idh mutant", "idh mut", "idh1 mutant", "idh1/2 mutant"}:
        return "mutant"
    if text in {"wildtype", "wild type", "wt", "idh wt", "idh wildtype", "idh wild type"}:
        return "wildtype"
    return "unknown"


def mgmt(value):
    text = clean(value).lower().replace("_", " ").replace("-", " ")
    if text in {"methylated", "methylation", "methylated mgmt"}:
        return "methylated"
    if text in {"unmethylated", "un methylated", "unmethylation", "unmethylated mgmt"}:
        return "unmethylated"
    return "unknown"


def tcga_ids(sample_id):
    if not TCGA_BARCODE.fullmatch(sample_id):
        raise ValueError(f"Unexpected TCGA barcode: {sample_id!r}")
    return sample_id[:16], sample_id[:12], sample_id[13:15]


def hashes(path):
    sha = hashlib.sha256()
    md5 = hashlib.md5()  # GDC provider checksum.
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            sha.update(block)
            md5.update(block)
    return sha.hexdigest(), md5.hexdigest()


def atomic_json(path, data):
    temporary = path.with_name(path.name + ".tmp")
    with temporary.open("w", encoding="utf-8", newline="\n") as handle:
        json.dump(data, handle, ensure_ascii=False, indent=2, allow_nan=False)
        handle.write("\n")
    os.replace(temporary, path)


def write_tsv(path, rows, columns):
    temporary = path.with_name(path.name + ".tmp")
    with temporary.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t", extrasaction="raise")
        writer.writeheader()
        writer.writerows(rows)
    os.replace(temporary, path)


class Run:
    def __init__(self, args):
        import requests
        import pandas as pd
        self.args, self.pd, self.requests = args, pd, requests
        self.session = requests.Session()
        self.session.headers.update({"User-Agent": "glioma-pdt-fetch/1.0", "Accept-Encoding": "identity"})
        self.root = args.outdir.resolve()
        self.path = self.root / "manifest.json"
        self.manifest = {"schema_version": 1, "created_at": now(), "artifacts": {}, "datasets": {}}
        if self.path.exists():
            self.manifest = json.loads(self.path.read_text(encoding="utf-8"))
            if self.manifest.get("schema_version") != 1:
                raise ValueError("Unsupported manifest schema_version")
        self.manifest.update({"updated_at": now(), "status": "running", "last_error": None,
            "python": sys.version, "dependencies": {p: importlib.metadata.version(p) for p in ("requests", "pandas")},
            "arguments": {k: str(v) if isinstance(v, Path) else v for k, v in vars(args).items()}})
        self.pending = []

    def save(self):
        self.manifest["updated_at"] = now()
        atomic_json(self.path, self.manifest)

    def record(self, path, role, urls, parents=(), **extra):
        sha, md5sum = hashes(path)
        key = path.relative_to(self.root).as_posix()
        self.manifest["artifacts"][key] = {
            "file": key, "role": role, "source_urls": list(urls), "size_bytes": path.stat().st_size,
            "sha256": sha, "md5": md5sum, "recorded_at": now(),
            "parents": [{"file": p.relative_to(self.root).as_posix(), "sha256": hashes(p)[0]} for p in parents], **extra,
        }
        self.save()

    def json_request(self, url, payload=None):
        for attempt in range(self.args.retries + 1):
            try:
                response = self.session.request("POST" if payload is not None else "GET", url,
                                                json=payload, timeout=(20, self.args.timeout))
                with response:
                    response.raise_for_status()
                    return response.json()
            except (self.requests.RequestException, ValueError):
                if attempt == self.args.retries:
                    raise
                time.sleep(min(2 ** attempt, 30))

    def snapshot(self, path, url, query=None, paginated=False):
        """Reuse a checksum-verified metadata snapshot during retries and later runs."""
        previous = self.manifest["artifacts"].get(path.relative_to(self.root).as_posix())
        if path.exists() and previous:
            if hashes(path)[0] != previous["sha256"]:
                raise ValueError(f"Metadata snapshot checksum mismatch: {path}")
            stored = json.loads(path.read_text(encoding="utf-8"))
            if url not in previous["source_urls"] or stored["query"] != query:
                raise ValueError(f"Source/query differs from frozen snapshot. Select a new --outdir: {path}")
            return stored["data"]
        data = self.paginate(url, query) if paginated else self.json_request(url, query)
        atomic_json(path, {"query": query, "data": data})
        self.record(path, "source_metadata", [url], retrieved_at=now())
        return data

    def download(self, url, path, expected_size=None, expected_md5=None):
        """Resume with a validator/provider checksum, validate before promotion."""
        key = path.relative_to(self.root).as_posix()
        previous = self.manifest["artifacts"].get(key, {})
        if path.exists():
            sha, md5sum = hashes(path)
            verified = previous.get("sha256") == sha and url in previous.get("source_urls", [])
            if expected_md5:
                verified = md5sum == expected_md5.lower()
            if expected_size is not None:
                verified = verified and path.stat().st_size == expected_size
            if verified:
                if not previous or url not in previous.get("source_urls", []):
                    self.record(path, "existing_provider_verified", [url], downloaded_at=None,
                        provider_size_bytes=expected_size, provider_md5=expected_md5, size_verified=True)
                print(f"Verified existing {path.name}", flush=True)
                return path
        part = path.with_name(path.name + ".part")
        state_path = path.with_name(path.name + ".part.json")
        path.parent.mkdir(parents=True, exist_ok=True)
        last_error = None
        for attempt in range(self.args.retries + 1):
            try:
                try:
                    state = json.loads(state_path.read_text(encoding="utf-8")) if state_path.exists() else {}
                except (ValueError, OSError):
                    state = {}
                validator = state.get("etag") or state.get("last_modified")
                resume = state.get("url") == url and (validator or expected_md5)
                offset = part.stat().st_size if part.exists() and resume else 0
                headers = {"Range": f"bytes={offset}-"} if offset else {}
                if offset and validator:
                    headers["If-Range"] = validator
                with self.session.get(url, headers=headers, stream=True, timeout=(20, self.args.timeout)) as response:
                    if response.status_code == 416:
                        match = re.fullmatch(r"bytes \*/(\d+)", response.headers.get("Content-Range", ""))
                        total = int(match[1]) if match else None
                        current_validator = response.headers.get("ETag") or response.headers.get("Last-Modified")
                        complete = offset > 0 and offset == total and (bool(expected_md5) or (
                            validator and validator == current_validator and state.get("total") == total))
                        if not complete:
                            part.unlink(missing_ok=True)
                            state_path.unlink(missing_ok=True)
                            raise ValueError(f"Range completion check failed for {url}")
                        resolved_url = response.url
                    else:
                        response.raise_for_status()
                        if response.status_code not in (200, 206):
                            raise ValueError(f"Unexpected HTTP {response.status_code}: {url}")
                        if response.headers.get("Content-Encoding", "identity").lower() not in ("", "identity"):
                            raise ValueError("Content-Encoding prevents byte-exact size/resume verification")
                        if "html" in response.headers.get("Content-Type", "").lower():
                            raise ValueError(f"HTML returned in place of data: {url}")
                        if response.status_code == 206:
                            current = response.headers.get("ETag") or response.headers.get("Last-Modified")
                            if offset and validator and current and current != validator:
                                part.unlink(missing_ok=True)
                                state_path.unlink(missing_ok=True)
                                raise ValueError("Remote validator changed during resume")
                            match = re.fullmatch(r"bytes (\d+)-(\d+)/(\d+)", response.headers.get("Content-Range", ""))
                            if not match or int(match[1]) != offset or int(match[2]) < offset:
                                raise ValueError(f"Invalid Content-Range for {url}")
                            total = int(match[3])
                            if int(match[2]) + 1 != total:
                                raise ValueError("Server returned a shortened range")
                            mode = "ab" if offset else "wb"
                        else:
                            offset, mode = 0, "wb"
                            length = response.headers.get("Content-Length")
                            total = int(length) if length is not None else expected_size
                        etag = response.headers.get("ETag", "")
                        if etag.startswith("W/"):
                            etag = ""
                        atomic_json(state_path, {"url": url, "etag": etag,
                            "last_modified": response.headers.get("Last-Modified", ""), "total": total})
                        with part.open(mode) as handle:
                            first = True
                            for chunk in response.iter_content(chunk_size=1024 * 1024):
                                if not chunk:
                                    continue
                                if first and offset == 0 and chunk.lstrip().lower().startswith((b"<!doctype html", b"<html")):
                                    raise ValueError(f"HTML body returned in place of data: {url}")
                                first = False
                                handle.write(chunk)
                        resolved_url = response.url
                    size = part.stat().st_size
                    if size == 0 or (total is not None and size != total):
                        raise ValueError(f"Incomplete {path.name}: {size} bytes, expected {total}")
                    if expected_size is not None and size != expected_size:
                        raise ValueError(f"Provider size mismatch for {path.name}: {size} != {expected_size}")
                    sha, md5sum = hashes(part)
                    if expected_md5 and md5sum != expected_md5.lower():
                        part.unlink(missing_ok=True)
                        state_path.unlink(missing_ok=True)
                        raise ValueError(f"GDC MD5 mismatch for {path.name}")
                    if total is None and not expected_md5:
                        raise ValueError(f"Source supplied neither a verifiable size nor checksum: {url}")
                    os.replace(part, path)
                    state_path.unlink(missing_ok=True)
                    self.record(path, "download", [url], resolved_url=resolved_url, downloaded_at=now(),
                        provider_size_bytes=expected_size, provider_md5=expected_md5,
                        response_size_bytes=total, size_verified=True, sha256_origin="computed_locally")
                    print(f"Downloaded {path.name}, {size} bytes, sha256={sha}", flush=True)
                    return path
            except (self.requests.RequestException, OSError, ValueError) as exc:
                last_error = exc
                print(f"Attempt {attempt + 1}/{self.args.retries + 1}: {exc}", file=sys.stderr)
                if attempt < self.args.retries:
                    time.sleep(min(2 ** attempt, 30))
        raise RuntimeError(f"Download failed: {url}; {last_error}")

    def table(self, path, **kwargs):
        return self.pd.read_csv(path, sep="," if path.name.lower().endswith(".csv") else "\t",
            dtype=str, keep_default_na=False, encoding="utf-8-sig", **kwargs)

    def normalize_expression(self, path, output, cohort, source):
        header = self.table(path, nrows=0).columns.tolist()
        if len(header) < 2:
            raise ValueError(f"Invalid expression header in {path}")
        opener = gzip.open if path.suffix == ".gz" else open
        with opener(path, "rt", encoding="utf-8-sig", newline="") as handle:
            original = next(csv.reader(handle, delimiter="\t"))
        if len(original) != len(set(original)):
            raise ValueError(f"Repeated expression columns in {path}")
        samples = header[1:]
        if source == "xena":
            for sample in samples:
                tcga_ids(sample)
            if self.args.sample_type == "primary":
                samples = [s for s in samples if tcga_ids(s)[2] == "01"]
        elif any(not s.startswith("CGGA_") for s in samples):
            raise ValueError(f"Unexpected CGGA sample identifier in {path}")
        if not samples:
            raise ValueError(f"No selected expression samples for {cohort}")
        temporary = output.with_name(output.name + ".tmp")
        seen, gene_rows, first = set(), [], True
        for chunk in self.table(path, usecols=[header[0], *samples], chunksize=self.args.chunksize):
            chunk = chunk[[header[0], *samples]].rename(columns={header[0]: "gene_id"})
            genes = chunk["gene_id"].tolist()
            if any(not g.strip() or g != g.strip() for g in genes):
                raise ValueError(f"Blank or padded gene identifier in {path}")
            if len(genes) != len(set(genes)) or seen.intersection(genes):
                raise ValueError(f"Repeated gene identifiers in {path}. Resolve explicitly before scoring")
            seen.update(genes)
            numeric = chunk[samples].apply(self.pd.to_numeric, errors="raise")
            if numeric.isna().any().any() or not all(math.isfinite(v) for v in numeric.to_numpy().flat):
                raise ValueError(f"Missing or infinite expression value in {path}")
            chunk[samples] = numeric
            chunk.to_csv(temporary, sep="\t", index=False, mode="w" if first else "a", header=first)
            first = False
            for gene in genes:
                match = ENSEMBL.fullmatch(gene)
                gene_rows.append({"gene_id": gene, "ensembl_id": match[1] if match else "",
                    "ensembl_version": (match[2] or "") if match else "", "gene_symbol": gene if source == "cgga" and not match else ""})
        if first:
            raise ValueError(f"Empty expression matrix: {path}")
        os.replace(temporary, output)
        genes_path = output.with_name("genes.tsv")
        write_tsv(genes_path, gene_rows, ["gene_id", "ensembl_id", "ensembl_version", "gene_symbol"])
        urls = self.manifest["artifacts"][path.relative_to(self.root).as_posix()]["source_urls"]
        self.record(output, "expression", urls, [path], orientation="genes_by_samples",
            genes=len(seen), samples=len(samples), transformation="source values preserved")
        self.record(genes_path, "gene_identifiers", urls, [path])
        return samples

    def indexed_rows(self, table, source):
        columns = table.columns.tolist()
        if len(columns) < 2:
            raise ValueError(f"Clinical table has fewer than two columns: {source}")
        key = select_field(columns, ("sample_id", "Sample", "sample", "CGGA_ID", "submitter_id", "bcr_patient_barcode"))
        key = key or columns[0]
        indexes = [{}, {}, {}]
        for raw in table.to_dict("records"):
            identifier = clean(raw[key])
            if not identifier:
                continue
            if source == "tcga":
                tcga_ids(identifier)
                keys = (identifier, identifier[:16] if len(identifier) >= 16 else "", identifier[:12])
            else:
                keys = (identifier, "", "")
            for index, lookup in zip(indexes, keys):
                if lookup:
                    if lookup not in index:
                        index[lookup] = raw
                    elif index[lookup] != raw:
                        index[lookup] = None
        return indexes, key

    @staticmethod
    def lookup(indexes, sample, source):
        keys = (sample, sample[:16], sample[:12]) if source == "tcga" else (sample, "", "")
        for label, index, key in zip(("exact", "sample_barcode", "patient_id"), indexes, keys):
            if key and key in index:
                if index[key] is None:
                    return {}, "ambiguous_" + label
                return index[key], label
        return {}, "missing"

    def normalize_clinical(self, samples, clinical_path, survival_path, cohort, source, directory):
        clinical = self.table(clinical_path)
        indexes, id_column = self.indexed_rows(clinical, "tcga" if source == "xena" else "cgga")
        fields = {name: select_field(clinical.columns, aliases) for name, aliases in FIELD_ALIASES.items()}
        if source == "xena":
            survival = self.table(survival_path)
            survival_indexes, survival_id = self.indexed_rows(survival, "tcga")
            survival_fields = {"os_event": select_field(survival.columns, ("OS", "os_event")),
                               "os_time_days": select_field(survival.columns, ("OS.time", "os_time_days"))}
        else:
            survival_indexes, survival_id = indexes, id_column
            survival_fields = {
                "os_event": select_field(clinical.columns, ("Censor (alive=0; dead=1)", "Censor (alive=0, dead=1)", "os_event", "vital_status")),
                "os_time_days": select_field(clinical.columns, ("OS", "OS (days)", "os_time_days")),
            }
        if not all(survival_fields.values()):
            raise ValueError(f"Explicit OS event/time fields required for {cohort}: {survival_fields}")
        rows = []
        for sample in samples:
            mode = "tcga" if source == "xena" else "cgga"
            raw, match = self.lookup(indexes, sample, mode)
            survival_raw, survival_match = self.lookup(survival_indexes, sample, mode)
            row = {c: "" for c in CLINICAL_COLUMNS}
            barcode, patient, sample_type = tcga_ids(sample) if mode == "tcga" else (sample, "", "")
            row.update(cohort=cohort, source=source, sample_id=sample, sample_barcode=barcode,
                patient_id=patient, sample_type_code=sample_type, clinical_match=match, survival_match=survival_match)
            for name in ("age_years", "sex", "grade", "histology", "disease_status"):
                row[name] = clean(raw.get(fields[name], ""))
            if source == "xena" and fields["age_years"] in ("age_at_diagnosis", "age_at_diagnosis.diagnoses"):
                age = number(row["age_years"])
                row["age_years"] = age / 365.25 if age is not None else ""
            row["idh_raw"] = clean(raw.get(fields["idh_status"], ""))
            row["mgmt_raw"] = clean(raw.get(fields["mgmt_status"], ""))
            row["idh_status"], row["mgmt_status"] = idh(row["idh_raw"]), mgmt(row["mgmt_raw"])
            row["os_time_raw"] = clean(survival_raw.get(survival_fields["os_time_days"], ""))
            row["os_event_raw"] = clean(survival_raw.get(survival_fields["os_event"], ""))
            row["os_time_days"] = number(row["os_time_raw"])
            row["os_event"] = event(row["os_event_raw"])
            rows.append(row)
        mapping = {"sample_id_column": id_column, "phenotype_fields": fields,
            "survival_id_column": survival_id, "survival_fields": survival_fields,
            "missing_fields": [name for name, value in fields.items() if value is None]}
        self.finish_clinical(rows, mapping, directory, [p for p in (clinical_path, survival_path) if p], source)

    def finish_clinical(self, rows, mapping, directory, parents, source):
        if self.args.annotation and source in ("xena", "gdc"):
            annotation = self.table(self.args.annotation)
            keys = [k for k in ("sample_id", "patient_id") if k in annotation.columns]
            if len(keys) != 1:
                raise ValueError("Annotation requires exactly one identifier column: sample_id or patient_id")
            key = keys[0]
            if annotation[key].duplicated().any() or any(not clean(v) for v in annotation[key]):
                raise ValueError("Repeated or blank annotation identifiers")
            annotations = {r[key]: r for r in annotation.to_dict("records")}
            for row in rows:
                extra = annotations.get(row[key], {})
                for column, normalize in (("idh_status", idh), ("mgmt_status", mgmt)):
                    value = clean(extra.get(column, ""))
                    if value:
                        normalized = normalize(value)
                        if normalized == "unknown":
                            raise ValueError(f"Unrecognized annotation {column}: {value}")
                        if row[column] not in ("unknown", normalized):
                            raise ValueError(f"Molecular annotation conflict for {row['sample_id']}: {column}")
                        row[column] = normalized
                        row[column.split("_")[0] + "_raw"] = value
            copy = directory / ("annotation_input" + "".join(self.args.annotation.suffixes))
            self.import_local(self.args.annotation, copy, "user-supplied molecular annotation")
            parents = [*parents, copy]
            mapping["annotation"] = {"file": copy.name, "identifier": key}
        path = directory / "clinical.tsv"
        write_tsv(path, rows, CLINICAL_COLUMNS)
        mapping_path = directory / "field_mapping.json"
        atomic_json(mapping_path, mapping)
        urls = sorted({url for p in parents for url in self.manifest["artifacts"][p.relative_to(self.root).as_posix()]["source_urls"]})
        self.record(path, "clinical", urls, parents, samples=len(rows))
        self.record(mapping_path, "field_mapping", urls, parents)
        patient_counts = {}
        for row in rows:
            if row["patient_id"]:
                patient_counts[row["patient_id"]] = patient_counts.get(row["patient_id"], 0) + 1
        audit = {
            "samples": len(rows), "missing_os_time": sum(r["os_time_days"] is None for r in rows),
            "missing_os_event": sum(r["os_event"] is None for r in rows),
            "unknown_idh": sum(r["idh_status"] == "unknown" for r in rows),
            "unknown_mgmt": sum(r["mgmt_status"] == "unknown" for r in rows),
            "clinical_unmatched_or_ambiguous": sum(r["clinical_match"] == "missing" or r["clinical_match"].startswith("ambiguous") for r in rows),
            "survival_unmatched_or_ambiguous": sum(r["survival_match"] == "missing" or r["survival_match"].startswith("ambiguous") for r in rows),
            "os_time_unit": "days", "os_event_coding": {"0": "alive/censored", "1": "dead"},
            "patients_with_multiple_expression_columns": sorted(p for p, count in patient_counts.items() if count > 1),
            "excluded_by_clinical_missingness": 0,
        }
        self.manifest["datasets"].setdefault(directory.name, {}).update({"clinical_audit": audit})
        self.save()
        print(f"Clinical audit {directory.name}: {json.dumps(audit, ensure_ascii=False)}", flush=True)

    def import_local(self, source, destination, url):
        source = source.resolve()
        if source != destination.resolve():
            temporary = destination.with_name(destination.name + ".tmp")
            shutil.copyfile(source, temporary)
            os.replace(temporary, destination)
        self.record(destination, "local_input", [url], origin_path=str(source),
            downloaded_at=None, imported_at=now(), sha256_origin="computed_locally")
        return destination

    def xena(self, cohort):
        directory = self.root / cohort
        directory.mkdir(exist_ok=True)
        files, metadata = {}, {}
        for role in XENA_TEMPLATES:
            url = getattr(self.args, "xena_" + role + "_template").format(cohort=cohort)
            meta_url = url.removesuffix(".gz") + ".json"
            meta_path = directory / f"xena_{role}.json"
            data = self.snapshot(meta_path, meta_url)
            if not isinstance(data, dict) or not data:
                raise ValueError(f"Invalid Xena dataset metadata: {meta_url}")
            metadata[role] = data
            files[role] = self.download(url, directory / f"xena_{role}.tsv.gz")
        self.manifest["datasets"][cohort] = {
            "source": "xena", "status": "processing", "metadata": metadata,
            "expression_scale": "preserved; inspect source metadata", "sample_type_selection": self.args.sample_type}
        self.save()
        samples = self.normalize_expression(files["expression"], directory / "expression.tsv", cohort, "xena")
        self.normalize_clinical(samples, files["clinical"], files["survival"], cohort, "xena", directory)
        self.manifest["datasets"][cohort]["status"] = "complete"
        self.save()

    def gdc(self, cohort):
        directory = self.root / cohort
        directory.mkdir(exist_ok=True)
        status_path = directory / "gdc_status.json"
        self.snapshot(status_path, GDC + "/status")
        files_query = gdc_files_query(cohort, self.args.sample_type)
        metadata_path = directory / "gdc_files.json"
        files = self.snapshot(metadata_path, GDC + "/files", files_query, paginated=True)
        if not files:
            raise ValueError(f"No open-access STAR - Counts files for {cohort}")
        case_query = {"filters": {"op": "in", "content": {"field": "project.project_id", "value": [cohort]}},
                      "expand": "demographic,diagnoses,diagnoses.follow_ups", "format": "JSON", "sort": "case_id:asc"}
        cases_path = directory / "gdc_cases.json"
        cases = self.snapshot(cases_path, GDC + "/cases", case_query, paginated=True)
        cases_by_id = {c["case_id"]: c for c in cases}
        self.manifest["datasets"][cohort] = {"source": "gdc", "status": "processing",
            "expression_scale": self.args.gdc_unit, "sample_type_selection": self.args.sample_type,
            "workflow": "STAR - Counts", "version_file": status_path.name}
        self.save()
        columns, gene_frame, rows, raw_paths, expression_columns = [], None, [], [], []
        values = {"tpm": "tpm_unstranded", "fpkm": "fpkm_unstranded", "counts": "unstranded"}
        for item in sorted(files, key=lambda f: f["file_id"]):
            sample, case_id = gdc_sample(item, self.args.sample_type)
            if sample in columns:
                raise ValueError(f"Multiple GDC expression files for {sample}. Select a frozen file set explicitly")
            raw = self.download(GDC + "/data/" + quote(item["file_id"], safe=""),
                directory / (item["file_id"] + ".tsv"), expected_size=int(item["file_size"]), expected_md5=item["md5sum"])
            raw_paths.append(raw)
            frame = self.table(raw, comment="#")
            required = ["gene_id", "gene_name", values[self.args.gdc_unit]]
            if any(c not in frame.columns for c in required):
                raise ValueError(f"STAR columns absent in {raw.name}: {required}")
            frame = frame.loc[frame["gene_id"].str.match(r"^ENSG\d+(?:\.\d+)?$")].copy()
            if frame.empty or frame["gene_id"].duplicated().any():
                raise ValueError(f"Invalid GDC gene identifiers: {raw.name}")
            frame = frame.set_index("gene_id")
            if gene_frame is None:
                gene_frame = frame[["gene_name"]].copy()
            if set(frame.index) != set(gene_frame.index):
                raise ValueError("GDC gene sets differ. Pin the same workflow/reference release")
            frame = frame.reindex(gene_frame.index)
            if not frame["gene_name"].equals(gene_frame["gene_name"]):
                raise ValueError("GDC gene symbol annotations differ across files")
            numeric = self.pd.to_numeric(frame[values[self.args.gdc_unit]], errors="raise")
            if numeric.isna().any() or not all(math.isfinite(v) and v >= 0 for v in numeric):
                raise ValueError(f"Invalid numeric expression: {raw.name}")
            if self.args.gdc_unit == "counts" and any(v != int(v) for v in numeric):
                raise ValueError(f"Non-integer unstranded counts: {raw.name}")
            expression_columns.append(numeric.rename(sample))
            columns.append(sample)
            if case_id not in cases_by_id:
                raise ValueError(f"Clinical case missing for {sample}: {case_id}")
            rows.append(gdc_clinical(cases_by_id[case_id], sample, cohort))
        expression = directory / "expression.tsv"
        temporary = expression.with_name(expression.name + ".tmp")
        self.pd.concat(expression_columns, axis=1).to_csv(temporary, sep="\t", index_label="gene_id")
        os.replace(temporary, expression)
        genes = directory / "genes.tsv"
        gene_rows = []
        for gene, symbol in gene_frame["gene_name"].items():
            match = ENSEMBL.fullmatch(gene)
            gene_rows.append({"gene_id": gene, "ensembl_id": match[1], "ensembl_version": match[2] or "", "gene_symbol": symbol})
        write_tsv(genes, gene_rows, ["gene_id", "ensembl_id", "ensembl_version", "gene_symbol"])
        self.record(expression, "expression", [GDC + "/files", GDC + "/data/{file_id}"], raw_paths,
            orientation="genes_by_samples", genes=len(gene_frame), samples=len(columns),
            unit=self.args.gdc_unit, transformation="none; STAR summary rows removed")
        self.record(genes, "gene_identifiers", [GDC + "/files"], raw_paths)
        mapping = {"os_event": "demographic.vital_status", "death_time": "demographic.days_to_death",
            "censor_time": "max(diagnoses.days_to_last_follow_up, diagnoses.follow_ups.days_to_follow_up)",
            "age_years": "min(nonnegative diagnoses.age_at_diagnosis) / 365.25",
            "idh_status": "unknown unless supplied through --annotation",
            "mgmt_status": "unknown unless supplied through --annotation",
            "sex": "demographic.gender", "grade": "unique diagnoses.tumor_grade",
            "histology": "unique diagnoses.primary_diagnosis"}
        self.finish_clinical(rows, mapping, directory, [cases_path], "gdc")
        self.manifest["datasets"][cohort]["status"] = "complete"
        self.save()

    def paginate(self, url, query):
        hits, offset, expected_total = [], 0, None
        while True:
            data = self.json_request(url, {**query, "from": offset, "size": 500})["data"]
            page, total = data["hits"], int(data["pagination"]["total"])
            if expected_total is not None and total != expected_total:
                raise ValueError(f"API record total changed during retrieval: {url}")
            expected_total = total
            if not page and offset < total:
                raise ValueError(f"Pagination ended early at {offset}/{total}: {url}")
            hits.extend(page)
            offset += len(page)
            if offset >= total:
                if len(hits) != total:
                    raise ValueError(f"Pagination count mismatch: {url}")
                break
        identifiers = [h.get("file_id", h.get("case_id")) for h in hits]
        if len(identifiers) != len(set(identifiers)):
            raise ValueError(f"Repeated API records during pagination: {url}")
        return hits

    def cgga(self, size):
        cohort = f"CGGA_mRNAseq_{size}"
        directory = self.root / cohort
        directory.mkdir(exist_ok=True)
        paths, missing = {}, []
        for role in ("expression", "clinical"):
            local = getattr(self.args, f"cgga_{size}_{role}")
            url = getattr(self.args, f"cgga_{size}_{role}_url")
            if local:
                paths[role] = self.import_local(local, directory / ("cgga_" + role + "".join(local.suffixes)), url or CGGA)
            elif url:
                suffix = ".tsv.gz" if url.split("?")[0].endswith(".gz") else ".tsv"
                try:
                    paths[role] = self.download(url, directory / ("cgga_" + role + suffix))
                except RuntimeError as exc:
                    print(f"CGGA direct link failed: {exc}. Manual download instructions follow", file=sys.stderr)
                    missing.append(role)
            else:
                missing.append(role)
        if missing:
            message = (f"{cohort}: manual download required for {', '.join(missing)}. Open {CGGA}, select the dataset's expression and clinical links, "
                       f"and supply --cgga-{size}-expression / --cgga-{size}-clinical.")
            print(message, flush=True)
            self.pending.append(message)
            self.manifest["datasets"][cohort] = {"status": "manual_required", "source": "cgga", "source_url": CGGA, "missing": missing}
            self.save()
            return
        self.manifest["datasets"][cohort] = {"status": "processing", "source": "cgga",
            "version": "user supplied; confirm release/date in original download", "expression_scale": "source values preserved"}
        samples = self.normalize_expression(paths["expression"], directory / "expression.tsv", cohort, "cgga")
        self.normalize_clinical(samples, paths["clinical"], None, cohort, "cgga", directory)
        self.manifest["datasets"][cohort]["status"] = "complete"
        self.save()


def gdc_files_query(cohort, sample_type):
    filters = [("cases.project.project_id", [cohort]), ("access", ["open"]),
        ("data_type", ["Gene Expression Quantification"]), ("analysis.workflow_type", ["STAR - Counts"])]
    if sample_type == "primary":
        filters.append(("cases.samples.sample_type", ["Primary Tumor"]))
    return {"filters": {"op": "and", "content": [
        {"op": "in", "content": {"field": field, "value": value}} for field, value in filters]},
        "fields": ",".join(["file_id", "file_name", "file_size", "md5sum", "analysis.workflow_type",
            "associated_entities", "cases.case_id", "cases.submitter_id",
            "cases.samples.submitter_id", "cases.samples.sample_type"]),
        "sort": "file_id:asc", "format": "JSON"}


def gdc_sample(item, sample_type):
    cases = item.get("cases", [])
    if len(cases) != 1:
        raise ValueError(f"Expression file must map to one case: {item['file_id']}")
    entities = {e.get("entity_submitter_id", "") for e in item.get("associated_entities", [])}
    candidates = {s for s in entities if TCGA_BARCODE.fullmatch(s) and len(s) >= 16}
    if not candidates:
        candidates = {s.get("submitter_id", "") for s in cases[0].get("samples", [])}
        candidates = {s for s in candidates if TCGA_BARCODE.fullmatch(s) and len(s) >= 16}
    if len(candidates) != 1:
        raise ValueError(f"Ambiguous file-to-sample mapping for {item['file_id']}: {sorted(candidates)}")
    sample = next(iter(candidates))
    if sample_type == "primary" and tcga_ids(sample)[2] != "01":
        raise ValueError(f"File entity is outside primary-tumor selection: {sample}")
    if sample[:12] != cases[0]["submitter_id"]:
        raise ValueError(f"GDC sample/case barcode mismatch: {sample}")
    return sample, cases[0]["case_id"]


def gdc_clinical(case, sample, cohort):
    demographic = case.get("demographic") or {}
    diagnoses = case.get("diagnoses") or []
    vital = clean(demographic.get("vital_status", ""))
    os_event = event(vital)
    followup = [number(d.get("days_to_last_follow_up", "")) for d in diagnoses]
    followup.extend(number(f.get("days_to_follow_up", "")) for d in diagnoses for f in (d.get("follow_ups") or []))
    followup = [v for v in followup if v is not None]
    age = [number(d.get("age_at_diagnosis", "")) for d in diagnoses]
    age = [v for v in age if v is not None]
    os_time = None
    if os_event == 1:
        os_time = number(demographic.get("days_to_death", ""))
    elif os_event == 0 and followup:
        os_time = max(followup)
    row = {c: "" for c in CLINICAL_COLUMNS}
    barcode, patient, code = tcga_ids(sample)
    row.update(cohort=cohort, source="gdc", sample_id=sample, sample_barcode=barcode, patient_id=patient,
        sample_type_code=code, os_time_days=os_time, os_event=os_event, idh_status="unknown", mgmt_status="unknown",
        age_years=min(age) / 365.25 if age else "", sex=clean(demographic.get("gender", "")),
        clinical_match="case_id", survival_match="case_id", os_event_raw=vital,
        os_time_raw=str(os_time) if os_time is not None else "")
    for field, target in (("tumor_grade", "grade"), ("primary_diagnosis", "histology")):
        values = {clean(d.get(field, "")) for d in diagnoses} - {""}
        row[target] = next(iter(values)) if len(values) == 1 else ""
    return row


def parser():
    result = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    result.add_argument("--source", choices=("xena", "gdc"), default="xena")
    result.add_argument("--outdir", type=Path, default=DEFAULT_OUTDIR)
    result.add_argument("--cohorts", choices=PROJECTS, nargs="+", default=list(PROJECTS))
    mode = result.add_mutually_exclusive_group()
    mode.add_argument("--dry-run", action="store_true", help="Print offline plan without network/file writes (default)")
    mode.add_argument("--execute", action="store_true", help="Download/import and normalize data")
    result.add_argument("--sample-type", choices=("primary", "all"), default="primary")
    result.add_argument("--retries", type=int, default=4, help="Additional attempts per request/file")
    result.add_argument("--timeout", type=int, default=120, help="Read timeout in seconds")
    result.add_argument("--chunksize", type=int, default=500)
    result.add_argument("--annotation", type=Path, help="Local TSV/CSV with one ID column and IDH/MGMT annotation")
    result.add_argument("--gdc-unit", choices=("tpm", "fpkm", "counts"), default="tpm")
    result.add_argument("--skip-tcga", action="store_true", help="Select CGGA import/download only")
    result.add_argument("--skip-cgga", action="store_true", help="Select TCGA acquisition only")
    for role, template in XENA_TEMPLATES.items():
        result.add_argument("--xena-" + role + "-template", default=template, help="Official gzip TSV URL template containing {cohort}")
    for size in (693, 325):
        for role in ("expression", "clinical"):
            result.add_argument(f"--cgga-{size}-{role}", type=Path, help="Manually downloaded TSV or TSV.gz")
            result.add_argument(f"--cgga-{size}-{role}-url", help="Direct file URL copied from official portal")
    return result


def plan(args):
    datasets = []
    for cohort in (() if args.skip_tcga else dict.fromkeys(args.cohorts)):
        if args.source == "xena":
            files = []
            for role in XENA_TEMPLATES:
                url = getattr(args, "xena_" + role + "_template").format(cohort=cohort)
                files.extend([{"role": role, "url": url}, {"role": role + "_metadata", "url": url.removesuffix(".gz") + ".json"}])
            datasets.append({"cohort": cohort, "files": files, "live_url_status": "unverified"})
        else:
            datasets.append({"cohort": cohort, "file_search_url": GDC + "/files", "query": gdc_files_query(cohort, args.sample_type),
                "case_search_url": GDC + "/cases", "version_url": GDC + "/status",
                "file_url_template": GDC + "/data/{file_id}", "unit": args.gdc_unit})
    if not args.skip_cgga:
        for size in (693, 325):
            inputs = {role: {"local": str(getattr(args, f"cgga_{size}_{role}") or ""),
                "url": getattr(args, f"cgga_{size}_{role}_url") or ""} for role in ("expression", "clinical")}
            datasets.append({"cohort": f"CGGA_mRNAseq_{size}", "official_page": CGGA, "inputs": inputs,
                "manual_steps": f"Open CGGA > Download > mRNAseq_{size}; review displayed terms; download expression and matching clinical TSV; "
                                f"pass --cgga-{size}-expression and --cgga-{size}-clinical"})
    return {"mode": "dry-run", "network_requests": 0, "filesystem_writes": 0,
        "outdir": str(args.outdir.resolve()), "sample_type": args.sample_type, "datasets": datasets,
        "outputs_per_complete_dataset": ["expression.tsv", "genes.tsv", "clinical.tsv", "field_mapping.json"],
        "manifest": "manifest.json", "runtime_requirements": "Python 3.12 + requests + pandas"}


def main(argv=None):
    arg_parser = parser()
    args = arg_parser.parse_args(argv)
    if args.retries < 0 or args.timeout <= 0 or args.chunksize <= 0:
        arg_parser.error("retries must be >= 0; timeout and chunksize must be > 0")
    if args.skip_tcga and args.skip_cgga:
        arg_parser.error("Select at least one dataset group")
    if not args.execute:
        print(json.dumps(plan(args), ensure_ascii=False, indent=2))
        return 0
    args.cohorts = [] if args.skip_tcga else list(dict.fromkeys(args.cohorts))
    args.outdir.mkdir(parents=True, exist_ok=True)
    lock = args.outdir / ".fetch.lock"
    try:
        descriptor = os.open(lock, os.O_CREAT | os.O_EXCL | os.O_WRONLY)
    except FileExistsError:
        print(f"Active or interrupted run lock: {lock}. Check the recorded PID before removing a stale lock", file=sys.stderr)
        return 1
    run = None
    try:
        with os.fdopen(descriptor, "w", encoding="utf-8") as handle:
            handle.write(f"pid={os.getpid()}\nstarted_at={now()}\n")
        run = Run(args)
        run.save()
        failures = []
        for cohort in args.cohorts:
            try:
                getattr(run, args.source)(cohort)
            except Exception as exc:
                failures.append(f"{cohort}: {type(exc).__name__}: {exc}")
                run.manifest["datasets"][cohort] = {"source": args.source, "status": "failed", "error": failures[-1]}
                run.save()
                print(failures[-1], file=sys.stderr)
        if not args.skip_cgga:
            for size in (693, 325):
                try:
                    run.cgga(size)
                except Exception as exc:
                    message = f"CGGA_mRNAseq_{size}: {type(exc).__name__}: {exc}"
                    failures.append(message)
                    run.manifest["datasets"][f"CGGA_mRNAseq_{size}"] = {"source": "cgga", "status": "failed", "error": message}
                    run.save()
                    print(message, file=sys.stderr)
        run.manifest.update(status="failed" if failures else ("manual_required" if run.pending else "complete"),
            errors=failures, pending=run.pending)
        run.save()
        return 1 if failures else (2 if run.pending else 0)
    except Exception as exc:
        if run:
            run.manifest.update(status="failed", last_error=f"{type(exc).__name__}: {exc}")
            run.save()
        print(f"{type(exc).__name__}: {exc}", file=sys.stderr)
        return 1
    finally:
        if run:
            run.session.close()
        lock.unlink(missing_ok=True)


if __name__ == "__main__":
    raise SystemExit(main())
