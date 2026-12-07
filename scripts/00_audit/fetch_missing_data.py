# -*- coding: utf-8 -*-
"""阶段 1 缺数据下载：GSE131928 TPM + xlsx、GSE84465 处理矩阵。
断点续传（.part）+ 代理 + SHA256 + manifest 追加。
"""
import hashlib
import json
import os
import time

import requests

BASE = r"E:\glioma_pdt_analysis\01_data\downloads"
MAN = r"E:\glioma_pdt_analysis\01_data\downloads_manifest.json"
PROXY = {"http": "http://127.0.0.1:7897", "https": "http://127.0.0.1:7897"}

FILES = [
    ("GSE84465_GBM_All_data.csv.gz",
     "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE84nnn/GSE84465/suppl/GSE84465_GBM_All_data.csv.gz"),
    ("GSM3828672_Smartseq2_GBM_IDHwt_processed_TPM.tsv.gz",
     "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM3828nnn/GSM3828672/suppl/GSM3828672_Smartseq2_GBM_IDHwt_processed_TPM.tsv.gz"),
    ("GSM3828673_10X_GBM_IDHwt_processed_TPM.tsv.gz",
     "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM3828nnn/GSM3828673/suppl/GSM3828673_10X_GBM_IDHwt_processed_TPM.tsv.gz"),
    ("GSE131928_single_cells_tumor_name_and_adult_or_peidatric.xlsx",
     "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE131nnn/GSE131928/suppl/GSE131928_single_cells_tumor_name_and_adult_or_peidatric.xlsx"),
]


def log(msg):
    line = "[%s] %s" % (time.strftime("%H:%M:%S"), msg)
    print(line, flush=True)


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        while True:
            b = fh.read(1 << 22)
            if not b:
                break
            h.update(b)
    return h.hexdigest()


def download(name, url):
    os.makedirs(BASE, exist_ok=True)
    dest = os.path.join(BASE, name)
    part = dest + ".part"
    for attempt in range(1, 61):
        have = os.path.getsize(part) if os.path.exists(part) else 0
        headers = {"Range": "bytes=%d-" % have} if have else {}
        try:
            with requests.get(url, headers=headers, proxies=PROXY, stream=True, timeout=120) as r:
                if r.status_code == 416:
                    os.replace(part, dest)
                    return dest
                r.raise_for_status()
                mode = "ab" if have else "wb"
                with open(part, mode) as fh:
                    for chunk in r.iter_content(1 << 20):
                        if chunk:
                            fh.write(chunk)
            size = os.path.getsize(part)
            total = None
            with requests.head(url, proxies=PROXY, timeout=60, allow_redirects=True) as hr:
                if "Content-Length" in hr.headers:
                    total = int(hr.headers["Content-Length"])
            log("%s: %.1f MB%s" % (name, size / 1e6, "" if total is None else " / %.1f MB" % (total / 1e6)))
            if total is None or size >= total:
                os.replace(part, dest)
                return dest
        except Exception as exc:  # noqa: BLE001
            log("%s attempt %d failed: %s" % (name, attempt, str(exc)[:120]))
            time.sleep(5 * min(attempt, 6))
    return None


def main():
    manifest = []
    if os.path.exists(MAN):
        try:
            manifest = json.load(open(MAN, encoding="utf-8"))
        except Exception:  # noqa: BLE001
            manifest = []
    done_names = {m["file"] for m in manifest}
    for name, url in FILES:
        if name in done_names and os.path.exists(os.path.join(BASE, name)):
            log("skip existing " + name)
            continue
        dest = download(name, url)
        if dest:
            entry = {"file": name, "url": url, "size_bytes": os.path.getsize(dest), "sha256": sha256(dest)}
            manifest = [m for m in manifest if m["file"] != name] + [entry]
            json.dump(manifest, open(MAN, "w", encoding="utf-8"), ensure_ascii=False, indent=1)
            log("DONE %s %s" % (name, entry["sha256"][:16]))
    log("manifest:", MAN)


if __name__ == "__main__":
    main()

