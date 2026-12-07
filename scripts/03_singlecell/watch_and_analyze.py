# -*- coding: utf-8 -*-
"""等待成人 Diffuse atlas 下载完成后自动运行分析。"""
import os
import subprocess
import sys
import time

BASE = r"E:\glioma_pdt_analysis"
TARGET = BASE + r"\01_data\cellxgene\diffuse_atlas.h5ad"
PART = TARGET + ".part"
EXPECTED = 7253526062
PY = BASE + r"\.venv\Scripts\python.exe"
ANALYZE = BASE + r"\03_scripts\03_singlecell\adult_atlas_analysis.py"
LOG = BASE + r"\04_results\logs\watch_and_analyze.log"


def log(msg):
    line = "[%s] %s" % (time.strftime("%Y-%m-%d %H:%M:%S"), msg)
    with open(LOG, "a", encoding="utf-8") as fh:
        fh.write(line + "\n")
    print(line, flush=True)


def main():
    deadline = time.time() + 6 * 3600
    while time.time() < deadline:
        if os.path.exists(TARGET) and os.path.getsize(TARGET) == EXPECTED:
            log("target complete, run analysis")
            r = subprocess.run([PY, ANALYZE], capture_output=True, text=True)
            log("analysis exit=%d" % r.returncode)
            log("stdout tail: %s" % (r.stdout or "")[-1500:])
            log("stderr tail: %s" % (r.stderr or "")[-1500:])
            return 0
        size = os.path.getsize(PART) if os.path.exists(PART) else 0
        log("waiting, %.0f MB / %.0f MB" % (size / 1e6, EXPECTED / 1e6))
        time.sleep(120)
    log("timeout")
    return 1


if __name__ == "__main__":
    sys.exit(main())
