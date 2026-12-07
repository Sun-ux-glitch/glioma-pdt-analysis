# -*- coding: utf-8 -*-
"""环境冒烟测试：导入核心包并记录版本，输出 04_results/logs/env_smoke.json。"""
import importlib
import json
import platform

MODULES = [
    "scanpy", "anndata", "h5py", "numpy", "pandas", "scipy",
    "pydeseq2", "statsmodels", "gseapy", "decoupler",
    "sklearn", "sksurv", "matplotlib", "seaborn", "polars",
    "harmonypy", "leidenalg", "igraph", "squidpy", "openpyxl",
]

OUT = r"E:\glioma_pdt_analysis\04_results\logs\env_smoke.json"


def main():
    result = {"python": platform.python_version(), "platform": platform.platform(), "modules": {}}
    for m in MODULES:
        try:
            mod = importlib.import_module(m)
            result["modules"][m] = {"status": "ok", "version": getattr(mod, "__version__", "")}
        except Exception as exc:  # noqa: BLE001
            result["modules"][m] = {"status": "fail", "error": "%s: %s" % (type(exc).__name__, str(exc)[:120])}
        print("%-12s %s" % (m, result["modules"][m].get("version", "FAIL")), flush=True)
    with open(OUT, "w", encoding="utf-8") as fh:
        json.dump(result, fh, ensure_ascii=False, indent=1)
    print("written", OUT)
    return 0 if all(v["status"] == "ok" for v in result["modules"].values()) else 1


if __name__ == "__main__":
    raise SystemExit(main())
