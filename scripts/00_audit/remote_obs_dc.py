# -*- coding: utf-8 -*-
"""远程读取 CELLxGENE h5ad 的 obs 元数据（不下载整个文件），统计人胶质瘤数据中的 DC 细胞数。

用法：python remote_obs_dc.py <url> <label> [out_json]
依赖：h5py, requests, numpy
网络：通过环境变量 HTTP(S)_PROXY 走本地代理。
"""
import io
import json
import os
import sys
import time
import collections

import h5py
import numpy as np
import requests

PROXIES = {
    "http": os.environ.get("HTTP_PROXY") or os.environ.get("http_proxy") or "http://127.0.0.1:7897",
    "https": os.environ.get("HTTPS_PROXY") or os.environ.get("https_proxy") or "http://127.0.0.1:7897",
}


class RemoteFile(io.RawIOBase):
    """极简 HTTP Range 随机读文件对象，供 h5py 使用。"""

    def __init__(self, url, chunk_size=1 << 20):
        super().__init__()
        self.url = url
        self.pos = 0
        self.session = requests.Session()
        self.session.proxies.update(PROXIES)
        self.session.headers.update({"Range": "bytes=0-0"})
        r = self.session.get(url, headers={"Range": "bytes=0-0"}, timeout=60)
        r.raise_for_status()
        cr = r.headers.get("Content-Range", "")
        self.size = int(cr.split("/")[-1]) if "/" in cr else int(r.headers.get("Content-Length", 0))
        self.n_requests = 0
        self.bytes_read = 0

    def readable(self):
        return True

    def seekable(self):
        return True

    def tell(self):
        return self.pos

    def seek(self, offset, whence=0):
        if whence == 0:
            self.pos = offset
        elif whence == 1:
            self.pos += offset
        else:
            self.pos = self.size + offset
        return self.pos

    def read(self, n=-1):
        if n is None or n < 0:
            n = self.size - self.pos
        if n <= 0 or self.pos >= self.size:
            return b""
        end = min(self.pos + n, self.size) - 1
        r = self.session.get(self.url, headers={"Range": "bytes=%d-%d" % (self.pos, end)}, timeout=120)
        r.raise_for_status()
        data = r.content
        self.pos += len(data)
        self.n_requests += 1
        self.bytes_read += len(data)
        return data


def read_categorical(obs, key):
    """返回 categories 列表和 codes 数组。"""
    node = obs[key]
    if isinstance(node, h5py.Group):
        cats = node["categories"][:]
        codes = node["codes"][:]
    else:
        # 非 categorical 的字符串/数值列
        arr = node[:]
        if arr.dtype.kind in ("S", "O"):
            vals = [x.decode() if isinstance(x, bytes) else str(x) for x in arr]
            cats = sorted(set(vals))
            lut = {c: i for i, c in enumerate(cats)}
            codes = np.array([lut[v] for v in vals], dtype=np.int32)
        else:
            return None, arr
    cats = [c.decode() if isinstance(c, bytes) else str(c) for c in cats]
    return cats, codes


def main():
    url = sys.argv[1]
    label = sys.argv[2]
    out = sys.argv[3] if len(sys.argv) > 3 else None
    t0 = time.time()
    print("[%s] open remote h5ad: %s" % (label, url))
    rf = RemoteFile(url)
    print(" size = %.2f GB" % (rf.size / 1e9))
    with h5py.File(rf, "r") as h:
        print(" top-level keys:", list(h.keys()))
        obs = h["obs"]
        keys = list(obs.keys())
        print(" obs columns (%d): %s" % (len(keys), keys))
        n_obs = len(obs[keys[0]])
        result = {"label": label, "url": url, "n_obs": int(n_obs), "columns": {}}
        for key in keys:
            try:
                cats, codes = read_categorical(obs, key)
            except Exception as exc:  # noqa: BLE001
                print("  skip %s: %s" % (key, exc))
                continue
            if cats is None:
                continue
            counts = collections.Counter(codes.tolist())
            dist = {str(cats[i]): int(v) for i, v in counts.most_common()}
            result["columns"][key] = {"n_categories": len(cats), "top": dict(list(dist.items())[:30])}
            print("  %-14s cats=%-4d top=%s" % (key, len(cats), dict(list(dist.items())[:8])))
        # DC 专项统计
        if "cell_type" in obs:
            cats, codes = read_categorical(obs, "cell_type")
            dc_idx = [i for i, c in enumerate(cats) if "dendritic" in c.lower()]
            n_dc = int(sum(1 for c in codes if int(c) in dc_idx))
            result["dc"] = {"labels": [cats[i] for i in dc_idx], "n_dc": n_dc,
                            "pct": round(100.0 * n_dc / n_obs, 3) if n_obs else 0}
            print("  DC labels=%s n=%d (%.3f%%)" % ([cats[i] for i in dc_idx], n_dc, result["dc"]["pct"]))
            # 供体与疾病覆盖
            for key in ("donor_id", "disease", "tissue", "assay"):
                if key not in obs:
                    continue
                c2, k2 = read_categorical(obs, key)
                if c2 is None:
                    continue
                per = collections.Counter()
                for d, cc in zip(k2.tolist(), codes.tolist()):
                    if int(cc) in dc_idx:
                        per[c2[int(d)]] += 1
                result["dc"]["by_" + key] = dict(sorted(per.items(), key=lambda kv: -kv[1]))
                print("  DC by %s: %s" % (key, result["dc"]["by_" + key]))
        result["n_requests"] = rf.n_requests
        result["bytes_read"] = rf.bytes_read
        result["seconds"] = round(time.time() - t0, 1)
    print(" done in %.1fs, %d requests, %.1f MB read" % (result["seconds"], rf.n_requests, rf.bytes_read / 1e6))
    if out:
        with open(out, "w", encoding="utf-8") as fh:
            json.dump(result, fh, ensure_ascii=False, indent=1)
        print(" written", out)


if __name__ == "__main__":
    main()
