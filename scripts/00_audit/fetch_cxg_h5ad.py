# -*- coding: utf-8 -*-
"""断点续传下载 CELLxGENE h5ad（单连接，走本地代理 127.0.0.1:7897）。

用法: python fetch_cxg_h5ad.py <url> <out_file>
存在 .part 文件时自动续传；完成后校验大小与 HDF5 魔数。
"""
import os
import shutil
import subprocess
import sys
import time

PROXY = "http://127.0.0.1:7897"
CURL = r"C:\Windows\system32\curl.exe"


def log(msg):
    print("[%s] %s" % (time.strftime("%H:%M:%S"), msg), flush=True)


def main():
    url, out = sys.argv[1], sys.argv[2]
    part = out + ".part"
    os.makedirs(os.path.dirname(out), exist_ok=True)
    for attempt in range(1, 200):
        have = os.path.getsize(part) if os.path.exists(part) else 0
        cmd = [CURL, "-sS", "--ssl-no-revoke", "--proxy", PROXY,
               "-C", "-" if have else "0", "-o", part,
               "--max-time", "7200", "-w", "%{http_code} %{size_download}\n", url]
        log("attempt %d, have=%.1f MB" % (attempt, have / 1e6))
        r = subprocess.run(cmd, capture_output=True, text=True)
        if r.returncode != 0:
            log("curl exit %d: %s" % (r.returncode, (r.stderr or "")[:200]))
        now = os.path.getsize(part) if os.path.exists(part) else 0
        log("now=%.1f MB delta=%.1f MB" % (now / 1e6, (now - have) / 1e6))
        # 取远端总大小
        head = subprocess.run([CURL, "-sS", "--ssl-no-revoke", "--proxy", PROXY, "-I", url],
                              capture_output=True, text=True)
        total = None
        for line in head.stdout.splitlines():
            if line.lower().startswith("content-length:"):
                total = int(line.split(":")[1].strip())
        log("remote total: %s" % total)
        if total and now == total:
            shutil.move(part, out)
            with open(out, "rb") as fh:
                magic = fh.read(8).hex()
            log("DONE size=%d magic=%s" % (now, magic))
            return 0
        if now == have:
            log("no progress, backoff 30s")
            time.sleep(30)
        else:
            time.sleep(3)
    return 1


if __name__ == "__main__":
    sys.exit(main())
