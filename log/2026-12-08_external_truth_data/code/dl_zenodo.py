#!/usr/bin/env python3
"""从 Zenodo 记录下载指定文件，按 Zenodo 给出的 md5 校验；已存在且校验通过的跳过。
用法: dl_zenodo.py <record_id> <outdir> <file1> [file2 ...]"""
import sys, json, hashlib, os, subprocess, urllib.request
rec, outdir, want = sys.argv[1], sys.argv[2], sys.argv[3:]
meta = json.load(urllib.request.urlopen(f"https://zenodo.org/api/records/{rec}", timeout=60))
files = {f["key"]: f for f in meta["files"]}
def md5(p):
    h = hashlib.md5()
    with open(p, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 24), b""): h.update(b)
    return h.hexdigest()
bad = 0
for k in want:
    if k not in files: print("MISSING_IN_RECORD", k, flush=True); bad += 1; continue
    f = files[k]; dst = os.path.join(outdir, k); exp = f["checksum"].split(":")[-1]
    if os.path.exists(dst) and os.path.getsize(dst) == f["size"] and md5(dst) == exp:
        print("OK_EXISTS", k, flush=True); continue
    url = f"https://zenodo.org/api/records/{rec}/files/{k}/content"
    r = subprocess.run(["curl", "-sS", "-L", "--retry", "5", "--retry-delay", "20", "-C", "-", "-o", dst, url])
    ok = r.returncode == 0 and os.path.getsize(dst) == f["size"] and md5(dst) == exp
    print("OK" if ok else "FAIL", k, f["size"], flush=True); bad += (not ok)
sys.exit(1 if bad else 0)
