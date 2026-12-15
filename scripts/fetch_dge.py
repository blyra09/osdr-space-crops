"""Download GeneLab DGE, contrasts and sample tables for a list of OSD studies.

Usage: python fetch_dge.py OUTDIR OSD_NUM [OSD_NUM ...]
Prefers the standard GLbulkRNAseq DGE file; falls back to any differential_expression csv.
"""
import json, os, subprocess, sys
from concurrent.futures import ThreadPoolExecutor

BASE = "https://osdr.nasa.gov"

def files_for(num):
    r = subprocess.run(["curl", "-s", "-m", "60", f"{BASE}/osdr/data/osd/files/{num}"],
                       capture_output=True, text=True).stdout
    return [f for v in json.loads(r)["studies"].values() for f in v["study_files"]]

def pick(fs):
    want = []
    dge = [f for f in fs if "differential_expression" in f["file_name"] and f["file_name"].endswith(".csv")]
    std = [f for f in dge if "rRNArm" not in f["file_name"]]
    if std or dge:
        want.append((std or dge)[0])
    for key in ("contrasts", "SampleTable"):
        c = [f for f in fs if key in f["file_name"] and f["file_name"].endswith(".csv") and "rRNArm" not in f["file_name"]]
        if c:
            want.append(c[0])
    return want

def fetch(args):
    outdir, num = args
    got = []
    for f in pick(files_for(num)):
        dest = os.path.join(outdir, f"OSD-{num}__{f['file_name']}")
        if not os.path.exists(dest):
            subprocess.run(["curl", "-s", "-L", "-m", "900", "-o", dest, BASE + f["remote_url"]])
        got.append((f["file_name"], os.path.getsize(dest)))
    return num, got

if __name__ == "__main__":
    outdir = sys.argv[1]
    nums = sys.argv[2:]
    with ThreadPoolExecutor(4) as ex:
        for num, got in ex.map(fetch, [(outdir, n) for n in nums]):
            print(f"OSD-{num}", got, flush=True)
