"""Download GeneLab unnormalized counts plus sample/ISA metadata for given OSD studies.
Usage: python fetch_counts.py OUTDIR OSD_NUM [...]"""
import json, os, subprocess, sys
BASE = "https://osdr.nasa.gov"
for num in sys.argv[2:]:
    r = subprocess.run(["curl", "-s", "-m", "60", f"{BASE}/osdr/data/osd/files/{num}"], capture_output=True, text=True).stdout
    fs = [f for v in json.loads(r)["studies"].values() for f in v["study_files"]]
    want = [f for f in fs if ("Unnormalized_Counts" in f["file_name"] and "RSEM" not in f["file_name"])
            or "SampleTable" in f["file_name"] or f["file_name"].endswith("ISA.zip") or "metadata" in f["file_name"].lower() and f["file_name"].endswith(".zip")]
    for f in want:
        dest = os.path.join(sys.argv[1], f"OSD-{num}__{f['file_name']}")
        subprocess.run(["curl", "-s", "-L", "-m", "600", "-o", dest, BASE + f["remote_url"]])
        print(dest, os.path.getsize(dest), flush=True)
