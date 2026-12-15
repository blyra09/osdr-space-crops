"""Build OSDR dataset citations in the format of the OSDR FAQ example (OSD-580):
Authors. Title. NASA Open Science Data Repository, Version N. http://doi.org/<DOI>
Authors = the study's listed people, in OSDR order. Usage: python osdr_citations.py 37 38 ..."""
import json, subprocess, sys
for n in sys.argv[1:]:
    d = json.loads(subprocess.run(["curl", "-s", "-m", "60", f"https://osdr.nasa.gov/osdr/data/osd/meta/{n}"],
                                  capture_output=True, text=True).stdout)
    k = f"OSD-{n}"; top = d["study"][k]; s = top["studies"][0]
    doi = next((c["value"] for c in s["comments"] if c["name"] == "DOI"), "")
    names = []
    for p in s.get("people", []):
        ini = "".join(x[0] for x in (p.get("firstName", "") + " " + p.get("midInitials", "")).replace(".", " ").split() if x)
        if p.get("lastName"): names.append(f"{p['lastName'].strip()} {ini}")
    au = ", ".join(names[:6]) + (", et al." if len(names) > 6 else "")
    print(f"{au}. {s['title'].strip()} ({k}). NASA Open Science Data Repository, Version {top.get('version','')}. http://doi.org/{doi}")
