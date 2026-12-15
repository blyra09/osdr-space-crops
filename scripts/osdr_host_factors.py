"""Summarise host factors (strain, sex, age at launch, duration factors) per OSDR study from the
ISA sample characteristics in the OSDR metadata API. Usage: python osdr_host_factors.py 25 47 ..."""
import collections, json, subprocess, sys
rows = []
for n in sys.argv[1:]:
    d = json.loads(subprocess.run(["curl", "-s", "-m", "60", f"https://osdr.nasa.gov/osdr/data/osd/meta/{n}"],
                                  capture_output=True, text=True).stdout)
    s = d["study"][f"OSD-{n}"]["studies"][0]
    cat = {c["@id"]: c["characteristicType"]["annotationValue"] for c in s.get("characteristicCategories", [])}
    ch = collections.defaultdict(set)
    for smp in s["materials"].get("samples", []) + s["materials"].get("sources", []):
        for c in smp.get("characteristics", []):
            name = cat.get(c.get("category", {}).get("@id", ""), "")
            v = c.get("value"); v = v.get("annotationValue") if isinstance(v, dict) else v
            if name: ch[name].add(str(v))
    com = {c["name"]: c["value"] for c in s["comments"]}
    pick = lambda k: "/".join(sorted(ch.get(k, []))) or "?"
    rows.append({"study": f"OSD-{n}", "mission": com.get("Mission Name", ""), "project": com.get("Project Identifier", ""),
                 "strain": pick("Strain"), "sex": pick("Sex"), "age_at_launch": pick("Age at Launch"),
                 "mission_start": com.get("Mission Start", ""), "mission_end": com.get("Mission End", "")})
import pandas as pd
df = pd.DataFrame(rows); print(df.to_string(index=False)); df.to_csv(sys.stdout if False else "/home/claude/nasa/results/liver_host_factors.csv", index=False)
