"""Parse the PNNL county climate-zone table (Building America + IECC 2021) into a CSV.
Input : data/raw/pnnl_climate_zones_2021.pdf  (PNNL-32722, OSTI 1893981)
Output: data/derived/climate/county_climate_zones_2021.csv  state, county, ba_zone, iecc_zone, moisture, iecc_code
Needs pdftotext (poppler). Rows that wrap over two lines in the PDF (a few Alaska
boroughs, District of Columbia) are added by hand below."""
import re, subprocess, csv, os
root = os.path.expanduser("~/Downloads/AirGradient")
if not os.path.exists(root): root = os.path.expanduser("~/mnt/AirGradient")
txt = subprocess.run(["pdftotext", "-layout", f"{root}/data/raw/pnnl_climate_zones_2021.pdf", "-"],
                     capture_output=True, text=True).stdout.replace("‐", "-")
ba = r"((?i:Hot-Humid|Mixed-Humid|Hot-Dry|Mixed-Dry|Very Cold|Cold|Subarctic|Marine))"
# counties whose zone changed in 2021 are printed old\u2192new (e.g. 6\u21925, Very Cold\u2192Marine): keep the new value
A = "\u2192"
pat = re.compile(r"\b([A-Z]{2})\s+([A-Za-z.'(),\- ]+?)\s{2,}" + ba + "(?:" + A + ba + r")?\s+([1-8])(?:" + A + r"([1-8]))?\s+(A|B|C|NONE)(?:" + A + r"(A|B|C|NONE))?\b")
rows = {}
STATES = set("AL AK AZ AR CA CO CT DE DC FL GA HI ID IL IN IA KS KY LA ME MD MA MI MN MS MO MT NE NV NH NJ NM NY NC ND OH OK OR PA RI SC SD TN TX UT VT VA WA WV WI WY".split())
for line in txt.splitlines():
    if "Previous" in line or "Updated" in line: continue
    for m in pat.finditer(line):
        st, cty, bz0, bz1, z0, z1, mo0, mo1 = m.groups()
        bz, z, mo = bz1 or bz0, z1 or z0, mo1 or mo0
        if st not in STATES: continue
        rows[(st, cty.strip())] = ("-".join(w.capitalize() for w in bz.split("-")).replace("Very cold", "Very Cold"), z, "" if mo == "NONE" else mo)
rows.pop(("DC", "District of"), None)
rows[("DC", "District of Columbia")] = ("Mixed-Humid", "4", "A")
out = f"{root}/data/derived/climate"; os.makedirs(out, exist_ok=True)
with open(f"{out}/county_climate_zones_2021.csv", "w", newline="") as f:
    w = csv.writer(f); w.writerow(["state", "county", "ba_zone", "iecc_zone", "moisture", "iecc_code"])
    for (st, cty), (bz, z, mo) in sorted(rows.items()):
        w.writerow([st, cty, bz, z, mo, z + mo])
print(len(rows), "counties;", len({k[0] for k in rows}), "states")
