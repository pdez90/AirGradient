# =============================================================================
# The VOC index on wildfire smoke days
#
# Smoke carries volatile organic compounds as well as particles. AirGradient monitors
# report a Sensirion SGP41 VOC index. Like the NOx index it is not a concentration: it
# compares the sensor signal with its own average over roughly the past day and sits at
# 100 when conditions are normal. A daily average therefore stays close to 100 by design,
# and a rise shows up as short peaks, mostly when smoke first arrives.
#
# Homes and days: indoor homes and smoke classes from script 21 (smoke_global/indoor_site_day):
#   0 no smoke, 1 plume or fire but no ground-level rise, 2-4 surface smoke (+5-15, +15-35,
#   +35 or more ug/m3), 5 a rise of 15 or more with no plume or fire.
# Daily VOC metrics from the hourly index (local standard time, >= 18 hours):
#   daily maximum, hours at or above 200 and 300, and the daily mean.
# Comparisons (within each home, against its smoke-free days in the same calendar month):
#   A. by smoke class and region, medians per home then across homes
#   B. the first days of a smoke episode (day 0 = first surface-smoke day after >= 2
#      smoke-free days), days -2 to +4, to show the index adapting
#   C. whether homes with a larger VOC rise also had a larger indoor PM2.5 rise (Spearman)
#
# Inputs : data/parquet/hourly_*.parquet, ag_sites.csv, smoke_global/indoor_site_day.csv.gz
# Outputs: data/derived/voc_smoke/{home_day_voc.parquet, by_class.csv, episode.csv}
# Run    : python3 R/31_voc_smoke.py   (duckdb, pandas, numpy)
# =============================================================================
import os, warnings
import duckdb, numpy as np, pandas as pd
warnings.filterwarnings("ignore")

ROOT = os.path.expanduser(os.environ.get("AG_ROOT", "~/Downloads/AirGradient"))
RDIR = os.path.join(ROOT, "data", "derived")
ODIR = os.path.join(RDIR, "voc_smoke"); os.makedirs(ODIR, exist_ok=True)
PQ = os.path.join(ROOT, "data", "parquet", "hourly_*.parquet")
pd.set_option("display.width", 220); pd.set_option("display.max_columns", 30)

sd = pd.read_csv(os.path.join(RDIR, "smoke_global", "indoor_site_day.csv.gz"),
                 usecols=["location_id", "rgroup", "date", "class", "in_anom", "out_anom"])
sd["date"] = pd.to_datetime(sd["date"]).dt.date; sd["k"] = sd["class"].str[0]
sites = pd.read_csv(os.path.join(RDIR, "ag_sites.csv"))[["location_id", "lon"]]
homes = sites[sites.location_id.isin(sd.location_id.unique())]

vfile = os.path.join(ODIR, "home_day_voc.parquet")
con = duckdb.connect(); con.execute("SET TimeZone = 'UTC'")
if not os.path.exists(vfile) or os.environ.get("REBUILD"):
    con.register("homes", homes)
    con.execute(f"""COPY (
      WITH x AS (SELECT p.location_id, p.utc_time + to_hours(CAST(round(h.lon / 15) AS INTEGER)) AS lt, p.tvoc_index AS v
                 FROM read_parquet('{PQ}') p JOIN homes h USING (location_id)
                 WHERE p.tvoc_index BETWEEN 1 AND 500)
      SELECT location_id, CAST(lt AS DATE) AS date, count(v) AS n,
        max(v) AS voc_max, avg(v) AS voc_mean,
        count(*) FILTER (WHERE v >= 200) AS h200, count(*) FILTER (WHERE v >= 300) AS h300
      FROM x GROUP BY 1, 2 HAVING count(v) >= 18) TO '{vfile}' (FORMAT parquet)""")
v = con.execute(f"SELECT * FROM read_parquet('{vfile}')").df(); v["date"] = pd.to_datetime(v["date"]).dt.date
d = sd.merge(v, on=["location_id", "date"])
d["mon"] = pd.to_datetime(d["date"]).dt.month
print(f"Indoor home-days with smoke class and VOC index: {len(d):,} in {d.location_id.nunique():,} homes\n", flush=True)

# baseline: the same home's smoke-free days in the same calendar month (>= 5 days)
base = d[d.k == "0"].groupby(["location_id", "mon"]).agg(n0=("voc_max", "size"), b_max=("voc_max", "median"),
        b_mean=("voc_mean", "median"), b200=("h200", "mean"), b300=("h300", "mean")).reset_index()
base = base[base.n0 >= 5]
x = d.merge(base, on=["location_id", "mon"])
x["d_max"], x["d_mean"] = x.voc_max - x.b_max, x.voc_mean - x.b_mean
x["d200"], x["d300"] = x.h200 - x.b200, x.h300 - x.b300

# ---- A. by smoke class and region ---------------------------------------------------------------
lab = {"1": "1 plume/fire, no ground rise", "2": "2 surface +5-15", "3": "3 surface +15-35", "4": "4 surface +35",
       "5": "5 PM +15, no plume/fire"}
ph = x[x.k.isin(list(lab))].groupby(["rgroup", "k", "location_id"])[["d_max", "d_mean", "d200", "d300", "voc_max", "in_anom"]].median().reset_index()
A = ph.groupby(["rgroup", "k"]).agg(homes=("location_id", "size"), voc_max=("voc_max", "median"),
        rise_daily_max=("d_max", "median"), pct_homes_max_up=("d_max", lambda s: 100 * (s > 0).mean()),
        rise_daily_mean=("d_mean", "median"), extra_hours_ge200=("d200", "median"), extra_hours_ge300=("d300", "median"),
        indoor_pm_rise=("in_anom", "median")).reset_index()
A["k"] = A.k.map(lab); A = A[A.homes >= 5].round(2)
A.to_csv(os.path.join(ODIR, "by_class.csv"), index=False)

# ---- B. first days of a smoke episode ------------------------------------------------------------
ev = []
for i, z in x.sort_values("date").groupby("location_id"):
    z = z.set_index(pd.to_datetime(z["date"]))
    surf = z.k.isin(["2", "3", "4"])
    for t0 in z.index[surf]:
        prev = z.loc[(z.index >= t0 - pd.Timedelta(days=2)) & (z.index < t0)]
        if len(prev) < 2 or not (prev.k == "0").all(): continue
        w = z.loc[(z.index >= t0 - pd.Timedelta(days=2)) & (z.index <= t0 + pd.Timedelta(days=4))]
        ev.append(pd.DataFrame({"location_id": i, "rgroup": z.rgroup.iloc[0], "day": (w.index - t0).days,
                                "d_max": w.d_max.values, "in_anom": w.in_anom.values, "smoke": w.k.isin(["2", "3", "4"]).values}))
E = pd.concat(ev) if ev else pd.DataFrame()
if len(E):
    E = E.groupby(["rgroup", "day", "location_id"]).median(numeric_only=True).reset_index()
    E = E.groupby(["rgroup", "day"]).agg(homes=("location_id", "size"), voc_max_rise=("d_max", "median"),
            indoor_pm_rise=("in_anom", "median"), pct_still_smoke=("smoke", lambda s: 100 * s.mean())).reset_index()
    E = E[E.homes >= 10].round(2); E.to_csv(os.path.join(ODIR, "episode.csv"), index=False)

# ---- C. VOC rise vs indoor PM2.5 rise across homes (surface smoke days) -------------------------
C = []
s = x[x.k.isin(["2", "3", "4"])].groupby(["rgroup", "location_id"])[["d_max", "in_anom"]].median().dropna()
for r, z in s.groupby(level=0):
    if len(z) >= 20:
        C.append(dict(region=r, homes=len(z), spearman=round(z.d_max.rank().corr(z.in_anom.rank()), 2)))
C = pd.DataFrame(C)

print("A. VOC index on smoke days vs the same home's smoke-free days in that month (medians per home, then across homes):")
print(A.to_string(index=False))
print("\nB. First days of a smoke episode (day 0 = first surface-smoke day after 2 smoke-free days):")
print(E.to_string(index=False) if len(E) else "none")
print("\nC. Across homes, rise in daily VOC maximum vs rise in indoor PM2.5 on surface-smoke days:")
print(C.to_string(index=False))
print("\nFiles in", ODIR)
