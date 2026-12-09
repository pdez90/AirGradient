# =============================================================================
# PurpleAir indoor/outdoor pairs in the same years as the AirGradient homes
#
# The comparison with published PurpleAir studies (script 27, SI S13) mixes study
# periods (2020 for Liang and O'Dell, 2022-2026 here). This script builds PurpleAir
# indoor/outdoor pairs for January 2022 to August 2025 in the contiguous United States,
# applies the same EPA correction, smoke-day definition and metrics as for AirGradient,
# and computes the same metrics for AirGradient homes over the same months and area.
#
# PurpleAir pairs : an indoor PurpleAir with an outdoor PurpleAir within 100 m, matched
#                   month by month (sensors that move are re-paired).
# Correction      : EPA extended correction (Barkjohn et al. 2021, 2022) on the mean of
#                   the CF=1 A and B channels with the sensor's own humidity. Hours where
#                   A and B differ by more than 5 ug/m3 and more than 70% are dropped.
#                   Indoor PA-I units have one channel, used alone.
# Days            : local standard time from longitude; daily mean needs >= 18 hours,
#                   night (00-05 h) mean >= 4 hours, as for AirGradient (script 24).
# Smoke           : NOAA HMS plume over the indoor sensor (daily files cached by script 12),
#                   confirmed by the outdoor PM2.5 anomaly against the same home's median
#                   on plume-free days in that calendar month (>= 10 days) or the whole
#                   record (>= 30 days), with classes as in script 21:
#                   0 no plume, 1 plume but rise < 5, 2 +5-15, 3 +15-35, 4 +35 or more.
# AirGradient     : homes with an outdoor AirGradient within 100 m (home_day.csv.gz from
#                   script 24, smoke classes from script 21), U.S. lower 48, same months.
#
# Inputs : PurpleAir hourly archive (PA_DIR, files YYYY_MM_purpleair_conus_{indoor,outdoor}_*.txt)
#          data/derived/hms/zip, sensitivity/home_day.csv.gz, smoke_global/indoor_site_day.csv.gz,
#          ag_sites.csv, sites/site_attributes.csv
# Outputs: data/derived/purpleair_same_period/ hourly/*.parquet (cache), pa_home_day.parquet,
#          metrics.csv, by_class.csv
# Run    : python3 R/29_purpleair_same_period.py      (needs duckdb, pandas, shapely, pyshp)
#          Set AG_ROOT and PA_DIR if the folders are not in ~/Downloads.
# =============================================================================
import os, sys, glob, io, zipfile, datetime as dt
import duckdb, numpy as np, pandas as pd

ROOT = os.path.expanduser(os.environ.get("AG_ROOT", "~/Downloads/AirGradient"))
PA_DIR = os.path.expanduser(os.environ.get("PA_DIR", "~/Downloads/PurpleAir_EPA"))
RDIR = os.path.join(ROOT, "data", "derived")
ODIR = os.path.join(RDIR, "purpleair_same_period"); HDIR = os.path.join(ODIR, "hourly_v2")
os.makedirs(HDIR, exist_ok=True)
START, END = dt.date(2022, 1, 1), dt.date(2025, 8, 31)
MAX_M = 100
pd.set_option("display.width", 220); pd.set_option("display.max_columns", 30)

con = duckdb.connect()
con.execute("SET TimeZone = 'UTC'")
con.execute("""CREATE MACRO epa(pa, rh) AS CASE
   WHEN pa IS NULL OR rh IS NULL THEN NULL
   WHEN pa < 30  THEN 0.524*pa - 0.0862*rh + 5.75
   WHEN pa < 50  THEN (0.786*(pa/20 - 1.5) + 0.524*(1 - (pa/20 - 1.5)))*pa - 0.0862*rh + 5.75
   WHEN pa < 210 THEN 0.786*pa - 0.0862*rh + 5.75
   WHEN pa < 260 THEN (0.69*(pa/50 - 4.2) + 0.786*(1 - (pa/50 - 4.2)))*pa - 0.0862*rh*(1 - (pa/50 - 4.2))
                      + 2.966*(pa/50 - 4.2) + 5.75*(1 - (pa/50 - 4.2)) + 8.84e-4*pa*pa*(pa/50 - 4.2)
   ELSE 2.966 + 0.69*pa + 8.84e-4*pa*pa END""")
con.execute("""CREATE MACRO ab(a, b) AS CASE
   WHEN a IS NULL THEN b WHEN b IS NULL THEN a
   WHEN abs(a - b) > 5 AND abs(a - b) / greatest((a + b) / 2, 0.01) > 0.7 THEN NULL
   ELSE (a + b) / 2 END""")
NAMES = "['ts','lon','lat','elev','st','cnt','v','note']"

def src(ym, io_, var):
    f = os.path.join(PA_DIR, f"{ym}_purpleair_conus_{io_}_{var}.txt")
    return f if os.path.exists(f) else None

def rd(f):   # one PurpleAir monthly file, hourly by station
    return (f"(SELECT st, date_trunc('hour', ts::TIMESTAMP) AS h, avg(v) AS v "
            f"FROM read_csv('{f}', delim='\\t', header=true, names={NAMES}, ignore_errors=true) "
            f"WHERE v IS NOT NULL GROUP BY 1, 2)")

# ---- 1. hourly pairs, month by month (cached) ----------------------------------------------------
months = pd.period_range(START, END, freq="M")
for p in months:
    ym = f"{p.year}_{p.month:02d}"; out = os.path.join(HDIR, f"{ym}.parquet")
    if os.path.exists(out): continue
    need = {(io_, v): src(ym, io_, v) for io_ in ("indoor", "outdoor") for v in ("humidity", "pm25_cf_1_a", "pm25_cf_1_b")}
    if any(need[(io_, v)] is None for io_ in ("indoor", "outdoor") for v in ("humidity", "pm25_cf_1_a")):
        print(ym, "missing files, skipped", flush=True); continue
    # stations and their coordinates this month (from the humidity files)
    for io_ in ("indoor", "outdoor"):
        con.execute(f"CREATE OR REPLACE TEMP TABLE st_{io_} AS SELECT st, median(lon) lon, median(lat) lat "
                    f"FROM read_csv('{need[(io_, 'humidity')]}', delim='\\t', header=true, names={NAMES}, ignore_errors=true) "
                    f"WHERE lon IS NOT NULL GROUP BY st")
    con.execute(f"""CREATE OR REPLACE TEMP TABLE pr AS
      WITH c AS (SELECT i.st AS ist, o.st AS ost, i.lon, i.lat,
                   6371000 * 2 * asin(sqrt(pow(sin(radians(o.lat - i.lat) / 2), 2) +
                     cos(radians(i.lat)) * cos(radians(o.lat)) * pow(sin(radians(o.lon - i.lon) / 2), 2))) AS m
                 FROM st_indoor i JOIN st_outdoor o
                   ON o.lat BETWEEN i.lat - 0.0015 AND i.lat + 0.0015 AND o.lon BETWEEN i.lon - 0.002 AND i.lon + 0.002)
      SELECT ist, arg_min(ost, m) AS ost, any_value(lon) AS lon, any_value(lat) AS lat, min(m) AS m
      FROM c WHERE m <= {MAX_M} GROUP BY ist""")
    npair = con.execute("SELECT count(*) FROM pr").fetchone()[0]
    if npair == 0: print(ym, "no pairs", flush=True); continue
    parts = {}
    for io_ in ("indoor", "outdoor"):
        key = "ist" if io_ == "indoor" else "ost"
        b = need[(io_, "pm25_cf_1_b")]
        con.execute(f"""CREATE OR REPLACE TEMP TABLE h_{io_} AS
          SELECT a.st, a.h, ab(a.v, {'b.v' if b else 'NULL'}) AS raw, epa(ab(a.v, {'b.v' if b else 'NULL'}), r.v) AS pm
          FROM (SELECT * FROM {rd(need[(io_, 'pm25_cf_1_a')])} WHERE st IN (SELECT {key} FROM pr)) a
          {'LEFT JOIN (SELECT * FROM ' + rd(b) + f' WHERE st IN (SELECT {key} FROM pr)) b USING (st, h)' if b else ''}
          JOIN (SELECT * FROM {rd(need[(io_, 'humidity')])} WHERE st IN (SELECT {key} FROM pr)) r USING (st, h)""")
    con.execute(f"""COPY (SELECT p.ist AS in_st, p.ost AS out_st, p.lon, p.lat, p.m AS dist_m, i.h, i.pm AS in_pm, o.pm AS out_pm, i.raw AS in_raw, o.raw AS out_raw
                    FROM pr p JOIN h_indoor i ON i.st = p.ist LEFT JOIN h_outdoor o ON o.st = p.ost AND o.h = i.h
                    WHERE i.pm IS NOT NULL) TO '{out}.tmp' (FORMAT parquet)""")
    os.replace(out + ".tmp", out)                                  # only complete months land in the cache
    n = con.execute(f"SELECT count(*), count(DISTINCT in_st) FROM read_parquet('{out}')").fetchone()
    print(f"{ym}: {npair} pairs, {n[1]} homes with data, {n[0]:,} indoor hours", flush=True)

# ---- 2. home-days (local standard time) ---------------------------------------------------------
hd_file = os.path.join(ODIR, "pa_home_day_v2.parquet")
if not os.path.exists(hd_file) or os.environ.get("REBUILD"): con.execute(f"""COPY (
  WITH x AS (SELECT in_st, lon, lat, h + to_hours(CAST(round(lon / 15) AS INTEGER)) AS lt, in_pm, out_pm, in_raw, out_raw
             FROM read_parquet('{HDIR}/*.parquet'))
  SELECT in_st AS location_id, median(lon) AS lon, median(lat) AS lat, CAST(lt AS DATE) AS date,
    CASE WHEN count(in_pm) >= 18 THEN avg(in_pm) END AS in_pm,
    CASE WHEN count(out_pm) >= 18 THEN avg(out_pm) END AS out_pm,
    CASE WHEN count(in_pm) FILTER (WHERE hour(lt) <= 5) >= 4 THEN avg(in_pm) FILTER (WHERE hour(lt) <= 5) END AS in_night,
    CASE WHEN count(out_pm) FILTER (WHERE hour(lt) <= 5) >= 4 THEN avg(out_pm) FILTER (WHERE hour(lt) <= 5) END AS out_night,
    CASE WHEN count(in_raw) >= 18 THEN avg(in_raw) END AS in_raw,
    CASE WHEN count(out_raw) >= 18 THEN avg(out_raw) END AS out_raw,
    CASE WHEN count(in_raw) FILTER (WHERE hour(lt) <= 5) >= 4 THEN avg(in_raw) FILTER (WHERE hour(lt) <= 5) END AS in_raw_night,
    CASE WHEN count(out_raw) FILTER (WHERE hour(lt) <= 5) >= 4 THEN avg(out_raw) FILTER (WHERE hour(lt) <= 5) END AS out_raw_night
  FROM x GROUP BY in_st, CAST(lt AS DATE)
  HAVING CAST(lt AS DATE) BETWEEN DATE '{START}' AND DATE '{END}') TO '{hd_file}' (FORMAT parquet)""")
pa = con.execute(f"SELECT * FROM read_parquet('{hd_file}') WHERE in_pm IS NOT NULL").df()
pa["date"] = pd.to_datetime(pa["date"]).dt.date
print(f"\nPurpleAir home-days: {len(pa):,} in {pa.location_id.nunique():,} homes", flush=True)

# ---- 3. HMS plumes over the PurpleAir homes ------------------------------------------------------
import logging, warnings
import shapefile
from shapely.geometry import shape, Point
from shapely.strtree import STRtree
logging.getLogger("shapefile").setLevel(logging.ERROR); warnings.filterwarnings("ignore")
pts = pa.groupby("location_id")[["lon", "lat"]].median()
zdir = os.path.join(RDIR, "hms", "zip")
hms_cache = os.path.join(ODIR, "pa_hms.parquet")         # point-in-plume results, cached so a rerun resumes
done = pd.read_parquet(hms_cache) if os.path.exists(hms_cache) else pd.DataFrame(columns=["location_id", "date", "hms"])
done_dates = set(pd.to_datetime(done["date"]).dt.date) if len(done) else set()
hms_rows = [done]; todo = [d for d in sorted(pa["date"].unique()) if d not in done_dates]
print(f"HMS: {len(done_dates)} days cached, {len(todo)} to do", flush=True)
for n, d in enumerate(todo, 1):
    zf = os.path.join(zdir, f"hms_smoke{d:%Y%m%d}.zip")
    ids = pa.loc[pa["date"] == d, "location_id"].unique()
    if not os.path.exists(zf):
        continue                                           # no HMS file: smoke status unknown
    try:
        z = zipfile.ZipFile(zf); nm = {os.path.splitext(x)[1].lower(): x for x in z.namelist()}
        r = shapefile.Reader(shp=io.BytesIO(z.read(nm[".shp"])), dbf=io.BytesIO(z.read(nm[".dbf"])), shx=io.BytesIO(z.read(nm[".shx"])))
        geoms = [shape(s_.__geo_interface__) for s_ in r.shapes()]
        geoms = [g if g.is_valid else g.buffer(0) for g in geoms]
    except Exception:
        geoms = []
    hit = np.zeros(len(ids), bool)
    if geoms:
        tree = STRtree(geoms)
        P = [Point(*pts.loc[i, ["lon", "lat"]]) for i in ids]
        for k, q in enumerate(P):
            hit[k] = any(geoms[j].covers(q) for j in tree.query(q))
    hms_rows.append(pd.DataFrame({"location_id": ids, "date": d, "hms": hit.astype(int)}))
    if n % 50 == 0 or n == len(todo):
        tmp = pd.concat(hms_rows); tmp["date"] = pd.to_datetime(tmp["date"]).dt.date
        tmp.to_parquet(hms_cache + ".tmp"); os.replace(hms_cache + ".tmp", hms_cache)
        print(f"  HMS {n}/{len(todo)} days", flush=True)
hms = pd.concat(hms_rows); hms["date"] = pd.to_datetime(hms["date"]).dt.date; pa = pa.merge(hms, on=["location_id", "date"], how="inner")
print(f"Home-days with an HMS file: {len(pa):,}", flush=True)

def classify(df):   # smoke classes as in script 21, from the paired outdoor value
    df = df.copy(); df["mon"] = pd.to_datetime(df["date"]).dt.month
    clear = df[(df.hms == 0) & df.out_pm.notna()]
    bm = clear.groupby(["location_id", "mon"]).out_pm.agg(["median", "size"]).reset_index()
    bm = bm[bm["size"] >= 10].rename(columns={"median": "base_m"})[["location_id", "mon", "base_m"]]
    ba = clear.groupby("location_id").out_pm.agg(["median", "size"]).reset_index()
    ba = ba[ba["size"] >= 30].rename(columns={"median": "base_a"})[["location_id", "base_a"]]
    df = df.merge(bm, how="left").merge(ba, how="left")
    df["anom"] = df.out_pm - df.base_m.fillna(df.base_a)
    k = np.where(df.hms == 0, "0", np.where(df.anom.isna(), None,
         np.where(df.anom < 5, "1", np.where(df.anom < 15, "2", np.where(df.anom < 35, "3", "4")))))
    df["k"] = k
    return df.drop(columns=["mon"])

pa = classify(pa)

# ---- 4. AirGradient homes in the same months and area ------------------------------------------
hd = pd.read_csv(os.path.join(RDIR, "sensitivity", "home_day.csv.gz"))
hd["paired"] = hd.paired.astype(str).str.upper() == "TRUE"
hd["date"] = pd.to_datetime(hd["date"]).dt.date
hd = hd[(hd.date >= START) & (hd.date <= END)]
sa = pd.read_csv(os.path.join(RDIR, "sites", "site_attributes.csv"))
ll = pd.read_csv(os.path.join(RDIR, "ag_sites.csv"))[["location_id", "lon", "lat"]]
lower48 = sa.loc[sa.us_state.notna() & ~sa.us_state.isin(["AK", "HI", "PR"]), "location_id"]
hd = hd[hd.location_id.isin(lower48)].merge(ll, on="location_id", how="left")
sm = pd.read_csv(os.path.join(RDIR, "smoke_global", "indoor_site_day.csv.gz"), usecols=["location_id", "date", "class"])
sm["date"] = pd.to_datetime(sm["date"]).dt.date; sm["k"] = sm["class"].str[0]
ag = hd.merge(sm[["location_id", "date", "k"]], on=["location_id", "date"], how="left")
ag = ag.rename(columns={"in_atmr": "in_pm", "out_atmr": "out_pm", "in_atmr_night": "in_night", "out_atmr_night": "out_night"})
ag["in_raw_night"] = np.nan; ag["out_raw_night"] = np.nan      # uncorrected night means are not kept in home_day
ag = ag[["location_id", "lon", "lat", "date", "paired", "in_pm", "out_pm", "in_night", "out_night",
         "in_raw", "out_raw", "in_raw_night", "out_raw_night", "k"]]
ag.loc[~ag.k.isin(list("01234")), "k"] = None
print(f"AirGradient home-days, lower 48, same months: {len(ag):,} in {ag.location_id.nunique():,} homes "
      f"({ag[ag.paired].location_id.nunique()} with an outdoor monitor within 100 m)\n", flush=True)

# ---- 5. the same metrics for both ----------------------------------------------------------------
def q3(v):
    v = pd.Series(v).dropna()
    return f"{v.median():.2f} ({v.quantile(.25):.2f}-{v.quantile(.75):.2f})" if len(v) else ""
def gm(v):
    v = pd.Series(v).dropna(); v = v[v > 0]
    return np.exp(np.log(v).mean()) if len(v) >= 5 else np.nan

def metrics(d, net, sample):
    out = []
    def add(metric, value, n, note=""): out.append(dict(network=net, sample=sample, metric=metric, value=value, homes=n, note=note))
    add("home-days", f"{len(d):,}", d.location_id.nunique())
    # Liang: GM of per-home median night I/O on days with outdoor < 35 / > 55.4
    x = d[d.out_night >= 1].copy(); x["r"] = x.in_night / x.out_night
    for lab, sel in (("< 35", x.out_pm < 35), ("> 55.4", x.out_pm > 55.4)):
        ph = x[sel & x.r.notna() & np.isfinite(x.r)].groupby("location_id").r.agg(["median", "size"])
        ph = ph.loc[ph["size"] >= 3, "median"]
        add(f"GM night I/O, outdoor {lab} ug/m3 (Liang 2021: {'0.42' if lab == '< 35' else '0.19'})",
            f"{gm(ph):.2f} (IQR {ph.quantile(.25):.2f}-{ph.quantile(.75):.2f})" if len(ph) >= 5 else "", len(ph))
    # night infiltration slope
    fs = []
    for i, z in d.dropna(subset=["in_night", "out_night"]).groupby("location_id"):
        if len(z) >= 30 and z.out_night.std() >= 2:
            s = np.polyfit(z.out_night, z.in_night, 1)[0]
            fs.append(s if s <= 1 else np.nan)
    add("night infiltration slope Finf (slopes > 1 removed)", q3(fs), int(np.sum(~np.isnan(fs))))
    # O'Dell: HMS smoke-impacted (1-4) vs smoke-free (0)
    per = []
    for i, z in d[d.k.notna()].groupby("location_id"):
        s = z.k.isin(list("1234")); c = z.k == "0"
        if s.sum() < 5 or c.sum() < 10: continue
        zs = z[s & z.out_pm.notna()]
        sl = np.nan
        if len(zs) >= 10 and zs.out_pm.std() > 0:
            import statsmodels.api as smx
            f = smx.OLS(zs.in_pm, smx.add_constant(zs.out_pm)).fit()
            if f.pvalues.iloc[1] < 0.05: sl = 10 * f.params.iloc[1]
        mi_s, mi_c = z.in_pm[s].median(), z.in_pm[c].median()
        per.append(dict(diff=mi_s - mi_c, pct=100 * (mi_s / mi_c - 1) if mi_c > 0 else np.nan, slope10=sl,
                        io=(zs.in_pm / zs.out_pm.clip(lower=0.1)).median() if len(zs) >= 3 else np.nan))
    per = pd.DataFrame(per)
    if len(per):
        add("indoor PM2.5, smoke-impacted minus smoke-free days (ug/m3) (O'Dell: +4.2)", q3(per["diff"]), len(per))
        add("same, percent (O'Dell: +82%)", f"{per.pct.median():+.0f}%", len(per))
        add("indoor rise per 10 ug/m3 outdoor on smoke days (O'Dell: 2.1)", q3(per.slope10), int(per.slope10.notna().sum()))
        add("share of homes with I/O < 1 on smoke days", f"{100 * (per.io < 1).mean():.0f}%", int(per.io.notna().sum()))
    # paired I/O, clear vs surface smoke (as in script 21)
    io_ = []
    for i, z in d[d.out_pm.notna() & d.k.notna()].groupby("location_id"):
        c = z[z.k == "0"]; s = z[z.k.isin(list("234"))]
        if len(s) >= 5 and len(c) >= 30:
            a = (c.in_pm / c.out_pm.clip(lower=0.1)).median(); b = (s.in_pm / s.out_pm.clip(lower=0.1)).median()
            io_.append((a, b))
    io_ = np.array(io_) if io_ else np.zeros((0, 2))
    if len(io_):
        add("I/O ratio, clear days -> surface-smoke days", f"{np.median(io_[:, 0]):.2f} -> {np.median(io_[:, 1]):.2f}", len(io_),
            f"lower on smoke days in {(io_[:, 1] < io_[:, 0]).sum()} homes")
    return out

def by_class(d, net):
    z = d[d.k.isin(list("01234"))].copy()
    z["mon"] = pd.to_datetime(z["date"]).dt.month
    base = z[z.k == "0"].groupby(["location_id", "mon"]).agg(bi=("in_pm", "median"), bo=("out_pm", "median")).reset_index()
    z = z.merge(base, how="inner")
    z["in_anom"], z["out_anom"] = z.in_pm - z.bi, z.out_pm - z.bo
    s = z[z.k.isin(list("234"))].groupby(["k", "location_id"])[["in_anom", "out_anom"]].median().reset_index()
    r = s.groupby("k").agg(sensors=("location_id", "size"), out_rise=("out_anom", "median"), in_rise=("in_anom", "median")).reset_index()
    r["in_per_out"] = (r.in_rise / r.out_rise).round(2); r.insert(0, "network", net)
    return r.round(2)

west = lambda d: d[d.lon < -102.05]
def raw(d):     # the uncorrected Plantower output (PurpleAir CF=1, AirGradient ATM), same columns
    return d.drop(columns=["in_pm", "out_pm", "in_night", "out_night"]).rename(columns={
        "in_raw": "in_pm", "out_raw": "out_pm", "in_raw_night": "in_night", "out_raw_night": "out_night"})
res = []
sets = (("PurpleAir", "outdoor PurpleAir within 100 m", pa),
        ("AirGradient", "outdoor AirGradient within 100 m", ag[ag.paired]),
        ("AirGradient", "any outdoor reference (100 m or 25 km median)", ag))
for net, pairing, d in sets:
    for vlab, dv in (("EPA-corrected", d), ("uncorrected", raw(d))):
        for r in metrics(dv, net, "Lower 48, Jan 2022-Aug 2025") + metrics(west(dv), net, "West (longitude < -102)"):
            r.update(pairing=pairing, pm=vlab); res.append(r)
res = pd.DataFrame(res)
res.to_csv(os.path.join(ODIR, "metrics.csv"), index=False)
bc = pd.concat([by_class(pa, "PurpleAir"), by_class(ag[ag.paired], "AirGradient, 100 m"), by_class(ag, "AirGradient, any outdoor ref")])
bc["k"] = bc.k.map({"2": "+5 to 15", "3": "+15 to 35", "4": "+35 or more"})
bc.to_csv(os.path.join(ODIR, "by_class.csv"), index=False)
print(res[["network", "pairing", "pm", "sample", "metric", "value", "homes", "note"]].to_string(index=False))
print("\nIndoor vs outdoor rise on surface-smoke days, by smoke class (medians per home, then across homes):")
print(bc.to_string(index=False))
print("\nFiles in", ODIR)
