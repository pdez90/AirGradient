# =============================================================================
# Indoor overheating during heatwaves
#
# How hot do AirGradient homes get indoors when it is hot outside, and how does this
# differ between North America (mostly air-conditioned) and Europe (mostly not)?
#
# Homes     : indoor AirGradient monitors with an outdoor reference (the homes in
#             sensitivity/home_day.csv.gz from script 24: outdoor monitor within 100 m,
#             otherwise the median of outdoor monitors within 25 km).
# Indoor T  : hourly temp_raw of the indoor monitor, local standard time from longitude.
#             Hours below 5 or above 45 C are dropped. Daily values need >= 18 hours, the
#             night (00-05 h) value >= 4 hours.
# Outdoor T : daily mean outdoor temperature from the same outdoor reference (home_day).
# Warm season: May-September (November-March south of the equator).
# Heatwaves : (main) at least 2 consecutive days with outdoor daily mean above the home's
#             own 95th percentile of warm-season days (>= 60 warm-season days needed);
#             (sensitivity) outdoor daily mean of 27 C or more.
# Outcomes  : indoor daily maximum, daily mean and night mean; hours at or above 26, 28 and
#             30 C; the share of homes whose night-time indoor temperature exceeds 26 C on
#             heatwave nights (the bedroom limit used in CIBSE TM59); and the warm-season
#             slope of indoor on outdoor daily mean (how closely indoor follows outdoor).
#             Each is compared within the home with its other warm-season days.
#
# Inputs : data/parquet/hourly_*.parquet, ag_sites.csv, sensitivity/home_day.csv.gz,
#          behaviour/home_behaviour.csv (air-conditioning proxy, script 16)
# Outputs: data/derived/overheating/{home_day_temp.parquet, by_region.csv, models.csv,
#          by_outdoor_bin.csv}
# Run    : python3 R/30_indoor_overheating.py   (duckdb, pandas, numpy, statsmodels)
# =============================================================================
import os, warnings
import duckdb, numpy as np, pandas as pd
import statsmodels.formula.api as smf
warnings.filterwarnings("ignore")

ROOT = os.path.expanduser(os.environ.get("AG_ROOT", "~/Downloads/AirGradient"))
RDIR = os.path.join(ROOT, "data", "derived")
ODIR = os.path.join(RDIR, "overheating"); os.makedirs(ODIR, exist_ok=True)
PQ = os.path.join(ROOT, "data", "parquet", "hourly_*.parquet")
pd.set_option("display.width", 220); pd.set_option("display.max_columns", 30)

# ---- 1. daily indoor temperature for the homes with an outdoor reference --------------------------
hd = pd.read_csv(os.path.join(RDIR, "sensitivity", "home_day.csv.gz"), usecols=["location_id", "rgroup", "date", "paired", "out_temp"])
hd["date"] = pd.to_datetime(hd["date"]).dt.date
sites = pd.read_csv(os.path.join(RDIR, "ag_sites.csv"))[["location_id", "lat", "lon"]]
homes = sites[sites.location_id.isin(hd.location_id.unique())]
tfile = os.path.join(ODIR, "home_day_temp.parquet")
con = duckdb.connect(); con.execute("SET TimeZone = 'UTC'")
if not os.path.exists(tfile) or os.environ.get("REBUILD"):
    con.register("homes", homes)
    con.execute(f"""COPY (
      WITH x AS (SELECT p.location_id, p.utc_time + to_hours(CAST(round(h.lon / 15) AS INTEGER)) AS lt, p.temp_raw AS t
                 FROM read_parquet('{PQ}') p JOIN homes h USING (location_id)
                 WHERE p.temp_raw BETWEEN 5 AND 45)
      SELECT location_id, CAST(lt AS DATE) AS date,
        CASE WHEN count(t) >= 18 THEN max(t) END AS in_max,
        CASE WHEN count(t) >= 18 THEN avg(t) END AS in_mean,
        CASE WHEN count(t) FILTER (WHERE hour(lt) <= 5) >= 4 THEN avg(t) FILTER (WHERE hour(lt) <= 5) END AS in_night,
        CASE WHEN count(t) >= 18 THEN count(*) FILTER (WHERE t >= 26) END AS h26,
        CASE WHEN count(t) >= 18 THEN count(*) FILTER (WHERE t >= 28) END AS h28,
        CASE WHEN count(t) >= 18 THEN count(*) FILTER (WHERE t >= 30) END AS h30
      FROM x GROUP BY 1, 2) TO '{tfile}' (FORMAT parquet)""")
t = con.execute(f"SELECT * FROM read_parquet('{tfile}') WHERE in_mean IS NOT NULL").df()
t["date"] = pd.to_datetime(t["date"]).dt.date
d = hd.merge(t, on=["location_id", "date"]).merge(homes[["location_id", "lat"]], on="location_id")
d = d[d.out_temp.notna()]
dd = pd.to_datetime(d["date"]); m = dd.dt.month
d["warm_season"] = np.where(d.lat >= 0, m.between(5, 9), m.isin([11, 12, 1, 2, 3]))
d = d[d.warm_season].copy()
print(f"Warm-season home-days with indoor and outdoor temperature: {len(d):,} in {d.location_id.nunique():,} homes", flush=True)

# ---- 2. heatwave days ----------------------------------------------------------------------------
def flag_runs(s, dates, min_len=2):
    """True on days in a run of >= min_len consecutive calendar days on which s is True."""
    dts = pd.to_datetime(pd.Series(list(dates))); v = pd.Series(list(s)).astype(bool)
    new = (~v) | (dts.diff().dt.days != 1) | (~v.shift(fill_value=False))
    rid = new.cumsum()
    return (v & (v.groupby(rid).transform("sum") >= min_len)).values

parts = []
for i, z in d.groupby("location_id"):
    z = z.sort_values("date").copy()
    if len(z) < 60: continue
    p95 = z.out_temp.quantile(0.95)
    z["p95"] = p95
    z["hw_local"] = flag_runs(z.out_temp > p95, z.date)
    z["hw_fixed"] = z.out_temp >= 27
    parts.append(z)
d = pd.concat(parts)
print(f"Homes with >= 60 warm-season days: {d.location_id.nunique():,}; local heatwave days: {int(d.hw_local.sum()):,}; "
      f"days >= 27 C: {int(d.hw_fixed.sum()):,}\n", flush=True)

# ---- 3. per home: heatwave vs other warm-season days ---------------------------------------------
def per_home(z, col):
    h, o = z[z[col]], z[~z[col]]
    if len(h) < 2 or len(o) < 20: return None
    sl = np.polyfit(z.out_temp, z.in_mean, 1)[0] if z.out_temp.std() > 1 else np.nan
    return dict(location_id=z.location_id.iloc[0], rgroup=z.rgroup.iloc[0], hw_days=len(h),
                out_hw=h.out_temp.mean(), out_other=o.out_temp.mean(),
                in_max_hw=h.in_max.mean(), in_max_other=o.in_max.mean(),
                in_mean_hw=h.in_mean.mean(), in_mean_other=o.in_mean.mean(),
                in_night_hw=h.in_night.mean(), in_night_other=o.in_night.mean(),
                h26_hw=h.h26.mean(), h28_hw=h.h28.mean(), h30_hw=h.h30.mean(),
                night_over26_hw=float((h.in_night > 26).mean()), max_over30_hw=float((h.in_max >= 30).mean()),
                slope=sl)

res_models, regs = [], []
for col, lab in (("hw_local", "local 95th percentile, 2+ days"), ("hw_fixed", "outdoor daily mean >= 27 C")):
    ph = pd.DataFrame([r for r in (per_home(z, col) for _, z in d.groupby("location_id")) if r])
    if not len(ph): continue
    ph["d_out"] = ph.out_hw - ph.out_other
    ph["d_max"], ph["d_mean"], ph["d_night"] = ph.in_max_hw - ph.in_max_other, ph.in_mean_hw - ph.in_mean_other, ph.in_night_hw - ph.in_night_other
    ph["ratio"] = ph.d_mean / ph.d_out                 # indoor warming per degree of outdoor warming
    ph.to_csv(os.path.join(ODIR, f"per_home_{col}.csv"), index=False)
    g = ph.groupby("rgroup").agg(homes=("location_id", "size"), hw_days=("hw_days", "median"),
            outdoor_hw=("out_hw", "median"), outdoor_rise=("d_out", "median"),
            indoor_max_hw=("in_max_hw", "median"), indoor_max_rise=("d_max", "median"),
            indoor_mean_rise=("d_mean", "median"), indoor_night_hw=("in_night_hw", "median"), indoor_night_rise=("d_night", "median"),
            indoor_per_outdoor=("ratio", "median"), hours_ge26=("h26_hw", "median"), hours_ge28=("h28_hw", "median"),
            hours_ge30=("h30_hw", "median"), pct_homes_night_over26=("night_over26_hw", lambda v: 100 * (v > 0.5).mean()),
            pct_homes_max_over30=("max_over30_hw", lambda v: 100 * (v > 0.5).mean()),
            warm_season_slope=("slope", "median")).reset_index()
    g.insert(0, "heatwave", lab); regs.append(g)
    # region contrasts vs North America, adjusted for the outdoor rise
    x = ph[ph.rgroup.isin(g.rgroup[g.homes >= 10])].copy()
    if "North America" in set(x.rgroup):
        x["rgroup"] = pd.Categorical(x.rgroup, categories=["North America"] + sorted(set(x.rgroup) - {"North America"}))
        for y in ("d_mean", "d_night", "in_night_hw", "slope"):
            f = smf.ols(f"{y} ~ C(rgroup) + d_out", data=x.dropna(subset=[y])).fit(cov_type="HC1")
            for term in f.params.index:
                if term.startswith("C(rgroup)"):
                    res_models.append(dict(heatwave=lab, outcome=y, region=term.split("T.")[1].rstrip("]"),
                                           estimate=round(f.params[term], 3), se=round(f.bse[term], 3),
                                           p=float(f"{f.pvalues[term]:.2g}"), homes=int(f.nobs)))
regs = pd.concat(regs).round(2); regs.to_csv(os.path.join(ODIR, "by_region.csv"), index=False)
mods = pd.DataFrame(res_models); mods.to_csv(os.path.join(ODIR, "models.csv"), index=False)

# ---- 4. indoor temperature by outdoor temperature bin (all warm-season home-days) ---------------
d["bin"] = pd.cut(d.out_temp, [-50, 15, 20, 24, 27, 30, 60], labels=["<15", "15-20", "20-24", "24-27", "27-30", ">=30"])
hb = d.groupby(["rgroup", "bin", "location_id"], observed=True)[["in_mean", "in_max", "in_night"]].mean().reset_index()
bb = hb.groupby(["rgroup", "bin"], observed=True).agg(homes=("location_id", "size"), in_mean=("in_mean", "median"),
        in_max=("in_max", "median"), in_night=("in_night", "median")).reset_index()
bb = bb[bb.homes >= 5].round(1); bb.to_csv(os.path.join(ODIR, "by_outdoor_bin.csv"), index=False)

# ---- 5. air-conditioning proxy (script 16) ------------------------------------------------------
hbf = os.path.join(RDIR, "behaviour", "home_behaviour.csv")
if os.path.exists(hbf):
    b = pd.read_csv(hbf)
    accol = [c for c in b.columns if c.lower() in ("ac", "ac_likely", "no_ac", "ac_group")]
    print("Air-conditioning proxy columns in home_behaviour.csv:", accol)

print("Heatwave days vs other warm-season days in the same home (medians across homes; temperatures in C):")
print(regs.to_string(index=False))
print("\nRegion contrasts with North America (OLS across homes, adjusted for the outdoor rise; HC1 SE):")
print(mods.to_string(index=False))
print("\nIndoor temperature by outdoor daily mean (warm season; median across homes of each home's mean):")
print(bb.to_string(index=False))
print("\nFiles in", ODIR)
