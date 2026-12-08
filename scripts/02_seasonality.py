"""Table 3 (seasonality), Table S1 (SARS-CoV-2 model comparison), Table S2 (rainy vs dry),
Figure 3, Figures S1-S2. Restricted to enrolment from 1 January 2022 (only 46 participants in 2021)."""
import warnings
from common import *
import statsmodels.formula.api as smf
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
warnings.filterwarnings("ignore")

d, P = load()
t = d[d.enrolment_date >= "2022-01-01"].copy()
Pt = P.loc[t.index]
doy = t.enrolment_date.dt.dayofyear
w = 2 * np.pi * doy / 365.25
t["s1"], t["c1"], t["s2"], t["c2"] = np.sin(w), np.cos(w), np.sin(2 * w), np.cos(2 * w)
t["year"] = t.enrolment_date.dt.year.astype(str)
t["mon"] = t.enrolment_date.dt.month.astype(str)
t["mt"] = (t.enrolment_date - pd.Timestamp("2022-01-01")).dt.days / 30.4375   # months since January 2022
VIR = [v for v in TEN if Pt[v].sum() >= 40]
MONTHS = ["January", "February", "March", "April", "May", "June", "July", "August", "September", "October", "November", "December"]

def lrt(big, small):
    s = 2 * (big.llf - small.llf); k = len(big.params) - len(small.params)
    return stats.chi2.sf(s, k)

res, fits = [], {}
for v in VIR:
    t["y"] = Pt[v].astype(int)
    m0 = smf.logit("y ~ year", t).fit(disp=0)
    m1 = smf.logit("y ~ year + s1 + c1", t).fit(disp=0)
    m2 = smf.logit("y ~ year + s1 + c1 + s2 + c2", t).fit(disp=0)
    mm = smf.logit("y ~ year + C(mon)", t).fit(disp=0)
    amp = np.hypot(m1.params["s1"], m1.params["c1"])
    peak_doy = (np.arctan2(m1.params["s1"], m1.params["c1"]) % (2 * np.pi)) / (2 * np.pi) * 365.25
    peak_month = MONTHS[int(pd.Timestamp("2021-01-01").replace(day=1).toordinal() * 0 + (pd.Timestamp("2021-01-01") + pd.Timedelta(days=peak_doy - 1)).month - 1)]
    aic = {"Year only": m0.aic, "One harmonic": m1.aic, "Two harmonics": m2.aic, "Month terms": mm.aic}
    res.append(dict(Virus=v, Detections=int(t.y.sum()), p1=lrt(m1, m0), peak=peak_month, OR=np.exp(2 * amp),
                    p2=lrt(m2, m1), pmon=lrt(mm, m0), best=min(aic, key=aic.get)))
    fits[v] = (m1, peak_month)
r = pd.DataFrame(res)
r["q1"] = bh(r.p1)
tab3 = pd.DataFrame({
    "Virus": r.Virus + np.where(r.Virus == "SARS-CoV-2", "†", ""), "Detections": r.Detections,
    "First harmonic, q": r.q1.map(fmt_p),
    "Peak month": np.where(r.q1 < 0.05, r.peak, "none"),
    "Peak:trough OR": r.OR.map(lambda x: f"{x:.1f}"),
    "Second harmonic, p": r.p2.map(fmt_p), "Month terms, p": r.pmon.map(fmt_p), "Best fit (AIC)": r.best})
tab3.loc[tab3["Virus"] == "SARS-CoV-2†", "Peak month"] = r.loc[r.Virus == "SARS-CoV-2", "peak"].values  # shown for completeness
save(tab3, "Table3_seasonality.csv"); print(tab3.to_string(index=False))

# ---- Table S1: SARS-CoV-2 model comparison ----
t["y"] = Pt["SARS-CoV-2"].astype(int)
specs = [("Year only", "y ~ year"), ("Year + first harmonic (seasonal)", "y ~ year + s1 + c1"),
         ("Month-of-year terms (seasonal)", "y ~ year + C(mon)"),
         ("Calendar-time spline", "y ~ bs(mt, df=9)"), ("Calendar-time spline + first harmonic", "y ~ bs(mt, df=9) + s1 + c1")]
rows, mods = [], {}
for n, f in specs:
    m = smf.logit(f, t).fit(disp=0); mods[n] = m
    rows.append([n, len(m.params), round(m.llf, 1), round(m.aic, 1), m.bic])
s1 = pd.DataFrame(rows, columns=["Model", "Parameters", "Log-likelihood", "AIC", "BIC"])
s1["AIC"] = s1.AIC.round(1); s1["ΔAIC"] = (s1.AIC - s1.AIC.min()).round(1); s1["BIC"] = s1.BIC.round(1)
save(s1[["Model", "Parameters", "Log-likelihood", "AIC", "ΔAIC", "BIC"]], "TableS1_sars_cov_2_models.csv")
p_h = lrt(mods["Calendar-time spline + first harmonic"], mods["Calendar-time spline"])
open(os.path.join(OUT, "stats", "sars_cov_2_spline_plus_harmonic_LRT.txt"), "w").write(f"LRT p = {p_h:.3f}\n")
print(s1.to_string(index=False), "LRT p", round(p_h, 3))

# ---- Table S2: rainy (Nov-Apr) vs dry (May-Oct) ----
rain = t.enrolment_date.dt.month.isin([11, 12, 1, 2, 3, 4])
rows = []
for v in TEN:
    a, b = Pt[v][rain], Pt[v][~rain]
    rows.append([v, f"{a.sum():,}/{len(a):,} ({100*a.mean():.1f}%)", f"{b.sum():,}/{len(b):,} ({100*b.mean():.1f}%)",
                 fmt_p(chi2_p([[a.sum(), (~a).sum()], [b.sum(), (~b).sum()]]))])
s2 = pd.DataFrame(rows, columns=["Virus", "Rainy season (Nov–Apr), n/N (%)", "Dry season (May–Oct), n/N (%)", "Chi-square p"])
save(s2, "TableS2_rainy_vs_dry.csv"); print(s2.to_string(index=False))

# ---- Figure 3 (layout, colours and panel order follow manuscript v9) ----
import figstyle, matplotlib.dates as mdates
t["ym"] = t.enrolment_date.dt.to_period("M")
PANEL_ORDER = ["SARS-CoV-2", "Rhinovirus", "Influenza A", "Influenza B", "RSV", "Adenovirus", "Bocavirus", "hMPV"]
panels = []
# A: SARS-CoV-2 calendar-time spline
t["y"] = Pt["SARS-CoV-2"].astype(int)
m = mods["Calendar-time spline"]; grid = pd.DataFrame({"mt": np.linspace(t.mt.min(), t.mt.max(), 400)})
pr = m.get_prediction(grid).summary_frame()
mcol = "predicted" if "predicted" in pr else "mean"
lo_c = [c for c in pr.columns if "lower" in c][0]; hi_c = [c for c in pr.columns if "upper" in c][0]
dates = pd.Timestamp("2022-01-01") + pd.to_timedelta(grid.mt * 30.4375, unit="D")
mo = t.groupby("ym").y.agg(["sum", "count"])
mid = [p.to_timestamp() + pd.Timedelta(days=14) for p in mo.index]
tk = [pd.Timestamp(f"{y}-01-01") for y in (2022, 2023, 2024, 2025)]
panels.append(dict(name="SARS-CoV-2", qtxt="", x=mdates.date2num(dates), y=100 * pr[mcol].values, lo=100 * pr[lo_c].values, hi=100 * pr[hi_c].values,
                   px=mdates.date2num(mid), pk=mo["sum"].values, pn=mo["count"].values,
                   shade=[(mdates.date2num(pd.Timestamp(f"{y}-11-01")) - 365 * (y == 2022 and 0), mdates.date2num(pd.Timestamp(f"{y+1}-05-01"))) for y in (2021, 2022, 2023, 2024)],
                   xlim=(mdates.date2num(pd.Timestamp("2021-12-20")), mdates.date2num(pd.Timestamp("2025-03-20"))),
                   xticks=(mdates.date2num(tk), ["2022", "2023", "2024", "2025"])))
doy_grid = np.arange(1, 366); wg = 2 * np.pi * doy_grid / 365.25
mid_doy = [pd.Timestamp(2021, mth, 15).dayofyear for mth in range(1, 13)]
for v in PANEL_ORDER[1:]:
    t["y"] = Pt[v].astype(int); m1, _ = fits[v]; cols_ = list(m1.params.index)
    ys = sorted(t.year.unique()); wts = t.year.value_counts(normalize=True).reindex(ys).values
    def curve(bp):
        cs = [1 / (1 + np.exp(-(bp["Intercept"] + bp.get(f"year[T.{y}]", 0.0) + bp["s1"] * np.sin(wg) + bp["c1"] * np.cos(wg)))) for y in ys]
        return np.average(cs, axis=0, weights=wts)
    mean = curve(m1.params)
    # band reflects uncertainty in the seasonal (sine/cosine) terms, conditional on the fitted year effects
    sc_idx = [cols_.index("s1"), cols_.index("c1")]
    draws = np.random.default_rng(SEED).multivariate_normal(m1.params.values[sc_idx], m1.cov_params().values[np.ix_(sc_idx, sc_idx)], size=500)
    sims = []
    for sv, cv in draws:
        bp = m1.params.copy(); bp["s1"], bp["c1"] = sv, cv; sims.append(curve(bp))
    lo_, hi_ = np.percentile(sims, [2.5, 97.5], axis=0)
    mm = t.groupby(t.enrolment_date.dt.month).y.agg(["sum", "count"])
    qv = r.set_index("Virus").loc[v, "q1"]; qs = "q<0.001" if qv < 0.001 else f"q={qv:.2f}"
    panels.append(dict(name=v, qtxt=qs, x=doy_grid, y=100 * mean, lo=100 * lo_, hi=100 * hi_, px=mid_doy, pk=mm["sum"].values, pn=mm["count"].values,
                       shade=[(0, 120.5), (304, 366)], xlim=(0, 366),
                       xticks=([mid_doy[i] for i in (0, 3, 6, 9, 11)], ["Jan", "Apr", "Jul", "Oct", "Dec"])))
panels = sorted(panels, key=lambda p: PANEL_ORDER.index(p["name"]))
figstyle.figure3(panels, os.path.join(OUT, "figures", "Figure3.png"))
PAL = figstyle.VCOL

# ---- Figures S1 and S2 (layout and colours follow manuscript v9) ----
top8 = ["SARS-CoV-2", "Rhinovirus", "Influenza A", "Influenza B", "RSV", "Adenovirus", "Bocavirus", "hMPV"]
mon = t.groupby("ym").size(); months = [p.to_timestamp() for p in mon.index]
rainy = [(pd.Timestamp(f"{y}-11-01"), pd.Timestamp(f"{y+1}-05-01")) for y in (2021, 2022, 2023, 2024)]
series = []
for v in top8:
    g = Pt[v].groupby(t.ym).agg(["sum", "count"]).reindex(mon.index)
    roll = 100 * g["sum"].rolling(3, center=True, min_periods=1).sum() / g["count"].rolling(3, center=True, min_periods=1).sum()
    series.append((v, g["sum"].values, g["count"].values, roll.values))
figstyle.figureS1(months, mon.values, series, rainy, os.path.join(OUT, "figures", "FigureS1.png"))

wk = t.enrolment_date.dt.to_period("W-SUN")
allw = pd.period_range(wk.min(), wk.max(), freq="W-SUN")
n_w = t.groupby(wk).size().reindex(allw, fill_value=0)
SO = ["SARS-CoV-2", "Rhinovirus", "Influenza A", "RSV", "hMPV", "Influenza B", "Adenovirus", "Bocavirus", "Enterovirus", "Parainfluenza"]
pos = Pt[SO].groupby(wk).sum().reindex(allw, fill_value=0)
ok = (n_w >= 10).values
pct = {v: np.where(ok, 100 * pos[v] / n_w.replace(0, np.nan), np.nan) for v in SO}
roll = pos.rolling(4, min_periods=1).sum(); tot_ = roll.sum(axis=1).replace(0, np.nan)
share = {v: np.where(ok, 100 * roll[v] / tot_, np.nan) for v in SO}
figstyle.figureS2([p.start_time for p in allw], n_w.values, pct, share, SO, rainy, ok, os.path.join(OUT, "figures", "FigureS2.png"))
json_out = dict(weekly_median=float(n_w.median()), weekly_min=int(n_w.min()), weekly_max=int(n_w.max()),
                weeks_lt10=int((n_w < 10).sum()), weeks=len(n_w), monthly_min=int(mon.min()), monthly_max=int(mon.max()))
# weekly summary over the full enrolment period (incl. 2021) as quoted in the Table S2/Fig S2 text
wk_all = d.enrolment_date.dt.to_period("W-SUN"); n_all = d.groupby(wk_all).size().reindex(pd.period_range(wk_all.min(), wk_all.max(), freq="W-SUN"), fill_value=0)
json_out.update(all_weeks=len(n_all), all_weeks_median=float(n_all.median()), all_weeks_lt10=int((n_all < 10).sum()))
import json; json.dump(json_out, open(os.path.join(OUT, "stats", "sampling_summary.json"), "w"), indent=1); print(json_out)
