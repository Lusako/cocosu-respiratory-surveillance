"""Supplementary tables on COVID-19 vaccination and HIV status (Table S4: all viruses;
Table S5: SARS-CoV-2 by vaccination, surveillance period and number of doses).
Firth logistic regression adjusted for age (cubic B-spline, 5 df), sex and calendar time
(cubic B-spline, 7 df, in months since August 2021); BH across the ten viruses."""
import patsy, warnings
from common import *
warnings.filterwarnings("ignore")

d, P = load()
d["age_m"] = d.age_years.fillna(d.age_years.median())
d["mt"] = (d.enrolment_date - pd.Timestamp("2021-08-01")).dt.days / 30.4375
d["vac"] = (d.covid_vaccinated == "Yes").astype(int)
d["doses"] = pd.to_numeric(d.covid_doses.astype(str).str.extract(r"(\d)")[0], errors="coerce")
d["hivpos"] = (d.hiv_result == "Positive").astype(int)
d["hiv_known"] = d.hiv_result.isin(["Positive", "Negative"])
d["period"] = pd.cut(d.enrolment_date.dt.year + 0, [2000, 2022, 2023, 2100], labels=["2021–2022", "2023", "2024–2025"])
Z = 1.959964

def adj_or(df, y, exposure, time_df=7):
    X = np.asarray(patsy.dmatrix(f"bs(age_m, df=5) + female + bs(mt, df={time_df}) + {exposure}", df))
    b, cov = firth_logit(X, y.loc[df.index].astype(int).values)
    k = X.shape[1] - 1; se = np.sqrt(cov[k, k])
    return np.exp(b[k]), np.exp(b[k] - Z * se), np.exp(b[k] + Z * se), 2 * stats.norm.sf(abs(b[k] / se))

fmt = lambda o, lo, hi: f"{o:.2f} ({lo:.2f}–{hi:.2f})"
H = d[d.hiv_known]
rows = []
for v in TEN:
    ov, lv, hv, pv = adj_or(d, P[v], "vac")
    oh, lh, hh, ph = adj_or(H, P[v], "hivpos")
    rows.append(dict(Virus=v,
        va=100 * P[v][d.vac == 1].mean(), un=100 * P[v][d.vac == 0].mean(), orv=fmt(ov, lv, hv), pv=pv,
        hp=100 * P[v][H.index][H.hivpos == 1].mean(), hn=100 * P[v][H.index][H.hivpos == 0].mean(), orh=fmt(oh, lh, hh), ph=ph))
R = pd.DataFrame(rows); R["qv"] = bh(R.pv); R["qh"] = bh(R.ph)
t = pd.DataFrame({"Virus": R.Virus, "Vaccinated, %": R.va.round(1), "Unvaccinated, %": R.un.round(1), "Adjusted OR (95% CI)": R.orv,
                  "p": R.pv.map(fmt_p), "q": R.qv.map(fmt_p), "HIV positive, %": R.hp.round(1), "HIV negative, %": R.hn.round(1),
                  "Adjusted OR (95% CI) ": R.orh, "p ": R.ph.map(fmt_p), "q ": R.qh.map(fmt_p)})
save(t, "TableS4_vaccination_hiv_all_viruses.csv"); print(t.to_string(index=False))

sc = P["SARS-CoV-2"]; rows = []
def add(label, df, exposure, vacc_mask):
    o, lo, hi, p = adj_or(df, sc, exposure)
    e = df[vacc_mask.loc[df.index]]; u = df[~vacc_mask.loc[df.index]]
    rows.append([label, f"{len(e):,} / {len(df):,}", round(100 * sc[e.index].mean(), 1), round(100 * sc[u.index].mean(), 1), fmt(o, lo, hi), fmt_p(p)])
for lab, mask in [("Any dose, 2021–2022", d.period == "2021–2022"), ("Any dose, 2023", d.period == "2023"), ("Any dose, 2024–2025", d.period == "2024–2025")]:
    add(lab, d[mask], "vac", d.vac == 1)
add("Any dose, all periods", d, "vac", d.vac == 1)
for k, lab in [(1, "1 dose versus no vaccine, all periods"), (2, "2 doses versus no vaccine, all periods")]:
    sub = d[(d.vac == 0) | (d.doses == k)].copy(); sub["ex"] = (sub.doses == k).astype(int)
    add(lab, sub, "ex", sub.ex == 1)
s5 = pd.DataFrame(rows, columns=["Comparison", "Vaccinated / total, n", "SARS-CoV-2, vaccinated, %", "SARS-CoV-2, not vaccinated, %", "Adjusted OR (95% CI)", "p"])
save(s5, "TableS5_sars_cov_2_by_vaccination_period_doses.csv"); print(s5.to_string(index=False))
