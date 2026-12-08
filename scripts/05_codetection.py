"""Table 6 (45 virus pairs), Table 7 (co-detection by age), Figures 6 and 7.
Permutation tests (5,000) of pairwise co-detection: the detection status of one virus is randomly
reassigned across participants, (i) over the whole cohort, (ii) within calendar-month strata,
(iii) within calendar-month x age-group strata. Reassigning one virus's status within a stratum
while holding both margins fixed gives a hypergeometric co-detection count per stratum, so the
permutation distribution is sampled exactly with hypergeometric draws. 2021 is one temporal stratum."""
import itertools, json
from common import *

d, P = load()
rng = np.random.default_rng(SEED)
mon = np.where(d.enrolment_date < "2022-01-01", "2021", d.enrolment_date.dt.strftime("%Y-%m"))
strata = {"all": np.zeros(len(d), int),
          "month": pd.factorize(mon)[0],
          "month_age": pd.factorize(pd.Series(mon) + "|" + d.age_group.astype(str).values)[0]}

def perm(a, b, st):
    xa, xb = P[a].values, P[b].values
    obs = int((xa & xb).sum())
    ids = np.unique(st); N = np.array([(st == s).sum() for s in ids])
    Ka = np.array([xa[st == s].sum() for s in ids]); Kb = np.array([xb[st == s].sum() for s in ids])
    ok = N > 0
    sims = rng.hypergeometric(Ka[ok], N[ok] - Ka[ok], Kb[ok], size=(N_PERM, ok.sum())).sum(axis=1)
    lo = (np.sum(sims <= obs) + 1) / (N_PERM + 1); hi = (np.sum(sims >= obs) + 1) / (N_PERM + 1)
    return obs, float((Ka * Kb / N).sum()), min(1.0, 2 * min(lo, hi))   # expected = exact hypergeometric mean

rows = []
for a, b in itertools.combinations(TEN, 2):
    r = {"Pair": f"{a} + {b}"}
    for k, st in strata.items():
        obs, exp, p = perm(a, b, st); r["Observed"] = obs; r[f"exp_{k}"] = exp; r[f"p_{k}"] = p
    rows.append(r)
R = pd.DataFrame(rows)
for k in strata: R[f"q_{k}"] = bh(R[f"p_{k}"])
SUF = "" if N_PERM == 5000 else f"_{N_PERM}perm"
R.to_csv(os.path.join(OUT, "stats", f"codetection_pairs_full{SUF}.csv"), index=False)
t6 = pd.DataFrame({"Pair": R.Pair, "Observed": R.Observed,
    "Expected, all": R.exp_all.round(1), "q, all": R.q_all.map(fmt_p),
    "Expected, within month": R.exp_month.round(1), "q, within month": R.q_month.map(fmt_p),
    "Expected, within month and age": R.exp_month_age.round(1), "q, within month and age": R.q_month_age.map(fmt_p)})
t6 = t6.iloc[R[["q_all","q_month","q_month_age"]].min(axis=1).argsort(kind="stable")].reset_index(drop=True)
save(t6, f"Table6_codetection_pairs{SUF}.csv"); print(t6.head(8).to_string(index=False))

# ---- Table 7 and age tests ----
a = d[d.age_years.notna()].copy(); a["co"] = a.n_viruses >= 2; a["any"] = a.n_viruses > 0
rows = []
for g in AGE_LABELS:
    s = a[a.age_group == g]; k, n = s.co.sum(), len(s); lo, hi = wilson(k, n); ap = s["any"].sum()
    rows.append([g, f"{n:,}", int(ap), f"{k} ({100*k/n:.1f}%)", f"{100*lo:.1f}–{100*hi:.1f}", f"{100*k/ap:.1f} ({k}/{ap})"])
k, n, ap = a.co.sum(), len(a), a["any"].sum(); lo, hi = wilson(k, n)
rows.append(["All with a recorded age", f"{n:,}", int(ap), f"{k} ({100*k/n:.1f}%)", f"{100*lo:.1f}–{100*hi:.1f}", f"{100*k/ap:.1f} ({k}/{ap})"])
t7 = pd.DataFrame(rows, columns=["Age group", "Participants", "Any virus detected, n", "Co-detection, n (%)", "95% CI", "Co-detection among virus-positive, %"])
save(t7, "Table7_codetection_by_age.csv"); print(t7.to_string(index=False))

ct = np.array([[a.co[a.age_group == g].sum(), (~a.co[a.age_group == g]).sum()] for g in AGE_LABELS])
p_chi = chi2_p(ct)
# Cochran-Armitage trend test (scores 1..5)
n_i = ct.sum(1); x_i = ct[:, 0]; sc = np.arange(1, 6); N_ = n_i.sum(); pbar = x_i.sum() / N_
T = np.sum(sc * (x_i - n_i * pbar)); var = pbar * (1 - pbar) * (np.sum(n_i * sc**2) - np.sum(n_i * sc)**2 / N_)
p_trend = 2 * stats.norm.sf(abs(T / np.sqrt(var)))
pairs = list(itertools.combinations(range(5), 2))
pf = [stats.fisher_exact([[ct[i, 0], ct[i, 1]], [ct[j, 0], ct[j, 1]]])[1] for i, j in pairs]
ph = holm(pf)
u15 = a.age_years < 15
p_u15 = stats.fisher_exact([[a.co[u15].sum(), (~a.co[u15]).sum()], [a.co[~u15].sum(), (~a.co[~u15]).sum()]])[1]
res = {"chi2_p": p_chi, "trend_p": p_trend, "u15_vs_older_fisher_p": p_u15,
       "pairwise_holm": {f"{AGE_LABELS[i]} vs {AGE_LABELS[j]}": float(q) for (i, j), q in zip(pairs, ph)},
       "under15_share_of_participants_pct": 100 * u15.mean(), "under15_share_of_codetections": f"{a.co[u15].sum()}/{a.co.sum()}"}
json.dump(res, open(os.path.join(OUT, "stats", "codetection_age_tests.json"), "w"), indent=1); print(json.dumps(res, indent=1))

# ---- Figures 6 and 7 (layout and colours follow manuscript v9) ----
import figstyle
n = len(TEN); O = np.zeros((n, n)); E = np.zeros((n, n)); S = np.zeros((n, n), bool)
Rq = R.set_index("Pair")
for i, j in itertools.combinations(range(n), 2):
    r = Rq.loc[f"{TEN[i]} + {TEN[j]}"]; O[i, j] = O[j, i] = r.Observed; E[i, j] = E[j, i] = r.exp_all; S[i, j] = r.q_all < 0.05
figstyle.figure6(TEN, [int(P[v].sum()) for v in TEN], O, E, S, os.path.join(OUT, "figures", "Figure6.png"))
sig_pairs = [(p_, "**" if q_ < 0.01 else "*") for p_, q_ in zip(pairs, ph) if q_ < 0.05]
sig_pairs.sort(key=lambda t: (t[0][1], -(t[0][1] - t[0][0])))
lab = [g.replace("-", "–") for g in AGE_LABELS]
figstyle.figure7(lab, [int(a.co[a.age_group == g].sum()) for g in AGE_LABELS], [int((a.age_group == g).sum()) for g in AGE_LABELS],
                 sig_pairs, f"Chi-square p {fmt_p(p_chi) if p_chi >= .001 else '<0.001'}", f"Trend p {fmt_p(p_trend) if p_trend >= .001 else '<0.001'}",
                 os.path.join(OUT, "figures", "Figure7.png"))
