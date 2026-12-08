"""Figure 5 and Table 5: Firth-penalised logistic regression of virus detection on each symptom,
adjusted for age (linear) and sex; BH across all virus-symptom tests."""
import json
from common import *

d, P = load()
d["age_m"] = d.age_years.fillna(d.age_years.median())       # one participant has no age: median imputed
sxcols = [c for c in d.columns if c.startswith("sx_")]
prev = {c: (d[c] == "Yes").mean() for c in sxcols}
# The 11 symptoms modelled: those reported by >=3% of participants, excluding the non-specific
# "Other symptom" free-text category and joint pain (as in the manuscript's Figure 5).
EXCLUDE = {"sx_Other symptom", "sx_Joint pain (arthralgia)"}
SYM = sorted([c for c in sxcols if prev[c] >= 0.03 and c not in EXCLUDE], key=lambda c: -prev[c])
assert len(SYM) == 11
name = lambda c: "Fever" if c.startswith("sx_A history") else c[3:].replace(" (rhinorrhea)", "").replace(" OR Tachypnoea", "").replace("Shortness of breath", "Shortness of breath").replace("Muscle aches (myalgia)", "Myalgia")
rows = []
for v in TEN:
    y = P[v].astype(int).values
    for c in SYM:
        x = (d[c] == "Yes").astype(int).values
        n_pos = int(((x == 1) & (y == 1)).sum())
        X = np.column_stack([np.ones(len(d)), x, d.age_m.values, d.female.values])
        b, cov = firth_logit(X, y)
        se = np.sqrt(cov[1, 1]); z = b[1] / se
        rows.append(dict(Virus=v, Symptom=name(c), n_symptom_virus_pos=n_pos, OR=np.exp(b[1]), lo=np.exp(b[1] - 1.959964 * se),
                         hi=np.exp(b[1] + 1.959964 * se), p=2 * stats.norm.sf(abs(z))))
R = pd.DataFrame(rows); R["q"] = bh(R.p)
R["interpretable"] = R.n_symptom_virus_pos >= 3
R.to_csv(os.path.join(OUT, "stats", "symptom_virus_firth_all110.csv"), index=False)
sig = R[(R.q < 0.05) & R.interpretable].copy()
sig["Odds ratio (95% CI)"] = sig.apply(lambda r: f"{r.OR:.2f} ({r.lo:.2f}–{r.hi:.2f})", axis=1); sig["q"] = sig.q.map(fmt_p)
order = {v: i for i, v in enumerate(TEN)}
sig = sig.sort_values(["Virus", "p"], key=lambda s: s.map(order) if s.name == "Virus" else s)
save(sig[["Virus", "Symptom", "Odds ratio (95% CI)", "q"]], "Table5_significant_symptom_associations.csv")
print(len(R), "tests;", len(sig), "significant;", "symptoms:", [name(c) for c in SYM]); print(sig[["Virus", "Symptom", "Odds ratio (95% CI)", "q"]].to_string(index=False))

# Figure 5 (layout and colours follow manuscript v9)
M = R.pivot(index="Symptom", columns="Virus", values="OR").loc[[name(c) for c in SYM], TEN]
Q = R.pivot(index="Symptom", columns="Virus", values="q").loc[M.index, TEN]
I = R.pivot(index="Symptom", columns="Virus", values="interpretable").loc[M.index, TEN]
import figstyle
rows_ = [f"{k} ({100*prev[c]:.0f}%)" for k, c in zip(M.index, SYM)]
rows_ = [r.replace("Sore Throat", "Sore throat") for r in rows_]
figstyle.figure5(M.values.astype(float), Q.values.astype(float), I.values.astype(bool), rows_,
                 [f"{v}\n(n={P[v].sum()})" for v in TEN], os.path.join(OUT, "figures", "Figure5.png"))
json.dump({"n_tests": len(R), "n_significant": int(len(sig))}, open(os.path.join(OUT, "stats", "symptom_summary.json"), "w"))
