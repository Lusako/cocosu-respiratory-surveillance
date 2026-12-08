"""Table 1, Table 2, Figure 1 (panels A-C) and Figure 2 (panels A-B).
Also writes the headline cohort statistics quoted in the Results text."""
import json
from common import *
import figstyle

d, P = load()
A, N = d[d.grp == "ARI"], d[d.grp == "non-ARI"]
cn = lambda s: f"{s.sum():,} ({100*s.mean():.1f}%)"

def row(label, f, cols=(A, N, d)):
    return [label] + [f(c) for c in cols]

yes = lambda df, c: (df[c] == "Yes")
hiv = lambda df: df[df.hiv_result.isin(["Positive", "Negative"])]
rows = [
    ["N", f"{len(A):,}", f"{len(N):,}", f"{len(d):,}"],
    row("Age, median (IQR), years", lambda c: f"{c.age_years.median():.0f} ({c.age_years.quantile(.25):.0f}–{c.age_years.quantile(.75):.0f})"),
    row("Female", lambda c: cn(c.sex == "Female")), row("Male", lambda c: cn(c.sex == "Male")),
]
for a in AGE_LABELS:
    rows.append(row(f"Age {a} years", lambda c, a=a: f"{(c.age_group == a).sum():,} ({100*(c.age_group == a).sum()/c.age_years.notna().sum():.1f}%)"))
rows += [
    row("Any virus detected", lambda c: cn(c.n_viruses > 0)),
    row("COVID-19 vaccine, any dose", lambda c: cn(yes(c, "covid_vaccinated"))),
    row("   One dose", lambda c: cn(c.covid_doses.astype(str).str.startswith("1"))),
    row("   Two doses", lambda c: cn(c.covid_doses.astype(str).str.startswith("2"))),
    row("HIV result known", lambda c: cn(c.hiv_result.isin(["Positive", "Negative"]))),
    row("HIV positive (of those with a result)", lambda c: f"{(hiv(c).hiv_result=='Positive').sum():,} ({100*(hiv(c).hiv_result=='Positive').mean():.1f}%)"),
    row("On ART (of HIV positive)", lambda c: f"{(hiv(c)[hiv(c).hiv_result=='Positive'].on_art=='Yes').sum():,} ({100*(hiv(c)[hiv(c).hiv_result=='Positive'].on_art=='Yes').mean():.1f}%)"),
    row("Hypertension", lambda c: cn(yes(c, "hypertension"))),
    row("Diabetes", lambda c: cn(yes(c, "diabetes"))),
    row("Asthma", lambda c: cn(yes(c, "asthma"))),
]
t1 = pd.DataFrame(rows, columns=["Characteristic", "ARI", "Symptomatic non-ARI", "Overall"])
save(t1, "Table1_characteristics.csv")

# Table 2
pa, pn = P.loc[A.index], P.loc[N.index]
def cmp(sa, sn):
    return chi2_p([[sa.sum(), (~sa).sum()], [sn.sum(), (~sn).sum()]])
t2 = []
for v in TEN:
    t2.append([v, cn(P[v]), cn(pa[v]), cn(pn[v]), cmp(pa[v], pn[v])])
for lab, f in [("Co-detection (2 or more viruses)", lambda x: x >= 2), ("Two viruses detected", lambda x: x == 2), ("Three viruses detected", lambda x: x == 3)]:
    t2.append([lab, cn(f(d.n_viruses)), cn(f(A.n_viruses)), cn(f(N.n_viruses)), cmp(f(A.n_viruses), f(N.n_viruses))])
t2 = pd.DataFrame(t2, columns=["Virus", "All (N=7,284)", "ARI", "Symptomatic non-ARI", "p"])
t2["p"] = t2["p"].map(fmt_p)
save(t2, "Table2_virus_detection.csv")
anyv = cmp(A.n_viruses > 0, N.n_viruses > 0)
json.dump({"n": len(d), "ari": len(A), "non_ari": len(N), "discordant": int((d.grp == "discordant").sum()),
           "any_virus": int((d.n_viruses > 0).sum()), "any_virus_ari_pct": 100*(A.n_viruses > 0).mean(),
           "any_virus_non_pct": 100*(N.n_viruses > 0).mean(), "any_virus_p": anyv,
           "influenza_c": int(P["Influenza C"].sum()), "parechovirus": int(P["Parechovirus"].sum()),
           "onset_window_days": ONSET_WINDOW_DAYS},
          open(os.path.join(OUT, "stats", "cohort_summary.json"), "w"), indent=1)

# ---------- Figures (layout and colours follow manuscript v9) ----------
hy = lambda x: x.replace("–", "-")
c5 = d[d.grp.isin(["ARI", "non-ARI"])]
ct = pd.crosstab(c5.age_group, c5.grp).reindex(AGE_LABELS)
tot = (ct["ARI"] + ct["non-ARI"]).values
SYMS = [("Cough", "sx_Cough"), ("Headache", "sx_Headache"), ("Runny nose", "sx_Runny nose (rhinorrhea)"),
        ("Myalgia", "sx_Muscle aches (myalgia)"), ("Fever", FEVER), ("Chest pain", "sx_Chest pain"),
        ("Abdominal pain", "sx_Abdominal pain"), ("Sore throat", "sx_Sore Throat"), ("Cough with sputum", "sx_Cough with sputum"),
        ("Diarrhoea", "sx_Diarrhoea"), ("Shortness of breath", "sx_Shortness of breath OR Tachypnoea"), ("Fatigue/malaise", "sx_Fatigue / Malaise")]
M = np.array([[100 * (d[col][d.age_group == a] == "Yes").mean() for _, col in SYMS] for a in AGE_LABELS])
figstyle.figure1([hy(a) for a in AGE_LABELS], (100 * ct["ARI"] / tot).values, tot,
                 {"ARI": ((A.n_viruses > 0).sum(), len(A)), "non-ARI": ((N.n_viruses > 0).sum(), len(N))},
                 M, [hy(a) + " y" for a in AGE_LABELS], [n for n, _ in SYMS], os.path.join(OUT, "figures", "Figure1.png"))
order = [v for v in TEN if P[v].sum() >= 40]
figstyle.figure2(order, {v: int(P[v].sum()) for v in order}, len(d),
                 {v: {"ARI": (int(pa[v].sum()), len(A)), "non-ARI": (int(pn[v].sum()), len(N))} for v in order},
                 os.path.join(OUT, "figures", "Figure2.png"))
print(t1.to_string(index=False)); print(t2.to_string(index=False))
