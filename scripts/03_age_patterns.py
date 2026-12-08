"""Table 4 (detection by age group) and Figure 4 (age profiles, cubic-spline logistic models)."""
from common import *
import statsmodels.formula.api as smf
import warnings; warnings.filterwarnings("ignore")

d, P = load()
a = d[d.age_years.notna()].copy()
Pa = P.loc[a.index]
rows = []
for v in TEN:
    ct = pd.crosstab(a.age_group, Pa[v])
    rows.append([v] + [f"{100*Pa[v][a.age_group==g].mean():.1f}" for g in AGE_LABELS] + [fmt_p(chi2_p(ct))])
cols = ["Virus"] + [f"{g} y (n={(a.age_group==g).sum():,})" for g in AGE_LABELS] + ["p across ages"]
t4 = pd.DataFrame(rows, columns=cols); save(t4, "Table4_detection_by_age.csv"); print(t4.to_string(index=False))

# Figure 4: logistic regression, natural cubic spline in age with 5 knots at age quantiles
# (5, 27.5, 50, 72.5, 95th percentiles), adjusted for sex, standardised over the cohort; layout follows manuscript v9.
import patsy, figstyle
V8 = [v for v in ["SARS-CoV-2", "Rhinovirus", "Influenza A", "Influenza B", "RSV", "Adenovirus", "Bocavirus", "hMPV"] if P[v].sum() >= 60]
a["age"] = a.age_years.astype(float); a["sex"] = a.female
knots = list(a.age.quantile([.05, .275, .5, .725, .95]).values)
grid = np.linspace(0, 60, 121); med = a.groupby("age_group").age.median()
formula_rhs = f"cr(age, knots={knots}) + sex"
panels = []
for i, v in enumerate(V8):
    a["y"] = Pa[v].astype(int)
    DI = patsy.dmatrix(formula_rhs, a).design_info
    Xa = np.asarray(patsy.build_design_matrices([DI], a)[0])
    beta, cov_b = firth_logit(Xa, a.y.values)            # Firth penalised fit keeps sparse tails stable
    Xg = np.stack([np.asarray(patsy.build_design_matrices([DI], a.assign(age=g))[0]) for g in grid])
    sig = lambda e: 1 / (1 + np.exp(-e))
    curve = sig(Xg @ beta).mean(axis=1)
    betas = np.random.default_rng(SEED + i).multivariate_normal(beta, cov_b, size=300)
    sims = np.array([sig(Xg @ b).mean(axis=1) for b in betas]); lo_, hi_ = np.percentile(sims, [2.5, 97.5], axis=0)
    gs = [a[a.age_group == g] for g in AGE_LABELS]
    panels.append(dict(name=v, n=int(P[v].sum()), x=grid, y=100 * curve, lo=100 * lo_, hi=100 * hi_, px=[med[g] for g in AGE_LABELS],
                       pk=[int(s_.y.sum()) for s_ in gs], pn=[len(s_) for s_ in gs]))
figstyle.figure4(panels, a.age.clip(upper=90).values, os.path.join(OUT, "figures", "Figure4.png"))
