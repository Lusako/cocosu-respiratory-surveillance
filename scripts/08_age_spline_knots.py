"""Sensitivity of the Fig. 4 age spline to the number of knots (manuscript Table S6).
Natural cubic splines (3-7 knots at Harrell-style percentiles) and a linear term, plain maximum likelihood,
adjusted for sex, fitted per virus for the eight viruses with >=60 detections; compared by AIC and BIC."""
import os, warnings
import pandas as pd
import statsmodels.formula.api as smf
from common import load, OUT
warnings.filterwarnings("ignore")
KN = {3: [.10, .50, .90], 4: [.05, .35, .65, .95], 5: [.05, .275, .50, .725, .95],
      6: [.05, .23, .41, .59, .77, .95], 7: [.025, .1833, .3417, .50, .6583, .8167, .975]}
VIRUSES = ["SARS-CoV-2", "Rhinovirus", "Influenza A", "Influenza B", "RSV", "Adenovirus", "Bocavirus", "hMPV"]
d, P = load()
a = d.copy(); a["sex"] = a["female"]
a = a[a.age_years.notna()].rename(columns={"age_years": "age"})
Pa = P.loc[a.index]
rows = []
for v in VIRUSES:
    a["y"] = Pa[v].astype(int).values
    ms = {"linear": smf.logit("y ~ age + sex", a).fit(disp=0, maxiter=500)}
    for k, q in KN.items():
        kn = list(a.age.quantile(q).values)
        ms[f"{k} knots"] = smf.logit(f"y ~ cr(age, knots={kn}) + sex", a).fit(disp=0, maxiter=500)
    for name, m in ms.items():
        rows.append(dict(virus=v, n_detected=int(a.y.sum()), n=len(a), model=name, n_params=int(m.df_model) + 1,
                         AIC=m.aic, BIC=m.bic, converged=bool(m.mle_retvals["converged"])))
R = pd.DataFrame(rows)
R["dAIC"] = R.AIC - R.groupby("virus").AIC.transform("min")
R["dBIC"] = R.BIC - R.groupby("virus").BIC.transform("min")
R.to_csv(os.path.join(OUT, "stats", "age_spline_knot_sensitivity.csv"), index=False)
print(R.pivot(index="virus", columns="model", values="dAIC").round(1))
