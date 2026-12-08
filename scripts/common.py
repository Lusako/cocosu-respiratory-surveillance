"""Shared definitions: data loading, ARI classification, virus flags, statistics helpers."""
import os
import numpy as np
import pandas as pd
from scipy import stats, optimize

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(ROOT, "data", "cocosu_analysis_dataset.csv")
OUT = os.path.join(ROOT, "outputs")
for sub in ("tables", "figures", "stats"):
    os.makedirs(os.path.join(OUT, sub), exist_ok=True)

ONSET_WINDOW_DAYS = 14          # symptom onset 0-14 days before sample (manuscript v9)
SEED = 20260101
N_PERM = int(os.environ.get("COCOSU_NPERM", 5000))   # manuscript: 5,000; set COCOSU_NPERM=100000 for the precision check

VIRUS_COLS = {  # dataset column -> display name
    "ct_sars_cov_2": "SARS-CoV-2", "ct_rhinovirus": "Rhinovirus", "ct_influenza_a": "Influenza A",
    "ct_bocavirus": "Bocavirus", "ct_rsv": "RSV", "ct_influenza_b": "Influenza B",
    "ct_adenovirus": "Adenovirus", "ct_hmpv": "hMPV", "ct_enterovirus": "Enterovirus",
    "ct_parainfluenza": "Parainfluenza", "ct_parechovirus": "Parechovirus", "ct_influenza_c": "Influenza C"}
TEN = ["SARS-CoV-2", "Rhinovirus", "Influenza A", "Bocavirus", "RSV", "Influenza B",
       "Adenovirus", "hMPV", "Enterovirus", "Parainfluenza"]       # viruses analysed in detail
FEVER = "sx_A history of self-reported feverishness or measured fever of ≥ 38°C"
AGE_BINS = [-1, 4.999, 14.999, 24.999, 44.999, 200]
AGE_LABELS = ["0–4", "5–14", "15–24", "25–44", "45+"]


def load():
    """Return (d, P): d = participants with >=1 reported symptom (the analysis cohort),
    P = boolean virus-detection matrix (detected = Ct value present) aligned to d."""
    raw = pd.read_csv(DATA, parse_dates=["enrolment_date", "symptom_onset_date"])
    sx = [c for c in raw.columns if c.startswith("sx_")]
    yes = lambda c: raw[c] == "Yes"
    any_sx = np.zeros(len(raw), bool)
    for c in sx:
        any_sx |= yes(c).values
    d = raw[any_sx].copy().reset_index(drop=True)
    yes = lambda c: d[c] == "Yes"
    # consensus ARI definition
    lag = (d["enrolment_date"] - d["symptom_onset_date"]).dt.days
    resp = yes("sx_Cough") | yes("sx_Sore Throat") | yes("sx_Shortness of breath OR Tachypnoea") | yes("sx_Runny nose (rhinorrhea)")
    crit = resp & lag.between(0, ONSET_WINDOW_DAYS)
    clin = yes("clinician_suspects_ari")
    d["grp"] = np.where(crit & clin, "ARI", np.where(~crit & ~clin, "non-ARI", "discordant"))
    d["age_group"] = pd.cut(d["age_years"], AGE_BINS, labels=AGE_LABELS)
    P = pd.DataFrame({v: d[c].notna() for c, v in VIRUS_COLS.items()})
    d["n_viruses"] = P.sum(axis=1)
    d["female"] = (d["sex"] == "Female").astype(int)
    return d, P


def wilson(k, n, z=1.959964):
    if n == 0:
        return (np.nan, np.nan)
    p = k / n
    den = 1 + z**2 / n
    c = (p + z**2 / (2 * n)) / den
    h = z * np.sqrt(p * (1 - p) / n + z**2 / (4 * n**2)) / den
    return (c - h, c + h)


def chi2_p(table):
    t = np.asarray(table)
    return stats.chi2_contingency(t, correction=False)[1]


def bh(p):
    p = np.asarray(p, float)
    n = len(p)
    o = np.argsort(p)
    q = np.empty(n)
    q[o] = np.minimum.accumulate((p[o] * n / (np.arange(n) + 1))[::-1])[::-1]
    return np.minimum(q, 1)


def holm(p):
    p = np.asarray(p, float)
    n = len(p)
    o = np.argsort(p)
    q = np.empty(n)
    q[o] = np.minimum(np.maximum.accumulate((n - np.arange(n)) * p[o]), 1)
    return q


def firth_logit(X, y, max_iter=100, tol=1e-8):
    """Firth penalised logistic regression. X includes intercept column. Returns beta, cov."""
    X = np.asarray(X, float); y = np.asarray(y, float)
    b = np.zeros(X.shape[1])
    for _ in range(max_iter):
        eta = np.clip(X @ b, -30, 30)
        p = 1 / (1 + np.exp(-eta))
        W = p * (1 - p)
        XtWX = X.T @ (X * W[:, None])
        inv = np.linalg.inv(XtWX)
        h = np.einsum("ij,jk,ik->i", X, inv, X) * W
        U = X.T @ (y - p + h * (0.5 - p))
        step = inv @ U
        # step-halving to keep steps bounded
        m = np.max(np.abs(step))
        if m > 5:
            step *= 5 / m
        b = b + step
        if np.max(np.abs(step)) < tol:
            break
    eta = np.clip(X @ b, -30, 30)
    p = 1 / (1 + np.exp(-eta))
    W = p * (1 - p)
    cov = np.linalg.inv(X.T @ (X * W[:, None]))
    return b, cov


def fmt_p(p):
    return "<0.001" if p < 0.001 else (f"{p:.3f}" if p < 0.1 else f"{p:.2f}")


def save(df, name):
    df.to_csv(os.path.join(OUT, "tables", name), index=False)
