"""Build the de-identified analysis dataset from the raw REDCap export.

NOT part of run_all.sh: the raw export contains direct identifiers (participant and
sample IDs, dates of birth, staff PINs, free-text fields) and is not distributed.
Run this only if you hold the raw file:

    python scripts/00_deidentify_raw_data.py path/to/combined_17_06_2026_2.xlsx

It writes data/cocosu_analysis_dataset.csv, the file used by every other script.
"""
import sys
import pandas as pd

raw = pd.read_excel(sys.argv[1], sheet_name="Sheet1")

KEEP = {
    "Date": "enrolment_date",
    "Site Location": "site",
    "Gender": "sex",
    "Calculate_Age": "age_years",
    "Have you ever been tested for HIV?": "hiv_tested",
    "What was the result?": "hiv_result",
    "Are you on ART?": "on_art",
    "Hypertension": "hypertension",
    "Diabetes": "diabetes",
    "Asthma": "asthma",
    "Clinical suspicion of Acute Respiratory Infection": "clinician_suspects_ari",
    "Have you received the COVID-19 vaccine before?": "covid_vaccinated",
    "How many doses have you received?": "covid_doses",
}
SYMPTOMS = ["A history of self-reported feverishness or measured fever of ≥ 38°C", "Cough",
            "Cough with sputum", "Cough with hemoptysis", "Shortness of breath OR Tachypnoea",
            "Loss of taste", "Loss of smell", "Sore Throat", "Runny nose (rhinorrhea)", "Wheezing",
            "Chest pain", "Muscle aches (myalgia)", "Joint pain (arthralgia)", "Fatigue / Malaise",
            "Inability to walk", "Lower chest wall indrawing", "Headache",
            "Altered consciousness / confusion", "Seizures", "Abdominal pain", "Vomiting / Nausea",
            "Diarrhoea", "Conjunctivitis", "Skin rash", "Skin ulcers", "Lymphadenopathy", "Other symptom"]
VIRUS_CT = {"Covid": "ct_sars_cov_2", "Influenza A": "ct_influenza_a", "Influenza B": "ct_influenza_b",
            "Parainfluenza": "ct_parainfluenza", "Rhinovirus": "ct_rhinovirus",
            "Parecho Virus": "ct_parechovirus", "Respiratory syncytial virus": "ct_rsv",
            "Human metapneumovirus": "ct_hmpv", "Enteroviruses": "ct_enterovirus",
            "Adenovirus": "ct_adenovirus", "Bocavirus": "ct_bocavirus", "Influenza C": "ct_influenza_c"}

out = raw[list(KEEP)].rename(columns=KEEP)
for s in SYMPTOMS:
    out["sx_" + s] = raw[s]
# symptom onset date (day precision), assembled from the three eCRF fields
day = pd.to_numeric(raw["Date Day symptoms started"], errors="coerce")
yr = pd.to_numeric(raw["Year symptoms started"], errors="coerce")
mo = raw["Month symptoms started"].astype(str)
ok = day.notna() & yr.notna() & mo.str.match(r"^[A-Za-z]{3}$", na=False)
onset = pd.Series(pd.NaT, index=raw.index)
onset[ok] = pd.to_datetime(day[ok].astype(int).astype(str) + " " + mo[ok] + " " + yr[ok].astype(int).astype(str),
                           format="%d %b %Y", errors="coerce")
out["symptom_onset_date"] = onset
for k, v in VIRUS_CT.items():
    out[v] = pd.to_numeric(raw[k], errors="coerce")
out = out.sort_values("enrolment_date", kind="stable").reset_index(drop=True)
out.insert(0, "pid", [f"P{i+1:05d}" for i in range(len(out))])
out.to_csv("data/cocosu_analysis_dataset.csv", index=False, date_format="%Y-%m-%d")
print(out.shape)
