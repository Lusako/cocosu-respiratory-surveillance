"""Bundle every table and every figure's source data into one Excel workbook (outputs/Source_data.xlsx):
one sheet per table and per figure, with a contents sheet."""
import glob
from common import *

order = []
def key(p):
    b = os.path.basename(p); return (0 if b.startswith("Table") and "S" not in b[5:6] else 1 if b.startswith("TableS") else 2 if b.startswith("Figure") and "S" not in b[6:7] else 3, b)
files = sorted(glob.glob(os.path.join(OUT, "tables", "*.csv")) + glob.glob(os.path.join(OUT, "source_data", "*.csv")), key=key)
rows, sheets = [], {}
for f in files:
    base = os.path.basename(f).replace("_source_data.csv", "").replace(".csv", "")
    short = base.split("_")[0]
    kind = "Figure source data" if "source_data" in f else "Table"
    sheets[short] = pd.read_csv(f); rows.append([short, kind, os.path.basename(f)])
with pd.ExcelWriter(os.path.join(OUT, "Source_data.xlsx")) as xw:
    pd.DataFrame(rows, columns=["Sheet", "Content", "CSV file"]).to_excel(xw, sheet_name="Contents", index=False)
    for k_, df_ in sheets.items(): df_.to_excel(xw, sheet_name=k_[:31], index=False)
print(len(sheets), "sheets written")
