from pathlib import Path
import json
try:
    import openpyxl
except ImportError:
    import subprocess, sys
    subprocess.check_call([sys.executable, "-m", "pip", "install", "--quiet", "openpyxl>=3.1.0"])
    import openpyxl
from openpyxl import Workbook
from openpyxl.styles import Alignment, Font, PatternFill, Side, Border
from openpyxl.utils import get_column_letter

ROOT = Path(__file__).resolve().parent
OUTPUT = ROOT.parent / "03_Supplementary" / "NULLCAL_Table_S2_literature_auc_source_audit_v27.xlsx"
data = json.loads((ROOT / "literature_auc_source_audit_v27.json").read_text(encoding="utf-8"))
survey = json.loads((ROOT / "survey_results_v13.json").read_text(encoding="utf-8"))["papers"]
meta = {str(p["pmid"]): p for p in survey}

fields = ["pmid", "pmcid", "title", "source_scope", "n_candidate_values", "candidate_values",
          "n_verified_values", "verified_values", "excluded_candidate_values", "value_source_map",
          "max_auc_in_audited_set", "max_model_type", "max_evaluation_type", "audit_note"]
rows = []
for r in data["records"]:
    rows.append([
        r["pmid"], r["pmcid"], r["title"], "body_text_candidate_audit",
        r["n_candidate_values"], "; ".join(f"{v:.3f}" for v in r["candidate_values"]),
        r["n_verified_values"], "; ".join(f"{v:.3f}" for v in r["verified_values"]),
        "; ".join(f"{v:.3f}" for v in r["excluded_candidate_values"]),
        " | ".join(r["value_source_map"]), r["max_auc_in_audited_set"],
        r["max_model_type"], r["max_evaluation_type"], r["evidence"],
    ])
for pmid, value, note in [
    ("42265766", 0.800, "Frozen automatic 0.800 came from 'above 0.80' for several single genes in GSE6381; no exact narrative/caption AUC was reported. Excluded as a threshold-only record."),
    ("40918984", 0.750, "Frozen automatic 0.750 came from greater than/above 0.75 for 12 individual hub genes in training/internal test subsets from a 70%/30% split; not an exact AUC and not an external four-gene model. Excluded as a threshold-only record."),
]:
    p = meta[pmid]
    rows.append([pmid, p["pmcid"], p["title"], "threshold_only_exclusion", 1, f"{value:.3f}", 0, "", f"{value:.3f}", note, None, None, None, note])
a = data["abstract_extension"]
p = meta[a["pmid"]]
rows.append([
    a["pmid"], p["pmcid"], p["title"], "abstract_only_extension", 0, "", 1,
    f"{a['value']:.3f}", "", a["value_map"], a["value"], a["max_model_type"],
    a["max_evaluation_type"], a["evidence"],
])
assert len(rows) == 23
assert sum(r[6] for r in rows if r[3] == "body_text_candidate_audit") == 62
assert sum(1 for r in rows if r[3] == "body_text_candidate_audit" and r[6] > 0) == 19
assert sum(r[6] for r in rows) == 63


def xl_color(css_hex):
    value = css_hex.removeprefix("#").upper()
    if len(value) != 6:
        raise ValueError(css_hex)
    return "FF" + value

XL_PRIMARY = xl_color("#4472C4")
XL_WHITE = xl_color("#FFFFFF")
XL_BORDER = xl_color("#BFBFBF")
XL_LIGHT = xl_color("#D9E2F3")
wb = Workbook()
ws = wb.active
ws.title = "S2_auc_source_audit"
wb.properties.title = "NULLCAL Table S2 literature AUC source audit v27"
ws.append(fields)
for row in rows:
    ws.append(row)
header_fill = PatternFill("solid", fgColor=XL_PRIMARY)
light_fill = PatternFill("solid", fgColor=XL_LIGHT)
thin = Side(style="thin", color=XL_BORDER)
for cell in ws[1]:
    cell.fill = header_fill
    cell.font = Font(color=XL_WHITE, bold=True)
    cell.border = Border(bottom=thin)
    cell.alignment = Alignment(horizontal="center", vertical="center", wrap_text=True)
for r in range(2, 25):
    for c in range(1, 15):
        cell = ws.cell(r, c)
        cell.alignment = Alignment(vertical="top", horizontal="left", wrap_text=c in (2, 3, 6, 8, 9, 10, 14))
        if c in (5, 7):
            cell.number_format = "0"
            cell.alignment = Alignment(horizontal="center", vertical="top")
        elif c == 11:
            cell.number_format = "0.000"
            cell.alignment = Alignment(horizontal="right", vertical="top")
    if rows[r-2][3] == "abstract_only_extension":
        for c in range(1, 15): ws.cell(r, c).fill = light_fill
widths = {1:14, 2:16, 3:45, 4:26, 5:16, 6:30, 7:16, 8:30, 9:28, 10:65, 11:20, 12:20, 13:22, 14:65}
for c, width in widths.items(): ws.column_dimensions[get_column_letter(c)].width = width
ws.freeze_panes = "B2"
ws.auto_filter.ref = "A1:N24"
ws.sheet_view.showGridLines = True
wb.save(OUTPUT)
print(OUTPUT)
print(f"S2_auc_source_audit: {len(rows)} data rows x {len(fields)} columns")
