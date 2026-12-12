from pathlib import Path
try:
    import openpyxl
except ImportError:
    import subprocess, sys
    subprocess.check_call([sys.executable, "-m", "pip", "install", "--quiet", "openpyxl>=3.1.0"])
    import openpyxl
from openpyxl import Workbook
from openpyxl.styles import Alignment, Font, PatternFill, Side, Border
from openpyxl.utils import get_column_letter

OUTPUT = Path(__file__).resolve().parent / "NULLCAL_supplementary_tables_v27.xlsx"

def xl_color(css_hex: str) -> str:
    value = css_hex.removeprefix("#").upper()
    if len(value) != 6:
        raise ValueError(f"Expected #RRGGBB, got: {css_hex}")
    return "FF" + value

XL_PRIMARY = xl_color("#4472C4")
XL_WHITE = xl_color("#FFFFFF")
XL_BORDER = xl_color("#BFBFBF")

pilot_fields = ["scenario", "statistic", "pilot_file", "pilot_permutations", "pilot_null_median", "main_file", "main_permutations", "main_null_median", "absolute_difference", "within_0_005"]
pilot_rows = [
    ["Design A: pre/post reperfusion", "grid_maximum", "null_cal_A_time_v3_grouped.json", 200, 0.8849999999999999, "paired_oof/null_cal_A_time_paired_oof_1000.json", 1000, 0.88875, 0.0037500000000001, True],
    ["Design A: pre/post reperfusion", "single_fixed_reference", "null_cal_A_time_v3_grouped.json", 200, 0.7659374999999999, "paired_oof/null_cal_A_time_paired_oof_1000.json", 1000, 0.7728125000000001, 0.0068750000000001865, False],
    ["Design B: IRI phenotype", "grid_maximum", "null_cal_B_iri_v2.json", 200, 1.0, "paired_oof/null_cal_B_iri_paired_oof_1000.json", 1000, 1.0, 0.0, True],
    ["Design B: IRI phenotype", "single_fixed_reference", "null_cal_B_iri_v2.json", 200, 0.9603580562659846, "paired_oof/null_cal_B_iri_paired_oof_1000.json", 1000, 0.959079283887468, 0.0012787723785165905, True],
    ["GSE12720", "grid_maximum", "grid/null_GSE12720.json", 200, 1.0, "paired_oof/null_GSE12720_paired_oof_1000.json", 1000, 1.0, 0.0, True],
    ["GSE12720", "single_fixed_reference", "grid/null_GSE12720.json", 200, 1.0, "paired_oof/null_GSE12720_paired_oof_1000.json", 1000, 1.0, 0.0, True],
    ["GSE15480", "grid_maximum", "grid/null_GSE15480_v3_grouped.json", 200, 1.0, "paired_oof/null_GSE15480_paired_oof_1000.json", 1000, 1.0, 0.0, True],
    ["GSE15480", "single_fixed_reference", "grid/null_GSE15480_v3_grouped.json", 200, 1.0, "paired_oof/null_GSE15480_paired_oof_1000.json", 1000, 1.0, 0.0, True],
    ["GSE43974", "grid_maximum", "grid/null_GSE43974_v3_grouped.json", 200, 0.8339786956594215, "paired_oof/null_GSE43974_paired_oof_1000.json", 1000, 0.8372731644531484, 0.003294468793726857, True],
    ["GSE43974", "single_fixed_reference", "grid/null_GSE43974_v3_grouped.json", 200, 0.6749041236541237, "paired_oof/null_GSE43974_paired_oof_1000.json", 1000, 0.6776818104967506, 0.002777686842626914, True],
]

sub_fields = ["target_stratum", "draw_seed", "source_file", "n_samples", "n_donors", "n_positive_samples", "permutations", "observed_grid_max_auc", "null_grid_max_median", "null_grid_max_q95", "null_grid_max_max", "null_single_reference_median", "null_single_reference_q95", "p_grid_max", "p_single_reference", "n_living_donors"]
sub_rows = [
    [60, 7, "paired_oof/null_GSE43974_sub60_paired_oof.json", 61, 23, 8, 200, 1, 0.9957264957264957, 1, 1, 0.9525541125541126, 0.9915679951225773, 0.35323383084577115, 0.024875621890547265, 4],
    [60, 2, "paired_oof/null_GSE43974_sub60_s2_paired_oof.json", 62, 25, 8, 200, 1, 0.9964349376114082, 1, 1, 0.9643549815580892, 0.9979122318980809, 0.3880597014925373, 0.03980099502487562, 4],
    [60, 3, "paired_oof/null_GSE43974_sub60_s3_paired_oof.json", 60, 24, 10, 200, 1, 0.991111111111111, 1, 1, 0.9274519937173836, 0.9822530624300461, 0.18407960199004975, 0.004975124378109453, 6],
    [60, 4, "paired_oof/null_GSE43974_sub60_s4_paired_oof.json", 60, 25, 15, 200, 1, 0.9854497354497354, 1, 1, 0.9073056573056573, 0.9667053813395277, 0.10945273631840796, 0.004975124378109453, 8],
    [60, 5, "paired_oof/null_GSE43974_sub60_s5_paired_oof.json", 60, 24, 11, 200, 1, 0.9928977272727273, 1, 1, 0.942384403036577, 0.9852271681619508, 0.22885572139303484, 0.004975124378109453, 6],
    [100, 7, "paired_oof/null_GSE43974_sub100_paired_oof.json", 100, 41, 13, 200, 1, 0.9837449186991869, 0.9983388704318936, 1, 0.901517857142857, 0.9639769782913166, 0.024875621890547265, 0.004975124378109453, 7],
    [100, 2, "paired_oof/null_GSE43974_sub100_s2_paired_oof.json", 100, 40, 9, 200, 1, 0.9941860465116279, 1, 1, 0.9416445623342176, 0.9895833333333333, 0.1691542288557214, 0.024875621890547265, 5],
    [100, 3, "paired_oof/null_GSE43974_sub100_s3_paired_oof.json", 101, 39, 9, 200, 1, 0.9936220712481492, 1, 1, 0.9410464535464536, 0.9838383838383838, 0.16417910447761194, 0.004975124378109453, 5],
    [100, 4, "paired_oof/null_GSE43974_sub100_s4_paired_oof.json", 101, 38, 18, 200, 0.9953145917001339, 0.9763630229419703, 0.9939044651001173, 0.9993827160493827, 0.8712374581939799, 0.9364230769230769, 0.03980099502487562, 0.004975124378109453, 9],
    [100, 5, "paired_oof/null_GSE43974_sub100_s5_paired_oof.json", 101, 38, 10, 200, 1, 0.9912587412587412, 1, 1, 0.9321030398048951, 0.9758929179434798, 0.06965174129353234, 0.004975124378109453, 5],
    [150, 7, "paired_oof/null_GSE43974_sub150_paired_oof.json", 150, 59, 21, 200, 1, 0.9692381812707016, 0.9937590846560846, 0.99936, 0.8259833561597265, 0.9089619323553492, 0.004975124378109453, 0.004975124378109453, 11],
    [150, 2, "paired_oof/null_GSE43974_sub150_s2_paired_oof.json", 152, 59, 21, 200, 1, 0.9648750907818608, 0.9893705909008309, 0.9979259259259259, 0.8247299778005464, 0.8954095024748251, 0.004975124378109453, 0.004975124378109453, 11],
    [150, 3, "paired_oof/null_GSE43974_sub150_s3_paired_oof.json", 150, 59, 26, 200, 0.9984491315136477, 0.9646166043794084, 0.9907540851529199, 0.9985750926189798, 0.814603276277238, 0.8891368604913229, 0.009950248756218905, 0.004975124378109453, 13],
    [150, 4, "paired_oof/null_GSE43974_sub150_s4_paired_oof.json", 151, 57, 23, 200, 1, 0.9627765886489715, 0.988182040344797, 0.9988052568697731, 0.8204678067139862, 0.8919815668202765, 0.004975124378109453, 0.004975124378109453, 12],
    [150, 5, "paired_oof/null_GSE43974_sub150_s5_paired_oof.json", 151, 58, 21, 200, 1, 0.9681429206787293, 0.9869533849958976, 0.9963910761154856, 0.8338252815584641, 0.8973002754820937, 0.004975124378109453, 0.004975124378109453, 11],
    [200, 7, "paired_oof/null_GSE43974_sub200_paired_oof.json", 200, 78, 29, 200, 1, 0.9595530548060518, 0.9843564501036715, 0.9941520467836258, 0.7913680522376174, 0.867668066952964, 0.004975124378109453, 0.004975124378109453, 15],
    [200, 2, "paired_oof/null_GSE43974_sub200_s2_paired_oof.json", 202, 75, 29, 200, 1, 0.9528273809523811, 0.9806189019594301, 0.9949661790152589, 0.7828228664990269, 0.8607736097737332, 0.004975124378109453, 0.004975124378109453, 15],
    [200, 3, "paired_oof/null_GSE43974_sub200_s3_paired_oof.json", 201, 80, 30, 200, 0.9949317738791423, 0.9554475996606691, 0.9802201291408652, 0.9866512854317733, 0.7905432634202265, 0.8581843902671104, 0.004975124378109453, 0.004975124378109453, 16],
    [200, 4, "paired_oof/null_GSE43974_sub200_s4_paired_oof.json", 200, 77, 25, 200, 1, 0.9572812815926588, 0.9823176623778138, 0.9923529411764705, 0.7956639441301696, 0.8706392417826174, 0.004975124378109453, 0.004975124378109453, 13],
    [200, 5, "paired_oof/null_GSE43974_sub200_s5_paired_oof.json", 200, 76, 31, 200, 1, 0.9428104947880545, 0.9744451007791328, 0.9873251748251748, 0.7800632911392404, 0.8541011800699301, 0.004975124378109453, 0.004975124378109453, 16],
    [300, 7, "paired_oof/null_GSE43974_sub300_paired_oof.json", 300, 116, 49, 200, 0.9979673144158062, 0.9062064394194748, 0.9447166313559322, 0.9617675941080197, 0.7270318598750976, 0.8032312534573672, 0.004975124378109453, 0.004975124378109453, 25],
    [300, 2, "paired_oof/null_GSE43974_sub300_s2_paired_oof.json", 301, 116, 45, 200, 1, 0.9115465484141521, 0.9494013536435358, 0.9711224634596283, 0.7297861606606681, 0.8046154903539999, 0.004975124378109453, 0.004975124378109453, 23],
    [300, 3, "paired_oof/null_GSE43974_sub300_s3_paired_oof.json", 301, 113, 27, 200, 1, 0.9561016955292017, 0.9787409862840898, 0.9941617096276714, 0.7777635477622316, 0.8534204816101368, 0.004975124378109453, 0.004975124378109453, 14],
    [300, 4, "paired_oof/null_GSE43974_sub300_s4_paired_oof.json", 301, 112, 37, 200, 0.9994881244881245, 0.9250367547828848, 0.9612442292412102, 0.9679215686274509, 0.7379338621470313, 0.8192771084337349, 0.004975124378109453, 0.004975124378109453, 19],
    [300, 5, "paired_oof/null_GSE43974_sub300_s5_paired_oof.json", 300, 116, 39, 200, 1, 0.922387834989461, 0.960151644775534, 0.9669527250828064, 0.7407726125061413, 0.8038546528960839, 0.004975124378109453, 0.004975124378109453, 21],
    [400, 7, "paired_oof/null_GSE43974_sub400_paired_oof.json", 400, 154, 54, 200, 0.9987154784842647, 0.8802979552519812, 0.923974646043221, 0.940516005733397, 0.7081179341782169, 0.7826591079118872, 0.004975124378109453, 0.004975124378109453, 28],
    [400, 2, "paired_oof/null_GSE43974_sub400_s2_paired_oof.json", 400, 155, 66, 200, 0.9982761749228815, 0.86296918767507, 0.9042958708462716, 0.9300358422939068, 0.6959615960817487, 0.7551453808985594, 0.004975124378109453, 0.004975124378109453, 34],
    [400, 3, "paired_oof/null_GSE43974_sub400_s3_paired_oof.json", 402, 154, 46, 200, 1, 0.8962545718083736, 0.9385915801355059, 0.9502396600286604, 0.7210757416069516, 0.7979356873492309, 0.004975124378109453, 0.004975124378109453, 24],
    [400, 4, "paired_oof/null_GSE43974_sub400_s4_paired_oof.json", 401, 155, 56, 200, 0.9987060041407868, 0.874290632174153, 0.9158721805657194, 0.9476046611998273, 0.7065491734877627, 0.7681145796410859, 0.004975124378109453, 0.004975124378109453, 29],
    [400, 5, "paired_oof/null_GSE43974_sub400_s5_paired_oof.json", 400, 153, 46, 200, 0.9986489805944485, 0.8941741962271053, 0.9383904314445859, 0.9534642739390513, 0.7126019431961673, 0.7971583335179605, 0.004975124378109453, 0.004975124378109453, 24],
]

wb = Workbook()
wb.remove(wb.active)
wb.properties.title = "NULLCAL supplementary tables v27"
header_fill = PatternFill("solid", fgColor=XL_PRIMARY)
header_font = Font(color=XL_WHITE, bold=True)
thin_side = Side(style="thin", color=XL_BORDER)
header_border = Border(bottom=thin_side)

for sheet_name, fields, rows in [
    ("pilot_concordance", pilot_fields, pilot_rows),
    ("subsampling_per_draw", sub_fields, sub_rows),
]:
    ws = wb.create_sheet(sheet_name)
    ws.append(fields)
    for row in rows:
        ws.append(row)
    last_row = 1 + len(rows)
    last_col = len(fields)
    ws.freeze_panes = "A2"
    ws.auto_filter.ref = f"A1:{get_column_letter(last_col)}{last_row}"
    for cell in ws[1]:
        cell.fill = header_fill
        cell.font = header_font
        cell.border = header_border
        cell.alignment = Alignment(horizontal="center", vertical="center", wrap_text=True)
    for col_idx, field in enumerate(fields, 1):
        letter = get_column_letter(col_idx)
        if "file" in field:
            width = 52
        elif field in {"scenario", "statistic"}:
            width = 30
        else:
            width = min(max(len(field) + 2, 13), 28)
        ws.column_dimensions[letter].width = width
        for row_idx in range(2, last_row + 1):
            cell = ws.cell(row_idx, col_idx)
            if isinstance(cell.value, float):
                cell.number_format = "0.################"
            if isinstance(cell.value, bool):
                cell.alignment = Alignment(horizontal="center")
            elif "file" in field or field in {"scenario", "statistic"}:
                cell.alignment = Alignment(horizontal="left", vertical="top", wrap_text=True)
    ws.sheet_view.showGridLines = True

wb.save(OUTPUT)
print(OUTPUT)
print(f"pilot_concordance: {len(pilot_rows)} data rows x {len(pilot_fields)} columns")
print(f"subsampling_per_draw: {len(sub_rows)} data rows x {len(sub_fields)} columns")
