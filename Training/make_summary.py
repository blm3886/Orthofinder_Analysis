"""Build Results/summary.xlsx: one column per run, so runs can be compared.

Reads every result .json in Results/Logistic/ and Results/Linear/, pairs them
up by run tag, and writes a sheet with one column per run. Run again after any
new run and the new column appears.

Run 1 is typed in below: its .json files were overwritten by run 2, before
timestamped filenames existed.

Usage:
    python make_summary.py
"""
import glob
import json
import os
from datetime import datetime

from openpyxl import Workbook
from openpyxl.styles import Alignment, Border, Font, PatternFill, Side

RESULTS = "/data2/bfernando/orthofinder_genetree_plants/Results"
OUTPUT = RESULTS + "/summary.xlsx"

FONT = "Arial"

# Run 1, recorded by hand: its .json files were overwritten by run 2 before
# timestamped filenames existed. Numbers from Training/RESULTS.md (PR #3) and
# the run logs of 15 Dec 2026.
RUN_1 = {
    "label": "run 1",
    "date": "2026-12-15",
    "run_tag": "(not timestamped)",
    "note": "typed in by hand: .json overwritten by run 2",
    "settings": "3,000 families, 20 D + 20 S per family, both classes from the SAME family",
    "n_train_pairs": 91029,
    "n_train_families": 2700,
    "n_validation_pairs": 10089,
    "n_validation_families": 300,
    "logistic_validation": 0.5680670341769275,
    "head_validation": 0.5715371331623276,
    "head_train": 0.6773463463017266,
    "best_step": None,                       # no early stopping in run 1
    "distance_error": 0.3892796039581299,
    "steps": 2000,
}


def parse_date(tag):
    """Dec15_1144 -> 2026-12-15. Returns the tag unchanged if it is not a stamp."""
    try:
        return datetime.strptime(tag, "%b%d_%H%M").replace(year=2026).strftime("%Y-%m-%d")
    except ValueError:
        return tag


PAIR_WITHIN_MINUTES = 90      # a baseline and a head started this close are one run

# Values for runs whose .json predates a field. Run 2 was fitted before
# n_train_families was added; these two were measured from its own sample on
# 15 Dec 2026 (sample_pairs with the same settings and seed).
KNOWN_EXTRAS = {
    "Dec15_1145": {"n_train_families": 14044, "n_validation_families": 1553},
}


def read_results(pattern):
    """[(when, tag, contents), ...] for every result .json matching `pattern`."""
    found = []
    for path in sorted(glob.glob(RESULTS + pattern)):
        contents = json.load(open(path))
        tag = (contents.get("run_tag") or os.path.basename(path)[:10]).rstrip("_")
        try:
            when = datetime.strptime(tag, "%b%d_%H%M").replace(year=2026)
        except ValueError:
            when = None
        found.append((when, tag, contents))
    return found


def collect_runs():
    """One dict per run, oldest first.

    The baseline and the head are separate processes, so their timestamps
    differ by a few minutes (11:44 and 11:45). Each head is therefore paired
    with the nearest baseline started within PAIR_WITHIN_MINUTES; anything left
    over is listed on its own.
    """
    logistics = read_results("/Logistic/*baseline_logreg.json")
    heads = read_results("/Linear/*pair_head.json")

    pairs = []
    unused = list(logistics)
    for when, tag, head in heads:
        match = None
        if when is not None:
            near = [l for l in unused
                    if l[0] is not None
                    and abs((l[0] - when).total_seconds()) <= PAIR_WITHIN_MINUTES * 60]
            if near:
                match = min(near, key=lambda l: abs((l[0] - when).total_seconds()))
                unused.remove(match)
        pairs.append((when, tag, head, match[2] if match else {}))

    for when, tag, logistic in unused:                  # a baseline with no head
        pairs.append((when, tag, {}, logistic))

    pairs.sort(key=lambda p: (p[0] is None, p[0] or datetime.min))

    runs = []
    for number, (when, tag, head, logistic) in enumerate(pairs, start=2):   # run 1 is typed in
        source = head or logistic
        settings = source.get("settings", {})

        families = settings.get("n_families")
        runs.append({
            "label": f"run {number}",
            "date": parse_date(tag),
            "run_tag": tag,
            "note": "",
            "settings": f"{'all' if families is None else f'{families:,}'} families, "
                        f"{settings.get('per_class')} D + {settings.get('per_class')} S per family, "
                        f"classes sampled INDEPENDENTLY",
            "n_train_pairs": source.get("n_train_pairs"),
            "n_train_families": source.get("n_train_families"),
            "n_validation_pairs": source.get("n_validation_pairs"),
            "n_validation_families": source.get("n_validation_families"),
            "logistic_validation": logistic.get("results", {}).get("validation", {}).get("balanced_accuracy"),
            "head_validation": head.get("results", {}).get("validation", {}).get("balanced_accuracy"),
            "head_train": head.get("results", {}).get("train", {}).get("balanced_accuracy"),
            "best_step": head.get("best_step"),
            "distance_error": head.get("results", {}).get("validation", {}).get(
                "distance_mean_absolute_error"),
            "steps": settings.get("steps"),
        })
        runs[-1].update(KNOWN_EXTRAS.get(tag, {}))      # fill fields its .json predates
    return [RUN_1] + runs


# --- rows of the sheet ----------------------------------------------------
# (label, key in the run dict, number format)
ROWS = [
    ("Run date",                        "date",                  None),
    ("Run tag",                         "run_tag",               None),
    ("Sampling",                        "settings",              None),
    (None, None, None),                                          # blank spacer
    ("Train pairs",                     "n_train_pairs",         "#,##0"),
    ("Train families (orthogroups)",    "n_train_families",      "#,##0"),
    ("Validation pairs",                "n_validation_pairs",    "#,##0"),
    ("Validation families",             "n_validation_families", "#,##0"),
    (None, None, None),
    ("Logistic regression (validation)", "logistic_validation",  "0.0%"),
    ("Linear head (validation)",        "head_validation",       "0.0%"),
    ("Linear head (train)",             "head_train",            "0.0%"),
    ("Head train - validation gap",     "GAP_FORMULA",           "0.0%"),
    (None, None, None),
    ("Training steps",                  "steps",                 "#,##0"),
    ("Best step kept (early stopping)", "best_step",             "#,##0"),
    ("Distance mean absolute error",    "distance_error",        "0.000"),
    (None, None, None),
    ("Always-S floor (validation)",     "FLOOR",                 "0.0%"),
]


def build():
    runs = collect_runs()
    book = Workbook()
    sheet = book.active
    sheet.title = "Summary"

    title = Font(name=FONT, size=13, bold=True)
    header = Font(name=FONT, size=11, bold=True)
    plain = Font(name=FONT, size=11)
    note_font = Font(name=FONT, size=9, italic=True, color="666666")
    header_fill = PatternFill("solid", fgColor="DDE5EE")
    thin = Side(style="thin", color="BBBBBB")

    sheet["A1"] = "Ortholog (S) vs paralog (D) from ESM C embeddings - run summary"
    sheet["A1"].font = title
    sheet["A2"] = ("Balanced accuracy = mean of (paralogs caught) and (orthologs kept). "
                   "Read the validation rows; 50% is the floor.")
    sheet["A2"].font = note_font

    head_row = 4
    sheet.cell(head_row, 1, "Metric").font = header
    sheet.cell(head_row, 1).fill = header_fill
    for column, run in enumerate(runs, start=2):
        cell = sheet.cell(head_row, column, run["label"])
        cell.font = header
        cell.fill = header_fill
        cell.alignment = Alignment(horizontal="center")

    row_of = {}
    row = head_row + 1
    for label, key, number_format in ROWS:
        if label is None:
            row += 1
            continue
        row_of[key] = row
        name_cell = sheet.cell(row, 1, label)
        name_cell.font = header if key in ("head_validation",) else plain
        name_cell.border = Border(bottom=thin)

        for column, run in enumerate(runs, start=2):
            cell = sheet.cell(row, column)
            cell.font = header if key == "head_validation" else plain
            cell.alignment = Alignment(horizontal="center")
            cell.border = Border(bottom=thin)
            if number_format:
                cell.number_format = number_format

            if key == "GAP_FORMULA":
                # a computed row: keep it a formula so it follows its inputs
                letter = cell.column_letter
                cell.value = f"={letter}{row_of['head_train']}-{letter}{row_of['head_validation']}"
            elif key == "FLOOR":
                cell.value = 0.5
            else:
                value = run.get(key)
                cell.value = "n/a" if value is None else value
        row += 1

    # notes
    row += 1
    sheet.cell(row, 1, "Notes").font = header
    row += 1
    notes = [
        "Only CROSS-SPECIES pairs are used. Same-species pairs are ~100% D "
        "(1,781,802 of 1,782,515) and are covered by the rule 'same species -> paralog'.",
        "Logistic regression is the baseline: 4 numbers per pair (cosine + euclidean, per layer). "
        "The linear head gets all 4,608 features and also predicts tree distance.",
        "Train rows are shown only to reveal overfitting. A large train - validation gap means "
        "the model is memorising.",
        "Reference, measured 14 Dec 2026: the best single cut-off on the TRUE tree distance "
        "reaches only 67.3% balanced, and it reads the answer off the tree being predicted.",
        "Distance error is comparable to the spread of the distances themselves (std ~0.73): "
        "above that, the model is no better than predicting the average.",
        "Run 1 was typed in by hand; its .json files were overwritten by run 2, before "
        "timestamped filenames existed. Source: Training/RESULTS.md and the run logs, 15 Dec 2026.",
        "Run 2 kept the weights from step 200, chosen on S/D alone, which left the distance "
        "output barely trained (1.185 against 0.370 at step 2000).",
        f"Built by Training/make_summary.py from the .json files in {RESULTS}.",
    ]
    for note in notes:
        cell = sheet.cell(row, 1, "- " + note)
        cell.font = note_font
        cell.alignment = Alignment(wrap_text=True, vertical="top")
        sheet.row_dimensions[row].height = 26
        sheet.merge_cells(start_row=row, start_column=1, end_row=row, end_column=2 + len(runs))
        row += 1

    sheet.column_dimensions["A"].width = 34
    for column in range(2, 2 + len(runs)):
        sheet.column_dimensions[sheet.cell(1, column).column_letter].width = 42
    sheet.freeze_panes = "B5"

    book.save(OUTPUT)
    print(f"wrote {OUTPUT} with {len(runs)} runs")


if __name__ == "__main__":
    build()
