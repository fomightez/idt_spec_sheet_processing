#!/usr/bin/env python3
"""
merge_extra_data_added_by_users_to_keep_with_row.py

Colleagues sometimes type extra notes into columns 4, 5, ... of the shared
primer sheet instead of the 'Comments' column (column 3). This script folds
that stray text into the Comments cell of the same row and OVERWRITES the
file it is pointed at.

Rules
-----
* Anything in columns 4+ (non-empty, whitespace-stripped) is appended to the
  Comments cell, separated by "; ". The tabs between them are discarded.
* If the Comments cell contains an "also listed as: ..." part, the new text is
  inserted BEFORE that part, so "; also listed as: ..." stays at the very end
  of the cell (which the downstream combining script relies on).
* The output has exactly three columns (Sequence, Name, Comments); the empty
  trailing tabs are dropped.
* Running it twice is harmless: after the first run there are no extra columns.
* By default, every piece of text found outside the first three columns is
  reported (file line number, row name, column letter, and the text) so you
  can check it with colleagues or hand-edit it afterwards. Use --quiet to
  suppress that listing (a one-line summary is still printed).

Usage
-----
    python merge_extra_data_added_by_users_to_keep_with_row.py ESTABLISHED_primer_list.tsv
    python merge_extra_data_added_by_users_to_keep_with_row.py ESTABLISHED_primer_list.tsv --quiet
"""

import argparse
import csv
import os
import re
import sys
import tempfile

import pandas as pd

# Matches "also listed as:" along with a preceding "; " if present.
ALSO_LISTED_RE = re.compile(r"(?:;\s*)?also listed as:", re.IGNORECASE)


def column_letter(index: int) -> str:
    """0-based column index -> spreadsheet letters (0 -> A, 26 -> AA)."""
    letters = ""
    index += 1
    while index:
        index, rem = divmod(index - 1, 26)
        letters = chr(ord("A") + rem) + letters
    return letters


def merge_comment(comment: str, extras: list[str]) -> str:
    """Insert `extras` into `comment`, keeping any 'also listed as:' part last."""
    comment = comment.strip()
    match = ALSO_LISTED_RE.search(comment)

    if match:
        prefix = comment[: match.start()].strip().rstrip(";").strip()
        tail = comment[match.start():].strip()
        suffix = re.sub(r"^;\s*", "", tail)  # leading "; " is re-added by the join
    else:
        prefix = comment.rstrip(";").strip()
        suffix = ""

    parts = [p for p in [prefix, *extras, suffix] if p]
    return "; ".join(parts)


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Fold text added in columns 4+ into the Comments column "
        "and overwrite the TSV file."
    )
    parser.add_argument("tsv_file", help="Path to the .tsv file (it will be overwritten)")
    parser.add_argument(
        "--quiet",
        action="store_true",
        help="Do not list the text found outside the first three columns "
        "(only a summary line is printed).",
    )
    args = parser.parse_args()
    path = args.tsv_file

    if not os.path.isfile(path):
        print(f"ERROR: file not found: {path}", file=sys.stderr)
        return 1

    # Find the widest row (so pandas doesn't choke on rows longer than the
    # first line) and remember which lines are completely empty.
    blank_lines = set()
    max_cols = 3
    with open(path, encoding="utf-8-sig", newline="") as fh:
        for line_no, line in enumerate(fh, start=1):
            stripped = line.rstrip("\r\n")
            if stripped == "":
                blank_lines.add(line_no)
            max_cols = max(max_cols, stripped.count("\t") + 1)

    # skip_blank_lines=False keeps one dataframe row per file line, so
    # row i is always file line i + 1 (used for the report below).
    df = pd.read_csv(
        path,
        sep="\t",
        header=None,
        names=range(max_cols),
        dtype=str,
        keep_default_na=False,   # keep empty cells as "" rather than NaN
        quoting=csv.QUOTE_NONE,  # treat quotes as ordinary characters
        encoding="utf-8-sig",
        skip_blank_lines=False,
    )

    out_rows = []
    merged_rows = 0
    merged_cells = 0

    for i, row in enumerate(df.itertuples(index=False, name=None)):
        line_no = i + 1
        if line_no in blank_lines:
            continue  # drop completely empty lines, as before

        seq, name, comment = row[0], row[1], row[2]
        extras_with_cols = [
            (column_letter(j), cell.strip())
            for j, cell in enumerate(row[3:], start=3)
            if cell.strip()
        ]
        extras = [text for _, text in extras_with_cols]

        if i == 0:
            # First line is the header (Sequence, Name, Comments): don't merge into it.
            if extras:
                shown = "" if args.quiet else ": " + " | ".join(extras)
                print(
                    f"WARNING: text found in the header row (line 1) was dropped{shown}",
                    file=sys.stderr,
                )
            out_rows.append((seq, name, comment))
            continue

        if extras:
            merged_rows += 1
            merged_cells += len(extras)
            if not args.quiet:
                label = name.strip() or seq.strip() or "(no name)"
                print(f"Line {line_no} [{label}]: merged into Comments:")
                for col, text in extras_with_cols:
                    print(f"    column {col}: {text}")
            comment = merge_comment(comment, extras)
        out_rows.append((seq, name, comment))

    # Write to a temp file in the same folder, then swap it in, so a crash
    # can't leave you with a half-written file.
    directory = os.path.dirname(os.path.abspath(path))
    fd, tmp_path = tempfile.mkstemp(dir=directory, suffix=".tmp")
    try:
        with os.fdopen(fd, "w", encoding="utf-8", newline="") as out:
            for seq, name, comment in out_rows:
                out.write(f"{seq}\t{name}\t{comment}\n")
        os.replace(tmp_path, path)
    except Exception:
        if os.path.exists(tmp_path):
            os.remove(tmp_path)
        raise

    print(
        f"Done. {len(out_rows) - 1} data rows; merged {merged_cells} piece(s) of extra text "
        f"from {merged_rows} row(s) into Comments."
    )
    print(f"Overwrote: {path}")
    return 0


if __name__ == "__main__":
    sys.exit(main())