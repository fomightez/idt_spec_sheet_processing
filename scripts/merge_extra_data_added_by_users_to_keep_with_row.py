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

Usage
-----
    python merge_extra_data_added_by_users_to_keep_with_row.py ESTABLISHED_primer_list.tsv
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


def merge_comment(comment: str, extras: list[str]) -> str:
    """Insert `extras` into `comment`, keeping any 'also listed as:' part last."""
    comment = comment.strip()
    match = ALSO_LISTED_RE.search(comment)

    if match:
        prefix = comment[: match.start()].strip().rstrip(";").strip()
        tail = comment[match.start():].strip()
        tail = re.sub(r"^;\s*", "", tail)  # normalise; re-added below
        suffix = tail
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
    args = parser.parse_args()
    path = args.tsv_file

    if not os.path.isfile(path):
        print(f"ERROR: file not found: {path}", file=sys.stderr)
        return 1

    # Rows can have different numbers of fields; find the widest so pandas
    # doesn't choke on rows longer than the first line.
    with open(path, encoding="utf-8-sig", newline="") as fh:
        max_cols = max((line.rstrip("\r\n").count("\t") + 1 for line in fh), default=3)
    max_cols = max(max_cols, 3)

    df = pd.read_csv(
        path,
        sep="\t",
        header=None,
        names=range(max_cols),
        dtype=str,
        keep_default_na=False,   # keep empty cells as "" rather than NaN
        quoting=csv.QUOTE_NONE,  # treat quotes as ordinary characters
        encoding="utf-8-sig",
        skip_blank_lines=True,
    )

    out_rows = []
    merged_count = 0

    for i, row in enumerate(df.itertuples(index=False, name=None)):
        seq, name, comment = row[0], row[1], row[2]
        extras = [c.strip() for c in row[3:] if c.strip()]

        if i == 0:
            # First line is the header (Sequence, Name, Comments): don't merge into it.
            if extras:
                print(
                    "WARNING: extra text found in header row; it was dropped: "
                    + " | ".join(extras),
                    file=sys.stderr,
                )
            out_rows.append((seq, name, comment))
            continue

        if extras:
            comment = merge_comment(comment, extras)
            merged_count += 1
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

    print(f"Done. {len(out_rows) - 1} data rows; merged extra text into {merged_count} row(s).")
    print(f"Overwrote: {path}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
