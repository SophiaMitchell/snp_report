"""fix_csv.py - repair a genotype CSV that can't be split into columns as it is.

run_pipeline.py calls repair() by itself when a file can't be read normally (its rows don't line up with the header, or
no rsID or genotype column can be found). It undoes the formatting problems seen in exported files:

  - quotes around fields, including curly quotes and quotes doubled by re-saving the file
  - the marker and its genotype in one cell: rs123(A;G), rs123(A,G), rs123 (A/G) or rs123 AG
  - alleles separated by a comma or semicolon instead of a slash, so a comma inside a cell no longer splits the row
  - an Index column at the front, which is dropped

It returns the table with the rsID in its own column and the genotype in a new column named "allele", written A/G,
plus a list of what it changed. To see the repaired file itself:

    python fix_csv.py INPUT.csv [-o CLEANED.csv]     (default output: INPUT_cleaned.csv)
"""
import argparse
import csv
import os
import re

import pandas as pd

CURLY = str.maketrans({"\u201c": '"', "\u201d": '"', "\u201e": '"', "\u201f": '"', "\u2033": '"', "\u00ab": '"', "\u00bb": '"'})
G = r"[ACGTDI0-]"
INLINE = re.compile(rf"(?i)\b(rs\d+)\s*[\(\[]\s*({G})\s*[,;:|]\s*({G})\s*[\)\]]")         # rs123(A,G) -> rs123(A/G)
CELL = re.compile(rf"(?i)^(rs\d+)\s*(?:[\(\[]\s*({G}{{1,2}}|{G}\s*[,;/|:\s]\s*{G})?\s*[\)\]]|[\s:]+({G}{{1,2}}|{G}\s*[,;/|:]\s*{G}))?$")


def genotype(text):
    """'A;G', 'A,G', 'AG', '(A/G)' -> 'A/G'; a single allele stays single; no-calls become '--'."""
    a = re.sub(r"[^ACGTDI0-]", "", (text or "").upper())
    if not a: return ""
    if set(a) <= set("-0"): return "--"
    return f"{a[0]}/{a[1]}" if len(a) == 2 else a


def _text(path):
    raw = open(path, "rb").read()
    if raw[:2] in (b"\xff\xfe", b"\xfe\xff"): return raw.decode("utf-16")
    if raw.count(b"\x00") > len(raw) // 4: return raw.decode("utf-16-le", errors="replace")      # UTF-16 without a byte-order mark
    return raw.decode("utf-8-sig", errors="replace")


def _clean(x):
    return x.strip().strip('"').strip("'").strip()


def repair(path):
    """Return (table, fixes): the repaired file as a pandas DataFrame of strings, and a list of what was changed."""
    fixes = []
    raw = open(path, "rb").read(3)
    text = _text(path)
    if raw[:2] in (b"\xff\xfe", b"\xfe\xff") or "\x00" in raw.decode("latin-1"): fixes.append("read as UTF-16 text")
    if text != text.translate(CURLY): fixes.append("curly quotes made straight")
    text = text.translate(CURLY).replace("\u00a0", " ")
    lines = [l for l in text.splitlines() if l.strip() and not l.lstrip().startswith("#")]
    if not lines: raise ValueError("the file has no rows")
    first = [next(csv.reader([l])) for l in lines[:50]]
    if all(len(r) == 1 for r in first) and any(re.search(r"[,\t;|]", r[0]) for r in first):   # each whole line wrapped in quotes
        lines = [r[0] if len(r) == 1 else l for l, r in ((l, next(csv.reader([l]))) for l in lines)]
        fixes.append("quotes wrapped around whole lines removed")
    if '"' in text: fixes.append("quotes around fields removed")
    n = sum(len(INLINE.findall(l)) for l in lines)
    if n:
        lines = [INLINE.sub(lambda m: f"{m.group(1)}({m.group(2)}/{m.group(3)})", l) for l in lines]
        fixes.append(f"alleles split by a comma or semicolon rewritten with a slash ({n} genotypes)")
    best = None                                                    # the delimiter that lines up the most rows with the header
    for sep in (",", "\t", ";", "|"):
        rows = list(csv.reader(lines, delimiter=sep, quotechar='"', skipinitialspace=True))
        width = len(rows[0]); fit = sum(len(r) == width for r in rows)
        if width >= 2 and (best is None or fit > best[0]): best = (fit, rows)
    if best is None: raise ValueError("no delimiter splits the rows into columns")
    rows = best[1]; header = [_clean(h) or f"column {j + 1}" for j, h in enumerate(rows[0])]
    if any(re.match(r"(?i)^rs\d+", h) for h in header):           # no header row
        header = [f"column {j + 1}" for j in range(len(header))]; rows = [header] + rows
    seen = {}
    for j, h in enumerate(header):                                 # make column names unique
        seen[h] = seen.get(h, 0) + 1
        if seen[h] > 1: header[j] = f"{h} ({seen[h]})"
    width, data, bad = len(header), [], 0
    for r in rows[1:]:
        r = [_clean(x) for x in r]
        if len(r) > width and not any(r[width:]): r = r[:width]                     # trailing empty fields
        if len(r) < width: r += [""] * (width - len(r))
        if len(r) != width: bad += 1; continue
        data.append(r)
    if bad: fixes.append(f"{bad} rows that still had extra fields were skipped")
    df = pd.DataFrame(data, columns=header, dtype=str).fillna("")
    if df.columns[0].strip().lower() == "index":
        df = df.drop(columns=df.columns[0]); fixes.append("Index column dropped")
    share = {c: df[c].str.match(r"(?i)^rs\d+").mean() for c in df.columns}
    col = max(share, key=share.get)
    if share[col] < 0.5: raise ValueError("no column of rsIDs (rs numbers)")
    parsed = [CELL.match(v.strip()) for v in df[col]]
    alleles = [genotype(m.group(2) or m.group(3)) if m else "" for m in parsed]
    if any(alleles):
        df[col] = [m.group(1).lower() if m else v for m, v in zip(parsed, df[col])]
        name = "allele" if "allele" not in df.columns else "allele (from marker)"
        df.insert(list(df.columns).index(col) + 1, name, alleles)
        fixes.append(f"genotypes moved out of the {col} column into a new '{name}' column")
    return df, fixes


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description="Repair a genotype CSV and write the cleaned copy.")
    ap.add_argument("input"); ap.add_argument("-o", "--output", help="cleaned file to write (default: INPUT_cleaned.csv)")
    a = ap.parse_args()
    df, fixes = repair(a.input)
    out = a.output or os.path.splitext(a.input)[0] + "_cleaned.csv"
    df.to_csv(out, index=False)
    print(f"{len(df)} rows written to {out}")
    for f in fixes: print("  -", f)
