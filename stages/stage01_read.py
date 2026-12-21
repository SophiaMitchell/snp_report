# Stage 1 — Read the genotype file: a CSV or tab-separated table with an rsID and a genotype column (a frequency column
# is used when present), or a raw 23andMe / AncestryDNA download. Gene, summary, chromosome and position columns are optional;
# a summary is read only for gene names. Nothing in the file's name or notes decides which conditions are reported.
# A file whose rows don't line up with its header, or with no recognisable rsID or genotype column, is repaired first (fix_csv.py).
import os, re, io, csv, json, datetime
from collections import Counter
import pandas as pd
from fix_csv import repair
RUN = os.environ["SNP_RUN"]; os.makedirs(RUN, exist_ok=True)
SRC = os.environ["SNP_INPUT"]
MAX_SNPS = int(os.environ.get("SNP_MAX", "2000"))
notes = []

def read_normally(path):
    """The file as a table of strings, or the reason it can't be split into columns that line up."""
    lines = open(path, encoding="utf-8-sig", errors="replace").read().splitlines()
    i, header = 0, None
    while i < len(lines) and (not lines[i].strip() or lines[i].lstrip().startswith("#")):   # comment block (23andMe, AncestryDNA)
        if re.search(r"(?i)\brsid\b", lines[i]): header = lines[i].lstrip("#").strip()      # 23andMe keeps its header in a comment
        i += 1
    body = ([header] if header else []) + [l for l in lines[i:] if l.strip()]
    if not body: raise SystemExit("The file has no rows.")
    seps = []
    try: seps.append(csv.Sniffer().sniff("\n".join(body[:200]), delimiters=",\t;|").delimiter)
    except csv.Error: pass
    for sep in dict.fromkeys(seps + ["\t", ",", ";", "|"]):
        rows = list(csv.reader(body, delimiter=sep, quotechar='"', skipinitialspace=True))
        width = len(rows[0])
        if width < 2: continue
        lined_up = sum(len(r) == width or (len(r) > width and not any(x.strip() for x in r[width:])) for r in rows)
        if lined_up < 0.95 * len(rows): continue                       # rows don't line up with the header
        if any(re.match(r"(?i)^rs\d+", c.strip()) for c in rows[0]):  # no header row: the first row is data
            rows = [[f"column {j + 1}" for j in range(width)]] + rows
        names, seen = [], {}
        for c in rows[0]:
            c = c.strip(); seen[c] = seen.get(c, 0) + 1; names.append(c if seen[c] == 1 else f"{c} ({seen[c]})")
        data = [[x.strip() for x in (r[:width] + [""] * (width - len(r)))] for r in rows[1:]]
        return pd.DataFrame(data, columns=names, dtype=str).fillna("")
    return "its rows don't split into columns that line up with the header"

RS, GT = r"(?i)^rs\d+", r"(?i)^\(?\s*(?:[ACGTDI0-]{1,2}|[ACGTDI0-]\s*[;/|, ]\s*[ACGTDI0-])\s*\)?$"
def find_columns(raw):
    """Which column holds what; ValueError if there's no usable rsID or genotype column."""
    norm = {c: re.sub(r"[^a-z0-9]+", "_", str(c).strip().lower()).strip("_") for c in raw.columns}
    def by_name(*keys, avoid=()):
        """The first column named exactly like a key, else the first whose name contains a key as a word; keys in priority order."""
        for exact in (True, False):
            for k in keys:
                for c, n in norm.items():
                    toks = n.split("_")
                    if (n == k if exact else k in toks) and not set(toks) & set(avoid): return c
        return None
    def share(col, pat):
        v = raw[col].astype(str).str.strip(); v = v[v != ""]
        return float(v.str.match(pat).mean()) if len(v) else 0.0
    rs_col = max(raw.columns, key=lambda c: share(c, RS))
    if share(rs_col, RS) < 0.5: raise ValueError("no column of rsIDs (rs numbers) was found")
    if share(rs_col, r"(?i)^rs\d+\s*\([^)]*$") >= 0.3: raise ValueError("the genotypes in the rsID column are cut off")
    embedded = share(rs_col, r"(?i)^rs\d+\s*\([^)]*\)") >= 0.5                          # Promethease style: rs123(A;G)
    gt_col = None
    if not embedded:
        gt_col = by_name("genotype", "genotypes", "gt", "call", "result", avoid=("freq", "frequency", "pct", "percent")) \
                 or next((c for c, n in norm.items() if n == "allele"), None)
        if gt_col is None or share(gt_col, GT) < 0.5:
            gt_col = next((c for c in raw.columns if c != rs_col and share(c, GT) >= 0.8), None)
    a1_col, a2_col = by_name("allele1", "allele_1"), by_name("allele2", "allele_2")
    if not (embedded or gt_col or (a1_col and a2_col)): raise ValueError("no genotype column was found")
    fr_col = by_name("freq", "frequency", "pct", "percent", "prevalence")
    if fr_col and share(fr_col, r"^\s*\d*\.?\d+\s*%?\s*$") < 0.5: fr_col = None
    return dict(rs_col=rs_col, embedded=embedded, gt_col=gt_col, a1_col=a1_col, a2_col=a2_col, fr_col=fr_col,
                gene_col=by_name("gene", "genes", "symbol"),
                sum_col=by_name("summary", "description", "notes", "note", "comment", "comments", "annotation", "details"),
                chr_col=by_name("chromosome", "chrom", "chr"), pos_col=by_name("position", "pos", "bp", "coordinate"))

raw = read_normally(SRC); why = raw if isinstance(raw, str) else None; cols = None
if why is None:
    try: cols = find_columns(raw)
    except ValueError as e: why = str(e)
if cols is None:                                                       # couldn't read it as it is: repair, then try again
    try:
        raw, fixes = repair(SRC); cols = find_columns(raw)
    except ValueError as e:
        head = open(SRC, "rb").read(160)
        raise SystemExit(f"Couldn't read the file: {why}, and repairing it didn't help ({e}).\nIts first bytes are: {head!r}\n"
                         "Try `python fix_csv.py FILE` to see the repair.")
    notes.append(f"The file couldn't be read as it was ({why}), so it was repaired first: " + "; ".join(fixes) + ".")
    print("Repaired before reading:", "; ".join(fixes))
globals().update(cols)

STOP = {"DNA", "RNA", "SNP", "SNPS", "GWAS", "OR", "CI", "HR", "BMI", "LDL", "HDL", "IGE", "CRP", "COPD", "ADHD", "HIV", "USA", "UK",
        "US", "AND", "THE", "FOR", "NOT", "NIH", "FDA", "MAF", "RISK", "HIGH", "LOW", "NORMAL", "GOOD", "BAD"}
def gene_tokens(text):   # gene-symbol-like words only; anything a note says about conditions is ignored
    toks = re.findall(r"\b[A-Z][A-Z0-9]{1,9}(?:-[A-Z0-9]{1,6})?\b", str(text))
    return [t for t in dict.fromkeys(toks) if t not in STOP and not re.fullmatch(r"[ACGT]+", t)]

rows, skipped, seen = [], [], set()
for _, r in raw.iterrows():
    cell = str(r[rs_col]).strip(); m = re.match(r"(?i)^(rs\d+)", cell)
    if not m: skipped.append("no rsID"); continue
    rs = m.group(1).lower()
    if rs in seen: skipped.append("repeated rsID"); continue
    if embedded: g = (re.search(r"\(([^)]*)\)", cell) or [None, ""])[1]
    elif gt_col: g = str(r[gt_col])
    else: g = f"{r[a1_col]}{r[a2_col]}"
    s = re.sub(r"[\s;/|,()]", "", str(g).upper())
    if s in {"", "-", "--", "0", "00", "NC", "NA", "N/A"}: skipped.append("no genotype call"); continue
    if set(s) <= {"D", "I"}: skipped.append("insertion/deletion, not a single-letter SNP"); continue
    if len(s) == 1 and s in "ACGT": s *= 2                                                # one copy (X, Y or MT)
    if len(s) != 2 or not set(s) <= set("ACGT"): skipped.append("unreadable genotype"); continue
    seen.add(rs)
    rows.append(dict(Name=cell, rsid=rs, a1=s[0], a2=s[1], freq_raw=str(r[fr_col]).strip() if fr_col else "",
                     Gene=str(r[gene_col]).strip() if gene_col else "",
                     genes_from_summary=",".join(gene_tokens(r[sum_col])) if sum_col else "",
                     Chrom=str(r[chr_col]).strip() if chr_col else "", Pos=str(r[pos_col]).strip() if pos_col else ""))
df = pd.DataFrame(rows)
if df.empty: raise SystemExit("No readable SNP genotypes in the file.")
if len(df) > MAX_SNPS:
    raise SystemExit(f"This file has {len(df):,} SNPs. Looking each one up online would take hours (and the GWAS Catalog would get "
                     f"{len(df):,} requests), so files over {MAX_SNPS:,} SNPs need the local-catalog mode described in README.md. "
                     "To run it anyway, raise the limit with --max-snps.")
vals = pd.to_numeric(df["freq_raw"].str.replace("%", "", regex=False), errors="coerce")
if vals.notna().any():
    pct = vals * (100 if vals.max() <= 1 else 1)                                          # fractions → percent
    df["Freq"] = [f"{v:g}" if pd.notna(v) else "" for v in pct]
else:
    df["Freq"] = ""
df = df.drop(columns="freq_raw")
df.to_csv(os.path.join(RUN, "genotypes.csv"), index=False)
used = {"rsID": rs_col, "genotype": rs_col if embedded else (gt_col or f"{a1_col} + {a2_col}"), "frequency": fr_col, "gene": gene_col,
        "summary (gene names only)": sum_col, "chromosome": chr_col, "position": pos_col}
cnt = Counter(skipped); d = datetime.date.today()
json.dump(dict(file=os.path.basename(SRC), date=f"{d.day} {d:%B %Y}", columns=used,
               columns_text="; ".join(f"{k}: {v}" for k, v in used.items() if v), n_parsed=len(df), n_skipped=len(skipped),
               skip_text="; ".join(f"{n} {why}" for why, n in cnt.most_common()), notes=notes),
          open(os.path.join(RUN, "input_format.json"), "w"))
print(len(df), "genotypes read;", len(skipped), "rows skipped", dict(cnt))
print("columns used:", {k: v for k, v in used.items() if v}, *notes)
