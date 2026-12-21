# Stage 5 — Put genotypes and reported risk alleles on the same DNA strand (+ strand of GRCh38)
import os, re, json, math, pandas as pd
RUN = os.environ["SNP_RUN"]
geno = pd.read_csv(os.path.join(RUN, "genotypes.csv"), dtype=str).fillna("")
assoc = pd.read_json(os.path.join(RUN, "assoc_flat.json"), dtype={"pmid": str, "p": str, "rf": str})
ids = json.load(open(os.path.join(RUN, "gnomad_ids.json")))
afs = json.load(open(os.path.join(RUN, "gnomad_af.json")))
studies = json.load(open(os.path.join(RUN, "gwas_studies.json")))
COMP = dict(A="T", C="G", G="C", T="A")

# the SNP's main allele pair on the + strand = gnomAD reference + its most common alternate allele
plus = {}
for rs, r in ((rs, ids[rs]) for rs in geno.rsid if rs in ids):
    best = None
    for vid in r.get("variant_ids", []):
        c, pos, ref, alt = vid.split("-"); af = afs.get(vid, {}).get("af")
        if best is None or (af or 0) > (best["alt_af"] or 0):
            best = dict(chrom=c, pos=int(pos), ref=ref, alt=alt, alt_af=af)
    plus[rs] = best
def is_pal(p): return {p["ref"], p["alt"]} in ({"A", "T"}, {"C", "G"})      # A/T or C/G: both strands use the same letters
def plus_af(rs, a):
    p = plus[rs]
    return p["alt_af"] if a == p["alt"] else (1 - p["alt_af"] if a == p["ref"] else None)

G = geno.set_index("rsid")
def align_genotype(rs):
    if rs not in plus: return None, "not looked up (no GWAS Catalog association)"
    p = plus[rs]; pair = {p["ref"], p["alt"]}; a1, a2 = G.loc[rs, "a1"], G.loc[rs, "a2"]
    if not is_pal(p):
        if {a1, a2} <= pair: return [a1, a2], "file already on the + strand"
        if {COMP[a1], COMP[a2]} <= pair: return [COMP[a1], COMP[a2]], "file on the − strand; flipped"
        return None, "letters don't match gnomAD alleles"
    if a1 != a2: return [a1, a2], "A/T or C/G SNP, heterozygous (strand doesn't matter)"
    fp, fm = plus_af(rs, a1) ** 2, plus_af(rs, COMP[a1]) ** 2                   # genotype frequency under each reading
    f = G.loc[rs, "Freq"]
    if f:                                       # the file's own genotype frequency decides, when it clearly fits one reading better
        obs = float(f) / 100; dp, dm = abs(fp - obs), abs(fm - obs)
        if dp < 0.5 * dm: return [a1, a2], "C/G-type SNP; + strand chosen by genotype frequency"
        if dm < 0.5 * dp: return [COMP[a1], COMP[a2]], "C/G-type SNP; − strand chosen by genotype frequency"
    if fp > 100 * fm: return [a1, a2], "C/G-type SNP; other reading would be a genotype seen in <1 in 10,000"
    if fm > 100 * fp: return [COMP[a1], COMP[a2]], "C/G-type SNP; − strand chosen by frequency"
    return None, "C/G-type SNP; strand unresolved"

def parse_raf(x):
    try:
        v = float(x); return v if 0 < v < 1 else None
    except (TypeError, ValueError): return None

def align_effect(rs, ea, raf):
    if rs not in plus or ea not in COMP: return None
    p = plus[rs]; pair = {p["ref"], p["alt"]}
    if not is_pal(p):
        return ea if ea in pair else (COMP[ea] if COMP[ea] in pair else None)
    if raf is None or abs(raf - 0.5) < 0.1: return None                          # A/T or C/G SNP: strand needs a clear frequency
    minor = p["alt"] if p["alt_af"] < 0.5 else p["ref"]
    return minor if raf < 0.5 else (pair - {minor}).pop()

def sample_counts(g):
    s = str((studies.get(g) or {}).get("initial_sample_size", ""))
    cases = sum(int(x.replace(",", "")) for x in re.findall(r"(\d[\d,]*)\s+[^,\d]*?cases", s))
    total = sum(int(x.replace(",", "")) for x in re.findall(r"(\d[\d,]*)", s))
    return cases, total

snp_align = {rs: dict(zip(("gt", "note"), align_genotype(rs))) for rs in geno.rsid}
assoc["p"] = [f"{float(m):g}e{int(e)}" for m, e in zip(assoc.pmant, assoc.pexp)]
assoc["raf_num"] = assoc["rf"].map(parse_raf)
assoc["ea_plus"] = [align_effect(rs, ea, parse_raf(rf)) for rs, ea, rf in zip(assoc.rsid, assoc.ea, assoc.rf)]
assoc["cases"], assoc["n_total"] = zip(*assoc["gcst"].map(sample_counts))
assoc["ancestry"] = assoc["gcst"].map(lambda g: "; ".join(re.sub(r"^\d+\s+", "", x) for x in ((studies.get(g) or {}).get("discovery_ancestry") or [])))
assoc["log10p"] = [math.log10(float(m)) + e if float(m) > 0 else e for m, e in zip(assoc.pmant, assoc.pexp)]

json.dump(plus, open(os.path.join(RUN, "plus_strand.json"), "w"))
json.dump(snp_align, open(os.path.join(RUN, "snp_alignment.json"), "w"))
assoc.to_json(os.path.join(RUN, "assoc_aligned.json"), orient="records")
print(pd.Series([v["note"] for v in snp_align.values()]).value_counts().to_string())
print("associations with an aligned risk allele:", int(assoc.ea_plus.map(lambda x: isinstance(x, str)).sum()), "of", len(assoc))
