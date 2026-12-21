# Stage 6 — Group associations into conditions and score them under every evidence setting
import os, json, math, re, pandas as pd
from statistics import NormalDist
RUN = os.environ["SNP_RUN"]; ND = NormalDist()
assoc = pd.read_json(os.path.join(RUN, "assoc_aligned.json"), dtype={"pmid": str, "p": str, "rf": str})
plus = json.load(open(os.path.join(RUN, "plus_strand.json")))
snp_align = json.load(open(os.path.join(RUN, "snp_alignment.json")))
geno = pd.read_csv(os.path.join(RUN, "genotypes.csv"), dtype=str).fillna("").set_index("rsid")

BUCKETS = {   # known synonyms: catalog trait labels that mean the same condition (applies to any file)
  "Asthma (any age of onset)": {"asthma"},
  "Childhood-onset asthma": {"childhood onset asthma"},
  "Adult-onset asthma": {"adult onset asthma"},
  "Childhood asthma with severe attacks": {"asthma exacerbation measurement"},
  "Allergic disease (hay fever, eczema and/or asthma)": {"allergic disease", "allergic rhinitis; Eczematoid dermatitis", "seasonal allergic rhinitis; asthma"},
  "Atopic eczema": {"atopic eczema", "Eczematoid dermatitis"},
  "Allergic sensitization": {"allergic sensitization measurement"},
  "Nasal polyps": {"nasal cavity polyp"},
  "Psoriasis": {"psoriasis", "cutaneous psoriasis measurement; psoriasis"},
  "Ankylosing spondylitis": {"ankylosing spondylitis"},
  "Ulcerative colitis": {"ulcerative colitis"},
  "Primary biliary cholangitis": {"primary biliary cholangitis"},
  "Cervical cancer": {"cervical carcinoma"},
}
TRAIT2COND = {t: c for c, ts in BUCKETS.items() for t in ts}
NOT_CONDITION = re.compile(r"(?i)\b(measurement|colou?r|level|levels|amount|count|percentage|ratio|response|use|family history|parental)\b|stage$")
def condition_for(trait):          # any other single trait becomes its own condition; multi-trait analyses, measurements,
    if trait in TRAIT2COND: return TRAIT2COND[trait]       # colours, stages, drug responses, medication use and relatives' history don't
    if not trait or ";" in trait or NOT_CONDITION.search(trait): return None
    return trait[:1].upper() + trait[1:]
FAMILY = {c: "asthma" for c in list(BUCKETS)[:4]} | {c: "allergy" for c in list(BUCKETS)[4:7]}   # related conditions count as replication
fam = lambda c: FAMILY.get(c, c)
EXCLUDE = {"GCST90244765": "asthma within cardiovascular-disease patients only", "GCST006911": "moderate/severe asthma only",
           "GCST007797": "case-vs-case (childhood vs adult onset)", "GCST90271348": "cross-vasculitis pleiotropy analysis",
           "GCST90102597": "asthma–COPD overlap", "GCST90652529": "asthma OR chronic rhinosinusitis combined",
           "GCST90269783": "broad upper-respiratory disorder category"}
studies = json.load(open(os.path.join(RUN, "gwas_studies.json")))
EXCL_WORDS = ("pleiotropy", " vs ", " versus ", "interaction", "conditional")      # designs that aren't one condition vs. controls
EXCL_ALL = set(EXCLUDE) | {g for g, s in studies.items() if s and any(w in (s.get("disease_trait") or "").lower() for w in EXCL_WORDS)}
BASELINE = {"Asthma (any age of onset)": (0.137, "US adults ever diagnosed with asthma: 13.7% (CDC NHIS 2021)")}
LOCUS_NAME = {"rs13408661": "IL1RL1", "rs1420101": "IL1RL1", "rs10197862": "IL1RL1", "rs1837253": "TSLP",   # display names for well-known loci
  "rs2244012": "IL13 / RAD50", "rs1800925": "IL13 / RAD50", "rs20541": "IL13 / RAD50",
  "rs8067378": "GSDMB / ORMDL3 (17q21)", "rs8069176": "GSDMB / ORMDL3 (17q21)", "rs2305480": "GSDMB / ORMDL3 (17q21)", "rs7216389": "GSDMB / ORMDL3 (17q21)",
  "rs146597587": "IL33", "rs4129267": "IL6R", "rs9268516": "HLA class II region", "rs6967330": "CDHR3",
  "rs4950928": "CHI3L1", "rs2251746": "FCER1A", "rs3741240": "SCGB1A1 (CC16)", "rs2278206": "INPP4A", "rs1978331": "LTA4H"}
snps = sorted({rs for rs in assoc.rsid if rs in plus and plus[rs]}, key=lambda r: (plus[r]["chrom"], plus[r]["pos"]))
clusters, cur = [], []
for rs in snps:                    # one locus = SNPs within 500 kb of their neighbour on the same chromosome
    if cur and (plus[rs]["chrom"] != plus[cur[-1]]["chrom"] or plus[rs]["pos"] - plus[cur[-1]]["pos"] > 500_000):
        clusters.append(cur); cur = []
    cur.append(rs)
if cur: clusters.append(cur)
LOCUS_OF, used_names = {}, set()
for cl in clusters:
    named = [LOCUS_NAME[r] for r in cl if r in LOCUS_NAME]
    genes = [g.strip() for gs in assoc[assoc.rsid.isin(cl)].mapped_genes.fillna("") for g in re.split(r"[;,]", str(gs)) if g.strip()]
    filed = [g for r in cl for g in ([geno.loc[r, "Gene"]] if geno.loc[r, "Gene"] else [])
             + [t for t in str(geno.loc[r, "genes_from_summary"]).split(",") if t and t in genes]]   # the file's gene, where the catalog agrees
    name = named[0] if named else filed[0] if filed else (max(sorted(set(genes)), key=genes.count) if genes else f"chr{plus[cl[0]]['chrom']}:{plus[cl[0]]['pos'] / 1e6:.2f} Mb")
    if name in used_names and not named: name = f"{name} (chr{plus[cl[0]]['chrom']}:{plus[cl[0]]['pos'] / 1e6:.1f} Mb)"
    used_names.add(name)
    for r in cl: LOCUS_OF[r] = name
STRICT, LOOSE = math.log10(5e-8), -5.0            # genome-wide significance; GWAS Catalog's own floor
NMIN_STEPS = [500, 1000, 2500, 5000, 10000]
STATES = ["std"] + [f"r{n}" for n in NMIN_STEPS]

def other_allele(rs, a): p = plus[rs]; return p["alt"] if a == p["ref"] else p["ref"]
assoc["condition"] = assoc.traits.map(condition_for)
assoc["locus"] = assoc.rsid.map(LOCUS_OF)
ok = assoc.OR.notna() & assoc.ea_plus.map(lambda x: isinstance(x, str)) & assoc.rsid.map(lambda rs: (snp_align.get(rs) or {}).get("gt") is not None)
assoc["risk_allele"] = [(r.ea_plus if r.OR >= 1 else other_allele(r.rsid, r.ea_plus)) if k else None for r, k in zip(assoc.itertuples(), ok)]
base = assoc[assoc.condition.notna() & ok & ~assoc.gcst.isin(EXCL_ALL) & (assoc.log10p <= LOOSE)].copy()
gws_support = assoc[assoc.condition.notna() & ~assoc.gcst.isin(EXCL_ALL) & (assoc.log10p <= STRICT)]   # any genome-wide report, with or without an OR

def peers(r):   # other papers on the same SNP for the same or a related condition
    q = base[(base.rsid == r.rsid) & (base.pmid != r.pmid) & (base.condition.map(fam) == fam(r.condition))]
    return q[q.risk_allele == r.risk_allele], q[q.risk_allele != r.risk_allele]

def se_of(r):
    try:
        lo, hi = float(r.ci_lower), float(r.ci_upper)
        if 0 < lo < hi: return (math.log(hi) - math.log(lo)) / (2 * 1.96), "95% CI"
    except (TypeError, ValueError): pass
    return abs(math.log(r.OR)) / abs(ND.inv_cdf(10 ** r.log10p / 2)), "p-value"

def plus_af(rs, a):
    p = plus[rs]; return p["alt_af"] if a == p["alt"] else (1 - p["alt_af"] if a == p["ref"] else None)

def label_for(ro, lo, hi):
    if 1/1.1 <= ro <= 1.1: return "About average"
    if lo > 1: return "Higher than average" if ro > 1.25 else "Slightly higher"
    if hi < 1: return "Lower than average" if ro < 0.8 else "Slightly lower"
    return "Uncertain"

def eligible(state):
    e = base[base.log10p <= STRICT].copy(); e["relaxed"] = False
    notes = []
    if state == "std": return e, notes
    nmin = int(state[1:])
    for r in base[base.log10p > STRICT].itertuples():
        agree, disagree = peers(r)
        note = dict(condition=r.condition, locus=r.locus, rsid=r.rsid, author=(str(r.author).split() or ["?"])[0], pmid=r.pmid, cases=int(r.cases), p=r.p)
        if r.cases < nmin: notes.append(note | dict(kind="out", reason=f"fewer than {nmin:,} cases")); continue
        if len(disagree): notes.append(note | dict(kind="out", reason=f"its risk allele points the opposite way from {disagree.pmid.nunique()} other studies")); continue
        if not len(agree): notes.append(note | dict(kind="out", reason="no second study confirms it")); continue
        row = assoc.loc[r.Index].copy(); row["relaxed"] = True
        e = pd.concat([e, row.to_frame().T])
        notes.append(note | dict(kind="in", reason=f"confirmed by {agree.pmid.nunique()} other stud{'y' if agree.pmid.nunique() == 1 else 'ies'}"))
    return e, notes

def score_condition(cond, rows):
    S = V = 0.0; parts = []
    for locus, g in rows.groupby("locus"):
        g = g.assign(cases=g.cases.astype(int), log10p=g.log10p.astype(float))
        r = g.sort_values(["cases", "log10p"], ascending=[False, True]).iloc[0]     # lead = study with the most cases
        gt = snp_align[r.rsid]["gt"]; d = sum(a == r.ea_plus for a in gt)
        raf_num = r.raf_num if isinstance(r.raf_num, float) and not math.isnan(r.raf_num) else None
        raf, raf_src = (raf_num, "same study") if raf_num else (plus_af(r.rsid, r.ea_plus), "gnomAD v4 (all ancestries)")
        b = math.log(float(r.OR)); se, se_src = se_of(r); c = d - 2 * raf
        S += b * c; V += (c * se) ** 2
        sup = set(gws_support[(gws_support.condition == cond) & (gws_support.locus == locus)].pmid) | set(g[g.relaxed.astype(bool)].pmid)
        n_pm = len(sup); big = r.cases >= 10000
        lvl = "Strong" if (n_pm >= 2 and big) else ("Moderate" if (n_pm >= 2 or big) else "Limited")
        parts.append(dict(locus=locus, rsid=r.rsid, genotype_file=f"{geno.loc[r.rsid,'a1']};{geno.loc[r.rsid,'a2']}", genotype_plus="/".join(gt),
            strand_note=snp_align[r.rsid]["note"], effect_allele=r.ea_plus, effect_allele_reported=r.ea, copies=d, OR=float(r.OR),
            ci_lower=r.ci_lower, ci_upper=r.ci_upper, se=se, se_src=se_src, raf=raf, raf_src=raf_src, log_contrib=b * c, fold=math.exp(b * c),
            pmid=r.pmid, gcst=r.gcst, author=r.author, cases=int(r.cases), p=r.p, ancestry=r.ancestry, n_studies=int(n_pm), evidence=lvl,
            linked_snps=sorted(set(g.rsid) - {r.rsid}), relaxed=bool(r.relaxed), ref_alt=[plus[r.rsid]["ref"], plus[r.rsid]["alt"]]))
    lo, hi = math.exp(S - 1.96 * math.sqrt(V)), math.exp(S + 1.96 * math.sqrt(V)); ro = math.exp(S)
    levels = [p["evidence"] for p in parts]
    ev = "Strong" if levels.count("Strong") >= 2 / 3 * len(levels) else ("Limited" if levels.count("Limited") > len(levels) / 2 else "Moderate")
    top = max(parts, key=lambda p: abs(p["log_contrib"]))
    card = dict(condition=cond, anchor=re.sub(r"[^a-z0-9]+", "-", cond.lower()).strip("-"), ro=ro, lo=lo, hi=hi, n_loci=len(parts),
                evidence=ev, label=label_for(ro, lo, hi), group="multi" if len(parts) > 1 else "single", parts=parts,
                top_locus=top["locus"], top_fold=top["fold"], ro_without_top=math.exp(S - top["log_contrib"]) if len(parts) > 1 else None)
    if cond in BASELINE:
        K, src = BASELINE[cond]; o = K / (1 - K); f = lambda x: o * x / (1 + o * x)
        card.update(baseline=K, baseline_src=src, abs=f(ro), abs_lo=f(lo), abs_hi=f(hi))
    return card

ORDER = {"Strong": 0, "Moderate": 1, "Limited": 2}
out = {}
for st in STATES:
    elig, notes = eligible(st)
    cards = []
    for cond in [c for c in BUCKETS if c in set(elig.condition)] + sorted(set(elig.condition.dropna()) - set(BUCKETS)):
        rows = elig[elig.condition == cond]
        if len(rows):
            c = score_condition(cond, rows); c["notes"] = [n for n in notes if n["condition"] == cond]; cards.append(c)
    cards.sort(key=lambda c: (c["group"] != "multi", ORDER[c["evidence"]], -c["n_loci"], -abs(math.log(c["ro"]))))
    out[st] = dict(cards=cards, notes=notes)
json.dump(out, open(os.path.join(RUN, "cards_by_state.json"), "w"), default=str)
json.dump(dict(STATES=STATES, NMIN_STEPS=NMIN_STEPS, EXCLUDE=EXCLUDE, BUCKETS={k: sorted(v) for k, v in BUCKETS.items()}, LOCUS_OF=LOCUS_OF),
          open(os.path.join(RUN, "settings.json"), "w"))
tab = pd.DataFrame({st: {c["condition"][:38]: f'{c["ro"]:.2f} {c["evidence"][:3]}' for c in out[st]["cards"]} for st in STATES}).fillna("—")
print(tab.to_string())
print("\nloci:", sorted(set(LOCUS_OF.values())))
