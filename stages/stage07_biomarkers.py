import re
# Stage 7 — Biomarkers and measurable traits (with plain-language notes), and a ledger of every SNP
import os, json, math, pandas as pd
RUN = os.environ["SNP_RUN"]
assoc = pd.read_json(os.path.join(RUN, "assoc_aligned.json"), dtype={"pmid": str, "p": str, "rf": str})
plus = json.load(open(os.path.join(RUN, "plus_strand.json")))
snp_align = json.load(open(os.path.join(RUN, "snp_alignment.json")))
settings = json.load(open(os.path.join(RUN, "settings.json"))); LOCUS_OF = settings["LOCUS_OF"]
out = json.load(open(os.path.join(RUN, "cards_by_state.json")))
gw = json.load(open(os.path.join(RUN, "gwas_assoc.json")))
geno = pd.read_csv(os.path.join(RUN, "genotypes.csv"), dtype=str).fillna("")
STRICT = math.log10(5e-8)
def plus_af(rs, a):
    p = plus[rs]; return p["alt_af"] if a == p["alt"] else (1 - p["alt_af"] if a == p["ref"] else None)

BIOMARKERS = {"eosinophil count": "Blood eosinophil count",
  "serum IgE amount": "Total IgE (allergy antibody)", "immunoglobulin E measurement": "Total IgE (allergy antibody)",
  "c-reactive protein measurement": "C-reactive protein (CRP)",
  "interleukin 6 receptor subunit alpha measurement": "Soluble IL-6 receptor", "interleukin-6 receptor measurement": "Soluble IL-6 receptor",
  "interleukin-6 measurement": "IL-6",
  "YKL40 measurement": "YKL-40 (CHI3L1 protein)", "chitinase-3-like protein 1 measurement": "YKL-40 (CHI3L1 protein)",
  "amount of chitinase-3-like protein 1 in blood serum": "YKL-40 (CHI3L1 protein)",
  "CC16 measurement": "CC16 (club cell secretory protein)", "nitric oxide exhalation measurement": "Exhaled nitric oxide (FeNO)",
  "circulating fibrinogen amount": "Fibrinogen", "body height": "Height",
  "eosinophil percentage of leukocytes": "Eosinophil share of white blood cells"}
LAY = {   # plain-language meaning of each measure; {ref:PMID} marks a citation filled in at render time
  "Blood eosinophil count": "Eosinophils are white blood cells involved in allergic reactions and in fighting parasites. Counts are often higher in allergic asthma, and doctors use them when choosing some asthma treatments.",
  "Total IgE (allergy antibody)": "IgE is the type of antibody behind allergic reactions. Total IgE tends to be higher in people with allergies, eczema or allergic asthma, but normal levels vary a lot from person to person.",
  "C-reactive protein (CRP)": "A protein the liver releases when there is inflammation anywhere in the body. It's a routine blood test for inflammation; a high-sensitivity version is also used as a heart-risk marker.",
  "Soluble IL-6 receptor": "IL-6 is a messenger the immune system uses to switch on inflammation. Part of its receptor floats free in the blood; this SNP sits in the receptor's gene and changes how much of that free form is there.",
  "IL-6": "Interleukin-6 itself: a messenger molecule that ramps up inflammation and fever and tells the liver to make CRP.",
  "YKL-40 (CHI3L1 protein)": "A protein released by immune cells and the cells lining the airways. Its blood level has been studied as a marker of asthma and lung function {ref:18403759}.",
  "CC16 (club cell secretory protein)": "A protective protein made by 'club cells' that line the small airways. Lower blood levels have been linked to a higher risk of COPD and its progression {ref:32839289}.",
  "Exhaled nitric oxide (FeNO)": "Nitric oxide in the breath, measured by breathing into a handheld device. Higher levels signal allergic-type inflammation in the airways; asthma clinics use it to help diagnose and monitor asthma.",
  "Fibrinogen": "A blood-clotting protein made by the liver. Its level also rises with inflammation.",
  "Eosinophil share of white blood cells": "The same eosinophils as above, counted as a percentage of all white blood cells rather than as a number per volume of blood.",
  "Height": "Adult height. Each of these SNPs shifts height by a tiny amount, well under a centimetre. It's listed because the link is very well established, not because it matters for health."}

single = assoc.traits.map(lambda t: bool(t) and ";" not in t)
MEASURE = re.compile(r"(?i)\b(count|percentage|level|levels|amount|concentration|ratio|measurement|height|mass|volume|density|index|pressure|weight|rate)\b")
cond_traits = set(assoc[assoc.OR.notna()].traits)      # traits studied as conditions (odds ratios) are not biomarkers, even where a study gave a beta
generic = single & assoc.beta.notna() & assoc.OR.isna() & ~assoc.traits.isin(cond_traits) \
          & assoc.traits.map(lambda t: bool(MEASURE.search(t)) and "use measurement" not in t)   # medication use is no biomarker
B = assoc[(assoc.traits.isin(BIOMARKERS) | generic) & (assoc.log10p <= STRICT)].copy()
B["marker"] = B.traits.map(lambda t: BIOMARKERS.get(t, t[:1].upper() + t[1:]))
B["dir"] = B.beta.fillna("").astype(str).str.extract(r"(increase|decrease)")[0]
bio, skipped = [], []
for (marker, rs), g in B.groupby(["marker", "rsid"]):
    gt = snp_align[rs]["gt"]
    if gt is None: skipped.append((marker, rs, snp_align[rs]["note"])); continue      # genotype couldn't be read on the + strand
    p = plus[rs]; pair = [p["ref"], p["alt"]]; votes = []
    for r in g.itertuples():
        if isinstance(r.ea_plus, str) and isinstance(r.dir, str):
            votes.append((r.ea_plus if r.dir == "increase" else [a for a in pair if a != r.ea_plus][0], r))
    if not votes: continue
    alleles = [v[0] for v in votes]; ranked = sorted(set(alleles), key=lambda a: (-alleles.count(a), a)); cons = ranked[0]
    if len(ranked) > 1 and alleles.count(ranked[1]) == alleles.count(cons): continue    # studies split evenly on the direction
    if marker not in LAY and alleles.count(cons) < 2: continue          # unnamed measures need 2 agreeing studies
    best = sorted([r for a, r in votes if a == cons], key=lambda r: (-int(r.n_total), float(r.log10p)))[0]   # largest agreeing study
    d = sum(a == cons for a in gt); exp_d = 2 * plus_af(rs, cons)
    bio.append(dict(marker=marker, lay=LAY.get(marker, ""), rsid=rs, locus=LOCUS_OF.get(rs, rs), raising_allele=cons, agree=alleles.count(cons),
                    n_used=len(votes), genotype_plus="/".join(gt), copies=d, expected=exp_d,
                    arrow="up" if d - exp_d >= 0.5 else ("down" if d - exp_d <= -0.5 else "flat"),
                    best_author=best.author, best_pmid=best.pmid, best_gcst=best.gcst, best_beta=str(best.beta), best_ea=best.ea_plus,
                    best_p=best.p, best_log10p=float(best.log10p), best_n=int(best.n_total)))
CAP = 3                     # measures without a plain-language note: the 3 per SNP with the most agreeing studies
more = {}
for rs in sorted({b["rsid"] for b in bio if not b["lay"]}):
    extra = sorted([b for b in bio if b["rsid"] == rs and not b["lay"]], key=lambda b: (-b["agree"], b["best_log10p"], b["marker"]))[CAP:]
    if extra: more[rs] = [b["marker"] for b in extra]
bio = [b for b in bio if b["marker"] not in more.get(b["rsid"], [])]
json.dump(more, open(os.path.join(RUN, "biomarkers_more.json"), "w"))
bio.sort(key=lambda b: (b["marker"], b["rsid"]))

def roles_for(state):
    lead, linked = {}, {}
    for c in out[state]["cards"]:
        for p in c["parts"]:
            lead.setdefault(p["rsid"], []).append(c["condition"])
            for l in p["linked_snps"]: linked.setdefault(l, []).append((c["condition"], p["rsid"]))
    return lead, linked
lead_std, linked_std = roles_for("std")
lead_any = {}
for st in out:
    if st != "std":
        for rs, cs in roles_for(st)[0].items(): lead_any.setdefault(rs, set()).update(cs)
bio_by = {}
for b in bio: bio_by.setdefault(b["rsid"], []).append(b["marker"])
ledger = []
for r in geno.itertuples():
    rs = r.rsid; tot = gw[rs].get("api_total", 0); roles = []
    if rs in lead_std: roles.append("Scored for: " + ", ".join(lead_std[rs]))
    extra = sorted(lead_any.get(rs, set()) - set(lead_std.get(rs, [])))
    if extra: roles.append("With the smaller-studies setting, also scored for: " + ", ".join(extra))
    if rs in linked_std: roles.append("Same locus as " + ", ".join(sorted({l for _, l in linked_std[rs]})) + " (counted once) for: " + ", ".join(sorted({c for c, _ in linked_std[rs]})))
    if rs in bio_by: roles.append("Biomarker/trait: " + ", ".join(sorted(set(bio_by[rs]))) + (f" (and {len(more[rs])} more not shown)" if rs in more else ""))
    if not roles and snp_align[rs]["gt"] is None and tot > 0: roles.append("Genotype couldn't be oriented on the + strand (" + snp_align[rs]["note"] + "), so not scored")
    if not roles:
        g = assoc[assoc.rsid == rs]
        if tot == 0: roles.append("No association in the GWAS Catalog")
        elif (g.log10p <= STRICT).sum() == 0:
            t = g.sort_values("log10p").iloc[0]; roles.append(f"Only weaker associations (best: {t.traits}, p={t.p}); below genome-wide significance")
        else:
            ts = list(dict.fromkeys(g[g.log10p <= STRICT].sort_values("log10p").traits))[:2]
            roles.append("Genome-wide hits (" + "; ".join(ts) + ") but no odds ratio with a reported risk allele, so not scorable")
    cat_genes = sorted({g.strip() for gs in assoc[assoc.rsid == rs].mapped_genes.fillna("") for g in re.split(r"[;,]", str(gs)) if g.strip()})
    cand = [g for g in str(r.genes_from_summary).split(",") if g]
    if r.Gene: gene, gsrc = r.Gene, "file's gene column"
    elif cand and [g for g in cand if g in cat_genes]: gene, gsrc = ", ".join(g for g in cand if g in cat_genes), "file summary (matches the GWAS Catalog)"
    elif cand: gene, gsrc = ", ".join(cand), "file summary (not confirmed)"
    elif cat_genes: gene, gsrc = ", ".join(cat_genes[:3]), "GWAS Catalog mapping"
    else: gene, gsrc = "", "—"
    ledger.append(dict(rsid=rs, gene=gene, gene_src=gsrc, file_gt=f"{r.a1};{r.a2}", plus_gt="/".join(snp_align[rs]["gt"]) if snp_align[rs]["gt"] else "—",
                       strand=snp_align[rs]["note"], n_assoc=int(tot), role=" · ".join(roles)))
json.dump(bio, open(os.path.join(RUN, "biomarkers.json"), "w")); json.dump(ledger, open(os.path.join(RUN, "ledger.json"), "w"))
print(len(bio), "biomarker rows; skipped (genotype unreadable):", skipped)
