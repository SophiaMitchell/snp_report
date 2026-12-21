# Stage 2 — Every published association for each SNP (NHGRI-EBI GWAS Catalog), through the local library
import os, json, pandas as pd
from snp_library import SnpLibrary
RUN = os.environ["SNP_RUN"]
exec(open(os.environ["SNP_LOOKUPS"]).read())   # the lookup functions (see README.md)
lib = SnpLibrary(os.environ["SNP_LIBRARY"])
from progress import Progress
from estimate import plan

geno = pd.read_csv(os.path.join(RUN, "genotypes.csv"), dtype=str).fillna("")
need = lib.missing("gwas", geno.rsid)
print(f"GWAS Catalog: {len(geno) - len(need)} of {len(geno)} SNPs already in the library; {len(need)} to look up")
pl = plan(list(geno.rsid), os.environ["SNP_LIBRARY"]); later = sum(pl["seconds"][t] for t in ("alleles", "studies", "papers"))
gw = lib.ensure("gwas", list(geno.rsid), lambda rs: gwas_associations_for_variant(rs, max_records=300),
                source="GWAS Catalog REST API v2", on_error="stale",
                progress=lambda n: Progress("GWAS Catalog associations", n, pl["sec"]["gwas"], later))
json.dump(gw, open(os.path.join(RUN, "gwas_assoc.json"), "w"))

COLS = ["rsid", "traits", "ea", "OR", "ci_lower", "ci_upper", "rf", "beta", "pexp", "pmant", "p", "gcst", "pmid", "author", "mapped_genes"]
rows = []
for rs in geno["rsid"]:
    for a in gw[rs].get("associations", []):
        if a.get("pvalue_exponent") is None or a.get("pvalue_mantissa") is None: continue
        eff = a["snp_effect_alleles"][0] if a["snp_effect_alleles"] else f"{rs}-?"
        genes = a.get("mapped_genes") or []
        rows.append(dict(rsid=rs, traits="; ".join(t["efo_trait"] for t in a["efo_traits"]),
                         ea=eff.split("-")[-1], OR=a["or_value"], ci_lower=a["ci_lower"], ci_upper=a["ci_upper"],
                         rf=a["risk_frequency"], beta=a["beta"], pexp=int(a["pvalue_exponent"]), pmant=a["pvalue_mantissa"],
                         p=f'{a["pvalue_mantissa"]}e{a["pvalue_exponent"]}', gcst=a["study_accession_id"],
                         pmid=str(a["pubmed_id"]), author=a["first_author"] or "",
                         mapped_genes="; ".join(genes) if isinstance(genes, list) else str(genes)))
assoc = pd.DataFrame(rows, columns=COLS)
if assoc.empty: raise SystemExit("None of the file's SNPs has an association in the GWAS Catalog, so there is nothing to report.")
assoc.to_json(os.path.join(RUN, "assoc_flat.json"), orient="records")
print(f"{len(assoc)} associations for {assoc.rsid.nunique()} of {len(geno)} SNPs, from {assoc.gcst.nunique()} studies")
print("SNPs with no catalog association:", [rs for rs in geno.rsid if gw[rs].get("api_total", 0) == 0])
