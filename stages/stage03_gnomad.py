# Stage 3 — + strand alleles and allele frequencies (gnomAD v4), through the local library
import os, json, pandas as pd
from snp_library import SnpLibrary
RUN = os.environ["SNP_RUN"]
exec(open(os.environ["SNP_LOOKUPS"]).read())   # the lookup functions (see README.md)
lib = SnpLibrary(os.environ["SNP_LIBRARY"])
from progress import Progress
from estimate import plan

assoc = pd.read_json(os.path.join(RUN, "assoc_flat.json"), dtype={"pmid": str})
def fetch_alleles(rs):
    hits = search_variants(rs); freqs = {}
    for vid in hits["variant_ids"]:
        v = get_variant(vid)["variant"]
        ac = an = 0; sets = []
        for cs in ("exome", "genome"):
            f = v and v.get(cs)
            if f and f.get("an"):
                ac += f["ac"]; an += f["an"]; sets.append(cs + ("" if not f["filters"] else "(filtered)"))
        freqs[vid] = {"rsid": rs, "af": (ac / an if an else None), "ac": ac, "an": an, "sets": sets}
    return {"variant_ids": hits["variant_ids"], "frequencies": freqs}
todo = sorted(assoc.rsid.unique())
need = lib.missing("alleles", todo)
if need: print(f"gnomAD: looking up {len(need)} SNPs; gnomAD allows 10 queries a minute, so allow about {len(need) * 15 // 60 + 1} min")
pl = plan(list(pd.read_csv(os.path.join(RUN, "genotypes.csv"), dtype=str).rsid), os.environ["SNP_LIBRARY"])
al = lib.ensure("alleles", todo, fetch_alleles, source="gnomAD v4", on_error="stale",
                progress=lambda n: Progress("gnomAD alleles", n, pl["sec"]["alleles"], pl["seconds"]["studies"] + pl["seconds"]["papers"]))
ids = {rs: {"variant_ids": d["variant_ids"]} for rs, d in al.items()}
afs = {vid: f for d in al.values() for vid, f in d["frequencies"].items()}
json.dump(ids, open(os.path.join(RUN, "gnomad_ids.json"), "w")); json.dump(afs, open(os.path.join(RUN, "gnomad_af.json"), "w"))
print(f"gnomAD: {len(todo) - len(need)} of {len(todo)} SNPs already in the library; {len(afs)} variant frequencies in use")
