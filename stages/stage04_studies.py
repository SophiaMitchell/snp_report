# Stage 4 — Study records (sample size, ancestry) for every association with an odds ratio, through the local library
import os, json, pandas as pd
from snp_library import SnpLibrary
RUN = os.environ["SNP_RUN"]
exec(open(os.environ["SNP_LOOKUPS"]).read())   # the lookup functions (see README.md)
lib = SnpLibrary(os.environ["SNP_LIBRARY"])
from progress import Progress
from estimate import plan

assoc = pd.read_json(os.path.join(RUN, "assoc_flat.json"), dtype={"pmid": str})
usable = assoc[(assoc.ea != "?") & assoc.OR.notna() & (assoc.pexp <= -5)]
todo = sorted(set(usable.gcst))
need = lib.missing("studies", todo)
pl = plan(list(pd.read_csv(os.path.join(RUN, "genotypes.csv"), dtype=str).rsid), os.environ["SNP_LIBRARY"])
studies = lib.ensure("studies", todo, lambda g: gwas_get_study(g)["study"] or {}, source="GWAS Catalog REST API v2", on_error="stale",
                     progress=lambda n: Progress("GWAS Catalog study records", n, pl["sec"]["studies"], pl["seconds"]["papers"]))
json.dump(studies, open(os.path.join(RUN, "gwas_studies.json"), "w"))
print(f"{len(todo)} studies needed; {len(todo) - len(need)} already in the library; {len(need)} looked up now")
