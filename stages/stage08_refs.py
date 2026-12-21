# Stage 8 — Reference list: journal, year, DOI and correction notices for every cited paper, through the local library
import re, time
import os, json, pandas as pd
from snp_library import SnpLibrary
RUN = os.environ["SNP_RUN"]
exec(open(os.environ["SNP_LOOKUPS"]).read())   # the lookup functions (see README.md)
lib = SnpLibrary(os.environ["SNP_LIBRARY"])
from progress import Progress
from estimate import plan

out = json.load(open(os.path.join(RUN, "cards_by_state.json")))
bio = json.load(open(os.path.join(RUN, "biomarkers.json")))
for fpath in [f for f in os.environ.get("SNP_PUBMED_FILES", "").split(os.pathsep) if f]:     # PubMed metadata saved as JSON (optional)
    for a in json.load(open(fpath))["articles"]:
        au = a["authors"][0] if a.get("authors") else {}
        yr = (a.get("publication_date") or {}).get("year") or (a.get("electronic_publication_date") or {}).get("year")
        lib.put("papers", str(a["identifiers"]["pmid"]), dict(first=au.get("last_name") or au.get("collective_name") or "",
                initials=au.get("initials", ""), etal=len(a.get("authors", [])) > 1, year=yr, journal=a["journal"]["iso_abbreviation"],
                title=a["title"], doi=a.get("doi") or a["identifiers"].get("doi"), notices=[n["type"] for n in (a.get("notices") or [])]),
                source="PubMed")
needed = {p["pmid"] for st in out.values() for c in st["cards"] for p in c["parts"]} | {n["pmid"] for st in out.values() for n in st["notes"]} \
         | {b["best_pmid"] for b in bio} | {p for b in bio for p in re.findall(r"\{ref:(\d+)\}", b["lay"])} \
         | ({"31959851"} if any(c["condition"].startswith("Asthma (any") for v in out.values() for c in v["cards"]) else set())
fetch = globals().get("pubmed_record")     # lookups_public.py defines it; without it, a paper not in the library keeps only its catalog author
first_author = {r["pmid"]: r["author"] for r in json.load(open(os.path.join(RUN, "assoc_flat.json")))}
refs, n_new, n_bare = {}, 0, 0
todo = [p for p in sorted(needed) if lib.get("papers", p) is None] if fetch else []
bar = Progress("PubMed paper details", len(todo), plan([], os.environ["SNP_LIBRARY"])["sec"]["papers"]) if todo else None
for p in sorted(needed):
    rec = lib.get("papers", p)
    if rec is None and fetch:
        try:
            t0 = time.time(); rec = fetch(p); lib.note_seconds("papers", time.time() - t0)
            if rec: lib.put("papers", p, rec, "PubMed E-utilities"); n_new += 1
        except Exception as e: print(f"PubMed lookup failed for {p}: {type(e).__name__}")
        if bar: bar.step()
    rec = rec or lib.get("papers", p, allow_stale=True)
    if rec is None:
        n_bare += 1
        rec = dict(first=((first_author.get(p) or "").split() or [f"PMID {p}"])[0], initials="", etal=True, year="", journal="", title="", doi="", notices=[])
    refs[p] = rec
json.dump(refs, open(os.path.join(RUN, "refs.json"), "w"))
print(len(refs), "papers cited;", n_new, "fetched from PubMed now;", n_bare, "without PubMed details;",
      sum(bool(r["notices"]) for r in refs.values()), "with a published correction or retraction")
