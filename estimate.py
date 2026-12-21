"""estimate.py - how long a run would take for one input file, worked out from the local library alone (no network).

Lookups dominate the run time. SNPs already in the library need none. For the rest, the number of gnomAD, study and
PubMed lookups isn't known until the GWAS Catalog has answered, so it's projected from the averages in the library.
Seconds per lookup come from your own earlier runs once the library has timed 5 of a kind, and from a test run until then.
plan() is also what the progress lines use for the steps still to come.
"""
import json
import os

DEFAULT_SECONDS = {"gwas": 11.1, "alleles": 11.4, "studies": 0.54, "papers": 1.0}  # first three measured on a 10-SNP test run, Dec 2026; PubMed assumed
DEFAULT_RATES = {"p_assoc": 0.8, "studies": 4.0, "papers": 2.5}                    # per new SNP, until the library holds 10 SNPs with associations
LABEL = {"gwas": "GWAS Catalog associations", "alleles": "gnomAD alleles (10 queries a minute)",
         "studies": "GWAS Catalog study records", "papers": "PubMed paper details"}


def human(s):
    if s < 90: return f"{s:.0f} s"
    if s < 5400: return f"{s / 60:.0f} min"
    if s < 2 * 86400: return f"{s / 3600:.1f} hours"
    return f"{s / 86400:.0f} days"


def _usable(a):     # an association that can feed a dial: odds ratio, known effect allele, p <= 1e-5
    ea = a.get("snp_effect_alleles") or []
    return a.get("or_value") is not None and ea and not str(ea[0]).endswith("?") and a.get("pvalue_exponent") is not None \
        and int(a["pvalue_exponent"]) <= -5


def plan(rsids, library_path):
    """Lookups still needed for these SNPs (known exactly where the library has the SNP, projected where it doesn't)."""
    from snp_library import SnpLibrary
    lib = SnpLibrary(library_path) if os.path.exists(library_path) else None      # don't create a library just to estimate
    get = (lambda t, k: lib.get(t, k)) if lib else (lambda t, k: None)
    have = {rs: d for rs in dict.fromkeys(rsids) if (d := get("gwas", rs)) is not None}
    new = [rs for rs in dict.fromkeys(rsids) if rs not in have]
    with_assoc = [rs for rs, d in have.items() if d.get("api_total", 0) > 0]
    never_run = {rs for rs in with_assoc if get("alleles", rs) is None}        # a full run stores a SNP's alleles and cited papers together
    usable = [a for rs in with_assoc for a in have[rs].get("associations", []) if _usable(a)]
    count = {"gwas": len(new), "alleles": len(never_run),
             "studies": sum(get("studies", g) is None for g in {a["study_accession_id"] for a in usable}),
             "papers": sum(get("papers", p) is None for p in {str(a["pubmed_id"]) for rs in never_run
                                                              for a in have[rs].get("associations", []) if _usable(a) and int(a["pvalue_exponent"]) <= -8})}
    rates, source = dict(DEFAULT_RATES), "a test run"
    if lib:
        rows = [json.loads(d) for (d,) in lib.db.execute("SELECT data FROM gwas")]
        hit = [r for r in rows if r.get("api_total", 0) > 0]
        if len(hit) >= 10:
            rates = {"p_assoc": len(hit) / len(rows),
                     "studies": sum(len({a["study_accession_id"] for a in r["associations"] if _usable(a)}) for r in hit) / len(hit),
                     "papers": lib.stats()["papers"] / len(hit)}
            source = f"the {len(rows)} SNPs already in your library"
    exp_new = len(new) * rates["p_assoc"]
    proj = {"gwas": 0.0, "alleles": exp_new, "studies": exp_new * rates["studies"], "papers": exp_new * rates["papers"]}
    timed = [t for t in LABEL if lib and lib.seconds_per_lookup(t)]
    sec = {t: (lib.seconds_per_lookup(t) if lib else None) or DEFAULT_SECONDS[t] for t in LABEL}
    if lib: lib.close()
    return dict(n=len(have) + len(new), have=len(have), new=len(new), count=count, proj=proj, sec=sec, source=source, timed=timed,
                seconds={t: (count[t] + proj[t]) * sec[t] for t in LABEL})


def estimate(rsids, library_path, max_snps):
    p = plan(rsids, library_path)
    print(f"  {p['n']:,} SNPs to report on: {p['have']:,} already in the library, {p['new']:,} to look up\n")
    for t in LABEL:
        how = f"{p['count'][t]:,}" + (f" + ~{p['proj'][t]:,.0f} projected" if p["proj"][t] >= 0.5 else "")
        print(f"  {LABEL[t]:<38} {how:>22} × {p['sec'][t]:5.2f} s  ≈ {human(p['seconds'][t])}")
    total = sum(p["seconds"].values())
    if total < 1:
        print("\n  No lookups needed: everything is already in the library, so a run takes a few seconds.")
    else:
        print(f"\n  Estimated total: about {human(total)} (likely {human(total * 0.5)} to {human(total * 1.6)}), "
              "plus a few seconds to score and write the page.")
        print(f"  Projected counts come from {p['source']}; seconds per lookup from "
              + ("your own runs (" + ", ".join(p["timed"]) + ") and " if p["timed"] else "") + "a test run for the rest.")
    if p["n"] > max_snps:
        print(f"\n  Note: a normal run refuses files over {max_snps:,} SNPs (change with --max-snps). A full chip file "
              "needs the local-catalog mode described in README.md.")
    return total
