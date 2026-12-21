"""lookups_public.py - the online lookups the report needs, made against each service's public web API.

run_pipeline.py loads this file by default. It defines the functions the stages call, with the names and
return shapes of the Claude skill the pipeline was first built with:

    gwas_associations_for_variant(rs_id, max_records)   NHGRI-EBI GWAS Catalog REST API v2
    gwas_get_study(accession_id)                        NHGRI-EBI GWAS Catalog REST API v2
    search_variants(rs_id), get_variant(variant_id)     gnomAD GraphQL API, dataset gnomad_r4 (GRCh38)
    pubmed_record(pmid)                                 NCBI E-utilities (efetch)

Sent out: rsIDs, GWAS Catalog study accessions, gnomAD variant IDs (chrom-pos-ref-alt) and PubMed IDs. Never a genotype.
Standard library only. Requests are spaced politely: gnomAD allows 10 queries a minute from one address.

Status: written to match the records the stages expect and checked offline with sample responses, but not yet run
against the live services (the report itself was built through the Claude skill's calls). Watch the first run.
"""
import json
import time
import urllib.error
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET

USER_AGENT = "snp-report/0.2 (personal research script)"
GWAS = "https://www.ebi.ac.uk/gwas/rest/api/v2"
GNOMAD = "https://gnomad.broadinstitute.org/api"
EFETCH = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
GAP = {"gwas": 0.5, "gnomad": 6.5, "pubmed": 0.4}        # seconds between requests to each service
_last = {}


def _request(service, url, data=None, tries=4):
    """One HTTP request with a polite gap and a few retries; returns (status, body bytes); 404 is returned, not raised."""
    for attempt in range(tries):
        wait = _last.get(service, 0) + GAP[service] - time.time()
        if wait > 0:
            time.sleep(wait)
        _last[service] = time.time()
        headers = {"User-Agent": USER_AGENT, "Accept": "application/xml" if service == "pubmed" else "application/json"}
        if data is not None:
            headers["Content-Type"] = "application/json"
        try:
            with urllib.request.urlopen(urllib.request.Request(url, data=data, headers=headers), timeout=180) as r:
                return r.status, r.read()
        except urllib.error.HTTPError as e:
            if e.code == 404:
                return 404, b""
            if e.code in (429, 500, 502, 503, 504) and attempt < tries - 1:
                time.sleep(60 if e.code == 429 else 5 * (attempt + 1))
                continue
            raise
        except urllib.error.URLError:
            if attempt < tries - 1:
                time.sleep(5 * (attempt + 1))
                continue
            raise


def _traits(ts):
    return [{"efo_id": t.get("efo_id"), "efo_trait": t.get("efo_trait")} for t in (ts or []) if isinstance(t, dict)]


def _association(rec):
    beta = rec.get("beta")
    return {"association_id": rec.get("association_id"), "p_value": rec.get("p_value"),
            "pvalue_mantissa": rec.get("pvalue_mantissa"), "pvalue_exponent": rec.get("pvalue_exponent"),
            "or_value": rec.get("or_per_copy_num"), "beta": None if beta in (None, "-") else beta,
            "ci_lower": rec.get("ci_lower"), "ci_upper": rec.get("ci_upper"), "risk_frequency": rec.get("risk_frequency"),
            "snp_effect_alleles": rec.get("snp_effect_allele") or [],
            "rs_ids": [a.get("rs_id") for a in rec.get("snp_allele") or [] if isinstance(a, dict)],
            "mapped_genes": rec.get("mapped_genes") or [], "efo_traits": _traits(rec.get("efo_traits")),
            "study_accession_id": rec.get("accession_id"), "pubmed_id": rec.get("pubmed_id"),
            "first_author": rec.get("first_author")}


def gwas_associations_for_variant(rs_id, max_records=500):
    """Associations the GWAS Catalog reports for one rsID, most significant first, at most max_records."""
    rows, total, page, size = [], 0, 0, min(500, max_records)
    while True:
        q = urllib.parse.urlencode({"rs_id": rs_id, "size": size, "page": page, "sort": "p_value", "direction": "asc"})
        status, body = _request("gwas", f"{GWAS}/associations?{q}")
        d = json.loads(body) if status == 200 and body else {}
        total = (d.get("page") or {}).get("totalElements", 0) or 0
        if total > 100_000:
            raise RuntimeError(f"GWAS Catalog answered {total:,} rows for {rs_id}: the rs_id filter was most likely ignored")
        batch = (d.get("_embedded") or {}).get("associations") or []
        rows += batch
        if not batch or len(rows) >= min(total, max_records) or page >= 7:
            break
        page += 1
    kept = [_association(r) for r in rows[:max_records]]
    return {"rs_id": rs_id, "api_total": total, "returned": len(kept), "truncated": total > len(kept), "associations": kept}


def gwas_get_study(accession_id):
    """One GWAS Catalog study (sample sizes, ancestry) by its GCST accession."""
    status, body = _request("gwas", f"{GWAS}/studies/{urllib.parse.quote(str(accession_id))}")
    if status != 200 or not body:
        return {"found": False, "accession_id": accession_id, "study": None}
    r = json.loads(body)
    keys = ("accession_id", "disease_trait", "pubmed_id", "initial_sample_size", "replication_sample_size")
    study = {k: r.get(k) for k in keys} | {"efo_traits": _traits(r.get("efo_traits")), "bg_efo_traits": _traits(r.get("bg_efo_traits")),
                                           "discovery_ancestry": r.get("discovery_ancestry") or [],
                                           "replication_ancestry": r.get("replication_ancestry") or []}
    return {"found": True, "accession_id": accession_id, "study": study}


_SEARCH = "query VariantSearch($query: String!, $dataset: DatasetId!) { variant_search(query: $query, dataset: $dataset) { variant_id } }"
_VARIANT = """query Variant($variantId: String!, $dataset: DatasetId!) {
  variant(variantId: $variantId, dataset: $dataset) {
    variant_id chrom pos ref alt rsids
    exome { ac an af homozygote_count filters }
    genome { ac an af homozygote_count filters }
  }
}"""


def _gnomad(query, variables):
    status, body = _request("gnomad", GNOMAD, data=json.dumps({"query": query, "variables": variables}).encode())
    d = json.loads(body) if body else {}
    return d.get("data") or {}, d.get("errors") or []


def search_variants(rs_id, dataset="gnomad_r4"):
    """gnomAD variant IDs (one per alternate allele) for an rsID."""
    data, errors = _gnomad(_SEARCH, {"query": rs_id, "dataset": dataset})
    if errors and data.get("variant_search") is None:
        raise RuntimeError(f"gnomAD search for {rs_id}: {errors[0].get('message')}")
    ids = sorted({v["variant_id"] for v in data.get("variant_search") or []})
    return {"query": rs_id, "dataset": dataset, "n_matches": len(ids), "variant_ids": ids}


def get_variant(variant_id, dataset="gnomad_r4"):
    """Allele counts and frequencies of one variant in gnomAD's exomes and genomes."""
    data, errors = _gnomad(_VARIANT, {"variantId": variant_id, "dataset": dataset})
    v = data.get("variant")
    if v is None:
        if errors and not any("not found" in (e.get("message") or "").lower() for e in errors):
            raise RuntimeError(f"gnomAD variant {variant_id}: {errors[0].get('message')}")
        return {"found": False, "variant_id": variant_id, "dataset": dataset, "variant": None}
    for cs in ("exome", "genome"):
        if v.get(cs) and v[cs].get("filters") is not None:
            v[cs]["filters"] = sorted(v[cs]["filters"])
    return {"found": True, "variant_id": variant_id, "dataset": dataset, "variant": v}


NOTICE = {"ErratumIn": "correction", "RetractionIn": "retraction", "ExpressionOfConcernIn": "expression of concern"}


def pubmed_record(pmid):
    """First author, year, journal, title, DOI and correction/retraction notices for one PubMed ID (None if absent)."""
    status, body = _request("pubmed", f"{EFETCH}?{urllib.parse.urlencode({'db': 'pubmed', 'id': pmid, 'retmode': 'xml'})}")
    if status != 200 or not body:
        return None
    art = ET.fromstring(body).find(".//PubmedArticle")
    if art is None:
        return None
    text = lambda el: "".join(el.itertext()).strip() if el is not None else ""
    authors = art.findall(".//Article/AuthorList/Author")
    a0 = authors[0] if authors else None
    first = (text(a0.find("LastName")) or text(a0.find("CollectiveName"))) if a0 is not None else ""
    issue = ".//Article/Journal/JournalIssue/PubDate/"
    year = text(art.find(issue + "Year")) or text(art.find(issue + "MedlineDate"))[:4] or text(art.find(".//Article/ArticleDate/Year"))
    doi = text(art.find(".//Article/ELocationID[@EIdType='doi']")) or text(art.find(".//PubmedData/ArticleIdList/ArticleId[@IdType='doi']"))
    notices = sorted({NOTICE[c.get("RefType")] for c in art.findall(".//CommentsCorrectionsList/CommentsCorrections") if c.get("RefType") in NOTICE})
    return {"first": first, "initials": text(a0.find("Initials")) if a0 is not None else "", "etal": len(authors) > 1, "year": year,
            "journal": text(art.find(".//Article/Journal/ISOAbbreviation")), "title": text(art.find(".//Article/ArticleTitle")),
            "doi": doi, "notices": notices}
