"""Make the SNP association report for one genotype file.

    python run_pipeline.py INPUT [-o REPORT.html] [--library PATH] [--lookups FILE.py] [--max-snps N] [--keep-workdir DIR] [--estimate]

INPUT is a CSV or tab-separated file with an rsID and a genotype column (a frequency column is used when present),
or a raw 23andMe / AncestryDNA download. Everything looked up online (GWAS Catalog associations and studies, gnomAD
alleles and frequencies, PubMed details) is kept in the local library, so each SNP, study and paper is fetched once.
Only rsIDs, study accessions, gnomAD variant IDs and PubMed IDs are sent out: genotypes never leave the computer, and
the library stores none. Intermediate files go to a temporary folder that is deleted at the end (keep it with
--keep-workdir). With --estimate it only reads the file and prints how long a full run would take, making no lookups.
"""
import argparse, glob, os, platform, shutil, sys, tempfile, time

VERSION = "0.4 (20 Dec 2026)"

HERE = os.path.dirname(os.path.abspath(__file__))
ap = argparse.ArgumentParser(description="Make the SNP association report for one genotype file.")
ap.add_argument("input", help="genotype file (CSV, TSV, or a 23andMe / AncestryDNA raw download)")
ap.add_argument("-o", "--output", help="report to write (default: INPUT name + _report.html, beside the input)")
ap.add_argument("--library", default="~/.snp_report/library.sqlite", help="local library of lookups (default: %(default)s)")
ap.add_argument("--lookups", default=os.path.join(HERE, "lookups_public.py"), help="Python file defining the lookup functions")
ap.add_argument("--pubmed", nargs="*", default=[], help="optional saved PubMed metadata (JSON with an 'articles' list)")
ap.add_argument("--max-snps", type=int, default=2000, help="refuse files with more SNPs than this (default: %(default)s)")
ap.add_argument("--keep-workdir", metavar="DIR", help="keep the intermediate files in DIR")
ap.add_argument("--estimate", action="store_true", help="only read the file and report how long a run would take (no lookups)")
a = ap.parse_args()
output = os.path.abspath(a.output or os.path.splitext(a.input)[0] + "_report.html")
work = os.path.abspath(a.keep_workdir) if a.keep_workdir else tempfile.mkdtemp(prefix="snp_report_")
os.makedirs(work, exist_ok=True)
os.environ.update(SNP_INPUT=os.path.abspath(a.input), SNP_OUTPUT=output, SNP_RUN=work, SNP_MAX=str(10**12 if a.estimate else a.max_snps),
                  SNP_LIBRARY=os.path.abspath(os.path.expanduser(a.library)), SNP_LOOKUPS=os.path.abspath(a.lookups),
                  SNP_PUBMED_FILES=os.pathsep.join(os.path.abspath(p) for p in a.pubmed))
sys.path.insert(0, HERE)
try:
    import pandas as _pd; _pv = _pd.__version__
except ImportError:
    _pv = "not installed"
print(f"snp_report {VERSION} · Python {platform.python_version()} · pandas {_pv}")
ns = {"__name__": "snp_report_stages"}
fmt = lambda s: f"{s:.1f} s" if s < 90 else f"{s / 60:.1f} min"
t_start = time.time()
try:
    for f in sorted(glob.glob(os.path.join(HERE, "stages", "stage*.py"))):
        print(f"\n· {os.path.basename(f)}", flush=True); t0 = time.time()
        exec(compile(open(f, encoding="utf-8").read(), f, "exec"), ns)
        print(f"  ({fmt(time.time() - t0)})", flush=True)
        if a.estimate:                                   # stage 1 only: read the file, then estimate from the library
            import pandas as pd
            from estimate import estimate
            print(f"\nEstimate for {os.path.basename(a.input)} (no lookups were made):")
            estimate(list(pd.read_csv(os.path.join(work, "genotypes.csv"), dtype=str).rsid), os.environ["SNP_LIBRARY"], a.max_snps)
            break
finally:
    if not a.keep_workdir:
        shutil.rmtree(work, ignore_errors=True)
if not a.estimate:
    print(f"\nreport written to {output} (total {fmt(time.time() - t_start)})")
