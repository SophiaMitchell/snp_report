# SNP association report

Turns a genotype file into an interactive HTML report: every condition the NHGRI-EBI GWAS Catalog ties to the file's SNPs,
scored with a dial, plus biomarkers, a table of every SNP and the source papers. It is a prototype for exploring
hypothetical data, not a diagnostic tool.

## Quick start

Needs Python 3.9 or later with pandas (`pip install pandas`).

    python run_pipeline.py my_file.csv              # writes my_file_report.html next to the input
    python run_pipeline.py my_file.csv --estimate   # only says how long a run would take; makes no lookups

To start with the test files' lookups already cached (46 SNPs), copy `library.sqlite` to `~/.snp_report/library.sqlite`.

## Options

| Option | What it does |
|---|---|
| `-o REPORT.html` | where to write the report (default: the input's name + `_report.html`) |
| `--estimate` | read the file and print the expected run time, step by step, without going online |
| `--library PATH` | the local library (default `~/.snp_report/library.sqlite`) |
| `--max-snps N` | refuse files with more SNPs than this (default 2,000; see "Full chip files") |
| `--keep-workdir DIR` | keep the intermediate files, which include genotypes (deleted by default) |
| `--lookups FILE.py` | where the lookup functions come from (default `lookups_public.py`) |
| `--pubmed FILE.json ...` | PubMed records saved earlier, used instead of fetching them |

## Input files

Columns are recognised by name or by content, in any order, separated by commas, tabs, semicolons or `|`:

- **rsID** (required): any column of rs numbers. Promethease's `rs123(A;G)` also carries the genotype.
- **Genotype** (required): a column named genotype, result or call, or two allele columns. `AG`, `A/G`, `A;G` and
  `(A;G)` all work, and so do single letters (X, Y or mitochondrial calls).
- **Frequency** (optional): how common the person's genotype is, in percent or as a fraction (Promethease's `Freq`).
  It is used only to tell which DNA strand an A/T or C/G SNP is written on, and only when it clearly fits one reading.
- **Gene, summary/notes, chromosome, position** (optional). Notes are read only for gene names, which label loci when
  the catalog agrees. Anything they say about conditions is ignored, and so is the file's name.

Raw 23andMe and AncestryDNA downloads work too (their comment headers are skipped). Rows with no call (`--`, `00`),
insertions or deletions (`I`, `D`), repeated rsIDs or unreadable genotypes are skipped and counted in the report.

If a file can't be read as it is (its rows don't line up with the header, or no rsID or genotype column turns up), it
is repaired first by `fix_csv.py`, and the report's data checks list what was changed. The repair straightens curly
quotes and removes quotes around fields or whole lines. It rewrites alleles split by a comma or semicolon with a slash,
so `rs123(A,G)` no longer splits a row, and it drops a leading Index column. Then it moves the genotype out of the
marker cell into a new `allele` column. To see the repaired file itself: `python fix_csv.py FILE.csv -o cleaned.csv`.

## What it sends and what it keeps

Sent out: rsIDs (to the GWAS Catalog and gnomAD), study accessions (GWAS Catalog), gnomAD variant IDs, and PubMed IDs
(NCBI). Never a genotype.

Kept: the library, an SQLite file holding each SNP's catalog associations, its gnomAD alleles and frequencies, study
records, paper details, and how long lookups took. It holds no genotypes. Entries older than 180 days are fetched again,
falling back to the old copy when offline. `python snp_library.py stats` shows what's in it, and
`python snp_library.py missing FILE` lists the SNPs a file would still need.

## Run time

Lookups take nearly all of it. Measured on a 10-SNP test: about 11 s per new SNP at the GWAS Catalog (for SNPs with
hundreds of associations), about 11 s per SNP at gnomAD (it allows 10 queries a minute), about 0.5 s per study record
and roughly 1 s per paper. SNPs already in the library cost nothing.

- `--estimate` adds this up for a file. Counts are exact for SNPs in the library and projected from the library's
  averages for the rest, and the seconds per lookup switch to your own measured times after a few lookups.
- During a run, each lookup step prints a progress line with the time left: the measured pace of that step, plus the
  estimate for the steps still to come. In a terminal the line redraws in place; in a log file it is written every 10%.

## How a dial is worked out

- Each catalog trait with an odds ratio and a reported risk allele becomes a condition (a short synonym list merges a
  few asthma and allergy labels). Labels that name a measurement, colour, stage, drug response, medication use or a
  relative's history aren't treated as conditions. Studies of one subgroup, patient-vs-patient comparisons and pooled
  disease groups are left out.
- Genotypes and risk alleles are put on the same DNA strand using gnomAD v4.
- SNPs within 500 kb count as one locus, led by its largest study. Each locus adds ln(OR) x (copies - 2 x allele
  frequency), so the dial shows the odds compared with an average genotype, with a 95% range from the studies'
  confidence intervals.
- The default uses genome-wide significant results (p <= 5e-8). The report's smaller-studies switch adds replicated
  results down to p <= 1e-5 above a minimum study size.

## Known limits

- Conditions are the catalog's own labels. Related labels aren't merged, so "Alzheimer disease" and "Late-onset
  Alzheimer's disease" get separate cards.
- Only per-copy (additive) effects are scored. A catalog record with mixed-up alleles, or an effect measured under a
  recessive model, can point the wrong way. The card warns when the risk allele is very common (over 85%) and has an
  odds ratio of 1.5 or more; test file 2's HFE and hip osteoarthritis card shows this warning.
- Linkage between SNPs is handled crudely: SNPs within 500 kb are one locus, so APOE's two SNPs count once.
- At most 300 associations per SNP are used (the most significant ones).
- An absolute risk (a percentage) is shown only for asthma, using the CDC adult baseline.
- Plain-language notes exist for a few biomarkers. Other measures show the catalog's label, at most 3 per SNP.
- `lookups_public.py` was checked offline against the services' record formats but hasn't been run against the live
  services yet, so watch its first run.

## Full chip files (not built yet)

A raw 23andMe or AncestryDNA file has hundreds of thousands of SNPs. Looking each one up would take months:
`--estimate` on a synthetic 600,000-row file came to about 140 days, so normal runs refuse files over `--max-snps`. The
way to handle them is a local-catalog mode. It would download the GWAS Catalog's full association table once, join it
with the genotype file on the computer, and go online only for the SNPs that have associations, so far fewer rsIDs
would leave the computer.

## Files

- `run_pipeline.py`: the command.
- `stages/`: the ten steps (read, catalog, gnomAD, studies, strand, scoring, biomarkers, references, cards, page).
- `snp_library.py`: the local library.
- `lookups_public.py`: the web lookups.
- `estimate.py`: the run-time estimate.
- `progress.py`: the progress lines.
- `fix_csv.py`: the repair for files that can't be read as they are.
- `library.sqlite`: a library seeded with the test files' lookups.
- `examples/qzv_trembalo_9.csv`: a hypothetical test file with another column layout.
