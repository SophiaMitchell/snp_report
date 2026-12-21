"""snp_library.py - a local library of everything looked up about SNPs, so each one is fetched only once.

It holds public reference data only, keyed by rsID, GWAS Catalog study accession or PubMed ID.
It never stores anyone's genotypes, so a second CSV with the same SNPs (any alleles) needs no lookups.
Entries older than max_age_days count as stale and are fetched again, because the GWAS Catalog keeps
adding studies; if a refetch fails (offline), ensure(..., on_error="stale") falls back to the old copy.

    lib = SnpLibrary("~/.snp_report/library.sqlite")
    assoc = lib.ensure("gwas", rsids, fetch_gwas_associations)   # fetch only what is missing
"""
import json
import sqlite3
import time
from pathlib import Path

SCHEMA_VERSION = 1
TABLES = {
    "gwas": "GWAS Catalog associations for an rsID (an empty result is cached too)",
    "alleles": "gnomAD v4 variant IDs (+ strand alleles) and allele frequencies for an rsID",
    "studies": "GWAS Catalog study record (sample size, ancestry) by accession",
    "papers": "PubMed metadata (journal, year, DOI, correction notices) by PubMed ID",
}


class SnpLibrary:
    def __init__(self, path="~/.snp_report/library.sqlite", max_age_days=180):
        self.path = Path(path).expanduser()
        self.path.parent.mkdir(parents=True, exist_ok=True)
        self.max_age = max_age_days * 86400
        self.last_fetched = {}
        self.db = sqlite3.connect(self.path)
        for t in TABLES:
            self.db.execute(f"CREATE TABLE IF NOT EXISTS {t} (key TEXT PRIMARY KEY, data TEXT NOT NULL, "
                            "fetched_at REAL NOT NULL, source TEXT)")
        self.db.execute("CREATE TABLE IF NOT EXISTS meta (key TEXT PRIMARY KEY, value TEXT)")
        self.db.execute("INSERT OR IGNORE INTO meta VALUES ('schema_version', ?)", (str(SCHEMA_VERSION),))
        self.db.commit()

    @staticmethod
    def _check(table):
        if table not in TABLES:
            raise ValueError(f"unknown table {table!r}; use one of {sorted(TABLES)}")

    def get(self, table, key, allow_stale=False):
        """The cached data for key, or None if absent (or stale, unless allow_stale)."""
        self._check(table)
        row = self.db.execute(f"SELECT data, fetched_at FROM {table} WHERE key = ?", (key,)).fetchone()
        if row is None or (not allow_stale and time.time() - row[1] > self.max_age):
            return None
        return json.loads(row[0])

    def put(self, table, key, data, source="", fetched_at=None):
        self._check(table)
        self.db.execute(f"INSERT OR REPLACE INTO {table} VALUES (?, ?, ?, ?)",
                        (key, json.dumps(data), fetched_at or time.time(), source))
        self.db.commit()

    def missing(self, table, keys):
        """Keys (in first-seen order, no repeats) that are not cached or are stale."""
        return [k for k in dict.fromkeys(keys) if self.get(table, k) is None]

    def ensure(self, table, keys, fetch, source="", on_error="raise", progress=None):
        """Return {key: data} for every key, calling fetch(key) only for keys not cached or stale.

        on_error="stale" falls back to an expired copy when a refetch fails (e.g. offline). progress, if given, is called
        with the number of keys to fetch and must return an object with a step() method (see progress.py)."""
        out, fetched = {}, []
        need = self.missing(table, keys)
        bar = progress(len(need)) if (progress and need) else None
        for k in dict.fromkeys(keys):
            data = self.get(table, k)
            if data is None:
                try:
                    t0 = time.time()
                    data = fetch(k)
                    self.note_seconds(table, time.time() - t0)
                except Exception:
                    data = self.get(table, k, allow_stale=True)
                    if data is None or on_error != "stale":
                        raise
                else:
                    self.put(table, k, data, source)
                    fetched.append(k)
                if bar: bar.step()
            out[k] = data
        self.last_fetched[table] = fetched
        return out

    def note_seconds(self, table, seconds):
        """Remember how long one lookup took (the last 200 per table), for run-time estimates."""
        key = f"seconds:{table}"
        row = self.db.execute("SELECT value FROM meta WHERE key = ?", (key,)).fetchone()
        xs = (json.loads(row[0]) if row else [])[-199:] + [round(seconds, 3)]
        self.db.execute("INSERT OR REPLACE INTO meta VALUES (?, ?)", (key, json.dumps(xs)))
        self.db.commit()

    def seconds_per_lookup(self, table):
        """Mean seconds per lookup measured on this computer, or None before 5 lookups."""
        row = self.db.execute("SELECT value FROM meta WHERE key = ?", (f"seconds:{table}",)).fetchone()
        xs = json.loads(row[0]) if row else []
        return sum(xs) / len(xs) if len(xs) >= 5 else None

    def stats(self):
        return {t: self.db.execute(f"SELECT COUNT(*) FROM {t}").fetchone()[0] for t in TABLES}

    def close(self):
        self.db.close()


if __name__ == "__main__":
    import argparse
    import re
    ap = argparse.ArgumentParser(description="Inspect the local SNP library")
    ap.add_argument("--db", default="~/.snp_report/library.sqlite")
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("stats", help="how many entries each table holds")
    m = sub.add_parser("missing", help="rsIDs in a file that would still need a lookup")
    m.add_argument("file")
    args = ap.parse_args()
    lib = SnpLibrary(args.db)
    if args.cmd == "stats":
        print(json.dumps(lib.stats(), indent=2))
    else:
        rsids = re.findall(r"\brs\d+\b", Path(args.file).read_text())
        need = lib.missing("gwas", rsids)
        print(f"{len(set(rsids))} rsIDs in the file; {len(need)} need a GWAS Catalog lookup")
        print("\n".join(need))
