#!/usr/bin/env python3
"""Decide per run (SRR/ERR/DRR) whether it is used or excluded.
  1. Species: NCBI SRA runinfo ScientificName must be "Arabidopsis thaliana".
     Some GEO series mix A. thaliana with Marchantia, rice or A. lyrata runs, so filtering by series is not enough.
  2. Index runs: NCBI avgLength < 20 bp is excluded (e.g. a 6 bp barcode-only run).
  3. Manual decisions: metadata/exclude_manual.tsv (columns run, category, reason). category 'allow' = use
     (checked by a person); any other category (species, polysome, ...) = exclude.
     Runs whose organism is registered only to genus ("Arabidopsis") are not decided automatically: a person
     must add them to exclude_manual.tsv.
NCBI answers are cached in metadata/run_info.tsv (only runs missing from the cache are queried).
Usage:
  python -I check_runs.py study <study work dir>   rewrite srr.txt to the runs to use (original list kept as srr_all.txt),
                                                    excluded runs in <dir>/excluded_runs.tsv. exit 1 if any run is undecided
  python -I check_runs.py run <run>                exit 0 = use, 3 = excluded (reason printed), 1 = undecided
  python -I check_runs.py all                      query every run in metadata/runs.csv to fill the cache
"""
import csv
import fcntl
import os
import sys
import time
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET

WORK = os.environ["WORK"]
DIR = f"{WORK}/metadata"
INFO = f"{DIR}/run_info.tsv"
MANUAL = f"{DIR}/exclude_manual.tsv"
RUNS = f"{DIR}/runs.csv"
SPECIES = "Arabidopsis thaliana"
MIN_LEN = 20
COLS = ["run", "organism", "tax_id", "avg_len", "spots", "layout", "gsm", "fetched"]


def load_info():
    if not os.path.exists(INFO):
        return {}
    return {r["run"]: r for r in csv.DictReader(open(INFO), delimiter="\t")}


def ncbi(runs):
    """NCBI efetch runinfo, 200 runs per request; on failure wait 30 s, up to 3 retries"""
    out = {}
    for i in range(0, len(runs), 200):
        body = urllib.parse.urlencode(dict(db="sra", id=",".join(runs[i:i + 200]), rettype="runinfo")).encode()
        for t in range(4):
            try:
                x = urllib.request.urlopen("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi", body, timeout=120).read()
                break
            except Exception as e:
                print(f"no NCBI response ({t + 1}/4): {e}", file=sys.stderr)
                if t == 3:
                    raise
                time.sleep(30)
        for row in ET.fromstring(x).iter("Row"):
            g = lambda k: (row.findtext(k) or "").strip()
            out[g("Run")] = dict(run=g("Run"), organism=g("ScientificName"), tax_id=g("TaxID"), avg_len=g("avgLength"),
                                 spots=g("spots"), layout=g("LibraryLayout"), gsm=g("SampleName"),
                                 fetched=time.strftime("%Y-%m-%d"))
        time.sleep(0.4)  # NCBI E-utilities without an API key: max 3 requests per second
    return out


def ensure(runs):
    """Query runs missing from the cache and add them. Locked, since several batch lines may call this at once"""
    os.makedirs(DIR, exist_ok=True)
    with open(f"{DIR}/.lock", "w") as lk:
        fcntl.flock(lk, fcntl.LOCK_EX)
        info = load_info()
        miss = [r for r in dict.fromkeys(runs) if r not in info]
        if miss:
            info.update(ncbi(miss))
            with open(INFO + ".tmp", "w", newline="") as fh:
                w = csv.DictWriter(fh, COLS, delimiter="\t")
                w.writeheader()
                w.writerows(info[k] for k in sorted(info))
            os.replace(INFO + ".tmp", INFO)
    return info


def manual():
    if not os.path.exists(MANUAL):
        return {}
    return {r["run"]: (r["category"], r["reason"]) for r in csv.DictReader(open(MANUAL), delimiter="\t")}


def verdict(run, info, man):
    """None = use, string = reason for exclusion. KeyError = cannot decide"""
    if run in man:
        cat, why = man[run]
        return None if cat == "allow" else f"{cat}: {why}"
    i = info[run]  # not in NCBI -> KeyError -> manual check
    if i["organism"] == "Arabidopsis":
        raise KeyError(f"{run}: organism registered only to genus (Arabidopsis)")
    if i["organism"] != SPECIES:
        return f"species: {i['organism']}"
    if i["avg_len"] and int(i["avg_len"]) < MIN_LEN:
        return f"index_run: avgLength {i['avg_len']} bp"
    return None


def main():
    mode = sys.argv[1]
    man = manual()
    if mode == "run":
        run = sys.argv[2]
        try:
            v = verdict(run, ensure([run]), man)
        except KeyError as e:
            print(f"{run}: cannot decide (not in NCBI runinfo or organism unclear: {e}) -> manual check")
            sys.exit(1)
        if v:
            print(f"{run}: excluded - {v}")
            sys.exit(3)
        sys.exit(0)
    if mode == "study":
        d = sys.argv[2]
        if not os.path.exists(f"{d}/srr_all.txt"):
            os.replace(f"{d}/srr.txt", f"{d}/srr_all.txt")
        runs = open(f"{d}/srr_all.txt").read().split()
        info = ensure(runs)
        keep, drop, unknown = [], [], []
        for r in runs:
            try:
                v = verdict(r, info, man)
            except KeyError:
                unknown.append(r)
                continue
            (drop.append((r, v)) if v else keep.append(r))
        for path, text in [(f"{d}/srr.txt", "".join(f"{r}\n" for r in keep)),
                           (f"{d}/excluded_runs.tsv", "run\treason\n" + "".join(f"{r}\t{v}\n" for r, v in drop))]:
            with open(path + ".tmp", "w") as fh:
                fh.write(text)
            os.replace(path + ".tmp", path)
        print(f"{os.path.basename(d)}: use {len(keep)} / excluded {len(drop)} / undecided {len(unknown)}")
        if unknown:
            print("undecided runs (not in NCBI or organism only to genus) -> add allow/exclude to exclude_manual.tsv: "
                  + " ".join(unknown))
            sys.exit(1)
        if not keep:
            print("no usable run")
            sys.exit(1)
        return
    if mode == "all":
        runs = [r["run_accession"] for r in csv.DictReader(open(RUNS))]
        info = ensure(runs)
        print(f"runs.csv {len(runs)} runs, cache {len(info)} runs, missing {sum(r not in info for r in runs)}")
        return
    sys.exit(__doc__)


if __name__ == "__main__":
    main()
