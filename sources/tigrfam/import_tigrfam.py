#!/usr/bin/env python3
"""Import TIGRFAM models from the original TIGRFAMs release (NCBI FTP), convert them to the
current HMMER3 format and name them TIGR:<accession>.

Source: https://ftp.ncbi.nlm.nih.gov/hmm/TIGRFAMs/release_<release>/TIGRFAMs_<release>_HMM.LIB.gz
  TIGRFAMs is frozen at 15.0 (2014 content, posted 2018); later TIGR models live on in NCBIfam.

Which models
  default : the TIGR models used by the newest METABOLIC import (sources/metabolic/releases/*/manifest.tsv)
  --accessions FILE : one TIGR accession per line
  --all   : every model in the release

Output
  <data-dir>/<release>/tigrfam.hmm.gz        selected models, converted (git-ignored)
  <data-dir>/<release>/hmm/<acc>.hmm         only with --per-model
  releases/<release>/manifest.tsv            one row per model (cutoffs, checksums)
  releases/<release>/release.json            provenance
  versions.tsv                               one row per import

Each model: NAME TIGR:<acc>, ACC TIGR:<acc>; DESC, GA/TC/NC and the model are kept as
hmmconvert writes them. Requires Python 3, curl and HMMER (hmmconvert, hmmpress).
"""
import argparse, csv, datetime, glob, gzip, hashlib, io, json, os, re, subprocess, sys, tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
BASE = "https://ftp.ncbi.nlm.nih.gov/hmm/TIGRFAMs"



def gz_text(path, compresslevel=9):
    """Text gzip writer with a fixed header (mtime 0), so the same content gives the same bytes and sha256."""
    return io.TextIOWrapper(gzip.GzipFile(path, "wb", compresslevel=compresslevel, mtime=0), encoding="utf-8")

def log(m):
    print(f"[import_tigrfam] {m}", file=sys.stderr, flush=True)


def run(cmd, **kw):
    p = subprocess.run(cmd, capture_output=True, **kw)
    if p.returncode != 0:
        sys.exit(f"command failed: {' '.join(cmd)}\n{p.stderr.decode(errors='replace').strip()}")
    return p.stdout


def head(url):
    out = run(["curl", "-sSIL", "--fail", "--retry", "5", url]).decode()
    h = {}
    for line in out.strip().split("\r\n\r\n")[-1].splitlines()[1:]:
        if ":" in line:
            k, v = line.split(":", 1)
            h[k.strip().lower()] = v.strip()
    return h


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for c in iter(lambda: f.read(1 << 20), b""):
            h.update(c)
    return h.hexdigest()


def split_models(text):
    for block in text.split("\n//")[:-1]:
        block = block.lstrip("\n")
        if block:
            yield block + "\n//\n"


def hv(text, key):
    m = re.search(rf"^{key}\s+(.*)$", text, re.M)
    return m.group(1).strip().rstrip(";") if m else ""


def metabolic_accessions(prefix):
    mans = sorted(glob.glob(os.path.join(HERE, "..", "metabolic", "releases", "*", "manifest.tsv")))
    if not mans:
        sys.exit("no METABOLIC manifest found; give --accessions or --all")
    with open(mans[-1]) as f:
        accs = {r["name"].split(":", 1)[1] for r in csv.DictReader(f, delimiter="\t")
                if r.get("status", "imported") == "imported" and r["name"].startswith(prefix + ":")}
    return accs, os.path.relpath(mans[-1], HERE)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--release", default="15.0")
    ap.add_argument("--accessions", help="file with one TIGR accession per line")
    ap.add_argument("--all", action="store_true", help="import every model in the release")
    ap.add_argument("--data-dir", default=os.path.join(HERE, "data"))
    ap.add_argument("--per-model", action="store_true")
    ap.add_argument("--force", action="store_true", help="redo an import already in versions.tsv")
    a = ap.parse_args()

    url = f"{BASE}/release_{a.release}/TIGRFAMs_{a.release}_HMM.LIB.gz"
    h = head(url)
    if a.all:
        wanted, selection = None, "all"
    elif a.accessions:
        wanted = {l.strip() for l in open(a.accessions) if l.strip()}
        selection = f"file:{os.path.relpath(os.path.abspath(a.accessions), HERE)}"
    else:
        wanted, man = metabolic_accessions("TIGR")
        selection = f"METABOLIC import ({man})"
    release = a.release
    versions_path = os.path.join(HERE, "versions.tsv")
    # skip only if recorded AND the output is here (data/ is not in git, e.g. on a fresh clone)
    if os.path.exists(versions_path) and os.path.exists(os.path.join(a.data_dir, release, "tigrfam.hmm.gz")) and not a.force:
        with open(versions_path) as f:
            if any(r["release"] == release for r in csv.DictReader(f, delimiter="\t")):
                log(f"release {release} already imported (use --force to redo)")
                return

    cache = os.path.join(a.data_dir, release)
    os.makedirs(cache, exist_ok=True)
    lib = os.path.join(cache, os.path.basename(url))
    if not (os.path.exists(lib) and os.path.getsize(lib) == int(h.get("content-length", -1))):
        log(f"downloading {url}")
        run(["curl", "-sS", "--fail", "-L", "--retry", "5", "-C", "-", "-o", lib + ".part", url])
        os.replace(lib + ".part", lib)
    lib_sha = sha256(lib)

    with gzip.open(lib, "rt") as f:
        orig = {}
        for m in split_models(f.read()):
            orig[hv(m, "ACC")] = m
    if wanted is not None:
        missing = sorted(wanted - set(orig))
        if missing:
            sys.exit(f"not in TIGRFAMs {release}: {missing}")
    accs = sorted(orig if wanted is None else wanted)

    with tempfile.TemporaryDirectory() as tmp:
        src = os.path.join(tmp, "in.hmm")
        with open(src, "w") as f:
            f.writelines(orig[x] for x in accs)
        conv = list(split_models(run(["hmmconvert", src]).decode()))
    hmmconvert_version = run(["hmmconvert", "-h"]).decode().splitlines()[1].lstrip("# ").strip()

    rows, out = [], []
    for acc, c in zip(accs, conv):
        if hv(c, "ACC") != acc:
            sys.exit(f"conversion order mismatch at {acc}")
        lines = [l for l in c.split("\n") if not l.startswith("ACC ")]
        i = next(i for i, l in enumerate(lines) if l.startswith("NAME "))
        lines[i] = f"NAME  TIGR:{acc}"
        lines.insert(i + 1, f"ACC   TIGR:{acc}")
        new = "\n".join(lines)
        out.append((acc, new))
        body = new[new.find("\nHMM ") + 1:]
        rows.append(dict(name=f"TIGR:{acc}", accession=f"TIGR:{acc}", original_name=hv(orig[acc], "NAME"),
                         original_format=orig[acc].split("\n", 1)[0], description=hv(new, "DESC"),
                         length=hv(new, "LENG"), nseq=hv(new, "NSEQ"), date=hv(new, "DATE"),
                         GA=hv(new, "GA"), TC=hv(new, "TC"), NC=hv(new, "NC"),
                         md5_original=hashlib.md5(orig[acc].encode()).hexdigest(),
                         md5_imported=hashlib.md5(new.encode()).hexdigest(),
                         md5_model_body=hashlib.md5(body.encode()).hexdigest()))

    db = os.path.join(cache, "tigrfam.hmm.gz")
    with gz_text(db + ".part") as f:
        f.writelines(t for _, t in out)
    os.replace(db + ".part", db)
    if a.per_model:
        os.makedirs(os.path.join(cache, "hmm"), exist_ok=True)
        for acc, t in out:
            with open(os.path.join(cache, "hmm", acc + ".hmm"), "w") as f:
                f.write(t)
    with tempfile.TemporaryDirectory() as tmp:
        p = os.path.join(tmp, "t.hmm")
        with open(p, "w") as f:
            f.writelines(t for _, t in out)
        names = re.findall(r"^NAME\s+(\S+)", open(p).read(), re.M)
        if len(names) != len(rows) or len(set(names)) != len(names):
            sys.exit("verification failed: model count or duplicate names")
        run(["hmmpress", p])

    rel_dir = os.path.join(HERE, "releases", release)
    os.makedirs(rel_dir, exist_ok=True)
    cols = list(rows[0])
    with open(os.path.join(rel_dir, "manifest.tsv"), "w", newline="") as f:
        w = csv.DictWriter(f, cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    out_sha = sha256(db)
    info = dict(release=release, imported_at=datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds"),
                source=dict(url=url, last_modified=h.get("last-modified", ""), etag=h.get("etag", "").strip('"'),
                            size=os.path.getsize(lib), sha256=lib_sha, models_in_release=len(orig)),
                selection=selection, n_models=len(rows), hmmconvert=hmmconvert_version,
                naming="NAME/ACC TIGR:<accession>", output=dict(path=os.path.relpath(db, HERE), sha256=out_sha))
    with open(os.path.join(rel_dir, "release.json"), "w") as f:
        json.dump(info, f, indent=2)
        f.write("\n")
    kept = []
    if os.path.exists(versions_path):   # a rerun replaces the row of the same release and selection
        with open(versions_path) as f:
            kept = [r for r in csv.reader(f, delimiter="\t")][1:]
        kept = [r for r in kept if r and not (r[0] == release and r[7] == selection)]
    with open(versions_path, "w", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["release", "imported_at", "url", "last_modified", "size", "sha256", "models_in_release",
                        "selection", "n_models", "hmmconvert_version", "output_sha256"])
        w.writerows(kept)
        w.writerow([release, info["imported_at"], url, info["source"]["last_modified"], info["source"]["size"],
                    lib_sha, len(orig), selection, len(rows), hmmconvert_version, out_sha])
    log(f"TIGRFAMs {release}: {len(rows)} of {len(orig)} models imported ({selection}); wrote {db}")


if __name__ == "__main__":
    main()
