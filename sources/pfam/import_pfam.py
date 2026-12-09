#!/usr/bin/env python3
"""Import Pfam models from the original source (InterPro), convert them to the current
HMMER3 format and name them PFAM:<accession>.

Source: InterPro API, one model per accession:
  https://www.ebi.ac.uk/interpro/api/entry/pfam/<PFnnnnn>?annotation=hmm
  The Pfam release is read from https://www.ebi.ac.uk/interpro/api/ and recorded; every
  model keeps its versioned accession (e.g. PF00296.28) in ACC.

Which models
  default : the Pfam models used by the newest METABOLIC import (sources/metabolic/releases/*/manifest.tsv)
  --accessions FILE : one Pfam accession (PFnnnnn) per line

Output
  <data-dir>/<release>/pfam.hmm.gz          selected models, converted (git-ignored)
  <data-dir>/<release>/raw/<acc>.hmm        the files as downloaded
  <data-dir>/<release>/hmm/<acc>.hmm        only with --per-model
  releases/<release>/manifest.tsv           one row per model (cutoffs, versions, checksums)
  releases/<release>/release.json           provenance
  versions.tsv                              one row per import

Each model: NAME PFAM:<PFnnnnn>, ACC PFAM:<PFnnnnn.version>; DESC, GA/TC/NC and the model are
kept as hmmconvert writes them. Requires Python 3, curl and HMMER (hmmconvert, hmmpress).
"""
import argparse, csv, datetime, glob, gzip, hashlib, io, json, os, re, subprocess, sys, tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
API = "https://www.ebi.ac.uk/interpro/api"



def gz_text(path, compresslevel=9):
    """Text gzip writer with a fixed header (mtime 0), so the same content gives the same bytes and sha256."""
    return io.TextIOWrapper(gzip.GzipFile(path, "wb", compresslevel=compresslevel, mtime=0), encoding="utf-8")

def log(m):
    print(f"[import_pfam] {m}", file=sys.stderr, flush=True)


def run(cmd, **kw):
    p = subprocess.run(cmd, capture_output=True, **kw)
    if p.returncode != 0:
        sys.exit(f"command failed: {' '.join(cmd)}\n{p.stderr.decode(errors='replace').strip()}")
    return p.stdout


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for c in iter(lambda: f.read(1 << 20), b""):
            h.update(c)
    return h.hexdigest()


def hv(text, key):
    m = re.search(rf"^{key}\s+(.*)$", text, re.M)
    return m.group(1).strip().rstrip(";") if m else ""


def metabolic_accessions():
    mans = sorted(glob.glob(os.path.join(HERE, "..", "metabolic", "releases", "*", "manifest.tsv")))
    if not mans:
        sys.exit("no METABOLIC manifest found; give --accessions")
    with open(mans[-1]) as f:
        accs = {r["name"].split(":", 1)[1] for r in csv.DictReader(f, delimiter="\t")
                if r.get("status", "imported") == "imported" and r["name"].startswith("PFAM:")}
    return accs, os.path.relpath(mans[-1], HERE)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--accessions", help="file with one Pfam accession (PFnnnnn) per line")
    ap.add_argument("--data-dir", default=os.path.join(HERE, "data"))
    ap.add_argument("--per-model", action="store_true")
    ap.add_argument("--force", action="store_true", help="redo an import of the same Pfam release")
    a = ap.parse_args()

    info_api = json.loads(run(["curl", "-sS", "--fail", "--retry", "5", f"{API}/"]))
    pf = info_api["databases"]["pfam"]
    release, release_date = pf["version"], pf.get("releaseDate", "")
    if a.accessions:
        wanted = sorted({l.strip().split(".")[0] for l in open(a.accessions) if l.strip()})
        selection = f"file:{os.path.relpath(os.path.abspath(a.accessions), HERE)}"
    else:
        w, man = metabolic_accessions()
        wanted, selection = sorted(w), f"METABOLIC import ({man})"

    versions_path = os.path.join(HERE, "versions.tsv")
    # skip only if recorded AND the output is here (data/ is not in git, e.g. on a fresh clone)
    if os.path.exists(versions_path) and os.path.exists(os.path.join(a.data_dir, release, "pfam.hmm.gz")) and not a.force:
        with open(versions_path) as f:
            if any(r["release"] == release and r["selection"] == selection for r in csv.DictReader(f, delimiter="\t")):
                log(f"Pfam {release} already imported for this selection (use --force to redo)")
                return

    cache = os.path.join(a.data_dir, release)
    raw_dir = os.path.join(cache, "raw")
    os.makedirs(raw_dir, exist_ok=True)
    orig = {}
    for acc in wanted:
        url = f"{API}/entry/pfam/{acc}?annotation=hmm"
        p = os.path.join(raw_dir, acc + ".hmm")
        if not os.path.exists(p):
            gz = run(["curl", "-sS", "--fail", "-L", "--retry", "5", url])
            with open(p, "wb") as f:
                f.write(gzip.decompress(gz))
        orig[acc] = (open(p).read(), url, sha256(p))
        if not hv(orig[acc][0], "ACC").startswith(acc):
            sys.exit(f"{acc}: downloaded model has ACC {hv(orig[acc][0], 'ACC')}")

    with tempfile.TemporaryDirectory() as tmp:
        src = os.path.join(tmp, "in.hmm")
        with open(src, "w") as f:
            f.writelines(orig[x][0] for x in wanted)
        conv = [b.lstrip("\n") + "\n//\n" for b in run(["hmmconvert", src]).decode().split("\n//")[:-1]]
    hmmconvert_version = run(["hmmconvert", "-h"]).decode().splitlines()[1].lstrip("# ").strip()

    rows, out = [], []
    for acc, c in zip(wanted, conv):
        vacc = hv(c, "ACC")
        if not vacc.startswith(acc):
            sys.exit(f"conversion order mismatch at {acc}")
        lines = [l for l in c.split("\n") if not l.startswith("ACC ")]
        i = next(i for i, l in enumerate(lines) if l.startswith("NAME "))
        lines[i] = f"NAME  PFAM:{acc}"
        lines.insert(i + 1, f"ACC   PFAM:{vacc}")
        new = "\n".join(lines)
        out.append((acc, new))
        body = new[new.find("\nHMM ") + 1:]
        text, url, raw_sha = orig[acc]
        rows.append(dict(name=f"PFAM:{acc}", accession=f"PFAM:{vacc}", original_name=hv(text, "NAME"),
                         original_format=text.split("\n", 1)[0], description=hv(new, "DESC"),
                         length=hv(new, "LENG"), nseq=hv(new, "NSEQ"), date=hv(new, "DATE"),
                         GA=hv(new, "GA"), TC=hv(new, "TC"), NC=hv(new, "NC"), url=url, sha256_original=raw_sha,
                         md5_original=hashlib.md5(text.encode()).hexdigest(),
                         md5_imported=hashlib.md5(new.encode()).hexdigest(),
                         md5_model_body=hashlib.md5(body.encode()).hexdigest()))

    db = os.path.join(cache, "pfam.hmm.gz")
    with gz_text(db + ".part") as f:
        f.writelines(t for _, t in out)
    os.replace(db + ".part", db)
    if a.per_model:
        os.makedirs(os.path.join(cache, "hmm"), exist_ok=True)
        for acc, t in out:
            with open(os.path.join(cache, "hmm", acc + ".hmm"), "w") as f:
                f.write(t)
    with tempfile.TemporaryDirectory() as tmp:
        p = os.path.join(tmp, "p.hmm")
        with open(p, "w") as f:
            f.writelines(t for _, t in out)
        names = re.findall(r"^NAME\s+(\S+)", open(p).read(), re.M)
        if len(names) != len(rows) or len(set(names)) != len(names):
            sys.exit("verification failed: model count or duplicate names")
        run(["hmmpress", p])

    rel_dir = os.path.join(HERE, "releases", release)
    os.makedirs(rel_dir, exist_ok=True)
    with open(os.path.join(rel_dir, "manifest.tsv"), "w", newline="") as f:
        w = csv.DictWriter(f, list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    out_sha = sha256(db)
    info = dict(release=release, release_date=release_date,
                imported_at=datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds"),
                source=dict(api=API, interpro_version=info_api["databases"].get("interpro", {}).get("version", "")),
                selection=selection, n_models=len(rows), hmmconvert=hmmconvert_version,
                naming="NAME PFAM:<PFnnnnn>, ACC PFAM:<PFnnnnn.version>",
                output=dict(path=os.path.relpath(db, HERE), sha256=out_sha))
    with open(os.path.join(rel_dir, "release.json"), "w") as f:
        json.dump(info, f, indent=2)
        f.write("\n")
    kept = []
    if os.path.exists(versions_path):   # a rerun replaces the row of the same release and selection
        with open(versions_path) as f:
            kept = [r for r in csv.reader(f, delimiter="\t")][1:]
        kept = [r for r in kept if r and not (r[0] == release and r[4] == selection)]
    with open(versions_path, "w", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["release", "release_date", "imported_at", "source", "selection", "n_models",
                        "hmmconvert_version", "output_sha256"])
        w.writerows(kept)
        w.writerow([release, release_date, info["imported_at"], API, selection, len(rows), hmmconvert_version, out_sha])
    log(f"Pfam {release}: {len(rows)} models imported ({selection}); wrote {db}")


if __name__ == "__main__":
    main()
