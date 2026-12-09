#!/usr/bin/env python3
"""Import custom HMMs from the all_additional_hmms collection that no other source covers.

Source: all_additional_hmms_v<N>.hmm (Perlmutter: /global/homes/u/ukaraoz/m4915/ref_data/additional_hmms/).
  Not a public download: the file is identified by its sha256, which is part of the release name,
  so a changed file becomes a new release.

Which models: the names in models.txt (one per line) next to this script. These are the custom builds
  that are not in the microtrait release, KOfam, METABOLIC, TIGRFAM, Pfam or rubisco-genomics:
  coxL_v2, mxaF_v2, PQQ_ADH_v2, xoxF_v2 (newer builds of microtrait models, ACC microtraithmm:*) and
  4hbl_arch. This source is self-contained: it reads nothing from the other sources.

Each model: converted with hmmconvert, NAME and ACC set to additional:<original NAME>; DESC and
  GA/TC/NC kept as in the file. The original ACC is in manifest.tsv.

Output
  <data-dir>/<release>/additional.hmm.gz     the selected models, converted (git-ignored)
  <data-dir>/<release>/hmm/<name>.hmm        only with --per-model
  releases/<release>/manifest.tsv            one row per model (original NAME/ACC, cutoffs, checksums)
  releases/<release>/release.json            provenance
  versions.tsv                               one row per import

Release name: v<N>-<first 7 characters of the input sha256>, e.g. v5-4b4aebd (the same on any machine;
  the file modification time is recorded but can change when the file is copied).
Requires Python 3 and HMMER (hmmconvert, hmmpress).
"""
import argparse, csv, datetime, gzip, hashlib, io, json, os, re, subprocess, sys, tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
DEFAULT_INPUT = "/global/homes/u/ukaraoz/m4915/ref_data/additional_hmms/all_additional_hmms_v5.hmm"
PREFIX = "additional"
VERSIONS_COLS = ["release", "imported_at", "origin", "input_size", "input_mtime", "input_sha256", "models_in_input",
                 "n_models", "hmmconvert_version", "output_sha256"]


def gz_text(path, compresslevel=9):
    """Text gzip writer with a fixed header (mtime 0), so the same content gives the same bytes and sha256."""
    return io.TextIOWrapper(gzip.GzipFile(path, "wb", compresslevel=compresslevel, mtime=0), encoding="utf-8")


def log(m):
    print(f"[import_additional] {m}", file=sys.stderr, flush=True)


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


def split_models(text):
    for block in text.split("\n//")[:-1]:
        block = block.lstrip("\n")
        if block:
            yield block + "\n//\n"


def hv(text, key):
    m = re.search(rf"^{key}\s+(.*)$", text, re.M)
    return m.group(1).strip().rstrip(";") if m else ""


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--input", default=DEFAULT_INPUT, help="all_additional_hmms_v<N>.hmm (default: the Perlmutter path)")
    ap.add_argument("--origin", help="where the input lives, recorded in provenance (default: perlmutter:<default path> "
                                     "when --input is a copy, else the input path)")
    ap.add_argument("--models", default=os.path.join(HERE, "models.txt"), help="names to import, one per line")
    ap.add_argument("--data-dir", default=os.path.join(HERE, "data"), help="HMM output (git-ignored)")
    ap.add_argument("--per-model", action="store_true", help="also write one .hmm file per model")
    ap.add_argument("--force", action="store_true", help="redo an import already in versions.tsv")
    a = ap.parse_args()

    inp = os.path.abspath(a.input)
    if not os.path.exists(inp):
        sys.exit(f"input not found: {inp} (give --input)")
    origin = a.origin or (inp if inp == DEFAULT_INPUT else f"perlmutter:{DEFAULT_INPUT}")
    m = re.search(r"_v(\d+)\.hmm$", inp)
    if not m:
        sys.exit("input name must end in _v<N>.hmm")
    mtime = datetime.datetime.fromtimestamp(os.path.getmtime(inp), datetime.timezone.utc)
    in_sha = sha256(inp)
    wanted = [l.strip() for l in open(a.models) if l.strip() and not l.startswith("#")]

    versions_path = os.path.join(HERE, "versions.tsv")
    prior = []
    if os.path.exists(versions_path):
        with open(versions_path) as f:
            prior = list(csv.DictReader(f, delimiter="\t"))
    same = [r for r in prior if r["input_sha256"] == in_sha]
    release = f"v{m.group(1)}-{in_sha[:7]}"
    cache = os.path.join(a.data_dir, release)
    out_db = os.path.join(cache, "additional.hmm.gz")
    if same and os.path.exists(out_db) and not a.force:
        log(f"release {release} already imported (use --force to redo)")
        return

    hmmconvert_version = run(["hmmconvert", "-h"]).decode().splitlines()[1].lstrip("# ").strip()
    conv = run(["hmmconvert", inp]).decode()
    found = {hv(b, "NAME"): b for b in split_models(conv)}
    missing = [n for n in wanted if n not in found]
    if missing:
        sys.exit(f"not in {inp}: {', '.join(missing)}")
    raw = {}
    for b in split_models(open(inp).read()):
        raw[hv(b, "NAME")] = b

    rows, out = [], []
    for n in wanted:
        c = found[n]
        name = f"{PREFIX}:{n}"
        lines = [l for l in c.split("\n") if not l.startswith("ACC ")]
        i = next(i for i, l in enumerate(lines) if l.startswith("NAME "))
        lines[i] = f"NAME  {name}"
        lines.insert(i + 1, f"ACC   {name}")
        text = "\n".join(lines)
        out.append((n, text))
        rows.append(dict(name=name, original_name=n, original_acc=hv(c, "ACC"), original_format=raw[n].split("\n", 1)[0].strip(),
                         description=hv(c, "DESC"), length=hv(c, "LENG"), nseq=hv(c, "NSEQ"), build_date=hv(c, "DATE"),
                         GA=hv(c, "GA"), TC=hv(c, "TC"), NC=hv(c, "NC"),
                         md5_original=hashlib.md5(raw[n].encode()).hexdigest(),
                         md5_model=hashlib.md5(text.encode()).hexdigest()))

    text = "".join(t for _, t in out)
    names = re.findall(r"^NAME\s+(\S+)", text, re.M)
    if len(names) != len(wanted) or len(set(names)) != len(names) or set(re.findall(r"^(HMMER3/\S+)", text, re.M)) != {"HMMER3/f"}:
        sys.exit("verification failed: model count, duplicate names or format")
    with tempfile.TemporaryDirectory() as tmp:
        p = os.path.join(tmp, "m.hmm")
        with open(p, "w") as f:
            f.write(text)
        run(["hmmpress", p])
    os.makedirs(cache, exist_ok=True)
    with gz_text(out_db + ".part") as f:
        f.write(text)
    os.replace(out_db + ".part", out_db)
    if a.per_model:
        os.makedirs(os.path.join(cache, "hmm"), exist_ok=True)
        for n, t in out:
            with open(os.path.join(cache, "hmm", n + ".hmm"), "w") as f:
                f.write(t)

    rel_dir = os.path.join(HERE, "releases", release)
    os.makedirs(rel_dir, exist_ok=True)
    with open(os.path.join(rel_dir, "manifest.tsv"), "w", newline="") as f:
        w = csv.DictWriter(f, list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    out_sha = sha256(out_db)
    info = dict(release=release, imported_at=datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds"),
                source=dict(origin=origin, size=os.path.getsize(inp), mtime=mtime.isoformat(timespec="seconds"),
                            sha256=in_sha, models_in_input=len(found)),
                selection=os.path.relpath(os.path.abspath(a.models), HERE), hmmconvert=hmmconvert_version,
                n_models=len(rows), naming=f"{PREFIX}:<original NAME>",
                output=dict(path=os.path.relpath(out_db, HERE), sha256=out_sha))
    with open(os.path.join(rel_dir, "release.json"), "w") as f:
        json.dump(info, f, indent=2)
        f.write("\n")
    kept = [r for r in prior if r["release"] != release]
    with open(versions_path, "w", newline="") as f:
        w = csv.DictWriter(f, VERSIONS_COLS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(kept)
        w.writerow(dict(release=release, imported_at=info["imported_at"], origin=origin, input_size=info["source"]["size"],
                        input_mtime=info["source"]["mtime"], input_sha256=in_sha, models_in_input=len(found),
                        n_models=len(rows), hmmconvert_version=hmmconvert_version, output_sha256=out_sha))
    log(f"release {release}: {len(rows)} of {len(found)} models imported from {origin}; wrote {out_db}")


if __name__ == "__main__":
    main()
