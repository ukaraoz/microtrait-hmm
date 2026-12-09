#!/usr/bin/env python3
"""Import the form-specific rubisco HMMs of Jaffe et al. (https://github.com/alexanderjaffe/rubisco-genomics),
convert them to the current HMMER3 format and name them rubisco-genomics:<form>.

Source: hmms/*.hmm in the repository, pinned to the commit that last changed hmms/ (or --commit).
  Nine profiles, one per rubisco form group (I, II, II/III, III-A, III-B, III-C, III-like,
  III-transaldolase, IV). hmms/rubisco_all_profiles.hmm is the same nine models concatenated; the
  import checks that and records it.

Cutoffs: the profiles carry no GA/TC/NC. The paper's notebook (notebooks/deepeco-refine-rubisco.ipynb)
  runs hmmsearch with all nine, keeps the best-scoring profile per protein with >50% profile
  coverage, and then applies per-form score thresholds read from rubisco_thresholds.tsv, a file
  that is not in the repository. No TC is added; the classification rule is in release.json.

Output
  <data-dir>/<release>/rubisco.hmm.gz        the nine models, converted (git-ignored)
  <data-dir>/<release>/hmm/<form>.hmm        only with --per-model
  releases/<release>/manifest.tsv            one row per model (source file, checksums, size)
  releases/<release>/release.json            provenance and the classification rule
  versions.tsv                               one row per import

Each model: NAME and ACC rubisco-genomics:<form> (form = file stem), DESC added; the model is kept
as hmmconvert writes it. Requires Python 3, curl and HMMER (hmmconvert, hmmpress).
"""
import argparse, csv, datetime, gzip, hashlib, io, json, os, re, subprocess, sys, tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = "alexanderjaffe/rubisco-genomics"
PREFIX = "rubisco-genomics"
COMBINED = "rubisco_all_profiles"
FORMS = {  # file stem -> description
    "I": "Rubisco form I large subunit (RbcL)",
    "II_II": "Rubisco form II",
    "II_III_II_III": "Rubisco form II/III",
    "III_A": "Rubisco form III-A",
    "III_B": "Rubisco form III-B",
    "III_C": "Rubisco form III-C",
    "III_Like": "Rubisco form III-like",
    "III_Transaldolase": "Rubisco form III-transaldolase",
    "IV": "Rubisco-like protein (form IV)",
}
CITATION = ("Jaffe AL et al. Abundant and metabolically flexible bacterial lineages underlie a vast potential "
            "for rubisco-mediated carbon fixation in the dark ocean (2025)")
RULE = ("hmmsearch with all nine profiles; per protein keep the best-scoring profile with >50% profile "
        "coverage (domtblout); form = that profile. The paper then applied per-form score thresholds "
        "(rubisco_thresholds.tsv, not published) and graftM placement with manual curation.")
VERSIONS_COLS = ["release", "imported_at", "commit", "commit_date", "n_models", "combined_matches",
                 "hmmconvert_version", "output_sha256"]


def gz_text(path, compresslevel=9):
    """Text gzip writer with a fixed header (mtime 0), so the same content gives the same bytes and sha256."""
    return io.TextIOWrapper(gzip.GzipFile(path, "wb", compresslevel=compresslevel, mtime=0), encoding="utf-8")


def log(m):
    print(f"[import_rubisco] {m}", file=sys.stderr, flush=True)


def run(cmd, **kw):
    p = subprocess.run(cmd, capture_output=True, **kw)
    if p.returncode != 0:
        sys.exit(f"command failed: {' '.join(cmd)}\n{p.stderr.decode(errors='replace').strip()}")
    return p.stdout


def github_json(url):
    return json.loads(run(["curl", "-sSL", "--fail", "--retry", "5", "-H", "Accept: application/vnd.github+json", url]))


def resolve_commit(commit):
    """(sha, date) of --commit, or of the last commit that changed hmms/."""
    if commit:
        c = github_json(f"https://api.github.com/repos/{REPO}/commits/{commit}")
    else:
        c = github_json(f"https://api.github.com/repos/{REPO}/commits?path=hmms&per_page=1")[0]
    return c["sha"], c["commit"]["committer"]["date"]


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
    ap.add_argument("--commit", help="repository commit (default: last commit that changed hmms/)")
    ap.add_argument("--data-dir", default=os.path.join(HERE, "data"), help="downloads and HMM output (git-ignored)")
    ap.add_argument("--per-model", action="store_true", help="also write one .hmm file per model")
    ap.add_argument("--force", action="store_true", help="redo an import already in versions.tsv")
    ap.add_argument("--check", action="store_true", help="only resolve and print the release")
    a = ap.parse_args()

    sha, cdate = resolve_commit(a.commit)
    release = f"{cdate[:10]}-{sha[:7]}"
    base = f"https://raw.githubusercontent.com/{REPO}/{sha}/hmms"
    if a.check:
        print(json.dumps(dict(release=release, commit=sha, commit_date=cdate, url=base), indent=2))
        return
    cache = os.path.join(a.data_dir, release)
    out_db = os.path.join(cache, "rubisco.hmm.gz")
    versions_path = os.path.join(HERE, "versions.tsv")
    # skip only if recorded AND the output is here (data/ is not in git, e.g. on a fresh clone)
    if os.path.exists(versions_path) and os.path.exists(out_db) and not a.force:
        with open(versions_path) as f:
            if any(r["release"] == release for r in csv.DictReader(f, delimiter="\t")):
                log(f"release {release} already imported (use --force to redo)")
                return

    raw_dir = os.path.join(cache, "raw")
    rel_dir = os.path.join(HERE, "releases", release)
    os.makedirs(raw_dir, exist_ok=True)
    os.makedirs(rel_dir, exist_ok=True)
    for stem in list(FORMS) + [COMBINED]:
        dest = os.path.join(raw_dir, stem + ".hmm")
        if not os.path.exists(dest):
            log(f"downloading hmms/{stem}.hmm at {sha[:7]}")
            run(["curl", "-sSL", "--fail", "--retry", "5", "-o", dest + ".part", f"{base}/{stem}.hmm"])
            os.replace(dest + ".part", dest)

    # the combined file must be exactly the nine per-form models
    combined = list(split_models(open(os.path.join(raw_dir, COMBINED + ".hmm")).read()))
    singles = {}
    for stem in FORMS:
        ms = list(split_models(open(os.path.join(raw_dir, stem + ".hmm")).read()))
        if len(ms) != 1:
            sys.exit(f"{stem}.hmm: expected exactly one model")
        singles[stem] = ms[0]
    combined_matches = sorted(combined) == sorted(singles.values())
    if not combined_matches:
        log(f"WARNING: {COMBINED}.hmm differs from the nine per-form files; importing the per-form files")

    hmmconvert_version = run(["hmmconvert", "-h"]).decode().splitlines()[1].lstrip("# ").strip()
    rows, out = [], []
    for stem, desc in FORMS.items():
        src = os.path.join(raw_dir, stem + ".hmm")
        raw = open(src, "rb").read()
        conv = run(["hmmconvert", src]).decode()
        name = f"{PREFIX}:{stem}"
        lines = [l for l in conv.split("\n") if not l.startswith(("ACC ", "DESC "))]
        i = next(i for i, l in enumerate(lines) if l.startswith("NAME "))
        lines[i] = f"NAME  {name}"
        lines[i + 1:i + 1] = [f"ACC   {name}", f"DESC  {desc}"]
        text = "\n".join(lines)
        out.append((stem, text))
        rows.append(dict(name=name, source_file=f"hmms/{stem}.hmm", original_name=hv(conv, "NAME"),
                         original_format=raw.decode(errors="replace").split("\n", 1)[0].strip(), description=desc,
                         length=hv(conv, "LENG"), nseq=hv(conv, "NSEQ"), GA=hv(conv, "GA"), TC=hv(conv, "TC"),
                         NC=hv(conv, "NC"), md5_original=hashlib.md5(raw).hexdigest(),
                         md5_model=hashlib.md5(text.encode()).hexdigest()))

    text = "".join(t for _, t in out)
    names = re.findall(r"^NAME\s+(\S+)", text, re.M)
    if len(names) != len(FORMS) or len(set(names)) != len(names) or set(re.findall(r"^(HMMER3/\S+)", text, re.M)) != {"HMMER3/f"}:
        sys.exit("verification failed: model count, duplicate names or format")
    with tempfile.TemporaryDirectory() as tmp:
        p = os.path.join(tmp, "m.hmm")
        with open(p, "w") as f:
            f.write(text)
        run(["hmmpress", p])
    with gz_text(out_db + ".part") as f:
        f.write(text)
    os.replace(out_db + ".part", out_db)
    if a.per_model:
        os.makedirs(os.path.join(cache, "hmm"), exist_ok=True)
        for stem, t in out:
            with open(os.path.join(cache, "hmm", stem + ".hmm"), "w") as f:
                f.write(t)

    with open(os.path.join(rel_dir, "manifest.tsv"), "w", newline="") as f:
        w = csv.DictWriter(f, list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    out_sha = sha256(out_db)
    info = dict(release=release, imported_at=datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds"),
                source=dict(repo=REPO, commit=sha, commit_date=cdate, url=base, license="MIT", citation=CITATION,
                            files={r["source_file"]: r["md5_original"] for r in rows}),
                combined_file=dict(file=f"hmms/{COMBINED}.hmm", same_as_per_form_files=combined_matches),
                hmmconvert=hmmconvert_version, n_models=len(rows),
                cutoffs="none in the profiles; per-form thresholds used in the paper are not published",
                classification_rule=RULE, naming=f"{PREFIX}:<file stem>",
                output=dict(path=os.path.relpath(out_db, HERE), sha256=out_sha))
    with open(os.path.join(rel_dir, "release.json"), "w") as f:
        json.dump(info, f, indent=2)
        f.write("\n")
    kept = []
    if os.path.exists(versions_path):   # a rerun replaces the row of the same release
        with open(versions_path) as f:
            kept = [r for r in csv.reader(f, delimiter="\t")][1:]
        kept = [r for r in kept if r and r[0] != release]
    with open(versions_path, "w", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(VERSIONS_COLS)
        w.writerows(kept)
        w.writerow([release, info["imported_at"], sha, cdate, len(rows), combined_matches, hmmconvert_version, out_sha])
    log(f"release {release}: {len(rows)} rubisco form models imported; combined file matches: {combined_matches}; wrote {out_db}")


if __name__ == "__main__":
    main()
