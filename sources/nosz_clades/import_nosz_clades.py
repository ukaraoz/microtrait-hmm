#!/usr/bin/env python3
"""Import the clade-specific nosZ (nitrous oxide reductase) HMMs and, where they exist, their seed sets.

Clades: NosZ falls into clade I ("typical", mostly Tat-exported, with nosR) and clade II ("atypical",
  Sec-exported, with nosB; Sanford et al. 2012 PNAS 109:19709; Jones et al. 2013 ISME J 7:417).

Models: the three FunGene HMMs published in Text S1 of Schacksen & Nielsen 2024, Appl Environ Microbiol
  (doi:10.1128/aem.02177-23), downloaded from Europe PMC:
    nosZ             clade I            638 positions, 18 seqs, FunGene 2009 (curator B. Stres)
    nosZ_atypical_1  clade II, group 1  765 positions, 19 seqs, FunGene 2015 (curator R. Sanford)
    nosZ_atypical_2  clade II, group 2  656 positions, 28 seqs, FunGene 2015 (curator R. Sanford)
  The models carry no GA/TC/NC, and the paper gives no score thresholds; none are added.

Seeds (the HMM training sequences), from RDP's Xander_assembler, gene_resource/<gene>/originaldata/,
  pinned to a commit (FunGene itself is offline):
    nosZ            -> nosZ.seeds + nosZ.aln        (18; the paper's nosZ model is this exact model)
    nosZ_atypical_2 -> nosZ_a2.seeds + nosZ_a2.aln  (28; Xander's nosZ_a2 is the same model to 1e-5)
    nosZ_atypical_1 -> no seed set found in any public source
  The import checks that each seed set's HMM is the paper's model (parameter by parameter) and that the
  number of seeds equals the model's NSEQ. The clade I seeds are also compared with the copy of FunGene's
  nosZ.seeds on Zenodo (doi:10.5281/zenodo.18662693).

Output
  <data-dir>/<release>/nosz_clades.hmm.gz        the three models, converted (git-ignored)
  <data-dir>/<release>/hmm/<model>.hmm           only with --per-model
  <data-dir>/<release>/seeds/<model>.faa, .sto   seed sequences and alignment (git-ignored)
  <data-dir>/<release>/raw/                      the downloaded originals
  releases/<release>/manifest.tsv                one row per model (clade, cutoffs, seed set, checks)
  releases/<release>/seeds.tsv                   one row per seed sequence (accession, organism, md5)
  releases/<release>/release.json, versions.tsv  provenance

Each model: NAME and ACC nosz-clades:<original NAME>; DESC states the clade. The models are converted
with hmmconvert. Requires Python 3, curl and HMMER (hmmconvert, hmmpress).
"""
import argparse, csv, datetime, gzip, hashlib, io, json, math, os, re, subprocess, sys, tempfile, zipfile

HERE = os.path.dirname(os.path.abspath(__file__))
PREFIX = "nosz-clades"
PAPER_DOI = "10.1128/aem.02177-23"
PAPER_PMC = "PMC11409646"
SUPP_URL = f"https://www.ebi.ac.uk/europepmc/webservices/rest/{PAPER_PMC}/supplementaryFiles"
SUPP_FILE = "aem.02177-23-s0001.txt"
XANDER = "rdpstaff/Xander_assembler"
XANDER_PATHS = ["gene_resource/nosZ", "gene_resource/nosZ_a2"]
ZENODO_SEEDS = "https://zenodo.org/api/records/18662693/files/nosZ.seeds/content"
MODELS = {  # paper model -> (clade, description, Xander seed directory or None)
    "nosZ": ("I", "nitrous oxide reductase NosZ, clade I (typical); FunGene nosZ", "nosZ"),
    "nosZ_atypical_1": ("II", "nitrous oxide reductase NosZ, clade II (atypical) group 1; FunGene nosZ_atypical_1", None),
    "nosZ_atypical_2": ("II", "nitrous oxide reductase NosZ, clade II (atypical) group 2; FunGene nosZ_atypical_2", "nosZ_a2"),
}
SAME_MODEL_TOL = 1e-4   # largest parameter difference accepted as "the same model" (rounding in saved files)
VERSIONS_COLS = ["release", "imported_at", "supplement_sha256", "xander_commit", "xander_commit_date", "n_models",
                 "n_seed_sets", "n_seeds", "hmmconvert_version", "output_sha256"]


def gz_text(path, compresslevel=9):
    """Text gzip writer with a fixed header (mtime 0), so the same content gives the same bytes and sha256."""
    return io.TextIOWrapper(gzip.GzipFile(path, "wb", compresslevel=compresslevel, mtime=0), encoding="utf-8")


def log(m):
    print(f"[import_nosz_clades] {m}", file=sys.stderr, flush=True)


def run(cmd, **kw):
    p = subprocess.run(cmd, capture_output=True, **kw)
    if p.returncode != 0:
        sys.exit(f"command failed: {' '.join(cmd)}\n{p.stderr.decode(errors='replace').strip()}")
    return p.stdout


def curl(url, dest=None):
    cmd = ["curl", "-sSL", "--fail", "--retry", "5", url]
    if url.startswith("https://api.github.com/"):
        cmd[1:1] = ["-H", "Accept: application/vnd.github+json"]
    if dest:
        run(cmd + ["-o", dest + ".part"])
        os.replace(dest + ".part", dest)
        return dest
    return run(cmd)


def sha256(data):
    return hashlib.sha256(data).hexdigest()


def split_models(text):
    for block in text.split("\n//")[:-1]:
        block = block.lstrip("\n")
        if block:
            yield block + "\n//\n"


def hv(text, key):
    m = re.search(rf"^{key}\s+(.*)$", text, re.M)
    return m.group(1).strip().rstrip(";") if m else ""


def convert(text):
    with tempfile.TemporaryDirectory() as tmp:
        p = os.path.join(tmp, "in.hmm")
        with open(p, "w") as f:
            f.write(text)
        return run(["hmmconvert", p]).decode()


def params(model):
    """All numbers of the model body (after the HMM line), '*' as inf."""
    body = model[model.index("\nHMM "):].split("\n", 3)[3]
    return [math.inf if x == "*" else float(x) for x in body.split() if x == "*" or re.fullmatch(r"-?\d+\.\d+", x)]


def max_diff(a, b):
    pa, pb = params(a), params(b)
    if len(pa) != len(pb) or any(math.isinf(x) != math.isinf(y) for x, y in zip(pa, pb)):
        return math.inf
    return max((abs(x - y) for x, y in zip(pa, pb) if not math.isinf(x)), default=0.0)


def fasta(text):
    out, name = [], None
    for line in text.splitlines():
        if line.startswith(">"):
            name = line[1:].strip()
            out.append([name, ""])
        elif name is not None:
            out[-1][1] += line.strip()
    return [(n, s) for n, s in out]


def seed_fields(header):
    acc = re.search(r"\|(?:ref|gb|emb|dbj)\|([^|]+)\|", header)
    org = re.search(r"\[([^\]]+)\]\s*$", header)
    desc = header.split("|")[-1].strip() if "|" in header else header
    return acc.group(1) if acc else header.split()[0], org.group(1) if org else "", re.sub(r"\s*\[[^\]]+\]\s*$", "", desc)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--xander-commit", help="Xander_assembler commit (default: last commit that changed the nosZ resources)")
    ap.add_argument("--data-dir", default=os.path.join(HERE, "data"), help="downloads and HMM output (git-ignored)")
    ap.add_argument("--per-model", action="store_true", help="also write one .hmm file per model")
    ap.add_argument("--force", action="store_true", help="redo an import already in versions.tsv")
    a = ap.parse_args()

    # pin Xander
    if a.xander_commit:
        c = json.loads(curl(f"https://api.github.com/repos/{XANDER}/commits/{a.xander_commit}"))
        xsha, xdate = c["sha"], c["commit"]["committer"]["date"]
    else:
        cs = [json.loads(curl(f"https://api.github.com/repos/{XANDER}/commits?path={p}&per_page=1"))[0] for p in XANDER_PATHS]
        c = max(cs, key=lambda c: c["commit"]["committer"]["date"])
        xsha, xdate = c["sha"], c["commit"]["committer"]["date"]
    release = f"aem.02177-23_xander-{xsha[:7]}"
    cache = os.path.join(a.data_dir, release)
    raw_dir = os.path.join(cache, "raw")
    out_db = os.path.join(cache, "nosz_clades.hmm.gz")
    versions_path = os.path.join(HERE, "versions.tsv")
    prior = []
    if os.path.exists(versions_path):
        with open(versions_path) as f:
            prior = list(csv.DictReader(f, delimiter="\t"))
    if any(r["release"] == release for r in prior) and os.path.exists(out_db) and not a.force:
        log(f"release {release} already imported (use --force to redo)")
        return
    os.makedirs(raw_dir, exist_ok=True)

    # 1. the paper's three HMMs (Text S1; Europe PMC serves the supplement as a zip)
    supp_txt = os.path.join(raw_dir, SUPP_FILE)
    if not os.path.exists(supp_txt):
        log(f"downloading supplementary files of {PAPER_PMC} from Europe PMC")
        zp = curl(SUPP_URL, os.path.join(raw_dir, "supplementary.zip"))
        with zipfile.ZipFile(zp) as z, open(supp_txt + ".part", "wb") as f:
            f.write(z.read(SUPP_FILE))
        os.replace(supp_txt + ".part", supp_txt)
        os.remove(zp)
    supp = open(supp_txt, "rb").read()
    text = supp.decode(errors="replace").replace("\r", "")
    i = text.find("HMMER3/")
    if i < 0:
        sys.exit(f"{SUPP_FILE}: no HMM section found")
    paper = {hv(m, "NAME"): m for m in split_models(text[i:])}
    if set(paper) != set(MODELS):
        sys.exit(f"{SUPP_FILE}: expected models {sorted(MODELS)}, found {sorted(paper)}")
    conv = {n: convert(m) for n, m in paper.items()}

    # 2. seed sets from Xander, pinned
    seeds_dir = os.path.join(cache, "seeds")
    os.makedirs(seeds_dir, exist_ok=True)
    xfiles = {}
    for name, (_, _, xg) in MODELS.items():
        if not xg:
            continue
        for ext in ("seeds", "aln", "hmm"):
            dest = os.path.join(raw_dir, f"xander_{xg}.{ext}")
            if not os.path.exists(dest):
                log(f"downloading Xander {xg}.{ext} at {xsha[:7]}")
                curl(f"https://raw.githubusercontent.com/{XANDER}/{xsha}/gene_resource/{xg}/originaldata/{xg}.{ext}", dest)
            xfiles[(name, ext)] = dest
    zdest = os.path.join(raw_dir, "zenodo_nosZ.seeds")
    if not os.path.exists(zdest):
        log("downloading the Zenodo copy of FunGene nosZ.seeds")
        curl(ZENODO_SEEDS, zdest)

    hmmconvert_version = run(["hmmconvert", "-h"]).decode().splitlines()[1].lstrip("# ").strip()
    rows, seed_rows, out, checks = [], [], [], {}
    for name, (clade, desc, xg) in MODELS.items():
        c = conv[name]
        new = f"{PREFIX}:{name}"
        lines = [l for l in c.split("\n") if not l.startswith(("ACC ", "DESC "))]
        k = next(k for k, l in enumerate(lines) if l.startswith("NAME "))
        lines[k] = f"NAME  {new}"
        lines[k + 1:k + 1] = [f"ACC   {new}", f"DESC  {desc}"]
        model = "\n".join(lines)
        out.append((name, model))
        row = dict(name=new, original_name=name, clade=clade, description=desc,
                   original_format=paper[name].split("\n", 1)[0].strip(), length=hv(c, "LENG"), nseq=hv(c, "NSEQ"),
                   build_date=hv(c, "DATE"), GA=hv(c, "GA"), TC=hv(c, "TC"), NC=hv(c, "NC"),
                   md5_original=hashlib.md5(paper[name].encode()).hexdigest(), md5_model=hashlib.md5(model.encode()).hexdigest(),
                   seed_source="", n_seeds="", seeds_match_nseq="", seed_hmm_max_param_diff="", seed_set="")
        if xg:
            seeds = fasta(open(xfiles[(name, "seeds")]).read())
            xh = convert(open(xfiles[(name, "hmm")]).read())
            d = max_diff(xh, c)
            if d > SAME_MODEL_TOL:
                sys.exit(f"{name}: Xander {xg}.hmm is not the paper's model (max parameter difference {d})")
            if len(seeds) != int(hv(c, "NSEQ")):
                sys.exit(f"{name}: {len(seeds)} seeds but NSEQ {hv(c, 'NSEQ')}")
            with open(os.path.join(seeds_dir, f"{name}.faa"), "w") as f:
                for h, s in seeds:
                    f.write(f">{h}\n{s}\n")
            with open(xfiles[(name, "aln")]) as src, open(os.path.join(seeds_dir, f"{name}.sto"), "w") as dst:
                dst.write(src.read())
            for h, s in seeds:
                acc, org, sdesc = seed_fields(h)
                seed_rows.append(dict(model=new, accession=acc, organism=org, description=sdesc, length=len(s),
                                      md5_sequence=hashlib.md5(s.upper().encode()).hexdigest(), header=h))
            row.update(seed_source=f"{XANDER}@{xsha[:7]}:gene_resource/{xg}/originaldata/{xg}.seeds", n_seeds=len(seeds),
                       seeds_match_nseq="yes", seed_hmm_max_param_diff=f"{d:g}", seed_set=f"seeds/{name}.faa")
            checks[name] = dict(xander_model=f"{xg}.hmm", max_param_diff=d, n_seeds=len(seeds))
        else:
            row.update(seed_source="none found (FunGene offline; not in Xander, fungene_pipeline, Zenodo or the papers)")
        rows.append(row)
    zseeds = fasta(open(zdest).read())
    xseeds = fasta(open(xfiles[("nosZ", "seeds")]).read())
    checks["zenodo_nosZ_seeds_same_as_xander"] = sorted(zseeds) == sorted(xseeds)
    if not checks["zenodo_nosZ_seeds_same_as_xander"]:
        log("WARNING: Zenodo nosZ.seeds differs from Xander's; Xander's are used")

    text = "".join(t for _, t in out)
    names = re.findall(r"^NAME\s+(\S+)", text, re.M)
    if len(names) != len(MODELS) or set(re.findall(r"^(HMMER3/\S+)", text, re.M)) != {"HMMER3/f"}:
        sys.exit("verification failed: model count or format")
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
        for n, t in out:
            with open(os.path.join(cache, "hmm", n + ".hmm"), "w") as f:
                f.write(t)

    rel_dir = os.path.join(HERE, "releases", release)
    os.makedirs(rel_dir, exist_ok=True)
    for fn, rs in (("manifest.tsv", rows), ("seeds.tsv", seed_rows)):
        with open(os.path.join(rel_dir, fn), "w", newline="") as f:
            w = csv.DictWriter(f, list(rs[0]), delimiter="\t", lineterminator="\n")
            w.writeheader()
            w.writerows(rs)
    out_sha = sha256(open(out_db, "rb").read())
    info = dict(release=release, imported_at=datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds"),
                sources=dict(
                    models=dict(paper=f"Schacksen P, Nielsen JL (2024) Appl Environ Microbiol, doi:{PAPER_DOI}", pmc=PAPER_PMC,
                                url=SUPP_URL, file=SUPP_FILE, sha256=sha256(supp), origin="FunGene (RDP, Michigan State University)"),
                    seeds=dict(repo=XANDER, commit=xsha, commit_date=xdate,
                               files=[f"gene_resource/{xg}/originaldata/{xg}.{e}" for _, (_, _, xg) in MODELS.items() if xg
                                      for e in ("seeds", "aln", "hmm")]),
                    seeds_crosscheck=dict(url=ZENODO_SEEDS, doi="10.5281/zenodo.18662693",
                                          sha256=sha256(open(zdest, "rb").read()))),
                clades=dict(I="typical NosZ (mostly Tat; nosR)", II="atypical NosZ (Sec; nosB)"),
                cutoffs="none in the models and none given by the paper; not added",
                checks=checks, hmmconvert=hmmconvert_version, n_models=len(rows),
                naming=f"{PREFIX}:<original NAME>", output=dict(path=os.path.relpath(out_db, HERE), sha256=out_sha))
    with open(os.path.join(rel_dir, "release.json"), "w") as f:
        json.dump(info, f, indent=2)
        f.write("\n")
    kept = [r for r in prior if r["release"] != release]
    with open(versions_path, "w", newline="") as f:
        w = csv.DictWriter(f, VERSIONS_COLS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(kept)
        w.writerow(dict(release=release, imported_at=info["imported_at"], supplement_sha256=sha256(supp), xander_commit=xsha,
                        xander_commit_date=xdate, n_models=len(rows), n_seed_sets=sum(1 for r in rows if r["n_seeds"]),
                        n_seeds=len(seed_rows), hmmconvert_version=hmmconvert_version, output_sha256=out_sha))
    log(f"release {release}: {len(rows)} models; seed sets for "
        f"{', '.join(r['original_name'] for r in rows if r['n_seeds'])}; wrote {out_db}")


if __name__ == "__main__":
    main()
