#!/usr/bin/env python3
"""Import the METABOLIC HMM database (https://github.com/AnantharamanLab/METABOLIC).

METABOLIC ships a mix of models. This workflow sorts them by origin:

  KEGG KO models   Models named by a bare KO (Knnnnn; older KOfam profiles) and the .check
                   models METABOLIC built from KO sequences. Not imported: sources/kofam
                   provides the KOs. Every KO found is listed in kos.tsv.
  .check models    Second-pass models METABOLIC uses to split a hit (amoA.check vs
                   pmoA.check, dsrE.check vs tusD.check). Not imported.
  TIGRFAM models   NAME/ACC is TIGRnnnnn (some are stored under gene names, e.g. aprA.hmm).
  Pfam models      File or ACC is PFnnnnn (some are METABOLIC rebuilds from Pfam "full"
                   alignments, e.g. PF01654_full).
                   TIGRFAM and Pfam models are NOT taken from METABOLIC: their accessions are
                   imported from the original sources by ../tigrfam/import_tigrfam.py and
                   ../pfam/import_pfam.py (named TIGR:<acc> / PFAM:<acc>, converted to the
                   current HMMER format). Version, model and GA/TC/NC differences between the
                   METABOLIC copy and the original are written to originals_comparison.tsv.
  METABOLIC models everything else (METABOLIC's own builds): converted with hmmconvert and
                   named metabolic:<file stem>. METABOLIC keeps their thresholds in
                   hmm_table_template.txt and often in the file's NC line, rarely in TC.
                   The TC line is set to that threshold: the table value(s) and the file NC,
                   taking the lowest when they disagree (e.g. sdo is listed with 300 and 120).
                   The original GA/TC/NC, the table values, the new TC and where it came
                   from are in cutoffs.tsv; GA and NC lines are left unchanged.

Motif checks: METABOLIC-G.pl validates some hits after they pass the threshold, keyed by the
hmm file stem. motif.txt gives a sequence regex (X = any amino acid) the hit must contain
(dsrC, dsrA, dsrB, soxB, soxC, rubisco forms I/III, ...); motif.pair.txt pairs genes whose hits
are rescored with <gene>.check.hmm vs <partner>.check.hmm and kept only if the gene's check
score is >= the partner's and nonzero (dsrE/tusD, amoA/pmoA, ...). TC alone does not reproduce
these; both files are written to motifs.tsv with the model each check applies to here.

Versions: the HMM archive is pinned to the METABOLIC commit that last changed it (or --commit);
METABOLIC_template_and_database.tgz (hmm_table_template.txt) is read at the same commit.

Output
  <data-dir>/<release>/metabolic.hmm.gz              METABOLIC's own models (git-ignored)
  <data-dir>/<release>/metabolic_tigr_pfam_as_shipped.hmm.gz   METABOLIC's TIGR/Pfam copies, converted,
                                                    for the comparison (git-ignored)
  releases/<release>/manifest.tsv                   every .hmm in the archive and what was done with it
  releases/<release>/kos.tsv                        KOs in the package and their KOfam replacement
  releases/<release>/{tigr,pfam}_accessions.txt     accessions imported from the original sources
  releases/<release>/originals_comparison.tsv       METABOLIC copy vs original, per TIGR/Pfam model
  releases/<release>/cutoffs.tsv                    cutoffs of METABOLIC's own models
  releases/<release>/motifs.tsv                     motif.txt / motif.pair.txt checks and their models
  releases/<release>/release.json, versions.tsv     provenance

Requires Python 3 (standard library), curl and HMMER (hmmconvert, hmmpress).
"""
import argparse, collections, csv, datetime, glob, gzip, hashlib, io, json, os, re, subprocess, sys, tarfile, tempfile

REPO = "AnantharamanLab/METABOLIC"
HMM_TGZ = "METABOLIC_hmm_db.tgz"
TEMPLATE_TGZ = "METABOLIC_template_and_database.tgz"
HMM_TABLE = "METABOLIC_template_and_database/hmm_table_template.txt"
MOTIF = "METABOLIC_template_and_database/motif.txt"
MOTIF_PAIR = "METABOLIC_template_and_database/motif.pair.txt"
ANY_AA = "[ARNDCQEGHILKMFPSTWYV]"   # what METABOLIC-G.pl substitutes for X
HERE = os.path.dirname(os.path.abspath(__file__))
SOURCES = os.path.dirname(HERE)
VERSIONS_COLS = ["release", "imported_at", "commit", "commit_date", "url", "size", "sha256", "template_sha256",
                 "n_in_archive", "n_metabolic", "n_tigr", "n_pfam", "n_ko_copies", "n_check",
                 "hmmconvert_version", "output_sha256"]



def gz_text(path, compresslevel=9):
    """Text gzip writer with a fixed header (mtime 0), so the same content gives the same bytes and sha256."""
    return io.TextIOWrapper(gzip.GzipFile(path, "wb", compresslevel=compresslevel, mtime=0), encoding="utf-8")

def log(msg):
    print(f"[import_metabolic] {msg}", file=sys.stderr, flush=True)


def run(cmd, **kw):
    p = subprocess.run(cmd, capture_output=True, **kw)
    if p.returncode != 0:
        sys.exit(f"command failed: {' '.join(cmd)}\n{p.stderr.decode(errors='replace').strip()}")
    return p.stdout


def github_json(url):
    return json.loads(run(["curl", "-sS", "--fail", "-L", "--retry", "5",
                           "-H", "Accept: application/vnd.github+json", url]))


def resolve_commit(commit):
    if commit:
        c = github_json(f"https://api.github.com/repos/{REPO}/commits/{commit}")
    else:
        c = github_json(f"https://api.github.com/repos/{REPO}/commits?path={HMM_TGZ}&per_page=1")[0]
    return c["sha"], c["commit"]["committer"]["date"]


def download(url, dest):
    if not os.path.exists(dest):
        log(f"downloading {url}")
        run(["curl", "-sS", "--fail", "-L", "--retry", "5", "-o", dest + ".part", url])
        os.replace(dest + ".part", dest)


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def hv(text, key):
    m = re.search(rf"^{key}\s+(.*)$", text, re.M)
    return m.group(1).strip().rstrip(";").strip() if m else ""


def body(text):
    return text[text.find("\nHMM ") + 1:]


def split_models(text):
    return [b.lstrip("\n") + "\n//\n" for b in text.split("\n//")[:-1] if b.strip()]


def origin(stem, name, acc):
    """Classify a model: (kind, id). kind in check, ko, tigr, pfam, metabolic."""
    if stem.endswith(".check"):
        return "check", None
    if re.fullmatch(r"K\d{5}", name):
        return "ko", name
    for v in (name, acc):
        m = re.fullmatch(r"(TIGR\d{5})(\.\d+)?", v or "")
        if m:
            return "tigr", m.group(1)
    for v in (stem, name, acc):
        m = re.fullmatch(r"(PF\d{5})(\.\d+|_full)?", v or "")
        if m:
            return "pfam", m.group(1)
    return "metabolic", stem


def read_hmm_table(path):
    """{hmm file stem: [(threshold, score_type, entry, gene)]} from hmm_table_template.txt."""
    out = collections.defaultdict(list)
    with open(path, encoding="latin-1") as f:
        for line in f:
            r = line.rstrip("\n").split("\t")
            if line.startswith("#") or len(r) < 11:
                continue
            files = [x.strip() for x in r[5].split(",") if x.strip()]
            ts = [x.strip() for x in r[10].split(",") if x.strip()]
            if len(ts) == 1 and len(files) > 1:
                ts = ts * len(files)
            for fn, t in zip(files, ts):
                thr, _, typ = t.partition("|")
                out[re.sub(r"\.hmm$", "", fn)].append((thr.strip(), typ.strip(), r[0], r[3]))
    return out


def same_num(a, b):
    try:
        return float(a.split()[0]) == float(b.split()[0])
    except (ValueError, IndexError, AttributeError):
        return False


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--commit", help="METABOLIC commit (default: last commit that changed the HMM archive)")
    ap.add_argument("--data-dir", default=os.path.join(HERE, "data"), help="downloads and HMM output (git-ignored)")
    ap.add_argument("--per-model", action="store_true", help="also write one .hmm file per METABOLIC model")
    ap.add_argument("--force", action="store_true", help="re-import a commit already in versions.tsv")
    ap.add_argument("--check", action="store_true", help="only resolve and print the release")
    a = ap.parse_args()

    sha, cdate = resolve_commit(a.commit)
    release = f"{cdate[:10]}-{sha[:7]}"
    url = f"https://raw.githubusercontent.com/{REPO}/{sha}/{HMM_TGZ}"
    turl = f"https://raw.githubusercontent.com/{REPO}/{sha}/{TEMPLATE_TGZ}"
    if a.check:
        print(json.dumps(dict(release=release, commit=sha, commit_date=cdate, url=url, template_url=turl), indent=2))
        return
    versions_path = os.path.join(HERE, "versions.tsv")
    if os.path.exists(versions_path) and not a.force:
        with open(versions_path) as f:
            if any(r["commit"] == sha for r in csv.DictReader(f, delimiter="\t")):
                log(f"commit {sha[:7]} already imported as {release} (use --force to redo)")
                return

    cache = os.path.join(a.data_dir, release)
    rel_dir = os.path.join(HERE, "releases", release)
    os.makedirs(cache, exist_ok=True)
    os.makedirs(rel_dir, exist_ok=True)
    tgz, ttgz = os.path.join(cache, HMM_TGZ), os.path.join(cache, TEMPLATE_TGZ)
    download(url, tgz)
    download(turl, ttgz)
    with tarfile.open(ttgz, "r:gz") as t, tempfile.TemporaryDirectory() as tmp:
        p = os.path.join(tmp, "hmm_table_template.txt")
        with open(p, "wb") as f:
            f.write(t.extractfile(HMM_TABLE).read())
        table = read_hmm_table(p)
        def kv(member):
            return [tuple(x.strip() for x in l.split(":", 1)) for l in t.extractfile(member).read().decode().splitlines()
                    if l.strip() and ":" in l]
        motifs, motif_pairs = kv(MOTIF), kv(MOTIF_PAIR)
    hmmconvert_version = run(["hmmconvert", "-h"]).decode().splitlines()[1].lstrip("# ").strip()

    # 1. convert every model and classify it
    models = []
    with tarfile.open(tgz, "r:gz") as tar, tempfile.TemporaryDirectory() as tmp:
        for m in sorted((m for m in tar.getmembers() if m.isfile() and m.name.endswith(".hmm")), key=lambda m: m.name):
            raw = tar.extractfile(m).read()
            src = os.path.join(tmp, "in.hmm")
            with open(src, "wb") as f:
                f.write(raw)
            conv = run(["hmmconvert", src]).decode()
            if len(split_models(conv)) != 1:
                sys.exit(f"{m.name}: expected exactly one model")
            stem = os.path.basename(m.name)[:-4]
            kind, ident = origin(stem, hv(conv, "NAME"), hv(conv, "ACC"))
            models.append(dict(stem=stem, file=m.name, raw=raw, conv=conv, kind=kind, id=ident))

    # 2. KOs in the package
    ko_rows = []
    for x in models:
        kos = re.findall(r"K\d{5}", hv(x["conv"], "NAME")) if x["kind"] in ("ko", "check") else []
        for k in kos:
            ko_rows.append(dict(ko=k, metabolic_file=x["file"], kind="KO model (older KOfam profile)" if x["kind"] == "ko"
                                else ".check model built from KO sequences", original_name=hv(x["conv"], "NAME"),
                                kofam_model=f"kofam:{k}"))
    ko_rows.sort(key=lambda r: (r["ko"], r["metabolic_file"]))
    with open(os.path.join(rel_dir, "kos.tsv"), "w", newline="") as f:
        w = csv.DictWriter(f, list(ko_rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(ko_rows)

    # 3. TIGRFAM / Pfam from the original sources
    accs = {k: sorted({x["id"] for x in models if x["kind"] == k}) for k in ("tigr", "pfam")}
    imp = {"tigr": os.path.join(SOURCES, "tigrfam", "import_tigrfam.py"),
           "pfam": os.path.join(SOURCES, "pfam", "import_pfam.py")}
    for k in ("tigr", "pfam"):
        p = os.path.join(rel_dir, f"{k}_accessions.txt")
        with open(p, "w") as f:
            f.write("\n".join(accs[k]) + "\n")
        log(f"importing {len(accs[k])} {k.upper()} accessions from the original source")
        subprocess.run([sys.executable, "-I", imp[k], "--accessions", p, "--per-model"], check=True)
    originals = {}
    for k, pat in (("tigr", "tigrfam/data/*/tigrfam.hmm.gz"), ("pfam", "pfam/data/*/pfam.hmm.gz")):
        db = sorted(glob.glob(os.path.join(SOURCES, pat)))[-1]
        src = ("TIGRFAMs " if k == "tigr" else "Pfam ") + os.path.basename(os.path.dirname(db))
        with gzip.open(db, "rt") as f:
            for t in split_models(f.read()):
                originals[hv(t, "NAME")] = (src, t)

    cmp_rows = []
    shipped = []
    for x in models:
        if x["kind"] not in ("tigr", "pfam"):
            continue
        name = ("TIGR:" if x["kind"] == "tigr" else "PFAM:") + x["id"]
        mc = x["conv"]
        shipped.append(mc)
        src, oc = originals[name]
        tbl = table.get(x["stem"], [])
        diffs = {k: (hv(mc, k), hv(oc, k)) for k in ("GA", "TC", "NC")}
        same_body = body(mc) == body(oc)
        if same_body and all(m == o for m, o in diffs.values()):
            result = "identical"
        elif same_body:
            result = "same model, cutoffs edited by METABOLIC"
        elif x["stem"] != hv(mc, "NAME") and hv(mc, "NAME").endswith("_full"):
            result = "METABOLIC rebuild from Pfam full alignment"
        else:
            result = "different version"
        cmp_rows.append(dict(
            name=name, metabolic_file=x["file"], original_source=src, result=result,
            metabolic_name=hv(mc, "NAME"), metabolic_acc=hv(mc, "ACC"), original_acc=hv(oc, "ACC"),
            metabolic_leng_nseq=f"{hv(mc, 'LENG')}/{hv(mc, 'NSEQ')}", original_leng_nseq=f"{hv(oc, 'LENG')}/{hv(oc, 'NSEQ')}",
            metabolic_GA=diffs["GA"][0], original_GA=diffs["GA"][1], metabolic_TC=diffs["TC"][0],
            original_TC=diffs["TC"][1], metabolic_NC=diffs["NC"][0], original_NC=diffs["NC"][1],
            metabolic_table_threshold=";".join(f"{t}|{s}" for t, s, _, _ in tbl),
            table_threshold_is=("" if not tbl else ";".join(sorted({
                "metabolic TC" if same_num(t, diffs["TC"][0]) else "metabolic NC" if same_num(t, diffs["NC"][0])
                else "original TC" if same_num(t, diffs["TC"][1]) else "original NC" if same_num(t, diffs["NC"][1])
                else "own value" for t, _, _, _ in tbl}))),
            metabolic_date=hv(mc, "DATE"), original_date=hv(oc, "DATE")))
    cmp_rows.sort(key=lambda r: r["name"])
    with open(os.path.join(rel_dir, "originals_comparison.tsv"), "w", newline="") as f:
        w = csv.DictWriter(f, list(cmp_rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(cmp_rows)
    with gz_text(os.path.join(cache, "metabolic_tigr_pfam_as_shipped.hmm.gz")) as f:
        f.writelines(shipped)

    # 4. METABOLIC's own models
    own, cut_rows, man_rows = [], [], []
    for x in models:
        c = x["conv"]
        row = dict(metabolic_file=x["file"], origin=x["kind"], name="", original_name=hv(x["raw"].decode(errors="replace"), "NAME"),
                   original_format=x["raw"].decode(errors="replace").split("\n", 1)[0].strip(),
                   description=hv(c, "DESC"), length=hv(c, "LENG"), nseq=hv(c, "NSEQ"),
                   GA=hv(c, "GA"), TC=hv(c, "TC"), NC=hv(c, "NC"),
                   md5_original=hashlib.md5(x["raw"]).hexdigest(), md5_model_body=hashlib.md5(body(c).encode()).hexdigest(),
                   action={"ko": "not imported: KO, see kos.tsv", "check": "not imported: .check model",
                           "tigr": f"imported from original source as TIGR:{x['id']}",
                           "pfam": f"imported from original source as PFAM:{x['id']}",
                           "metabolic": f"imported as metabolic:{x['stem']}"}[x["kind"]])
        if x["kind"] == "metabolic":
            name = f"metabolic:{x['stem']}"
            lines = [l for l in c.split("\n") if not l.startswith("ACC ")]
            i = next(i for i, l in enumerate(lines) if l.startswith("NAME "))
            lines[i] = f"NAME  {name}"
            lines.insert(i + 1, f"ACC   {name}")
            tbl = table.get(x["stem"], [])
            vals = sorted({t for t, _, _, _ in tbl})
            tc = hv(c, "TC")
            # TC <- METABOLIC's threshold: the table value(s) and the file's NC; when they disagree, the lowest
            cands = [(float(v), "table") for v in vals]
            nc = hv(c, "NC")
            if nc:
                cands.append((float(nc.split()[0]), "file NC"))
            new_tc, tc_source = "", ""
            if cands:
                lo = min(v for v, _ in cands)
                srcs = sorted({s for v, s in cands if v == lo})
                new_tc = f"{lo:.2f} {lo:.2f}"
                distinct = sorted({v for v, _ in cands})
                tc_source = " + ".join(srcs) + (f" (lowest of {', '.join(f'{v:g}' for v in distinct)})" if len(distinct) > 1 else "")
                lines = [l for l in lines if not l.startswith("TC ")]
                j = next((j for j, l in enumerate(lines) if l.startswith("GA ")), None)
                j = j + 1 if j is not None else next(j for j, l in enumerate(lines) if l.startswith(("NC ", "STATS ", "HMM ")))
                lines.insert(j, f"TC    {new_tc}")
            new = "\n".join(lines)
            own.append((x["stem"], new))
            row["name"] = name
            row["TC_imported"] = new_tc
            if not tbl:
                status = "not in table" + (", file has TC" if tc else ", threshold in file NC" if nc else ", no threshold")
            elif len(vals) > 1:
                status = "table has conflicting thresholds"
            elif not tc:
                status = "table threshold only (no TC in file)"
            elif same_num(vals[0], tc):
                status = "table threshold = file TC"
            elif same_num(vals[0], hv(c, "NC")):
                status = "table threshold = file NC"
            else:
                status = "table threshold differs from file TC"
            cut_rows.append(dict(name=name, metabolic_file=x["file"], description=hv(c, "DESC"),
                                 GA=hv(c, "GA"), TC=tc, NC=hv(c, "NC"),
                                 table_threshold=";".join(f"{t}|{s}" for t, s, _, _ in tbl),
                                 table_entries=";".join(f"{e}:{g}" for _, _, e, g in tbl), status=status,
                                 TC_imported=new_tc, TC_source=tc_source,
                                 TC_changed=("" if same_num(new_tc, tc) or not new_tc else
                                             "added" if not tc else f"changed from {tc}")))
        else:
            row["TC_imported"] = ""
        man_rows.append(row)
    man_rows.sort(key=lambda r: (r["origin"], r["metabolic_file"]))
    with open(os.path.join(rel_dir, "manifest.tsv"), "w", newline="") as f:
        w = csv.DictWriter(f, list(man_rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(man_rows)
    cut_rows.sort(key=lambda r: (r["status"], r["name"]))
    with open(os.path.join(rel_dir, "cutoffs.tsv"), "w", newline="") as f:
        w = csv.DictWriter(f, list(cut_rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(cut_rows)

    # 5. motif checks (motif.txt, motif.pair.txt), with the model each applies to in this collection
    by_stem = {x["stem"]: x for x in models}
    def target(stem):
        x = by_stem.get(stem)
        if x is None:
            return "", "", "no model in package"
        return x["file"], x["kind"], {"metabolic": f"metabolic:{stem}", "tigr": f"TIGR:{x['id']}", "pfam": f"PFAM:{x['id']}",
                                      "ko": f"kofam:{x['id']}", "check": "not imported (.check model)"}[x["kind"]]
    motif_rows = []
    for gene, m in motifs:
        f, k, imp = target(gene)
        motif_rows.append(dict(gene=gene, check="motif", motif=m, regex=m.replace("X", ANY_AA), partner="",
                               check_model="", partner_check_model="", metabolic_file=f, origin=k, applies_to=imp,
                               rule="hit sequence must match regex"))
    for gene, partner in motif_pairs:
        f, k, imp = target(gene)
        cm, pm = by_stem.get(gene + ".check"), by_stem.get(partner + ".check")
        motif_rows.append(dict(gene=gene, check="pair", motif="", regex="", partner=partner,
                               check_model=cm["file"] if cm else "missing", partner_check_model=pm["file"] if pm else "missing",
                               metabolic_file=f, origin=k, applies_to=imp,
                               rule=f"score(hit vs {gene}.check) >= score(hit vs {partner}.check) and > 0"))
    with open(os.path.join(rel_dir, "motifs.tsv"), "w", newline="") as f:
        w = csv.DictWriter(f, list(motif_rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(motif_rows)

    out_db = os.path.join(cache, "metabolic.hmm.gz")
    text = "".join(t for _, t in own)
    with gz_text(out_db + ".part") as f:
        f.write(text)
    os.replace(out_db + ".part", out_db)
    if a.per_model:
        os.makedirs(os.path.join(cache, "hmm"), exist_ok=True)
        for stem, t in own:
            with open(os.path.join(cache, "hmm", stem + ".hmm"), "w") as f:
                f.write(t)
    names = re.findall(r"^NAME\s+(\S+)", text, re.M)
    if len(names) != len(own) or len(set(names)) != len(names) or set(re.findall(r"^(HMMER3/\S+)", text, re.M)) != {"HMMER3/f"}:
        sys.exit("verification failed: model count, duplicate names or format")
    with tempfile.TemporaryDirectory() as tmp:
        p = os.path.join(tmp, "m.hmm")
        with open(p, "w") as f:
            f.write(text)
        run(["hmmpress", p])

    n = collections.Counter(x["kind"] for x in models)
    out_sha = sha256(out_db)
    info = dict(release=release, imported_at=datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds"),
                source=dict(repo=REPO, commit=sha, commit_date=cdate, hmm_db=dict(url=url, size=os.path.getsize(tgz), sha256=sha256(tgz)),
                            template=dict(url=turl, file=HMM_TABLE, sha256=sha256(ttgz))),
                hmmconvert=hmmconvert_version, n_in_archive=len(models),
                n_by_origin=dict(metabolic=n["metabolic"], tigr=n["tigr"], pfam=n["pfam"], ko=n["ko"], check=n["check"]),
                kos_in_package=sorted({r["ko"] for r in ko_rows}),
                originals_comparison=dict(collections.Counter(r["result"] for r in cmp_rows)),
                cutoffs_summary=dict(collections.Counter(r["status"] for r in cut_rows)),
                motif_checks=dict(source=[MOTIF, MOTIF_PAIR], n_motif=len(motifs), n_pair=len(motif_pairs),
                                  note=".check models are not imported; pair checks need them from the METABOLIC archive"),
                naming="metabolic:<file stem>; TIGRFAM/Pfam come from sources/tigrfam and sources/pfam",
                output=dict(path=os.path.relpath(out_db, HERE), sha256=out_sha))
    with open(os.path.join(rel_dir, "release.json"), "w") as f:
        json.dump(info, f, indent=2)
        f.write("\n")
    kept = []
    if os.path.exists(versions_path):   # --force replaces the row of the same release
        with open(versions_path) as f:
            kept = [r for r in csv.reader(f, delimiter="\t")][1:]
        kept = [r for r in kept if r and r[0] != release]
    with open(versions_path, "w", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(VERSIONS_COLS)
        w.writerows(kept)
        w.writerow([release, info["imported_at"], sha, cdate, url, os.path.getsize(tgz), info["source"]["hmm_db"]["sha256"],
                    info["source"]["template"]["sha256"], len(models), n["metabolic"], n["tigr"], n["pfam"], n["ko"],
                    n["check"], hmmconvert_version, out_sha])
    log(f"release {release}: {len(models)} models in archive -> {n['metabolic']} METABOLIC models imported; "
        f"{n['tigr']} TIGRFAM and {n['pfam']} Pfam taken from original sources; {n['ko']} KO and {n['check']} .check not imported")
    log(f"KOs in package: {', '.join(info['kos_in_package'])}")
    log(f"originals: {info['originals_comparison']}")
    log(f"METABOLIC model cutoffs: {info['cutoffs_summary']}")
    log(f"motif checks: {len(motifs)} regex, {len(motif_pairs)} pair (motifs.tsv)")


if __name__ == "__main__":
    main()
