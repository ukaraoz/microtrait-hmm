#!/usr/bin/env python3
"""Import a KOfam release and annotate each profile from ko_list: ACC, DESC and TC (trusted cutoff).

Source: https://www.genome.jp/ftp/db/kofam/
  current release : <base>/profiles.tar.gz, <base>/ko_list.gz
  archived release: <base>/archives/YYYY-MM-DD/{profiles.tar.gz,ko_list.gz}

What it does
  1. Resolves the release (current or an archive date) and records each source
     file's URL, Last-Modified, ETag, size and sha256.
  2. Downloads both files into a local cache (resumable; large data is kept out
     of git), or reads them from --from-local.
  3. Streams profiles.tar.gz and annotates every profile:
       ACC   kofam:<K>
       DESC  <definition>//dbxref_kegg<K>//dbxref_ec<EC;EC|NA>//dbxref_TCNA
             (the microtrait release format; EC numbers parsed from the definition)
       TC    <t> <t>;   only for KOs whose ko_list threshold is a number;
                        KOs with threshold "-" get no TC and are flagged in the manifest.
  4. Writes, per release:
       <data-dir>/<release>/kofam.hmm.gz          all profiles (TC added)
       <data-dir>/<release>/hmm/Kxxxxx.hmm        only with --per-model
     and, in git-tracked metadata:
       releases/<release>/ko_list.tsv.gz          the ko_list used
       releases/<release>/manifest.tsv            one row per KO
       releases/<release>/release.json            provenance
       versions.tsv                               one row per imported release

TC semantics
  ko_list gives one threshold per KO and a score_type: "full" (compare the
  full-sequence score, as KofamScan does) or "domain" (compare the best domain
  score). HMMER's TC needs a sequence and a domain cutoff; this script writes
  the same value for both ("TC t t;"), matching the microtrait models. With
  hmmsearch --cut_tc that is exact for "domain" KOs; for "full" KOs a sequence
  is included at full score >= t, but its individual domains are only included
  at domain score >= t. score_type is kept in the manifest so downstream code
  can apply KofamScan's rule exactly.

Requires only the Python standard library and curl.
"""
import argparse, csv, datetime, gzip, hashlib, io, json, os, re, subprocess, sys, tarfile

BASE = "https://www.genome.jp/ftp/db/kofam"
HERE = os.path.dirname(os.path.abspath(__file__))
FILES = ("ko_list.gz", "profiles.tar.gz")
VERSIONS_COLS = ["release", "release_kind", "imported_at", "profiles_url", "profiles_last_modified",
                 "profiles_etag", "profiles_size", "profiles_sha256", "ko_list_url", "ko_list_last_modified",
                 "ko_list_etag", "ko_list_sha256", "n_ko_list", "n_profiles", "n_with_tc", "n_without_tc",
                 "hmmer_formats", "output_sha256"]



def gz_text(path, compresslevel=9):
    """Text gzip writer with a fixed header (mtime 0), so the same content gives the same bytes and sha256."""
    return io.TextIOWrapper(gzip.GzipFile(path, "wb", compresslevel=compresslevel, mtime=0), encoding="utf-8")

def log(msg):
    print(f"[import_kofam] {msg}", file=sys.stderr, flush=True)


def head(url):
    """HTTP HEAD via curl; returns dict of lower-cased headers."""
    p = subprocess.run(["curl", "-sSIL", "--fail", "--retry", "5", url], capture_output=True, text=True)
    if p.returncode != 0:
        sys.exit(f"cannot reach {url} ({p.stderr.strip()}); for an archive, check the date exists under {BASE}/archives/")
    out = p.stdout
    block = out.strip().split("\r\n\r\n")[-1]  # last response after redirects
    h = {}
    for line in block.splitlines()[1:]:
        if ":" in line:
            k, v = line.split(":", 1)
            h[k.strip().lower()] = v.strip()
    return h


def http_date_to_iso(s):
    return datetime.datetime.strptime(s, "%a, %d %b %Y %H:%M:%S GMT").replace(
        tzinfo=datetime.timezone.utc).isoformat()


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def download(url, dest, expected_size):
    """Resumable download; verifies the final size against Content-Length."""
    if os.path.exists(dest) and expected_size and os.path.getsize(dest) == expected_size:
        log(f"cached: {dest}")
        return
    part = dest + ".part"
    log(f"downloading {url} -> {dest}")
    subprocess.run(["curl", "-sS", "--fail", "-L", "--retry", "10", "--retry-delay", "10",
                    "-C", "-", "-o", part, url], check=True)
    if expected_size and os.path.getsize(part) != expected_size:
        sys.exit(f"size mismatch for {url}: got {os.path.getsize(part)}, expected {expected_size}")
    os.replace(part, dest)


def read_ko_list(path):
    with gzip.open(path, "rt", newline="") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    need = {"knum", "threshold", "score_type", "profile_type", "F-measure", "definition"}
    missing = need - set(rows[0])
    if missing:
        sys.exit(f"ko_list is missing columns: {sorted(missing)}")
    return {r["knum"]: r for r in rows}


def ec_numbers(definition):
    """All EC numbers in a KEGG definition, e.g. '[EC:1.1.1.4 1.1.1.-]' -> '1.1.1.4;1.1.1.-'; 'NA' if none."""
    ecs = []
    for block in re.findall(r"\[EC:([^\]]*)\]", definition):
        ecs += [e for e in block.split() if e not in ecs]
    return ";".join(ecs) if ecs else "NA"


def make_desc(knum, definition):
    """DESC in the microtrait release format: '<definition>//dbxref_kegg<K>//dbxref_ec<EC>//dbxref_TC<TC>'."""
    return f"{definition}//dbxref_kegg{knum}//dbxref_ec{ec_numbers(definition)}//dbxref_TCNA"


def annotate(text, acc, desc, threshold):
    """Set ACC and DESC after NAME, and TC ('t t;') before the first STATS line, following HMMER3
    header order. Existing ACC/DESC/TC lines are replaced. desc/threshold may be None to skip."""
    lines = [l for l in text.split("\n") if not l.startswith(("ACC ", "DESC ", "TC "))]
    i = next(i for i, l in enumerate(lines) if l.startswith("NAME "))
    add = [f"ACC   {acc}"] + ([f"DESC  {desc}"] if desc else [])
    lines[i + 1:i + 1] = add
    if threshold is not None:
        j = next((j for j, l in enumerate(lines) if l.startswith(("STATS ", "HMM "))), None)
        if j is None:
            raise ValueError("no STATS/HMM line found")
        lines.insert(j, f"TC    {threshold} {threshold};")
    return "\n".join(lines)


def header_value(text, key):
    m = re.search(rf"^{key}\s+(.*)$", text, re.M)
    return m.group(1).strip() if m else ""


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--release", default="current",
                    help="'current' (default) or an archive date YYYY-MM-DD from <base>/archives/")
    ap.add_argument("--data-dir", default=os.path.join(HERE, "data"),
                    help="where downloads and HMM output go (not tracked by git); default: %(default)s")
    ap.add_argument("--from-local", metavar="DIR",
                    help="use ko_list.gz and profiles.tar.gz already in DIR instead of downloading "
                         "(provenance then records local paths and no HTTP headers)")
    ap.add_argument("--release-name", help="release name to record with --from-local (default: today's date)")
    ap.add_argument("--per-model", action="store_true", help="also write one .hmm file per KO")
    ap.add_argument("--force", action="store_true", help="re-import even if this release is already in versions.tsv")
    ap.add_argument("--check", action="store_true",
                    help="only resolve the release and print its source dates/ETags/sizes; download nothing")
    a = ap.parse_args()

    if a.release != "current" and not re.fullmatch(r"\d{4}-\d{2}-\d{2}", a.release):
        sys.exit("--release must be 'current' or YYYY-MM-DD")

    # 1. resolve release and provenance
    prov = {}
    if a.from_local:
        kind = "local"
        for fn in FILES:
            p = os.path.join(a.from_local, fn)
            if not os.path.exists(p):
                sys.exit(f"missing {p}")
            prov[fn] = dict(url=os.path.abspath(p), last_modified="", etag="", size=os.path.getsize(p))
        release = a.release_name or datetime.date.today().isoformat()
    else:
        kind = "current" if a.release == "current" else "archive"
        base = BASE if kind == "current" else f"{BASE}/archives/{a.release}"
        for fn in FILES:
            url = f"{base}/{fn}"
            h = head(url)
            prov[fn] = dict(url=url, last_modified=http_date_to_iso(h["last-modified"]) if "last-modified" in h else "",
                            etag=h.get("etag", "").strip('"'), size=int(h.get("content-length", 0)))
        # An archive is named by its KEGG release date. The current release has no
        # name yet, so it is named by the profiles' Last-Modified date.
        release = a.release if kind == "archive" else "current-" + prov["profiles.tar.gz"]["last_modified"][:10]

    versions_path = os.path.join(HERE, "versions.tsv")
    if a.check:
        print(json.dumps(dict(release=release, release_kind=kind, source=prov), indent=2))
        return
    if os.path.exists(versions_path) and not a.force:
        with open(versions_path) as f:
            for r in csv.DictReader(f, delimiter="\t"):
                same_etag = kind != "local" and r["profiles_etag"] and r["profiles_etag"] == prov["profiles.tar.gz"]["etag"]
                if r["release"] == release or same_etag:
                    log(f"release {release} already imported as '{r['release']}' (use --force to redo)")
                    return

    cache = os.path.join(a.data_dir, release)
    os.makedirs(cache, exist_ok=True)
    paths = {}
    for fn in FILES:
        if a.from_local:
            paths[fn] = prov[fn]["url"]
        else:
            paths[fn] = os.path.join(cache, fn)
            download(prov[fn]["url"], paths[fn], prov[fn]["size"])
        prov[fn]["sha256"] = sha256(paths[fn])

    # 2. thresholds
    ko = read_ko_list(paths["ko_list.gz"])
    log(f"ko_list: {len(ko)} KOs, {sum(1 for r in ko.values() if r['threshold'] != '-')} with a threshold")

    # 3. stream profiles, add TC
    out_db = os.path.join(cache, "kofam.hmm.gz")
    per_dir = os.path.join(cache, "hmm")
    if a.per_model:
        os.makedirs(per_dir, exist_ok=True)
    seen, rows, formats = set(), [], set()
    tmp_db = out_db + ".part"
    with tarfile.open(paths["profiles.tar.gz"], "r|gz") as tar, gz_text(tmp_db, compresslevel=6) as db:
        for m in tar:
            if not (m.isfile() and m.name.endswith(".hmm")):
                continue
            raw = tar.extractfile(m).read()
            text = raw.decode()
            name = header_value(text, "NAME")
            knum = os.path.basename(m.name)[:-4]
            if name != knum:
                sys.exit(f"{m.name}: NAME {name!r} does not match file name")
            if text.count("\n//") != 1:
                sys.exit(f"{m.name}: expected exactly one model")
            if knum in seen:
                sys.exit(f"duplicate profile {knum}")
            seen.add(knum)
            fmt = text.split("\n", 1)[0]
            formats.add(fmt)
            k = ko.get(knum)
            thr = k["threshold"] if k else ""
            has_tc = thr not in ("", "-")
            desc = make_desc(knum, k["definition"]) if k else None
            new = annotate(text, f"kofam:{knum}", desc, thr if has_tc else None)
            db.write(new)
            if a.per_model:
                with open(os.path.join(per_dir, knum + ".hmm"), "w") as f:
                    f.write(new)
            rows.append(dict(
                knum=knum, in_ko_list="yes" if k else "no",
                threshold=thr, score_type=k["score_type"] if k else "", profile_type=k["profile_type"] if k else "",
                f_measure=k["F-measure"] if k else "", tc_added="yes" if has_tc else "no",
                accession=f"kofam:{knum}", ec=ec_numbers(k["definition"]) if k else "",
                length=header_value(text, "LENG"), nseq=header_value(text, "NSEQ"),
                hmmer_format=fmt, profile_date=header_value(text, "DATE"),
                md5_original=hashlib.md5(raw).hexdigest(), md5_with_tc=hashlib.md5(new.encode()).hexdigest(),
                definition=k["definition"] if k else ""))
    os.replace(tmp_db, out_db)

    no_profile = sorted(set(ko) - seen)
    for knum in no_profile:
        r = ko[knum]
        rows.append(dict(knum=knum, in_ko_list="yes", threshold=r["threshold"], score_type=r["score_type"],
                         profile_type=r["profile_type"], f_measure=r["F-measure"], tc_added="no",
                         accession="", ec=ec_numbers(r["definition"]),
                         length="", nseq="", hmmer_format="", profile_date="", md5_original="", md5_with_tc="",
                         definition=r["definition"]))
    rows.sort(key=lambda r: r["knum"])

    # 4. verify
    n_with_tc = sum(r["tc_added"] == "yes" for r in rows)
    n_models = 0
    n_tc = 0
    with gzip.open(out_db, "rt") as f:
        for line in f:
            if line.startswith("NAME "):
                n_models += 1
            elif line.startswith("TC "):
                n_tc += 1
    if n_models != len(seen) or n_tc != n_with_tc:
        sys.exit(f"verification failed: {n_models} models / {len(seen)} profiles, {n_tc} TC lines / {n_with_tc}")

    # 5. metadata (git-tracked)
    rel_dir = os.path.join(HERE, "releases", release)
    os.makedirs(rel_dir, exist_ok=True)
    with open(paths["ko_list.gz"], "rb") as src, open(os.path.join(rel_dir, "ko_list.tsv.gz"), "wb") as dst:
        dst.write(src.read())
    cols = ["knum", "accession", "ec", "in_ko_list", "threshold", "score_type", "profile_type", "f_measure", "tc_added", "length",
            "nseq", "hmmer_format", "profile_date", "md5_original", "md5_with_tc", "definition"]
    with open(os.path.join(rel_dir, "manifest.tsv"), "w", newline="") as f:
        w = csv.DictWriter(f, cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    out_sha = sha256(out_db)
    info = dict(release=release, release_kind=kind, imported_at=datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds"),
                source=prov, n_ko_list=len(ko), n_profiles=len(seen), n_with_tc=n_with_tc,
                n_without_tc=len(seen) - n_with_tc, n_ko_list_without_profile=len(no_profile),
                n_profiles_not_in_ko_list=sum(r["in_ko_list"] == "no" for r in rows),
                hmmer_formats=sorted(formats), output=dict(path=os.path.relpath(out_db, HERE), sha256=out_sha),
                annotation=dict(ACC="kofam:<knum>", DESC="<definition>//dbxref_kegg<knum>//dbxref_ec<EC>//dbxref_TCNA",
                                TC="<threshold> <threshold>; for every KO whose ko_list threshold is numeric"))
    with open(os.path.join(rel_dir, "release.json"), "w") as f:
        json.dump(info, f, indent=2)
        f.write("\n")

    new_file = not os.path.exists(versions_path)
    with open(versions_path, "a", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        if new_file:
            w.writerow(VERSIONS_COLS)
        p, k = prov["profiles.tar.gz"], prov["ko_list.gz"]
        w.writerow([release, kind, info["imported_at"], p["url"], p["last_modified"], p["etag"], p["size"], p["sha256"],
                    k["url"], k["last_modified"], k["etag"], k["sha256"], len(ko), len(seen), n_with_tc,
                    len(seen) - n_with_tc, ";".join(sorted(formats)), out_sha])

    log(f"release {release}: {len(seen)} profiles, {n_with_tc} with TC, {len(seen) - n_with_tc} without; "
        f"{len(no_profile)} ko_list entries had no profile")
    log(f"wrote {out_db}")
    log(f"wrote {rel_dir}/{{manifest.tsv,release.json,ko_list.tsv.gz}} and appended {versions_path}")


if __name__ == "__main__":
    main()
