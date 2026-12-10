#!/usr/bin/env python3
"""IMG genes in the Diamond et al. 2019 NirK tree, from the JGI Data Portal.

32 NirK reference tips are IMG genes (<IMG gene oid>_<locus tag>_<organism>) whose locus tags NCBI mostly does
not carry. IMG's own pages are behind a browser check, so the proteins are taken from each genome's
<taxon_oid>.genes.faa on the JGI Data Portal (files.jgi.doe.gov), through its documented API.

  locate    no login. Finds, for each IMG tip, the IMG genome and its genes.faa (file id, md5, archive status).
            Writes releases/<release>/img_genes.tsv.
  restore   needs a JGI token. Asks the portal to restore archived (PURGED) genes.faa files from tape;
            JGI emails when they are ready. Request ids go in data/<release>/img/restore_requests.json.
  status    shows each file's archive status and the restore requests' status.
  fetch     needs a JGI token. Downloads the restored genes.faa files (md5-checked), extracts the 32 genes into
            data/<release>/img/img_genes.faa, and records sequence md5s in img_genes.tsv. Then rerun
            import_diamond_trees.py --trees nirK --force to use them.

Token: log in at https://data.jgi.doe.gov, open the user menu, "Copy My Session Token", then
  export JGI_TOKEN='<token>'        (or put it, alone, in a file named by JGI_TOKEN_FILE)
The token is read from the environment only; it is never written to a file or a log, and is sent only to
files.jgi.doe.gov and files-download.jgi.doe.gov. A genome is matched by the organism name in the tip and
confirmed by the gene oid being in its genes.faa.
"""
import argparse, csv, gzip, hashlib, json, os, re, sys, tarfile, time, urllib.parse, urllib.request, urllib.error

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import import_diamond_trees as D  # noqa: E402

API = "https://files.jgi.doe.gov"
DL = "https://files-download.jgi.doe.gov/download_files"
COLS = ["tip", "gene_oid", "locus_tag", "organism", "taxon_oid", "portal_organism_id", "portal_organism_name",
        "file_name", "file_id", "file_md5", "file_size", "file_status", "candidates", "md5_sequence", "length",
        "fasta_header", "status"]


def log(m):
    print(f"[img_genes] {m}", file=sys.stderr, flush=True)


def token():
    t = os.environ.get("JGI_TOKEN", "").strip()
    if not t and os.environ.get("JGI_TOKEN_FILE"):
        t = open(os.path.expanduser(os.environ["JGI_TOKEN_FILE"])).read().strip()
    if not t:
        sys.exit("set JGI_TOKEN (or JGI_TOKEN_FILE): log in at https://data.jgi.doe.gov, user menu, Copy My Session Token")
    return t


def http(url, data=None, tok=None, dest=None, tries=4):
    assert url.startswith((API, DL)), url
    hdr = {"Accept": "application/json", "User-Agent": "hmm-curation"}
    if tok:
        hdr["Authorization"] = tok if tok.lower().startswith("bearer ") else f"Bearer {tok}"
    body = None
    if data is not None:
        body, hdr["Content-Type"] = json.dumps(data).encode(), "application/json"
    for attempt in range(tries):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, data=body, headers=hdr), timeout=300) as r:
                if dest:
                    with open(dest + ".part", "wb") as f:
                        while True:
                            chunk = r.read(1 << 20)
                            if not chunk:
                                break
                            f.write(chunk)
                    os.replace(dest + ".part", dest)
                    return None
                return r.read().decode(errors="replace")
        except urllib.error.HTTPError as e:
            msg = e.read().decode(errors="replace")[:300]
            if e.code in (401, 403):
                sys.exit(f"JGI refused the request ({e.code}): {msg}\nCheck that JGI_TOKEN is a current session token.")
            if e.code < 500 or attempt == tries - 1:
                raise RuntimeError(f"{url.split('?')[0]}: HTTP {e.code}: {msg}")
        except urllib.error.URLError as e:
            if attempt == tries - 1:
                raise RuntimeError(f"{url.split('?')[0]}: {e}")
        time.sleep(3 * (attempt + 1))


def img_tips():
    raw = os.path.join(HERE, "data", D.RELEASE, "raw", D.TREES["nirK"][1])
    if not os.path.exists(raw):
        os.makedirs(os.path.dirname(raw), exist_ok=True)
        D.curl(f"{D.BASE}/{D.TREES['nirK'][1]}", raw)
    tips, _ = D.read_tree(open(raw, errors="replace").read())
    out = []
    for t in tips:
        cls, how = D.classify(t)
        if how and how[0] == "img_locus":
            tag = how[2][0]
            org = t.split("_", 1)[1][len(tag) + 1:]
            out.append(dict(tip=t, gene_oid=how[1], locus_tag=tag, organism=org.replace("_", " ")))
    return out


def norm(s):
    return re.sub(r"[^a-z0-9]", "", s.lower())


def search(q):
    url = f"{API}/search/?" + urllib.parse.urlencode(dict(q=q, api_version=2, x=50, p=1))
    d = json.loads(http(url))
    return d.get("organisms", []) if isinstance(d, dict) else []


def split_name(org):
    """(genus species-or-sp, strain) from an organism name with underscores turned to spaces."""
    w = org.split()
    k = 3 if len(w) > 2 and w[1].lower() in ("sp", "genosp", "bacterium") and len(w) > 3 else 2
    if len(w) > 2 and w[1].lower() in ("sp", "genosp"):
        k = 2
    return " ".join(w[:k]), w[k:]


def strain_match(strain, name):
    """True if some run of words in the portal name equals the strain, ignoring case and punctuation."""
    if not strain:
        return False
    target = norm("".join(strain))
    toks = [norm(t) for t in re.split(r"[\s_]+", name) if norm(t)]
    for i in range(len(toks)):
        acc = ""
        for t in toks[i:]:
            acc += t
            if acc == target:
                return True
            if len(acc) >= len(target):
                break
    return False


def genome_files(o):
    """{taxon_oid: file} for an organism's IMG protein sources, genes.faa preferred over the tar.gz package."""
    out = {}
    for f in o.get("files", []):
        m = re.fullmatch(r"(\d{10})\.(genes\.faa(?:\.gz)?|tar\.gz)", f.get("file_name", ""))
        if m:
            cur = out.get(m.group(1))
            if cur is None or (cur["file_name"].endswith("tar.gz") and "genes.faa" in m.group(2)):
                out[m.group(1)] = f
    return out


def locate(rows):
    for r in rows:
        species, strain = split_name(r["organism"])
        genus = species.split()[0]
        queries = [r["organism"]] + ([" ".join(strain), "-".join(strain), f"{genus} {' '.join(strain)}"] if strain else []) + [species]
        pool = {}
        for q in dict.fromkeys(queries):
            for o in search(q):
                if str(o.get("id", "")).startswith("IMG"):
                    for taxon, f in genome_files(o).items():
                        pool.setdefault((taxon, f["_id"]), dict(taxon_oid=taxon, org=o, f=f))
        g = int(r["gene_oid"])
        def score(c):
            name = c["org"].get("name", "")
            sm = strain_match(strain, name)
            sp = norm(species) in norm(name)
            below = int(c["taxon_oid"]) <= g
            faa = "genes.faa" in c["f"].get("file_name", "")
            ready = c["f"].get("file_status") == "RESTORED"
            return (sm, sp and below, below, -abs(g - int(c["taxon_oid"])), faa, ready)
        cands = sorted(pool.values(), key=score, reverse=True)
        r["candidates"] = ";".join(f"{c['taxon_oid']}:{c['f']['_id']}:{c['f'].get('file_status', '')}:"
                                   f"{'strain' if strain_match(strain, c['org'].get('name', '')) else 'name'}" for c in cands[:3])
        if not cands:
            r["status"] = "genome not on the JGI Data Portal"
            log(f"{r['gene_oid']} {r['locus_tag']}: {r['organism']}: not on the portal")
            continue
        c, f = cands[0], cands[0]["f"]
        how = "strain match" if strain_match(strain, c["org"].get("name", "")) else "species/name only"
        r.update(taxon_oid=c["taxon_oid"], portal_organism_id=c["org"].get("id", ""), portal_organism_name=c["org"].get("name", ""),
                 file_name=f.get("file_name", ""), file_id=f.get("_id", ""), file_md5=f.get("md5sum", ""),
                 file_size=f.get("file_size", ""), file_status=f.get("file_status", ""), status=f"located ({how})")
        log(f"{r['gene_oid']} {r['locus_tag']}: {r['organism']} -> {r['taxon_oid']} {r['file_name'].split('.', 1)[1]} "
            f"({r['portal_organism_name']}) {r['file_status']} [{how}]")
    return rows


def paths():
    img_dir = os.path.join(HERE, "data", D.RELEASE, "img")
    rel_dir = os.path.join(HERE, "releases", D.RELEASE)
    os.makedirs(img_dir, exist_ok=True)
    os.makedirs(rel_dir, exist_ok=True)
    return img_dir, os.path.join(rel_dir, "img_genes.tsv")


def read_tsv(p):
    if not os.path.exists(p):
        sys.exit(f"{p} missing: run 'img_genes.py locate' first")
    return list(csv.DictReader(open(p), delimiter="\t"))


def write_tsv(p, rows):
    with open(p, "w", newline="") as f:
        w = csv.DictWriter(f, COLS, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows([{k: r.get(k, "") for k in COLS} for r in rows])


def refresh_status(rows):
    """Current archive status of each located file (public search)."""
    seen = {}
    for r in rows:
        if not r.get("file_id"):
            continue
        if r["taxon_oid"] not in seen:
            st = {}
            for o in search(r["taxon_oid"]):
                for f in o.get("files", []):
                    st[f.get("_id")] = f.get("file_status", "")
            seen[r["taxon_oid"]] = st
        r["file_status"] = seen[r["taxon_oid"]].get(r["file_id"], r.get("file_status", ""))
    return rows


def refresh_one(taxon, file_id):
    for o in search(taxon):
        for f in o.get("files", []):
            if f.get("_id") == file_id:
                return f.get("file_status", "")
    return ""


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("step", choices=["locate", "restore", "status", "fetch"])
    a = ap.parse_args()
    img_dir, tsv = paths()
    req_path = os.path.join(img_dir, "restore_requests.json")

    if a.step == "locate":
        rows = locate(img_tips())
        write_tsv(tsv, rows)
        n = sum(1 for r in rows if r.get("file_id"))
        log(f"{n} of {len(rows)} IMG tips located; {sum(1 for r in rows if r.get('file_status') == 'RESTORED')} files "
            f"available now, the rest need 'restore'. Wrote {os.path.relpath(tsv, HERE)}")
        return

    rows = refresh_status(read_tsv(tsv))
    if a.step == "status":
        for r in rows:
            print(f"{r['gene_oid']}\t{r['taxon_oid']}\t{r['file_status']}\t{r['portal_organism_name']}")
        if os.path.exists(req_path):
            for rid in json.load(open(req_path)).get("request_ids", []):
                print(f"request {rid}: {http(f'{API}/request_archived_files/requests/{rid}?api_version=2').strip()[:300]}")
        write_tsv(tsv, rows)
        return

    tok = token()
    if a.step == "restore":
        need = {}
        for r in rows:
            if r.get("file_id") and r["file_status"] != "RESTORED":
                need.setdefault(r["portal_organism_id"], set()).add(r["file_id"])
        if not need:
            log("all files are already available: run 'fetch'")
            return
        body = dict(ids={k: dict(file_ids=sorted(v)) for k, v in need.items()}, send_mail=True, api_version="2")
        out = http(f"{API}/request_archived_files/", data=body, tok=tok)
        d = json.loads(out) if out.strip().startswith("{") else {"response": out}
        ids = d.get("request_ids") or ([d["request_id"]] if "request_id" in d else [])
        prev = json.load(open(req_path)) if os.path.exists(req_path) else {"request_ids": []}
        prev["request_ids"] = sorted(set(prev["request_ids"]) | set(ids))
        prev.setdefault("requests", []).append(dict(at=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
                                                    files=sum(len(v) for v in need.values()), response=d))
        json.dump(prev, open(req_path, "w"), indent=2)
        log(f"restore requested for {sum(len(v) for v in need.values())} files; request ids {ids}. "
            "JGI emails when they are ready; then run 'fetch'")
        write_tsv(tsv, rows)
        return

    # fetch
    seqs, faa_cache = {}, {}

    def load(file_id, file_name, md5, status):
        """protein FASTA dict from a genes.faa or IMG tar.gz package; None if not available yet."""
        if file_id in faa_cache:
            return faa_cache[file_id]
        dest = os.path.join(img_dir, f"{file_id}_{file_name}")
        if not (os.path.exists(dest) and (not md5 or hashlib.md5(open(dest, "rb").read()).hexdigest() == md5)):
            if status != "RESTORED":
                return None
            log(f"downloading {file_name}")
            http(f"{DL}/{file_id}/", tok=tok, dest=dest)
        data = open(dest, "rb").read()
        got = hashlib.md5(data).hexdigest()
        if md5 and got != md5:
            raise RuntimeError(f"{file_name}: md5 {got} != {md5}")
        if file_name.endswith(".tar.gz"):
            with tarfile.open(dest, "r:gz") as t:
                mem = [m for m in t.getmembers() if m.isfile() and re.search(r"\.genes\.faa$|\.faa$", m.name)]
                if not mem:
                    raise RuntimeError(f"{file_name}: no .faa inside")
                mem.sort(key=lambda m: (not m.name.endswith(".genes.faa"), m.name))
                data = t.extractfile(mem[0]).read()
        elif data[:2] == b"\x1f\x8b":
            data = gzip.decompress(data)
        faa_cache[file_id] = {h.split()[0]: (h, sq) for h, sq in D.fasta(data.decode(errors="replace")).items()}
        return faa_cache[file_id]

    for r in rows:
        if not r.get("file_id"):
            continue
        tried = []
        cands = [c.split(":") for c in r.get("candidates", "").split(";") if c.count(":") == 3]
        first = [r["taxon_oid"], r["file_id"], r["file_status"], ""]
        for taxon, fid, status, how in [first] + [c for c in cands if c[1] != r["file_id"]]:
            name = r["file_name"] if fid == r["file_id"] else f"{taxon}.(candidate)"
            if fid != r["file_id"]:
                status = refresh_one(taxon, fid) or status
                name = f"{taxon}.{fid}"
            try:
                fa = load(fid, r["file_name"] if fid == r["file_id"] else name, r["file_md5"] if fid == r["file_id"] else "", status)
            except RuntimeError as e:
                tried.append(f"{taxon}: {e}")
                continue
            if fa is None:
                tried.append(f"{taxon}: {status}")
                continue
            hit = fa.get(r["gene_oid"])
            if not hit:
                tried.append(f"{taxon}: gene oid absent")
                continue
            h, sq = hit
            sq = sq.upper().rstrip("*")
            seqs[r["gene_oid"]] = (h, sq)
            r.update(taxon_oid=taxon, fasta_header=h, length=len(sq), md5_sequence=hashlib.md5(sq.encode()).hexdigest(),
                     status="ok" + ("" if r["locus_tag"] in h.split() else " (locus tag not in header)")
                            + ("" if fid == r["file_id"] else f" (found in candidate genome {taxon})"))
            break
        else:
            r["status"] = "not extracted: " + "; ".join(tried) + (" -- run 'restore' and wait" if any(
                ("PURGED" in t or "BACKUP" in t) for t in tried) else "")
    out = os.path.join(img_dir, "img_genes.faa")
    with open(out, "w") as f:
        for r in rows:
            if r["gene_oid"] in seqs:
                h, s = seqs[r["gene_oid"]]
                f.write(f">{h}\n" + "\n".join(s[k:k + 60] for k in range(0, len(s), 60)) + "\n")
    write_tsv(tsv, rows)
    log(f"{len(seqs)} of {len(rows)} IMG genes extracted to {os.path.relpath(out, HERE)}. "
        "Next: import_diamond_trees.py --trees nirK --force")


if __name__ == "__main__":
    main()
