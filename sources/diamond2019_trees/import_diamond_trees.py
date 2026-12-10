#!/usr/bin/env python3
"""Reference (seed) protein sequences from the gene trees of Diamond et al. 2019.

Paper: Diamond S, Andeer PF, Li Z, et al. (2019) Mediterranean grassland soil C-N compound turnover is dependent
  on rainfall and depth, and is mediated by genomically divergent microorganisms. Nat Microbiol 4:1356-1367.
  doi:10.1038/s41564-019-0449-y. Supplementary files are CC-BY 4.0.

Trees (downloaded from the publisher, Springer static content):
  Supplementary Dataset 12  MOESM15  pqq   full PQQ-alcohol dehydrogenase protein tree (Newick)
  Supplementary Dataset 13  MOESM16  coxL  full CoxL protein tree, with the alignment (NEXUS)
  Supplementary Dataset 14  MOESM17  nirK  full NirK nitrite reductase protein tree (Newick)

Each tip is classed as
  soil       the study's own genes (scaffold names that start with <yy>_<mmdd>_<plot>_<depth>cm_): not fetched
  fragment   a label that is neither (e.g. '739_13' in the NirK tree, truncated soil names): not fetched
  reference  everything else; its protein sequence is fetched from the original databases

How a reference tip is resolved (the method is recorded per tip)
  protein accession   tip contains a protein accession (e.g. PQQ_ADH7_WP_012406348.1, ACZ38842.1,
                      pdb_1SNR_BAA024401 -> BAA02440.1): NCBI protein
  GI + coordinate     <group>_<nucleotide GI>_<coordinate>_<organism> (pqq tree: mxaF/xoxF): the CDS whose start
                      or end is the coordinate in that record; if none, the ORF that starts or ends there
                      (re-annotated or unannotated genomes); if none, the same lookup in the INSDC record the
                      RefSeq record was derived from (e.g. a gene that RefSeq now calls a pseudogene)
  accession + locus   <nucleotide accession, version digit appended>_<locus tag>_<organism> (nirK tree): NCBI protein
  tag                 search for the locus tag, kept only if the record carries it as /locus_tag; else the
                      nucleotide record's CDS with that /locus_tag or /old_locus_tag
  IMG gene            <IMG gene oid>_<locus tag>_<organism>: the gene's protein from its genome's <taxon>.genes.faa
                      on the JGI Data Portal, extracted beforehand by img_genes.py (needs a JGI token); without
                      that file, by locus tag at NCBI as above. Genes exported by hand from IMG/M (gene cart,
                      amino-acid FASTA) can be put in data/<release>/img/manual_export.faa; they are used first
                      and labelled "IMG/M web export" in tips.tsv. An IMG gene found nowhere else is inferred
                      from the same strain's NCBI assembly (same_strain.tsv pins the assembly): the protein hit
                      by the KOfam nirK model K00368 at the KOfam threshold; with several hits, the one most
                      identical to the tip's neighbours in the tree. Marked evidence=inferred_same_strain
  PDB                 pdb_<id>_<nucleotide accession>_<organism> with no protein accession: RCSB chain sequence
The coxL NEXUS file carries the authors' alignment; each fetched coxL sequence is compared with it.

Output
  <data-dir>/<release>/raw/                     the three supplementary files
  <data-dir>/<release>/refs/<tree>.faa          reference proteins (git-ignored), header
                                                >{type}|{accession}|{tip label} tree={tree} dataset=SD{n}
                                                type: pqq = the tip's prefix (mxaF, xoxF1-5, xoxF, PQQ_ADH1-9[a/b]) or
                                                unassigned; coxL = coxL_formI / coxL_formII from the active-site motif
                                                (AYRCSFR / AYXCSXR) or coxL_unassigned; nirK = nirK_cladeI /
                                                nirK_cladeII from Decleyre et al. 2016 (the tree's NirK references
                                                and source of the clade scheme Diamond et al. used).
                                                accession: protein id, else <nucleotide record>:<CDS coordinates>
  releases/<release>/tips.tsv                   every tip: class, method, query, protein, product, length, md5, status
  releases/<release>/release.json               provenance and counts
  versions.tsv                                  one row per import
NCBI annotation changes over time (re-annotation, suppressed records); protein ids and sequence md5s are recorded
so a rerun can be compared. Requires Python 3 and curl.
"""
import argparse, collections, csv, datetime, glob, gzip, hashlib, io, json, os, re, subprocess, sys, time, urllib.parse

HERE = os.path.dirname(os.path.abspath(__file__))
DOI = "10.1038/s41564-019-0449-y"
BASE = "https://static-content.springer.com/esm/art%3A10.1038%2Fs41564-019-0449-y/MediaObjects"
TREES = {  # tree -> (Supplementary Dataset, file)
    "pqq": (12, "41564_2019_449_MOESM15_ESM.txt"),
    "coxL": (13, "41564_2019_449_MOESM16_ESM.txt"),
    "nirK": (14, "41564_2019_449_MOESM17_ESM.txt"),
}
RELEASE = "2019-s41564-019-0449-y"
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
SOIL = re.compile(r"^\d{2}_\d{4}_\d{2}_\d{2}cm_")
PROT_ACC = re.compile(r"(?<![A-Za-z0-9])((?:[A-Z]{2}_\d{6,9}|[A-Z]{3}\d{5,7})\.\d+)")
VERSIONS_COLS = ["release", "imported_at", "doi", "n_tips", "n_reference", "n_resolved", "n_unresolved",
                 "trees_sha256", "refs_sha256"]


def log(m):
    print(f"[import_diamond_trees] {m}", file=sys.stderr, flush=True)


def curl(url, dest=None, tries=5):
    cmd = ["curl", "-sSL", "--fail", "--retry", str(tries), "--retry-delay", "3", "-A", "Mozilla/5.0", url]
    if dest:
        cmd += ["-o", dest + ".part"]
    p = subprocess.run(cmd, capture_output=True)
    if p.returncode != 0:
        raise RuntimeError(f"download failed: {url}: {p.stderr.decode(errors='replace').strip()}")
    if dest:
        os.replace(dest + ".part", dest)
    return p.stdout.decode(errors="replace")


_last = [0.0]
def eutil(ep, **params):
    params["tool"] = "hmm-curation"
    wait = 0.4 - (time.time() - _last[0])
    if wait > 0:
        time.sleep(wait)
    url = f"{EUTILS}/{ep}.fcgi?" + urllib.parse.urlencode(params)
    for attempt in range(6):
        _last[0] = time.time()
        try:
            out = curl(url)
        except RuntimeError:
            out = None
        # NCBI answers an exceeded rate limit with an error body (HTTP 200 or 429)
        if out is not None and not re.search(r'"error"\s*:\s*"API rate limit|^\{"error"', out[:300]):
            if params.get("retmode") != "json":
                return out
            try:
                json.loads(out)
                return out
            except ValueError:
                pass
        time.sleep(2 * (attempt + 1))
    raise RuntimeError(f"NCBI E-utilities kept failing: {ep} {params.get('id') or params.get('term')}")


def sha256(data):
    return hashlib.sha256(data if isinstance(data, bytes) else data.encode()).hexdigest()


# ---------- tree parsing ----------
def newick_tips(nwk):
    nwk = re.sub(r"\[[^\]]*\]", "", nwk)
    out = []
    for m in re.finditer(r"(?<=[(,])\s*('(?:[^']|'')*'|[^:,()';]+)", nwk):
        lab = m.group(1).strip()
        out.append(lab[1:-1].replace("''", "'") if lab.startswith("'") else lab)
    return out


def read_tree_text(text):
    if text.lstrip().upper().startswith("#NEXUS"):
        return re.search(r"(?is)\btree\s+\S+\s*=\s*(?:\[&[UR]\]\s*)?(.*?;)", text).group(1)
    return text.strip()


def read_tree(text):
    """(tips, alignment dict or {}) from a Newick or NEXUS file."""
    if text.lstrip().upper().startswith("#NEXUS"):
        tree = re.search(r"(?is)\btree\s+\S+\s*=\s*(?:\[&[UR]\]\s*)?(.*?;)", text).group(1)
        aln = {}
        m = re.search(r"(?is)begin characters;.*?\bmatrix\b(.*?);\s*end;", text)
        if m:
            for line in m.group(1).splitlines():
                line = re.sub(r"\[[^\]]*\]", "", line).strip()
                if not line:
                    continue
                mm = re.match(r"^('(?:[^']|'')*'|\S+)\s+(\S+)$", line)
                if mm:
                    lab = mm.group(1)
                    lab = lab[1:-1].replace("''", "'") if lab.startswith("'") else lab
                    aln[lab] = aln.get(lab, "") + mm.group(2)
        return newick_tips(tree), aln
    return newick_tips(text.strip()), {}


# ---------- sequence helpers ----------
def fasta(text):
    out, name = {}, None
    for line in text.splitlines():
        if line.startswith(">"):
            name = line[1:].strip()
            out[name] = ""
        elif name is not None:
            out[name] += line.strip()
    return out


CODE = {}
_b, _aa = "TCAG", "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
for _i, _x in enumerate(_b):
    for _j, _y in enumerate(_b):
        for _k, _z in enumerate(_b):
            CODE[_x + _y + _z] = _aa[16 * _i + 4 * _j + _k]
STOPS, STARTS = {"TAA", "TAG", "TGA"}, {"ATG", "GTG", "TTG"}


def rc(s):
    return s[::-1].translate(str.maketrans("ACGTN", "TGCAN"))


def translate(s):
    return "".join(CODE.get(s[i:i + 3], "X") for i in range(0, len(s) - 2, 3))


def gb_cds(gb, offset=0):
    """CDS features of a GenBank flat file, coordinates shifted by offset."""
    feats = []
    ft = gb.split("\nFEATURES", 1)[1].split("\nORIGIN", 1)[0] if "\nFEATURES" in gb else ""
    for block in re.split(r"\n     (?=\S)", ft):
        if not block.startswith("CDS"):
            continue
        loc = re.match(r"CDS\s+(.+?)(?:\n\s+/|$)", block, re.S)
        loc = re.sub(r"\s+", "", loc.group(1)) if loc else ""
        nums = [int(x) for x in re.findall(r"\d+", loc)]
        if not nums:
            continue
        def q(k):
            m = re.search(rf'/{k}="([^"]*)"', block, re.S)
            return re.sub(r"\s+", " " if k != "translation" else "", m.group(1)).strip() if m else ""
        feats.append(dict(start=min(nums) + offset, end=max(nums) + offset, strand="-" if "complement" in loc else "+",
                          protein_id=q("protein_id"), product=q("product"), locus_tag=q("locus_tag"),
                          old_locus_tag=q("old_locus_tag"), translation=q("translation"), pseudo="/pseudo" in block))
    return feats


def ft_cds(ft):
    """CDS features of an NCBI 5-column feature table (rettype=ft)."""
    feats, cur, gene = [], None, None
    for line in ft.splitlines():
        cols = line.split("\t")
        if len(cols) >= 3 and cols[0] and cols[2] and not cols[0].startswith(">"):
            cur = dict(kind=cols[2], q={})
            if cur["kind"] == "gene":
                gene = cur
            elif cur["kind"] == "CDS":
                # locus_tag / old_locus_tag are on the preceding gene feature in this format
                if gene:
                    for k in ("locus_tag", "old_locus_tag"):
                        if k in gene["q"]:
                            cur["q"][k] = gene["q"][k]
                feats.append(cur)
        elif len(cols) >= 5 and cur is not None and cols[3]:
            cur["q"].setdefault(cols[3], cols[4])
        elif len(cols) >= 4 and cur is not None and cols[3] == "pseudo":
            cur["q"]["pseudo"] = "1"
    return feats


# ---------- resolvers ----------
class Resolver:
    def __init__(self, img_faa=None, img_manual=None):
        self.prot_cache = {}
        self.img = {}          # gene oid -> (header, sequence, source)
        for path, src in ((img_manual, "IMG/M web export"), (img_faa, "JGI Data Portal genes.faa")):
            if path and os.path.exists(path):
                for h, sq in fasta(open(path).read()).items():
                    oid = re.search(r"\b(\d{10})\b", h)
                    if oid:
                        self.img[oid.group(1)] = (h, sq, src)

    def by_img_gene(self, oid, tags):
        hit = self.img.get(oid)
        if not hit:
            return None
        h, sq, src = hit
        tag_ok = any(t in re.split(r"[\s|]+", h) for t in tags)
        return dict(seq=sq, protein_id=f"img:{oid}", locus_tag=next((t for t in tags if t in h), ""), product=h[:200],
                    query=f"IMG gene {oid} ({src})",
                    status=f"ok (IMG gene, {src})" if tag_ok else f"ok (IMG gene, {src}; locus tag not in header)")

    def proteins(self, accs):
        need = [a for a in accs if a not in self.prot_cache]
        for i in range(0, len(need), 150):
            chunk = need[i:i + 150]
            got = fasta(eutil("efetch", db="protein", id=",".join(chunk), rettype="fasta", retmode="text"))
            byacc = {h.split()[0]: (h, s) for h, s in got.items()}
            for a in chunk:
                hit = byacc.get(a) or next((v for k, v in byacc.items() if k.split(".")[0] == a.split(".")[0]), None)
                self.prot_cache[a] = hit
        return {a: self.prot_cache[a] for a in accs}

    def by_protein_acc(self, acc):
        hit = self.proteins([acc])[acc]
        if not hit:
            return None
        h, s = hit
        return dict(seq=s, protein_id=h.split()[0], product=h.split(" ", 1)[1] if " " in h else "", status="ok")

    def by_gi_coordinate(self, gi, pos):
        lo = max(1, pos - 4000)
        gb = eutil("efetch", db="nuccore", id=gi, seq_start=lo, seq_stop=pos + 4000, rettype="gbwithparts", retmode="text")
        acc = (re.search(r"^VERSION\s+(\S+)", gb, re.M) or [None, gi])[1]
        feats = gb_cds(gb, lo - 1)
        f = next((f for f in feats if pos in (f["start"], f["end"]) and f["translation"]), None) or \
            next((f for f in feats if (abs(f["start"] - pos) <= 3 or abs(f["end"] - pos) <= 3) and f["translation"]), None)
        if f:
            exact = pos in (f["start"], f["end"])
            return dict(seq=f["translation"], protein_id=f["protein_id"], locus_tag=f["locus_tag"], product=f["product"],
                        query=f"{acc} pos {pos}", cds=f"{f['start']}..{f['end']}({f['strand']})",
                        status="ok" if exact else "ok (CDS end within 3 nt)")
        orf = self.orf_at(gi, pos)
        if orf:
            over = [g for g in feats if g["start"] <= orf["end"] and g["end"] >= orf["start"] and g["strand"] == orf["strand"]]
            return dict(seq=orf["protein"], protein_id="", locus_tag=over[0]["locus_tag"] if over else "",
                        product=(over[0]["product"] + (f" (annotated now as {over[0]['protein_id'] or 'pseudogene'})")) if over else "",
                        query=f"{acc} pos {pos}", cds=f"{orf['start']}..{orf['end']}({orf['strand']})",
                        status=f"translated ORF: {orf['rule']}")
        # RefSeq record derived from an INSDC record: try the original annotation
        src = re.search(r"reference sequence (?:is identical to|was derived from)\s+(\S+?)\.?\s", re.sub(r"\s+", " ", gb))
        if src:
            ogb = eutil("efetch", db="nuccore", id=src.group(1), seq_start=lo, seq_stop=pos + 4000, rettype="gbwithparts", retmode="text")
            f = next((f for f in gb_cds(ogb, lo - 1) if pos in (f["start"], f["end"]) and f["translation"]), None)
            if f:
                return dict(seq=f["translation"], protein_id=f["protein_id"], locus_tag=f["locus_tag"], product=f["product"],
                            query=f"{acc} pos {pos} -> {src.group(1)}", cds=f"{f['start']}..{f['end']}({f['strand']})",
                            status=f"ok in original INSDC record {src.group(1)} (no CDS/ORF at the coordinate in {acc})")
        return None

    def orf_at(self, gi, pos, win=4000):
        lo = max(1, pos - win)
        seq = "".join(eutil("efetch", db="nuccore", id=gi, seq_start=lo, seq_stop=pos + win, rettype="fasta",
                            retmode="text").split("\n")[1:]).upper()
        p = pos - lo
        cands = []
        if seq[p - 2:p + 1] in STOPS:                        # + strand, stop codon ends at pos
            i = p - 5
            while i >= 0 and seq[i:i + 3] not in STOPS:
                i -= 3
            j = i + 3
            while j < p - 2 and seq[j:j + 3] not in STARTS:
                j += 3
            if j < p - 2:
                cands.append(("+", j, p + 1, "+ strand, stop codon ends at the coordinate"))
        if rc(seq[p - 2:p + 1]) in STARTS:                   # - strand, start codon at pos
            r, k = rc(seq[:p + 1]), 3
            while k + 3 <= len(r) and r[k:k + 3] not in STOPS:
                k += 3
            cands.append(("-", p + 1 - (k + 3), p + 1, "- strand, start codon at the coordinate"))
        if seq[p:p + 3] in STARTS:                           # + strand, start codon at pos
            k = p
            while k + 3 <= len(seq) and seq[k:k + 3] not in STOPS:
                k += 3
            cands.append(("+", p, k + 3, "+ strand, start codon at the coordinate"))
        if rc(seq[p:p + 3]) in STOPS:                        # - strand, stop codon at pos
            i = p + 3
            while i + 3 <= len(seq) and rc(seq[i:i + 3]) not in STOPS:
                i += 3
            j = i - 3
            while j > p and rc(seq[j:j + 3]) not in STARTS:
                j -= 3
            if j > p:
                cands.append(("-", p, j + 3, "- strand, stop codon at the coordinate"))
        best = None
        for strand, a, b, rule in cands:
            nt = seq[a:b] if strand == "+" else rc(seq[a:b])
            prot = translate(nt).rstrip("*")
            if "*" in prot or len(prot) < 300:
                continue
            if not best or len(prot) > len(best["protein"]):
                best = dict(strand=strand, start=a + lo, end=b + lo - 1, protein="M" + prot[1:], rule=rule)
        return best

    def by_locus_tag(self, cands, nuc_accs):
        """cands: locus-tag candidates in order; nuc_accs: nucleotide accession candidates for the fallback."""
        for tag in cands:
            ids = json.loads(eutil("esearch", db="protein", term=f'"{tag}"', retmode="json", retmax=20))["esearchresult"]["idlist"]
            if not ids or len(ids) > 10:
                continue
            gp = eutil("efetch", db="protein", id=",".join(ids), rettype="gp", retmode="text")
            for rec in gp.split("\n//"):
                if re.search(rf'/(?:old_)?locus_tag="{re.escape(tag)}"', rec):
                    acc = re.search(r"^VERSION\s+(\S+)", rec, re.M).group(1)
                    seq = re.sub(r"[\s\d]", "", rec.split("\nORIGIN", 1)[1]).upper() if "\nORIGIN" in rec else ""
                    prod = re.search(r"^DEFINITION\s+(.+?)(?=\n\S)", rec, re.M | re.S)
                    return dict(seq=seq, protein_id=acc, locus_tag=tag, product=re.sub(r"\s+", " ", prod.group(1)) if prod else "",
                                query=f"locus tag {tag}", status="ok")
        for nacc in nuc_accs:
            try:
                ft = eutil("efetch", db="nuccore", id=nacc, rettype="ft", retmode="text")
            except RuntimeError:
                continue
            if not ft.strip():
                continue
            for f in ft_cds(ft):
                q = f["q"]
                for tag in cands:
                    if tag in (q.get("locus_tag"), q.get("old_locus_tag")):
                        pid = q.get("protein_id", "").split("|")[1] if "|" in q.get("protein_id", "") else q.get("protein_id", "")
                        if not pid:
                            return dict(seq="", query=f"{nacc} locus tag {tag}", locus_tag=tag, status="CDS found but no protein (pseudo)")
                        r = self.by_protein_acc(pid)
                        if r:
                            r.update(locus_tag=tag, query=f"{nacc} {'old_' if q.get('old_locus_tag') == tag else ''}locus_tag {tag}",
                                     status="ok (via nucleotide record" + (", old_locus_tag)" if q.get("old_locus_tag") == tag else ")"))
                            return r
        return None

    def by_pdb(self, pdb):
        fa = fasta(curl(f"https://www.rcsb.org/fasta/entry/{pdb}"))
        if not fa:
            return None
        h, s = next(iter(fa.items()))
        return dict(seq=s, protein_id=f"pdb:{h.split('|')[0]}", product=h.split("|")[-2] if h.count("|") >= 2 else h,
                    query=f"RCSB {pdb}", status="ok (PDB chain sequence)")


PQQ_TYPE = re.compile(r"^(PQQ_ADH[0-9]+[a-z]?|mxaF|xoxF[0-9]?)_")
COXL_FORM_I = re.compile(r"AYRCSFR")       # CoxL active-site motifs (form I is a case of the form II pattern)
COXL_FORM_II = re.compile(r"AY.CS.R")


def tip_type(tree, tip, seq):
    """(type, how it was assigned) for a reference sequence."""
    if tree == "pqq":
        m = PQQ_TYPE.match(tip)
        return (m.group(1), "tip label") if m else ("unassigned", "no type in tip label")
    if tree == "coxL":
        if COXL_FORM_I.search(seq):
            return "coxL_formI", "active-site motif AYRCSFR"
        if COXL_FORM_II.search(seq):
            return "coxL_formII", "active-site motif AYXCSXR"
        return "coxL_unassigned", "neither CoxL active-site motif"
    return tree, "tree (no subtype in tip labels)"


def fasta_id(row):
    """Accession for the header: protein id, else nucleotide record + CDS coordinates."""
    if row["protein_id"]:
        return row["protein_id"]
    nuc = row["query"].split()[0] if row["query"] else "na"
    return f"{nuc}:{row['cds']}" if row["cds"] else nuc


def nuc_candidates(tok):
    """Accession candidates for a nucleotide token whose version dot may have been removed."""
    if "." in tok:
        return [tok]
    return [tok[:-1] + "." + tok[-1], tok]


def tag_candidates(rest):
    """Locus-tag candidates from '<locus tag>_<organism>': most likely first."""
    toks = rest.split("_")
    order = [2, 1, 3] if len(toks) > 1 and re.match(r"^[A-Za-z]*\d|^RS", toks[1]) else [1, 2, 3]
    return ["_".join(toks[:k]) for k in order if len(toks) >= k]


def classify(tip):
    if SOIL.match(tip):
        return "soil", None
    m = re.match(r"^(mxaF|xoxF\d?)_(\d+)_(\d+)_(.+)$", tip)
    if m:
        return "reference", ("gi_coordinate", m.group(2), int(m.group(3)))
    m = re.match(r"^pdb_([0-9A-Za-z]{4})_(.+)$", tip)
    if m:
        pa = re.match(r"^([A-Z]{3})(\d{5})(\d)_", m.group(2))
        if pa:
            return "reference", ("protein_acc", f"{pa.group(1)}{pa.group(2)}.{pa.group(3)}")
        return "reference", ("pdb", m.group(1).upper())
    m = PROT_ACC.search(tip)
    if m and (tip.startswith(("PQQ_", "WP_")) or re.fullmatch(r"[A-Z]{3}\d{5,7}\.\d+", tip)):
        return "reference", ("protein_acc", m.group(1))
    m = re.match(r"^(\d{10})_(.+)$", tip)
    if m:
        return "reference", ("img_locus", m.group(1), tag_candidates(m.group(2)), [])
    m = re.match(r"^((?:N[CZTW]_(?:[A-Z]{1,6})?\d+|[A-Z]{1,6}\d+)(?:\.\d+)?)_(.+)$", tip)
    if m:
        return "reference", ("acc_locus", m.group(1), tag_candidates(m.group(2)), nuc_candidates(m.group(1)))
    return "fragment", None



# ---------- same-strain NCBI genome (inferred) for IMG genes ----------
SAME_STRAIN = os.path.join(HERE, "same_strain.tsv")
KOFAM_DIR = os.path.join(os.path.dirname(HERE), "kofam")
NIRK_KO = "K00368"


def kofam_threshold(ko):
    rels = sorted(glob.glob(os.path.join(KOFAM_DIR, "releases", "*", "ko_list.tsv.gz")))
    if not rels:
        raise RuntimeError("no KOfam ko_list.tsv.gz under sources/kofam/releases")
    for row in csv.DictReader(io.TextIOWrapper(gzip.open(rels[-1]), encoding="utf-8"), delimiter="\t"):
        if row["knum"] == ko:
            return float(row["threshold"]), os.path.basename(os.path.dirname(rels[-1]))
    raise RuntimeError(f"{ko} not in {rels[-1]}")


def kofam_model(ko, dest, kofam_hmm=None):
    """Write one KOfam model to dest (from kofam.hmm.gz of the kofam source) unless dest exists."""
    if os.path.exists(dest):
        return dest
    src = kofam_hmm or next(iter(sorted(glob.glob(os.path.join(KOFAM_DIR, "data", "*", "kofam.hmm.gz")))[-1:]), None)
    if not src or not os.path.exists(src):
        raise RuntimeError(f"{ko} model: no {dest} and no kofam.hmm.gz (run the kofam import or pass --kofam-hmm)")
    buf, keep = [], False
    with gzip.open(src, "rt") as f, open(dest + ".part", "w") as out:
        for line in f:
            if line.startswith("HMMER3"):
                buf, keep = [line], None
                continue
            if keep is None:
                buf.append(line)
                if line.startswith("NAME"):
                    keep = line.split()[1] == ko
                    if keep:
                        out.writelines(buf)
                continue
            if keep:
                out.write(line)
    os.replace(dest + ".part", dest)
    return dest


def assembly_proteins(acc, dest_dir):
    """Download an NCBI assembly's protein FASTA (genomes/all FTP layout); returns (path, url)."""
    pre, num = acc.split("_")
    num = num.split(".")[0]
    base = f"https://ftp.ncbi.nlm.nih.gov/genomes/all/{pre}/{num[0:3]}/{num[3:6]}/{num[6:9]}/"
    dest = os.path.join(dest_dir, f"{acc}_protein.faa.gz")
    m = re.search(rf'href="({re.escape(acc)}_[^"/]+)/?"', curl(base))
    if not m:
        raise RuntimeError(f"{acc}: not found under {base}")
    url = f"{base}{m.group(1)}/{m.group(1)}_protein.faa.gz"
    if not os.path.exists(dest):
        curl(url, dest)
    return dest, url


def identity(a, b):
    """Global alignment identity (matches / shorter length), simple scoring; adequate to tell paralogs apart."""
    n, m = len(a), len(b)
    prev = [-2 * j for j in range(m + 1)]
    prev_id = [0] * (m + 1)
    for i in range(1, n + 1):
        cur, cur_id = [-2 * i] + [0] * m, [0] * (m + 1)
        ai = a[i - 1]
        for j in range(1, m + 1):
            d = prev[j - 1] + (2 if ai == b[j - 1] else -1)
            u, l = prev[j] - 2, cur[j - 1] - 2
            if d >= u and d >= l:
                cur[j], cur_id[j] = d, prev_id[j - 1] + (ai == b[j - 1])
            elif u >= l:
                cur[j], cur_id[j] = u, prev_id[j]
            else:
                cur[j], cur_id[j] = l, cur_id[j - 1]
        prev, prev_id = cur, cur_id
    return prev_id[m] / max(1, min(n, m))


def newick_clades(nwk):
    """Tip -> list of enclosing clades (each a list of tips), innermost first."""
    nwk = re.sub(r"\[[^\]]*\]", "", nwk)
    stack, clades = [[]], []
    i = 0
    tok = re.compile(r"'(?:[^']|'')*'|[^:,()';]+")
    while i < len(nwk):
        c = nwk[i]
        if c == "(":
            stack.append([]); i += 1
        elif c == ")":
            clade = stack.pop(); clades.append(clade); stack[-1].extend(clade); i += 1
            m = tok.match(nwk, i)          # internal label
            if m and not nwk[i] in ":,);":
                i = m.end()
        elif c in ",;:" or c.isspace():
            if c == ":":
                m = re.match(r":[-+0-9.eE]+", nwk[i:]); i += len(m.group(0)) if m else 1
            else:
                i += 1
        else:
            m = tok.match(nwk, i)
            lab = m.group(0)
            stack[-1].append(lab[1:-1].replace("''", "'") if lab.startswith("'") else lab.strip())
            i = m.end()
    out = collections.defaultdict(list)
    for cl in sorted(clades, key=len):
        for t in cl:
            out[t].append(cl)
    return out


def tree_neighbours(clades, tip, have, k=3):
    for cl in clades.get(tip, []):
        nb = [t for t in cl if t != tip and t in have]
        if len(nb) >= k:
            return nb
    return []


def same_strain_nirk(oid, tip, pins, work, seqs, clades, model, thr):
    pin = pins.get(oid)
    if not pin:
        return None
    faa_gz, url = assembly_proteins(pin["assembly"], work)
    faa = faa_gz[:-3]
    if not os.path.exists(faa):
        open(faa, "wb").write(gzip.open(faa_gz).read())
    tbl = os.path.join(work, f"{pin['assembly']}.{NIRK_KO}.tbl")
    subprocess.run(["hmmsearch", "--noali", "--cpu", "2", "-T", str(thr / 2), "--tblout", tbl, model, faa],
                   check=True, stdout=subprocess.DEVNULL)
    hits = [(l.split()[0], float(l.split()[5])) for l in open(tbl) if not l.startswith("#") and float(l.split()[5]) >= thr]
    if not hits:
        return dict(seq="", status=f"no {NIRK_KO} hit >= {thr} in {pin['assembly']}", query=f"same strain {pin['assembly']}")
    prots = fasta(open(faa).read())
    byid = {h.split()[0]: (h, sq) for h, sq in prots.items()}
    note = ""
    if len(hits) > 1:
        nb = tree_neighbours(clades, tip, seqs)
        if not nb:
            return dict(seq="", status=f"ambiguous: {len(hits)} {NIRK_KO} hits in {pin['assembly']} and no tree neighbours",
                        query=f"same strain {pin['assembly']}")
        ids = {pid: max(identity(byid[pid][1], seqs[t]) for t in nb[:10]) for pid, _ in hits}
        best = max(ids, key=ids.get)
        note = "; chose by identity to tree neighbours: " + ", ".join(f"{p} {ids[p]:.2f}" for p, _ in hits)
        hits = [h for h in hits if h[0] == best]
    pid, score = hits[0]
    h, sq = byid[pid]
    return dict(seq=sq, protein_id=pid, product=h.split(" ", 1)[1] if " " in h else "",
                query=f"same strain {pin['assembly']} ({pin['ncbi_organism']})",
                status=f"inferred: {NIRK_KO} hit (score {score:.1f} >= {thr}) in the same strain's NCBI assembly "
                       f"{pin['assembly']}; IMG locus tag not in NCBI{note}", evidence="inferred_same_strain",
                assembly_url=url)



# ---------- NirK clades from Decleyre et al. 2016 ----------
# The NirK reference tips are the sequences of Decleyre H, Heylen K, Tytgat B, Willems A (2016) Highly diverse nirK genes
# comprise two major clades that harbour ammonium-producing denitrifiers. BMC Genomics 17:155. doi:10.1186/s12864-016-2465-0.
# Their clade I / clade II membership is only drawn in the tree figure (Additional file 1, an EPS): each sequence label is a
# text row at a fixed height, and the tree's basal split puts every row above DECLEYRE_SPLIT_Y in clade I, every row below it
# in clade II (the "Clade I" / "Clade II" labels sit at the top of each part). The file is pinned by sha256.
DECLEYRE = dict(pmcid="PMC4770552", doi="10.1186/s12864-016-2465-0", member="12864_2016_2465_MOESM1_ESM.eps",
                sha256="21341c4653395948ebc556f1228ae33720a1146130d6c6a831debe9d08bd80c5", split_y=845.5, label_x=(130, 145))


def decleyre_rows(cache):
    """[(y, label text, clade)] for the sequence labels of Decleyre et al. Additional file 1."""
    import zipfile
    raw = os.path.join(cache, "raw")
    z = os.path.join(raw, f"decleyre2016_{DECLEYRE['pmcid']}_supplementary.zip")
    if not os.path.exists(z):
        curl(f"https://www.ebi.ac.uk/europepmc/webservices/rest/{DECLEYRE['pmcid']}/supplementaryFiles", z)
    eps = zipfile.ZipFile(z).read(DECLEYRE["member"])
    if DECLEYRE["sha256"] and sha256(eps) != DECLEYRE["sha256"]:
        raise RuntimeError(f"{DECLEYRE['member']} sha256 differs from the pinned figure; clade boundary may not apply")
    text = eps.decode("latin-1")
    pos, items = None, set()
    for m in re.finditer(r"([-\d.]+) ([-\d.]+) mo|\(((?:[^()\\]|\\.)*)\)\s*(?:sh|\[[^\]]*\]\s*xsh)", text, re.S):
        if m.group(1):
            pos = (float(m.group(1)), float(m.group(2)))
        elif pos:
            items.add((round(pos[1], 1), round(pos[0], 1), m.group(3)))
    rows = collections.defaultdict(list)
    for y, x, t in items:
        rows[y].append((x, t))
    out, labels = [], {}
    for y in sorted(rows):
        xs = sorted(rows[y])
        line = re.sub(r"\s+", " ", "".join(t for _, t in xs)).replace("\\(", "(").replace("\\)", ")").strip()
        if re.fullmatch(r"Clade I+", line):
            labels[line] = y
        elif DECLEYRE["label_x"][0] < xs[0][0] < DECLEYRE["label_x"][1] and len(line) > 15:
            out.append((y, line, "I" if y < DECLEYRE["split_y"] else "II"))
    if not (labels.get("Clade I", 1e9) < DECLEYRE["split_y"] < labels.get("Clade II", -1)):
        raise RuntimeError(f"Decleyre figure: clade labels {labels} not on either side of the split")
    return out, sha256(eps)


def match_decleyre(tip, rows):
    """The Decleyre label row for a tree tip: by locus tag, protein accession or PDB id, else by nucleotide accession."""
    def norm(x):
        return re.sub(r"[^a-z0-9]", "", x.lower())
    how = classify(tip)[1] or ("",)
    if how[0] in ("acc_locus", "img_locus"):
        keys = [norm(k) for k in how[2] if len(norm(k)) >= 5]
    elif how[0] == "protein_acc":
        keys = [norm(how[1].split(".")[0])]
    elif how[0] == "pdb":
        keys = [norm("pdb" + how[1])]
    else:
        keys = []
    if how[0] == "acc_locus":
        keys.append(norm(how[1]))           # nucleotide accession, e.g. when the figure misspells the locus tag
    nrows = [(r, norm(r[1])[:60]) for r in rows]
    for k in keys:
        c = [r for r, n in nrows if k in n]
        if len(c) > 1:
            org = norm(tip.rsplit("_", 2)[-2]) if tip.count("_") >= 2 else ""
            c = [r for r in c if org and org in norm(r[1])] or c
        if len(c) == 1:
            return c[0]
    return None


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--data-dir", default=os.path.join(HERE, "data"), help="downloads and sequences (git-ignored)")
    ap.add_argument("--trees", default=",".join(TREES), help="comma-separated subset of " + ",".join(TREES))
    ap.add_argument("--force", action="store_true", help="redo an import already in versions.tsv")
    ap.add_argument("--kofam-hmm", help="kofam.hmm.gz to take the nirK model (K00368) from; default: the kofam source's data")
    a = ap.parse_args()
    trees = [t for t in a.trees.split(",") if t]
    cache = os.path.join(a.data_dir, RELEASE)
    raw_dir, ref_dir = os.path.join(cache, "raw"), os.path.join(cache, "refs")
    versions_path = os.path.join(HERE, "versions.tsv")
    prior = list(csv.DictReader(open(versions_path), delimiter="\t")) if os.path.exists(versions_path) else []
    if any(r["release"] == RELEASE for r in prior) and all(os.path.exists(os.path.join(ref_dir, f"{t}.faa")) for t in trees) and not a.force:
        log(f"release {RELEASE} already imported (use --force to redo)")
        return
    os.makedirs(raw_dir, exist_ok=True)
    os.makedirs(ref_dir, exist_ok=True)

    img_faa = os.path.join(cache, "img", "img_genes.faa")
    img_manual = os.path.join(cache, "img", "manual_export.faa")   # optional: proteins exported by hand from IMG/M
    R = Resolver(img_faa, img_manual)
    if R.img:
        log(f"using {len(R.img)} IMG genes from {img_faa}")
    rows, info_trees = [], {}
    for tree in trees:
        ds, fn = TREES[tree]
        path = os.path.join(raw_dir, fn)
        if not os.path.exists(path):
            log(f"downloading Supplementary Dataset {ds} ({tree}) from the publisher")
            curl(f"{BASE}/{fn}", path)
        data = open(path, "rb").read()
        tips, aln = read_tree(data.decode(errors="replace"))
        if len(set(tips)) != len(tips):
            sys.exit(f"{fn}: duplicate tip labels")
        classes = {t: classify(t) for t in tips}
        refs = [t for t in tips if classes[t][0] == "reference"]
        log(f"{tree}: {len(tips)} tips, {len(refs)} reference")
        # batch the protein accessions
        R.proteins(sorted({classes[t][1][1] for t in refs if classes[t][1][0] == "protein_acc"}))
        seqs, deferred = {}, []
        for i, t in enumerate(tips):
            cls, how = classes[t]
            row = dict(tree=tree, dataset=ds, tip=t, tip_class=cls, type="", type_source="", decleyre_label="", fasta_header="", method="",
                       query="", protein_id="", locus_tag="", product="", cds="", length="", md5_sequence="",
                       alignment_check="", status="")
            if cls != "reference":
                rows.append(row)
                continue
            kind = how[0]
            try:
                if kind == "protein_acc":
                    r = R.by_protein_acc(how[1]); q = how[1]
                elif kind == "gi_coordinate":
                    r = R.by_gi_coordinate(how[1], how[2]); q = f"gi {how[1]} pos {how[2]}"
                elif kind == "pdb":
                    r = R.by_pdb(how[1]); q = f"PDB {how[1]}"
                elif kind == "img_locus":
                    r = R.by_img_gene(how[1], how[2]) or R.by_locus_tag(how[2], how[3]); q = f"IMG {how[1]} / locus tag {how[2][0]}"
                else:
                    r = R.by_locus_tag(how[2], how[3]); q = f"{how[1]} / locus tag {how[2][0]}"
            except RuntimeError as e:
                r, q = None, str(e)[:200]
            row.update(method=kind, query=(r or {}).get("query", q))
            if r and r.get("seq"):
                s = r["seq"].upper().rstrip("*")
                seqs[t] = s
                row.update(protein_id=r.get("protein_id", ""), locus_tag=r.get("locus_tag", ""), product=r.get("product", ""),
                           cds=r.get("cds", ""), length=len(s), md5_sequence=hashlib.md5(s.encode()).hexdigest(), status=r["status"])
                row["type"], row["type_source"] = tip_type(tree, t, s)
                row["fasta_header"] = f"{row['type']}|{fasta_id(row)}|{t} tree={tree} dataset=SD{ds}"
                if aln:
                    al = aln.get(t, "").replace("-", "").replace("?", "").upper()
                    row["alignment_check"] = ("no alignment row" if not al else "identical" if al == s else
                                              "alignment row is part of the fetched sequence" if al in s else "differs")
            else:
                row.update(status=(r or {}).get("status", "unresolved"))
                if kind == "img_locus":
                    deferred.append((row, how))
            rows.append(row)
            if (i + 1) % 100 == 0:
                log(f"  {tree}: {i + 1}/{len(tips)} tips")
        if deferred and tree == "nirK" and os.path.exists(SAME_STRAIN):
            pins = {p["gene_oid"]: p for p in csv.DictReader(open(SAME_STRAIN), delimiter="\t")}
            work = os.path.join(cache, "same_strain")
            os.makedirs(work, exist_ok=True)
            thr, ko_rel = kofam_threshold(NIRK_KO)
            model = kofam_model(NIRK_KO, os.path.join(work, f"{NIRK_KO}.hmm"), a.kofam_hmm)
            clades = newick_clades(read_tree_text(data.decode(errors="replace")))
            same_info = dict(model=NIRK_KO, kofam_release=ko_rel, threshold=thr,
                             model_cksum=next((l.split()[1] for l in open(model) if l.startswith("CKSUM")), ""), assemblies={})
            log(f"{tree}: {len(deferred)} IMG genes still missing; trying the same strain's NCBI assembly ({NIRK_KO} >= {thr})")
            for row, how in deferred:
                try:
                    r = same_strain_nirk(how[1], row["tip"], pins, work, seqs, clades, model, thr)
                except (RuntimeError, subprocess.CalledProcessError) as e:
                    r = dict(seq="", status=f"same-strain step failed: {e}"[:200])
                if not r:
                    continue
                row.update(method="img_locus+same_strain_ncbi", query=r.get("query", row["query"]))
                if r.get("seq"):
                    sq = r["seq"].upper().rstrip("*")
                    seqs[row["tip"]] = sq
                    row.update(protein_id=r["protein_id"], product=r["product"], length=len(sq),
                               md5_sequence=hashlib.md5(sq.encode()).hexdigest(), status=r["status"])
                    row["type"], row["type_source"] = tip_type(tree, row["tip"], sq)
                    row["fasta_header"] = (f"{row['type']}|{row['protein_id']}|{row['tip']} tree={tree} dataset=SD{ds} "
                                           f"evidence={r['evidence']}")
                    same_info["assemblies"][pins[how[1]]["assembly"]] = r.get("assembly_url", "")
                else:
                    row["status"] = r["status"]
        if tree == "nirK":
            dec_rows, dec_sha = decleyre_rows(cache)
            n_cl = collections.Counter()
            for row in rows:
                if row["tree"] != tree or row["tip_class"] != "reference":
                    continue
                hit = match_decleyre(row["tip"], dec_rows)
                row["decleyre_label"] = hit[1] if hit else ""
                if row["fasta_header"]:
                    new = f"nirK_clade{hit[2]}" if hit else "nirK_unassigned"
                    row["fasta_header"] = new + row["fasta_header"][len(row["type"]):]
                    row["type"] = new
                    row["type_source"] = ("Decleyre et al. 2016 tree (Additional file 1), clade " + hit[2]) if hit else \
                        "not in the Decleyre et al. 2016 tree"
                n_cl[f"clade{hit[2]}" if hit else "unmatched"] += 1
            clade_info = dict(source=f"Decleyre et al. 2016, doi:{DECLEYRE['doi']}, Europe PMC {DECLEYRE['pmcid']} "
                                     f"supplementary {DECLEYRE['member']}", sha256=dec_sha, split_y=DECLEYRE["split_y"],
                              figure_rows=len(dec_rows), reference_tips=dict(n_cl))
            log(f"{tree}: Decleyre clades for reference tips: {dict(n_cl)}")
        header = {r["tip"]: r["fasta_header"] for r in rows if r["tree"] == tree and r["fasta_header"]}
        with open(os.path.join(ref_dir, f"{tree}.faa"), "w") as f:
            for t in tips:
                if t in seqs:
                    f.write(f">{header[t]}\n" + "\n".join(seqs[t][k:k + 60] for k in range(0, len(seqs[t]), 60)) + "\n")
        st = collections.Counter(r["status"].split(":")[0].split(" (")[0] for r in rows if r["tree"] == tree and r["tip_class"] == "reference")
        extra = dict(same_strain=same_info) if deferred and tree == "nirK" and os.path.exists(SAME_STRAIN) else {}
        if tree == "nirK":
            extra["clades"] = clade_info
        info_trees[tree] = dict(**extra, dataset=ds, file=fn, url=f"{BASE}/{fn}", sha256=sha256(data), n_tips=len(tips),
                                n_soil=sum(1 for t in tips if classes[t][0] == "soil"),
                                n_fragment=sum(1 for t in tips if classes[t][0] == "fragment"),
                                n_reference=len(refs), n_resolved=len(seqs), status=dict(st),
                                refs=dict(path=os.path.relpath(os.path.join(ref_dir, f"{tree}.faa"), HERE),
                                          sha256=sha256(open(os.path.join(ref_dir, f"{tree}.faa"), "rb").read())))
        log(f"{tree}: {len(seqs)} of {len(refs)} reference sequences; {dict(st)}")

    rel_dir = os.path.join(HERE, "releases", RELEASE)
    os.makedirs(rel_dir, exist_ok=True)
    tsv, rj = os.path.join(rel_dir, "tips.tsv"), os.path.join(rel_dir, "release.json")
    if os.path.exists(tsv) and os.path.exists(rj):     # keep trees not redone in this run
        old_rows = [r for r in csv.DictReader(open(tsv), delimiter="\t") if r["tree"] not in trees and r["tree"] in TREES]
        old_info = {k: v for k, v in json.load(open(rj))["trees"].items() if k not in trees and k in TREES}
        rows = old_rows + rows
        info_trees = {**old_info, **info_trees}
    order = list(TREES)
    rows.sort(key=lambda r: order.index(r["tree"]))
    info_trees = {k: info_trees[k] for k in order if k in info_trees}
    with open(os.path.join(rel_dir, "tips.tsv"), "w", newline="") as f:
        cols = list(dict.fromkeys(k for r in rows for k in r))
        w = csv.DictWriter(f, cols, delimiter="\t", lineterminator="\n", restval="")
        w.writeheader()
        w.writerows(rows)
    info = dict(release=RELEASE, imported_at=datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds"),
                paper=dict(doi=DOI, citation="Diamond S et al. (2019) Nat Microbiol 4:1356-1367", license="CC-BY 4.0"),
                trees=info_trees, soil_tip_pattern=SOIL.pattern,
                img=[dict(path=os.path.relpath(x, HERE), sha256=sha256(open(x, "rb").read()), source=src)
                     for x, src in ((img_faa, "JGI Data Portal (img_genes.py)"), (img_manual, "manual IMG/M export"))
                     if os.path.exists(x)] or None,
                note="sequences are fetched from NCBI/RCSB (and IMG genes from the JGI Data Portal, see img_genes.py) "
                     "at import time; protein ids and md5s are in tips.tsv")
    with open(os.path.join(rel_dir, "release.json"), "w") as f:
        json.dump(info, f, indent=2)
        f.write("\n")
    n_ref = sum(v["n_reference"] for v in info_trees.values())
    n_ok = sum(v["n_resolved"] for v in info_trees.values())
    kept = [r for r in prior if r["release"] != RELEASE]
    with open(versions_path, "w", newline="") as f:
        w = csv.DictWriter(f, VERSIONS_COLS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(kept)
        w.writerow(dict(release=RELEASE, imported_at=info["imported_at"], doi=DOI,
                        n_tips=sum(v["n_tips"] for v in info_trees.values()), n_reference=n_ref, n_resolved=n_ok,
                        n_unresolved=n_ref - n_ok, trees_sha256=";".join(f"{k}:{v['sha256'][:12]}" for k, v in info_trees.items()),
                        refs_sha256=";".join(f"{k}:{v['refs']['sha256'][:12]}" for k, v in info_trees.items())))
    log(f"release {RELEASE}: {n_ok} of {n_ref} reference sequences")


if __name__ == "__main__":
    main()
