"""Shared helpers for the clinical benchmark scripts: Swiss-Prot, SNV -> protein mapping, a3m and AFDB checks."""
import bisect
import gzip
import re
import urllib.request
from pathlib import Path

import numpy as np
import polars as pl

MAX_LEN = 2700  # longest protein with a single full-length AlphaFold DB model
HG19_TO_HG38_CHAIN_URL = "https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/hg19ToHg38.over.chain.gz"
_COMP = str.maketrans("ACGTacgt", "TGCAtgca")
AA3 = {"ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H",
       "ILE": "I", "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
       "TYR": "Y", "VAL": "V"}


def read_sprot(path):
    """Swiss-Prot human flat file: accession -> dict(entry_name, gene, pfam_ids, sequence)."""
    out, rec = {}, None
    with gzip.open(path, "rt") as f:
        for line in f:
            tag = line[:2]
            if tag == "ID":
                rec = dict(entry_name=line.split()[1], acc=None, gene=None, pfam_ids=[], seq=[], in_seq=False)
            elif tag == "AC" and rec["acc"] is None:
                rec["acc"] = line[5:].split(";")[0].strip()
            elif tag == "GN" and rec["gene"] is None and (g := re.search(r"Name=([^;{ ]+)", line)):
                rec["gene"] = g[1]
            elif tag == "DR" and line[5:].startswith("Pfam;"):
                rec["pfam_ids"].append(line[5:].split(";")[1].strip())
            elif tag == "SQ":
                rec["in_seq"] = True
            elif tag == "//":
                out[rec["acc"]] = dict(entry_name=rec["entry_name"], gene=rec["gene"], pfam_ids=rec["pfam_ids"],
                                       sequence="".join(rec["seq"]))
            elif rec is not None and rec["in_seq"]:
                rec["seq"].append(line.replace(" ", "").strip())
    return out


def snv_to_protein(index, variant_ids, sp):
    """SNV ids (chrom-pos-ref-alt, no 'chr') -> DataFrame(variant_id, uniprot_id, mutant): the protein change each
    SNV causes on a Swiss-Prot canonical protein, from the AlphaMissense SNV index (build_snv_index.py). Kept only
    when the wild-type residue is the Swiss-Prot one."""
    v = pl.DataFrame({"variant_id": sorted(set(variant_ids.dropna()))}).with_columns(
        pl.col("variant_id").str.split_exact("-", 3).struct.rename_fields(["chrom", "pos", "ref", "alt"]).alias("s")
    ).unnest("s").with_columns(pl.col("pos").cast(pl.Int64, strict=False))
    t = pl.scan_parquet(index).join(v.lazy(), on=["chrom", "pos", "ref", "alt"]).select(
        "variant_id", "uniprot_id", mutant="protein_variant").collect().to_pandas()
    t = t[t.uniprot_id.isin(sp)]
    ok = [sp[u]["sequence"][int(m[1:-1]) - 1:int(m[1:-1])] == m[0] for u, m in zip(t.uniprot_id, t.mutant)]
    return t[ok]


def mutate(wt, mutant):
    p = int(mutant[1:-1])
    assert wt[p - 1] == mutant[0] != mutant[-1], mutant
    return wt[:p - 1] + mutant[-1] + wt[p:]


def a3m_depth(path, wt):
    """Number of sequences of an a3m whose first record must be the wild type; None if it is not."""
    n, first = 0, []
    with open(path, "rb") as f:
        for line in f:
            if line.startswith(b">"):
                n += 1
            elif n == 1:
                first.append(line.strip().decode())
    return n if "".join(first) == wt else None


def afdb_models(u, wt, afdb):
    """AlphaFold DB v6 models of `u` as [(path, start, end, mean pLDDT)], checked against the wild type.
    Proteins up to 2,700 aa have one full-length model; longer ones come as 1,400-aa fragments, one every 200 aa."""
    files = sorted(afdb.glob(f"AF-{u}-F*-model_v6.pdb"), key=lambda p: int(re.search(r"-F(\d+)-", p.name)[1]))
    out = []
    for p in files:
        ca = [(AA3.get(x[17:20], "X"), float(x[60:66])) for x in open(p) if x.startswith("ATOM") and x[12:16] == " CA "]
        seq = "".join(a for a, _ in ca)
        start = 200 * (int(re.search(r"-F(\d+)-", p.name)[1]) - 1) + 1
        ref = wt[start - 1:start - 1 + len(seq)]
        if len(ref) != len(seq) or sum(a != b for a, b in zip(ref, seq)) > 0.01 * len(seq):
            return []                                              # model of another sequence version
        out.append((p, start, start + len(seq) - 1, round(float(np.mean([b for _, b in ca])), 2)))
    return out


def liftover_hg19_to_hg38(variant_ids, chain_path):
    """Lift 1-based GRCh37 SNV ids (chrom-pos-ref-alt) to GRCh38 using UCSC hg19ToHg38.over.chain.gz.

    Downloads the official UCSC chain file to `chain_path` if missing. Strand flips complement ref/alt.
    Returns a list of GRCh38 variant_id strings (or None if unmapped / ambiguously mapped).
    """
    chain_path = Path(chain_path)
    if not chain_path.exists():
        chain_path.parent.mkdir(parents=True, exist_ok=True)
        tmp = chain_path.with_suffix(chain_path.suffix + ".part")
        urllib.request.urlretrieve(HG19_TO_HG38_CHAIN_URL, tmp)
        tmp.rename(chain_path)

    # Parse chain blocks only for chromosomes present in our queries
    parsed = []
    need_chroms = set()
    for v in variant_ids:
        parts = str(v).split("-") if v is not None else []
        if len(parts) == 4:
            c, p, ref, alt = parts[0].removeprefix("chr"), int(parts[1]), parts[2].upper(), parts[3].upper()
            tc = "chrM" if c in ("MT", "M") else f"chr{c}"
            need_chroms.add(tc)
            parsed.append((tc, p - 1, ref, alt))  # 0-based target coordinate
        else:
            parsed.append(None)

    # tName -> list of (tStart, tEnd, score, qName, qSize, qStrand, qStart)
    chains = {c: [] for c in need_chroms}
    with gzip.open(chain_path, "rt") as fh:
        cur = None
        for line in fh:
            if not line.strip() or line.startswith("#"):
                continue
            if line.startswith("chain "):
                f = line.split()
                t_name = f[2]
                if t_name in chains:
                    # score, tName, tSize, tStrand, tStart, tEnd, qName, qSize, qStrand, qStart, qEnd, id
                    cur = [int(f[1]), t_name, int(f[5]), f[7], int(f[8]), f[9], int(f[10])]
                else:
                    cur = None
            elif cur is not None:
                nums = line.split()
                size = int(nums[0])
                score, t_name, t_pos, q_name, q_size, q_strand, q_pos = cur
                chains[t_name].append((t_pos, t_pos + size, score, q_name, q_size, q_strand, q_pos))
                if len(nums) == 3:
                    cur[2] = t_pos + size + int(nums[1])
                    cur[6] = q_pos + size + int(nums[2])
                else:
                    cur = None

    # Sort intervals per chromosome and precompute prefix max end for fast lookup
    index = {}
    for c, ivs in chains.items():
        ivs.sort(key=lambda x: x[0])
        starts = [x[0] for x in ivs]
        max_ends = []
        m = 0
        for x in ivs:
            if x[1] > m:
                m = x[1]
            max_ends.append(m)
        index[c] = (ivs, starts, max_ends)

    out = []
    for item in parsed:
        if item is None:
            out.append(None)
            continue
        tc, pos0, ref, alt = item
        ivs, starts, max_ends = index[tc]
        hi = bisect.bisect_right(starts, pos0) - 1
        hits = []
        i = hi
        while i >= 0 and max_ends[i] > pos0:
            t_start, t_end, score, q_name, q_size, q_strand, q_pos = ivs[i]
            if t_start <= pos0 < t_end:
                off = pos0 - t_start
                if q_strand == "+":
                    q0, r38, a38 = q_pos + off, ref, alt
                else:
                    q0 = q_size - 1 - (q_pos + off)
                    r38, a38 = ref.translate(_COMP), alt.translate(_COMP)
                hits.append((score, q_name, q0, r38, a38))
            i -= 1
        if not hits:
            out.append(None)
            continue
        best_score = max(h[0] for h in hits)
        best = [h for h in hits if h[0] == best_score]
        if len(best) != 1:
            out.append(None)
            continue
        _, q_name, q0, r38, a38 = best[0]
        c38 = "MT" if q_name == "chrM" else q_name.removeprefix("chr")
        out.append(f"{c38}-{q0 + 1}-{r38}-{a38}")
    return out
