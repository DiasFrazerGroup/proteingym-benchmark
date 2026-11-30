#!/usr/bin/env python3
# /// script
# requires-python = ">=3.10"
# dependencies = [
#   "numpy",
#   "pandas",
#   "pyBigWig",
# ]
# ///
"""Fetch and join standardised reference scores for the four clinical benchmarks.

Benchmarks: clinvar, denovo, gnomad, genebass.
Scores (all oriented so LOWER = MORE DAMAGING, matching zero-shot PLM convention):
  alphamissense   -AlphaMissense pathogenicity (Zenodo 8208688, hg38)
  popeve          popEVE v1.1 UKBB (data.evemodel.org; already lower = more damaging)
  cadd            -CADD v1.7 PHRED (kircherlab.bihealth.org, GRCh38)
  phylop_100way   -UCSC hg38 phyloP 100-way vertebrate conservation
  phylop_241way   -UCSC hg38 Zoonomia Cactus 241-way mammal conservation

Public online URLs are used by default (cached under --cache-dir). Local copies
can be supplied via CLI flags or environment variables:
  ALPHAMISSENSE_HG38, POPEVE_ZIP, SPROT_DAT, CADD_SNVS, PHYLOP_100WAY, PHYLOP_241WAY

Outputs one tidy indexed TSV per benchmark: <out>/<benchmark>_reference_scores.tsv
plus a coverage summary: <out>/reference_scores_coverage.tsv.

Example:
  uv run scripts/clinical/reference_scores.py \\
    --archives-dir /path/to/clinical_archives \\
    --index-dir datasets/clinical \\
    --out /path/to/output \\
    --cache-dir /path/to/score_cache
"""
from __future__ import annotations

import argparse
import gzip
import io
import os
import re
import subprocess
import sys
import tempfile
import urllib.request
import zipfile
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

TARGET = {
    "clinvar": "label",
    "denovo": "dnm_case",
    "gnomad": "log10_af",
    "genebass": "beta",
}

URLS = {
    "alphamissense": "https://zenodo.org/api/records/8208688/files/AlphaMissense_hg38.tsv.gz/content",
    "popeve": "https://data.evemodel.org/popeve/v1.1/downloads/popEVE_ukbb_20250312.zip",
    "sprot": "https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/taxonomic_divisions/uniprot_sprot_human.dat.gz",
    "cadd": "https://kircherlab.bihealth.org/download/CADD/v1.7/GRCh38/whole_genome_SNVs.tsv.gz",
    "cadd_tbi": "https://kircherlab.bihealth.org/download/CADD/v1.7/GRCh38/whole_genome_SNVs.tsv.gz.tbi",
    "phylop_100way": "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/phyloP100way/hg38.phyloP100way.bw",
    "phylop_241way": "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/cactus241way/cactus241way.phyloP.bw",
}

CACHE_NAMES = {
    "alphamissense": "AlphaMissense_hg38.tsv.gz",
    "popeve": "popEVE_ukbb_20250312.zip",
    "sprot": "uniprot_sprot_human.dat.gz",
    "cadd": "whole_genome_SNVs.tsv.gz",
    "cadd_tbi": "whole_genome_SNVs.tsv.gz.tbi",
    "phylop_100way": "hg38.phyloP100way.bw",
    "phylop_241way": "cactus241way.phyloP.bw",
}

SCORE_COLS = ["alphamissense", "popeve", "cadd", "phylop_100way", "phylop_241way"]
SNV_RE = re.compile(r"^(?:chr)?([0-9]{1,2}|X|Y|MT?)-(\d+)-([ACGT])-([ACGT])$", re.I)


# ---------------------------------------------------------------------------
# Download / path resolution
# ---------------------------------------------------------------------------
def download_file(url: str, dest: Path) -> Path:
    dest.parent.mkdir(parents=True, exist_ok=True)
    tmp = dest.with_suffix(dest.suffix + ".part")
    print(f"Downloading {url} -> {dest}", flush=True)
    curl = subprocess.run(["which", "curl"], capture_output=True, text=True)
    if curl.returncode == 0:
        subprocess.run(
            ["curl", "-fSL", "--retry", "5", "--retry-delay", "5", "-C", "-", "-o", str(tmp), url],
            check=True,
        )
    else:
        urllib.request.urlretrieve(url, tmp)
    tmp.rename(dest)
    return dest


def resolve_source(
    key: str,
    override: Path | None,
    env_var: str,
    cache_dir: Path,
    allow_download: bool,
) -> Path:
    if override is not None:
        if not override.exists():
            raise FileNotFoundError(f"Configured {key} path not found: {override}")
        return override
    env_val = os.environ.get(env_var)
    if env_val:
        p = Path(env_val)
        if not p.exists():
            raise FileNotFoundError(f"{env_var} path not found: {p}")
        return p
    cached = cache_dir / CACHE_NAMES[key]
    if cached.exists():
        return cached
    if not allow_download:
        raise FileNotFoundError(
            f"{key} not found at {cached} (and --no-download was set; pass --{key.replace('_', '-')}-path or set {env_var})"
        )
    return download_file(URLS[key], cached)


def resolve_cadd(override: Path | None, cache_dir: Path, allow_download: bool) -> Path:
    cadd = resolve_source("cadd", override, "CADD_SNVS", cache_dir, allow_download)
    tbi = Path(str(cadd) + ".tbi")
    if not tbi.exists():
        if override is not None or os.environ.get("CADD_SNVS"):
            raise FileNotFoundError(f"CADD tabix index not found: {tbi}")
        if not allow_download:
            raise FileNotFoundError(f"CADD tabix index not found: {tbi}")
        download_file(URLS["cadd_tbi"], tbi)
    return cadd


# ---------------------------------------------------------------------------
# Reading benchmark archives
# ---------------------------------------------------------------------------
def read_archive_assay_and_wt(archive_path: Path) -> tuple[pd.DataFrame, str]:
    with zipfile.ZipFile(archive_path) as outer, zipfile.ZipFile(io.BytesIO(outer.read("dataset.pgdata"))) as inner:
        names = inner.namelist()
        assay_name = next(n for n in names if n.startswith("assays/"))
        seq_name = next(n for n in names if n.startswith("sequences/"))
        assay = pd.read_csv(inner.open(assay_name), dtype={"mutant": str, "variant_id": str}, low_memory=False)
        wt = "".join(inner.read(seq_name).decode().splitlines()[1:]).strip()
    return assay, wt


def load_benchmark(
    benchmark: str,
    index_dir: Path,
    archives_dir: Path,
) -> tuple[pd.DataFrame, dict[str, str]]:
    """Return tidy variant table for one benchmark and {uniprot_id: wt_seq}."""
    target = TARGET[benchmark]
    idx = pd.read_csv(index_dir / benchmark / f"{benchmark}.csv")
    splits_dir = archives_dir / benchmark / "splits"
    frames = []
    wt_seqs: dict[str, str] = {}
    for row in idx.itertuples(index=False):
        arc_path = splits_dir / row.archive
        assay, wt = read_archive_assay_and_wt(arc_path)
        wt_seqs.setdefault(row.uniprot_id, wt)
        sub = pd.DataFrame({
            "dataset": row.dataset,
            "gene": row.gene,
            "uniprot_id": row.uniprot_id,
            "mutant": assay["mutant"].astype(str),
            "variant_id": assay["variant_id"].fillna("").astype(str),
            target: assay[target],
        })
        frames.append(sub)
    df = pd.concat(frames, ignore_index=True)
    df.insert(0, "row_idx", np.arange(len(df), dtype=np.int64))
    return df, wt_seqs


def explode_snvs(df: pd.DataFrame) -> pd.DataFrame:
    """Explode ';'-joined GRCh38 variant_id into individual SNV rows linked to row_idx."""
    records = []
    for row_idx, uid, mut, vids in zip(df["row_idx"], df["uniprot_id"], df["mutant"], df["variant_id"]):
        wt_aa, mt_aa = mut[0], mut[-1]
        for v in str(vids).split(";"):
            m = SNV_RE.match(v.strip())
            if m:
                chrom, pos, ref, alt = m.group(1), int(m.group(2)), m.group(3).upper(), m.group(4).upper()
                if chrom == "M":
                    chrom = "MT"
                records.append((row_idx, uid, wt_aa, mt_aa, chrom, pos, ref, alt))
    return pd.DataFrame(
        records,
        columns=["row_idx", "uniprot_id", "wt_aa", "mt_aa", "chrom", "pos", "ref", "alt"],
    )


# ---------------------------------------------------------------------------
# 1. AlphaMissense (hg38 TSV, streamed once)
# ---------------------------------------------------------------------------
def score_alphamissense(snv_df: pd.DataFrame, am_path: Path) -> pd.Series:
    """Return -am_pathogenicity indexed by row_idx (averaged across multi-SNV rows)."""
    needed_pos: dict[str, set[int]] = {}
    for chrom, grp in snv_df.groupby("chrom", sort=False):
        needed_pos[chrom] = set(grp["pos"].tolist())
    needed_keys = set(zip(snv_df["chrom"], snv_df["pos"], snv_df["ref"], snv_df["alt"]))

    # Collect matching rows: (chrom, pos, ref, alt, uniprot_id, wt_aa, mt_aa) -> am_pathogenicity
    exact_uid: dict[tuple[str, int, str, str, str, str, str], float] = {}
    by_aa: dict[tuple[str, int, str, str, str, str], list[float]] = {}

    print(f"Scanning AlphaMissense ({am_path.name}) for {len(needed_keys):,} unique SNVs...", flush=True)
    proc = subprocess.Popen(["gzip", "-dc", str(am_path)], stdout=subprocess.PIPE, text=True)
    assert proc.stdout is not None
    try:
        for line in proc.stdout:
            if not line or line[0] == "#":
                continue
            parts = line.rstrip("\n").split("\t")
            chrom = parts[0].removeprefix("chr")
            pos_set = needed_pos.get(chrom)
            if pos_set is None:
                continue
            pos = int(parts[1])
            if pos not in pos_set:
                continue
            key4 = (chrom, pos, parts[2], parts[3])
            if key4 not in needed_keys:
                continue
            uid = parts[5]
            pv = parts[7]
            if len(pv) < 3:
                continue
            score = float(parts[8])
            wt_aa, mt_aa = pv[0], pv[-1]
            exact_uid[(chrom, pos, parts[2], parts[3], uid, wt_aa, mt_aa)] = score
            by_aa.setdefault((chrom, pos, parts[2], parts[3], wt_aa, mt_aa), []).append(score)
    finally:
        proc.stdout.close()
        ret = proc.wait()
        if ret != 0:
            raise RuntimeError(f"gzip -dc failed on {am_path} with exit code {ret}")

    vals = []
    for r in snv_df.itertuples(index=False):
        s = exact_uid.get((r.chrom, r.pos, r.ref, r.alt, r.uniprot_id, r.wt_aa, r.mt_aa))
        if s is None:
            lst = by_aa.get((r.chrom, r.pos, r.ref, r.alt, r.wt_aa, r.mt_aa))
            s = float(np.mean(lst)) if lst else np.nan
        vals.append(-s if not np.isnan(s) else np.nan)

    tmp = pd.DataFrame({"row_idx": snv_df["row_idx"].to_numpy(), "val": vals})
    return tmp.groupby("row_idx")["val"].mean()


# ---------------------------------------------------------------------------
# 2. popEVE v1.1 UKBB (zip of per-NP_ CSVs, mapped via Swiss-Prot)
# ---------------------------------------------------------------------------
def parse_sprot_refseq(sprot_path: Path, target_uids: set[str]) -> dict[str, list[str]]:
    """Map UniProt accession -> ordered list of RefSeq NP_ accessions (canonical first)."""
    mapping: dict[str, list[str]] = {}
    cur_acs: list[str] = []
    cur_canon: list[str] = []
    cur_other: list[str] = []
    with gzip.open(sprot_path, "rt") as fh:
        for line in fh:
            if line.startswith("AC   "):
                cur_acs.extend(a.strip() for a in line[5:].split(";") if a.strip())
            elif line.startswith("DR   RefSeq;"):
                # Format: DR   RefSeq; NP_003395.1; NM_003404.5. [P31946-1]
                body = line[12:].strip()
                np_acc = body.split(";")[0].strip()
                if not np_acc.startswith("NP_"):
                    continue
                if "[" not in body or "-1]" in body:
                    cur_canon.append(np_acc)
                else:
                    cur_other.append(np_acc)
            elif line.startswith("//"):
                matched = [a for a in cur_acs if a in target_uids]
                if matched:
                    nps = list(dict.fromkeys(cur_canon + cur_other))
                    for a in matched:
                        mapping[a] = nps
                cur_acs, cur_canon, cur_other = [], [], []
    return mapping


def score_popeve(
    df: pd.DataFrame,
    wt_seqs: dict[str, str],
    popeve_zip: Path,
    sprot_path: Path,
) -> pd.Series:
    """Return popEVE score (already lower = more damaging) indexed by row_idx."""
    uids = set(df["uniprot_id"].unique())
    print(f"Mapping {len(uids):,} UniProt IDs to RefSeq NP_ via Swiss-Prot ({sprot_path.name})...", flush=True)
    uid_to_nps = parse_sprot_refseq(sprot_path, uids)

    scores: dict[int, float] = {}
    with zipfile.ZipFile(popeve_zip) as zf:
        exact_member: dict[str, str] = {}
        base_member: dict[str, str] = {}
        for name in zf.namelist():
            if not name.endswith(".csv"):
                continue
            stem = Path(name).stem  # e.g. NP_000005.3
            exact_member[stem] = name
            base_member.setdefault(stem.split(".")[0], name)

        for uid, grp in df.groupby("uniprot_id", sort=False):
            wt = wt_seqs.get(uid, "")
            cand_members: list[str] = []
            for np_acc in uid_to_nps.get(uid, []):
                m = exact_member.get(np_acc) or base_member.get(np_acc.split(".")[0])
                if m and m not in cand_members:
                    cand_members.append(m)
            if not cand_members:
                continue

            mut_set = set(grp["mutant"].tolist())
            chosen_table: dict[str, float] | None = None
            best_match_frac = -1.0

            for member in cand_members:
                # Read only mutant and popEVE columns
                with zf.open(member) as fh:
                    t = pd.read_csv(fh, usecols=["mutant", "popEVE"])
                # Verify wild-type residue agreement against archive wild-type sequence
                sub = t[t["mutant"].isin(mut_set)]
                if sub.empty:
                    continue
                if wt:
                    wt_ok = 0
                    for m_str in sub["mutant"]:
                        pos = int(m_str[1:-1])
                        if 1 <= pos <= len(wt) and wt[pos - 1] == m_str[0]:
                            wt_ok += 1
                    frac = wt_ok / len(sub)
                else:
                    frac = 1.0
                if frac > best_match_frac:
                    best_match_frac = frac
                    chosen_table = dict(zip(sub["mutant"], sub["popEVE"].astype(float)))
                if frac == 1.0:
                    break

            if chosen_table is None or best_match_frac < 0.9:
                continue
            for r_idx, mut in zip(grp["row_idx"], grp["mutant"]):
                val = chosen_table.get(mut)
                if val is not None and not np.isnan(val):
                    scores[int(r_idx)] = val

    return pd.Series(scores, dtype=float)


# ---------------------------------------------------------------------------
# 3. CADD v1.7 (GRCh38 bgzip + tabix)
# ---------------------------------------------------------------------------
def _merge_positions(pos: np.ndarray, gap: int = 200) -> list[tuple[int, int]]:
    pos = np.unique(pos)
    if len(pos) == 0:
        return []
    br = np.where(np.diff(pos) > gap)[0]
    return list(zip(pos[np.r_[0, br + 1]], pos[np.r_[br, len(pos) - 1]]))


def _tabix_cadd_chrom(args: tuple[str, str, np.ndarray, set[tuple[int, str, str]], str]) -> dict[tuple[str, int, str, str], float]:
    cadd_path, chrom, positions, want_triples, tabix_bin = args
    with tempfile.NamedTemporaryFile("w", suffix=".bed", delete=False) as fh:
        for a, b in _merge_positions(positions):
            fh.write(f"{chrom}\t{a - 1}\t{b}\n")
        bed_path = fh.name
    out: dict[tuple[str, int, str, str], float] = {}
    try:
        proc = subprocess.Popen(
            [tabix_bin, "-R", bed_path, cadd_path],
            stdout=subprocess.PIPE,
            text=True,
        )
        assert proc.stdout is not None
        for line in proc.stdout:
            parts = line.rstrip("\n").split("\t")
            pos = int(parts[1])
            triple = (pos, parts[2], parts[3])
            if triple in want_triples:
                out[(chrom, pos, parts[2], parts[3])] = float(parts[5])
        ret = proc.wait()
        if ret != 0:
            raise RuntimeError(f"tabix failed on chr {chrom} with exit code {ret}")
    finally:
        os.unlink(bed_path)
    return out


def score_cadd(snv_df: pd.DataFrame, cadd_path: Path, tabix_bin: str, workers: int) -> pd.Series:
    """Return -CADD_PHRED indexed by row_idx (averaged across multi-SNV rows)."""
    jobs = []
    for chrom, grp in snv_df.groupby("chrom", sort=False):
        want = set(zip(grp["pos"], grp["ref"], grp["alt"]))
        jobs.append((str(cadd_path), chrom, grp["pos"].to_numpy(), want, tabix_bin))

    print(f"Querying CADD v1.7 via tabix across {len(jobs)} chromosomes ({workers} workers)...", flush=True)
    lookup: dict[tuple[str, int, str, str], float] = {}
    with ProcessPoolExecutor(max_workers=min(workers, max(len(jobs), 1))) as ex:
        for chunk in ex.map(_tabix_cadd_chrom, jobs):
            lookup.update(chunk)

    vals = [
        -lookup[k] if (k := (r.chrom, r.pos, r.ref, r.alt)) in lookup else np.nan
        for r in snv_df.itertuples(index=False)
    ]
    tmp = pd.DataFrame({"row_idx": snv_df["row_idx"].to_numpy(), "val": vals})
    return tmp.groupby("row_idx")["val"].mean()


# ---------------------------------------------------------------------------
# 4. phyloP bigWig (100-way and 241-way)
# ---------------------------------------------------------------------------
def score_phylop(snv_df: pd.DataFrame, bw_path: Path, label: str) -> pd.Series:
    """Return -phyloP indexed by row_idx (averaged across multi-SNV rows)."""
    import pyBigWig  # imported lazily so --skip-phylop works without it

    print(f"Querying {label} ({bw_path.name})...", flush=True)
    bw = pyBigWig.open(str(bw_path))
    chrom_sizes = bw.chroms()
    pos_scores: dict[tuple[str, int], float] = {}

    for chrom, grp in snv_df.groupby("chrom", sort=False):
        bw_chrom = "chrM" if chrom in ("MT", "M") else f"chr{chrom}"
        if bw_chrom not in chrom_sizes:
            bw_chrom = chrom if chrom in chrom_sizes else ""
        if not bw_chrom:
            continue
        max_len = chrom_sizes[bw_chrom]
        for pos in np.unique(grp["pos"].to_numpy()):
            p = int(pos)
            if 1 <= p <= max_len:
                val = bw.values(bw_chrom, p - 1, p)[0]
                if val is not None and not np.isnan(val):
                    pos_scores[(chrom, p)] = -float(val)
    bw.close()

    vals = [pos_scores.get((r.chrom, r.pos), np.nan) for r in snv_df.itertuples(index=False)]
    tmp = pd.DataFrame({"row_idx": snv_df["row_idx"].to_numpy(), "val": vals})
    return tmp.groupby("row_idx")["val"].mean()


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("benchmarks", nargs="*", choices=list(TARGET),
                    help="Benchmarks to score (default: all four)")
    ap.add_argument("--archives-dir", type=Path, required=True,
                    help="Directory containing <benchmark>/splits/*.splits.pgdata")
    ap.add_argument("--index-dir", type=Path, default=Path("datasets/clinical"),
                    help="Directory containing <benchmark>/<benchmark>.csv (default: datasets/clinical)")
    ap.add_argument("--out", type=Path, required=True,
                    help="Output directory for <benchmark>_reference_scores.tsv")
    ap.add_argument("--cache-dir", type=Path, default=Path("reference_score_cache"),
                    help="Cache directory for downloaded public score files")
    ap.add_argument("--no-download", action="store_true",
                    help="Fail instead of downloading missing score files")
    ap.add_argument("--tabix", default="tabix", help="Path to tabix binary (default: tabix on PATH)")
    ap.add_argument("--workers", type=int, default=8, help="Parallel workers for CADD tabix queries")

    # Optional local overrides (also configurable via env vars)
    ap.add_argument("--alphamissense-path", type=Path, default=None, help="Local AlphaMissense_hg38.tsv.gz")
    ap.add_argument("--popeve-path", type=Path, default=None, help="Local popEVE_ukbb_20250312.zip")
    ap.add_argument("--sprot-path", type=Path, default=None, help="Local uniprot_sprot_human.dat.gz")
    ap.add_argument("--cadd-path", type=Path, default=None, help="Local CADD v1.7 whole_genome_SNVs.tsv.gz")
    ap.add_argument("--phylop-100way-path", type=Path, default=None, help="Local hg38.phyloP100way.bw")
    ap.add_argument("--phylop-241way-path", type=Path, default=None, help="Local cactus241way.phyloP.bw")
    args = ap.parse_args()
    benchmarks = args.benchmarks or list(TARGET)

    allow_dl = not args.no_download
    am_path = resolve_source("alphamissense", args.alphamissense_path, "ALPHAMISSENSE_HG38", args.cache_dir, allow_dl)
    popeve_path = resolve_source("popeve", args.popeve_path, "POPEVE_ZIP", args.cache_dir, allow_dl)
    sprot_path = resolve_source("sprot", args.sprot_path, "SPROT_DAT", args.cache_dir, allow_dl)
    cadd_path = resolve_cadd(args.cadd_path, args.cache_dir, allow_dl)
    phylop100_path = resolve_source("phylop_100way", args.phylop_100way_path, "PHYLOP_100WAY", args.cache_dir, allow_dl)
    phylop241_path = resolve_source("phylop_241way", args.phylop_241way_path, "PHYLOP_241WAY", args.cache_dir, allow_dl)

    # Load all requested benchmarks so large files (AlphaMissense, Swiss-Prot) are scanned only once.
    bm_tables: dict[str, pd.DataFrame] = {}
    all_wt_seqs: dict[str, str] = {}
    offset = 0
    for b in benchmarks:
        df, wts = load_benchmark(b, args.index_dir, args.archives_dir)
        df["row_idx"] = df["row_idx"] + offset
        offset += len(df)
        bm_tables[b] = df
        all_wt_seqs.update(wts)
        print(f"Loaded {b}: {len(df):,} variants across {df['dataset'].nunique()} archives", flush=True)

    combined = pd.concat(
        [df[["row_idx", "uniprot_id", "mutant", "variant_id"]] for df in bm_tables.values()],
        ignore_index=True,
    )
    snv_df = explode_snvs(combined)
    print(f"Total rows: {len(combined):,}, exploded GRCh38 SNVs: {len(snv_df):,}", flush=True)

    # Compute all five scores (lower = more damaging)
    s_am = score_alphamissense(snv_df, am_path)
    s_popeve = score_popeve(combined, all_wt_seqs, popeve_path, sprot_path)
    s_cadd = score_cadd(snv_df, cadd_path, args.tabix, args.workers)
    s_p100 = score_phylop(snv_df, phylop100_path, "phyloP 100-way")
    s_p241 = score_phylop(snv_df, phylop241_path, "phyloP 241-way")

    score_map = {
        "alphamissense": s_am,
        "popeve": s_popeve,
        "cadd": s_cadd,
        "phylop_100way": s_p100,
        "phylop_241way": s_p241,
    }

    args.out.mkdir(parents=True, exist_ok=True)
    cov_rows = []
    for b, df in bm_tables.items():
        out_df = df.copy()
        for col, ser in score_map.items():
            out_df[col] = out_df["row_idx"].map(ser)
        out_df = out_df.drop(columns=["row_idx"])
        out_path = args.out / f"{b}_reference_scores.tsv"
        out_df.to_csv(out_path, sep="\t", index=False, float_format="%.6g")
        cov = {"benchmark": b, "n_variants": len(out_df), "n_archives": int(out_df["dataset"].nunique())}
        for col in SCORE_COLS:
            cov[col] = round(float(out_df[col].notna().mean()), 4)
        cov_rows.append(cov)
        print(f"Wrote {out_path} ({len(out_df):,} rows)", flush=True)

    cov_df = pd.DataFrame(cov_rows)
    cov_df.to_csv(args.out / "reference_scores_coverage.tsv", sep="\t", index=False)
    print("\nCoverage summary:")
    print(cov_df.to_string(index=False))


if __name__ == "__main__":
    main()
