#!/usr/bin/env python3
"""Per-genome union bp of EDTA TEs and Helixer genes from data_bundles_annotations.tar.gz, streamed.
Same rules as KPLEXITY analysis/scripts/zenodo_annotations.py (te_class, PARTS, NON_TE, union of 1-based closed
intervals). Writes <out>/per_genome.tsv and <out>/per_chrom.tsv (feature counts and union bp per sequence).
usage: python3 -I bundle_union.py ARCHIVE OUTDIR [workers]"""
import io, subprocess, sys, tarfile, threading, hashlib
from multiprocessing import Pool
import numpy as np, pandas as pd

PARTS = {"repeat_region", "long_terminal_repeat", "target_site_duplication"}
NON_TE = {"rRNA_gene", "snRNA", "satellite_DNA", "low_complexity", "tRNA", "simple_repeat"}

def is_nonte(t): return t in NON_TE

def union_bp(seq, s, e):
    if len(s) == 0: return 0
    d = pd.DataFrame({"q": seq, "s": s - 1, "e": e}).sort_values(["q", "s"])
    tot = 0
    for _, g in d.groupby("q", sort=False):
        st, en = g.s.values, g.e.values
        run_end = np.maximum.accumulate(en)
        new = np.r_[True, st[1:] > run_end[:-1]]
        idx = np.flatnonzero(new)
        ends = np.r_[run_end[idx[1:] - 1], run_end[-1]]
        tot += int((ends - st[idx]).sum())
    return tot

def ub(x): return union_bp(x.q.astype(str).values, x.s.values, x.e.values)

def read_gff(b):
    return pd.read_csv(io.BytesIO(b), sep="\t", comment="#", header=None, usecols=[0, 2, 3, 4, 8],
                       names=["q", "t", "s", "e", "a"], dtype={0: str, 2: str, 8: str}, quoting=3)

def pick(files, suffix): return next(((k, v) for k, v in files.items() if k.endswith(suffix)), (None, None))

def one(job):
    bundle, files = job
    asm = bundle[:-3] if bundle.endswith(".fa") else bundle
    r = {"bundle": bundle, "asm": asm}; chrom = []
    k, fai = pick(files, ".fai")
    if fai is not None:
        f = pd.read_csv(io.BytesIO(fai), sep="\t", header=None, usecols=[0, 1], names=["q", "len"], dtype={0: str})
        r["n_seq"], r["fai_bp"] = len(f), int(f.len.sum())
        lens = dict(zip(f.q, f.len))
    else: lens = {}
    k, e = pick(files, "_edta_filtered.gff")
    if e is not None:
        r["edta_md5"] = hashlib.md5(e).hexdigest()
        g = read_gff(e)
        r["gff_format"] = "upper" if g.a.str.contains("Method=", regex=False).any() else "lower"
        r["te_n"] = len(g); r["te_bp_sum"] = int((g.e - g.s + 1).sum())
        non = g.t.isin(NON_TE); r["nonTE_bp"] = ub(g[non]); g = g[~non]
        r["te_bp"] = ub(g)
        for q, gq in g.groupby("q"): chrom.append({"asm": asm, "q": q, "kind": "te", "n": len(gq), "bp": ub(gq)})
    k, hx = pick(files, "_helixer_filtered.gff")
    if hx is not None:
        r["helixer_md5"] = hashlib.md5(hx).hexdigest()
        g = read_gff(hx); g = g[g.t == "gene"]
        r["gene_n"] = len(g); r["gene_bp"] = ub(g)
        for q, gq in g.groupby("q"): chrom.append({"asm": asm, "q": q, "kind": "gene", "n": len(gq), "bp": ub(gq)})
    for c in chrom: c["len"] = lens.get(c["q"])
    r["files"] = ",".join(sorted(x.split("/")[-1] for x in files))
    return r, chrom

def bundles(archive):
    gz = subprocess.Popen(["gzip", "-dc", archive], stdout=subprocess.PIPE)
    cur, files, seen = None, {}, set()
    with tarfile.open(fileobj=gz.stdout, mode="r|") as tf:
        for m in tf:
            if not m.isfile() or not (m.name.endswith(".gff") or m.name.endswith(".fai")): continue
            parts = m.name.split("/")
            b = parts[1] if len(parts) > 2 else parts[0]
            if b != cur:
                if cur is not None: yield cur, files
                if b in seen: print(f"warning: {b} not contiguous", file=sys.stderr)
                seen.add(b); cur, files = b, {}
            files[m.name] = tf.extractfile(m).read()
    if cur is not None: yield cur, files
    if gz.wait() != 0: raise SystemExit("gzip failed")

def bounded(it, sem):
    for x in it: sem.acquire(); yield x

if __name__ == "__main__":
    archive, out = sys.argv[1], sys.argv[2]; nw = int(sys.argv[3]) if len(sys.argv) > 3 else 8
    rows, chroms = [], []
    sem = threading.BoundedSemaphore(nw + 2)
    with Pool(nw, maxtasksperchild=20) as pool:
        for i, (r, c) in enumerate(pool.imap_unordered(one, bounded(bundles(archive), sem), chunksize=1), 1):
            sem.release(); rows.append(r); chroms += c
            if i % 25 == 0: print(f"{i} genomes", file=sys.stderr, flush=True)
    pd.DataFrame(rows).sort_values("asm").to_csv(f"{out}/per_genome.tsv", sep="\t", index=False)
    pd.DataFrame(chroms).to_csv(f"{out}/per_chrom.tsv", sep="\t", index=False)
    print(f"{len(rows)} genomes", file=sys.stderr)
