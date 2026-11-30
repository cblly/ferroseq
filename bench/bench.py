"""Benchmark ferroseq against the usual Python alternatives.

Usage:  python bench/bench.py [n_reads]   (default 500_000 reads x 150 bp)
Set POLARS_MAX_THREADS=1 to measure single-thread kernel speed.
"""

from __future__ import annotations

import os
import platform
import re
import sys
import time
from collections.abc import Callable
from pathlib import Path

import numpy as np
import pandas as pd
import polars as pl
from Bio.Seq import Seq
from Bio.SeqIO.QualityIO import FastqGeneralIterator
from Bio.SeqUtils import gc_fraction

import ferroseq as fs

N = int(sys.argv[1]) if len(sys.argv) > 1 else 500_000
L = 150
rng = np.random.default_rng(0)


def make_reads(n: int, length: int) -> tuple[list[str], list[str]]:
    bases = np.frombuffer(b"ACGT", dtype=np.uint8)[rng.integers(0, 4, (n, length))]
    bases[rng.random((n, length)) < 0.005] = ord("N")
    quals = (rng.integers(2, 42, (n, length)) + 33).astype(np.uint8)
    to_str = lambda a: a.view(f"S{length}").ravel().astype(str).tolist()  # noqa: E731
    return to_str(bases), to_str(quals)


def timeit(fn: Callable[[], object], repeat: int = 3) -> float:
    best = float("inf")
    for _ in range(repeat):
        t0 = time.perf_counter()
        fn()
        best = min(best, time.perf_counter() - t0)
    return best


rows: list[tuple[str, str, float]] = []


def bench(task: str, impl: str, fn: Callable[[], object], repeat: int = 3) -> None:
    t = timeit(fn, repeat)
    rows.append((task, impl, t))
    print(f"{task:<28} {impl:<44} {t:8.3f} s", flush=True)


print(f"generating {N:,} reads x {L} bp ...", flush=True)
seqs, quals = make_reads(N, L)
df = pl.DataFrame({"sequence": seqs, "quality": quals})
pdf = df.to_pandas()
seq = pl.col("sequence")

# --- GC content ---------------------------------------------------------------------------------
bench("GC content", "ferroseq (Polars expr)", lambda: df.select(seq.seq.gc_content()))
bench(
    "GC content",
    "Polars built-ins (str.count_matches)",
    lambda: df.select(seq.str.count_matches("[GCSgcs]") / seq.str.count_matches("[ACGTUWSacgtuws]")),
)
bench("GC content", "pandas .str.count", lambda: pdf["sequence"].str.count("[GCSgcs]") / pdf["sequence"].str.count("[ACGTUWSacgtuws]"), 1)
bench("GC content", "Biopython gc_fraction loop", lambda: [gc_fraction(s) for s in seqs], 1)

# --- reverse complement -------------------------------------------------------------------------
TAB = str.maketrans("ACGTNacgtn", "TGCANtgcan")
bench("Reverse complement", "ferroseq (Polars expr)", lambda: df.select(seq.seq.reverse_complement()))
bench(
    "Reverse complement",
    "Polars built-ins (reverse + replace_many)",
    lambda: df.select(seq.str.reverse().str.replace_many(list("ACGTN"), list("TGCAN"))),
)
bench("Reverse complement", "Python str.translate()[::-1] loop", lambda: [s.translate(TAB)[::-1] for s in seqs], 1)
bench("Reverse complement", "Biopython Seq.reverse_complement loop", lambda: [str(Seq(s).reverse_complement()) for s in seqs], 1)

# --- translation --------------------------------------------------------------------------------
bench("Translate (table 1)", "ferroseq (Polars expr)", lambda: df.select(seq.seq.translate()))
bench("Translate (table 1)", "Biopython Seq.translate loop", lambda: [str(Seq(s).translate()) for s in seqs], 1)

# --- motif search -------------------------------------------------------------------------------
bench("IUPAC motif count RGATCY", "ferroseq (Polars expr)", lambda: df.select(seq.seq.count_motif("RGATCY")))
bench("IUPAC motif count RGATCY", "Polars built-ins (regex [AG]GATC[CT])", lambda: df.select(seq.str.count_matches("[AG]GATC[CT]")))
rx = re.compile("(?=[AG]GATC[CT])")
bench("IUPAC motif count RGATCY", "Python re loop", lambda: [len(rx.findall(s)) for s in seqs], 1)

# --- quality: expected errors -------------------------------------------------------------------
qcol = pl.col("quality")
bench("Expected errors (FASTQ)", "ferroseq (Polars expr)", lambda: df.select(qcol.seq.expected_errors()))
PERR = 10 ** (-(np.arange(256) - 33).clip(0) / 10)


def numpy_ee() -> np.ndarray:
    flat = np.frombuffer("".join(quals).encode(), dtype=np.uint8)
    starts = np.arange(0, len(flat), L)
    return np.add.reduceat(PERR[flat], starts)


bench("Expected errors (FASTQ)", "NumPy (join + reduceat)", numpy_ee)
bench("Expected errors (FASTQ)", "Python loop", lambda: [sum(10 ** (-(ord(c) - 33) / 10) for c in q) for q in quals], 1)

# --- FASTQ parsing ------------------------------------------------------------------------------
data = Path(__file__).parent / "data"
data.mkdir(exist_ok=True)
fq = data / "reads.fastq"
fs.write_fastq(df.with_columns(id=pl.format("read{}", pl.int_range(pl.len())), description=pl.lit(None, pl.String)), fq)
bench("Read FASTQ -> DataFrame", "ferroseq.read_fastq", lambda: fs.read_fastq(fq))


def bio_fastq() -> pd.DataFrame:
    with open(fq) as fh:
        recs = list(FastqGeneralIterator(fh))
    return pd.DataFrame(recs, columns=["id", "sequence", "quality"])


bench("Read FASTQ -> DataFrame", "Biopython FastqGeneralIterator -> pandas", bio_fastq, 1)

# --- report -------------------------------------------------------------------------------------
out = pl.DataFrame(rows, schema=["task", "implementation", "seconds"], orient="row")
out = out.with_columns(
    speedup_vs_ferroseq=(pl.col("seconds") / pl.col("seconds").filter(pl.col("implementation").str.starts_with("ferroseq")).first()).over("task")
)
threads = os.environ.get("POLARS_MAX_THREADS", str(os.cpu_count()))
header = f"{N:,} reads x {L} bp | {platform.processor() or platform.machine()} | {os.cpu_count()} CPUs | POLARS_MAX_THREADS={threads} | Python {platform.python_version()} | polars {pl.__version__}"
md = ["", header, "", "| Task | Implementation | Time (s) | ferroseq is N x faster |", "|---|---|---:|---:|"]
for t, i, s, x in out.iter_rows():
    md.append(f"| {t} | {i} | {s:.3f} | {'—' if i.startswith('ferroseq') else f'{x:.1f}x'} |")
print("\n".join(md))
(Path(__file__).parent / f"results_threads{threads}.md").write_text("\n".join(md) + "\n")
fq.unlink()
