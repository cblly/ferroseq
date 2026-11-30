"""Benchmark the ferroseq CLI against seqkit on the same files.

Usage: python bench/bench_cli.py [n_reads] [path/to/seqkit]
"""

from __future__ import annotations

import os
import platform
import shutil
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import polars as pl

import ferroseq as fs

N = int(sys.argv[1]) if len(sys.argv) > 1 else 500_000
SEQKIT = sys.argv[2] if len(sys.argv) > 2 else (os.environ.get("SEQKIT") or shutil.which("seqkit"))
L = 150
data = Path(__file__).parent / "data"
data.mkdir(exist_ok=True)

rng = np.random.default_rng(1)
bases = np.frombuffer(b"ACGT", dtype=np.uint8)[rng.integers(0, 4, (N, L))]
bases[rng.random((N, L)) < 0.005] = ord("N")
quals = (rng.integers(2, 42, (N, L)) + 33).astype(np.uint8)
to_str = lambda a: a.view(f"S{L}").ravel().astype(str).tolist()  # noqa: E731
df = pl.DataFrame({"id": [f"read{i}" for i in range(N)], "sequence": to_str(bases), "quality": to_str(quals)})
fq, fqgz = data / "reads.fq", data / "reads.fq.gz"
fs.write_fastq(df, fq)
fs.write_fastq(df, fqgz)
del df, bases, quals

FS = [sys.executable, "-m", "ferroseq"]
tasks = [
    ("stats -a (plain FASTQ)", [*FS, "stats", "-T", fq], [SEQKIT, "stats", "-a", "-T", fq]),
    ("stats -a (gzip FASTQ)", [*FS, "stats", "-T", fqgz], [SEQKIT, "stats", "-a", "-T", fqgz]),
    ("grep motif, both strands", [*FS, "grep", "-s", "GATTACA", "-B", fq, "-o", "/dev/null"],
     [SEQKIT, "grep", "-s", "-p", "GATTACA", fq, "-o", "/dev/null"]),
    ("grep motif, <=1 mismatch", [*FS, "grep", "-s", "GATTACA", "-B", "-m", "1", fq, "-o", "/dev/null"],
     [SEQKIT, "grep", "-s", "-p", "GATTACA", "-m", "1", fq, "-o", "/dev/null"]),
    ("FASTQ -> FASTA", [*FS, "convert", fq, "-o", "/dev/null", "--to", "fasta"], [SEQKIT, "fq2fa", fq, "-o", "/dev/null"]),
    ("quality filter (max EE 1)", [*FS, "filter", "--max-ee", "1", fq, "-o", "/dev/null"], None),
]


def best(cmd, repeat=3):
    t = float("inf")
    for _ in range(repeat):
        t0 = time.perf_counter()
        subprocess.run(list(map(str, cmd)), check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        t = min(t, time.perf_counter() - t0)
    return t


sk_ver = subprocess.run([SEQKIT, "version"], capture_output=True, text=True).stdout.strip() if SEQKIT else "n/a"
lines = [
    f"{N:,} reads x {L} bp FASTQ ({fq.stat().st_size / 1e6:.0f} MB plain) | {os.cpu_count()} CPUs | "
    f"ferroseq {fs.__version__} | {sk_ver} | Python {platform.python_version()} | best of 3, wall clock incl. startup",
    "",
    "| Task | ferroseq (s) | seqkit (s) | ratio |",
    "|---|---:|---:|---:|",
]
for name, ours, theirs in tasks:
    a = best(ours)
    b = best(theirs) if (theirs and SEQKIT) else None
    ratio = f"{b / a:.1f}x {'faster' if b > a else 'slower'}" if b else "—"
    lines.append(f"| {name} | {a:.2f} | {f'{b:.2f}' if b else '—'} | {ratio} |")
    print(lines[-1], flush=True)
(Path(__file__).parent / "results_cli.md").write_text("\n".join(lines) + "\n")
print("\n".join(lines))
for p in (fq, fqgz):
    p.unlink()
