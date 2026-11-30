"""fs.stats must reproduce `seqkit stats -a` (run against the real seqkit when available)."""

import gzip
import os
import random
import shutil
import statistics
import subprocess

import polars as pl
import pytest

import ferroseq as fs
from ferroseq.stats import SEQKIT_NAMES, _n50, _quartiles

SEQKIT = os.environ.get("SEQKIT") or shutil.which("seqkit")
needs_seqkit = pytest.mark.skipif(SEQKIT is None, reason="seqkit not installed (set SEQKIT=/path/to/seqkit)")


def write_random(path, rng, fastq, n=None, alphabet="ACGTNacgtn-. ", same_len=False):
    n = rng.randint(1, 60) if n is None else n
    fixed = rng.randint(1, 80)
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "wt") as fh:
        for i in range(n):
            length = fixed if same_len else rng.choice([rng.randint(1, 30), rng.randint(1, 300), 7])
            s = "".join(rng.choice(alphabet) for _ in range(length))
            if fastq:
                q = "".join(chr(33 + rng.randint(0, 41)) for _ in range(length))
                fh.write(f"@r{i}\n{s}\n+\n{q}\n")
            else:
                fh.write(f">r{i} desc\n{s}\n")


def seqkit_stats(paths):
    out = subprocess.run([SEQKIT, "stats", "-a", "-T", *map(str, paths)], capture_output=True, text=True, check=True)
    lines = [line.split("\t") for line in out.stdout.strip().split("\n")]
    return [dict(zip(lines[0], row)) for row in lines[1:]]


_SK_VERSION = None


def _seqkit_version():
    global _SK_VERSION
    if _SK_VERSION is None:
        out = subprocess.run([SEQKIT, "version"], capture_output=True, text=True).stdout.strip()
        _SK_VERSION = tuple(int(x) for x in out.split("v")[-1].split(".")[:2])
    return _SK_VERSION


def assert_matches(ours: dict, theirs: dict):
    for ours_name, sk_name in SEQKIT_NAMES.items():
        a, b = ours[ours_name], theirs[sk_name]
        if ours_name == "n50_num" and _seqkit_version() < (2, 15):
            # seqkit < 2.15 counted distinct lengths, not records, for L50 (fixed upstream in 2.15).
            # ferroseq's L50 is checked against the definition in test_quartiles_and_n50_exact.
            continue
        if ours_name in ("file", "format", "type"):
            if ours_name != "file":
                assert str(a) == b, (ours_name, a, b)
            continue
        # seqkit's table printer sometimes drops decimals (12.5 -> "12", 57.58 -> "58")
        tol = 0.5 + 1e-9 if "." not in b else 0.006
        assert abs(float(a) - float(b)) <= tol, (ours_name, a, b)


@needs_seqkit
@pytest.mark.parametrize("trial", range(25))
def test_random_files_match_seqkit(tmp_path, trial):
    rng = random.Random(trial)
    fastq = trial % 2 == 0
    p = tmp_path / (f"x{trial}.fq" if fastq else f"x{trial}.fa")
    if trial % 5 == 0:
        p = p.with_name(p.name + ".gz")
    write_random(p, rng, fastq, same_len=(trial % 7 == 3))
    ours = fs.stats(p).row(0, named=True)
    assert_matches(ours, seqkit_stats([p])[0])


@needs_seqkit
def test_single_record_and_protein(tmp_path):
    one = tmp_path / "one.fa"
    one.write_text(">a\nACGTNNACGT\n")
    prot = tmp_path / "prot.fa"
    prot.write_text(">p1\nMKVLAAGIXXW\n>p2\nMEEKLL\n")
    for p in (one, prot):
        assert_matches(fs.stats(p).row(0, named=True), seqkit_stats([p])[0])


def test_empty_file(tmp_path):
    p = tmp_path / "empty.fa"
    p.write_bytes(b"")
    row = fs.stats(p).row(0, named=True)
    assert row["num_seqs"] == 0 and row["sum_len"] == 0 and row["n50"] == 0


def _seqkit_quartiles_reference(lengths):
    """Plain restatement of seqkit's quartiles: medians of the lower/upper halves."""
    s = sorted(lengths)
    c = len(s)
    med = statistics.median
    if c % 2 == 0:
        lower, upper = s[: c // 2], s[c // 2 :]
    else:
        lower, upper = s[: (c + 1) // 2], s[c // 2 :]
    return med(lower), med(s), med(upper)


def _n50_reference(lengths):
    s = sorted(lengths, reverse=True)
    total, acc = sum(s), 0
    for i, v in enumerate(s, 1):
        acc += v
        if acc >= total / 2:
            return v, i
    return 0, 0


@pytest.mark.parametrize("seed", range(200))
def test_quartiles_and_n50_exact(seed):
    rng = random.Random(seed)
    lengths = [rng.randint(1, 50) for _ in range(rng.randint(2, 40))]
    hist = sorted({v: lengths.count(v) for v in lengths}.items())
    if len(hist) > 1:
        assert _quartiles(hist, len(lengths)) == pytest.approx(_seqkit_quartiles_reference(lengths))
    assert _n50(hist, sum(lengths)) == _n50_reference(lengths)


def test_frames_bytes_and_multiple_inputs(tmp_path):
    rng = random.Random(7)
    p = tmp_path / "r.fq"
    write_random(p, rng, True, n=40, alphabet="ACGT")
    from_path = fs.stats(p).drop("file")
    from_bytes = fs.stats(p.read_bytes()).drop("file")
    from_frame = fs.stats(fs.read_fastq(p)).drop("file")
    from_lazy = fs.stats(fs.scan_fastq(p)).drop("file")
    assert from_path.equals(from_bytes) and from_path.equals(from_frame) and from_path.equals(from_lazy)
    two = fs.stats(p, p, basename=True)
    assert two["file"].to_list() == ["r.fq", "r.fq"] and two.height == 2
    assert dict(two.schema)["n50"] == pl.Int64
