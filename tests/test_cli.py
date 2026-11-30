"""End-to-end tests of the `ferroseq` command line (run as `python -m ferroseq`)."""

import gzip
import subprocess
import sys

import polars as pl
import pytest

import ferroseq as fs

CLI = [sys.executable, "-m", "ferroseq"]


def run(*args, input=None, check=True):
    return subprocess.run([*CLI, *map(str, args)], input=input, capture_output=True, check=check)


@pytest.fixture
def reads(tmp_path):
    df = pl.DataFrame(
        {
            "id": ["r1", "r2", "r3", "keep_me"],
            "description": ["lane1", None, None, "x"],
            "sequence": ["ACGTGAATTCAA", "TTTTTTTTTT", "GGGCCCNNNNNN", "GAATACAAAA"],
            "quality": ["IIIIIIIIII##", "##########", "IIIIIIIIIIII", "IIIIIIIIII"],
        }
    )
    p = tmp_path / "r.fq"
    fs.write_fastq(df, p)
    return p, df


def ids(fastx_bytes):
    return fs.read_fastx(fastx_bytes)["id"].to_list() if fastx_bytes else []


def test_version_and_help():
    assert run("--version").stdout.decode().startswith("ferroseq ")
    assert b"stats" in run("--help").stdout


def test_stats_matches_python(reads):
    p, _ = reads
    out = run("stats", "-T", p).stdout.decode().splitlines()
    assert out[0].split("\t")[:4] == ["file", "format", "type", "num_seqs"]
    assert out[1].split("\t")[3] == "4"
    pretty = run("stats", "--seqkit-names", p).stdout.decode()
    assert "Q20(%)" in pretty and "N50" in pretty
    # stdin
    assert run("stats", "-T", input=p.read_bytes()).stdout.decode().splitlines()[1].split("\t")[0] == "-"


def test_grep(reads):
    p, _ = reads
    assert ids(run("grep", "-s", "GAATTC", p).stdout) == ["r1"]
    assert ids(run("grep", "-s", "GAATTC", "-m", "1", p).stdout) == ["r1", "keep_me"]
    assert ids(run("grep", "-s", "AAAAAAAAAA", "-B", p).stdout) == ["r2"]  # found on the reverse strand
    assert ids(run("grep", "-r", "^keep", p).stdout) == ["keep_me"]
    assert ids(run("grep", "-r", "^keep", "-v", p).stdout) == ["r1", "r2", "r3"]
    err = run("grep", p, check=False)
    assert err.returncode == 2 and b"error" in err.stderr


def test_filter_trim_convert(reads, tmp_path):
    p, df = reads
    assert ids(run("filter", "--max-ee", "1", p).stdout) == ["r3", "keep_me"]
    assert ids(run("filter", "--max-n-frac", "0.2", p).stdout) == ["r1", "r2", "keep_me"]
    trimmed = fs.read_fastq(run("trim", "-q", "20", p).stdout)
    assert trimmed["sequence"].to_list() == ["ACGTGAATTC", "GGGCCCNNNNNN", "GAATACAAAA"]  # r2 trimmed to nothing
    out = tmp_path / "o.fa.gz"
    run("convert", p, "-o", out)
    with gzip.open(out, "rt") as fh:
        assert fh.read().startswith(">r1 lane1\n")
    back = fs.read_fasta(out)
    assert back["sequence"].equals(df["sequence"]) and "quality" not in back.columns
    # FASTA -> FASTQ is impossible
    bad = run("convert", out, "--to", "fastq", check=False)
    assert bad.returncode == 2


def test_fasta_input_rejected_for_quality_commands(reads, tmp_path):
    p, _ = reads
    fa = tmp_path / "x.fa"
    run("convert", p, "-o", fa)
    r = run("trim", fa, check=False)
    assert r.returncode == 2 and b"FASTQ" in r.stderr


def test_fx2tab(reads):
    p, _ = reads
    lines = run("fx2tab", "-l", "-g", "-q", "-Q", "-H", p).stdout.decode().splitlines()
    assert lines[0].split("\t") == ["id", "sequence", "length", "gc", "avg_qual"]
    assert lines[1].split("\t")[:3] == ["r1", "ACGTGAATTCAA", "12"]


def test_pipes_and_broken_pipe(reads):
    p, _ = reads
    a = subprocess.run([*CLI, "convert", str(p)], capture_output=True, check=True).stdout
    b = run("grep", "-s", "A", input=a).stdout  # stdin -> stdout
    assert ids(b) == ["r1", "keep_me"]  # sequences containing an A
    # a closed downstream pipe must not produce a traceback
    big = b"".join(b"@r%d\nACGT\n+\nIIII\n" % i for i in range(200_000))
    cmd = f"{sys.executable} -m ferroseq convert - | head -n 2"
    res = subprocess.run(cmd, shell=True, input=big, capture_output=True)
    assert res.returncode == 0 and b"Traceback" not in res.stderr
    assert res.stdout.decode().splitlines() == ["@r0", "ACGT"]
