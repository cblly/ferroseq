"""GeneFrame: lazy per-chromosome genomes, logged edits, labels, annotations, save/load, exports."""

import gzip
import json
import random

import polars as pl
import pytest

import ferroseq as fs
from ferroseq.geneframe import guess_role, read_gff
from ferroseq.geneframe._pieces import PieceTable

LABELS = dict(name="toy", species="Mus musculus", taxon_id=10090, assembly="toy1", created_by="lab")


def _genome(rng, n_chroms=3, length=500):
    return {f"chr{i + 1}": "".join(rng.choice("ACGT") for _ in range(length)) for i in range(n_chroms)}


def _write_fasta(path, seqs, width=60):
    with open(path, "w") as fh:
        for name, seq in seqs.items():
            fh.write(f">{name} test record\n")
            for i in range(0, len(seq), width):
                fh.write(seq[i : i + width] + "\n")


# ------------------------------------------------------------------ piece table
def test_piece_table_matches_naive_editing():
    rng = random.Random(1)
    ref = "".join(rng.choice("ACGT") for _ in range(2000))
    t, naive = PieceTable(ref.encode()), ref
    for _ in range(500):
        s = rng.randrange(0, len(naive) + 1)
        e = min(len(naive), s + rng.randrange(0, 20))
        alt = "".join(rng.choice("ACGT") for _ in range(rng.randrange(0, 20)))
        assert t.replace(s, e, alt.encode()) == naive[s:e].encode()
        naive = naive[:s] + alt + naive[e:]
        a = rng.randrange(0, len(naive) + 1)
        b = rng.randrange(a, len(naive) + 1)
        assert t.slice(a, b) == naive[a:b].encode()
    assert t.to_bytes() == naive.encode()


def test_reference_span_tracks_original_coordinates():
    t = PieceTable(b"AAAACCCCGGGGTTTT")
    t.replace(4, 8, b"")  # delete CCCC
    assert t.reference_span(4, 8) == (8, 12)  # GGGG sits at 8..12 in the reference
    t.replace(0, 0, b"NN")  # insert at start
    assert t.reference_span(6, 10) == (8, 12)
    assert t.reference_span(0, 2) is None  # inserted bases have no reference position
    assert t.reference_span(5, 7) is None  # crosses the deletion
    assert t.reference_point(2) == 0


# ------------------------------------------------------------------ building and labels
def test_from_sequences_any_number_of_chromosomes():
    rng = random.Random(2)
    for n in (2, 200):
        gf = fs.GeneFrame.from_sequences(_genome(rng, n, 50), **LABELS)
        assert len(gf) == n
        assert gf.chromosomes.height == n
        assert gf.total_length == 50 * n


def test_labels_validate_and_guess_roles():
    assert guess_role("chrM") == "mitochondrial"
    assert guess_role("MT") == "mitochondrial"
    assert guess_role("chrX") == "sex"
    assert guess_role("W") == "sex"
    assert guess_role("chr12") == "autosome"
    assert guess_role("chrIV") == "autosome"
    assert guess_role("chrUn_KI270302v1") == "unplaced"
    assert guess_role("chr1_KI270706v1_random") == "unlocalized"
    with pytest.raises(ValueError, match="species"):
        fs.GeneFrame(name="x", species="")
    with pytest.raises(ValueError, match="assembly_accession"):
        fs.GeneFrame(name="x", species="Mus musculus", assembly_accession="GRCm39")
    with pytest.raises(ValueError, match="role"):
        fs.GeneFrame.from_sequences({"chr1": "ACGT"}, chromosome_labels={"chr1": {"role": "banana"}}, **LABELS)
    gf = fs.GeneFrame.from_sequences({"chrM": "ACGT", "chrX": "AAAA"}, **LABELS)
    assert gf["chrM"].labels.topology == "circular"
    gf["chrX"].labels.copy_number = 1
    gf.labels.extra["facility"] = "B"
    gf.validate()
    gf["chrX"].labels.topology = "triangular"
    with pytest.raises(ValueError, match="topology"):
        gf.validate()


def test_aliases_resolve():
    gf = fs.GeneFrame.from_sequences(
        {"chr1": "ACGT"}, chromosome_labels={"chr1": {"aliases": ["1", "NC_000067.7"]}}, **LABELS
    )
    assert gf["1"] is gf["chr1"] is gf["NC_000067.7"]
    assert "1" in gf


# ------------------------------------------------------------------ edits
def test_edit_operations_and_log():
    gf = fs.GeneFrame.from_sequences({"chr1": "AAAACCCCGGGGTTTT"}, **LABELS)
    c = gf["chr1"]
    c.substitute(0, "T", expect="A", method="base editor", reason="test SNV")
    c.insert(4, "NN")
    c.delete(6, 10)  # removes CCCC
    c.invert(6, 10)  # GGGG -> CCCC
    c.replace(10, 12, "ACGTACGT")
    assert c.sequence == "TAAANNCCCCACGTACGTTT"
    log = gf.edits
    assert log["op"].to_list() == ["substitute", "insert", "delete", "invert", "replace"]
    assert log["length_change"].to_list() == [0, 2, -4, 0, 6]
    assert log["author"].to_list() == ["lab"] * 5
    assert log["ref_start"].to_list() == [0, 4, 4, 8, 12]
    assert log.row(0, named=True)["method"] == "base editor"
    with pytest.raises(ValueError, match="refused"):
        c.substitute(0, "G", expect="A")
    with pytest.raises(IndexError):
        c.delete(15, 99)
    with pytest.raises(ValueError, match="non-IUPAC"):
        c.insert(0, "ACXT")
    with pytest.raises(TypeError, match="unexpected edit label"):
        c.insert(0, "A", colour="red")


def test_undo_restores_reference():
    rng = random.Random(3)
    seqs = _genome(rng, 2, 300)
    gf = fs.GeneFrame.from_sequences(seqs, **LABELS)
    for _ in range(50):
        c = gf[rng.choice(gf.names)]
        s = rng.randrange(0, len(c) - 5)
        rng.choice([lambda: c.delete(s, s + 3), lambda: c.insert(s, "GATTACA"), lambda: c.invert(s, s + 5)])()
    assert gf.verify() == {"chr1": True, "chr2": True}
    gf.undo(50)
    assert {c.name: c.sequence for c in gf} == seqs
    assert gf.edits.height == 0


# ------------------------------------------------------------------ annotations follow edits
def _annotated():
    gf = fs.GeneFrame.from_sequences({"chr1": "A" * 100, "chr2": "C" * 50}, **LABELS)
    gf.add_features(
        pl.DataFrame(
            {
                "chrom": ["chr1", "chr1", "chr1", "chr2"],
                "start": [10, 40, 70, 5],
                "end": [20, 60, 80, 15],
                "strand": ["+", "-", "+", "+"],
                "type": ["gene"] * 4,
                "name": ["geneA", "geneB", "geneC", "geneD"],
            }
        )
    )
    return gf


def test_features_shift_and_status():
    gf = _annotated()
    gf["chr1"].insert(30, "GGGGG")  # before geneB and geneC
    gf["chr1"].delete(50, 55)  # inside geneB (now 45..65)
    gf.knockout("geneC")
    f = gf.features.sort("chrom", "start")
    rows = {r["name"]: r for r in f.iter_rows(named=True)}
    assert (rows["geneA"]["start"], rows["geneA"]["end"], rows["geneA"]["status"]) == (10, 20, "intact")
    assert (rows["geneB"]["start"], rows["geneB"]["end"], rows["geneB"]["status"]) == (45, 60, "edited")
    assert rows["geneC"]["status"] == "deleted"
    assert rows["geneD"]["status"] == "intact"
    assert rows["geneB"]["ref_start"] == 40
    assert gf.edits["features"].to_list() == [[], ["geneB"], ["geneC"]]


def test_inversion_flips_contained_features():
    gf = _annotated()
    gf["chr1"].invert(0, 30)
    a = gf.locate("geneA")
    assert (a["start"], a["end"], a["strand"], a["status"]) == (10, 20, "-", "edited")


def test_gene_sequence_is_strand_aware():
    gf = fs.GeneFrame.from_sequences({"chr1": "AAAAACCCGGTTTTT"}, **LABELS)
    gf.add_features(pl.DataFrame({"chrom": ["chr1"] * 2, "start": [5, 5], "end": [10, 10],
                                  "strand": ["+", "-"], "type": ["gene", "mRNA"], "id": ["g1", "t1"]}))
    assert gf.gene_sequence("g1") == "CCCGG"
    assert gf.gene_sequence("t1") == "CCGGG"
    seqs = gf.feature_sequences(type=None)
    assert seqs["sequence"].to_list() == ["CCCGG", "CCGGG"]


def test_read_gff(tmp_path):
    gff = tmp_path / "a.gff3.gz"
    with gzip.open(gff, "wt") as fh:
        fh.write("##gff-version 3\n")
        fh.write("1\tensembl\tgene\t11\t20\t.\t+\t.\tID=gene:G1;Name=Tyr;biotype=protein_coding\n")
        fh.write("1\tensembl\tmRNA\t11\t20\t.\t+\t.\tID=tx:T1;Parent=gene:G1\n")
        fh.write("scaffold9\tensembl\tgene\t1\t5\t.\t-\t.\tID=gene:G9\n")
        fh.write("##FASTA\n>1\nACGT\n")
    df = read_gff(gff)
    assert df.height == 3
    assert df.row(0, named=True)["start"] == 10
    gf = fs.GeneFrame.from_sequences({"chr1": "A" * 50}, chromosome_labels={"chr1": {"aliases": ["1"]}}, **LABELS)
    with pytest.warns(UserWarning, match="not in this GeneFrame"):
        gf.read_gff(gff)
    assert gf.locate("Tyr")["biotype"] == "protein_coding"
    assert gf.features["chrom"].unique().to_list() == ["chr1"]


# ------------------------------------------------------------------ lazy FASTA, saving, loading
@pytest.mark.parametrize("width", [60, 7, 1000])
def test_from_fasta_is_lazy_and_exact(tmp_path, width):
    rng = random.Random(4)
    seqs = _genome(rng, 5, 777)
    seqs["chrM"] = "GATC" * 10
    fa = tmp_path / "g.fa"
    _write_fasta(fa, seqs, width)
    gf = fs.GeneFrame.from_fasta(fa, species="Danio rerio", chromosome_labels={"chr2": {"role": "sex"}})
    assert gf.labels.name == "g"
    assert not any(c.is_loaded for c in gf)
    assert [len(c) for c in gf] == [len(s) for s in seqs.values()]
    assert gf["chr3"].fetch(10, 20) == seqs["chr3"][10:20]
    assert gf["chr3"].is_loaded and not gf["chr4"].is_loaded
    assert gf["chr2"].labels.role == "sex"
    assert gf["chrM"].labels.role == "mitochondrial"
    assert gf["chr1"].labels.description == "test record"
    assert {c.name: c.sequence for c in gf} == seqs


def test_gzipped_fasta(tmp_path):
    fa = tmp_path / "g.fa.gz"
    with gzip.open(fa, "wt") as fh:
        fh.write(">chr1\nACGT\nAC\n>chr2\nGG\n")
    gf = fs.GeneFrame.from_fasta(fa, species="Gallus gallus")
    assert gf.labels.name == "g"
    assert gf["chr1"].sequence == "ACGTAC"


def test_write_and_read_round_trip(tmp_path):
    rng = random.Random(5)
    seqs = _genome(rng, 4, 400)
    fa = tmp_path / "ref.fa"
    _write_fasta(fa, seqs)
    gf = fs.GeneFrame.from_fasta(fa, **LABELS)
    gf.add_features(pl.DataFrame({"chrom": ["chr2"], "start": [100], "end": [200], "name": ["g"], "type": ["gene"]}))
    gf["chr2"].delete(150, 160, method="CRISPR-Cas9", tags=["ko"])
    gf["chr2"].insert(10, "TTTT")
    gf["chr4"].substitute(0, "N")
    out = gf.write(tmp_path / "line1.gframe")

    manifest = json.loads((out / "manifest.json").read_text())
    assert manifest["format"] == "ferroseq.geneframe"
    assert manifest["labels"]["species"] == "Mus musculus"
    assert manifest["counts"] == {"chromosomes": 4, "bases": 1594, "features": 1, "edits": 3}
    assert pl.read_parquet(out / "edits.parquet").height == 3

    back = fs.read_geneframe(out)
    assert not any(c.is_loaded for c in back)
    assert back.labels.taxon_id == 10090
    for c in gf:
        assert back[c.name].sequence == c.sequence
    assert back.edits.drop("timestamp").equals(gf.edits.drop("timestamp"))
    assert back.features.equals(gf.features)
    # history survives: the reference can be recovered and edits undone after reloading
    assert back["chr2"].reference() == seqs["chr2"]
    assert back.verify() == {"chr2": True, "chr4": True}
    back["chr2"].insert(0, "A")  # new edit after reload keeps reference coordinates right
    assert back.edits["ref_start"].to_list()[-1] == 0
    back.undo(4)
    assert {c.name: c.sequence for c in back} == seqs

    # overwrite in place, then re-read
    gf.write(out, overwrite=True)
    assert fs.read_geneframe(out)["chr2"].sequence == gf["chr2"].sequence
    with pytest.raises(FileExistsError):
        gf.write(out)


def test_unload_and_reload_keeps_edits(tmp_path):
    seqs = {"chr1": "ACGT" * 50}
    fa = tmp_path / "r.fa"
    _write_fasta(fa, seqs)
    gf = fs.GeneFrame.from_fasta(fa, species="Mus musculus")
    gf["chr1"].delete(0, 4)
    gf["chr1"].unload()
    assert not gf["chr1"].is_loaded
    assert gf["chr1"].sequence == seqs["chr1"][4:]


# ------------------------------------------------------------------ exports
def test_vcf_export(tmp_path):
    ref = "ACGTACGTACGTACGTACGT"
    gf = fs.GeneFrame.from_sequences({"chr1": ref}, **LABELS)
    gf["chr1"].substitute(2, "T")  # G>T at 1-based 3
    gf["chr1"].delete(5, 8)  # CGT deleted after A at 1-based 5
    gf["chr1"].insert(0, "GG")  # at the start: anchor is the following base
    gf["chr1"].substitute(0, "C")  # on top of the inserted G: not in the VCF
    vcf = tmp_path / "e.vcf"
    with pytest.warns(UserWarning, match="stacked"):
        n = gf.to_vcf(vcf)
    assert n == 3
    body = [line.split("\t")[:5] for line in vcf.read_text().splitlines() if not line.startswith("#")]
    assert body == [
        ["chr1", "1", "e3", "A", "GGA"],
        ["chr1", "3", "e1", "G", "T"],
        ["chr1", "5", "e2", "ACGT", "A"],
    ]
    assert "##contig=<ID=chr1,length=20>" in vcf.read_text()


def test_second_haplotype_and_vcf_chrom(tmp_path):
    gf = fs.GeneFrame.from_sequences({"chr7": "ACGTACGTAC"}, **LABELS)
    gf["chr7"].labels.haplotype = 1
    gf.duplicate_chromosome("chr7", "chr7_hap2", haplotype=2)
    gf["chr7_hap2"].substitute(4, "G")
    assert gf["chr7"].sequence == "ACGTACGTAC"
    gf.to_vcf(tmp_path / "h.vcf")
    rec = [line for line in (tmp_path / "h.vcf").read_text().splitlines() if not line.startswith("#")]
    assert rec[0].startswith("chr7\t5\te1\tA\tG")
    assert "HAP=2" in rec[0]


def test_gff_and_fasta_export(tmp_path):
    gf = _annotated()
    gf["chr1"].insert(0, "TTT")
    n = gf.to_gff(tmp_path / "a.gff3")
    assert n == 4
    back = read_gff(tmp_path / "a.gff3")
    assert back.filter(pl.col("name") == "geneA")["start"].item() == 13
    assert gf.to_fasta(tmp_path / "g.fa.gz") == 2
    assert fs.read_fasta(tmp_path / "g.fa.gz")["sequence"][0] == "TTT" + "A" * 100


def test_to_polars_works_with_seq_namespace():
    gf = fs.GeneFrame.from_sequences({"chr1": "GGCC", "chr2": "AATT"}, **LABELS)
    df = gf.to_polars().with_columns(gc=pl.col("sequence").seq.gc_content())
    assert df["gc"].to_list() == [1.0, 0.0]


def test_feature_coordinates_match_naive_model():
    """Random edits: every feature's current coordinates must still frame the same bases."""
    rng = random.Random(9)
    ref = "".join(rng.choice("ACGT") for _ in range(3000))
    gf = fs.GeneFrame.from_sequences({"chr1": ref}, **LABELS)
    starts = sorted(rng.sample(range(0, 2900), 60))
    gf.add_features(pl.DataFrame({"chrom": ["chr1"] * 60, "start": starts, "end": [s + 50 for s in starts],
                                  "id": [f"f{i}" for i in range(60)]}))
    # tag every reference base with its index so we can see where each one ended up
    pos = list(range(len(ref)))
    for _ in range(300):
        c = gf["chr1"]
        s = rng.randrange(0, len(c))
        if rng.random() < 0.5:
            c.insert(s, "A" * rng.randrange(1, 4))
            pos[s:s] = [None] * (len(c) - len(pos))
        else:
            e = min(len(c), s + rng.randrange(1, 4))
            c.delete(s, e)
            del pos[s:e]
    where = {p: i for i, p in enumerate(pos) if p is not None}
    for r in gf.features.iter_rows(named=True):
        surviving = [where[p] for p in range(r["ref_start"], r["ref_end"]) if p in where]
        if not surviving:
            assert r["status"] == "deleted"
            continue
        assert r["start"] <= surviving[0] and surviving[-1] < r["end"], r
        intact = len(surviving) == 50 and surviving[-1] - surviving[0] == 49
        assert (r["status"] == "intact") == intact, r


# ------------------------------------------------------------------ copying between chromosomes
def test_copy_gene_between_chromosomes(tmp_path):
    rng = random.Random(11)
    seqs = _genome(rng, 2, 400)
    gf = fs.GeneFrame.from_sequences(seqs, **LABELS)
    gf.add_features(pl.DataFrame({"chrom": ["chr1"], "start": [100], "end": [160], "strand": ["-"],
                                  "type": ["gene"], "name": ["Tyr"]}))
    gf.copy_gene("Tyr", "chr2", 200, method="in silico")
    assert gf["chr2"].sequence == seqs["chr2"][:200] + seqs["chr1"][100:160] + seqs["chr2"][200:]
    assert gf["chr1"].sequence == seqs["chr1"]  # the source is untouched
    rec = gf.edits.row(0, named=True)
    assert (rec["op"], rec["source"], rec["alt"]) == ("insert", "chr1:100-160(+)", seqs["chr1"][100:160])
    assert rec["reason"] == "copy of Tyr"
    gf.copy_gene("Tyr", "chr2", 0, orientation="flip")
    assert gf["chr2"].fetch(0, 60) == fs.geneframe.reverse_complement(seqs["chr1"][100:160].encode()).decode()
    # editing the copy later must not change the source, and vice versa
    gf["chr2"].substitute(70, "N")
    gf["chr1"].substitute(101, "N")
    assert gf["chr2"].fetch(60 + 200 + 1, 60 + 200 + 2) == seqs["chr1"][101]
    # save, reload, rewind
    gf.write(tmp_path / "c.gframe")
    back = fs.read_geneframe(tmp_path / "c.gframe")
    assert back["chr2"].sequence == gf["chr2"].sequence
    assert back.edits["source"].to_list()[:2] == ["chr1:100-160(+)", "chr1:100-160(-)"]
    assert back.verify() == {"chr1": True, "chr2": True}
    back.undo(4)
    assert {c.name: c.sequence for c in back} == seqs


def test_copy_half_a_chromosome_and_within_one():
    rng = random.Random(12)
    seqs = _genome(rng, 2, 1000)
    gf = fs.GeneFrame.from_sequences(seqs, **LABELS)
    gf.copy_region("chr1", 0, 500, "chr2", 500)
    assert gf["chr2"].sequence == seqs["chr2"][:500] + seqs["chr1"][:500] + seqs["chr2"][500:]
    gf.copy_region("chr1", 10, 20, "chr1", 5)  # tandem copy inside the same chromosome
    assert gf["chr1"].sequence == seqs["chr1"][:5] + seqs["chr1"][10:20] + seqs["chr1"][5:]
    assert gf["chr1"].fetch(5, 6) == seqs["chr1"][10]
    with pytest.raises(IndexError):
        gf.copy_region("chr1", 0, 5000, "chr2", 0)
    with pytest.raises(IndexError):
        gf.copy_region("chr1", 0, 5, "chr2", 99_999)
    gf.undo(2)
    assert {c.name: c.sequence for c in gf} == seqs


def test_copied_bases_have_no_reference_position(tmp_path):
    gf = fs.GeneFrame.from_sequences({"chr1": "ACGTACGTAC", "chr2": "TTTTTTTTTT"}, **LABELS)
    gf.copy_region("chr1", 0, 4, "chr2", 5)
    gf["chr2"].substitute(6, "G")  # inside the copied bases: not a reference position
    assert gf.edits["ref_start"].to_list() == [5, None]
    with pytest.warns(UserWarning, match="stacked"):
        assert gf.to_vcf(tmp_path / "c.vcf") == 1


# ------------------------------------------------------------------ translocation
def test_translocate_between_and_within_chromosomes():
    rng = random.Random(21)
    seqs = _genome(rng, 2, 400)
    gf = fs.GeneFrame.from_sequences(seqs, **LABELS)
    gf.translocate("chr1", 100, 150, "chr2", 200, method="in silico")
    assert gf["chr1"].sequence == seqs["chr1"][:100] + seqs["chr1"][150:]
    assert gf["chr2"].sequence == seqs["chr2"][:200] + seqs["chr1"][100:150] + seqs["chr2"][200:]
    ops = gf.edits.select("op", "source").rows()
    assert ops == [("insert", "chr1:100-150(+)"), ("delete", None)]
    gf.undo(2)
    assert {c.name: c.sequence for c in gf} == seqs
    # within one chromosome, paste downstream of the cut
    gf.translocate("chr1", 10, 20, "chr1", 300)
    naive = seqs["chr1"]
    naive = naive[:10] + naive[20:]
    naive = naive[: 300 - 10] + seqs["chr1"][10:20] + naive[300 - 10 :]
    assert gf["chr1"].sequence == naive
    # within one chromosome, paste upstream of the cut
    gf2 = fs.GeneFrame.from_sequences(seqs, **LABELS)
    gf2.translocate("chr1", 200, 260, "chr1", 50)
    n2 = seqs["chr1"]
    n2 = n2[:50] + seqs["chr1"][200:260] + n2[50:200] + n2[260:]
    assert gf2["chr1"].sequence == n2
    with pytest.raises(ValueError, match="into itself"):
        gf2.translocate("chr2", 10, 100, "chr2", 50)


# ------------------------------------------------------------------ masking
def test_mask_region_soft_and_hard():
    gf = fs.GeneFrame.from_sequences({"chr1": "ACGTACGTACGT"}, **LABELS)
    gf.mask_region("chr1", 2, 6, style="soft")  # G,T,A,C -> g,t,a,c
    gf.mask_region("chr1", 8, 10, style="hard")  # A,C -> N,N
    assert gf["chr1"].sequence == "ACgtacGTNNGT"
    assert gf["chr1"].fetch(2, 6) == "gtac"
    gf.undo(2)
    assert gf["chr1"].sequence == "ACGTACGTACGT"
    with pytest.raises(ValueError, match="style"):
        gf.mask_region("chr1", 0, 2, style="rainbow")


# ------------------------------------------------------------------ site finding
def test_find_sites_restriction_and_strands():
    #            0         1         2
    #            0123456789012345678901234567
    gf = fs.GeneFrame.from_sequences({"chr1": "AAGAATTCAAAAGANTCAAAGAWTC"}, **LABELS)
    hits = gf.find_sites("chr1", "GAATTC")  # EcoRI, palindrome
    assert hits.select("start", "end", "strand", "matched").rows() == [(2, 8, "+", "GAATTC")]
    # degenerate motif on both strands
    rc = fs.GeneFrame.from_sequences({"chr1": "GGGGAATTCCCC" + "GAATTC"}, **LABELS)
    two = rc.find_sites("chr1", "GAATTC", both_strands=True)
    assert two["start"].to_list() == [3, 12]
    # mismatch search
    mm = gf.find_sites("chr1", "GAATTC", max_mismatches=1)
    assert 2 in mm["start"].to_list()
    assert gf.find_sites("chr1", "TTTTTT").height == 0


# ------------------------------------------------------------------ VCF round trip
def test_apply_vcf_round_trips_with_to_vcf(tmp_path):
    rng = random.Random(22)
    seqs = _genome(rng, 3, 500)
    gf = fs.GeneFrame.from_sequences(seqs, assembly="r1", **{k: v for k, v in LABELS.items() if k != "assembly"})
    c = gf["chr2"]
    c.substitute(100, "T", expect=c.fetch(100, 101))
    c.delete(200, 210)
    c.insert(300, "GGGG")
    gf["chr1"].substitute(0, "N" if seqs["chr1"][0] != "N" else "A")
    vcf = tmp_path / "v.vcf"
    n = gf.to_vcf(vcf)
    assert n == 4
    fresh = fs.GeneFrame.from_sequences(seqs, assembly="r1", **{k: v for k, v in LABELS.items() if k != "assembly"})
    applied = fresh.apply_vcf(vcf)
    assert applied == 4
    assert {c.name: c.sequence for c in fresh} == {c.name: c.sequence for c in gf}


def test_apply_vcf_checks_ref_and_matches_aliases(tmp_path):
    gf = fs.GeneFrame.from_sequences(
        {"chr1": "ACGTACGTAC"}, chromosome_labels={"chr1": {"aliases": ["1"]}}, **LABELS
    )
    vcf = tmp_path / "v.vcf"
    vcf.write_text("##fileformat=VCFv4.3\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
                   "1\t3\trs1\tG\tT\t.\tPASS\t.\n9\t1\trs2\tA\tAAA\t.\tPASS\t.\n")
    with pytest.warns(UserWarning, match="not in this GeneFrame"):
        applied = gf.apply_vcf(vcf)
    assert applied == 1
    assert gf["chr1"].sequence == "ACTTACGTAC"
    bad = tmp_path / "bad.vcf"
    bad.write_text("1\t3\tx\tA\tT\t.\t.\t.\n")  # REF says A but the base is G
    with pytest.raises(ValueError, match="holds"):
        gf.apply_vcf(bad)
