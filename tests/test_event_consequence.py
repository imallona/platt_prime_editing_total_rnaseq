"""event_consequence.py on a gene small enough to read.

One coding transcript, CDS 101-150, 301-360, 501-560 on chr1. Exon 301-360 is
60 nt (in frame); a 61 nt exon 301-361 would shift the frame.
"""

import subprocess
import sys
from pathlib import Path

import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = ROOT / "workflow" / "scripts"
SCRIPT = SCRIPTS / "event_consequence.py"
sys.path.insert(0, str(SCRIPTS))

import event_consequence as ec  # noqa: E402
import rmats_tables as rt  # noqa: E402

GENE = "ENSG1.1"


def gtf_line(feature, start, end, strand="+", gene=GENE, transcript="ENST1.1",
             transcript_type="protein_coding"):
    attributes = (f'gene_id "{gene}"; transcript_id "{transcript}"; gene_name "AAA"; '
                  f'transcript_type "{transcript_type}";')
    return "\t".join(["chr1", "TEST", feature, str(start), str(end), ".", strand, ".",
                      attributes]) + "\n"


def write_gtf(path, lines):
    path.write_text("".join(lines))
    return path


PLUS = [gtf_line("CDS", 101, 150), gtf_line("CDS", 301, 360), gtf_line("CDS", 501, 560)]


def annotation(lines=PLUS):
    cds = {}
    for line in lines:
        fields = line.split("\t")
        attributes = dict(ec.ATTRIBUTE_PATTERN.findall(fields[8]))
        cds.setdefault((attributes["gene_id"], attributes["transcript_id"]), []).append(
            (int(fields[3]), int(fields[4])))
    return ec.CodingAnnotation(cds)


def key(event_class, values, chrom="chr1", strand="+"):
    """An event key built the way rmats_tables builds it from a MATS row."""
    table = pd.DataFrame([{"chr": chrom, "strand": strand, **values}])
    return rt.event_key(table).iloc[0]


def se(exon_start0, exon_end, strand="+"):
    return key("SE", {"exonStart_0base": exon_start0, "exonEnd": exon_end,
                      "upstreamES": 100, "upstreamEE": 150,
                      "downstreamES": 500, "downstreamEE": 560}, strand=strand)


def test_the_key_round_trips_through_rmats_tables():
    chrom, strand, coords = ec.parse_key(se(300, 360), "SE")
    assert (chrom, strand) == ("chr1", "+")
    assert coords["exonStart_0base"] == 300
    assert coords["downstreamEE"] == 560


def test_a_key_of_another_class_is_refused():
    with pytest.raises(ValueError):
        ec.parse_key(se(300, 360), "MXE")


def test_an_annotated_in_frame_exon():
    length, consequence, nonproductive = ec.classify("SE", se(300, 360), GENE, annotation())
    assert length == 60
    assert consequence == "in frame"
    assert nonproductive == "skipping"


def test_an_exon_of_61_nt_shifts_the_frame():
    _, consequence, _ = ec.classify("SE", se(300, 361), GENE, annotation())
    assert consequence == "frameshift"


def test_an_unannotated_exon_inside_the_coding_span_is_a_poison_exon():
    length, consequence, nonproductive = ec.classify("SE", se(400, 440), GENE, annotation())
    assert length == 40
    assert consequence == "frameshift"
    assert nonproductive == "inclusion"


def test_the_cds_of_an_nmd_transcript_is_not_read(tmp_path):
    """A poison exon carries CDS in the NMD transcript that holds it."""
    poison = gtf_line("CDS", 401, 440, transcript="ENST2.1",
                      transcript_type="nonsense_mediated_decay")
    gtf = write_gtf(tmp_path / "nmd.gtf", PLUS + [poison])
    coding = ec.CodingAnnotation.from_gtf(str(gtf), {GENE})
    assert not coding.overlaps_cds(GENE, 401, 440)
    _, _, nonproductive = ec.classify("SE", se(400, 440), GENE, coding)
    assert nonproductive == "inclusion"


def test_an_exon_beyond_the_cds_is_outside():
    _, consequence, nonproductive = ec.classify("SE", se(700, 760), GENE, annotation())
    assert consequence == "outside CDS"
    assert nonproductive == "not coding"


def test_a_gene_without_cds_is_outside():
    _, consequence, _ = ec.classify("SE", se(300, 360), "ENSG9.1", annotation())
    assert consequence == "outside CDS"


def test_a_retained_coding_intron_is_ptc_prone_whatever_its_length():
    ri = key("RI", {"riExonStart_0base": 100, "riExonEnd": 360, "upstreamES": 100,
                    "upstreamEE": 150, "downstreamES": 300, "downstreamEE": 360})
    length, consequence, nonproductive = ec.classify("RI", ri, GENE, annotation())
    assert length == 150
    assert consequence == "retained intron"
    assert nonproductive == "inclusion"


def test_an_upstream_acceptor_off_the_annotated_boundary():
    """Long form starts 20 nt before the annotated CDS start at 301: frameshift
    is 20 % 3, and the long form is the non-productive one."""
    a3ss = key("A3SS", {"longExonStart_0base": 280, "longExonEnd": 360, "shortES": 300,
                        "shortEE": 360, "flankingES": 100, "flankingEE": 150})
    length, consequence, nonproductive = ec.classify("A3SS", a3ss, GENE, annotation())
    assert length == 20
    assert consequence == "frameshift"
    assert nonproductive == "inclusion"


def test_a_downstream_acceptor_moves_away_from_the_annotated_long_form():
    a3ss = key("A3SS", {"longExonStart_0base": 300, "longExonEnd": 360, "shortES": 309,
                        "shortEE": 360, "flankingES": 100, "flankingEE": 150})
    length, consequence, nonproductive = ec.classify("A3SS", a3ss, GENE, annotation())
    assert length == 9
    assert consequence == "in frame"
    assert nonproductive == "skipping"


def test_an_a5ss_extension_at_the_exon_end():
    a5ss = key("A5SS", {"longExonStart_0base": 300, "longExonEnd": 364, "shortES": 300,
                        "shortEE": 360, "flankingES": 500, "flankingEE": 560})
    length, consequence, nonproductive = ec.classify("A5SS", a5ss, GENE, annotation())
    assert length == 4
    assert consequence == "frameshift"
    assert nonproductive == "inclusion"


def test_mutually_exclusive_exons_with_one_annotated():
    mxe = key("MXE", {"1stExonStart_0base": 300, "1stExonEnd": 360,
                      "2ndExonStart_0base": 400, "2ndExonEnd": 458,
                      "upstreamES": 100, "upstreamEE": 150,
                      "downstreamES": 500, "downstreamEE": 560})
    length, consequence, nonproductive = ec.classify("MXE", mxe, GENE, annotation())
    assert length == 2
    assert consequence == "frameshift"
    assert nonproductive == "skipping"


def test_the_minus_strand_uses_the_same_genomic_logic():
    minus = [gtf_line("CDS", 101, 150, "-"), gtf_line("CDS", 301, 360, "-"),
             gtf_line("CDS", 501, 560, "-")]
    a3ss = key("A3SS", {"longExonStart_0base": 300, "longExonEnd": 380, "shortES": 300,
                        "shortEE": 360, "flankingES": 500, "flankingEE": 560}, strand="-")
    length, consequence, nonproductive = ec.classify("A3SS", a3ss, GENE, annotation(minus))
    assert length == 20
    assert consequence == "frameshift"
    assert nonproductive == "inclusion"


@pytest.mark.parametrize(("delta_psi", "form", "expected"), [
    (0.2, "inclusion", True), (-0.2, "inclusion", False),
    (-0.2, "skipping", True), (0.2, "skipping", False)])
def test_the_edit_direction(delta_psi, form, expected):
    assert ec.toward_nonproductive(delta_psi, form) is expected


def test_an_ambiguous_form_has_no_direction():
    assert ec.toward_nonproductive(0.3, "ambiguous") is pd.NA


def test_the_script_writes_one_row_per_event(tmp_path):
    gtf = write_gtf(tmp_path / "a.gtf", [gtf_line("exon", 101, 150)] + PLUS
                    + [gtf_line("CDS", 10, 20, gene="ENSG_other.1", transcript="ENST9.1")])
    events = pd.DataFrame({
        "read_set": "all_reads", "contrast": "K700E_vs_intergenic",
        "event": ["SE", "SE"], "key": [se(300, 361), se(700, 760)], "event_id": [1, 2],
        "gene_id": [GENE, GENE], "gene_name": "AAA", "delta_psi": [-0.3, 0.2],
        "refiltered_fdr": 0.01, "informative": 50})
    events_path = tmp_path / "events.tsv"
    events.to_csv(events_path, sep="\t", index=False)
    output = tmp_path / "out.tsv"
    subprocess.run([sys.executable, str(SCRIPT), "--events", str(events_path),
                    "--gtf", str(gtf), "--output", str(output)],
                   check=True, capture_output=True, text=True, cwd=SCRIPTS)
    out = pd.read_table(output)
    assert list(out["consequence"]) == ["frameshift", "outside CDS"]
    assert list(out["ptc_prone"]) == [True, False]
    # More skipping of an annotated exon is the move toward the frameshifted form.
    assert bool(out["toward_nonproductive"].iloc[0]) is True
    assert pd.isna(out["toward_nonproductive"].iloc[1])
