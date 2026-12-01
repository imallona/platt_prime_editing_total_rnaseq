"""literature_target_table.py on two genes small enough to read.

AAA is on the plus strand with a cassette exon annotated only in an NMD
transcript, the poison exon case. BBB is on the minus strand and calls nothing,
so it stands for a literature gene with no event.
"""

import subprocess
import sys
from pathlib import Path

import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = ROOT / "workflow" / "scripts"
SCRIPT = SCRIPTS / "literature_target_table.py"
sys.path.insert(0, str(SCRIPTS))

import literature_target_table as lt  # noqa: E402
import rmats_tables as rt  # noqa: E402

GENE = "ENSG1.1"
OTHER = "ENSG2.1"


def gtf_line(feature, start, end, strand="+", gene=GENE, transcript="ENST1.1",
             transcript_type="protein_coding", chrom="chr1"):
    attributes = (f'gene_id "{gene}"; transcript_id "{transcript}"; '
                  f'transcript_type "{transcript_type}";')
    return "\t".join([chrom, "TEST", feature, str(start), str(end), ".", strand, ".",
                      attributes]) + "\n"


# Exons 101-150 and 501-560 are coding; 301-360 is a poison exon carried by one
# NMD transcript, which also uses an acceptor at 311.
GTF = [
    gtf_line("exon", 101, 150),
    gtf_line("exon", 501, 560),
    gtf_line("exon", 101, 150, transcript="ENST2.1",
             transcript_type="nonsense_mediated_decay"),
    gtf_line("exon", 301, 360, transcript="ENST2.1",
             transcript_type="nonsense_mediated_decay"),
    gtf_line("exon", 2001, 2100, strand="-", gene=OTHER, transcript="ENST3.1"),
]


def key(event_class, values, chrom="chr1", strand="+"):
    table = pd.DataFrame([{"chr": chrom, "strand": strand, **values}])
    return rt.event_key(table).iloc[0]


SE_KEY = key("SE", {"exonStart_0base": 300, "exonEnd": 360, "upstreamES": 100,
                    "upstreamEE": 150, "downstreamES": 500, "downstreamEE": 560})
A3SS_KEY = key("A3SS", {"longExonStart_0base": 300, "longExonEnd": 360,
                        "shortES": 310, "shortEE": 360,
                        "flankingES": 100, "flankingEE": 150})
MINUS_A3SS_KEY = key("A3SS", {"longExonStart_0base": 2000, "longExonEnd": 2100,
                              "shortES": 2000, "shortEE": 2090,
                              "flankingES": 2500, "flankingEE": 2600},
                     strand="-")


def write(path, frame):
    frame.to_csv(path, sep="\t", index=False)
    return path


def inputs(tmp_path, events):
    literature = pd.DataFrame({
        "symbol": ["AAA", "BBB"], "gencode_symbol": ["AAA", "BBB"],
        "gene_id": [GENE, OTHER], "literature": ["Ref 2020", "Ref 2021"],
        "mutants": ["K700E", ""], "cancer_types": ["MDS", "UM"]})
    consequence = pd.DataFrame({
        "contrast": "K700E_vs_intergenic", "event": events["event"], "key": events["key"],
        "delta_psi": events["delta_psi"], "alt_length": [60, 10],
        "consequence": ["in frame", "frameshift"],
        "nonproductive_form": ["inclusion", "ambiguous"],
        "toward_nonproductive": [True, pd.NA], "ptc_prone": [False, True]})
    tested = pd.DataFrame({"read_set": "all_reads", "contrast": "K700E_vs_intergenic",
                           "event": "SE", "gene_id": [GENE], "n_interpretable": [12]})
    expression = pd.DataFrame({"gene_id": [GENE], "gene_name": ["AAA"], "chr": ["chr1"],
                               "gene_type": "protein_coding", "logFC": [-0.5],
                               "logCPM": [6.0], "F": [20.0], "PValue": [1e-5],
                               "FDR": [1e-4]})
    panels = pd.DataFrame({"gene": ["AAA"], "event": ["SE"], "key": [SE_KEY],
                           "panel": ["Figure 4c"]})
    references = pd.DataFrame({"citation": ["Ref 2020"], "pmid": ["12345678"],
                               "note": ["NA"]})
    return {
        "literature": write(tmp_path / "literature.tsv", literature),
        "events": write(tmp_path / "events.tsv", events),
        "consequence": write(tmp_path / "consequence.tsv", consequence),
        "tested": write(tmp_path / "tested.tsv", tested),
        "expression": write(tmp_path / "edger_dge_results_K700E_vs_intergenic.tsv",
                            expression),
        "gtf": write_gtf(tmp_path / "a.gtf"),
        "panels": write(tmp_path / "panels.tsv", panels),
        "references": write(tmp_path / "references.tsv", references),
    }


def write_gtf(path):
    path.write_text("".join(GTF))
    return path


def events_table():
    return pd.DataFrame({
        "read_set": "all_reads", "contrast": "K700E_vs_intergenic",
        "event": ["SE", "A3SS"], "key": [SE_KEY, A3SS_KEY], "event_id": [1, 2],
        "gene_id": GENE, "gene_name": "AAA", "delta_psi": [0.25, -0.3],
        "refiltered_fdr": [0.001, 0.002], "informative": 40})


def run(tmp_path, events=None):
    paths = inputs(tmp_path, events if events is not None else events_table())
    output = tmp_path / "out.tsv"
    subprocess.run([sys.executable, str(SCRIPT),
                    "--literature", str(paths["literature"]),
                    "--events", str(paths["events"]),
                    "--consequence", str(paths["consequence"]),
                    "--tested", str(paths["tested"]),
                    "--expression", str(paths["expression"]),
                    "--gtf", str(paths["gtf"]),
                    "--panels", str(paths["panels"]),
                    "--references", str(paths["references"]),
                    "--read-set", "all_reads",
                    "--assembly", "GRCh38", "--annotation", "46",
                    "--output", str(output)],
                   check=True, capture_output=True, text=True, cwd=SCRIPTS)
    return pd.read_table(output)


def test_one_row_per_event_and_one_for_a_gene_without_calls(tmp_path):
    table = run(tmp_path)
    assert len(table) == 3
    # Most variants first, then the strongest |deltaPSI|.
    assert list(table[table["gene"] == "AAA"]["event"]) == ["A3SS", "SE"]
    empty = table[table["gene"] == "BBB"].iloc[0]
    assert pd.isna(empty["event"])
    assert empty["prime_edited_variants_tested"] == 0
    assert table[table["gene"] == "AAA"]["prime_edited_variants_tested"].iloc[0] == 1


def test_each_citation_takes_its_pmid_and_an_unlisted_one_is_na(tmp_path):
    run(tmp_path)
    # Read as text: one PMID in a cell parses as a number otherwise.
    table = pd.read_table(tmp_path / "out.tsv", dtype=str, keep_default_na=False)
    assert table[table["gene"] == "AAA"]["literature_pmids"].iloc[0] == "12345678"
    # BBB cites Ref 2021, which the reference table does not list.
    assert table[table["gene"] == "BBB"]["literature_pmids"].iloc[0] == "NA"


def test_a_missing_value_is_written_as_na(tmp_path):
    run(tmp_path)
    output = (tmp_path / "out.tsv").read_text()
    empty_row = [line for line in output.splitlines() if line.startswith("BBB\t")][0]
    assert "\t\t" not in empty_row
    assert empty_row.split("\t")[-3:] == ["NA", "GRCh38", "GENCODE_v46"]


def test_the_assembly_and_annotation_are_written_on_every_row(tmp_path):
    table = run(tmp_path)
    assert set(table["assembly"]) == {"GRCh38"}
    assert set(table["annotation"]) == {"GENCODE_v46"}


def test_coordinates_are_one_based(tmp_path):
    table = run(tmp_path).set_index("event")
    assert table.loc["SE", "coordinates"] == "chr1:301-360 (+)"
    # The plus strand competes at the exon start.
    assert table.loc["A3SS", "coordinates"] == "chr1:301 vs 311 (+)"


def test_a_poison_exon_is_annotated_only_in_an_nmd_transcript(tmp_path):
    """The signature: the exon in NMD transcripts, the junction over it in coding ones."""
    table = run(tmp_path).set_index("event")
    assert table.loc["SE", "inclusion_annotated_in"] == "nonsense_mediated_decay"
    assert table.loc["SE", "skipping_annotated_in"] == "protein_coding"


def test_an_unannotated_acceptor_has_no_transcript_type(tmp_path):
    table = run(tmp_path).set_index("event")
    assert table.loc["A3SS", "inclusion_annotated_in"] == "nonsense_mediated_decay"
    assert pd.isna(table.loc["A3SS", "skipping_annotated_in"])


def test_a_junction_takes_the_types_annotating_both_of_its_sites():
    _, strand, site = lt.parse_key(SE_KEY, "SE")
    _, skipping = lt.forms("SE", "chr1", strand, site)
    assert skipping == ("junction", (("donor", ("chr1", 150)), ("acceptor", ("chr1", 501))))


def test_the_minus_strand_competes_at_the_exon_end():
    _, strand, site = lt.parse_key(MINUS_A3SS_KEY, "A3SS")
    assert strand == "-"
    assert lt.coordinate_label("A3SS", "chr1", strand, site) == "chr1:2,100 vs 2,090 (-)"
    inclusion, skipping = lt.forms("A3SS", "chr1", strand, site)
    assert inclusion == ("acceptor", ("chr1", 2100))
    assert skipping == ("acceptor", ("chr1", 2090))


def test_the_called_variants_and_the_de_variants_are_listed(tmp_path):
    table = run(tmp_path).set_index("event")
    assert table.loc["SE", "prime_edited_variants_dpsi"] == "K700E +0.25"
    assert table.loc["SE", "n_prime_edited_variants"] == 1
    assert table.loc["SE", "prime_edited_variants_lfc"] == "K700E -0.50"
    assert set(table["prime_edited_variants_with_a_dse"].dropna()) == {"K700E"}


def test_only_the_drawn_event_names_a_panel(tmp_path):
    table = run(tmp_path).set_index("event")
    assert table.loc["SE", "figure_panel"] == "Figure 4c"
    assert pd.isna(table.loc["A3SS", "figure_panel"])


@pytest.mark.parametrize("event_class, expected", [
    ("SE", "chr1:301-360 (+)"),
    ("RI", "chr1:151-500 (+)"),
])
def test_other_classes_label_their_alternative_segment(event_class, expected):
    keys = {"SE": SE_KEY,
            "RI": key("RI", {"riExonStart_0base": 100, "riExonEnd": 560,
                             "upstreamES": 100, "upstreamEE": 150,
                             "downstreamES": 500, "downstreamEE": 560})}
    chrom, strand, site = lt.parse_key(keys[event_class], event_class)
    assert lt.coordinate_label(event_class, chrom, strand, site) == expected
