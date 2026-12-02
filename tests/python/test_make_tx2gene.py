"""Tests for bin/make_tx2gene.py.

The cases here are the ones that actually bite when a GTF comes from somewhere
other than Ensembl: missing gene symbols, unquoted attributes, comment headers,
truncated lines, and transcripts that appear on many exon rows.
"""

from __future__ import annotations

import gzip
import subprocess
import sys
from pathlib import Path

import pytest

BIN = Path(__file__).resolve().parents[2] / "bin"
sys.path.insert(0, str(BIN))

import importlib.util

spec = importlib.util.spec_from_file_location("make_tx2gene", BIN / "make_tx2gene.py")
mod = importlib.util.module_from_spec(spec)
spec.loader.exec_module(mod)


def gtf_line(feature="transcript", attrs='gene_id "G1"; transcript_id "T1";'):
    return f"I\tsgd\t{feature}\t1\t100\t.\t+\t.\t{attrs}"


def write(tmp_path: Path, text: str, name="test.gtf", gzipped=False) -> Path:
    p = tmp_path / (name + (".gz" if gzipped else ""))
    if gzipped:
        with gzip.open(p, "wt") as fh:
            fh.write(text)
    else:
        p.write_text(text)
    return p


# --- parse_attributes -------------------------------------------------------

def test_parses_quoted_pairs():
    got = mod.parse_attributes('gene_id "YAL038W"; transcript_id "YAL038W_mRNA";')
    assert got == {"gene_id": "YAL038W", "transcript_id": "YAL038W_mRNA"}


def test_value_containing_spaces_is_kept_whole():
    """Descriptions contain spaces and semicolons; splitting on ';' would corrupt them."""
    got = mod.parse_attributes('gene_id "G1"; description "pyruvate kinase, cytosolic";')
    assert got["description"] == "pyruvate kinase, cytosolic"


def test_unquoted_attribute_is_ignored_not_fatal():
    got = mod.parse_attributes('gene_id "G1"; tag basic; transcript_id "T1";')
    assert got["gene_id"] == "G1"
    assert got["transcript_id"] == "T1"
    assert "tag" not in got


def test_empty_attribute_column():
    assert mod.parse_attributes("") == {}


# --- build_tx2gene ----------------------------------------------------------

def test_basic_extraction(tmp_path):
    p = write(tmp_path, gtf_line() + "\n")
    assert mod.build_tx2gene(p) == [("T1", "G1", "G1")]


def test_gene_name_used_when_present(tmp_path):
    attrs = 'gene_id "G1"; transcript_id "T1"; gene_name "CDC19";'
    p = write(tmp_path, gtf_line(attrs=attrs) + "\n")
    assert mod.build_tx2gene(p) == [("T1", "G1", "CDC19")]


def test_missing_gene_name_falls_back_to_gene_id(tmp_path):
    """Ensembl omits gene_name for unnamed ORFs; the column must not end up blank."""
    p = write(tmp_path, gtf_line() + "\n")
    assert mod.build_tx2gene(p)[0][2] == "G1"


def test_comment_lines_are_skipped(tmp_path):
    p = write(tmp_path, "#!genome-build R64-1-1\n#!genebuild\n" + gtf_line() + "\n")
    assert mod.build_tx2gene(p) == [("T1", "G1", "G1")]


def test_blank_lines_are_skipped(tmp_path):
    p = write(tmp_path, "\n\n" + gtf_line() + "\n\n")
    assert mod.build_tx2gene(p) == [("T1", "G1", "G1")]


def test_transcript_appearing_on_many_exons_is_emitted_once(tmp_path):
    """A transcript has one row per exon; the map must not gain duplicates."""
    text = "".join(
        gtf_line(feature="exon", attrs='gene_id "G1"; transcript_id "T1";') + "\n"
        for _ in range(5)
    )
    assert mod.build_tx2gene(write(tmp_path, text)) == [("T1", "G1", "G1")]


def test_rows_without_transcript_id_are_ignored(tmp_path):
    """Gene-level rows carry no transcript_id and must not produce a mapping."""
    text = gtf_line(feature="gene", attrs='gene_id "G1";') + "\n" + gtf_line() + "\n"
    assert mod.build_tx2gene(write(tmp_path, text)) == [("T1", "G1", "G1")]


def test_truncated_line_is_skipped_with_a_warning(tmp_path, capsys):
    text = "I\tsgd\ttranscript\t1\t100\n" + gtf_line() + "\n"
    rows = mod.build_tx2gene(write(tmp_path, text))
    assert rows == [("T1", "G1", "G1")]
    assert "skipping" in capsys.readouterr().err


def test_output_is_sorted_and_deterministic(tmp_path):
    """Stable ordering is what makes the downstream task cacheable."""
    text = "".join(
        gtf_line(attrs=f'gene_id "G{i}"; transcript_id "T{i}";') + "\n"
        for i in (3, 1, 2)
    )
    rows = mod.build_tx2gene(write(tmp_path, text))
    assert [r[0] for r in rows] == ["T1", "T2", "T3"]
    assert rows == mod.build_tx2gene(write(tmp_path, text, name="again.gtf"))


def test_gzipped_input_is_detected_by_content(tmp_path):
    """Detection reads the magic bytes, so a .gtf that is really gzipped still works."""
    p = write(tmp_path, gtf_line() + "\n", name="plain_name.gtf", gzipped=True)
    renamed = p.rename(tmp_path / "looks_plain.gtf")
    assert mod.build_tx2gene(renamed) == [("T1", "G1", "G1")]


# --- command line -----------------------------------------------------------

def test_cli_writes_expected_file(tmp_path):
    attrs = 'gene_id "G1"; transcript_id "T1"; gene_name "N1";'
    gtf = write(tmp_path, gtf_line(attrs=attrs) + "\n")
    out = tmp_path / "tx2gene.tsv"
    assert mod.main([str(gtf), "-o", str(out)]) == 0
    assert out.read_text() == "transcript_id\tgene_id\tgene_name\nT1\tG1\tN1\n"


def test_cli_no_header_option(tmp_path):
    gtf = write(tmp_path, gtf_line() + "\n")
    out = tmp_path / "tx2gene.tsv"
    mod.main([str(gtf), "-o", str(out), "--no-header"])
    assert out.read_text() == "T1\tG1\tG1\n"


def test_cli_fails_on_annotation_with_no_transcripts(tmp_path):
    """An empty map would produce an empty count matrix much later; fail here instead."""
    gtf = write(tmp_path, gtf_line(feature="gene", attrs='gene_id "G1";') + "\n")
    assert mod.main([str(gtf), "-o", str(tmp_path / "out.tsv")]) == 1


def test_cli_rejects_missing_file(tmp_path):
    with pytest.raises(SystemExit):
        mod.main([str(tmp_path / "nope.gtf")])


# --- against the real bundled annotation ------------------------------------

REAL_GTF = Path(__file__).resolve().parents[2] / "assets/test_data/reference/chrI.gtf.gz"


@pytest.mark.skipif(not REAL_GTF.exists(), reason="test data not present")
def test_real_chrI_annotation(tmp_path):
    rows = mod.build_tx2gene(REAL_GTF)
    assert len(rows) > 100
    assert all(len(r) == 3 and all(r) for r in rows)          # no empty fields
    assert len({r[0] for r in rows}) == len(rows)             # transcript IDs unique
    assert any(r[2] != r[1] for r in rows)                    # some real gene symbols
    assert ("YAL038W_mRNA", "YAL038W", "CDC19") in rows       # known gene, checked by hand


@pytest.mark.skipif(not REAL_GTF.exists(), reason="test data not present")
def test_script_runs_as_a_subprocess(tmp_path):
    """The pipeline invokes this on PATH, so check it works as an executable too."""
    out = tmp_path / "tx2gene.tsv"
    r = subprocess.run(
        [sys.executable, str(BIN / "make_tx2gene.py"), str(REAL_GTF), "-o", str(out)],
        capture_output=True, text=True, check=False,
    )
    assert r.returncode == 0, r.stderr
    assert "transcripts across" in r.stdout
    assert len(out.read_text().splitlines()) > 100
