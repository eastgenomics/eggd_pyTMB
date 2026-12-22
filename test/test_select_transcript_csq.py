"""Unit tests for resources/home/dnanexus/pytmb/select_transcript_csq.py.

Run from the repo root:  python3 -m unittest discover -s test
"""

import io
import os
import sys
import tempfile
import unittest

sys.path.insert(
    0,
    os.path.join(os.path.dirname(__file__), "..", "resources", "home", "dnanexus", "pytmb"),
)
import select_transcript_csq as stc  # noqa: E402

CSQ_HEADER = (
    '##INFO=<ID=CSQ,Number=.,Type=String,Description="Consequence annotations from '
    'Ensembl VEP. Format: Allele|SYMBOL|Consequence|IMPACT|Feature|gnomADe_AF">\n'
)
HEADER = (
    "##fileformat=VCFv4.2\n"
    + CSQ_HEADER
    + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
)

# 0-based half-open BED intervals (as in the TMB BED)
BED = {
    # STAT5A exon and neighbouring STAT3 exon on chr17 (adjacent genes)
    "17": [
        (1000, 1100, "NM_STAT5A.2"),
        (8000, 8100, "NM_STAT3.3"),
        # two genes whose exons overlap (not in the current BED; fallback case)
        (20000, 20100, "NM_GENEA.1"),
        (20050, 20150, "NM_GENEB.1"),
    ],
    "7": [(500, 600, "NM_CUX1.4")],
}


def record(pos, csq, chrom="17", ref="A", alt="C"):
    info = "DP=100" + (f";CSQ={csq}" if csq is not None else "")
    return f"{chrom}\t{pos}\t.\t{ref}\t{alt}\t.\tPASS\t{info}\tGT\t0/1\n"


def run(vcf_text, bed=None):
    out = io.StringIO()
    dropped = io.StringIO()
    counts = stc.process(io.StringIO(vcf_text), out, stc.BedIndex(bed or BED), "CSQ", dropped)
    return out.getvalue(), dropped.getvalue(), counts


def csq_of(vcf_text):
    return [
        line.split("\t")[7].split("CSQ=")[1]
        for line in vcf_text.splitlines()
        if not line.startswith("#")
    ]


class TestBedIndex(unittest.TestCase):
    def test_overlap_boundaries(self):
        idx = stc.BedIndex({"1": [(100, 200, "T1")]})
        # 0-based [100, 200) is 1-based 101..200
        self.assertEqual(idx.overlapping("1", 100, 1), set())
        self.assertEqual(idx.overlapping("1", 101, 1), {"T1"})
        self.assertEqual(idx.overlapping("1", 200, 1), {"T1"})
        self.assertEqual(idx.overlapping("1", 201, 1), set())
        self.assertEqual(idx.overlapping("2", 150, 1), set())

    def test_deletion_starting_before_interval_overlaps(self):
        idx = stc.BedIndex({"1": [(100, 200, "T1")]})
        # REF spans 98..101, reaching the first base of the interval
        self.assertEqual(idx.overlapping("1", 98, 4), {"T1"})
        self.assertEqual(idx.overlapping("1", 97, 4), set())

    def test_lookup_with_long_earlier_interval(self):
        idx = stc.BedIndex({"1": [(0, 10000, "LONG"), (5000, 5010, "SHORT")]})
        self.assertEqual(idx.overlapping("1", 9000, 1), {"LONG"})
        self.assertEqual(idx.overlapping("1", 5005, 1), {"LONG", "SHORT"})


class TestSelectTranscriptCsq(unittest.TestCase):
    def test_neighbouring_gene_entry_ignored(self):
        # Variant in the STAT5A exon; VEP also gives STAT3 (a BED transcript) a
        # downstream entry. The STAT5A entry must be kept, by position.
        csq = (
            "C|STAT3|downstream_gene_variant|MODIFIER|NM_STAT3.3|,"
            "C|STAT5A|missense_variant|MODERATE|NM_STAT5A.2|"
        )
        out, _, counts = run(HEADER + record(1050, csq))
        self.assertEqual(csq_of(out), ["C|STAT5A|missense_variant|MODERATE|NM_STAT5A.2|"])
        self.assertEqual(counts["multi_transcript"], 0)

    def test_position_not_severity_decides(self):
        # Variant in the STAT3 exon, where STAT3 is intronic-ish but the
        # neighbouring transcript's entry is more severe: the overlapped
        # transcript's entry is still the one kept.
        csq = (
            "C|STAT5A|stop_gained|HIGH|NM_STAT5A.2|,"
            "C|STAT3|synonymous_variant|LOW|NM_STAT3.3|"
        )
        out, _, _ = run(HEADER + record(8050, csq))
        self.assertEqual(csq_of(out), ["C|STAT3|synonymous_variant|LOW|NM_STAT3.3|"])

    def test_keeps_bed_transcript_not_worst_and_preserves_case(self):
        # Worst consequence is missense on a non-BED transcript (the CUX1 case);
        # the BED transcript's UTR entry is kept, in VEP's original case.
        csq = (
            "C|CUX1|missense_variant|MODERATE|NM_OTHER.1|,"
            "C|CUX1|3_prime_UTR_variant|MODIFIER|NM_CUX1.4|"
        )
        out, dropped, counts = run(HEADER + record(550, csq, chrom="7"))
        self.assertEqual(csq_of(out), ["C|CUX1|3_prime_UTR_variant|MODIFIER|NM_CUX1.4|"])
        self.assertEqual(counts["kept"], 1)
        self.assertEqual(dropped, "")

    def test_overlapping_genes_fall_back_to_most_severe(self):
        csq = (
            "C|GENEA|synonymous_variant|LOW|NM_GENEA.1|,"
            "C|GENEB|stop_gained&splice_region_variant|HIGH|NM_GENEB.1|"
        )
        out, _, counts = run(HEADER + record(20075, csq))
        self.assertEqual(
            csq_of(out), ["C|GENEB|stop_gained&splice_region_variant|HIGH|NM_GENEB.1|"]
        )
        self.assertEqual(counts["multi_transcript"], 1)

    def test_drops_record_without_overlapped_transcript_annotation(self):
        # In the STAT5A exon but only annotated on STAT3 (and a non-BED transcript)
        csq = (
            "C|STAT3|downstream_gene_variant|MODIFIER|NM_STAT3.3|,"
            "C|X|intron_variant|MODIFIER|NM_X.1|"
        )
        out, dropped, counts = run(HEADER + record(1050, csq))
        self.assertEqual(csq_of(out), [])
        self.assertEqual(counts["no_transcript_csq"], 1)
        self.assertIn("no_transcript_csq\tNM_STAT5A.2", dropped)

    def test_drops_record_outside_bed(self):
        csq = "C|STAT5A|intron_variant|MODIFIER|NM_STAT5A.2|"
        out, dropped, counts = run(HEADER + record(5000, csq))
        self.assertEqual(csq_of(out), [])
        self.assertEqual(counts["outside_bed"], 1)
        self.assertIn("outside_bed", dropped)

    def test_drops_record_without_csq(self):
        out, dropped, counts = run(HEADER + record(1050, None))
        self.assertEqual(csq_of(out), [])
        self.assertEqual(counts["no_csq"], 1)
        self.assertIn("no_csq", dropped)

    def test_transcript_version_must_match(self):
        csq = "C|STAT5A|missense_variant|MODERATE|NM_STAT5A.1|"
        out, _, counts = run(HEADER + record(1050, csq))
        self.assertEqual(csq_of(out), [])
        self.assertEqual(counts["no_transcript_csq"], 1)

    def test_header_and_other_info_fields_unchanged(self):
        csq = "C|STAT5A|missense_variant|MODERATE|NM_STAT5A.2|0.001"
        out, _, _ = run(HEADER + record(1050, csq))
        self.assertTrue(out.startswith(HEADER))
        self.assertIn("\tDP=100;CSQ=", out)

    def test_missing_csq_header_is_an_error(self):
        vcf = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        with self.assertRaises(SystemExit):
            run(vcf)


class TestReadBed(unittest.TestCase):
    def _bed(self, text):
        fh = tempfile.NamedTemporaryFile("w", suffix=".bed", delete=False)
        fh.write(text)
        fh.close()
        self.addCleanup(os.unlink, fh.name)
        return fh.name

    def test_requires_column_5(self):
        with self.assertRaises(SystemExit):
            stc.read_bed(self._bed("1\t100\t200\tGENE\n"))

    def test_reads_intervals_and_transcripts(self):
        idx = stc.read_bed(
            self._bed("1\t100\t200\tA\tNM_1.1\t1\n1\t300\t400\tA\tNM_1.1\t2\n2\t5\t9\tB\tNM_2.3\t1\n")
        )
        self.assertEqual(idx.transcripts, {"NM_1.1", "NM_2.3"})
        self.assertEqual(idx.overlapping("1", 350, 1), {"NM_1.1"})
        self.assertEqual(idx.overlapping("2", 7, 1), {"NM_2.3"})


if __name__ == "__main__":
    unittest.main()
