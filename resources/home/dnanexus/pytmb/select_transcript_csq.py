#!/usr/bin/env python3
"""
Reduce each VCF record's VEP CSQ annotation to the entry for the TMB BED
transcript (column 5) whose region the variant overlaps, so pyTMB classifies
every variant on one defined transcript (MANE Select) instead of the worst
consequence across all transcripts.

Reads an uncompressed VCF on stdin and writes an uncompressed VCF to stdout.
Records are expected to be already restricted to the TMB BED regions.

Selection is by position: a record overlaps a BED interval if its REF span
overlaps it (the same rule as bcftools view -R --regions-overlap 1). VEP also
annotates nearby transcripts as upstream/downstream_gene_variant (e.g. a
variant in a STAT5A exon has a downstream entry for neighbouring STAT3); those
entries are ignored because the variant is not in that transcript's region.

- Records overlapping one BED transcript keep only that transcript's entry.
- Records overlapping the BED regions of two transcripts (only possible if two
  genes' exons overlap) keep the more severe of their entries, by the Sequence
  Ontology order below, and are counted in the summary.
- Records with no CSQ entry for the overlapped transcript, with no CSQ at all,
  or outside every BED interval are dropped, since pyTMB would otherwise count
  an unannotated variant as coding. They are written to --dropped for audit
  and counted in the summary on stderr.

Consequence terms are passed through unchanged (case preserved), so they match
the annotation YAML exactly.

Pure standard library; no dxpy. Python >= 3.8.
"""

import argparse
import bisect
import sys

# Sequence Ontology consequence order used by Ensembl VEP, most severe first.
# Only used if a variant overlaps the BED regions of two transcripts.
SO_ORDER = [
    "transcript_ablation",
    "splice_acceptor_variant",
    "splice_donor_variant",
    "stop_gained",
    "frameshift_variant",
    "stop_lost",
    "start_lost",
    "transcript_amplification",
    "feature_elongation",
    "feature_truncation",
    "inframe_insertion",
    "inframe_deletion",
    "missense_variant",
    "protein_altering_variant",
    "splice_donor_5th_base_variant",
    "splice_region_variant",
    "splice_donor_region_variant",
    "splice_polypyrimidine_tract_variant",
    "incomplete_terminal_codon_variant",
    "start_retained_variant",
    "stop_retained_variant",
    "synonymous_variant",
    "coding_sequence_variant",
    "mature_miRNA_variant",
    "5_prime_UTR_variant",
    "3_prime_UTR_variant",
    "non_coding_transcript_exon_variant",
    "intron_variant",
    "NMD_transcript_variant",
    "non_coding_transcript_variant",
    "coding_transcript_variant",
    "upstream_gene_variant",
    "downstream_gene_variant",
    "TFBS_ablation",
    "TFBS_amplification",
    "TF_binding_site_variant",
    "regulatory_region_ablation",
    "regulatory_region_amplification",
    "regulatory_region_variant",
    "intergenic_variant",
    "sequence_variant",
]
SO_RANK = {term: i for i, term in enumerate(SO_ORDER)}
UNKNOWN_RANK = len(SO_ORDER)


class BedIndex:
    """Per-chromosome BED intervals with their transcript, for overlap lookup."""

    def __init__(self, intervals):
        # intervals: {chrom: [(start0, end0, transcript), ...]}
        self._starts = {}
        self._intervals = {}
        self._max_len = {}
        for chrom, ivs in intervals.items():
            ivs = sorted(ivs)
            self._intervals[chrom] = ivs
            self._starts[chrom] = [iv[0] for iv in ivs]
            self._max_len[chrom] = max(iv[1] - iv[0] for iv in ivs)
        self.transcripts = {iv[2] for ivs in intervals.values() for iv in ivs}

    def overlapping(self, chrom, pos, ref_len):
        """Transcripts whose interval overlaps the 1-based span [pos, pos+ref_len-1]."""
        ivs = self._intervals.get(chrom)
        if not ivs:
            return set()
        end1 = pos + max(ref_len, 1) - 1
        starts = self._starts[chrom]
        # 0-based half-open [s, e) overlaps 1-based [pos, end1] iff s < end1 and e >= pos
        j = bisect.bisect_left(starts, end1) - 1
        lowest_start = pos - 1 - self._max_len[chrom]
        hits = set()
        while j >= 0 and starts[j] >= lowest_start:
            s, e, transcript = ivs[j]
            if e >= pos:
                hits.add(transcript)
            j -= 1
        return hits


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument(
        "--bed",
        required=True,
        help="TMB BED: chrom, start, end, gene, transcript (e.g. NM_000546.6)[, ...]",
    )
    parser.add_argument(
        "--csq-tag", default="CSQ", help="INFO tag holding VEP annotations"
    )
    parser.add_argument(
        "--dropped",
        help="Optional TSV path listing records dropped and why",
    )
    return parser.parse_args(argv)


def read_bed(bed_path):
    """Return a BedIndex of the BED's intervals and their column-5 transcripts."""
    intervals = {}
    with open(bed_path) as fh:
        for n, line in enumerate(fh, 1):
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 5 or not fields[4]:
                raise SystemExit(
                    f"Error: {bed_path} line {n} has no transcript ID in column 5. "
                    "The TMB BED must be chrom, start, end, gene, transcript[, ...]."
                )
            try:
                start, end = int(fields[1]), int(fields[2])
            except ValueError:
                raise SystemExit(f"Error: {bed_path} line {n} has non-integer coordinates")
            intervals.setdefault(fields[0], []).append((start, end, fields[4]))
    if not intervals:
        raise SystemExit(f"Error: no intervals found in {bed_path}")
    return BedIndex(intervals)


def csq_format(header_line, tag):
    """Return the list of CSQ subfield names from its ##INFO header line."""
    if "Format: " not in header_line:
        raise SystemExit(f"Error: ##INFO header for {tag} has no 'Format: ' description")
    fmt = header_line.split("Format: ", 1)[1]
    fmt = fmt.split('"', 1)[0]
    return fmt.split("|")


def entry_rank(consequence):
    """Severity rank of a CSQ entry: that of its most severe '&'-joined term."""
    return min(SO_RANK.get(term, UNKNOWN_RANK) for term in consequence.split("&"))


def select_entry(csq_value, feature_idx, cons_idx, transcripts):
    """Return the CSQ entry (string) for one of *transcripts*, or None.

    If entries for more than one of *transcripts* are present, the most severe
    is returned (the first of equally severe entries, so output is
    deterministic).
    """
    matches = []
    for entry in csq_value.split(","):
        fields = entry.split("|")
        if len(fields) > feature_idx and fields[feature_idx] in transcripts:
            matches.append((entry, fields))
    if not matches:
        return None
    return min(matches, key=lambda m: entry_rank(m[1][cons_idx]))[0]


def process(vcf_in, vcf_out, bed_index, tag, dropped_out=None):
    """Filter the VCF stream. Returns a dict of counts."""
    counts = {
        "records": 0,
        "kept": 0,
        "outside_bed": 0,
        "no_csq": 0,
        "no_transcript_csq": 0,
        "multi_transcript": 0,
    }
    feature_idx = cons_idx = None
    prefix = tag + "="

    def drop(reason, where, transcripts=()):
        counts[reason] += 1
        if dropped_out:
            dropped_out.write(f"{where}\t{reason}\t{','.join(sorted(transcripts))}\n")

    for line in vcf_in:
        if line.startswith("##"):
            if line.startswith(f"##INFO=<ID={tag},"):
                fmt = csq_format(line, tag)
                for name in ("Feature", "Consequence"):
                    if name not in fmt:
                        raise SystemExit(f"Error: {tag} has no '{name}' subfield")
                feature_idx = fmt.index("Feature")
                cons_idx = fmt.index("Consequence")
            vcf_out.write(line)
            continue
        if line.startswith("#"):
            if feature_idx is None:
                raise SystemExit(f"Error: no ##INFO header for {tag} in the input VCF")
            vcf_out.write(line)
            continue

        counts["records"] += 1
        fields = line.rstrip("\n").split("\t")
        chrom, pos, ref = fields[0], int(fields[1]), fields[3]
        where = f"{chrom}\t{fields[1]}\t{ref}\t{fields[4]}"

        transcripts = bed_index.overlapping(chrom, pos, len(ref))
        if not transcripts:
            drop("outside_bed", where)
            continue

        info = fields[7].split(";")
        csq_pos = next((i for i, kv in enumerate(info) if kv.startswith(prefix)), None)
        if csq_pos is None:
            drop("no_csq", where)
            continue

        chosen = select_entry(info[csq_pos][len(prefix):], feature_idx, cons_idx, transcripts)
        if chosen is None:
            drop("no_transcript_csq", where, transcripts)
            continue
        if len(transcripts) > 1:
            counts["multi_transcript"] += 1

        info[csq_pos] = prefix + chosen
        fields[7] = ";".join(info)
        vcf_out.write("\t".join(fields) + "\n")
        counts["kept"] += 1

    return counts


def main(argv=None):
    args = parse_args(argv)
    bed_index = read_bed(args.bed)
    dropped_out = open(args.dropped, "w") if args.dropped else None
    try:
        if dropped_out:
            dropped_out.write("CHROM\tPOS\tREF\tALT\treason\tBED_transcripts\n")
        counts = process(sys.stdin, sys.stdout, bed_index, args.csq_tag, dropped_out)
    finally:
        if dropped_out:
            dropped_out.close()
    sys.stderr.write(
        f"select_transcript_csq: {len(bed_index.transcripts)} BED transcripts; "
        f"{counts['records']} records in, {counts['kept']} kept; dropped: "
        f"{counts['no_transcript_csq']} no annotation for the overlapped BED transcript, "
        f"{counts['no_csq']} no {args.csq_tag}, {counts['outside_bed']} outside BED; "
        f"{counts['multi_transcript']} overlapping two BED transcripts (most severe kept)\n"
    )


if __name__ == "__main__":
    main()
