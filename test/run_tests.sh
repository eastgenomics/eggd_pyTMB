#!/bin/bash
# Tests for the input checks and the transcript selection step in src/code.sh.
#
# Usage: bash test/run_tests.sh
#
# Needs bash, awk, gzip and bcftools with its plugins (the app uses 1.22 from
# its htslib asset). Set BCFTOOLS_PLUGINS if the plugins are not in
# /usr/local/libexec/bcftools/. Fixtures are written to a temporary directory.
# Exits non-zero if any test fails.

REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"

# code.sh only defines functions (DNAnexus calls main) and turns on set -ex.
# shellcheck source=SCRIPTDIR/../src/code.sh
source "${REPO}/src/code.sh"
set +ex
set -o pipefail

if ! command -v bcftools > /dev/null; then
    echo "Error: bcftools not found" >&2
    exit 1
fi

WORK="$(mktemp -d)"
trap 'rm -rf "${WORK}"' EXIT
cd "${WORK}" || exit 1

PASSED=0
FAILED=0

# expect <ok|fail> <test name> <command...>
# Runs the command and checks its exit status. On a mismatch, prints its output.
expect() {
    local want="$1" name="$2"
    shift 2
    local got=ok
    "$@" > out.txt 2>&1 || got=fail
    if [[ "${got}" == "${want}" ]]; then
        PASSED=$((PASSED + 1))
        echo "ok    ${name}"
    else
        FAILED=$((FAILED + 1))
        echo "FAIL  ${name} (expected ${want}, got ${got})"
        sed 's/^/      /' out.txt
    fi
}

# same <test name> <expected> <actual>
same() {
    if [[ "$2" == "$3" ]]; then
        PASSED=$((PASSED + 1))
        echo "ok    $1"
    else
        FAILED=$((FAILED + 1))
        echo "FAIL  $1"
        echo "      expected: $2"
        echo "      actual:   $3"
    fi
}

tsv() { printf '%s\n' "$@" | tr ' ' '\t'; }


echo "== write_tmb_transcripts"
tsv "1 100 200 NM_000001.1" "1 300 400 NM_000001.1" "2 50 90 NM_000002.3" > valid.bed
expect ok "versioned RefSeq IDs in column 4" write_tmb_transcripts valid.bed tx.txt
same "transcript list is sorted and unique" "NM_000001.1 NM_000002.3" "$(tr '\n' ' ' < tx.txt | sed 's/ $//')"
tsv "1 100 200 ENST00000269305.9 extra" > enst.bed
expect ok "Ensembl ID, extra columns ignored" write_tmb_transcripts enst.bed tx.txt
tsv "1 100 200 NR_001566.3" > nr.bed
expect ok "non-coding RefSeq ID (NR_)" write_tmb_transcripts nr.bed tx.txt
tsv "1 100 200 TP53 NM_000546.6 1" > symbols.bed
expect fail "gene symbol in column 4 (symbols BED layout)" write_tmb_transcripts symbols.bed tx.txt
tsv "1 100 200" > three_col.bed
expect fail "three-column BED" write_tmb_transcripts three_col.bed tx.txt
tsv "1 100 200 NM_000546" > unversioned.bed
expect fail "unversioned transcript ID" write_tmb_transcripts unversioned.bed tx.txt
printf '1\t100\t200\tNM_000546.6\r\n' > crlf.bed
expect fail "Windows line endings" write_tmb_transcripts crlf.bed tx.txt
: > empty.bed
expect fail "empty BED" write_tmb_transcripts empty.bed tx.txt


echo "== check_no_transcript_overlaps"
expect ok "no overlaps" check_no_transcript_overlaps valid.bed overlaps.txt
tsv "1 100 200 NM_1.1" "1 150 250 NM_1.1" > same_tx.bed
expect ok "overlap within one transcript" check_no_transcript_overlaps same_tx.bed overlaps.txt
tsv "1 100 200 NM_1.1" "1 200 300 NM_2.1" > touching.bed
expect ok "end-to-end contact is not an overlap" check_no_transcript_overlaps touching.bed overlaps.txt
tsv "1 100 200 NM_1.1" "2 150 250 NM_2.1" > other_chrom.bed
expect ok "same coordinates on different chromosomes" check_no_transcript_overlaps other_chrom.bed overlaps.txt
tsv "1 100 200 NM_1.1" "1 199 300 NM_2.1" > cross.bed
expect fail "1 bp overlap between transcripts" check_no_transcript_overlaps cross.bed overlaps.txt
same "overlap reported as the merged cluster" "1:100-300" "$(cat overlaps.txt)"
tsv "1 100 500 NM_1.1" "1 150 200 NM_1.1" "1 300 400 NM_2.1" > nested.bed
expect fail "interval nested in another transcript's long interval" check_no_transcript_overlaps nested.bed overlaps.txt
tsv "1 100 200 NM_1.1" "2 5 9 NM_3.1" "2 8 20 NM_4.1" > last.bed
expect fail "overlap in the last cluster only" check_no_transcript_overlaps last.bed overlaps.txt
tsv "1 300 400 NM_2.1" "1 100 200 NM_1.1" "1 350 450 NM_3.1" > unsorted.bed
expect fail "overlap in an unsorted BED" check_no_transcript_overlaps unsorted.bed overlaps.txt


echo "== check_annotation_yaml"
printf 'tag: ""\nsep: "&"\n' > tag_empty.yml
expect ok 'tag: ""' check_annotation_yaml tag_empty.yml tag_empty.yml
printf "tag: ''\nsep: '&'\n" > tag_single.yml
expect ok "tag: ''" check_annotation_yaml tag_single.yml tag_single.yml
printf 'tag: ""   # split INFO tags\n' > tag_comment.yml
expect ok 'tag: "" with a comment' check_annotation_yaml tag_comment.yml tag_comment.yml
printf 'tag: "CSQ"\nsep: "&"\n' > tag_csq.yml
expect fail 'tag: "CSQ"' check_annotation_yaml tag_csq.yml tag_csq.yml
printf 'sep: "&"\n' > tag_missing.yml
expect fail "no tag line" check_annotation_yaml tag_missing.yml tag_missing.yml


echo "== check_chr_consistency"
# Stand-in for samtools, so no BAM is needed: prints an @SQ header line.
# shellcheck disable=SC2329  # called by check_chr_consistency in src/code.sh
samtools() { printf '@HD\tVN:1.6\n@SQ\tSN:%s\tLN:1000\n' "${BAM_CHR}"; }
BAM_CHR=1
printf '1\tHAVANA\texon\t101\t200\t.\t+\t.\tgene_id "G1";\n' | gzip > nochr.gtf.gz
vcf_header() {  # vcf_header <contig name, or "" for no ##contig line>
    echo '##fileformat=VCFv4.2'
    [[ -n "$1" ]] && echo "##contig=<ID=$1,length=1000>"
    echo '##INFO=<ID=CSQ,Number=.,Type=String,Description="Consequence annotations from Ensembl VEP. Format: Allele|SYMBOL|Consequence|Feature|gnomADe_AF">'
    echo '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">'
    printf '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n'
}
vcf_header 1 > nochr.vcf
printf '1\t150\t.\tC\tT\t.\tPASS\tCSQ=T|G1|missense_variant|NM_000001.1|\tGT\t0/1\n' >> nochr.vcf
vcf_header chr1 > chr.vcf
printf 'chr1\t150\t.\tC\tT\t.\tPASS\tCSQ=T|G1|missense_variant|NM_000001.1|\tGT\t0/1\n' >> chr.vcf
vcf_header "" > nocontig_chr.vcf
printf 'chr1\t150\t.\tC\tT\t.\tPASS\tCSQ=T|G1|missense_variant|NM_000001.1|\tGT\t0/1\n' >> nocontig_chr.vcf
expect ok "BED, GTF, BAM and VCF all without chr" check_chr_consistency valid.bed x.bam nochr.gtf.gz nochr.vcf
expect fail "VCF with chr, others without" check_chr_consistency valid.bed x.bam nochr.gtf.gz chr.vcf
expect fail "VCF without ##contig lines falls back to the first record" check_chr_consistency valid.bed x.bam nochr.gtf.gz nocontig_chr.vcf
BAM_CHR=chr1
expect fail "BAM with chr, others without" check_chr_consistency valid.bed x.bam nochr.gtf.gz nochr.vcf
unset -f samtools


echo "== select_tmb_transcripts"
# NM_A.1 and NM_B.2 are the TMB BED transcripts.
printf 'NM_A.1\nNM_B.2\n' > transcripts.txt
vcf_header 1 > regions.vcf
{
    # in NM_A.1, also annotated on neighbouring NM_B.2: one record each
    printf '1\t100\t.\tC\tT\t.\tPASS\tCSQ=T|A|missense_variant|NM_A.1|,T|B|downstream_gene_variant|NM_B.2|\tGT\t0/1\n'
    # only annotated on a transcript not in the BED: dropped
    printf '1\t200\t.\tC\tT\t.\tPASS\tCSQ=T|X|missense_variant|NM_X.1|\tGT\t0/1\n'
    # no CSQ: dropped
    printf '1\t300\t.\tC\tT\t.\tPASS\t.\tGT\t0/1\n'
    # UTR on the BED transcript, missense on another: UTR kept, case preserved
    printf '1\t400\t.\tC\tT\t.\tPASS\tCSQ=T|A|missense_variant|NM_X.1|,T|A|3_prime_UTR_variant|NM_A.1|0.2\tGT\t0/1\n'
    # several consequence terms on one transcript stay together
    printf '1\t500\t.\tC\tT\t.\tPASS\tCSQ=T|A|splice_region_variant&intron_variant|NM_A.1|\tGT\t0/1\n'
    # different transcript version from the BED: dropped
    printf '1\t600\t.\tC\tT\t.\tPASS\tCSQ=T|A|missense_variant|NM_A.2|\tGT\t0/1\n'
} >> regions.vcf
expect ok "split-vep runs" select_tmb_transcripts regions.vcf transcripts.txt split.vcf.gz
same "records kept, one per BED transcript entry" \
    "100 NM_A.1 missense_variant|100 NM_B.2 downstream_gene_variant|400 NM_A.1 3_prime_UTR_variant|500 NM_A.1 splice_region_variant&intron_variant" \
    "$(bcftools query -f '%POS %Feature %Consequence\n' split.vcf.gz | paste -sd'|')"
same "gnomAD field split from the kept entry" "." \
    "$(bcftools query -i 'POS=100 && Feature="NM_A.1"' -f '%gnomADe_AF\n' split.vcf.gz)"
same "gnomAD field from the BED transcript's entry, not the other one" "0.2" \
    "$(bcftools query -i 'POS=400' -f '%gnomADe_AF\n' split.vcf.gz)"


echo "== check_transcript_versions"
# BED transcripts: NM_A.1 and NM_B.2 (transcripts.txt, written above).
csq_vcf() {  # csq_vcf <file> <CSQ value per record...>; "." for no CSQ
    local out="$1" pos=100 csq
    shift
    vcf_header 1 > "${out}"
    for csq in "$@"; do
        if [[ "${csq}" == "." ]]; then
            printf '1\t%s\t.\tC\tT\t.\tPASS\t.\tGT\t0/1\n' "${pos}" >> "${out}"
        else
            printf '1\t%s\t.\tC\tT\t.\tPASS\tCSQ=%s\tGT\t0/1\n' "${pos}" "${csq}" >> "${out}"
        fi
        pos=$((pos + 100))
    done
}
csq_vcf v_exact.vcf "T|A|missense_variant|NM_A.1|" "T|B|missense_variant|NM_B.2|"
expect ok "BED versions match the VCF" check_transcript_versions v_exact.vcf transcripts.txt
csq_vcf v_shift.vcf "T|A|missense_variant|NM_A.1|" "T|B|missense_variant|NM_B.1|"
expect fail "BED NM_B.2, VCF only NM_B.1" check_transcript_versions v_shift.vcf transcripts.txt
same "mismatch reported with both versions" "NM_B.2 (TMB BED) annotated in the VCF only as NM_B.1" \
    "$(check_transcript_versions v_shift.vcf transcripts.txt 2>&1 | tail -n1)"
csq_vcf v_absent.vcf "T|A|missense_variant|NM_A.1|"
expect ok "BED transcript with no variant in the sample" check_transcript_versions v_absent.vcf transcripts.txt
csq_vcf v_empty.vcf
expect ok "VCF with no records" check_transcript_versions v_empty.vcf transcripts.txt
csq_vcf v_both.vcf "T|B|missense_variant|NM_B.1|,T|B|missense_variant|NM_B.2|"
expect ok "VCF has the BED version and another" check_transcript_versions v_both.vcf transcripts.txt
csq_vcf v_other.vcf "T|X|missense_variant|NM_X.1|,T|X|missense_variant|NM_X.2|" "."
expect ok "other versions of non-BED transcripts, and a site with no CSQ" check_transcript_versions v_other.vcf transcripts.txt


echo
echo "${PASSED} passed, ${FAILED} failed"
[[ "${FAILED}" -eq 0 ]]
