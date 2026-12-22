#!/bin/bash
# eggd_pyTMB

# prefixes all lines of commands written to stdout with datetime
PS4='\000[$(date)]\011'
export TZ=Europe/London
# The following line causes bash to exit at any point if there is any error
# and to output each line as it is executed -- useful for debugging
set -exo pipefail


# Writes a TMB report populated with NA values, used as a fallback when
# effective genome size or pyTMB itself fails to produce a valid result.
# Usage: _create_na_tmb_report <output_file> <input_vcf> <vaf> <maf> <min_depth> <min_alt_depth> <effective_genome_size> <vcf_yaml> <annotation_yaml> [sample_name]
_create_na_tmb_report() {
    local output_file="$1"
    local input_vcf="$2"
    local vaf_val="$3"
    local maf_val="$4"
    local min_depth_val="$5"
    local min_alt_depth_val="$6"
    local egs="$7"
    local vcf_yaml="${8:-None}"
    local annotation_yaml="${9:-None}"
    local sample_name="${10:-None}"


    if [[ -z "$output_file" || -z "$input_vcf" || -z "$vaf_val" || -z "$maf_val" || -z "$min_depth_val" || -z "$min_alt_depth_val" || -z "$egs" ]]; then
        echo "Usage: _create_na_tmb_report <output_file> <input_vcf> <vaf> <maf> <min_depth> <min_alt_depth> <effective_genome_size> <vcf_yaml> <annotation_yaml> [sample_name]" >&2
        return 1
    fi

    cat > "$output_file" <<EOF
pyTMB version= 1.6.0
When= $(date +%Y-%m-%d)

Input= ${input_vcf}
Sample= ${sample_name}

Config caller= ${vcf_yaml}
Config databases= ${annotation_yaml}
 
Filters:
-------
VAF= ${vaf_val}
MAF= ${maf_val}
minDepth= ${min_depth_val}
minAltDepth= ${min_alt_depth_val}
filterLowQual= True
filterIndels= False
filterCoding= False
filterNonCoding= True
filterSplice= True
filterSyn= True
filterNonSyn= False
filterCancerHotspot= False
filterPolym= True

Filter statistics:
------------------
  QUAL= NA
  VAF= NA
  DEPTH= NA
  SPLICING= NA
  NONCODING= NA
  SYN= NA

Total number of variants= NA
Non-informative variants= NA
Variants after filters= NA
Effective Genome Size= ${egs}

TMB= NA
TMB_95CI_low= NA
TMB_95CI_high= NA
EOF

    echo "Written: ${output_file}"
}

# check_chr_consistency <bed_path> <bam_path> <gtf_path> <vcf_path>
# Verifies that BED, BAM, GTF and VCF files all use the same chromosome
# naming convention (either all "chr"-prefixed or all without prefix).
# A VCF named differently from the BED would match no TMB region, giving a
# TMB of 0 with no error.
# Returns 0 if consistent, 1 otherwise (with details printed to stderr).
check_chr_consistency() {
    local bed_path="$1"
    local bam_path="$2"
    local gtf_path="$3"
    local vcf_path="$4"

    local bed_chr gtf_chr bam_chr vcf_chr
    local bed_style gtf_style bam_style vcf_style

    # Extract a representative chromosome name from each file
    bed_chr=$(head -n1 "${bed_path}" | cut -f1)
    gtf_chr=$(zgrep -v -E '^#' "${gtf_path}" | head -n1 | cut -f1)
    bam_chr=$(samtools view -H "${bam_path}" | awk -F'\t' '/^@SQ/{for(i=1;i<=NF;i++) if ($i ~ /^SN:/) {print substr($i,4); exit}}')
    # VCF: first ##contig ID in the header, else the first record's CHROM
    vcf_chr=$(bcftools view -h "${vcf_path}" | awk '/^##contig=<ID=/{sub(/^##contig=<ID=/, ""); sub(/[,>].*/, ""); print; exit}')
    if [[ -z "${vcf_chr}" ]]; then
        vcf_chr=$(bcftools view -H "${vcf_path}" | head -n1 | cut -f1)
    fi

    if [[ -z "${bed_chr}" || -z "${gtf_chr}" || -z "${bam_chr}" || -z "${vcf_chr}" ]]; then
        echo "Error: could not determine chromosome naming from one or more files" >&2
        echo "  bed_chr='${bed_chr}' gtf_chr='${gtf_chr}' bam_chr='${bam_chr}' vcf_chr='${vcf_chr}'" >&2
        return 1
    fi

    # Classify each as "chr" or "nochr" style
    [[ "${bed_chr}" == chr* ]] && bed_style="chr" || bed_style="nochr"
    [[ "${gtf_chr}" == chr* ]] && gtf_style="chr" || gtf_style="nochr"
    [[ "${bam_chr}" == chr* ]] && bam_style="chr" || bam_style="nochr"
    [[ "${vcf_chr}" == chr* ]] && vcf_style="chr" || vcf_style="nochr"

    if [[ "${bed_style}" != "${gtf_style}" || "${bed_style}" != "${bam_style}" \
          || "${bed_style}" != "${vcf_style}" ]]; then
        echo "Error: chromosome naming mismatch between BED, GTF, BAM and VCF files" >&2
        echo "  BED (${bed_chr}) -> ${bed_style}" >&2
        echo "  GTF (${gtf_chr}) -> ${gtf_style}" >&2
        echo "  BAM (${bam_chr}) -> ${bam_style}" >&2
        echo "  VCF (${vcf_chr}) -> ${vcf_style}" >&2
        return 1
    fi

    echo "Chromosome naming consistent across BED, GTF, BAM and VCF (${bed_style})"
    return 0
}

# write_tmb_transcripts <bed_path> <transcripts_out>
# Writes the TMB BED's transcripts (column 4, sorted, unique) to
# <transcripts_out>. Column 4 must be a versioned transcript ID, which
# rejects a BED with gene symbols in column 4.
# Returns 0 if valid, 1 otherwise (with details printed to stderr).
write_tmb_transcripts() {
    local bed_path="$1"
    local transcripts_out="$2"
    local id_re='^(NM_|NR_|XM_|XR_|ENST)[^[:space:]]*\.[0-9]+$'

    cut -f4 "${bed_path}" | sort -u > "${transcripts_out}"
    if [[ ! -s "${transcripts_out}" ]] || grep -qvE "${id_re}" "${transcripts_out}"; then
        echo "Error: column 4 of ${bed_path} must be a versioned transcript ID" \
            "(e.g. NM_000546.6); found:" >&2
        grep -vE "${id_re}" "${transcripts_out}" | head -n5 >&2
        return 1
    fi
    return 0
}

# check_no_transcript_overlaps <bed_path> <report_out>
# No two transcripts' intervals may overlap: a variant in both would get a
# record for each and could be counted twice. Intervals are clustered by
# overlap (end-to-end contact is not an overlap); each cluster holding more
# than one transcript is written to <report_out> as chrom:start-end.
# Returns 0 if there are none, 1 otherwise (with details printed to stderr).
check_no_transcript_overlaps() {
    local bed_path="$1"
    local report_out="$2"

    if ! cut -f1-4 "${bed_path}" | sort -k1,1 -k2,2n | awk -F'\t' '
            $1 != c || $2 >= e {
                if (n > 1) { print c ":" s "-" e; bad = 1 }
                c = $1; s = $2; e = $3; n = 0; delete seen
            }
            $3 > e { e = $3 }
            !($4 in seen) { seen[$4] = 1; n++ }
            END { if (n > 1) { print c ":" s "-" e; bad = 1 }; exit bad }' \
            > "${report_out}"; then
        echo "Error: intervals of different transcripts overlap in ${bed_path}:" >&2
        head -n5 "${report_out}" >&2
        return 1
    fi
    return 0
}

# check_annotation_yaml <yaml_path> <yaml_name>
# pyTMB must read the INFO tags split from CSQ (tag: ""). With tag: "CSQ"
# it would read the raw CSQ, with every transcript's entry, for each variant.
# Returns 0 if tag is empty, 1 otherwise (with details printed to stderr).
check_annotation_yaml() {
    local yaml_path="$1"
    local yaml_name="$2"

    if ! grep -qE "^tag:[[:space:]]*(\"\"|'')[[:space:]]*(#.*)?$" "${yaml_path}"; then
        echo "Error: ${yaml_name} must set tag: \"\" so pyTMB reads the INFO" \
            "tags split from CSQ" >&2
        return 1
    fi
    return 0
}

# check_transcript_versions <regions_vcf> <transcripts>
# Fails if VEP annotated a TMB BED transcript at a different version only
# (e.g. the BED has NM_000546.6 and the VCF's CSQ has NM_000546.5 but never
# .6), as after a VEP cache update without a matching TMB BED. Every variant
# on that transcript would otherwise be dropped and the TMB silently lowered.
# A BED transcript with no variant in the sample is not an error. Accessions
# are compared without their .N version suffix.
# Returns 0 if no mismatch, 1 otherwise (with details printed to stderr).
check_transcript_versions() {
    local regions_vcf="$1"
    local transcripts="$2"
    local mismatches

    export BCFTOOLS_PLUGINS="${BCFTOOLS_PLUGINS:-/usr/local/libexec/bcftools/}"
    if ! mismatches=$(bcftools +split-vep "${regions_vcf}" -a CSQ -d -f '%Feature\n' \
            | sort -u | awk '
                function base(id) { sub(/\.[0-9]+$/, "", id); return id }
                NR == FNR { bed[base($1)] = $1; next }
                !(base($1) in bed) { next }
                $1 == bed[base($1)] { found[base($1)] = 1; next }
                { other[base($1)] = other[base($1)] " " $1 }
                END {
                    for (b in other) if (!(b in found)) {
                        print bed[b] " (TMB BED) annotated in the VCF only as" other[b]
                    }
                }' "${transcripts}" -); then
        echo "Error: could not read CSQ Feature from ${regions_vcf}" >&2
        return 1
    fi
    if [[ -n "${mismatches}" ]]; then
        echo "Error: TMB BED transcript versions differ from the VEP" \
            "annotation in ${regions_vcf}; check the VEP cache matches the" \
            "TMB BED:" >&2
        echo "${mismatches}" | sort | head -n10 >&2
        return 1
    fi
    return 0
}

# select_tmb_transcripts <regions_vcf> <transcripts> <out_vcf>
# Splits CSQ into INFO tags for pyTMB, one record per CSQ entry (-d), keeping
# only entries for the TMB BED transcripts listed in <transcripts>. Each
# variant is then classified on its MANE Select transcript instead of the
# worst consequence across every transcript VEP annotated. Variants with no
# entry for a TMB BED transcript are dropped. A variant VEP also annotated on
# a neighbouring MANE Select gene (e.g. STAT3 within 5 kb of a STAT5A exon)
# gets a second, upstream/downstream_gene_variant record, which pyTMB removes
# as non-coding. No -s: the consequence terms keep VEP's own case, matching
# annotation_yaml exactly (split-vep -s worst lowercases them, e.g.
# 3_prime_utr_variant).
select_tmb_transcripts() {
    local regions_vcf="$1"
    local transcripts="$2"
    local out_vcf="$3"

    export BCFTOOLS_PLUGINS="${BCFTOOLS_PLUGINS:-/usr/local/libexec/bcftools/}"
    bcftools +split-vep "${regions_vcf}" -c - -a CSQ -d \
        -i "Feature=@${transcripts}" -Oz -o "${out_vcf}"
}

main() {

    dx-download-all-inputs --parallel


    mkdir -p /home/dnanexus/out/tmb_report
    # Check chromosome naming consistency between BED, BAM, GTF and VCF files.
    # Fail early if inconsistent to avoid downstream errors in pyEffGenomeSize and pyTMB.
    if ! check_chr_consistency "${bed_path}" "${bam_path}" "${gtf_path}" "${vcf_path}"; then
        echo "Error: chromosome naming check failed — see output above" >&2
        exit 1
    fi

    # Derive sample name by stripping pipeline suffix from VCF filename
    # The VCF filename is stripped after the first underscore, which is assumed to be the sample name.
    # e.g if the VCF prefix is "AA-BB-CC_tnhaplotyper2", then SAMPLE="AA-BB-CC".
    SAMPLE="${vcf_prefix%%_*}"

    # Place BAM index at the exact path mosdepth/htslib derives from the BAM path
    BAI_PATH="${bam_path}.bai"
    mv "${bam_bai_path}" "${BAI_PATH}"
    if [[ ! -f "${BAI_PATH}" ]]; then
        echo "Error: BAM index not found at ${BAI_PATH}" >&2
        exit 1
    fi

    # TMB regions: the TMB BED (MANE Select coding exons +/-5 bp) reduced to
    # sorted, merged chrom/start/end. Merging joins intervals that overlap
    # after padding (e.g. closely spaced MUC16 exons), so the total region
    # size in the log isn't double counted. The same regions define both the
    # effective genome size and which variants are counted.
    TMB_REGIONS="/home/dnanexus/tmb_regions.bed"
    cut -f1-3 "${bed_path}" | sort -k1,1 -k2,2n | bedtools merge -i - > "${TMB_REGIONS}"
    if [[ ! -s "${TMB_REGIONS}" ]]; then
        echo "Error: no regions in TMB BED ${bed_path}" >&2
        exit 1
    fi

    # Validate the TMB BED and annotation YAML before the slow steps
    TRANSCRIPTS="/home/dnanexus/tmb_transcripts.txt"
    write_tmb_transcripts "${bed_path}" "${TRANSCRIPTS}" || exit 1
    check_no_transcript_overlaps "${bed_path}" /home/dnanexus/overlapping_transcripts.txt || exit 1
    check_annotation_yaml "${annotation_yaml_path}" "${annotation_yaml_name}" || exit 1

    # Run pyEffGenomeSize and extract effective genome size
    if ! EFF_OUTPUT=$(python3 -m pytmb.cli.run_effgenomesize \
    --bed "${TMB_REGIONS}" \
    --gtf "${gtf_path}" \
    --filterNonCoding \
    --bam "${bam_path}" \
    --minCoverage "${min_coverage}" \
    --minMapq "${min_mapquality}" \
    --oprefix "/home/dnanexus/out/${SAMPLE}" 2>&1); then
        echo "${EFF_OUTPUT}"
        echo "Error: pyEffGenomeSize failed — see output above" >&2
        exit 1
    fi
    echo "${EFF_OUTPUT}"

    # Extract effective genome size; fall back to a sentinel if the pipeline
    # finds no match, so set -e/pipefail doesn't kill the script here
    EFF_GENOME_SIZE=$(echo "${EFF_OUTPUT}" | grep "Effective Genome Size" | awk '{print $(NF-1)}') || EFF_GENOME_SIZE="NO_EFF_GENOME_SIZE"

    TMB_REPORT="/home/dnanexus/out/tmb_report/${SAMPLE}_TMB.txt"
    assay_vcf_yaml="/home/dnanexus/pytmb/config/${vcf_yaml}_vcf.yml"  # default to tnhaplotyper2 if not provided

    # 1. Restrict the VCF to the TMB regions. -R needs a bgzipped, indexed
    #    VCF; --regions-overlap 1 keeps a record if its REF span overlaps a
    #    region (so deletions starting just outside an exon are included).
    bcftools view -Oz -o input.vcf.gz "${vcf_path}"
    bcftools index -t input.vcf.gz

    bcftools view -R "${TMB_REGIONS}" --regions-overlap 1 input.vcf.gz \
        -Oz -o regions.vcf.gz

    # Fail if VEP annotated a BED transcript at a different version only
    check_transcript_versions regions.vcf.gz "${TRANSCRIPTS}" || exit 1

    # 2. Keep only the TMB BED transcripts' CSQ entries, split into INFO tags
    select_tmb_transcripts regions.vcf.gz "${TRANSCRIPTS}" split.vcf.gz

    N_REGION=$(bcftools view -H regions.vcf.gz | wc -l)
    N_SITES=$(bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\n' split.vcf.gz | sort -u | wc -l)
    N_RECORDS=$(bcftools view -H split.vcf.gz | wc -l)
    echo "TMB BED transcripts: $(wc -l < "${TRANSCRIPTS}")"
    echo "VCF records in TMB regions: ${N_REGION}"
    echo "Dropped (no annotation on a TMB BED transcript): $((N_REGION - N_SITES))"
    echo "Records passed to pyTMB: ${N_RECORDS}" \
        "($((N_RECORDS - N_SITES)) extra for variants annotated on two TMB BED transcripts)"

    # Single check: catches the no-match sentinel, any non-numeric value, AND zero
    if [[ ! "${EFF_GENOME_SIZE}" =~ ^[1-9][0-9]*$ ]]; then
        echo "Error: Effective genome size ('${EFF_GENOME_SIZE}') is not a valid positive integer." >&2
        _create_na_tmb_report "${TMB_REPORT}" "${vcf_path}" "${vaf}" "${maf}" "${min_depth}" "${min_alt_depth}" "${EFF_GENOME_SIZE}" "${assay_vcf_yaml}" "${annotation_yaml_name}" "${SAMPLE}"
    else
        echo "Effective genome size is ${EFF_GENOME_SIZE} bp"  
        # run pyTMB, capture output to the report file, and capture exit status separately
        if ! python3 -m pytmb.cli.run_tmb \
            -i split.vcf.gz \
            --varConfig "/home/dnanexus/pytmb/config/${vcf_yaml}_vcf.yml" \
            --dbConfig "${annotation_yaml_path}" \
            --effGenomeSize "${EFF_GENOME_SIZE}" \
            --vaf "${vaf}" --maf "${maf}" \
            --minDepth "${min_depth}" --minAltDepth "${min_alt_depth}" \
            --filterLowQual --filterNonCoding --filterSyn --filterSplice \
            --filterPolym --polymDb gnomad \
            > "${TMB_REPORT}" ; then
            exit_code=$?
            echo "FATAL: run_tmb failed with exit code ${exit_code}" >&2
            echo "--- ${TMB_REPORT} contents ---" >&2
            cat "${TMB_REPORT}" >&2
            exit 1
        fi
            # Otherwise fall back to the NA report for genuine "no data" outcomes
        if [[ -s "${TMB_REPORT}" ]]; then
            echo "pyTMB completed successfully"
        else
            echo "pyTMB completed with no report data; creating an NA report" >&2
            _create_na_tmb_report "${TMB_REPORT}" "${vcf_path}" "${vaf}" "${maf}" "${min_depth}" "${min_alt_depth}"  "${EFF_GENOME_SIZE}" "${assay_vcf_yaml}" "${annotation_yaml_name}" "${SAMPLE}"
        fi
    fi


    

    dx-upload-all-outputs

}
