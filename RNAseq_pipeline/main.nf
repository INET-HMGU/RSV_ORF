nextflow.enable.dsl=2

// Pipeline parameters with defaults (override via params.yaml)
params.skip_upstream  = false
params.fastq_dir      = null
params.out_dir        = "${projectDir}/results"
params.trimmed_dir    = null
params.kallisto_index = null
params.gtf_file       = null
params.meta_file      = null
params.orf_csv        = null
params.threads        = 16
params.bootstraps     = 0

process FASTQC {
    tag "FastQC on ${sample_id}"
    publishDir "${params.out_dir}/01_qc/fastqc", mode: 'copy'

    input:
    tuple val(sample_id), path(reads)

    output:
    path "*_fastqc.{zip,html}", emit: fastqc_files
    tuple val(sample_id), path(reads), emit: raw_reads

    script:
    """
    fastqc --threads ${params.threads} --quiet ${reads[0]} ${reads[1]}
    """
}

process FASTP_AND_KALLISTO_QUANT {
    tag "Trim & Quant ${sample_id}"
    publishDir "${params.out_dir}/02_trimmed", mode: 'copy', pattern: "*_fastp.{html,json,log}"
    publishDir "${params.out_dir}/03_kallisto_quant", mode: 'copy', saveAs: { filename -> filename.contains('_fastp') ? null : filename }

    input:
    tuple val(sample_id), path(reads)
    path index

    output:
    path "${sample_id}", emit: quant_dir
    path "${sample_id}_fastp.html", emit: html_report
    path "${sample_id}_fastp.json", emit: json_report
    path "${sample_id}_fastp.log", emit: log_file

    script:
    """
    # 1. Trim with fastp
    fastp \\
        --in1 ${reads[0]} \\
        --in2 ${reads[1]} \\
        --out1 ${sample_id}.R1.trimmed.fastq.gz \\
        --out2 ${sample_id}.R2.trimmed.fastq.gz \\
        --html ${sample_id}_fastp.html \\
        --json ${sample_id}_fastp.json \\
        --thread ${params.threads} \\
        --detect_adapter_for_pe \\
        --qualified_quality_phred 20 \\
        --length_required 36 \\
        --cut_front --cut_tail \\
        --cut_window_size 4 \\
        --cut_mean_quality 20 \\
        2> ${sample_id}_fastp.log
        
    # User requested to keep the raw fastq files, so deletion is commented out
    # rm -f \$(readlink -f ${reads[0]}) \$(readlink -f ${reads[1]})

    # 2. Quantify with kallisto
    mkdir -p ${sample_id}
    kallisto quant \\
        -i ${index} \\
        -o ${sample_id} \\
        -b ${params.bootstraps} \\
        -t ${params.threads} \\
        ${sample_id}.R1.trimmed.fastq.gz \\
        ${sample_id}.R2.trimmed.fastq.gz
        
    # 3. Delete trimmed fastq files immediately after quantification to save SSD space
    rm -f ${sample_id}.R1.trimmed.fastq.gz ${sample_id}.R2.trimmed.fastq.gz
    """
}

process DESEQ2 {
    tag "DESeq2 Analysis"
    publishDir "${params.out_dir}/04_deseq2", mode: 'copy'

    input:
    path quant_dirs
    path gtf
    path metadata

    output:
    path "*.csv", emit: deseq2_results
    path "vst_counts_all_samples.csv", emit: vst_counts
    path "*.rds", emit: rds_files

    script:
    """
    deseq2.R . ${gtf} ${metadata} .
    """
}

process CLUSTERING {
    tag "Clustering"
    publishDir "${params.out_dir}/05_clustering", mode: 'copy'

    input:
    path vst_counts
    path metadata

    output:
    path "*.pdf", emit: clustering_results

    script:
    """
    clustering.R ${vst_counts} ${metadata} .
    """
}

process RSV_ORF_SUMMARY {
    tag "RSV ORF Summary"
    publishDir "${params.out_dir}/06_rsv_orf_kallisto", mode: 'copy'

    input:
    path quant_dirs
    path orf_csv
    path metadata

    output:
    path "*.csv", emit: csv_files
    path "*.pdf", emit: pdf_files

    script:
    """
    python3 ${projectDir}/bin/rsv_orf_summary.py . . ${orf_csv} ${metadata}
    """
}

process MULTIQC {
    tag "MultiQC report"
    publishDir "${params.out_dir}/01_qc", mode: 'copy'

    input:
    path fastp_files
    path kallisto_files

    output:
    path "multiqc_report.html"
    path "multiqc_report_data"

    script:
    """
    multiqc --filename multiqc_report --force .
    """
}

process TPM_MATRIX {
    tag "TPM Matrix"
    publishDir "${params.out_dir}/03b_tpm_matrix", mode: 'copy'

    input:
    path quant_dirs
    path metadata

    output:
    path "tpm_matrix.tsv", emit: tpm_matrix

    script:
    """
    python3 ${projectDir}/bin/tpm_matrix.py . . ${metadata}
    """
}

workflow {
    log.info """\
        R S V - N E X T F L O W   P I P E L I N E
        =========================================
        skip_upstream  : ${params.skip_upstream}
        fastq_dir      : ${params.fastq_dir}
        trimmed_dir    : ${params.trimmed_dir}
        out_dir        : ${params.out_dir}
        kallisto_index : ${params.kallisto_index}
        gtf_file       : ${params.gtf_file}
        meta_file      : ${params.meta_file}
        orf_csv        : ${params.orf_csv}
        threads        : ${params.threads}
        bootstraps     : ${params.bootstraps}
        """
        .stripIndent()

    // 1. Conditionally run upstream QC, Trimming, Kallisto, and MultiQC
    if (!params.skip_upstream) {
        Channel
            .fromFilePairs("${params.fastq_dir}/*.R{1,2}.fastq.gz", checkIfExists: true)
            .map { id, reads ->
                // The filename is like 26L004684.R1.fastq.gz, so 'id' is '26L004684'
                tuple(id, reads)
            }
            .set { raw_reads_ch }

        // 2. FastQC (Skipped)
        // FASTQC(raw_reads_ch)

        // 3 & 4. Trim and Run quantification with Kallisto (Fused to prevent SSD bloat)
        FASTP_AND_KALLISTO_QUANT(raw_reads_ch, file(params.kallisto_index))

        // Set up channels for MultiQC
        quant_dirs_ch   = FASTP_AND_KALLISTO_QUANT.out.quant_dir.collect()
        fastp_files_ch  = FASTP_AND_KALLISTO_QUANT.out.json_report.collect()

        // 5. MultiQC
        MULTIQC(
           fastp_files_ch,
           quant_dirs_ch
        )
    } else {
        // Bypass upstream steps and collect existing Kallisto quantification directories directly
        quant_dirs_ch = Channel.fromPath("${params.out_dir}/03_kallisto_quant/*", type: 'dir').collect()
    }

    // 6. DESeq2
    DESEQ2(
        quant_dirs_ch,
        file(params.gtf_file),
        file(params.meta_file)
    )

    // 7. Clustering
    CLUSTERING(
        DESEQ2.out.vst_counts,
        file(params.meta_file)
    )

    // 8. RSV ORF Summary
    RSV_ORF_SUMMARY(
        quant_dirs_ch,
        file(params.orf_csv),
        file(params.meta_file)
    )

    // 9. TPM Matrix
    TPM_MATRIX(
        quant_dirs_ch,
        file(params.meta_file)
    )
}
