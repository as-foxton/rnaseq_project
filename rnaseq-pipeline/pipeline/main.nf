#!/usr/bin/env nextflow

/*
 * RNA-Seq Analysis Pipeline
 * Author: Alex Foxton
 * Description: End-to-end RNA-seq pipeline from raw reads to differential expression
 *              QC → Trimming → Alignment → Counting → DE Analysis
 */

nextflow.enable.dsl=2

// ─────────────────────────────────────────────
// PARAMETERS
// ─────────────────────────────────────────────
params.reads        = "$projectDir/../data/raw/*_{1,2}.fastq.gz"
params.genome       = "$projectDir/../data/reference/genome.fa"
params.gtf          = "$projectDir/../data/reference/annotation.gtf"
params.outdir       = "$projectDir/../results"
params.threads      = 4
params.trimming {
    min_length      = 36
    leading         = 3
    trailing        = 3
    sliding_window  = "4:15"
}

log.info """
    ╔═══════════════════════════════════════════╗
    ║         RNA-SEQ ANALYSIS PIPELINE         ║
    ║              Alex Foxton · 2025           ║
    ╚═══════════════════════════════════════════╝
    reads    : ${params.reads}
    genome   : ${params.genome}
    gtf      : ${params.gtf}
    outdir   : ${params.outdir}
    threads  : ${params.threads}
    """.stripIndent()

// ─────────────────────────────────────────────
// PROCESSES
// ─────────────────────────────────────────────

process FASTQC {
    tag "$sample_id"
    publishDir "${params.outdir}/qc/fastqc", mode: 'copy'
    container 'biocontainers/fastqc:v0.11.9_cv8'

    input:
    tuple val(sample_id), path(reads)

    output:
    tuple val(sample_id), path("*.html"), emit: html
    tuple val(sample_id), path("*.zip"),  emit: zip

    script:
    """
    fastqc --threads ${params.threads} --outdir . ${reads}
    """
}

process MULTIQC {
    publishDir "${params.outdir}/qc", mode: 'copy'
    container 'ewels/multiqc:latest'

    input:
    path '*'

    output:
    path "multiqc_report.html"
    path "multiqc_data"

    script:
    """
    multiqc . --filename multiqc_report.html
    """
}

process TRIMMOMATIC {
    tag "$sample_id"
    publishDir "${params.outdir}/trimmed", mode: 'copy'
    container 'biocontainers/trimmomatic:0.39--hdfd78af_2'

    input:
    tuple val(sample_id), path(reads)

    output:
    tuple val(sample_id), path("${sample_id}_{1,2}_trimmed.fastq.gz"), emit: trimmed
    path "${sample_id}_trimlog.txt",                                    emit: log

    script:
    """
    trimmomatic PE \
        -threads ${params.threads} \
        -trimlog ${sample_id}_trimlog.txt \
        ${reads[0]} ${reads[1]} \
        ${sample_id}_1_trimmed.fastq.gz ${sample_id}_1_unpaired.fastq.gz \
        ${sample_id}_2_trimmed.fastq.gz ${sample_id}_2_unpaired.fastq.gz \
        LEADING:${params.trimming.leading} \
        TRAILING:${params.trimming.trailing} \
        SLIDINGWINDOW:${params.trimming.sliding_window} \
        MINLEN:${params.trimming.min_length}
    """
}

process STAR_INDEX {
    publishDir "${params.outdir}/star_index", mode: 'copy'
    container 'biocontainers/star:2.7.10b--h9ee0642_0'

    input:
    path genome
    path gtf

    output:
    path "star_index", emit: index

    script:
    """
    mkdir -p star_index
    STAR \
        --runMode genomeGenerate \
        --genomeDir star_index \
        --genomeFastaFiles ${genome} \
        --sjdbGTFfile ${gtf} \
        --runThreadN ${params.threads} \
        --genomeSAindexNbases 11
    """
}

process STAR_ALIGN {
    tag "$sample_id"
    publishDir "${params.outdir}/alignment", mode: 'copy'
    container 'biocontainers/star:2.7.10b--h9ee0642_0'

    input:
    tuple val(sample_id), path(reads)
    path index

    output:
    tuple val(sample_id), path("${sample_id}Aligned.sortedByCoord.out.bam"), emit: bam
    tuple val(sample_id), path("${sample_id}Log.final.out"),                 emit: log

    script:
    """
    STAR \
        --runThreadN ${params.threads} \
        --genomeDir ${index} \
        --readFilesIn ${reads[0]} ${reads[1]} \
        --readFilesCommand zcat \
        --outSAMtype BAM SortedByCoordinate \
        --outSAMattributes NH HI AS NM \
        --outFileNamePrefix ${sample_id} \
        --quantMode GeneCounts
    """
}

process FEATURECOUNTS {
    publishDir "${params.outdir}/counts", mode: 'copy'
    container 'biocontainers/subread:2.0.3--he4a0461_4'

    input:
    path bams
    path gtf

    output:
    path "counts.txt",          emit: counts
    path "counts.txt.summary",  emit: summary

    script:
    """
    featureCounts \
        -T ${params.threads} \
        -p \
        -a ${gtf} \
        -o counts.txt \
        ${bams}
    """
}

process DE_ANALYSIS {
    publishDir "${params.outdir}/de_analysis", mode: 'copy'
    container 'python:3.11-slim'

    input:
    path counts
    path metadata

    output:
    path "de_results.csv",          emit: results
    path "figures/*.png",           emit: figures
    path "de_analysis_report.html", emit: report

    script:
    """
    pip install pydeseq2 pandas numpy matplotlib seaborn -q
    python /pipeline/analysis/differential_expression.py \
        --counts ${counts} \
        --metadata ${metadata} \
        --outdir .
    """
}

// ─────────────────────────────────────────────
// WORKFLOW
// ─────────────────────────────────────────────

workflow {
    // Input channel: paired FASTQ files
    read_pairs_ch = Channel
        .fromFilePairs(params.reads, checkIfExists: true)

    // 1. Quality control
    FASTQC(read_pairs_ch)

    // 2. Aggregate QC report
    MULTIQC(FASTQC.out.zip.collect())

    // 3. Trim adapters and low-quality bases
    TRIMMOMATIC(read_pairs_ch)

    // 4. Build STAR genome index
    genome_ch  = Channel.fromPath(params.genome)
    gtf_ch     = Channel.fromPath(params.gtf)
    STAR_INDEX(genome_ch, gtf_ch)

    // 5. Align trimmed reads
    STAR_ALIGN(TRIMMOMATIC.out.trimmed, STAR_INDEX.out.index)

    // 6. Count reads per gene
    FEATURECOUNTS(
        STAR_ALIGN.out.bam.map { id, bam -> bam }.collect(),
        gtf_ch
    )

    // 7. Differential expression analysis
    metadata_ch = Channel.fromPath("$projectDir/../config/metadata.csv")
    DE_ANALYSIS(FEATURECOUNTS.out.counts, metadata_ch)
}
