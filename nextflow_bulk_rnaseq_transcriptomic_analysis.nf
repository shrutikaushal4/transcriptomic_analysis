nextflow.enable.dsl=2

// Pipeline Parameters
params.reads      = "$baseDir/data/*_{1,2}.fastq.gz"
params.star_index = "$baseDir/indices/star/"
params.gtf        = "$baseDir/data/annotation.gtf"
params.outdir     = "$baseDir/results"

// 1. Quality Control
process FASTQC {
    tag "FastQC on $sample_id"
    publishDir "${params.outdir}/fastqc", mode: 'copy'

    input:
    tuple val(sample_id), path(reads)

    output:
    path "*.{html,zip}"

    script:
    """
    fastqc ${reads[0]} ${reads[1]}
    """
}

// 2. Adapter and Quality Trimming
process TRIM_GALORE {
    tag "Trimming $sample_id"
    publishDir "${params.outdir}/trimmed", mode: 'copy'

    input:
    tuple val(sample_id), path(reads)

    output:
    tuple val(sample_id), path("*_val_{1,2}.fq.gz"), emit: trimmed_reads

    script:
    """
    trim_galore --paired --fastqc ${reads[0]} ${reads[1]}
    """
}

// 3. Alignment to Reference Genome
process STAR_ALIGN {
    tag "Aligning $sample_id"
    publishDir "${params.outdir}/aligned", mode: 'copy'
    cpus 4

    input:
    tuple val(sample_id), path(reads)
    path star_index

    output:
    tuple val(sample_id), path("${sample_id}Aligned.sortedByCoord.out.bam"), emit: bam

    script:
    """
    STAR --runThreadN ${task.cpus} \
         --genomeDir ${star_index} \
         --readFilesIn ${reads[0]} ${reads[1]} \
         --readFilesCommand zcat \
         --outFileNamePrefix ${sample_id} \
         --outSAMtype BAM SortedByCoordinate
    """
}

// 4. Filter BAM for MAPQ > 1 (Minimum MAPQ of 2)
process FILTER_BAM {
    tag "Filtering $sample_id"
    publishDir "${params.outdir}/filtered", mode: 'copy'
    cpus 2

    input:
    tuple val(sample_id), path(bam)

    output:
    tuple val(sample_id), path("${sample_id}.filtered.bam"), emit: filtered_bam

    script:
    """
    samtools view -b -q 2 -@ ${task.cpus} -o ${sample_id}.filtered.bam ${bam}
    """
}

// 5. Gene-Level Quantification (With multi-mapping & paired constraints)
process FEATURE_COUNTS {
    tag "Quantifying $sample_id"
    publishDir "${params.outdir}/counts", mode: 'copy'
    cpus 2

    input:
    tuple val(sample_id), path(bam)
    path gtf

    output:
    path "${sample_id}_counts.txt"
    path "${sample_id}_counts.txt.summary"

    script:
    """
    featureCounts -p -B -M -T ${task.cpus} \
                  -a ${gtf} \
                  -o ${sample_id}_counts.txt \
                  ${bam}
    """
}

// Main Workflow Execution
workflow {
    read_pairs_ch = Channel.fromFilePairs(params.reads, checkIfExists: true)

    FASTQC(read_pairs_ch)
    TRIM_GALORE(read_pairs_ch)
    
    STAR_ALIGN(TRIM_GALORE.out.trimmed_reads, params.star_index)
    
    FILTER_BAM(STAR_ALIGN.out.bam)
    
    // Feature counts now uses the updated flags on the filtered BAMs
    FEATURE_COUNTS(FILTER_BAM.out.filtered_bam, params.gtf)
}