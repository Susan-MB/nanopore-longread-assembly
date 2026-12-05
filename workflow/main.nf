params.reads       = null
params.genome_size = '3.7mb'
params.coverage    = 50
params.cutoffs     = [1000, 5000, 10000]
params.seed        = 42
params.outdir      = 'results_own'

process LENGTH_FILTER {
    container 'community.wave.seqera.io/library/seqkit:2.14.0--11e739c316bd874b'
    input:
        tuple path(reads), val(cutoff)
    output:
        tuple path("filtered_${cutoff}.fastq.gz"), val(cutoff)
    script:
    """
    seqkit seq -m ${cutoff} ${reads} -o filtered_${cutoff}.fastq.gz
    """
}

process SUBSAMPLE {
    container 'community.wave.seqera.io/library/rasusa:5.1.1--2c2a4a061adb5d85'
    publishDir params.outdir, mode: 'copy'
    input:
        tuple path(reads), val(cutoff)
    output:
        path "len${cutoff}_${params.coverage}x.fastq.gz"
    script:
    """
    rasusa reads --coverage ${params.coverage} --genome-size ${params.genome_size} \\
        --seed ${params.seed} --output len${cutoff}_${params.coverage}x.fastq.gz ${reads}
    """
}

workflow {
    reads_ch = Channel.fromPath(params.reads, checkIfExists: true)
    cutoffs_ch = Channel.fromList(params.cutoffs)

    reads_ch
        .combine(cutoffs_ch)
        | LENGTH_FILTER
        | SUBSAMPLE
}
