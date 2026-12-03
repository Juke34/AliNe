process minibwa_index {
    label 'minibwa'
    tag "$genome_fasta"
    publishDir "${params.outdir}/${outpath}", mode: 'copy'

    input:
        path(genome_fasta)
        val outpath
        val index_options

    output:
        path("*.{l2b,mbw}")

    script:
        """
        minibwa index ${index_options} -t ${task.cpus} ${genome_fasta} ${genome_fasta.baseName}
        """
}

process minibwa {
    label 'minibwa'
    tag "${meta.uid}"
    publishDir "${params.outdir}/${outpath}", pattern: "*.log", mode: 'copy'

    input:
        tuple val(meta), path(reads)
        path genome
        path index_files
        val outpath

    output:
        tuple val(meta), path("*.sam"), emit: tuple_sample_sam
        path "*.log", emit: minibwa_summary

    script:
        def minibwa_options = meta.minibwa_options ?: ""
        def fileName = meta.uid + meta.suffix + "_minibwa"

        if (meta.paired){
            """
            minibwa map ${minibwa_options} -t ${task.cpus} ${genome.baseName} ${reads[0]} ${reads[1]} > ${fileName}.sam 2> ${fileName}.log
            """
        } else {
            """
            minibwa map ${minibwa_options} -t ${task.cpus} ${genome.baseName} ${reads} > ${fileName}.sam 2> ${fileName}.log
            """
        }
}
