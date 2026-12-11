/*
 * yallHap Nextflow Module
 *
 * Classifies one sample, writing its result as JSON and as a TSV row.
 */

// Single-quote a value for the shell
def q(value) {
    return "'" + value.toString().replace("'", "'\\''") + "'"
}

process YALLHAP_CLASSIFY {
    tag "$sample_id"

    label 'process_low'

    // Keep both in step with the yallHap release (tests/test_pipelines.py checks)
    conda 'bioconda::yallhap=2.1.0'
    container 'quay.io/biocontainers/yallhap:2.1.0--pyhdfd78af_0'

    publishDir "${params.outdir}/individual", mode: 'copy'

    input:
    tuple val(sample_id), val(sample_name), path(input_file), path(index)
    path tree
    path snp_db
    path data_dir

    output:
    tuple val(sample_id), path("${sample_id}.json"), emit: json
    tuple val(sample_id), path("${sample_id}.tsv"),  emit: tsv

    script:
    def args = [
        "--reference ${params.reference}",
        sample_name ? "--sample ${q(sample_name)}" : '',
        params.ancient ? '--ancient' : '',
        params.bayesian ? '--bayesian' : '',
        params.min_depth != null ? "--min-depth ${params.min_depth}" : '',
        params.min_quality != null ? "--min-quality ${params.min_quality}" : '',
        data_dir ? "--data-dir ${q(data_dir)}" : '',
        params.extra_args ?: '',
    ].findAll().join(' ')
    // Exit code 1 means no call (NA): the result is still written, and one
    // uncallable sample must not stop the run. Any other failure does, and so
    // does an exit 1 that left no result.
    """
    yallhap classify \\
        ${q(input_file)} \\
        --tree ${q(tree)} \\
        --snp-db ${q(snp_db)} \\
        ${args} \\
        --format json \\
        --output ${sample_id}.json \\
        --tsv-out ${sample_id}.tsv || { [ \$? -eq 1 ] && [ -s ${sample_id}.tsv ]; }
    """

    stub:
    """
    echo '{"sample": "${sample_id}", "haplogroup": "R-M343", "confidence": 0.95, "confidence_type": "support_score"}' > ${sample_id}.json
    printf 'sample\\thaplogroup\\tcall_status\\tconfidence\\tconfidence_type\\tqc1\\tqc2\\tqc3\\tderived\\tancestral\\tmissing\\tpath_derived\\tpath_ancestral\\tpath_missing\\n' > ${sample_id}.tsv
    printf '${sample_id}\\tR-M343\\tok\\t0.9500\\tsupport_score\\t0.9500\\t0.9500\\t0.9500\\t3\\t0\\t0\\t100\\t2\\t10\\n' >> ${sample_id}.tsv
    """
}
