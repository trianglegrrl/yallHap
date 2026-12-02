#!/usr/bin/env nextflow

/*
 * yallHap Nextflow Pipeline
 *
 * Y-chromosome haplogroup inference for genomic samples: one classification
 * per row of the sample sheet, merged into a single TSV.
 *
 * License: MIT
 */

nextflow.enable.dsl = 2

include { YALLHAP_CLASSIFY } from './modules/yallhap'

def helpMessage() {
    log.info """
    =========================================
     yallHap Nextflow Pipeline v${workflow.manifest.version}
    =========================================

    Usage:
      nextflow run main.nf --input samples.csv --tree yfull_tree.json \\
          --snp_db ybrowse_snps_grch38.csv -profile conda

    Required arguments:
      --input        Sample sheet CSV: sample_id,vcf_path[,sample_name]
      --tree         YFull tree JSON file
      --snp_db       SNP database CSV file matching --reference

    Optional arguments:
      --reference    Reference genome: grch37, grch38, t2t [default: grch38]
      --ancient      Ancient DNA mode [default: false]
      --bayesian     Use the Bayesian engine [default: false]
      --min_depth    Minimum read depth [default: yallhap's own]
      --min_quality  Minimum genotype quality [default: yallhap's own]
      --data_dir     Directory written by the download command, for ISOGG
                     lists and T2T chains [default: none]
      --extra_args   Further options passed to the classification as they are.
                     Write it with '=', or Nextflow reads the value as a flag:
                     --extra_args='--isogg --transversions-only'
      --outdir       Output directory [default: ./results]
      --help         Show this help message

    Sample sheet (CSV):
      sample_id,vcf_path,sample_name
      SAMPLE1,/path/to/sample1.vcf.gz,
      SAMPLE2,/path/to/cohort.vcf.gz,NA12878
      SAMPLE3,/path/to/sample3.bam,

    vcf_path is an indexed VCF (.tbi or .csi beside it) or an indexed BAM.
    sample_name is optional: the sample to read from a multi-sample VCF
    (default: the first).
    """.stripIndent()
}

// The index that has to be staged beside a VCF (.tbi/.csi) or BAM (.bai)
def indexOf(input) {
    def name = input.toString()
    def candidates = name.endsWith('.bam')
        ? [name + '.bai', name.replaceAll(/\.bam$/, '.bai')]
        : [name + '.tbi', name + '.csi']
    def found = candidates.collect { file(it) }.find { it.exists() }
    if (!found) {
        error "No index found for ${name} (looked for ${candidates.join(', ')})"
    }
    return found
}

workflow {
    if (params.help) {
        helpMessage()
        exit 0
    }
    ['input', 'tree', 'snp_db'].each { name ->
        if (!params[name]) {
            error "--${name} is required (see --help)"
        }
    }

    // `--extra_args '--isogg'` reaches here as true, with a stray params.isogg
    if (params.extra_args.toString() == 'true') {
        error "--extra_args lost its value: write it with '=', as in --extra_args='--isogg'"
    }

    // sample_id names files and goes into the command line, so it is held to
    // safe characters and must be unique
    def seen = [] as Set
    samples_ch = Channel
        .fromPath(params.input, checkIfExists: true)
        .splitCsv(header: true)
        .map { row ->
            if (!(row.sample_id ==~ /[A-Za-z0-9._-]+/)) {
                error "sample_id '${row.sample_id}' in ${params.input}: use only letters, digits, '.', '_' and '-'"
            }
            if (!seen.add(row.sample_id)) {
                error "sample_id '${row.sample_id}' is repeated in ${params.input}"
            }
            def input = file(row.vcf_path, checkIfExists: true)
            tuple(row.sample_id, row.sample_name ?: '', input, indexOf(input))
        }

    YALLHAP_CLASSIFY(
        samples_ch,
        file(params.tree, checkIfExists: true),
        file(params.snp_db, checkIfExists: true),
        params.data_dir ? file(params.data_dir, checkIfExists: true) : []
    )

    // One TSV for the run, sorted by file name so the order is the same every time
    YALLHAP_CLASSIFY.out.tsv
        .map { sample_id, tsv -> tsv }
        .collectFile(
            name: 'yallhap_results.tsv',
            storeDir: params.outdir,
            keepHeader: true,
            skip: 1,
            sort: { it.name }
        )
}
