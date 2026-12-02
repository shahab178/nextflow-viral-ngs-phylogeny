#!/usr/bin/env nextflow
/*
 * Viral NGS to phylogeny (Illumina paired-end)
 * Author: Shahab Zaki Pour
 *
 * Nextflow version of the NGS.sh workflow in github.com/shahab178/NGS-illumina,
 * extended with a phylogeny step (MAFFT + IQ-TREE).
 *
 *   FastQC > Trimmomatic > FastQC > Bowtie2 > SAMtools coverage > consensus
 *                                 > SPAdes (de novo)
 *   all consensus genomes > MAFFT > IQ-TREE (ModelFinder + ultrafast bootstrap)
 */
nextflow.enable.dsl = 2

include { MERGE_LANES                       } from './modules/local/merge_lanes'
include { FASTQC as FASTQC_RAW              } from './modules/local/fastqc'
include { FASTQC as FASTQC_TRIMMED          } from './modules/local/fastqc'
include { TRIMMOMATIC                       } from './modules/local/trimmomatic'
include { BOWTIE2_BUILD; BOWTIE2_ALIGN      } from './modules/local/bowtie2'
include { COVERAGE_QC                       } from './modules/local/coverage_qc'
include { CONSENSUS                         } from './modules/local/consensus'
include { SPADES                            } from './modules/local/spades'
include { MAFFT; IQTREE                     } from './modules/local/phylogeny'
include { MULTIQC                           } from './modules/local/multiqc'

def helpMessage() {
    log.info """
    Usage:
      nextflow run main.nf --input samplesheet.csv --reference ref.fasta -profile conda

    Required:
      --input        CSV with columns: sample,fastq_1,fastq_2
      --reference    FASTA with ONE viral genome
    Optional:
      --outdir            Output folder                       [${params.outdir}]
      --adapters          Full path to a Trimmomatic adapter FASTA (e.g. NexteraPE-PE.fa)
      --min_depth         Minimum depth to call and not mask   [${params.min_depth}]
      --min_qual          Minimum variant quality              [${params.min_qual}]
      --background_fasta  Extra sequences to include in the tree (reference genomes, etc.)
      --outgroup          Sequence name to root the tree
      --skip_denovo       Skip SPAdes                          [${params.skip_denovo}]
      --skip_phylogeny    Skip MAFFT and IQ-TREE               [${params.skip_phylogeny}]
    """.stripIndent()
}

workflow {
    if (params.help) { helpMessage(); exit 0 }
    if (!params.input)     error "Missing --input (sample sheet CSV). Run with --help."
    if (!params.reference) error "Missing --reference (FASTA). Run with --help."

    // sample sheet: one row per FASTQ pair; rows with the same sample name are merged
    ch_reads = Channel
        .fromPath(params.input, checkIfExists: true)
        .splitCsv(header: true)
        .map { row -> tuple(row.sample, file(row.fastq_1, checkIfExists: true), file(row.fastq_2, checkIfExists: true)) }
        .groupTuple()

    ch_ref = file(params.reference, checkIfExists: true)

    MERGE_LANES(ch_reads)
    FASTQC_RAW(MERGE_LANES.out.map { s, r1, r2 -> tuple(s, [r1, r2]) }, 'raw')

    TRIMMOMATIC(MERGE_LANES.out)
    FASTQC_TRIMMED(TRIMMOMATIC.out.reads.map { s, r1, r2 -> tuple(s, [r1, r2]) }, 'trimmed')

    BOWTIE2_BUILD(ch_ref)
    BOWTIE2_ALIGN(TRIMMOMATIC.out.reads, BOWTIE2_BUILD.out.index.collect())

    COVERAGE_QC(BOWTIE2_ALIGN.out.bam)
    COVERAGE_QC.out.qc
        .collectFile(name: 'coverage_summary.tsv', storeDir: "${params.outdir}/qc",
                     seed: "sample\tmapped_reads\tgenome_length\tmean_depth\tpct_genome_at_min_depth\n", sort: true)

    CONSENSUS(BOWTIE2_ALIGN.out.bam.join(COVERAGE_QC.out.lowcov), ch_ref)

    if (!params.skip_denovo) {
        SPADES(TRIMMOMATIC.out.reads)
    }

    if (!params.skip_phylogeny) {
        ch_seqs = CONSENSUS.out.fasta.collect()
        if (params.background_fasta) {
            ch_seqs = ch_seqs.combine(Channel.fromPath(params.background_fasta, checkIfExists: true)).map { it.flatten() }
        }
        MAFFT(ch_seqs)
        IQTREE(MAFFT.out.aln)
    }

    MULTIQC(
        FASTQC_RAW.out.reports.mix(FASTQC_TRIMMED.out.reports, TRIMMOMATIC.out.log, BOWTIE2_ALIGN.out.log).collect()
    )
}
