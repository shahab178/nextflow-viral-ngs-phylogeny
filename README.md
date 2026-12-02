# nextflow-viral-ngs-phylogeny

A Nextflow (DSL2) pipeline for paired-end Illumina viral sequencing data. It takes raw FASTQ files to QC reports, coverage numbers, a reference-based consensus genome, a de novo assembly, and a maximum-likelihood phylogenetic tree.

This is the workflow from my shell script [`NGS-illumina/NGS.sh`](https://github.com/shahab178/NGS-illumina), rewritten as a Nextflow pipeline and extended with a phylogeny step. The tools and trimming settings are the same ones I use by hand. What changed is that every step is now a separate module, runs per sample in parallel, and can be repeated exactly.

## What it does

```
FASTQ pairs
  |-- merge lanes (same sample name)
  |-- FastQC (raw)
  |-- Trimmomatic  LEADING:20 TRAILING:20 SLIDINGWINDOW:4:25 MINLEN:36
  |-- FastQC (trimmed)
  |-- Bowtie2 --no-unal  >  SAMtools sort / index
  |      |-- coverage QC (mean depth, % genome at minimum depth, low-coverage BED)
  |      `-- bcftools call (haploid)  >  consensus FASTA, low-coverage positions masked as N
  `-- SPAdes de novo assembly + contig count

all consensus genomes (+ optional background sequences)
  |-- MAFFT --auto
  `-- IQ-TREE 2  ModelFinder + 1000 ultrafast bootstraps

MultiQC report across all samples
```

## How it maps to NGS.sh

| NGS.sh step | In this pipeline |
|---|---|
| `cat *R1*.fastq > seq_R1.fastq` | `MERGE_LANES` |
| `fastqc` before and after | `FASTQC` (run twice) |
| `trimmomatic PE ... SLIDINGWINDOW:4:25 MINLEN:36` | `TRIMMOMATIC` (same defaults, adapters optional) |
| `bowtie2-build`, `bowtie2 --no-unal`, `samtools view/sort/index` | `BOWTIE2_BUILD`, `BOWTIE2_ALIGN` |
| `samtools depth \| awk` (average) | `COVERAGE_QC` (adds breadth of coverage) |
| consensus by hand in UGENE | `CONSENSUS` (bcftools) |
| `spades.py` and `grep -c '>'` | `SPADES` |
| (new) | `MAFFT`, `IQTREE`, `MULTIQC` |

## Quick start

You need Nextflow (23.04 or newer) and either conda/mamba or the tools on your PATH.

```bash
git clone https://github.com/shahab178/nextflow-viral-ngs-phylogeny.git
cd nextflow-viral-ngs-phylogeny

# test run on the small simulated data set in tests/data
nextflow run main.nf -profile conda,test

# your own data
nextflow run main.nf -profile conda \
    --input samplesheet.csv \
    --reference my_reference.fasta \
    --outdir results
```

Without `-profile conda` the pipeline uses whatever is on your PATH. `environment.yml` lists the exact versions.

### Sample sheet

```csv
sample,fastq_1,fastq_2
S1,/path/S1_L001_R1.fastq.gz,/path/S1_L001_R2.fastq.gz
S1,/path/S1_L002_R1.fastq.gz,/path/S1_L002_R2.fastq.gz
S2,/path/S2_R1.fastq.gz,/path/S2_R2.fastq.gz
```

Rows with the same `sample` are merged. The reference must be a FASTA with one sequence (one viral genome).

## Main options

| Option | Default | Meaning |
|---|---|---|
| `--adapters` | none | Full path to a Trimmomatic adapter FASTA, for example `NexteraPE-PE.fa` |
| `--min_depth` | 10 | Below this depth a position is masked with N in the consensus |
| `--min_qual` | 20 | Minimum variant quality |
| `--background_fasta` | none | Extra sequences (reference genomes, known genotypes) to put in the tree |
| `--outgroup` | none | Sequence name used to root the tree |
| `--skip_denovo` | false | Skip SPAdes |
| `--skip_phylogeny` | false | Skip MAFFT and IQ-TREE |
| `--max_cpus` | 4 | Upper limit of CPUs per process |

Run `nextflow run main.nf --help` for the full list.

## Output

```
results/
  fastqc_raw/  fastqc_trimmed/  multiqc/multiqc_report.html
  trimmed/      Trimmomatic logs
  alignments/   sorted BAM + index
  qc/           coverage_summary.tsv and per-base depth tables
  consensus/    <sample>.consensus.fasta and <sample>.variants.vcf.gz
  denovo/       <sample>.contigs.fasta and <sample>.n_contigs.txt
  phylogeny/    alignment.fasta, phylo.treefile, phylo.iqtree
  pipeline_info/  timeline, report, trace
```

## What I tested, and what I did not

- Tested with Nextflow 24.10.5 on a simulated data set (`tests/make_test_data.py`: an 8 kb reference, six samples in two clades, 150 bp paired-end reads). All 52 tasks finished, both with the tools on PATH and with `-profile conda` (one conda environment per process). The consensus genomes carried the simulated variants (29 per sample), and the tree separated the two clades with 100 percent bootstrap support.
- Not tested yet: real clinical or surveillance data, the `docker` and `apptainer` profiles, and cluster schedulers (SLURM and others). The pipeline runs on a single machine as written.

### Troubleshooting

- `conda create: unrecognized arguments: --mkdir`: the newest conda releases (26.x) reject a flag that Nextflow 24.10 and 25.04 still pass. Use a conda release your Nextflow version supports.
- SPAdes needs Python 3.11 or older (it imports `distutils`). The conda profile pins this already.

## Known limits

- Consensus calling is a simple majority-allele approach (bcftools). It does not apply an iVar-style minor-variant frequency threshold, and it does not trim amplicon primers. For amplicon schemes, trim primers before using the consensus.
- One reference sequence at a time. Segmented viruses need one run per segment.
- IQ-TREE needs at least 4 sequences. With fewer, the tree step writes `tree_skipped.txt` and stops.
- Very close sequences give short branches with low support. That is real information, not a bug: low-diversity viruses have little signal.

## Next steps I plan to add

- Primer trimming for amplicon schemes
- iVar consensus and minor-variant frequencies as an option
- Lineage or genotype assignment and a Nextstrain-style export
- nf-core style schema validation and CI tests

## Author

Shahab Zaki Pour, Ph.D. (github.com/shahab178)
