# RNA-seq of human cortical layers

Snakemake pipeline for the bulk RNA-seq data of He et al. 2017 (Nature Neuroscience), 25 single-end samples from
cortical layers L1-L6 and white matter of 4 individuals. It compares three ways of quantifying gene expression and
several choices in the downstream analysis.

Two parts:
- preprocessing (`snakemake`, on the cluster): download FASTQ from ENA, FastQC, then quantification with
  STAR + RSEM, STAR GeneCounts and kallisto. Output is one TPM and one count table per method.
- analysis (`snakemake analysis`, takes a few minutes, can run on a laptop): filtering, QC plots, DE test,
  multiple testing correction, GO enrichment and a summary comparing all combinations.

Reference genome hg38, annotation GENCODE v41.

## Preprocessing

Needs a SLURM cluster (the job script is set up for ETH Euler) and conda.
The downloads need internet, so on Euler run them on the login node.

```bash
git clone https://github.com/elagkian/cortex-layers-rnaseq.git
cd cortex-layers-rnaseq
conda env create -f environment.yaml
conda activate rnaseq-layers

snakemake -n                     # dry run
snakemake downloads --cores 2    # genome, annotation, FASTQ files
sbatch snakemake.sbatch          # rest of the pipeline in one job
```

The first run also builds the STAR, RSEM and kallisto indexes. If something fails, submit the
job again, finished steps are skipped. If a download fails, run the download command again with
`--retries 5 --keep-going`. If your conda is not in `~/miniforge3` or the environment has another name, use
`sbatch --export=ALL,CONDA_BASE=/path/to/conda,CONDA_ENV=name snakemake.sbatch`.

The tables end up in `pipeline_out/matrices/`, the FastQC reports in `pipeline_out/fastqc/`.

## Analysis

```bash
conda env create -f environment-analysis.yaml   # or just pip install snakemake if R + packages are installed
conda activate rnaseq-layers-analysis
snakemake analysis --cores 4
```

The settings are in the `analysis` part of `config/config.yaml`. All combinations of the lists are run:
- `methods`: star_rsem, star_counts, kallisto
- `de_tests`: ancova (log1p(TPM) ~ individual + layer, compared to ~ individual) and/or deseq2 (likelihood ratio test)
- `corrections`: holm, hochberg, hommel, bonferroni, BH, BY or none
- `padj_cutoff` and `fc_cutoff`: a gene is DE if adjusted p < padj_cutoff and fold change (max/min layer) > fc_cutoff
- `steps`: qc, enrichment, summary (the DE test always runs)
- `drop_samples`: samples to leave out
- `outdir`: output folder, use a new one for each variant

Results are written to `analysis_out/`, one folder per method/test/correction (DE genes, volcano plot, GO terms)
and a `summary/` folder with the number of DE genes per combination, their overlap and the marker genes.

To run the analysis on a different computer than the preprocessing, copy `pipeline_out/matrices/` to a folder
with another name (for example `matrices/`) and set `matrices: matrices` in the config. If the tables are put
in `pipeline_out/matrices/`, Snakemake notices that the mapping results are missing and tries to run the
preprocessing again.

## Notes
- The reads are downloaded from ENA as FASTQ. They are the same reads as on SRA but no conversion is needed.
- kallisto needs a fragment length for single-end reads, we use 200 (sd 20).
- STAR GeneCounts does not count reads that overlap two genes.
- Fold change and peak layer are calculated from TPM for both tests, only the p-values differ.
- Layers are the assigned layers from the He et al. 2017 sample metadata.
  3 sections are not from a single layer (`pure_layer` = FALSE in `config/sample_table.csv`); you can leave them
  out with `drop_samples`.

## License
MIT
