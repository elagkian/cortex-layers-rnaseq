# Bulk RNA-seq pipeline for the He et al. 2017 human cortex-layer data:
# ENA FASTQ download -> FastQC -> {STAR+RSEM | STAR GeneCounts | kallisto} -> TPM / count tables per method
configfile: "config/config.yaml"

# Optional: if the tools are not on PATH inside jobs, set env_bin in the config to the environment's bin folder.
if config.get("env_bin"):
    shell.prefix("export PATH=" + config["env_bin"] + ":$PATH; ")

SAMPLES = [l.strip() for l in open(config["samples"]) if l.strip() and not l.startswith("#")]
OUT = config["outdir"]


METHODS = config["methods"]


rule all:
    input:
        expand(OUT + "/fastqc/{srr}_fastqc.html", srr=SAMPLES),
        expand(OUT + "/matrices/{method}_{kind}.tsv", method=METHODS, kind=["tpm", "counts"]),


# everything that needs internet; run this on the login node before submitting snakemake.sbatch
rule downloads:
    input:
        config["genome_fasta"],
        config["gtf"],
        expand(OUT + "/rawdata/{srr}.fastq.gz", srr=SAMPLES),


# ---- 0. reference downloads (need internet: login node). Skipped if the files already exist ----
rule download_genome:
    output:
        fa=config["genome_fasta"],
    params:
        url=config["genome_url"],
    localrule: True
    shell:
        "wget -O {output.fa}.gz {params.url} && gunzip {output.fa}.gz"


rule download_gtf:
    output:
        gtf=config["gtf"],
    params:
        url=config["gtf_url"],
    localrule: True
    shell:
        "wget -O {output.gtf}.gz {params.url} && gunzip {output.gtf}.gz"


# ---- 1+2. reads: download the ready-made FASTQ from ENA (same reads as SRA; needs internet -> login node) ----
def ena_url(srr):
    # ENA layout for 10-character accessions: /vol1/fastq/SRR281/002/SRR2815952/SRR2815952.fastq.gz
    return "ftp.sra.ebi.ac.uk/vol1/fastq/%s/00%s/%s/%s.fastq.gz" % (srr[:6], srr[-1], srr, srr)


rule download_fastq:
    output:
        fq=OUT + "/rawdata/{srr}.fastq.gz",
    params:
        url=lambda wc: ena_url(wc.srr),
    localrule: True
    shell:
        "wget -q -O {output.fq}.part https://{params.url} && mv {output.fq}.part {output.fq}"


# ---- 3. quality control ----------------------------------------------------------------------
rule fastqc:
    input:
        fq=OUT + "/rawdata/{srr}.fastq.gz",
    output:
        html=OUT + "/fastqc/{srr}_fastqc.html",
    resources:
        mem_mb_per_cpu=4000,
        runtime=30,
    shell:
        "fastqc --outdir {OUT}/fastqc {input.fq}"


# ---- 4. references (built once; skipped if the files already exist) ---------------------------
rule star_index:
    input:
        fa=config["genome_fasta"],
    output:
        sa=config["star_index"] + "/SA",
    threads: 10
    resources:
        mem_mb_per_cpu=5000,    # x 10 threads = 50 GB (40 GB was killed as out of memory; 5 GB/CPU worked before)
        runtime=240,
    params:
        idx=config["star_index"],
        tmp="genome/_STARtmp_index",
    shell:
        "rm -rf {params.tmp}; "
        "STAR --runThreadN {threads} --runMode genomeGenerate "
        "--genomeDir {params.idx} --genomeFastaFiles {input.fa} --outTmpDir {params.tmp}"


rule rsem_reference:
    input:
        fa=config["genome_fasta"],
        gtf=config["gtf"],
    output:
        seq=config["rsem_ref"] + ".seq",
        fa=config["rsem_ref"] + ".transcripts.fa",
    threads: 4
    resources:
        mem_mb_per_cpu=4000,    # x 4 threads = 16 GB
        runtime=120,
    params:
        prefix=config["rsem_ref"],
    shell:
        "rsem-prepare-reference --gtf {input.gtf} {input.fa} {params.prefix}"


# ---- 5. map reads, write transcriptome-aligned BAM (for RSEM) and per-gene read counts --------
rule star_map:
    input:
        fq=OUT + "/rawdata/{srr}.fastq.gz",
        idx=config["star_index"] + "/SA",
        gtf=config["gtf"],
    output:
        bam=OUT + "/mapping/{srr}/Aligned.toTranscriptome.out.bam",
        log=OUT + "/mapping/{srr}/Log.final.out",
        reads=OUT + "/mapping/{srr}/ReadsPerGene.out.tab",
    threads: 10
    resources:
        mem_mb_per_cpu=5000,    # x 10 threads = 50 GB
        runtime=180,
    params:
        idx=config["star_index"],
        prefix=OUT + "/mapping/{srr}/",
    shell:
        "STAR --genomeDir {params.idx} --runThreadN {threads} "
        "--readFilesIn {input.fq} --readFilesCommand zcat "
        "--sjdbGTFfile {input.gtf} --quantMode TranscriptomeSAM GeneCounts "
        "--outSAMtype None --outFileNamePrefix {params.prefix}"


# ---- 6. quantify genes with RSEM (single-end, so no --paired-end) ------------------------------
rule rsem_quant:
    input:
        bam=OUT + "/mapping/{srr}/Aligned.toTranscriptome.out.bam",
        ref=config["rsem_ref"] + ".seq",
    output:
        genes=OUT + "/rsem/{srr}/{srr}.genes.results",
    threads: 10
    resources:
        mem_mb_per_cpu=1000,    # x 10 threads = 10 GB
        runtime=120,
    params:
        ref=config["rsem_ref"],
        prefix=OUT + "/rsem/{srr}/{srr}",
    shell:
        "rsem-calculate-expression --alignments -p {threads} {input.bam} {params.ref} {params.prefix}"


# ---- 7. second mapping strategy: kallisto pseudoalignment (same transcripts as RSEM) ------------
rule kallisto_index:
    input:
        fa=config["rsem_ref"] + ".transcripts.fa",
    output:
        idx=config["kallisto_index"],
    resources:
        mem_mb_per_cpu=16000,
        runtime=120,
    shell:
        "kallisto index -i {output.idx} {input.fa}"


rule kallisto_quant:
    input:
        fq=OUT + "/rawdata/{srr}.fastq.gz",
        idx=config["kallisto_index"],
    output:
        tsv=OUT + "/kallisto/{srr}/abundance.tsv",
    threads: 8
    resources:
        mem_mb_per_cpu=2000,
        runtime=60,
    params:
        out=OUT + "/kallisto/{srr}",
        length=config["kallisto_fragment_length"],
        sd=config["kallisto_fragment_sd"],
    shell:
        # single-end reads: kallisto cannot estimate the fragment length, so we have to give it
        "kallisto quant -i {input.idx} -o {params.out} --single -l {params.length} -s {params.sd} "
        "-t {threads} {input.fq}"


# ---- 8. one gene x sample table (TPM and counts) per method ------------------------------------
def method_files(wc):
    pattern = {
        "star_rsem": OUT + "/rsem/{srr}/{srr}.genes.results",
        "star_counts": OUT + "/mapping/{srr}/ReadsPerGene.out.tab",
        "kallisto": OUT + "/kallisto/{srr}/abundance.tsv",
    }[wc.method]
    return expand(pattern, srr=SAMPLES)


rule merge_matrices:
    input:
        files=method_files,
        gtf=config["gtf"],
    output:
        tpm=OUT + "/matrices/{method}_tpm.tsv",
        counts=OUT + "/matrices/{method}_counts.tsv",
    wildcard_constraints:
        method="star_rsem|star_counts|kallisto",
    resources:
        mem_mb_per_cpu=8000,
        runtime=30,
    params:
        script=workflow.basedir + "/workflow/scripts/merge.py",
        samples=" ".join(SAMPLES),
    shell:
        "python {params.script} --method {wildcards.method} --gtf {input.gtf} "
        "--tpm {output.tpm} --counts {output.counts} --samples {params.samples} --files {input.files}"


# =================================================================================================
# ANALYSIS (separate target, runs in minutes, no internet needed):   snakemake analysis --cores 4
# Everything is chosen in the "analysis" block of config/config.yaml.
# =================================================================================================
A = config.get("analysis", {})
AOUT = A.get("outdir", "analysis_out")
MATRICES = A.get("matrices") or OUT + "/matrices"
A_METHODS = A.get("methods", METHODS)
A_TESTS = A.get("de_tests", ["ancova"])
A_CORR = A.get("corrections", ["holm"])
A_STEPS = A.get("steps", ["qc", "de", "enrichment", "summary"])
DROP = ",".join(A.get("drop_samples") or []) or "none"
COMBOS = expand(AOUT + "/{method}/{test}/{correction}", method=A_METHODS, test=A_TESTS, correction=A_CORR)


def analysis_targets(wc=None):
    t = [c + "/degs.csv" for c in COMBOS] + [c + "/volcano.png" for c in COMBOS]
    if "qc" in A_STEPS:
        t += expand(AOUT + "/{method}/qc_pca.png", method=A_METHODS)
    if "enrichment" in A_STEPS:
        t += [c + "/go_peak_layer.csv" for c in COMBOS]
    if "summary" in A_STEPS:
        t.append(AOUT + "/summary/deg_counts.csv")
        if len(A_METHODS) > 1:
            t.append(AOUT + "/summary/methods/overview.csv")
    return t


wildcard_constraints:
    method="star_rsem|star_counts|kallisto",
    test="ancova|deseq2",
    correction="holm|hochberg|hommel|bonferroni|BH|BY|fdr|none",


rule analysis:
    input:
        analysis_targets,


rule analysis_prepare:
    input:
        tpm=MATRICES + "/{method}_tpm.tsv",
        counts=MATRICES + "/{method}_counts.tsv",
        meta=config["sample_table"],
    output:
        rds=AOUT + "/{method}/prepared.rds",
        pca=AOUT + "/{method}/qc_pca.png",
        corr=AOUT + "/{method}/qc_correlation.png",
        txt=AOUT + "/{method}/qc_summary.txt",
    params:
        drop=DROP,
    localrule: True
    shell:
        "Rscript {workflow.basedir}/workflow/scripts/analysis_prepare.R {input.tpm} {input.counts} {input.meta} "
        "{params.drop} {output.rds} {output.pca} {output.corr} {output.txt}"


rule analysis_de:
    input:
        rds=AOUT + "/{method}/prepared.rds",
    output:
        csv=AOUT + "/{method}/{test}/pvalues.csv",
    localrule: True
    shell:
        "Rscript {workflow.basedir}/workflow/scripts/analysis_de.R {input.rds} {wildcards.test} {output.csv}"


rule analysis_select:
    input:
        csv=AOUT + "/{method}/{test}/pvalues.csv",
        names=config["gene_names"],
    output:
        all=AOUT + "/{method}/{test}/{correction}/all_genes.csv",
        degs=AOUT + "/{method}/{test}/{correction}/degs.csv",
        volcano=AOUT + "/{method}/{test}/{correction}/volcano.png",
    params:
        p=A.get("padj_cutoff", 0.1),
        fc=A.get("fc_cutoff", 2),
    localrule: True
    shell:
        "Rscript {workflow.basedir}/workflow/scripts/analysis_select.R {input.csv} {input.names} {wildcards.correction} "
        "{params.p} {params.fc} {output.all} {output.degs} {output.volcano}"


rule analysis_enrichment:
    input:
        all=AOUT + "/{method}/{test}/{correction}/all_genes.csv",
    output:
        csv=AOUT + "/{method}/{test}/{correction}/go_peak_layer.csv",
        png=AOUT + "/{method}/{test}/{correction}/go_peak_layer.png",
    localrule: True
    shell:
        "Rscript {workflow.basedir}/workflow/scripts/analysis_enrich.R {input.all} {output.csv} {output.png}"


rule analysis_summary:
    input:
        degs=[c + "/degs.csv" for c in COMBOS],
        names=config["gene_names"],
    output:
        AOUT + "/summary/deg_counts.csv",
    params:
        out=AOUT + "/summary",
    localrule: True
    shell:
        "Rscript {workflow.basedir}/workflow/scripts/analysis_summary.R {input.names} {params.out} {input.degs}"


rule analysis_compare_methods:
    input:
        expand(MATRICES + "/{method}_{kind}.tsv", method=A_METHODS, kind=["tpm", "counts"]),
        meta=config["sample_table"],
        names=config["gene_names"],
    output:
        AOUT + "/summary/methods/overview.csv",
    params:
        out=AOUT + "/summary/methods",
    localrule: True
    shell:
        "Rscript {workflow.basedir}/workflow/scripts/compare_methods.R {MATRICES} {input.meta} {input.names} {params.out}"
