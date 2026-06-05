FROM condaforge/mambaforge:latest

RUN mamba install -y -c bioconda -c conda-forge \
    fastqc=0.12.1 \
    fastp=0.23.4 \
    spades=3.15.5 \
    bwa=0.7.17 \
    samtools=1.19.2 \
    bcftools=1.17 \
    python=3.10 \
    matplotlib=3.8.0 \
    sra-tools=3.0.3 \
    multiqc=1.21