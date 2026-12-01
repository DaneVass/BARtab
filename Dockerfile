FROM mambaorg/micromamba:1.5.10
LABEL authors="Dane Vassiliadis" \
      description="Docker image containing all software requirements for the BARtab nextflow pipeline"

# run as root like the previous nf-core based image, so Nextflow can write to the work directory on Linux hosts
USER root

# procps provides ps, which Nextflow uses to collect task metrics
RUN apt-get update && apt-get install -y --no-install-recommends procps && rm -rf /var/lib/apt/lists/*

# Install the conda environment from conda-forge and bioconda only (no Anaconda defaults channel)
COPY environment.yaml /tmp/environment.yaml
RUN micromamba create -y -f /tmp/environment.yaml && micromamba clean -a -y

# Add conda installation dir to PATH (instead of doing 'conda activate')
ENV PATH=/opt/conda/envs/bartab-1.7/bin:$PATH

# Dump the details of the installed packages to a file for posterity
RUN micromamba env export -n bartab-1.7 > /bartab-1.7.yaml
