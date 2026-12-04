FROM python:3.10

LABEL maintainer="Afonso M. Bravo"
LABEL description="tnseeker: transposon insertion sequencing (Tn-seq) analysis, from reads to insertions and gene essentiality"

RUN apt-get update && \
    apt-get install -y ncbi-blast+ bowtie2 && \
    rm -rf /var/lib/apt/lists/*

# Installs tnseeker from this copy of the repository, so the image always matches its source.
COPY . /tmp/tnseeker
RUN python -m pip install --no-cache-dir --upgrade pip && \
    python -m pip install --no-cache-dir /tmp/tnseeker && \
    rm -rf /tmp/tnseeker

# ignore packages in the user's ~/.local (Singularity mounts the home folder): they would
# override the image's own numpy, pandas, ...
ENV PYTHONNOUSERSITE=1

WORKDIR /data
CMD ["bash"]
