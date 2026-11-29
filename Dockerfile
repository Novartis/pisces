FROM ubuntu:22.04

ARG DEBIAN_FRONTEND=noninteractive

COPY . /pisces
WORKDIR /pisces

# System dependencies:
# - build-essential/r-base-dev so renv can compile R packages
# - libtbb2 for the bundled salmon 1.3.0 binary (it links libtbb.so.2)
# - python3/pip/git for the PISCES install (setuptools_scm needs .git)
# - common libraries used by Bioconductor/tidyverse R packages
RUN apt-get update && apt-get install -y --no-install-recommends \
        ca-certificates \
        gnupg \
        curl \
        build-essential \
        libtbb2 \
        python3 \
        python3-pip \
        git \
        libcurl4-openssl-dev \
        libssl-dev \
        libxml2-dev \
        libgit2-dev \
        libbz2-dev \
        liblzma-dev \
        libzstd-dev \
        libpng-dev \
        libjpeg-dev \
    && curl -fsSL https://cloud.r-project.org/bin/linux/ubuntu/marutter_pubkey.asc \
        | gpg --dearmor -o /usr/share/keyrings/r-project.gpg \
    && echo "deb [signed-by=/usr/share/keyrings/r-project.gpg] https://cloud.r-project.org/bin/linux/ubuntu jammy-cran40/" \
        > /etc/apt/sources.list.d/r-project.list \
    && apt-get update \
    && apt-get install -y --no-install-recommends r-base r-base-dev \
    && rm -rf /var/lib/apt/lists/*

# renv is required by pisces/R/set_up_dependencies.R
RUN Rscript -e "install.packages('renv', repos='https://cloud.r-project.org')"

# Install PISCES, bundled salmon, and the R analysis dependencies.
# Ubuntu 22.04 ships an old pip/setuptools; upgrade them so setuptools_scm's
# PEP 517 metadata generation works.
RUN ln -s /usr/bin/python3 /usr/bin/python \
    && python3 -m pip install --no-cache-dir --upgrade pip setuptools wheel vcs_versioning \
    && python3 -m pip install --no-cache-dir -e . \
    && pisces --version \
    && pisces_dependencies

ENTRYPOINT ["pisces"]
CMD ["--help"]
