FROM condaforge/miniforge3:latest
LABEL io.github.snakemake.containerized="true"
LABEL io.github.snakemake.conda_env_hash="b1d614bb19bfef8ec90f7e2513e124ee1920a48c792f63a9b3d9fb141c8ad4f3"

# Step 2: Retrieve conda environments

# Conda environment:
#   source: https://github.com/snakemake/snakemake-wrappers/raw/v5.2.1/bio/fastqc/environment.yaml
#   prefix: /conda-envs/24b8923f8e4abe077ffe95b01bfc1652
#   channels:
#     - conda-forge
#     - bioconda
#     - nodefaults
#   dependencies:
#     - fastqc =0.12.1
#     - snakemake-wrapper-utils =0.6.2
RUN mkdir -p /conda-envs/24b8923f8e4abe077ffe95b01bfc1652
ADD https://github.com/snakemake/snakemake-wrappers/raw/v5.2.1/bio/fastqc/environment.yaml /conda-envs/24b8923f8e4abe077ffe95b01bfc1652/environment.yaml

# Conda environment:
#   source: https://github.com/snakemake/snakemake-wrappers/raw/v9.18.0/bio/cutadapt/se/environment.yaml
#   prefix: /conda-envs/24864fe2fb080d68e0e41c2f30a1cb32
#   channels:
#     - conda-forge
#     - bioconda
#     - nodefaults
#   dependencies:
#     - cutadapt =5.2
RUN mkdir -p /conda-envs/24864fe2fb080d68e0e41c2f30a1cb32
ADD https://github.com/snakemake/snakemake-wrappers/raw/v9.18.0/bio/cutadapt/se/environment.yaml /conda-envs/24864fe2fb080d68e0e41c2f30a1cb32/environment.yaml

# Conda environment:
#   source: https://github.com/snakemake/snakemake-wrappers/raw/v9.18.0/bio/multiqc/environment.yaml
#   prefix: /conda-envs/43340c98ee16cbaa141fbba9b9dd2847
#   channels:
#     - conda-forge
#     - bioconda
#     - nodefaults
#   dependencies:
#     - multiqc =1.35
#     - snakemake-wrapper-utils =0.9.0
RUN mkdir -p /conda-envs/43340c98ee16cbaa141fbba9b9dd2847
ADD https://github.com/snakemake/snakemake-wrappers/raw/v9.18.0/bio/multiqc/environment.yaml /conda-envs/43340c98ee16cbaa141fbba9b9dd2847/environment.yaml

# Conda environment:
#   source: workflow/envs/methods.yaml
#   prefix: /conda-envs/2564e9cb59600122195e7c187692c4f5
#   # Methods section of the run (snakemake-methods); git for the commits of
#   # BAGEL2 and DrugZ
#   name: methods
#   channels:
#     - conda-forge
#     - nodefaults
#   dependencies:
#     - conda-forge::python=3.12
#     - conda-forge::jinja2=3.1
#     - conda-forge::pyyaml=6.0
#     - conda-forge::git=2.47.1
#     - conda-forge::pip
#     - pip:
#         - git+https://github.com/niekwit/snakemake-methods@v0.1.1
RUN mkdir -p /conda-envs/2564e9cb59600122195e7c187692c4f5
COPY workflow/envs/methods.yaml /conda-envs/2564e9cb59600122195e7c187692c4f5/environment.yaml

# Conda environment:
#   source: workflow/envs/stats.yaml
#   prefix: /conda-envs/34ba55272752c8e04b955ce7fcd8594a
#   name: stats
#   channels:
#     - conda-forge
#     - bioconda
#   dependencies:
#     - r-base=4.3.3
#     - r-tidyverse=2.0.0
#     - r-cowplot=1.1.1
#     - r-viridis=0.6.4
#     - r-ggrepel=0.9.4
#     - bioconda::r-crisprcleanr=3.0.0
#     - python=3.10.12
#     - mageck=0.5.9
#     - numpy<1.24
#     - pandas=2.0.3
#     - scipy=1.11.1
#     - scikit-learn=1.3.0
#     - seaborn=0.12.2
#     - click=8.1.7
#     - bowtie=1.3.1
#     - conda-forge::git=2.47.1
#     - samtools=1.21
#     - conda-forge::bash=5.2.37
#     - conda-forge::gzip=1.14
#     - conda-forge::requests
#     - conda-forge::plotly
#     - conda-forge::python-kaleido
#     - conda-forge::jq
#     # System libraries needed by the Chrome that kaleido downloads for the QC
#     # report's PDF export, which minimal containers don't have (see
#     # _use_managed_chrome in scripts/qc/report_html.py)
#     - conda-forge::alsa-lib
#     - conda-forge::atk-1.0
#     - conda-forge::at-spi2-atk
#     - conda-forge::at-spi2-core
#     - conda-forge::dbus
#     - conda-forge::libcups
#     - conda-forge::libgbm
#     - conda-forge::libxkbcommon
#     - conda-forge::nspr
#     - conda-forge::nss
#     - conda-forge::xorg-libxcomposite
#     - conda-forge::xorg-libxdamage
#     - conda-forge::xorg-libxfixes
#     - conda-forge::xorg-libxrandr
#     # Font for that Chrome (containers have no system fonts); Roboto is in the
#     # QC report's font list (Inter isn't on conda-forge)
#     - conda-forge::font-ttf-roboto
RUN mkdir -p /conda-envs/34ba55272752c8e04b955ce7fcd8594a
COPY workflow/envs/stats.yaml /conda-envs/34ba55272752c8e04b955ce7fcd8594a/environment.yaml

# Step 3: Generate conda environments

RUN conda env create --prefix /conda-envs/24b8923f8e4abe077ffe95b01bfc1652 --file /conda-envs/24b8923f8e4abe077ffe95b01bfc1652/environment.yaml && \
    conda env create --prefix /conda-envs/24864fe2fb080d68e0e41c2f30a1cb32 --file /conda-envs/24864fe2fb080d68e0e41c2f30a1cb32/environment.yaml && \
    conda env create --prefix /conda-envs/43340c98ee16cbaa141fbba9b9dd2847 --file /conda-envs/43340c98ee16cbaa141fbba9b9dd2847/environment.yaml && \
    conda env create --prefix /conda-envs/2564e9cb59600122195e7c187692c4f5 --file /conda-envs/2564e9cb59600122195e7c187692c4f5/environment.yaml && \
    conda env create --prefix /conda-envs/34ba55272752c8e04b955ce7fcd8594a --file /conda-envs/34ba55272752c8e04b955ce7fcd8594a/environment.yaml && \
    conda clean --all -y