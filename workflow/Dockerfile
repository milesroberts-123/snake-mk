FROM condaforge/miniforge3:latest
LABEL io.github.snakemake.containerized="true"
LABEL io.github.snakemake.conda_env_hash="a341135f4c5ac85de4efbe3946b6b8d6e05a355486be9dca3caa8208a5885e27"

# Step 2: Retrieve conda environments

# Conda environment:
#   source: workflow/envs/biopython.yaml
#   prefix: /conda-envs/be5a94d3f53c453b95cb5968f8c38461
#   name: biopython
#   channels:
#     - bioconda
#     - conda-forge
#   dependencies:
#     - python=3.12
#     - biopython=1.87
#     - click=8.1
RUN mkdir -p /conda-envs/be5a94d3f53c453b95cb5968f8c38461
COPY workflow/envs/biopython.yaml /conda-envs/be5a94d3f53c453b95cb5968f8c38461/environment.yaml

# Conda environment:
#   source: workflow/envs/degenotate.yaml
#   prefix: /conda-envs/4fa8d22e5cee3519d66d61960a665861
#   name: degenotate
#   channels:
#     - bioconda
#     - conda-forge
#   dependencies:
#     - degenotate=1.4.0
RUN mkdir -p /conda-envs/4fa8d22e5cee3519d66d61960a665861
COPY workflow/envs/degenotate.yaml /conda-envs/4fa8d22e5cee3519d66d61960a665861/environment.yaml

# Conda environment:
#   source: workflow/envs/orthofinder.yaml
#   prefix: /conda-envs/77bc0b671eb46fc9b68867651a9eac21
#   name: orthofinder
#   channels:
#     - bioconda
#     - conda-forge
#   dependencies:
#     - python=3.12
#     - orthofinder=3.1.5
#     - seqkit=2.13.0
#     # orthofinder imports ete4 at startup, and ete4.smartview imports its whole
#     # web-view stack eagerly (ete4/smartview/explorer.py: cheroot, brotli,
#     # bottle) before OrthoFinder prints anything. The bioconda closure leaves
#     # all three unsatisfied. `brotli` alone is the C library + CLI; the Python
#     # module is brotli-python (PyPI: Brotli).
#     - brotli-python
#     - bottle
#     - cheroot
#     # OrthoFinder imports rich inside a bare `except ImportError: ...` and then
#     # uses rich.console.Console unconditionally, so a missing rich surfaces as
#     # `NameError: name 'Console' is not defined` rather than an ImportError.
#     - rich
RUN mkdir -p /conda-envs/77bc0b671eb46fc9b68867651a9eac21
COPY workflow/envs/orthofinder.yaml /conda-envs/77bc0b671eb46fc9b68867651a9eac21/environment.yaml

# Conda environment:
#   source: workflow/envs/paml.yaml
#   prefix: /conda-envs/aa371adaa3eea2a82a1631c8e16d77c3
#   name: paml
#   channels:
#     - bioconda
#     - conda-forge
#   dependencies:
#     - mafft=7.525
#     - paml=4.10.10
#     - pal2nal=14.1
#     # python is required by the mk subworkflow scripts that run in this env
#     # (mk_codon_align -> mk_align_pairs.py, mk_codeml -> mk_codeml.py). Without
#     # it `python3` fell through to the Savio OS python 3.6 and the scripts died
#     # on 3.7+ APIs (subprocess capture_output). The dnds rules don't use it.
#     - python=3.12
RUN mkdir -p /conda-envs/aa371adaa3eea2a82a1631c8e16d77c3
COPY workflow/envs/paml.yaml /conda-envs/aa371adaa3eea2a82a1631c8e16d77c3/environment.yaml

# Conda environment:
#   source: workflow/envs/pnps.yaml
#   prefix: /conda-envs/88d2c71dd9183f0670f2d35c13cfa6e0
#   name: pnps
#   channels:
#     - bioconda
#     - conda-forge
#   dependencies:
#     - python=3.12
#     - pysam=0.24.1
#     - biopython=1.88
#     # CLI in workflow/scripts/PnPs.py
#     - click=8.1
RUN mkdir -p /conda-envs/88d2c71dd9183f0670f2d35c13cfa6e0
COPY workflow/envs/pnps.yaml /conda-envs/88d2c71dd9183f0670f2d35c13cfa6e0/environment.yaml

# Conda environment:
#   source: workflow/envs/seqkit.yaml
#   prefix: /conda-envs/aecec176a945a68ba0dc96b752f61865
#   name: seqkit
#   channels:
#     - bioconda
#     - conda-forge
#   dependencies:
#     - seqkit=2.14.0
RUN mkdir -p /conda-envs/aecec176a945a68ba0dc96b752f61865
COPY workflow/envs/seqkit.yaml /conda-envs/aecec176a945a68ba0dc96b752f61865/environment.yaml

# Step 3: Generate conda environments

RUN conda env create --prefix /conda-envs/be5a94d3f53c453b95cb5968f8c38461 --file /conda-envs/be5a94d3f53c453b95cb5968f8c38461/environment.yaml && \
    conda env create --prefix /conda-envs/4fa8d22e5cee3519d66d61960a665861 --file /conda-envs/4fa8d22e5cee3519d66d61960a665861/environment.yaml && \
    conda env create --prefix /conda-envs/77bc0b671eb46fc9b68867651a9eac21 --file /conda-envs/77bc0b671eb46fc9b68867651a9eac21/environment.yaml && \
    conda env create --prefix /conda-envs/aa371adaa3eea2a82a1631c8e16d77c3 --file /conda-envs/aa371adaa3eea2a82a1631c8e16d77c3/environment.yaml && \
    conda env create --prefix /conda-envs/88d2c71dd9183f0670f2d35c13cfa6e0 --file /conda-envs/88d2c71dd9183f0670f2d35c13cfa6e0/environment.yaml && \
    conda env create --prefix /conda-envs/aecec176a945a68ba0dc96b752f61865 --file /conda-envs/aecec176a945a68ba0dc96b752f61865/environment.yaml && \
    conda clean --all -y
