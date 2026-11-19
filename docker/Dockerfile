FROM mambaorg/micromamba:2.9.0-ubuntu26.04
# FROM mambaorg/micromamba:2.5.0-ubuntu24.04

# need to do this becuase micromamba switched the default user to not be root which makes it impossible to update or install stuff to the the image with apt-get
USER root

#ENV PATH=/opt/conda/bin:$PATH
SHELL ["/bin/bash","-l", "-c"]

WORKDIR /code
ENV SETUP_HOME=/code
ENV LANG=C.UTF-8 LC_ALL=C.UTF-8
ARG DEBIAN_FRONTEND=noninteractive

ENV PATH=/usr/bin/micromamba:$PATH
ENV PATH=/opt/conda/bin:$PATH
ENV MAMBA_NO_LOW_SPEED_LIMIT=1

COPY . /code/.

RUN apt-get update --fix-missing && \
    apt-get install -y autotools-dev automake cmake curl grep sed dpkg \
    fuse zip openjdk-25-jdk pkg-config vim \
    wget bzip2 build-essential sudo \
    ca-certificates git libglib2.0-0 libxext6 libsm6 \
    libxrender1 mercurial subversion \
    zlib1g-dev libncurses5-dev libgdbm-dev libnss3-dev \
    libssl-dev libreadline-dev libffi-dev libsqlite3-dev \
    libbz2-dev liblzma-dev libcurl3-dev checkinstall \
    software-properties-common less unzip unrar-free tar gzip && \
    # clean up! clean up! everybody, everywhere!
    # clean up! clean up! everybody do your share!
    apt-get -y autoremove && apt-get -y clean && \
# do not need since you are starting with an env that has appropriate python (not needed)
# RUN conda update -n base -c defaults conda
# RUN echo "python 3.11.*" > /opt/conda/conda-meta/pinned
# if you were setting up outside of the base env then do the following to create clone of env 
# RUN conda create -n ggplotGATK -y --file r4.3.2_seurat5.0.1_CosMx1.2.2_Xenium_spec_file_20240301_163320.txt
# starting by just installing the necessary packages in the base env.
# use base env to make sure it is still accessible when the images /home is replaced by the one on compute1.
# switched to useing micromamba instead of conda base image since I can install whatever verson of python I want in it.
# in the docker image the micromamba executable is located at /usr/bin/micromamba 
# yml file was built by doing this:
# conda env export > r4.3.2_seurat5.0.1_python3.12.1_env_20261007.yml
# then :
# $ R
# > test <- installed.packages()
# > write.table(test, 'seurat5.0.1_env_R_table_20261007_quote.csv', sep=",", quote=T)
# then finding backages without "base" in the 'Priority' column of seurat5.0.1_env_R_table_20261007_quote.tsv that were not also listed in r4.3.2_seurat5.0.1_python3.12.1_env_20261007.yml.
# Of these, those that were avialable via conda-forge were added at the bottom of the yml. Those that were not were then installed via R -e
    micromamba env update --file /code/r4.5.3_seurat5.5.1_env_20261105_full.yml && \
    #R -e "remotes::install_github(c('satijalab/seurat-data'), dependencies=FALSE, upgrade_dependencies = FALSE); install.packages(c('RcppHungarian'), version = '0.3', repos='http://cran.us.r-project.org', dependencies=FALSE); install.packages(c('skewMLRM'), version = '1.7', repos='http://cran.us.r-project.org', dependencies=FALSE); install.packages('TruncatedDistributions', version = '1.0', repos='http://R-Forge.R-project.org'); install.packages(c('jaccard'), version = '0.1.2', repos='http://cran.us.r-project.org', dependencies=FALSE); install.packages(c('scCustomize'), version = '3.0.1', repos='http://cran.us.r-project.org', dependencies=FALSE)" && \
    echo "micromamba activate base" >> ~/.bashrc && \
    cp ~/.bashrc /code/bashrc && \
    chmod -R 777 /code && \
    # clean up! clean up! everybody, everywhere!
    # clean up! clean up! everybody do your share!
    micromamba clean -afy && \
    pip cache purge && \
    apt-get clean && apt-get purge && \
    rm -rf /var/lib/apt/lists/* /tmp/* /var/tmp/*

# ENV PATH="/opt/conda/envs/base/bin:$PATH" If you are only using the base environment with micromamba then everything is isntalled in the /opt/conda/bin folder
# /opt/conda/envs/ is only created if you install an environment named something other than "base"
# SHELL ["micromamba", "run", "--no-capture-output", "-n", "base", "/bin/bash", "-c"]

# leave this commented out or permissions may not work properly for some tools when tested on RIS compute1
# USER mambauser

