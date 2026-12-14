# Use the official Python image from the Docker Hub
FROM python:3.6.15-slim

# Set the working directory
WORKDIR /app

# Copy the requirements file into the container
COPY requirements.txt .

# Debian 11 (the base of this image) has moved to archive.debian.org: use it for apt
RUN sed -i -e 's|deb.debian.org|archive.debian.org|g' -e 's|security.debian.org|archive.debian.org|g' /etc/apt/sources.list && \
        echo 'Acquire::Check-Valid-Until "false";' > /etc/apt/apt.conf.d/99archive

# Install the dependencies
RUN apt-get update && \
        apt-get install -y --no-install-recommends \
        curl \
        ca-certificates \
        bzip2 \
        gcc \
        build-essential \
        autoconf \
        automake \
        libffi-dev \
        libssl-dev \
        git \
        zlib1g-dev \
        libbz2-dev \
        liblzma-dev \
        libcurl4-openssl-dev \
        libncurses5-dev \
        libpng-dev \
        && \
        pip install --no-cache-dir -r requirements.txt && \
        rm -rf /var/lib/apt/lists/*

# Install samtools (with its bundled htslib) from source: the Debian package (1.11) cannot decode CRAM 3.1
ARG SAMTOOLS_VERSION=1.22.1
RUN curl -fsSL https://github.com/samtools/samtools/releases/download/${SAMTOOLS_VERSION}/samtools-${SAMTOOLS_VERSION}.tar.bz2 | tar -xj -C /tmp && \
        cd /tmp/samtools-${SAMTOOLS_VERSION} && \
        ./configure --prefix=/usr/local && \
        make -j4 && make install && \
        cd / && rm -rf /tmp/samtools-${SAMTOOLS_VERSION} && \
        samtools --version

# Install TRF
RUN git clone https://github.com/Benson-Genomics-Lab/TRF.git /opt/TRF
# Set up build directory
WORKDIR /opt/TRF/build
# Configure and build TRF (autoconf/automake: git checkout timestamps make the build regenerate its autotools files)
RUN ../configure && make
# Make it system-wide available
RUN cp src/trf /usr/local/bin/trf

# Install Otter
RUN git clone --branch development --recursive https://github.com/holstegelab/otter.git /opt/otter2
# Set up build directory
WORKDIR /opt/otter2/include/WFA2-lib
RUN make clean setup lib_wfa
WORKDIR /opt/otter2
RUN mkdir build
RUN make
# Make it system-wide available
RUN cp build/otter /usr/local/bin/otter

# Clone the TREAT GitHub repository (another branch: docker build --build-arg TREAT_BRANCH=<branch> ...)
ARG TREAT_BRANCH=main
RUN git clone --branch ${TREAT_BRANCH} https://github.com/holstegelab/treat.git /app/treat

# Change working directory to the cloned repository
WORKDIR /app/treat

# Clean image by removing unnecessary programs
RUN apt-get update && apt-get install -y --no-install-recommends \
        build-essential \
        libssl-dev \
        libffi-dev \
        r-base \
        && apt-get autoremove -y \
        && rm -rf /var/lib/apt/lists/*

# Install R packages
RUN Rscript -e "install.packages(c('data.table', 'stringr', 'argparse', 'ggplot2', 'dplyr', 'dendextend', 'berryFunctions'), verbose=F, repos='http://cran.rstudio.com/')"

# Copy the rest of your application files
# COPY . .

# Define the default command to run your application
ENTRYPOINT ["python", "bin/TREAT.py"]
#ENTRYPOINT ["bash"]