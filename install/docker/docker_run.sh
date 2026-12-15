#!/bin/bash
################################################
# Example commands to run TREAT with the Docker image, on the test data of this repository.
# Build the image first (see README.md), then run this script from the TREAT folder:
#   bash install/docker/docker_run.sh /path/to/GRCh38_full_analysis_set_plus_decoy_hla.fa
# The reference must be indexed (.fai). The test data are aligned to GRCh38_full_analysis_set_plus_decoy_hla.fa,
# available from https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/technical/reference/GRCh38_reference_genome/
# If docker needs root on your system, run the script with sudo.
################################################
set -euo pipefail

REFERENCE=$(realpath "${1:?usage: bash install/docker/docker_run.sh /path/to/reference.fa}")
IMAGE=${IMAGE:-treat}

# Folders mounted in the container: test data as /data, the reference folder as /ref, the output folder as /out
DATA=$(realpath test_data)
OUTPUT=$(realpath -m docker_test_output)
mkdir -p "${OUTPUT}"
MOUNTS="-v ${DATA}:/data -v $(dirname "${REFERENCE}"):/ref -v ${OUTPUT}:/out"
REF=/ref/$(basename "${REFERENCE}")
BED=/data/RFC1_TR_example.bed

# Assembly-based genotyping of all BAM files in test_data
docker run --rm ${MOUNTS} ${IMAGE} \
        assembly -b ${BED} -i /data -r ${REF} -o /out/assembly

# Read-based genotyping of 2 BAM files
docker run --rm ${MOUNTS} ${IMAGE} \
        reads -b ${BED} -i /data/HG002.bam,/data/HG005.bam -r ${REF} -o /out/reads

# Assembly-based genotyping of CRAM files
docker run --rm ${MOUNTS} ${IMAGE} \
        assembly -b ${BED} -i /data/cram/HG002.cram,/data/cram/HG005.cram -r ${REF} -o /out/assembly_cram

# Outlier analysis, with known allele size boundaries
docker run --rm ${MOUNTS} ${IMAGE} \
        analysis -a outlier -v /out/assembly/sample.vcf.gz -r all -k /data/known_boundaries.txt -o /out/outlier

# Case-control analysis
docker run --rm ${MOUNTS} ${IMAGE} \
        analysis -a case-control -v /out/assembly/sample.vcf.gz -r all -l /data/case_control_labels.txt -o /out/case_control

# Plot
docker run --rm ${MOUNTS} ${IMAGE} \
        plot -v /out/assembly/sample.vcf.gz -r all -o /out/plot

echo "Outputs are in ${OUTPUT}"
