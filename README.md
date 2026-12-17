# TREAT (Tandem REpeat Annotation Toolkit)

![TREAT](/doc/Figure_TREAT_original.png)

## TREAT in a nutshell
**TREAT** is a command line tool written in **Python** and **R** (for plotting) that can be used to work with tandem repeats and structural variants from long-read sequencing data. **TREAT** was developed specifically for long-read sequencing data. However, it can potentially be used with any sequencing data, including PacBio, Oxford Nanopore, and Illumina.  
**TREAT** integrates a novel targeted local assembler, [**otter**](https://github.com/holstegelab/otter)

## Publication and citation

**TREAT** and **otter** were published in *Genome Research* in 2024. If you use these tools, please cite:

Tesi N, Salazar A, Zhang Y, et al. (2024). **Characterizing tandem repeat complexities across long-read sequencing platforms with TREAT and otter.** *Genome Research*, **34**(11), 1942–1953. [doi:10.1101/gr.279351.124](https://doi.org/10.1101/gr.279351.124). [Full text](https://genome.cshlp.org/content/34/11/1942).


## How do you install TREAT
Depending on your system and your preferences, you can install **TREAT** and **otter** in various ways:  
- manually, installing the necessary libraries and packages  
- using the provided **Conda** environment  
- using the provided **Docker** image (recommended option)  

Independently from how you want to install **TREAT** and **otter**, you should clone this repository first by typing:  
`git clone https://github.com/holstegelab/TREAT.git`

# Manual installation
To install **TREAT** and **otter** manually, the steps are:
- install **otter** following these [instructions](https://github.com/holstegelab/otter)  
- install **TREAT**  
To install **TREAT** manually, you can either use the `treat.yml` file that we provide, which contains all required packages. Alternatively, you can install the required packages manually. **TREAT** requires `pandas==1.1.5`, `pysam==0.19.1`, `pytrf==1.3.0`, `pyfaidx==0.6.4`, `pyfastx==2.1.0`, `biopython==1.79`, `scipy==1.5.3`, `scikit-learn==0.24.2`, `statsmodels==0.12.2`. In addition to these `python` packages, you need to install [trf](https://tandem.bu.edu/trf) as well as [samtools](https://www.htslib.org). To read CRAM files, use a recent samtools: we test with samtools 1.18 (htslib 1.17) and 1.22, while samtools 1.11 cannot read CRAM 3.1 files. For plots, **TREAT** uses `R` packages `data.table`, `stringr`, `argparse`, `ggplot2`, `dplyr`, `dendextend` and `berryFunctions`. We recommend using `python 3.6.15` and `R 4.3.0`. At the end of installation, you may need to make `TREAT.py` file and `otter` executables. You can do so by typing:  
`export PATH=/path/to/TREAT/bin/:$PATH`  
`export PATH=/path/to/otter/build/:$PATH`  

# Install with Conda
To install **TREAT** using `Conda`, you can use the `INSTALL.sh` script. This will install a fresh version of `python 3.6.15` in a new `Conda` environment called `treat`, along with the required packages. This script assumes you have `Conda` correctly installed in your system. If you are not familiar with Conda, please see [here](https://conda.io/projects/conda/en/latest/user-guide/getting-started.html).
You can run the script by typing:  
```
cd TREAT/install/conda
source INSTALL.sh
```
This script will install:
- `treat` environment, which contains all required packages  
- **otter** and its dependencies, and add **TREAT** and **otter** to the `PATH` of the environment  

To create only the environment, without **otter**, you can also use `conda` or `mamba` directly:
```
mamba env create -f TREAT/install/conda/treat.yml
conda activate treat
```
The environment uses only the `conda-forge` and `bioconda` channels, also when Anaconda's `defaults` channel is set in your `.condarc`.
Note that `R` needs to be installed separately in your system. When running the `plot` modules of **TREAT**, it will automatically install the required packages, if not present (`data.table`, `stringr`, `argparse`, `ggplot2`, `dplyr`, `dendextend`, `berryFunctions`).  

# Install with Docker
The easiest way to install **TREAT** is through the provided **Docker** image. You can build it with:  
```
cd TREAT/install/docker
docker build --network host -t treat .
```
The image contains **TREAT**, **otter**, `trf` and `samtools` 1.22. It clones **TREAT** from the `main` branch; to build another branch, add `--build-arg TREAT_BRANCH=<branch>`.

The entry point of the image is `TREAT.py`, so the **TREAT** command and its arguments follow the image name. Input and output folders must be mounted with `-v`, for example:
```
docker run --rm -v /path/to/data:/data -v /path/to/output:/out treat \
  assembly -i /data/sample.bam -b /data/regions.bed -r /data/reference.fa -o /out/assembly
```
The output files are owned by `root`. To open a shell in the image instead, use `docker run -it --rm --entrypoint bash treat`. More examples are in `install/docker/docker_run.sh`.

## What do you need to run TREAT
To run **TREAT**, you need:
- **TREAT** correctly installed and working in your system
- the target regions of interest in the form of a BED file. Please see BED file specifications [here](https://genome.ucsc.edu/FAQ/FAQformat.html#format1). Coordinates follow the BED convention: 0-based start, end exclusive (the region `chr4 100 158` is 58 bp long)
- the target genomes in the form of aligned and indexed BAM or CRAM file(s). Please see BAM file specifications [here](https://genome.ucsc.edu/goldenPath/help/bam.html) and CRAM specifications [here](https://samtools.github.io/hts-specs/CRAMv3.pdf). CRAM files are decoded with the reference genome given with `--ref`, which must be the one used to create them
- the reference genome that was used to align the genomes, in the form of an indexed FASTA file (`.fai`). Please see FASTA file specifications [here](https://www.ncbi.nlm.nih.gov/genbank/fastaformat/). GRCh38 is available [here](https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/)

## BAM and CRAM input
`reads` and `assembly` modes accept BAM and CRAM files, and both can be mixed in one run:
- every file needs an index (`.bai` for BAM, `.crai` for CRAM)
- CRAM files are decoded with the reference given with `-r / --ref`, which must be the reference the CRAM files were created with
- CRAM 3.0 and 3.1 are supported. The Docker image and the Conda environment provide a recent enough `samtools`; for a manual installation, see the `samtools` version above
- `reads` mode reads the CRAM files directly. **otter** reads BAM files only, so in `assembly` mode **TREAT** first extracts the reads around the target regions into temporary BAM files (see [Assembly analysis](#assembly-analysis))

In our tests, BAM and CRAM input give the same genotypes.

## What do you get as output
Both genotyping modes check BED chromosome names against the reference FASTA and every input BAM/CRAM file. Exact matches are preserved; otherwise, a `chr` prefix is added or removed only if the alternative name exists in all inputs (for example, `9` becomes `chr9` when the FASTA and BAM/CRAM files use `chr9`). The resolved names are used consistently for extraction, region IDs, and output. Incompatible BAM/CRAM and FASTA names or missing chromosomes cause a clear error. TREAT does not infer chromosome naming from the reference filename or convert genome coordinates.

**TREAT** output consists of:
- `treat_run.log`: a recapitulation of the job along with a replicable command
- `sample.vcf.gz` (with its index `sample.vcf.gz.tbi`): the main VCF file (VCF 4.2, bgzip-compressed and sorted) summarizing the genotype of the target regions in the target genomes. It can be read with standard tools such as `bcftools`, `pysam` or `cyvcf2`.

### VCF format
Each record is one BED region:
- `POS` is the BED start, i.e. the 1-based position of the base preceding the region (the *anchor* base). `REF` and `ALT` start with this anchor base, as usual for alleles that change length. `ID` is the BED region (`chrom:start-end`).
- `INFO`: `END` (BED end), `REF_MOTIF` and `REF_CN` (motif and number of copies in the reference genome), `REF_LEN` (length of the region in the reference genome).
- `FORMAT` is `GT:QC:GT_LEN:MOTIF:CN:CN_REF:DP`. Except `GT` and `QC`, fields have one value per haplotype, separated by a comma, in the same order as the alleles in `GT`:
  - `GT`: phased genotype. In `assembly` mode, `ALT` contains the assembled allele sequences and `GT` gives the allele of each haplotype. In `reads` mode alleles are not sequence-resolved, so `ALT` is `.` and `GT` is missing (`.|.`): use `GT_LEN`.
  - `QC`: `PASS`, or the reason for a missing genotype (`NO_ASSEMBLY`, `TOO_MANY_HAPLOTYPES` in `assembly` mode; `FAILED`, `LOW_COVERAGE`, `HIGH_CLIPPING` in `reads` mode).
  - `GT_LEN`: allele length in bp. Like `REF_LEN`, it excludes the anchor base, so an allele identical to the reference has length BED end - BED start.
  - `MOTIF`, `CN`: consensus motif and number of copies found in each haplotype. `CN_REF`: allele length divided by the length of the reference motif.
  - `DP`: depth supporting each haplotype.

By default, samples are named after the BAM/CRAM files (file name without `.bam`/`.cram`). Use `-n / --sampleName` (comma-separated, in the same order as the input files) to choose other names.

VCF files produced by older versions of TREAT (`FORMAT` `QC;GT;GT_LEN;...` or `QC;GT;MOTIF;...`) can still be used by the `analysis` and `plot` modules, but not by `merge`. In these files, allele lengths included the anchor base and are 1 bp longer than in the current format.

## Toolkit
**TREAT** contains several tools to manipulate and analyze sequencing data:  
- `assembly`: genotype the target regions in the target genomes with targeted local assembly of the reads using **otter**. Alleles are sequence-resolved: the VCF contains the assembled allele sequences and their sizes  
- `reads`: genotype the target regions in the target genomes using single reads and a clustering framework. Genotypes are given as the allele sizes of the region of interest  
- `analysis`: can be used to do downstream analysis of tandem repeats. Currently, two analyses are implemented: outlier analysis and case-control analysis  
- `plot`: can be used to plot tandem repeats across samples  
- `merge`: can be used to combine multiple VCF produced by TREAT with the same reference genome. ALT alleles are combined and genotypes renumbered accordingly. Sample names must be unique across the VCF files. Beta version.  
Typing `TREAT.py [reads/assembly/merge/analysis/plot] -h` will show the help message specific to the analysis of interest, along with all available run parameters.  

## Assembly analysis
The `assembly` analysis take advantage of all sequencing reads aligning to the target region to perform local assembly of the target regions. Local assembly is done with [**otter**](https://github.com/holstegelab/otter). The procedure goes as it follows:
1. extract the reads and relative sequences encompassing the target regions
2. perform haplotype aware local assembly of the target regions in each sample
3. performs motif finding at the individual assembly level using [pytrf](https://github.com/lmdu/pytrf)
4. performs haplotype calling

### Required parameters
Same as for the `reads` analysis.

### Optional parameters
- `-w / --window`: default is 10. Retained for compatibility; otter assembly padding and trimming are controlled by `--windowAssembly`.
- `-t / --cpu`: number of parallel threads to be used. Default value is 2.
- `-wAss / --windowAssembly`: number of bases to extend upstream and downstream for otter assembly. The same value is used to trim the assembled sequences for annotation and VCF output. Default is 20.
- `-p / --ploidy`: maximum number of alleles allowed by otter. Default is 2; use 1 explicitly for haploid targets. TREAT's VCF output does not reliably support ploidy above 2 or automatically infer sex chromosome ploidy.
- `-s / --software`: assembler, default `otter`.
- `-ons / --omitNonSpanning`: `True` or `False`, whether otter excludes nonspanning reads. Default is `False`.
- `-omc / --otterMaxCov`: skip regions with coverage above this value. Default is 200.
- `-ocf / --otterCovFrac`: otter's alternative minimum support fraction for longer sequences, as `length_threshold,fraction`. Default is `500,0.1`; shorter sequences use otter's default support fraction.
- `-oms / --otterMinSim`: minimum similarity during otter realignment. Default is 0.9.
- `-n / --sampleName`: sample name(s) to use in the VCF instead of the BAM/CRAM file name(s), comma-separated in the same order as the input files.

otter reads BAM files only. For CRAM input, TREAT first extracts the reads overlapping the target regions (extended by `--windowAssembly`, the same window otter uses) into temporary BAM files in the output directory, which are removed at the end of the run. These files contain the full reads overlapping the target regions: this takes little space for targeted catalogs, but can become large for catalogs with many thousands of regions.

`--HaploDev`, `--minimumSupport`, and `--minimumCoverage` are not accepted in assembly mode. Assembly support decisions are handled by otter. Samples and regions without an assembled sequence are retained in the VCF with sample QC `NO_ASSEMBLY` and missing allele fields. An otter command failure stops the run instead of being treated as a missing assembly.

## Reads analysis
The `reads` analysis take advantage of all sequencing reads aligning to the target regions to estimate genotypes. The procedure goes as it follows:
1. extract the reads and relative sequences encompassing the target regions
2. extract the corresponding sequence from the reference genome
3. performs motif finding at the individual read level using [tandem repeat finder](https://tandem.bu.edu/trf/trf.html)
4. performs haplotype calling

### Required parameters
- `-b / --bed`: the target regions encoded in a BED file
- `-i / --inBam`: the target genomes encoded in BAM or CRAM files (indexed). Multiple comma-separated files can be used, and BAM and CRAM can be mixed. If a folder is provided, all `.bam` and `.cram` files in the folder will be used. Sample names are the file names without `.bam`/`.cram`, unless `--sampleName` is used.
- `-o / --outDir`: directory where output files will be placed. The directory must not exist yet or be empty; its parent directory must exist. TREAT will create it.
- `-r / --ref`: the reference genome encoded in an indexed FASTA file. For CRAM input, it must be the reference used to create the CRAM files.

### Optional parameters
- `-w / --window`: the target regions defined in the BED file will be extended by this value upstream and downstream. Default value is 10. Must be an integer.
- `-t / --cpu`: number of parallel threads to be used. Default value is 2.
- `-minSup / --minimumSupport`: during haplotype calling, the minimum number of reads supporting each haplotyping. Default is 2.
- `-minCov / --minimumCoverage`: accepted and logged (default 5), but currently not used by the genotype coverage check. That check requires `2 * minimumSupport` usable spanning reads, or `minimumSupport` on chromosome Y.
- `-d / --HaploDev`: during haplotype calling, median absolute deviation to assign reads to the same allele. Default is 0.10.
- `-rawSeq / --rawSequences`: `True` or `False`, whether to also output the raw read sequences with their TRF annotation. Default is `False`.
- `-p / --phasingData` and `-m / --mappingSNP`: SNP data (PLINK2 format) and a file mapping SNP IDs to sequencing IDs, to phase reads. Beta version.
- `-n / --sampleName`: sample name(s) to use in the VCF instead of the BAM/CRAM file name(s), comma-separated in the same order as the input files.

The `reads` mode also accepts `--maxClippedFraction` (default: `0.20`, range: `0` to `1`). Genotyping is rejected when `clipping events / (spanning reads + clipping events)` reaches or exceeds this threshold. For example, `--maxClippedFraction 0.5` allows genotyping when the fraction is below 50%. This option changes the QC threshold; it does not include the flagged clipped reads in genotyping.

## TREAT analysis module
`TREAT` includes a module for downstream analysis of tandem repeats. This takes as input the `VCF` file generated by `TREAT`, and performs either a outlier analysis or a case-control analysis:
- `outlier`: can be invoked with `TREAT.py analysis -a outlier -v input_vcf -r all`. This analysis will identify individuals with extreme deviation in the size of the tandem repeats. Outlier analysis will use the shorter allele, the longer allele, and the joint allele size. Outliers are first identified using Mahalanobis distance, and then a p-value is assigned to each outlier based on the Chi-Squared distribution. The output table reports each outlier along with the corresponding p-value.  
- `case-control`: can be invoked with `TREAT.py analysis -a case-control -v input_vcf -r all -l case_control_labels.txt`. This analysis will compare the allele size of tandem repeats between 2 groups using a logistic regression framework. Both the shorter, the longer, and the joint sum of alleles is compared between cases and controls. Because `TREAT` needs to know the case-control labels of the samples included in the `VCF` file, you must attach a tab-separated file with 2 columns and no header. The first column should include the sample name as found in the `VCF` file, while the second column should contain a binary phenotype. `TREAT` will check the type of phenotype provided, and will binarize it.

### Optional parameters
- `-o`: output directory (by default, the current working directory). Give an existing directory, or a new one in an existing directory (for example `./outlier`)  
- `-n`: output name (by default, treat_analysis_output.txt)  
- `-r`: region, which can be `all` (all regions will be analysed), or a specific region (based on the `ID` column of the `VCF` file)  
- `-t`: for outlier analysis, the threshold for calling outliers based on median absolute deviation (by default, 5)  
- `-k`: for outlier analysis, a tab-separated file with known allele size boundaries (columns `CHROM`, `START`, `END`, `BOUNDARY`, with header). Alleles larger than the boundary (in bp) are reported in a separate `_boundaries` file. See `test_data/known_boundaries.txt`  
- `-cv`: for case-control analysis, a tab-separated file with no header, with sample name and covariate(s)  
- `-c`: number of cpus to use (by default, 1)  

## TREAT plot module
`TREAT` includes a module for plotting tandem repeats across samples. This module can be invoked with `TREAT.py plot -v input_vcf -r all`. The plotting module will produce 2 plots: 
- a plot showing tandem repeats allele sizes across individuals, along with hierarchical clustering to order the individuals based on their alleles, and the representative motif, for each allele of each individual  
- a plot showing tandem repeats allele size frequency, in which allele sizes are binned (bins with a size of 20bp)  

### Optional parameters
- `-o`: output directory (by default, the current working directory)  
- `-n`: output name (by default, the plots are named after the plot type)  
- `-r`: region, which can be `all` (all regions will be plotted), one region or several comma-separated regions (based on the `ID` column of the `VCF` file)  
- `-p`: plot format (`png` or `pdf`, by default `pdf`)  
- `-c`: a file with 2 columns, sample name and a grouping variable, to color samples by group  

## Additional folders in the repository

### test_data folder
The `test_data` folder contains data to check that **TREAT** works: the RFC1 tandem repeat (`RFC1_TR_example.bed`) in 10 genomes as BAM files, the same genomes as CRAM files in `test_data/cram`, and example files for the `analysis` module (`case_control_labels.txt`, `known_boundaries.txt`).

The test data are aligned to `GRCh38_full_analysis_set_plus_decoy_hla.fa`, available from [1000 Genomes](https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/technical/reference/GRCh38_reference_genome/) (with its `.fai` index). The CRAM files can only be read with this reference. As the test region is on chromosome 4, a reference with only chr4 is enough: `samtools faidx GRCh38_full_analysis_set_plus_decoy_hla.fa chr4 > GRCh38_chr4.fa && samtools faidx GRCh38_chr4.fa`.

### Example commands
From the `TREAT` folder, with `REF` set to the reference genome:
```
REF=/path/to/GRCh38_full_analysis_set_plus_decoy_hla.fa

# assembly-based genotyping of all BAM files in a folder
TREAT.py assembly -b test_data/RFC1_TR_example.bed -i test_data -r $REF -o test_assembly

# read-based genotyping of 2 BAM files
TREAT.py reads -b test_data/RFC1_TR_example.bed -i test_data/HG002.bam,test_data/HG005.bam -r $REF -o test_reads

# CRAM input, also mixed with BAM, with custom sample names
TREAT.py assembly -b test_data/RFC1_TR_example.bed -i test_data/cram/HG002.cram,test_data/HG005.bam -n sampleA,sampleB -r $REF -o test_cram

# merge VCF files
TREAT.py merge -v test_assembly/sample.vcf.gz,test_cram/sample.vcf.gz -o ./ -n merged.vcf.gz

# outlier analysis, with known allele size boundaries
TREAT.py analysis -a outlier -v test_assembly/sample.vcf.gz -r all -k test_data/known_boundaries.txt -o ./test_outlier

# case-control analysis
TREAT.py analysis -a case-control -v test_assembly/sample.vcf.gz -r all -l test_data/case_control_labels.txt -o ./test_casecontrol

# plot
TREAT.py plot -v test_assembly/sample.vcf.gz -r all -o ./test_plot
```
With Docker, mount the `test_data` folder, the reference folder and an output folder, and use the same commands without `TREAT.py`, for example:
```
mkdir -p out
docker run --rm -v $PWD/test_data:/data -v /path/to/reference_folder:/ref -v $PWD/out:/out treat \
  assembly -b /data/RFC1_TR_example.bed -i /data/cram/HG002.cram -r /ref/GRCh38_full_analysis_set_plus_decoy_hla.fa -o /out/test_cram
```

### treat_application folder
The `treat_application` folder contains several sub-folders related to the different projects from our group in which **TREAT** was used. Each sub-folder contains additional scripts and downstream analysis scripts that were used. Please look at the README in the specific sub-folders for additional information.

## License
**TREAT** is released under the [MIT license](LICENSE). Tools used by **TREAT** have their own licenses, for example [otter](https://github.com/holstegelab/otter) (MIT), [samtools](https://www.htslib.org) (MIT/BSD) and [TRF](https://github.com/Benson-Genomics-Lab/TRF) (AGPL-3.0).
