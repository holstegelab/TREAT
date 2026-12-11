# This script allows to merge VCF files of different individual samples together

# Libraries
print('* Loading libraries')
import gzip
import os
import sys
import time

from vcf_utils import FORMAT_FIELD, LEGACY_FORMATS, missing_sample_field, write_with_header

# Functions
### Functions to check input arguments
# Check directory
def checkOutDir(outDir):
    if outDir == './':
        return("** Output directory valid. Will output files in the current directory")
    else:
        # see whether directory exists
        if os.path.isdir(outDir) == True:
            return("** Output directory valid. Will output files %s" %(outDir))
        else:
            # create directory and put files there
            os.makedirs(outDir)
            return("** Output directory doesn't exist. Will create and will output files %s" %(outDir))

# Open a VCF, compressed or not
def openVCF(f):
    return gzip.open(f, 'rt') if f.endswith('.gz') else open(f)

# Check if VCF files exist and were produced by TREAT
def checkVCF(vcf):
    non_valid_files = []
    for f in vcf:
        valid = False
        if os.path.exists(f):
            with openVCF(f) as handle:
                for line in handle:
                    if not line.startswith('##'):
                        break
                    if line.startswith('##source=TREAT') or 'TREAT' in line:
                        valid = True
        if not valid:
            non_valid_files.append(f)
    if len(non_valid_files) == 0:
        return('** %s valid VCF provided.' %(len(vcf)))
    print('** %s non valid VCF provided: %s.\nExecution halted.' %(len(non_valid_files), ' '.join(non_valid_files)))
    sys.exit(1)

# Read a TREAT VCF: header lines, sample names, records by ID (in file order)
def readVCF(f):
    header, samples, records = [], [], {}
    with openVCF(f) as handle:
        for line in handle:
            line = line.rstrip('\n')
            if line.startswith('##'):
                header.append(line)
            elif line.startswith('#CHROM'):
                samples = line.split('\t')[9:]
            elif line:
                fields = line.split('\t')
                if fields[8] in LEGACY_FORMATS:
                    print('!!! %s was produced by an older version of TREAT (FORMAT %s). Please re-run TREAT to produce a standard VCF before merging.\nExecution halted.' %(f, fields[8]))
                    sys.exit(1)
                if fields[8] != FORMAT_FIELD:
                    print('!!! Unexpected FORMAT in %s: %s.\nExecution halted.' %(f, fields[8]))
                    sys.exit(1)
                records[fields[2]] = fields
    return header, samples, records

# Remap the allele indices of a GT given a mapping of old to new indices
def remapGT(sample, mapping):
    fields = sample.split(':')
    alleles = fields[0].replace('/', '|').split('|')
    sep = '/' if '/' in fields[0] else '|'
    fields[0] = sep.join(a if a == '.' else str(mapping[int(a)]) for a in alleles)
    return ':'.join(fields)

# Combine the records of several VCF files
def combineVCF(all_vcf):
    all_samples = []
    for _, samples, _ in all_vcf:
        all_samples.extend(samples)
    duplicated = sorted(set(s for s in all_samples if all_samples.count(s) > 1))
    if duplicated:
        print('!!! The same sample name is found in multiple VCF files: %s. Use --sampleName when running TREAT to give unique names.\nExecution halted.' %(', '.join(duplicated)))
        sys.exit(1)
    merged = {}
    offset = 0
    for header, samples, records in all_vcf:
        for region_id, fields in records.items():
            if region_id not in merged:
                merged[region_id] = {'fields': fields[:9], 'alt': [], 'samples': [missing_sample_field('.') for _ in all_samples]}
            entry = merged[region_id]
            if entry['fields'][3] != fields[3] or entry['fields'][1] != fields[1]:
                print('!!! Region %s has a different POS/REF across VCF files: were they made with the same reference genome?\nExecution halted.' %(region_id))
                sys.exit(1)
            # map this file's ALT alleles onto the merged ALT alleles
            mapping = {0: 0}
            alts = [] if fields[4] == '.' else fields[4].split(',')
            for i, allele in enumerate(alts):
                if allele not in entry['alt']:
                    entry['alt'].append(allele)
                mapping[i + 1] = entry['alt'].index(allele) + 1
            for j, sample in enumerate(fields[9:]):
                entry['samples'][offset + j] = remapGT(sample, mapping)
        offset += len(samples)
    combined = []
    for entry in merged.values():
        fields = list(entry['fields'])
        fields[4] = ','.join(entry['alt']) if entry['alt'] else '.'
        combined.append(fields + entry['samples'])
    return combined, all_samples

# Main
# Read arguments
vcf, outDir, outName = sys.argv[1::]
vcf = vcf.split(',')

# 1. Check arguments: VCFs and output directory
print('* Analysis started')
ts_total = time.time()
# 1.1 Check output directory
print(checkOutDir(outDir))
# 1.2 Check VCF files
print(checkVCF(vcf))

# 2. Read the VCF files
all_vcf = []
for i, f in enumerate(vcf):
    print('** reading VCF %s/%s' %(i + 1, len(vcf)))
    all_vcf.append(readVCF(f))
sources = set(h for header, _, _ in all_vcf for h in header if h.startswith('##source='))
if len(sources) > 1:
    print('** Warning: merging VCF files from different TREAT modes (%s)' %(', '.join(sorted(sources))))
combined, all_samples = combineVCF(all_vcf)

# 3. write output file: header of the first VCF, without lines added by other tools
header = [h for h in all_vcf[0][0] if not h.startswith('##bcftools')]
output_fname = '%s/%s' %(outDir, outName)
output_fname = output_fname.replace('.gz', '')
if '.vcf' not in output_fname:
    output_fname = output_fname + '.vcf'
print('** Output produced --> %s' %(write_with_header(output_fname, header, combined, all_samples)))

te_total = time.time()
time_total = te_total - ts_total
print('\n* VCF combined in %s seconds. Ciao!\t\t\t\t\t\t\t\t' %(round(time_total, 0)))
