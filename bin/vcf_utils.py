"""Shared VCF writing helpers for TREAT (read-based and assembly-based modes).

Coordinate convention
---------------------
Internally, TREAT sequences cover exactly the BED interval (0-based start,
end exclusive). In the VCF, every record is anchored on the base preceding the
interval, as is usual for length-changing alleles:

* POS is the BED start, i.e. the 1-based position of the anchor base;
* REF/ALT are the anchor base followed by the sequence of the interval;
* INFO/END is the BED end (1-based position of the last base of the interval);
* INFO/REF_LEN and FORMAT/GT_LEN are interval lengths without the anchor base,
  so they equal BED end - BED start for an allele identical to the reference.
"""

import math
import os
import re

import pysam

from alignment_inputs import sample_name

FORMAT_KEYS = ['GT', 'QC', 'GT_LEN', 'MOTIF', 'CN', 'CN_REF', 'DP']
FORMAT_FIELD = ':'.join(FORMAT_KEYS)
# Formats written by TREAT before the VCF was made standard-conforming.
LEGACY_FORMATS = ('QC;GT;GT_LEN;MOTIF;CN;CN_REF;DP', 'QC;GT;MOTIF;CN;CN_REF;DP')
MISSING_VALUES = {'', 'NA', 'Na', 'na', 'nan', 'NaN', 'None', '.'}

QC_DESCRIPTIONS = {
    'assembly': 'Quality summary of TREAT genotyping. PASS: genotyped from the local assembly. '
                'NO_ASSEMBLY: no assembled sequence available. '
                'TOO_MANY_HAPLOTYPES: the assembly produced more than two haplotypes.',
    'reads': 'Quality summary of TREAT genotyping. PASS: genotyped from spanning reads. '
             'FAILED: haplotypes could not be called. LOW_COVERAGE: not enough spanning reads. '
             'HIGH_CLIPPING: too many reads clipped at the region (see --maxClippedFraction).',
}
GT_DESCRIPTIONS = {
    'assembly': 'Phased genotype: indices of the haplotype 1 and haplotype 2 alleles in REF/ALT',
    'reads': 'Phased genotype. Always missing in read-based mode, where alleles are not '
             'sequence-resolved: see GT_LEN for the allele lengths',
}


def is_missing(value):
    """True for None, NaN and the textual missing values used in TREAT."""
    if value is None:
        return True
    if isinstance(value, float) and math.isnan(value):
        return True
    return str(value).strip() in MISSING_VALUES


def format_value(value, kind='str'):
    """Format a single value for a VCF field: '.' when missing."""
    if is_missing(value):
        return '.'
    if kind == 'int':
        try:
            return str(int(round(float(value))))
        except (TypeError, ValueError):
            return '.'
    if kind == 'float':
        try:
            number = float(value)
        except (TypeError, ValueError):
            return '.'
        if math.isnan(number):
            return '.'
        text = '%.2f' % number
        return text.rstrip('0').rstrip('.') if '.' in text else text
    # strings: drop characters that would break the VCF structure
    return re.sub(r'[\s:;,=]', '_', str(value))


def format_pair(values, kind='str'):
    """Format per-haplotype values as 'H1,H2' (a single value is duplicated)."""
    values = list(values)
    if len(values) == 0:
        values = [None, None]
    elif len(values) == 1:
        values = values * 2
    return ','.join(format_value(v, kind) for v in values[:2])


def sample_field(gt, qc, lengths, motifs, copies, copies_ref, depths):
    """Compose a sample column following FORMAT_KEYS."""
    return ':'.join([gt, format_value(qc),
                     format_pair(lengths, 'float'),
                     format_pair(motifs, 'str'),
                     format_pair(copies, 'str'),
                     format_pair(copies_ref, 'float'),
                     format_pair(depths, 'int')])


def missing_sample_field(qc, depths=None):
    """Sample column for a sample/region without a genotype."""
    return sample_field('.|.', qc, [], [], [], [], depths or [])


def info_field(end, ref_motif, ref_copies, ref_len):
    return 'END=%s;REF_MOTIF=%s;REF_CN=%s;REF_LEN=%s' % (
        format_value(end, 'int'), format_value(ref_motif), format_value(ref_copies), format_value(ref_len, 'int'))


def anchored(anchor, sequence):
    """Prefix the anchor base (or N when unknown) to an allele sequence."""
    anchor = str(anchor).upper() if not is_missing(anchor) and len(str(anchor)) == 1 else 'N'
    return anchor + ('' if is_missing(sequence) else str(sequence).upper())


def parse_region(region):
    """chrom:start-end (BED coordinates) -> chrom, start, end."""
    chrom, interval = region.rsplit(':', 1)
    start, end = interval.split('-')
    return chrom, int(start), int(end)


def sample_name_map(inBam, sample_names):
    """Map BAM-derived sample names to user-provided names (comma-separated, BAM order)."""
    bam_names = [sample_name(b) for b in inBam]
    if is_missing(sample_names):
        return {n: n for n in bam_names}
    names = [x.strip() for x in str(sample_names).split(',')]
    if len(names) != len(bam_names):
        raise ValueError('--sampleName has %s name(s) but %s BAM file(s) were given.' % (len(names), len(bam_names)))
    if len(set(names)) != len(names):
        raise ValueError('--sampleName contains duplicated names.')
    if any(not n or re.search(r'\s', n) for n in names):
        raise ValueError('--sampleName values must be non-empty and contain no whitespace.')
    return dict(zip(bam_names, names))


def contig_lines(bam):
    lines = []
    with pysam.AlignmentFile(bam, 'rb', check_sq=False) as handle:
        for sq in handle.header.to_dict().get('SQ', []):
            lines.append('##contig=<ID=%s,length=%s>' % (sq['SN'], sq['LN']))
    return lines


def header_lines(mode, contigs):
    return [
        '##fileformat=VCFv4.2',
        '##source=TREAT (%s)' % ('assembly-based' if mode == 'assembly' else 'read-based'),
        '##TREAT_coordinates="POS is the BED start, i.e. the 1-based position of the base preceding the BED interval; '
        'REF and ALT start with this anchor base. END, REF_LEN and GT_LEN follow the BED convention '
        '(0-based start, end exclusive) and exclude the anchor base."',
        '##FILTER=<ID=PASS,Description="All filters passed">',
        '##INFO=<ID=END,Number=1,Type=Integer,Description="End position of the tandem repeat region (BED end)">',
        '##INFO=<ID=REF_MOTIF,Number=1,Type=String,Description="Consensus motif of the tandem repeat in the reference genome">',
        '##INFO=<ID=REF_CN,Number=1,Type=String,Description="Number of motif copies in the reference genome (composite motifs are joined by +)">',
        '##INFO=<ID=REF_LEN,Number=1,Type=Integer,Description="Length in bp of the region in the reference genome, without the anchor base">',
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="%s">' % GT_DESCRIPTIONS[mode],
        '##FORMAT=<ID=QC,Number=1,Type=String,Description="%s">' % QC_DESCRIPTIONS[mode],
        '##FORMAT=<ID=GT_LEN,Number=2,Type=Float,Description="Length in bp of the haplotype 1 and haplotype 2 alleles, without the anchor base">',
        '##FORMAT=<ID=MOTIF,Number=2,Type=String,Description="Consensus motif found in haplotype 1 and haplotype 2">',
        '##FORMAT=<ID=CN,Number=2,Type=String,Description="Number of copies of the consensus motif in haplotype 1 and haplotype 2 (composite motifs are joined by +)">',
        '##FORMAT=<ID=CN_REF,Number=2,Type=Float,Description="Number of copies of the reference motif in haplotype 1 and haplotype 2 (allele length / reference motif length)">',
        '##FORMAT=<ID=DP,Number=2,Type=Integer,Description="Depth supporting haplotype 1 and haplotype 2">',
    ] + contigs


def write_vcf(vcf_file, mode, records, samples, bam):
    """Write a sorted, bgzip-compressed and indexed VCF with the TREAT header of `mode` and the contigs of `bam`.

    records: list of [CHROM, POS, ID, REF, ALT, QUAL, FILTER, INFO, FORMAT, sample1, ...]
    vcf_file: path of the uncompressed VCF; the output is vcf_file + '.gz'.
    """
    return write_with_header(vcf_file, header_lines(mode, contig_lines(bam)), records, samples)


def write_with_header(vcf_file, header, records, samples):
    """Write header lines and records (sorted by contig order in the header, then POS) to vcf_file + '.gz' (bgzip)."""
    contigs = [re.match(r'##contig=<ID=([^,>]+)', h) for h in header]
    order = {m.group(1): i for i, m in enumerate(x for x in contigs if x)}
    records = sorted(records, key=lambda x: (order.get(str(x[0]), len(order)), str(x[0]), int(x[1]), str(x[2])))
    with open(vcf_file, 'w') as out:
        out.write('\n'.join(header) + '\n')
        out.write('\t'.join(['#CHROM', 'POS', 'ID', 'REF', 'ALT', 'QUAL', 'FILTER', 'INFO', 'FORMAT'] + list(samples)) + '\n')
        for record in records:
            out.write('\t'.join(str(x) for x in record) + '\n')
    pysam.tabix_compress(vcf_file, vcf_file + '.gz', force=True)
    os.remove(vcf_file)
    # index (.tbi) for region queries with bcftools/tabix
    pysam.tabix_index(vcf_file + '.gz', preset='vcf', force=True)
    return vcf_file + '.gz'
