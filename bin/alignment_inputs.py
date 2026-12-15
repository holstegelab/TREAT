"""Input alignment files (BAM or CRAM) for TREAT.

CRAM files are decoded with the reference genome given with --ref. Records are
never read from a CRAM without it: TREAT extracts the reads overlapping the
target regions with `samtools view -T ref` into temporary BAM files, and the
rest of the pipeline works on these.
"""

import glob
import os
import subprocess

ALIGNMENT_EXTENSIONS = ('.bam', '.cram')


def is_cram(path):
    return path.lower().endswith('.cram')


def sample_name(path):
    """Sample name of an alignment file: its file name without .bam/.cram."""
    name = os.path.basename(path)
    for ext in ALIGNMENT_EXTENSIONS:
        if name.lower().endswith(ext):
            return name[:-len(ext)]
    return name


def index_files(path):
    """Index files that samtools/htslib would use for an alignment file."""
    stem = path[:path.rfind('.')]
    if is_cram(path):
        return [path + '.crai', stem + '.crai']
    return [path + '.bai', path + '.csi', stem + '.bai']


def find_alignments(inBam):
    """Alignment files from a file, a comma-separated list, or a directory (all .bam and .cram files in it)."""
    inBam = inBam.rstrip('/')
    if os.path.isdir(inBam):
        files = sorted(f for ext in ALIGNMENT_EXTENSIONS for f in glob.glob(os.path.join(inBam, '*' + ext)))
        if not files:
            raise ValueError('No .bam or .cram file found in directory %s.' % inBam)
        return files
    files = [x.strip() for x in inBam.split(',') if x.strip()]
    if not files:
        raise ValueError('No input BAM/CRAM file given.')
    return files


def check_alignments(files):
    """Check existence, extension, index and unique sample names. Returns the list of errors."""
    errors = []
    for f in files:
        if not os.path.isfile(f):
            errors.append('%s does not exist.' % f)
        elif not f.lower().endswith(ALIGNMENT_EXTENSIONS):
            errors.append('%s is not a .bam or .cram file.' % f)
        elif not any(os.path.isfile(i) for i in index_files(f)):
            errors.append('%s has no index (%s). Please index it with samtools index.' % (f, ' or '.join(os.path.basename(i) for i in index_files(f)[:2])))
    names = [sample_name(f) for f in files]
    duplicated = sorted(set(n for n in names if names.count(n) > 1))
    if duplicated:
        errors.append('Several input files give the same sample name: %s. Rename the files or use them in separate runs.' % ', '.join(duplicated))
    return errors


def describe(files):
    n_cram = sum(1 for f in files if is_cram(f))
    return '** Alignment file(s): found %s BAM and %s CRAM file(s)' % (len(files) - n_cram, n_cram)


def run(cmd):
    result = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True)
    if result.returncode != 0:
        raise RuntimeError('Command failed (exit code %s): %s\n%s' % (result.returncode, ' '.join(cmd), result.stderr.strip()))
    return result


def padded_bed(bed_file, out_file, left, right=None):
    """Write a copy of a BED file with intervals extended by left bases before the start and right bases after the end.

    right defaults to left.
    """
    right = left if right is None else right
    with open(bed_file) as inp, open(out_file, 'w') as out:
        for line in inp:
            fields = line.rstrip('\n').split('\t')
            if len(fields) < 3 or line.startswith('#'):
                continue
            out.write('%s\t%s\t%s\n' % (fields[0], max(0, int(fields[1]) - left), int(fields[2]) + right))
    return out_file


def extract_targets(path, bed_file, out_dir, ref, threads=1):
    """Extract the reads of an alignment file (BAM or CRAM) overlapping bed_file into an indexed temporary BAM.

    The temporary BAM is out_dir/<sample>.bam, so that downstream file and sample names do not change.
    The file is read from start to end: with -M (the multi-region iterator), samtools 1.22.1 dropped reads
    from a CRAM file (GitHub issue #8).
    """
    os.makedirs(out_dir, exist_ok=True)
    out_bam = os.path.join(out_dir, sample_name(path) + '.bam')
    run(['samtools', 'view', '-b', '-L', bed_file, '-T', ref, '-@', str(threads), '-o', out_bam, path])
    run(['samtools', 'index', out_bam])
    return out_bam
