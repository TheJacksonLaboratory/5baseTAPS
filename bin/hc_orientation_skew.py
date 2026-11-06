#!/usr/bin/env python3
"""
HC orientation flag, step 2 (count). For each candidate site of one chunk file, count in the consensus BAM
  n = reads carrying the ALT base, k = of those, reads in the damage orientation
(F1R2 for ref C, F2R1 for ref G; F1R2 = read 1 forward or read 2 reverse; paired reads only; no base-quality or mapping filter).
Writes chrom pos ref alt gnomad_af n_alt k_artifact. The decision (likelihood ratio, thresholds) is made in step 3 so that
a change of thresholds does not need a new BAM pass.
Python 3.6 / pysam 0.15.x.
"""
import argparse
import pysam


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--bam', required=True)
    ap.add_argument('--chunk', required=True)
    ap.add_argument('--out', required=True)
    a = ap.parse_args()
    bam = pysam.AlignmentFile(a.bam, 'rb')

    def f1r2(r):
        return (r.is_read1 and not r.is_reverse) or (r.is_read2 and r.is_reverse)

    with open(a.chunk) as fh, open(a.out, 'w') as out:
        next(fh)
        out.write('chrom\tpos\tref\talt\tgnomad_af\tn_alt\tk_artifact\n')
        for line in fh:
            chrom, pos, ref, alt, gaf = line.rstrip('\n').split('\t')
            pos = int(pos)
            want_f1r2 = ref == 'C'
            n = k = 0
            for col in bam.pileup(chrom, pos - 1, pos, truncate=True, min_base_quality=0, ignore_overlaps=False,
                                  max_depth=100000, stepper='nofilter'):
                for pr in col.pileups:
                    aln = pr.alignment
                    if pr.is_del or pr.is_refskip or pr.query_position is None or not aln.is_paired: continue
                    if aln.query_sequence[pr.query_position] == alt:
                        n += 1
                        k += f1r2(aln) == want_f1r2
            out.write('%s\t%d\t%s\t%s\t%s\t%d\t%d\n' % (chrom, pos, ref, alt, gaf, n, k))


if __name__ == '__main__':
    main()
