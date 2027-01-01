#!/usr/bin/env python3
"""
HC orientation flag, step 2 (count). For each candidate site of one chunk file, count in the consensus BAM
  n = reads carrying the ALT base, k = of those, reads in the damage orientation
(F1R2 for ref C, F2R1 for ref G; F1R2 = read 1 forward or read 2 reverse; paired reads only; no base-quality or mapping filter).
A read carries the base if the site is an aligned base of the read or lies in its soft-clipped end (HaplotypeCaller uses soft-clipped
bases, so the alt support it reports can sit there); n_alt_clip = how many of n are soft-clipped bases.
Writes chrom pos ref alt gnomad_af n_alt k_artifact n_alt_clip. The decision (likelihood ratio, thresholds) is made in step 3 so that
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
    ap.add_argument('--clip-window', type=int, default=400, help='reads within this distance of the site are checked for a soft clip covering it (>= longest soft clip)')
    a = ap.parse_args()
    bam = pysam.AlignmentFile(a.bam, 'rb')

    def f1r2(r):
        return (r.is_read1 and not r.is_reverse) or (r.is_read2 and r.is_reverse)

    with open(a.chunk) as fh, open(a.out, 'w') as out:
        next(fh)
        out.write('chrom\tpos\tref\talt\tgnomad_af\tn_alt\tk_artifact\tn_alt_clip\n')
        for line in fh:
            chrom, pos, ref, alt, gaf = line.rstrip('\n').split('\t')
            pos = int(pos)
            want_f1r2 = ref == 'C'
            n = k = nc = 0
            for col in bam.pileup(chrom, pos - 1, pos, truncate=True, min_base_quality=0, ignore_overlaps=False,
                                  max_depth=100000, stepper='nofilter'):
                for pr in col.pileups:
                    aln = pr.alignment
                    if pr.is_del or pr.is_refskip or pr.query_position is None or not aln.is_paired: continue
                    if aln.query_sequence[pr.query_position] == alt:
                        n += 1
                        k += f1r2(aln) == want_f1r2
            p0 = pos - 1
            for aln in bam.fetch(chrom, max(0, p0 - a.clip_window), p0 + a.clip_window):
                if aln.is_unmapped or not aln.is_paired or aln.query_sequence is None: continue
                cig = aln.cigartuples
                if not cig: continue
                q = aln.query_sequence
                base = None
                if cig[-1][0] == 4 and aln.reference_end <= p0 < aln.reference_end + cig[-1][1]:
                    base = q[len(q) - cig[-1][1] + (p0 - aln.reference_end)]
                elif cig[0][0] == 4 and aln.reference_start - cig[0][1] <= p0 < aln.reference_start:
                    base = q[cig[0][1] - (aln.reference_start - p0)]
                if base == alt:
                    n += 1
                    nc += 1
                    k += f1r2(aln) == want_f1r2
            out.write('%s\t%d\t%s\t%s\t%s\t%d\t%d\t%d\n' % (chrom, pos, ref, alt, gaf, n, k, nc))


if __name__ == '__main__':
    main()
