#!/usr/bin/env python3
"""
HC orientation flag, step 3 (apply). Reads the VCF and the per-chunk count tables (hc_orientation_skew.py), and writes the VCF with
  - FILTER 'orientation' on a PASS record when alt reads n >= --min-alt-reads and the likelihood ratio LR >= --lr-min
    PASS is replaced, no record is removed;
  - FILTER 'low_alt_support' on a record that is still PASS after that check when fewer than --low-alt-support-min reads carry the alt base
    (orientation takes priority; 0 disables); PASS is replaced, no record is removed;
  - INFO/ORI_N, ORI_K, ORI_LR, ORI_NCLIP, ORI_GNAF on every evaluated record.
Reads carrying the alt base are counted at aligned bases and at soft-clipped bases (hc_orientation_skew.py).
LR = BetaBinomial(k | n; 100, 1) / BetaBinomial(k | n; 10, 10): artifact vs non-artifact fraction of alt reads in the damage orientation
(the shapes of GATK LearnReadOrientationModelEngine / ReadOrientationFilter: artifact F1R2 fraction Beta(100,1), non-artifact Beta(10,10)).
Without --counts (check skipped) the records are passed through and no FILTER/INFO definitions are added.
Python 3.6 / pysam 0.15.x (no math.comb).
"""
import argparse
import sys
from math import exp, lgamma
import pysam


def lbeta(a, b):
    return lgamma(a) + lgamma(b) - lgamma(a + b)


def bb(k, n, a, b):
    return exp(lgamma(n + 1) - lgamma(k + 1) - lgamma(n - k + 1) + lbeta(k + a, n - k + b) - lbeta(a, b))


def lr(n, k):
    return bb(k, n, 100.0, 1.0) / bb(k, n, 10.0, 10.0)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--vcf', required=True)
    ap.add_argument('--counts', nargs='*', default=[])
    ap.add_argument('--out', required=True, help='output .vcf.gz')
    ap.add_argument('--filter-id', default='orientation')
    ap.add_argument('--lr-min', type=float, default=3.0)
    ap.add_argument('--min-alt-reads', type=int, default=2)
    ap.add_argument('--low-alt-support-min', type=int, default=2, help='flag low_alt_support when fewer reads carry the alt base; 0 disables')
    ap.add_argument('--low-alt-support-id', default='low_alt_support')
    ap.add_argument('--gnomad-af-max', type=float, default=1e-2, help='only used in the filter description')
    a = ap.parse_args()

    res = {}
    for f in a.counts:
        with open(f) as fh:
            next(fh)
            for line in fh:
                c, pos, ref, alt, gaf, n, k, nc = line.rstrip('\n').split('\t')
                res[(c, int(pos), ref, alt)] = (gaf, int(n), int(k), int(nc))

    vf = pysam.VariantFile(a.vcf)
    # the FILTER and INFO definitions are added only when the check ran (count tables given); otherwise the header stays as it was
    if a.counts:
        desc = ('Read-orientation artifact: alt reads (aligned or soft-clipped bases) of a C>T/G>A call are concentrated in one read-pair orientation '
                '(F1R2 for ref C, F2R1 for ref G), as expected for conversion or damage on one original strand. '
                'Set when alt reads >= %d and the likelihood ratio of artifact (Beta(100,1)) versus balanced (Beta(10,10)) orientation '
                'of the alt reads is >= %g; evaluated only for PASS single-ALT SNPs with gnomAD AF absent or < %g'
                % (a.min_alt_reads, a.lr_min, a.gnomad_af_max))
        vf.header.filters.add(a.filter_id, None, None, desc)
        desc2 = ('Low alt support: a C>T/G>A call that is PASS after the orientation check, with fewer than %d consensus reads carrying the alt base '
                 '(aligned bases and soft-clipped bases counted); evaluated only for PASS single-ALT SNPs with gnomAD AF absent or < %g'
                 % (a.low_alt_support_min, a.gnomad_af_max))
        vf.header.filters.add(a.low_alt_support_id, None, None, desc2)
        vf.header.info.add('ORI_N', 1, 'Integer', 'Alt reads counted in the consensus BAM for the read-orientation check')
        vf.header.info.add('ORI_K', 1, 'Integer', 'Of ORI_N, alt reads in the damage orientation (F1R2 for ref C, F2R1 for ref G)')
        vf.header.info.add('ORI_LR', 1, 'Float', 'Likelihood ratio artifact (Beta(100,1)) versus balanced (Beta(10,10)) orientation of the alt reads')
        vf.header.info.add('ORI_NCLIP', 1, 'Integer', 'Of ORI_N, alt reads whose alt base is in a soft-clipped end (not an aligned base)')
        vf.header.info.add('ORI_GNAF', 1, 'Float', 'gnomAD AF of the allele (absent: not set)')
    out = pysam.VariantFile(a.out, 'wz', header=vf.header)
    n_eval = n_flag = n_low = n_rec = 0
    for rec in vf:
        n_rec += 1
        if rec.alts is not None and len(rec.alts) == 1:
            r = res.get((rec.chrom, rec.pos, rec.ref, rec.alts[0]))
            if r is not None:
                gaf, n, k, nc = r
                n_eval += 1
                lrv = lr(n, k) if n > 0 else 0.0
                rec.info['ORI_N'] = n
                rec.info['ORI_K'] = k
                rec.info['ORI_LR'] = float(lrv)
                rec.info['ORI_NCLIP'] = nc
                if gaf != 'NA': rec.info['ORI_GNAF'] = float(gaf)
                if list(rec.filter.keys()) == ['PASS'] and n >= a.min_alt_reads and lrv >= a.lr_min:
                    rec.filter.clear()
                    rec.filter.add(a.filter_id)
                    n_flag += 1
                if list(rec.filter.keys()) == ['PASS'] and n < a.low_alt_support_min:
                    rec.filter.clear()
                    rec.filter.add(a.low_alt_support_id)
                    n_low += 1
        out.write(rec)
    out.close()
    pysam.tabix_index(a.out, preset='vcf', force=True)
    sys.stderr.write('records %d | evaluated %d | flagged %s %d | flagged %s %d\n' % (n_rec, n_eval, a.filter_id, n_flag, a.low_alt_support_id, n_low))


if __name__ == '__main__':
    main()
