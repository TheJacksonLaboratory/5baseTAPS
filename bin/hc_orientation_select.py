#!/usr/bin/env python3
"""
HC orientation flag, step 1 (select + split).
Reads the merged HaplotypeCaller VCF after DRAGEN hard filtering and writes the candidate sites for the read-orientation check,
split into chunks of --chunk-size sites (chunk files are tab-separated: chrom pos ref alt gnomad_af).

Candidate = FILTER exactly PASS, single ALT, SNP C>T or G>A (ref C alt T / ref G alt A), and the gnomAD AF of that exact allele
absent or below --gnomad-af-max (and, optionally, VAF from FORMAT/AD below --vaf-max).
At least one chunk file is always written (header only when there are no candidates).
Runs on Python 3.6 with pysam 0.15.x (quay.io/biocontainers/pysam:0.15.2--py36h02877da_7).
"""
import argparse
import re
import sys
import pysam

CT = {('C', 'T'), ('G', 'A')}
AF_RE = re.compile(r'(?:^|;)AF=([^;]+)')


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--vcf', required=True)
    ap.add_argument('--gnomad', required=True, help='bgzipped, tabix-indexed gnomAD AF-only VCF')
    ap.add_argument('--prefix', required=True)
    ap.add_argument('--chunk-size', type=int, default=100000)
    ap.add_argument('--gnomad-af-max', type=float, default=1e-2)
    ap.add_argument('--vaf-max', type=float, default=None)
    a = ap.parse_args()

    vf = pysam.VariantFile(a.vcf)
    gn = pysam.TabixFile(a.gnomad)
    gn_contigs = set(gn.contigs)
    n_total = n_pass_ct = n_common = n_vaf = n_cand = 0
    chunk_i, in_chunk, out = 0, 0, None

    def open_chunk():
        nonlocal chunk_i, out, in_chunk
        if out: out.close()
        chunk_i += 1
        out = open('%s.chunk_%04d.tsv' % (a.prefix, chunk_i), 'w')
        out.write('chrom\tpos\tref\talt\tgnomad_af\n')
        in_chunk = 0

    open_chunk()
    for rec in vf:
        n_total += 1
        if rec.alts is None or len(rec.alts) != 1 or len(rec.ref) != 1: continue
        alt = rec.alts[0]
        if (rec.ref, alt) not in CT: continue
        if list(rec.filter.keys()) != ['PASS']: continue
        n_pass_ct += 1
        if a.vaf_max is not None:
            ad = rec.samples[0].get('AD')
            if ad is None or len(ad) != 2 or sum(ad) == 0 or ad[1] / float(sum(ad)) >= a.vaf_max:
                n_vaf += 1
                continue
        gaf = None
        if rec.chrom in gn_contigs:
            for line in gn.fetch(rec.chrom, rec.pos - 1, rec.pos):
                f = line.split('\t')
                if int(f[1]) != rec.pos or f[3] != rec.ref: continue
                alts = f[4].split(',')
                if alt not in alts: continue
                m = AF_RE.search(f[7])
                if m:
                    afs = m.group(1).split(',')
                    try:
                        gaf = float(afs[alts.index(alt)])
                    except ValueError:
                        gaf = 0.0
                else:
                    gaf = 0.0
                break
        if gaf is not None and gaf >= a.gnomad_af_max:
            n_common += 1
            continue
        if in_chunk >= a.chunk_size: open_chunk()
        out.write('%s\t%d\t%s\t%s\t%s\n' % (rec.chrom, rec.pos, rec.ref, alt, 'NA' if gaf is None else repr(gaf)))
        in_chunk += 1
        n_cand += 1
    out.close()
    sys.stderr.write('records %d | PASS single-ALT C>T/G>A %d | skipped by VAF %d | common in gnomAD (AF>=%g) %d | candidates %d in %d chunk(s)\n'
                     % (n_total, n_pass_ct, n_vaf, a.gnomad_af_max, n_common, n_cand, chunk_i))


if __name__ == '__main__':
    main()
