#!/usr/bin/env python3
"""
Ti/Tv of the rastair SNP calls — MultiQC custom_content TSV format.

The transition/transversion ratio (Ti/Tv) of a sample is reported from the rastair SNP calls: rastair is
methylation-aware (TAPS / 5-base conversion turns methylated cytosines into T) and keeps CpG sites.
About 2.0-2.1 is expected for whole-genome germline SNPs. The ratio is also given outside CpG sites and by
the reference context of the cytosine (CpG / CHG / CHH / A-T).

Usage:
    rastair_titv.py <sample_id> <rastair_vcf.gz> <genome.fa> <genome.fa.fai>

Output:
    {sample_id}_rastair_titv_mqc.tsv     table (all SNPs, non-CpG, by context)
    {sample_id}_rastair_titv_gs_mqc.tsv  Ti/Tv column of the General Statistics table

Only the Python standard library is used. ALT='.' rows (CpG methylation rows without a variant) are skipped.
"""

import gzip
import sys

BASES = {"A", "C", "G", "T"}
TRANSITIONS = {("A", "G"), ("G", "A"), ("C", "T"), ("T", "C")}
CONTEXTS = ("CpG", "CHG", "CHH", "A/T")


def open_text(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


class Reference:
    """Reads one chromosome at a time from an indexed FASTA (.fai)."""

    def __init__(self, fasta, fai):
        self.fasta = fasta
        self.index = {}
        with open(fai) as fh:
            for line in fh:
                name, length, offset, linebases, linewidth = line.split()[:5]
                self.index[name] = (int(length), int(offset), int(linebases), int(linewidth))
        self.name = None
        self.seq = ""

    def load(self, name):
        if name == self.name:
            return
        self.name, self.seq = name, ""
        length, offset, linebases, linewidth = self.index[name]
        nbytes = length + (length // linebases) * (linewidth - linebases) + linewidth
        with open(self.fasta, "rb") as fh:
            fh.seek(offset)
            raw = fh.read(nbytes)
        self.seq = raw.replace(b"\n", b"").replace(b"\r", b"")[:length].decode("ascii").upper()

    def context(self, chrom, pos, ref):
        """CpG / CHG / CHH for a C (next bases downstream) or G (previous bases upstream); 'A/T' otherwise."""
        self.load(chrom)
        s = self.seq
        i = pos - 1
        if ref == "C":
            n1, n2 = s[i + 1:i + 2], s[i + 2:i + 3]
            return "CpG" if n1 == "G" else ("CHG" if n2 == "G" else "CHH")
        if ref == "G":
            p1 = s[i - 1:i] if i >= 1 else ""
            p2 = s[i - 2:i - 1] if i >= 2 else ""
            return "CpG" if p1 == "C" else ("CHG" if p2 == "C" else "CHH")
        return "A/T"


def ratio(ts, tv):
    return round(ts / tv, 2) if tv else ""


def main():
    if len(sys.argv) != 5:
        sys.exit(f"Usage: {sys.argv[0]} <sample_id> <rastair_vcf.gz> <genome.fa> <genome.fa.fai>")
    sample, vcf, fasta, fai = sys.argv[1:]
    ref_seq = Reference(fasta, fai)

    n_snps = 0
    all_ts = all_tv = 0                               # every rastair SNP (CpG sites included)
    ctx = {c: [0, 0] for c in CONTEXTS}               # context -> [transitions, transversions]; contigs of the reference only

    with open_text(vcf) as fh:
        for line in fh:
            if line[0] == "#":
                continue
            f = line.split("\t", 6)
            ref, alt = f[3].upper(), f[4].upper()
            if alt == "." or len(ref) != 1 or len(alt) != 1 or ref not in BASES or alt not in BASES:
                continue
            is_ts = (ref, alt) in TRANSITIONS
            n_snps += 1
            if is_ts:
                all_ts += 1
            else:
                all_tv += 1
            if f[0] in ref_seq.index:
                ctx[ref_seq.context(f[0], int(f[1]), ref)][0 if is_ts else 1] += 1

    non_ts = sum(ctx[c][0] for c in ("CHG", "CHH", "A/T"))
    non_tv = sum(ctx[c][1] for c in ("CHG", "CHH", "A/T"))

    header = [
        "id: 'rastair_titv'",
        "section_name: 'Ti/Tv (rastair SNP calls)'",
        "description: >",
        "  Transition/transversion ratio (Ti/Tv) of the SNPs called by rastair, which is methylation-aware and",
        "  keeps CpG sites. This is the Ti/Tv reported for the sample.",
        "help_text: >",
        "  About 2.0-2.1 is expected for whole-genome germline SNPs in a typical human sample (CpG sites",
        "  included). Values far from that can point to false-positive calls or to a limited sample.",
        "",
        "  **Ti/Tv non-CpG** leaves out SNPs at CpG sites (mostly transitions). The values by reference context",
        "  use the context of the reference C (next bases downstream) or G (previous bases upstream): **CpG**,",
        "  **CHG** and **CHH** (H = A, C or T) and **A/T** (reference A or T). These ratios differ by context,",
        "  so compare samples with each other and use the all-SNP value for the 2.0-2.1 expectation.",
        "plot_type: 'table'",
        "pconfig:",
        "  id: 'rastair_titv_table'",
        "  title: 'Ti/Tv (rastair SNP calls)'",
        "col_config:",
        "  Rastair SNPs:",
        "    format: '{:,d}'",
        "  Ti/Tv:",
        "    min: 1.8",
        "    max: 2.4",
        "    scale: 'RdYlGn'",
        "    format: '{:.2f}'",
        "  Ti/Tv non-CpG:",
        "    format: '{:.2f}'",
        "  Ti/Tv CpG:",
        "    format: '{:.2f}'",
        "  Ti/Tv CHG:",
        "    format: '{:.2f}'",
        "  Ti/Tv CHH:",
        "    format: '{:.2f}'",
        "  Ti/Tv A/T:",
        "    format: '{:.2f}'",
    ]
    columns = ["Sample", "Rastair SNPs", "Ti/Tv", "Ti/Tv non-CpG", "Ti/Tv CpG", "Ti/Tv CHG", "Ti/Tv CHH", "Ti/Tv A/T"]
    row = [sample, n_snps, ratio(all_ts, all_tv), ratio(non_ts, non_tv),
           ratio(*ctx["CpG"]), ratio(*ctx["CHG"]), ratio(*ctx["CHH"]), ratio(*ctx["A/T"])]
    with open(f"{sample}_rastair_titv_mqc.tsv", "w") as out:
        for line in header:
            out.write(f"# {line}\n")
        out.write("\t".join(columns) + "\n")
        out.write("\t".join(str(v) for v in row) + "\n")

    # The same Ti/Tv as a column of the General Statistics table at the top of the report
    gs_header = [
        "id: 'rastair_titv_gs'",
        "plot_type: 'generalstats'",
        "pconfig:",
        "  - Ti/Tv:",
        "      title: 'Ti/Tv (rastair)'",
        "      description: 'Transition/transversion ratio of the rastair SNP calls, CpG sites included (about 2.0-2.1 expected)'",
        "      min: 1.8",
        "      max: 2.4",
        "      scale: 'RdYlGn'",
        "      format: '{:.2f}'",
    ]
    with open(f"{sample}_rastair_titv_gs_mqc.tsv", "w") as out:
        for line in gs_header:
            out.write(f"# {line}\n")
        out.write("Sample\tTi/Tv\n")
        out.write(f"{sample}\t{ratio(all_ts, all_tv)}\n")


if __name__ == "__main__":
    main()
