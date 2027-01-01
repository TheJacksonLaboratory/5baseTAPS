#!/usr/bin/env python3
"""
TAPS variant calling metrics — MultiQC custom_content TSV format.

Parses bcftools stats output (from PASS-filtered SNP VCF) and extracts
key variant summary statistics.

Usage:
    taps_vc_metrics.py <sample_id> <bcftools_stats.txt> [germline|somatic]

Output (mode germline, the default):
    {sample_id}_haplotypecaller_variant_calling_mqc.tsv  — HaplotypeCaller table: SNP/INDEL counts
Output (mode somatic):
    {sample_id}_mutect2_variant_calling_mqc.tsv          — Mutect2 table, own MultiQC section
"""

import sys
import csv


# Per-mode MultiQC section: the germline names are unchanged from earlier releases.
MODES = {
    "germline": {
        "id": "variant_calling", "section": "Variant Calling Summary (germline, HaplotypeCaller)",
        "caller": "GATK HaplotypeCaller germline", "file": "haplotypecaller_variant_calling",
        "multiallelic_help": "positions with >2 alleles; typically a small fraction of total variants in germline WGS data.",
    },
    "somatic": {
        "id": "variant_calling_somatic", "section": "Variant Calling Summary (somatic, Mutect2)",
        "caller": "GATK Mutect2 tumor-only somatic", "file": "mutect2_variant_calling",
        "multiallelic_help": "positions with >2 alleles (0 means Mutect2 reported no such site).",
    },
}


def parse_bcftools_stats(path):
    result = {
        "snps": 0, "mnps": 0, "indels": 0, "others": 0,
        "multiallelic": 0, "ts": 0, "tv": 0, "tstv_ratio": "",
    }
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith("SN"):
                parts = line.split("\t")
                if len(parts) < 4:
                    continue
                label = parts[2].strip().rstrip(":")
                try:
                    value = int(parts[3].strip())
                except (ValueError, IndexError):
                    continue
                if   "number of SNPs"               in label: result["snps"]         = value
                elif "number of MNPs"               in label: result["mnps"]         = value
                elif "number of indels"             in label: result["indels"]       = value
                elif "number of others"             in label: result["others"]       = value
                elif "number of multiallelic sites" in label: result["multiallelic"] = value
            elif line.startswith("TSTV"):
                parts = line.split("\t")
                if len(parts) < 6 or parts[2].strip() == "ts":
                    continue
                try:
                    result["ts"]         = int(parts[2].strip())
                    result["tv"]         = int(parts[3].strip())
                    result["tstv_ratio"] = parts[4].strip()
                except (ValueError, IndexError):
                    pass
    return result


def write_tsv(path, comment_header, column_headers, data_row):
    with open(path, "w", newline="") as fh:
        for line in comment_header:
            fh.write(f"# {line}\n")
        writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
        writer.writerow(column_headers)
        writer.writerow(data_row)


def main():
    if len(sys.argv) not in (3, 4):
        sys.exit(f"Usage: {sys.argv[0]} <sample_id> <bcftools_stats.txt> [germline|somatic]")

    sample_id = sys.argv[1]
    mode      = sys.argv[3] if len(sys.argv) == 4 else "germline"
    if mode not in MODES:
        sys.exit(f"mode must be one of {', '.join(MODES)} (got '{mode}')")
    m = MODES[mode]
    stats     = parse_bcftools_stats(sys.argv[2])

    snps         = stats["snps"]
    indels       = stats["indels"]
    multiallelic = stats["multiallelic"]
    tstv_ratio   = stats["tstv_ratio"]
    total_vars   = snps + indels

    try:
        snp_pct   = round(100.0 * snps   / total_vars, 2) if total_vars else ""
        indel_pct = round(100.0 * indels / total_vars, 2) if total_vars else ""
    except ZeroDivisionError:
        snp_pct = indel_pct = ""

    variants_header = [
        f"id: '{m['id']}'",
        f"section_name: '{m['section']}'",
        "description: >",
        f"  {m['caller']} variant call summary (PASS SNPs and INDELs).",
        "  Computed from bcftools stats on the PASS-only VCF.",
        "helptext: |",
        "  **SNPs** and **INDELs** are counted after filtering, restricting",
        "  to PASS variants. Calls are further filtered with the TAPS CpG mask to",
        "  exclude positions where TAPS 5mC→T conversion could be mistaken for a",
        "  C>T single nucleotide variant.",
        "",
        "  **Ti/Tv:** not shown here. The Ti/Tv of the sample is reported from the",
        "  rastair SNP calls (section 'Ti/Tv (rastair SNP calls)'): these GATK calls",
        "  exclude CpG sites, so their Ti/Tv is not representative.",
        "",
        "  **Total** is SNPs + INDELs. **MNPs / other** (multi-nucleotide variants and other",
        "  record types) are listed separately and are not part of Total; Total + MNPs / other",
        "  can differ from the bcftools record count in the General Statistics table when a",
        "  site carries both a SNP and an INDEL allele.",
        "",
        f"  **Multiallelic sites:** {m['multiallelic_help']}",
        "plot_type: 'table'",
        "pconfig:",
        f"  id: '{m['id']}_table'",
        f"  title: '{m['section']}'",
        "headers:",
        "  Total variants:",
        "    title: 'Total'",
        "    description: 'PASS SNPs + INDELs (MNPs and other record types are not included, see MNPs / other)'",
        "    format: '{:,d}'",
        "  SNPs:",
        "    title: 'SNPs'",
        "    description: 'PASS single nucleotide polymorphisms'",
        "    format: '{:,d}'",
        "  SNP %:",
        "    title: 'SNP %'",
        "    description: 'SNPs as % of total variants'",
        "    suffix: '%'",
        "    scale: 'Blues'",
        "  INDELs:",
        "    title: 'INDELs'",
        "    description: 'PASS insertions and deletions'",
        "    format: '{:,d}'",
        "  MNPs / other:",
        "    title: 'MNPs / other'",
        "    description: 'PASS multi-nucleotide variants and other record types (not part of Total)'",
        "    format: '{:,d}'",
        "  Multiallelic:",
        "    title: 'Multiallelic'",
        "    description: 'Sites with more than 2 alleles'",
        "    format: '{:,d}'",
    ]
    write_tsv(
        f"{sample_id}_{m['file']}_mqc.tsv",
        variants_header,
        ["Sample", "Total variants", "SNPs", "SNP %", "INDELs", "MNPs / other", "Multiallelic"],
        [sample_id, total_vars, snps, snp_pct, indels, stats["mnps"] + stats["others"], multiallelic],
    )


if __name__ == "__main__":
    main()
