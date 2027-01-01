#!/usr/bin/env python3
"""
Mutect2 filtering and contamination metrics — MultiQC custom_content TSV format.

Parses the FilterMutectCalls statistics file (<sample>.mutect2.vcf.gz.filteringStats.tsv, '#<METADATA>'
lines plus one row per filter) and, if given, the CalculateContamination table (<sample>.contamination.table).

Usage:
    mutect2_metrics.py <sample_id> <filteringStats.tsv> [--contamination <contamination.table>]

Output:
    {sample_id}_mutect2_filtering_mqc.tsv      — threshold, estimated FDR / sensitivity, FP and FN per filter
    {sample_id}_mutect2_contamination_mqc.tsv  — contamination estimate and its error (only with --contamination)
"""

import argparse
import csv
import sys


def parse_filtering_stats(path):
    meta, rows = {}, []
    header = None
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if not line:
                continue
            if line.startswith("#<METADATA>"):
                key, _, val = line[len("#<METADATA>"):].partition("=")
                if key in ("threshold", "fdr", "sensitivity"):
                    meta[key] = val.strip()
                continue
            parts = line.split("\t")
            if header is None:
                header = parts
                continue
            rows.append(dict(zip(header, parts)))
    return meta, rows


def parse_contamination(path):
    with open(path) as fh:
        lines = [l.rstrip("\n").split("\t") for l in fh if l.strip() and not l.startswith("#")]
    if len(lines) < 2:
        return None
    rec = dict(zip(lines[0], lines[1]))
    return float(rec["contamination"]), float(rec["error"])


def write_tsv(path, comment_header, column_headers, data_row):
    with open(path, "w", newline="") as fh:
        for line in comment_header:
            fh.write(f"# {line}\n")
        writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
        writer.writerow(column_headers)
        writer.writerow(data_row)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("sample_id")
    ap.add_argument("filtering_stats")
    ap.add_argument("--contamination")
    a = ap.parse_args()

    meta, rows = parse_filtering_stats(a.filtering_stats)
    cols, vals = ["Sample"], [a.sample_id]
    for key, name in (("threshold", "Threshold"), ("fdr", "Est. FDR %"), ("sensitivity", "Est. sensitivity %")):
        if key in meta:
            cols.append(name)
            vals.append(round(float(meta[key]) * 100, 1) if key != "threshold" else float(meta[key]))
    col_cfg = []
    for r in rows:
        f = r.get("filter", "")
        for key in ("FP", "FN"):
            if key in r and r[key] != "":
                cols.append(f"{f} {key}")
                vals.append(float(r[key]))
                col_cfg += [
                    f"  {f} {key}:",
                    f"    title: '{f} {key}'",
                    f"    description: 'Expected number of {'false positives' if key == 'FP' else 'false negatives'} attributed to the {f} filter, as reported by FilterMutectCalls'",
                    "    format: '{:,.1f}'",
                ] + (["    hidden: True"] if key == "FN" else [])

    header = [
        "id: 'somatic_filtering'",
        "section_name: 'Mutect2 Filtering'",
        "description: >",
        "  FilterMutectCalls statistics (GATK Mutect2, tumor-only). Every call is kept in the VCF with its FILTER set;",
        "  this table reports what FilterMutectCalls estimated for the whole call set.",
        "helptext: |",
        "  **Threshold:** Mutect2 gives every candidate call a probability that it is a real somatic variant.",
        "  FilterMutectCalls picks one cutoff per sample on that probability. Calls whose error probability is above the",
        "  cutoff get a FILTER label (weak_evidence, germline, strand_bias, ...); the others are PASS. The pipeline uses",
        "  the GATK default, which chooses the cutoff that maximises the F-score (the balance of sensitivity and",
        "  precision). A higher threshold means stricter filtering, so fewer calls pass.",
        "",
        "  **Est. FDR %, Est. sensitivity %:** the false discovery rate and sensitivity FilterMutectCalls estimates",
        "  for the calls that pass at that threshold. They are model estimates from all candidate calls, not counts from",
        "  the PASS VCF, and they are unreliable at low depth. All three values come from the #METADATA lines of the",
        "  filteringStats.tsv file.",
        "",
        "  **[filter] FP / [filter] FN:** the false-positive and false-negative counts FilterMutectCalls reports",
        "  for each filter (weak_evidence, germline, orientation, ...). FN columns are hidden by default;",
        "  use 'Configure Columns' to show them.",
        "plot_type: 'table'",
        "pconfig:",
        "  id: 'somatic_filtering_table'",
        "  title: 'Mutect2 Filtering'",
        "headers:",
        "  Threshold:",
        "    title: 'Threshold'",
        "    description: 'Probability cutoff chosen by FilterMutectCalls for this sample; higher means stricter filtering'",
        "    format: '{:.3f}'",
        "  Est. FDR %:",
        "    title: 'Est. FDR'",
        "    description: 'FilterMutectCalls estimate of the false discovery rate of the PASS calls (model estimate)'",
        "    suffix: '%'",
        "    format: '{:.1f}'",
        "  Est. sensitivity %:",
        "    title: 'Est. sensitivity'",
        "    description: 'FilterMutectCalls estimate of the sensitivity of the PASS calls (model estimate)'",
        "    suffix: '%'",
        "    format: '{:.1f}'",
    ] + col_cfg
    write_tsv(f"{a.sample_id}_mutect2_filtering_mqc.tsv", header, cols, vals)

    if a.contamination:
        c = parse_contamination(a.contamination)
        if c is not None:
            contamination, error = c
            header = [
                "id: 'somatic_contamination'",
                "section_name: 'Mutect2 Contamination'",
                "description: >",
                "  Cross-sample contamination estimate from GATK CalculateContamination (GetPileupSummaries on the common-SNP resource).",
                "helptext: |",
                "  **Contamination** is the estimated fraction of reads from another individual; **Error** is the",
                "  standard error GATK reports for that estimate. The estimate is passed to FilterMutectCalls.",
                "plot_type: 'table'",
                "pconfig:",
                "  id: 'somatic_contamination_table'",
                "  title: 'Mutect2 Contamination'",
                "headers:",
                "  Contamination %:",
                "    title: 'Contamination'",
                "    description: 'Estimated fraction of reads from another individual (GATK CalculateContamination)'",
                "    suffix: '%'",
                "    format: '{:.3f}'",
                "  Error %:",
                "    title: 'Error'",
                "    description: 'Standard error of the contamination estimate reported by GATK'",
                "    suffix: '%'",
                "    format: '{:.3f}'",
            ]
            write_tsv(
                f"{a.sample_id}_mutect2_contamination_mqc.tsv",
                header,
                ["Sample", "Contamination %", "Error %"],
                [a.sample_id, round(contamination * 100, 4), round(error * 100, 4)],
            )


if __name__ == "__main__":
    sys.exit(main())
