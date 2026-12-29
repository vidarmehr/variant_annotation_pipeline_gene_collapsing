#!/usr/bin/env python3
"""Select rare protein-truncating variants (PTVs) from annotated variant tables.

Filters, applied in order:
  1. consolidated_annotation is a PTV consequence
  2. gnomAD non-UKB popmax MAF <= 0.1% (missing values are kept)
  3. 0 < All of Us MAF <= 0.1% (missing values are removed)
  4. MQ >= 30 (missing values are kept)
  5. ReadPosRankSum >= -2 (missing values are kept)
  6. fraction of gnomAD exomes with 10x coverage >= 0.25 (missing values are kept)

No rf_tp_probability filter is applied, as it is not available in gnomAD v4.

Usage:
  All chromosomes:  python ptv.py --ancestry sas
  Some chromosomes: python ptv.py --ancestry sas --chroms 13 X
"""

import argparse
from pathlib import Path

import pandas as pd

BASE_DIR = Path("/Users/vidaravanmehr/Documents/AllOfUs_v9")
CHROMOSOMES = [str(i) for i in range(1, 23)] + ["X"]
ANNOT_NAME = (
    "chr{}_damaging_ccds_transcript_gnomad_coverage_v4_consolid_maf_revel_mtr.tsv"
)

MAX_MAF_POPMAX = 0.001
MAX_MAF_AOU = 0.001
MIN_MQ = 30
MIN_READ_POS_RANK_SUM = -2
MIN_COVERAGE_OVER_10 = 0.25

PTV_CONSEQUENCES = [
    "exon_loss_variant",
    "frameshift_variant",
    "start_lost",
    "stop_gained",
    "stop_lost",
    "splice_acceptor_variant",
    "splice_donor_variant",
    "gene_fusion",
    "bidirectional_gene_fusion",
    "rare_amino_acid_variant",
    "transcript_ablation",
]


def at_least_or_missing(column, threshold):
    """Mask for values >= threshold, also keeping missing values."""
    return (column >= threshold) | column.isna()


def apply_filter(df, mask, label):
    """Subset df with a boolean mask and report the resulting shape."""
    filtered = df.loc[mask]
    print(f"After {label} filter: {filtered.shape}")
    return filtered


def filter_ptvs(df):
    """Apply all PTV filters to an annotated variant table."""
    df = apply_filter(df, df["consolidated_annotation"].isin(PTV_CONSEQUENCES), "PTV")

    popmax = df["gnomad_MAF_non_ukb_popmax"]
    rare_in_gnomad = (popmax <= MAX_MAF_POPMAX) & (df["AF_grpmax_non_ukb"] != 1)
    df = apply_filter(df, rare_in_gnomad | popmax.isna(), "gnomAD popmax MAF")

    # MAF > 0 excludes sites where AC = 0 or AF = 1
    df = apply_filter(
        df, (df["MAF_AoU"] > 0) & (df["MAF_AoU"] <= MAX_MAF_AOU), "All of Us MAF"
    )
    df = apply_filter(df, at_least_or_missing(df["MQ"], MIN_MQ), "MQ")
    df = apply_filter(
        df,
        at_least_or_missing(df["ReadPosRankSum"], MIN_READ_POS_RANK_SUM),
        "ReadPosRankSum",
    )
    return apply_filter(
        df, at_least_or_missing(df["over_10"], MIN_COVERAGE_OVER_10), "coverage"
    )


def map_variants_to_genes(df):
    """Return one row per variant ID (chr:pos:ref:alt) with its gene names."""
    var_ids = df["var_id"].str.replace("-", ":", regex=False)
    return (
        df.assign(var_id=var_ids)
        .groupby("var_id")["Gene_Name"]
        .apply(lambda genes: ",".join(sorted(set(genes))))
        .reset_index(name="genes")
    )


def process_file(annot_path, ptv_path, var_gene_path, var_id_path):
    """Filter one annotation file and write the three output files."""
    annot = pd.read_csv(annot_path, sep="\t")
    print(f"Input: {annot.shape}")
    ptvs = filter_ptvs(annot)
    var_genes = map_variants_to_genes(ptvs)
    print(f"Unique variants: {len(var_genes)}")

    for path in (ptv_path, var_gene_path, var_id_path):
        path.parent.mkdir(parents=True, exist_ok=True)
    ptvs.to_csv(ptv_path, sep="\t", index=False)
    var_genes.to_csv(var_gene_path, sep="\t", index=False)
    var_genes["var_id"].to_csv(var_id_path, index=False, header=False)


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--ancestry", default="sas", help="default: %(default)s")
    parser.add_argument("--chroms", nargs="+", default=CHROMOSOMES)
    parser.add_argument("--base-dir", type=Path, default=BASE_DIR)
    return parser.parse_args()


def main():
    args = parse_args()

    root = args.base_dir / args.ancestry
    for chrom in args.chroms:
        print(f"\nChromosome {chrom}")
        process_file(
            root / "parsed_annotations/processed" / ANNOT_NAME.format(chrom),
            root / f"ptv/ptv_var/chr{chrom}_ptv.tsv",
            root / f"ptv/var_gene/chr{chrom}_var_gene.tsv",
            root / f"ptv/var_bgen/chr{chrom}_ptv_chr_pos_ref_alt_bgen.txt",
        )


if __name__ == "__main__":
    main()
