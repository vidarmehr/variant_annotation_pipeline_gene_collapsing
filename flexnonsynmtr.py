#!/usr/bin/env python3
"""Select rare non-synonymous, MTR-filtered (flexnonsynmtr) variants for each chromosome.

A variant is kept if it meets all of these criteria:

* Its consequence is one of NON_SYNONYMOUS_CONSEQUENCES.
* 0 < All of Us MAF <= 0.001 (0.1%).
* gnomAD non-UKB popmax MAF <= 0.001 (0.1%) with grpmax AF not equal to 1,
  or the popmax MAF is missing.
* MTR <= 0.78 (25th percentile) or intragenic MTR centile <= 50. A
  variant with either value missing passes this test, but a variant that
  is also missense must have an MTR score.
* gnomAD MQ >= 30, or missing.
* gnomAD ReadPosRankSum >= -2, or missing.
* At least 25% of gnomAD exomes have 10x coverage (over_10 >= 0.25),
  or the value is missing.

Outputs for each chromosome, under <base-dir>/<ancestry>/flexnonsynmtr/:

* flexnonsynmtr_var/flexnonsynmtr_chr<N>.tsvfiltered annotation rows
* var_gene/chr<N>_var_gene.tsv             variant to gene(s) table
* var_bgen/chr<N>_chr_pos_ref_alt_bgen.txt variant IDs (chr:pos:ref:alt)

Usage:
    python flexnonsynmtr.py
    python flexnonsynmtr.py --ancestry sas --chromosomes 21 22
"""

import argparse
from pathlib import Path

import pandas as pd

DEFAULT_BASE_DIR = Path("/Users/vidaravanmehr/Documents/AllOfUs_v9")
DEFAULT_ANCESTRY = "sas"
CHROMOSOMES = [str(i) for i in range(1, 23)] + ["X"]

NON_SYNONYMOUS_CONSEQUENCES = [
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
    "conservative_inframe_deletion",
    "conservative_inframe_insertion",
    "disruptive_inframe_insertion",
    "disruptive_inframe_deletion",
    "missense_variant&splice_region_variant",
    "missense_variant",
    "protein_altering_variant",
]

MAX_GNOMAD_POPMAX_MAF = 0.001
MAX_AOU_MAF = 0.001
MAX_MTR = 0.78
MAX_MTR_CENTILE = 50
MIN_MQ = 30
MIN_READ_POS_RANK_SUM = -2
MIN_FRACTION_OVER_10X = 0.25


def apply_filter(df, mask, label):
    """Keep the rows selected by mask and report the resulting shape."""
    filtered = df.loc[mask]
    print(f"After {label} filter: {filtered.shape}")
    return filtered


def filter_ultra_rare(df):
    """Apply all flexnonsynmtr criteria to an annotation table."""
    df = apply_filter(
        df,
        df["consolidated_annotation"].isin(NON_SYNONYMOUS_CONSEQUENCES),
        "non-synonymous consequence",
    )
    # MAF must be above 0 to exclude variants not observed in the cohort.
    df = apply_filter(
        df,
        (df["MAF_AoU"] > 0) & (df["MAF_AoU"] <= MAX_AOU_MAF),
        "All of Us MAF",
    )
    df = apply_filter(
        df,
        (
            (df["gnomad_MAF_non_ukb_popmax"] <= MAX_GNOMAD_POPMAX_MAF)
            & (df["AF_grpmax_non_ukb"] != 1)
        )
        | df["gnomad_MAF_non_ukb_popmax"].isna(),
        "gnomAD popmax MAF",
    )
    passes_mtr = (
        (df["MTR"] <= MAX_MTR)
        | df["MTR"].isna()
        | (df["MTR_centile"] <= MAX_MTR_CENTILE)
        | df["MTR_centile"].isna()
    )
    has_required_mtr = df["MTR"].notna() | ~df["is_also_missense"]
    df = apply_filter(df, passes_mtr & has_required_mtr, "MTR")
    df = apply_filter(
        df, (df["MQ"] >= MIN_MQ) | df["MQ"].isna(), "gnomAD MQ"
    )
    df = apply_filter(
        df,
        (df["ReadPosRankSum"] >= MIN_READ_POS_RANK_SUM)
        | df["ReadPosRankSum"].isna(),
        "gnomAD ReadPosRankSum",
    )
    df = apply_filter(
        df,
        (df["over_10"] >= MIN_FRACTION_OVER_10X) | df["over_10"].isna(),
        "gnomAD coverage",
    )
    return df


def variant_gene_table(df):
    """Return one row per variant with its comma-separated gene names."""
    var_ids = df["var_id"].str.replace("-", ":", regex=False)
    return (
        df.assign(var_id=var_ids)
        .groupby("var_id")["Gene_Name"]
        .apply(lambda genes: ",".join(sorted(set(genes))))
        .reset_index(name="genes")
    )


def process_chromosome(chrom, ancestry_dir):
    """Filter one chromosome and write its three output files."""
    input_path = (
        ancestry_dir
        / "parsed_annotations"
        / "processed"
        / f"chr{chrom}_damaging_ccds_transcript_gnomad_coverage_v4_consolid_maf_revel_mtr.tsv"
    )
    output_dir = ancestry_dir / "flexnonsynmtr"
    variants_path = output_dir / "flexnonsynmtr_var" / f"flexnonsynmtr_chr{chrom}.tsv"
    genes_path = output_dir / "var_gene" / f"chr{chrom}_var_gene.tsv"
    ids_path = output_dir / "var_bgen" / f"chr{chrom}_chr_pos_ref_alt_bgen.txt"
    for path in (variants_path, genes_path, ids_path):
        path.parent.mkdir(parents=True, exist_ok=True)

    annotations = pd.read_csv(input_path, sep="\t")
    print(f"Input annotations: {annotations.shape}")

    variants = filter_ultra_rare(annotations)
    variants.to_csv(variants_path, sep="\t", index=False)

    genes = variant_gene_table(variants)
    print(f"Unique variants: {len(genes)}")
    genes.to_csv(genes_path, sep="\t", index=False)
    genes["var_id"].to_csv(ids_path, index=False, header=False)


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--base-dir", type=Path, default=DEFAULT_BASE_DIR)
    parser.add_argument("--ancestry", default=DEFAULT_ANCESTRY)
    parser.add_argument(
        "--chromosomes", nargs="+", default=CHROMOSOMES, choices=CHROMOSOMES
    )
    args = parser.parse_args()

    for chrom in args.chromosomes:
        print(f"\n=== chr{chrom} ===")
        process_chromosome(chrom, args.base_dir / args.ancestry)


if __name__ == "__main__":
    main()
