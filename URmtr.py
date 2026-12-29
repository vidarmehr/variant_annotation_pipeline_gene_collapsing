#!/usr/bin/env python3
"""Select ultra-rare, MTR-filtered (URmtr) damaging variants by chromosome.

A variant is kept if it meets all of these criteria:

* Its consequence is one of NON_SYNONYMOUS_CONSEQUENCES.
* 0 < All of Us MAF <= 0.00005 (0.005%).
* gnomAD non-UKB raw MAF is 0 or missing.
* REVEL >= 0.25. A missing REVEL score is allowed only if the variant
  is not also missense.
* MTR <= 0.78 (25th percentile) or intragenic MTR centile <= 50. A
  variant with either value missing passes this test, but a variant that
  is also missense must have an MTR score.
* gnomAD MQ >= 30, or missing.
* gnomAD ReadPosRankSum >= -2, or missing.
* At least 25% of gnomAD exomes have 10x coverage (over_10 >= 0.25),
  or the value is missing.

Outputs for each chromosome, under <base-dir>/<ancestry>/URmtr/:

* urmtr_var/chr<N>_urmtr.tsv                     filtered annotation rows
* var_gene/chr<N>_var_gene.tsv                   variant to gene(s) table
* var_bgen/chr<N>_urmtr_chr_pos_ref_alt_bgen.txt variant IDs (chr:pos:ref:alt)

Usage:
    python URmtr.py
    python URmtr.py --ancestry sas --chromosomes 21 22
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

MAX_GNOMAD_RAW_MAF = 0
MAX_AOU_MAF = 0.00005
MIN_REVEL = 0.25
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
    """Apply all URmtr criteria to an annotation table."""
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
        (df["gnomad_MAF_non_ukb_raw"] <= MAX_GNOMAD_RAW_MAF)
        | df["gnomad_MAF_non_ukb_raw"].isna(),
        "gnomAD raw MAF",
    )
    # The score threshold applies to every variant that has a REVEL score.
    df = apply_filter(
        df,
        (df["REVEL"] >= MIN_REVEL)
        | (df["REVEL"].isna() & ~df["is_also_missense"]),
        "REVEL",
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
    output_dir = ancestry_dir / "URmtr"
    variants_path = output_dir / "urmtr_var" / f"chr{chrom}_urmtr.tsv"
    genes_path = output_dir / "var_gene" / f"chr{chrom}_var_gene.tsv"
    ids_path = output_dir / "var_bgen" / f"chr{chrom}_urmtr_chr_pos_ref_alt_bgen.txt"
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
