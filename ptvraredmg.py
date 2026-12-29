#!/usr/bin/env python3
"""Select PTV or rare damaging (ptvraredmg) variants for each chromosome.

Variants are split by consequence into PTV_CONSEQUENCES and
MODERATE_CONSEQUENCES, each with its own frequency thresholds.

PTV variants must meet:

* 0 < All of Us MAF <= 0.001 (0.1%).
* gnomAD non-UKB popmax MAF <= 0.001 (0.1%) with grpmax AF not equal to 1,
  or the popmax MAF is missing.

Moderate variants must meet:

* 0 < All of Us MAF <= 0.00025 (0.025%).
* Either gnomAD non-UKB raw MAF < 0.00005 (0.005%) and popmax MAF <= 0.0005
  (0.05%), with neither raw AF nor grpmax AF equal to 1, or at least one of
  the two MAF values is missing.

All variants must also meet:

* REVEL >= 0.25. A missing REVEL score is allowed only if the variant
  is not also missense.
* gnomAD MQ >= 30, or missing.
* gnomAD ReadPosRankSum >= -2, or missing.
* At least 25% of gnomAD exomes have 10x coverage (over_10 >= 0.25),
  or the value is missing.

Outputs for each chromosome, under <base-dir>/<ancestry>/ptvraredmg/:

* ptvraredmg_var/chr<N>_ptvraredmg.tsv     filtered annotation rows
* var_gene/chr<N>_var_gene.tsv             variant to gene(s) table
* var_bgen/chr<N>_chr_pos_ref_alt_bgen.txt variant IDs (chr:pos:ref:alt)

Usage:
    python ptvraredmg.py
    python ptvraredmg.py --ancestry sas --chromosomes 21 22
"""

import argparse
from pathlib import Path

import pandas as pd

DEFAULT_BASE_DIR = Path("/Users/vidaravanmehr/Documents/AllOfUs_v9")
DEFAULT_ANCESTRY = "sas"
CHROMOSOMES = [str(i) for i in range(1, 23)] + ["X"]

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
MODERATE_CONSEQUENCES = [
    "conservative_inframe_deletion",
    "conservative_inframe_insertion",
    "disruptive_inframe_insertion",
    "disruptive_inframe_deletion",
    "missense_variant&splice_region_variant",
    "missense_variant",
    "protein_altering_variant",
]

# Frequency thresholds for PTV variants
MAX_AOU_MAF_PTV = 0.001
MAX_POPMAX_MAF_PTV = 0.001

# Frequency thresholds for moderate variants
MAX_AOU_MAF_MODERATE = 0.00025
MAX_RAW_MAF_MODERATE = 0.00005  # exclusive upper bound
MAX_POPMAX_MAF_MODERATE = 0.0005

MIN_REVEL = 0.25
MIN_MQ = 30
MIN_READ_POS_RANK_SUM = -2
MIN_FRACTION_OVER_10X = 0.25


def apply_filter(df, mask, label):
    """Keep the rows selected by mask and report the resulting shape."""
    filtered = df.loc[mask]
    print(f"After {label} filter: {filtered.shape}")
    return filtered


def filter_ultra_rare(df):
    """Apply all ptvraredmg criteria to an annotation table."""
    is_ptv = df["consolidated_annotation"].isin(PTV_CONSEQUENCES)
    is_moderate = df["consolidated_annotation"].isin(MODERATE_CONSEQUENCES)
    df = apply_filter(df, is_ptv | is_moderate, "consequence")

    is_ptv = df["consolidated_annotation"].isin(PTV_CONSEQUENCES)
    df = apply_filter(
        df,
        (df["MAF_AoU"] > 0)
        & (
            (is_ptv & (df["MAF_AoU"] <= MAX_AOU_MAF_PTV))
            | (~is_ptv & (df["MAF_AoU"] <= MAX_AOU_MAF_MODERATE))
        ),
        "All of Us MAF",
    )

    is_ptv = df["consolidated_annotation"].isin(PTV_CONSEQUENCES)
    raw_maf = df["gnomad_MAF_non_ukb_raw"]
    popmax_maf = df["gnomad_MAF_non_ukb_popmax"]
    passes_ptv = (
        (popmax_maf <= MAX_POPMAX_MAF_PTV) & (df["AF_grpmax_non_ukb"] != 1)
    ) | popmax_maf.isna()
    passes_moderate = (
        (raw_maf < MAX_RAW_MAF_MODERATE)
        & (df["AF_non_ukb_raw"] != 1)
        & (popmax_maf <= MAX_POPMAX_MAF_MODERATE)
        & (df["AF_grpmax_non_ukb"] != 1)
    ) | raw_maf.isna() | popmax_maf.isna()
    df = apply_filter(
        df,
        (is_ptv & passes_ptv) | (~is_ptv & passes_moderate),
        "gnomAD MAF",
    )
    # The score threshold applies to every variant that has a REVEL score.
    df = apply_filter(
        df,
        (df["REVEL"] >= MIN_REVEL)
        | (df["REVEL"].isna() & ~df["is_also_missense"]),
        "REVEL",
    )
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
    output_dir = ancestry_dir / "ptvraredmg"
    variants_path = output_dir / "ptvraredmg_var" / f"chr{chrom}_ptvraredmg.tsv"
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
