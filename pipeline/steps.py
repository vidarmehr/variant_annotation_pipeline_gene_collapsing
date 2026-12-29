"""Pipeline steps. Each takes a variant table and returns a new one."""
import pandas as pd


def read_tsv(path, **kwargs):
    return pd.read_csv(path, sep="\t", low_memory=False, **kwargs)


def make_var_id(chrom, pos, ref, alt):
    return chrom.astype(str) + "-" + pos.astype(str) + "-" + ref.astype(str) + "-" + alt.astype(str)


def most_damaging(df):
    """Keep rows with the FIRST annotation listed for each variant and gene.

    Assumes the input lists the most severe effect first.
    """
    key = make_var_id(df["#CHROM"], df["POS"], df["REF"], df["ALT"]) + "-" + df["Gene_Name"].astype(str)
    missense = df["Annotation"].isin(["missense_variant", "missense_variant&splice_region_variant"])
    df = df.assign(is_also_missense=missense.groupby(key).transform("any"))
    rank = df.groupby(key)["Annotation"].transform(lambda s: pd.factorize(s, sort=False)[0] + 1)
    return df.loc[rank == 1]


def ccds_only(df, transcripts):
    df = df.assign(Feature_ID_first_part=df["Feature_ID"].str.split(".").str[0])
    df = df.loc[df["Feature_ID_first_part"].isin(transcripts)]
    return df.drop_duplicates(subset=["#CHROM", "POS", "REF", "ALT", "QUAL", "FILTER", "Gene_Name"])


def add_gnomad(df, gnomad):
    """Left-join gnomAD v4 and drop variants that fail the gnomAD filter."""
    gnomad = gnomad.drop_duplicates(subset=["CHROM", "POS", "REF", "ALT"])
    gnomad = gnomad.assign(var_id=make_var_id(gnomad["CHROM"], gnomad["POS"], gnomad["REF"], gnomad["ALT"]))
    gnomad = gnomad.drop(columns=["CHROM", "POS", "REF", "ALT", "QUAL", "Consequence", "Gene", "Transcript"])
    df = df.assign(var_id=make_var_id(df["#CHROM"], df["POS"], df["REF"], df["ALT"]))
    df = df.merge(gnomad, how="left", on="var_id")
    df = df.rename(columns={"FILTER_x": "FILTER_aou", "FILTER_y": "FILTER_gnomad"})
    df["gnomad_MAF_non_ukb_popmax"] = df["AF_grpmax_non_ukb"].apply(lambda af: min(af, 1 - af))
    df["gnomad_MAF_non_ukb_raw"] = df["AF_non_ukb_raw"].apply(lambda af: min(af, 1 - af))
    df = df.loc[df["FILTER_gnomad"].isna()]
    return df.drop(columns=["QUAL", "FILTER_aou", "FILTER_gnomad"])


def add_coverage(df, coverage):
    return df.merge(coverage, on=["#CHROM", "POS"], how="left")


def consolidate(df, mapping):
    unmapped = sorted(set(df["Annotation"].dropna()) - set(mapping))
    if unmapped:
        print("  annotations not in ranking file (kept as is):", ", ".join(unmapped))
    return df.assign(consolidated_annotation=df["Annotation"].map(lambda a: mapping.get(a, a)))


def add_maf(df):
    maf = df["AF"].apply(lambda x: x if x < 0.5 else 1 - x)
    return df.assign(MAF_AoU=maf, AF_equals_MAF=df["AF"] == maf)


def add_revel(df, revel, chrom):
    """Add REVEL, taking the maximum across transcripts."""
    r = revel.loc[revel["chr"] == chrom]
    if r.empty:
        print(f"  WARNING: no REVEL rows for chr{chrom}")
    r = r.assign(var_id=make_var_id("chr" + r["chr"], r["grch38_pos"], r["ref"], r["alt"]))
    r = r.sort_values("REVEL", ascending=False).drop_duplicates("var_id")
    return df.merge(r[["var_id", "REVEL"]], how="left", on="var_id")


def add_mtr(df, mtr):
    """Add MTR and MTR_centile, each the minimum across transcripts."""
    mtr = mtr.assign(var_id=make_var_id(
        "chr" + mtr["hg38.Chromosome_name"].astype(str), mtr["hg38.Genomic_position"], mtr["ref"], mtr["alt"]))
    for col in ["MTR", "MTR_centile"]:
        best = mtr.sort_values(col).drop_duplicates("var_id")[["var_id", col]]
        df = df.merge(best, how="left", on="var_id")
    return df
