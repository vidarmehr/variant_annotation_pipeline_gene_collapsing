#!/usr/bin/env python
"""Turn the gnomAD v4 exome coverage summary into a #CHROM / POS / over_10 table.

Usage: python scripts/prepare_gnomad_coverage.py INPUT.tsv.bgz OUTPUT.tsv.gz
"""
import sys

import pandas as pd

df = pd.read_csv(sys.argv[1], sep="\t", compression="gzip", usecols=["locus", "over_10"])
df[["#CHROM", "POS"]] = df["locus"].str.split(":", expand=True)
df[["#CHROM", "POS", "over_10"]].to_csv(sys.argv[2], sep="\t", index=False)
