#!/usr/bin/env python
"""Annotate variants for one ancestry group, chromosome by chromosome."""
import argparse
from pathlib import Path

import pandas as pd
import yaml

from pipeline import steps

CHROMS = [str(i) for i in range(1, 23)] + ["X"]


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--ancestry", required=True, help="e.g. sas, eas, afr, amr")
    p.add_argument("--chroms", nargs="+", default=CHROMS)
    p.add_argument("--gene", help="single-gene run: reads <input-dir>/chr<N>_<GENE>.tsv")
    p.add_argument("--input-dir", type=Path, help="overrides the default input folder")
    p.add_argument("--output-dir", type=Path, help="overrides the default output folder")
    p.add_argument("--config", default="config.yaml")
    p.add_argument("--keep-intermediates", action="store_true")
    args = p.parse_args()

    cfg = yaml.safe_load(Path(args.config).read_text())
    data = Path(cfg["data_dir"]).expanduser()
    base = data / args.ancestry / "parsed_annotations"
    in_dir = args.input_dir or base / "split_by_chrom"
    out_dir = args.output_dir or base / "processed"
    out_dir.mkdir(parents=True, exist_ok=True)

    def ref(key, **fmt):
        return data / cfg[key].format(**fmt)

    print("Loading reference files")
    transcripts = set(pd.read_csv(ref("ccds_transcripts"), header=None)[0])
    ranking = steps.read_tsv(ref("effect_ranking"))
    mapping = dict(zip(ranking["Annotation"], ranking["Consolidated Annotation"]))
    coverage = steps.read_tsv(ref("gnomad_coverage"))
    revel = pd.read_csv(ref("revel"), dtype={"chr": str, "grch38_pos": str}, low_memory=False)

    for chrom in args.chroms:
        print(f"chr{chrom}")
        name = f"chr{chrom}_{args.gene}" if args.gene else f"chr{chrom}"
        stages = [
            ("damaging", steps.most_damaging),
            ("ccds_transcript", lambda d: steps.ccds_only(d, transcripts)),
            ("gnomad_v4", lambda d: steps.add_gnomad(d, steps.read_tsv(ref("gnomad", chrom=chrom)))),
            ("coverage_v4", lambda d: steps.add_coverage(d, coverage)),
            ("consolid", lambda d: steps.consolidate(d, mapping)),
            ("maf", steps.add_maf),
            ("revel", lambda d: steps.add_revel(d, revel, chrom)),
            ("mtr", lambda d: steps.add_mtr(d, steps.read_tsv(ref("mtr", chrom=chrom)))),
        ]
        df = steps.read_tsv(in_dir / f"{name}.tsv")
        suffix = ""
        for label, step in stages:
            df = step(df)
            suffix += f"_{label}"
            print(f"  {label}: {len(df)} rows")
            if args.keep_intermediates or label == stages[-1][0]:
                df.to_csv(out_dir / f"{name}{suffix}.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
