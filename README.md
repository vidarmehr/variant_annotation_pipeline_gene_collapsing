# variant_annotation_pipeline_gene_collapsing

Filters and annotates All of Us (v9) variants, per ancestry group and chromosome.

## Steps

1. Keep the first-listed (most damaging) effect per variant and gene
2. Keep CCDS transcripts
3. Join gnomAD v4 exomes; drop variants failing the gnomAD filter
4. Add gnomAD coverage (`over_10`)
5. Consolidate effect annotations
6. Compute All of Us minor allele frequency
7. Add REVEL (maximum across transcripts)
8. Add MTR and MTR centile (minimum across transcripts)

## Setup

    pip install -r requirements.txt
    cp config.example.yaml config.yaml   # then edit paths

## Run

    python run_pipeline.py --ancestry eur
    python run_pipeline.py --ancestry amr --chroms 19 20 21 22 X
    python run_pipeline.py --ancestry afr --chroms 10 --gene TRIM8 --input-dir DIR --output-dir DIR

Only the final table is written unless you pass `--keep-intermediates`.

Gene-level input files must be named `chr<N>_<GENE>.tsv`.

## Inputs

Variant tables go in `<data_dir>/<ancestry>/parsed_annotations/split_by_chrom/chr<N>.tsv`.
Reference files are listed in `config.example.yaml`. The split variant tables and the
parsed gnomAD files are produced upstream and are not covered by this repository.

To build the coverage table:

    python scripts/prepare_gnomad_coverage.py gnomad.exomes.v4.0.coverage.summary.tsv.bgz OUTPUT.tsv.gz

## Data

No data is included. All of Us data must be handled under the program's data use policies.


## Create a collapsing model 

For each model (ptv, UR, URmtr, ptvraredmg, flexdmg, flexnonsynmtr, raredmg, raredmgmtr, rec, syn) and ancestry (eur, afr, amr, eas, sas)
python model.py --ancestry ancestry
