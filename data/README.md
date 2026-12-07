# Data

## Layout

```text
data/
├── intergenic/
│   ├── Dataset5_phylogeny.xlsx
│   └── example/
│       └── Dataset5_intergenic_example.xlsx
├── intron_conservation/
│   ├── taxa.txt
│   ├── col_region.npz
│   ├── aln/
│   │   ├── concat.fasta      (not in this repository; ~198 MB)
│   │   └── layout.tsv
│   ├── tree/
│   │   └── concat.treefile
│   └── example/
│       ├── taxa.txt
│       ├── col_region.npz
│       ├── selection.tsv
│       ├── aln/
│       │   ├── concat.fasta
│       │   └── layout.tsv
│       └── tree/
│           └── concat.treefile
└── example_results/
    ├── intron_conservation/
    └── intergenic/
```

## intergenic

`Dataset5_phylogeny.xlsx` is the original workbook used by
`analysis/02_intergenic_3pairs/analyze_intergenic_regions.py`. It contains
intergenic-region records for three tRNA pairs: trnG-UCC/trnR-UCU,
trnI-GAU/trnA-UGC and trnL-UAA/trnF-GAA.

- SHA-256: `3f5e217050ee22e6984a07a1705e7cc9465b057efcbdb00ac8b8885b4b6584d3`

Run from the repository root:

```bash
python analysis/02_intergenic_3pairs/analyze_intergenic_regions.py \
  data/intergenic/Dataset5_phylogeny.xlsx results/intergenic
```

Expected outputs:

- `results/intergenic/intergenic_lengths_3pairs.tsv`
- `results/intergenic/intergenic_length_distribution.pdf`

## intron_conservation

This directory belongs to the conservation analysis of introns (Section 2 of the
main README) and contains no intergenic-region data.

The alignment covers six loci: the four intron-containing tRNAs (trnG-UCC,
trnL-UAA, trnI-GAU and trnA-UGC) and the two neighbouring tRNAs carried in the same
matrix (trnR-UCU and trnF-GAA). Each locus is stored as the tRNA gene together with its
intron and 150-bp flanks, and the loci are concatenated in the order given by
`aln/layout.tsv`, which also records the column span of each locus. phyloP scores
every column; `col_region.npz` labels each column as flank, exon or intron, so the
scores of the four introns can be separated from their exons and flanks. The
concatenated matrix is used as a whole for model fitting and tree pruning; only the
introns of the four intron-containing tRNAs are interpreted.

The five original files used by the workflow:

- `taxa.txt` — accession names, one per line. SHA-256 `b1a2f2d6a3f800de645393d0c90cc362347b4a3872387756461a746a662adbdf`
- `aln/concat.fasta` — concatenated alignment of the six loci (gene, intron and 150-bp flanks). SHA-256 `dd6fd369d79e5fc985dff2de40013b76e2cf1250a06534b1bf8dea1473751631`
- `aln/layout.tsv` — locus coordinates in the concatenated alignment (`locus`, `col_start`, `col_end`). SHA-256 `9cab534e2a7221d8acf280ea56ba0e3a9994b23dba021068e09e1bec3bafcb15`
- `tree/concat.treefile` — maximum-likelihood tree for the concatenated alignment. SHA-256 `0173e4c8910a9bcfec7179a8ec8014553db5b7c2049ca64a4059a676c83a7042`
- `col_region.npz` — per-column coverage (`cov`) and region labels (`region`: flank, exon or intron). SHA-256 `fad68141fa49ea13c028ae8bc8efdaf381c83137d5ceb061a7431c44ebfb2292`

`aln/concat.fasta` (~198 MB) is not stored in this repository because it exceeds
GitHub's 100 MB per-file limit; it is distributed separately with the complete
data set. Every other file listed above is present in the repository. The files
were copied from the original Linux/WSL analysis directory and are required by
`make_species_subsets.py`, `run_subset_phylop.sh` and
`build_conservation_tracks.py`, which read this directory by default; set
`CONSERVATION_INPUT_DIR` to use another input directory. Verify the files against the
checksums above before running the full workflow.

## Example data

`intergenic/example/` and `intron_conservation/example/` contain small inputs for
installation checks, tutorials and smoke tests. The conservation example is a
representative subset selected by phylogenetic farthest-point sampling from the
original alignment with a core-column coverage filter; `selection.tsv` records the
selected accessions. The intergenic example contains quantile-stratified records
for each of the three tRNA pairs, including the observed minimum and maximum
lengths. Outputs produced from these inputs are in `example_results/`. Use the
original inputs above for quantitative analyses.

## Intentionally excluded

Raw data used only for tRNA gene-cluster mining are not included because
gene-cluster definitions require manual curation.
