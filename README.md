# Plastid tRNA Cluster Analysis Scripts

This repository provides a set of general-purpose scripts for analyzing plastid tRNAs that contain introns and gene clusters, together with the downstream conservation and intergenic-region analysis workflows.

## Repository layout

- `analysis/01_phylop_introns/` with `data/intron_conservation/` — conservation analysis of **introns** (Section 2). `data/intron_conservation/` holds the concatenated alignment, the maximum-likelihood tree and the per-column region labels that this analysis reads; it contains no intergenic-region data.
- `analysis/02_intergenic_3pairs/` with `data/intergenic/` — intergenic-region analysis of the three tRNA pairs (Section 3).
- `data/example_results/` — outputs of the example runs described under Demo data.

## 1. Annotation and matrix generation

Prior to using these scripts, tRNA genes must be annotated directly from the genome using tRNAscan-SE. Similarity searches should be performed using BLASTN, Geneious, or other tools, followed by validation of the annotations using tRNAscan-SE. Verified hits should then be filtered and merged with the direct genome scan results to ensure accurate tRNA gene predictions.

After generating a combined annotation, the scripts `parse_trna_gff.py` and `add_sequences_to_gff.py` can be used to:

1. Calculate annotated exon regions and intergenic/spacer regions.
2. Extract corresponding sequences for downstream analyses.

Spacer and intergenic validation is critical before defining tRNA genes or tRNA gene clusters. Tools such as Geseq or Geneious can be used to examine both spacer regions between annotated exons of the same tRNA gene and intergenic regions between different tRNA genes. This step ensures that no other genes or genomic features are located within these regions. Manual curation is typically required to confirm introns and the true adjacency of specific tRNA genes.

Once exon connectivity and intergenic regions are confirmed, `tRNA_Matrix_Generator.py` can be used to generate three matrices for gene length, gene direction, and sequence information.

`parse_trna_gff.py`, `add_sequences_to_gff.py` and `tRNA_Matrix_Generator.py` read and write their files in the directory set by the `path` variable at the top of each script; point it at the folder that holds the GFF3 annotation and the genome FASTA before running them.

## 2. Conservation analysis of intron-containing tRNAs

The inputs for this section are in `data/intron_conservation/`: a concatenated alignment of the six analysed tRNA loci, the matching maximum-likelihood tree and a per-column label marking each column as flank, exon or intron. Only the introns of the four intron-containing tRNAs, trnG-UCC, trnL-UAA, trnI-GAU and trnA-UGC, are interpreted.

A single PHAST fit with all accessions failed numerically during phyloFit, with degenerate gamma-rate weights and matrix-exponential overflow. `make_species_subsets.py` therefore splits the accessions into six disjoint subsets and prunes the existing maximum-likelihood tree for each subset. `run_subset_phylop.sh` fits a REV model with four gamma categories and fixed branch lengths, then uses phyloP in LRT mode to calculate a conservation (CON) score for every alignment column.

After generating and scoring `sub1` through `sub6`, `build_conservation_tracks.py` averages the six CON tracks, maps them to a common reference sequence and calculates 15-bp sliding-window means. The resulting four-panel plot shows per-nucleotide scores and window means for trnG-UCC, trnL-UAA, trnI-GAU and trnA-UGC, together with their flank, exon and intron regions.

## 3. Intergenic-region analysis

`analyze_intergenic_regions.py` reads the sheets for trnG-UCC/trnR-UCU, trnL-UAA/trnF-GAA and trnI-GAU/trnA-UGC from the input workbook and extracts the length of each intergenic sequence. It writes a TSV table and compares the three length distributions using overlaid histograms with median lines.

## Requirements

### Python packages

| Package | Version used | Required by |
|---|---|---|
| NumPy | 1.26.4 | `build_conservation_tracks.py`, `analyze_intergenic_regions.py` |
| openpyxl | 3.1.5 | `analyze_intergenic_regions.py` |
| matplotlib | 3.6.3 | `build_conservation_tracks.py`, `analyze_intergenic_regions.py` |
| Biopython | 1.81 | `add_sequences_to_gff.py` |

`parse_trna_gff.py`, `make_species_subsets.py` and `tRNA_Matrix_Generator.py` use
only the Python standard library. `requirements.txt` pins the packages above.

### External tools

| Tool | Version | Used by |
|---|---|---|
| tRNAscan-SE | 2.0 | annotation step (Section 1) |
| NCBI BLAST+ | 2.12.0 | similarity searches in the annotation step (Section 1) |
| bedtools | 2.31.1 | `add_sequences_to_gff.py` |
| PHAST (phyloFit, phyloP) | 1.6+dfsg-4 | `run_subset_phylop.sh` |
| MAFFT | 7.505 | construction of `data/intron_conservation/aln/concat.fasta` |
| IQ-TREE2 | 2.0.7 | construction of `data/intron_conservation/tree/concat.treefile` |

### Running environment

Python 3.11.3 was used for the intergenic-region workflow and Python 3.12.3 for the conservation workflow, which is designed for a Linux/WSL environment. No non-standard hardware is required; a normal desktop computer or workstation is sufficient.

## Installation

Install the Python dependencies in a clean environment:

```bash
python -m pip install -r requirements.txt
```

Install the external tools separately and make sure their executables are available on `PATH`.

## Demo data

The complete original inputs are the workbook `data/intergenic/Dataset5_phylogeny.xlsx` for the intergenic-region analysis and the six-locus alignment and tree in `data/intron_conservation/` for the intron conservation analysis. The uncompressed conservation alignment (`data/intron_conservation/aln/concat.fasta`, ~198 MB) exceeds GitHub's 100 MB per-file limit and is therefore not hosted here; the source code, documentation, all small metadata files, the complete workbook and the example data under [`data/`](data/README.md) are included in this repository.

The example dataset contains phylogenetically representative accessions for conservation analysis and length-stratified records for each tRNA pair for intergenic analysis. The examples are intended for installation checks, tutorials and quick smoke tests; use the original inputs for quantitative analyses. Data used only for tRNA gene-cluster mining are excluded because cluster definitions require manual curation. SHA-256 checksums for all original inputs are listed in [`data/README.md`](data/README.md).

### Intergenic-region analysis

The original workbook is included in this repository. From the repository root, run:

```bash
python analysis/02_intergenic_3pairs/analyze_intergenic_regions.py \
  data/intergenic/Dataset5_phylogeny.xlsx results/intergenic
```

Expected output:

- `results/intergenic/intergenic_lengths_3pairs.tsv`
- `results/intergenic/intergenic_length_distribution.pdf`

Validated with the original workbook; the run takes a few seconds on a normal desktop computer.

### Conservation analysis

The `data/intron_conservation/` tree, layout and region-label files are included in this repository; the full concatenated alignment (~198 MB) is not hosted here because it exceeds GitHub's per-file size limit. See [`data/README.md`](data/README.md) for the data layout. With the full alignment in place, run:

```bash
cd analysis/01_phylop_introns
for i in 1 2 3 4 5 6; do
  python make_species_subsets.py "$i"
  bash run_subset_phylop.sh "sub$i"
done
python build_conservation_tracks.py
```

Expected output:

- `sub1/` through `sub6/` containing subset alignments, pruned trees, fitted models and phyloP CON tracks.
- `results/perposition_<locus>.tsv` for each of the four loci.
- `results/phyloP_conservation_15bp_sliding_mean.pdf`.

The subset fits and phyloP runs completed successfully, and the track-building step produced the per-position TSV files and the PDF plot. On the full data set the six subset runs take about an hour on a normal desktop computer; the example data set completes in under a minute.

### Lightweight example commands

Intergenic-region example:

```bash
python analysis/02_intergenic_3pairs/analyze_intergenic_regions.py \
  data/intergenic/example/Dataset5_intergenic_example.xlsx \
  data/example_results/intergenic
```

Conservation example (Linux/WSL):

```bash
cd analysis/01_phylop_introns
export CONSERVATION_INPUT_DIR="$(pwd)/../../data/intron_conservation/example"
export CONSERVATION_RESULT_DIR="$(pwd)/../../data/example_results/intron_conservation"
for i in 1 2 3 4 5 6; do
  python make_species_subsets.py "$i"
  bash run_subset_phylop.sh "sub$i"
done
python build_conservation_tracks.py
```

See [`data/README.md`](data/README.md) for the data layout and a description of the example data.

## Inputs and paths

All paths are relative to the current working directory unless an absolute path is supplied. The intergenic script accepts optional input-workbook and output-directory arguments; its defaults are `data/intergenic/Dataset5_phylogeny.xlsx` and `results/`. The intron conservation scripts use `data/intron_conservation/` by default; set `CONSERVATION_INPUT_DIR` to use another input directory and `CONSERVATION_RESULT_DIR` to change the final output directory. Subset results are written under `sub1/` through `sub6/`. See [`data/README.md`](data/README.md) for the expected data layout. Plots are saved as PDF.

## License

This project is licensed under the MIT License. See [`LICENSE`](LICENSE) for details.
