# BcellExTRECT

**B Cell Fraction Estimation from Whole-Genome Sequencing Read Depth**

Estimates the fraction of B cells in a biological sample using whole-genome sequencing (WGS) data by measuring read depth loss at the immunoglobulin heavy chain (IGH) locus on chromosome 14, caused by V(D)J recombination in mature B cells.

## Method

### Biological basis

In mature B cells, V(D)J recombination at the IGH locus (14q32.33) permanently deletes DNA from the germline configuration. Specifically:

1. **D-J joining** — A diversity (D) gene segment recombines with a joining (J) gene segment, deleting the intervening DNA. Since IGHD7-27 is the most J-proximal D gene, this deletion always removes the IGHD7-27–IGHJ1 intergenic region.
2. **V-DJ joining** — A variable (V) gene segment joins the rearranged D-J, deleting all intervening D genes and V genes.

The result is that the **entire D gene cluster** (IGHD7-27 through IGHD1-1, spanning ~58 kb on chr14:105,862,000-105,920,000 in hg38) is deleted on **both alleles** in virtually all mature B cells (see Nell et al., *Mol Immunol* 2022).

### Computational approach

BcellExTRECT extends the principle of [TcellExTRECT](https://github.com/McGranahanLab/TcellExTRECT) (Ptashkin et al., *Nature* 2021) from T cells to B cells:

1. **Extract read depth** from the BAM/CRAM file across the IGH locus and an external control region on chr14.
2. **Compute windowed average depth** using sliding 1 kb windows across the IGH region.
3. **Normalize** each window against the median depth of an external control region (chr14:80,000,000-80,500,000), which is unaffected by any antigen receptor rearrangement.
4. **Estimate B cell fraction** as:

```
BCF = 1 - 2^(median log2 ratio in focal region)
```

5. **Bootstrap 95% CI** from the focal region log2 ratios.

### Why external normalization?

IGH-internal flanking regions are unreliable for normalization:
- The **constant region** downstream of J genes can be deleted by class-switch recombination (CSR) in switched B cells.
- The **V gene region** upstream of D genes is partially deleted by V-DJ joining.

Using a non-IGH region on chr14 avoids these confounds.

## Installation

### Requirements

- **Python 3.8+** with:
  - `numpy` (required)
  - `matplotlib` (optional, for diagnostic plots)
- **samtools** (tested with 1.19+)

### Setup

```bash
# Clone the repository
git clone https://github.com/nfparrish/WGS-Bcell-frac.git
cd WGS-Bcell-frac

# Install Python dependencies
pip install numpy matplotlib
```

No compilation or package installation is needed — `bcell_extect.py` is a standalone script.

## Usage

### Single sample

```bash
python bcell_extect.py --bam sample.bam --out results/ --sample my_sample
```

### Key options

| Option | Default | Description |
|--------|---------|-------------|
| `--bam` | (required) | Input BAM/CRAM file (must be indexed) |
| `--out` | (required) | Output directory |
| `--sample` | BAM filename | Sample name for output files |
| `--segments` | built-in hg38 | Custom segment definitions TSV |
| `--window-size` | 1000 | Window size for depth averaging (bp) |
| `--step-size` | 500 | Step size for sliding windows (bp) |
| `--min-mapq` | 20 | Minimum mapping quality |
| `--min-baseq` | 20 | Minimum base quality |
| `--skip-plot` | False | Skip diagnostic plot generation |
| `--verbose` / `-v` | False | Verbose logging |

### Batch processing

```bash
# Create a list of BAM files
find /path/to/bams -name "*.bam" > bam_list.txt

# Run batch (4 parallel jobs)
bash scripts/run_batch.sh bam_list.txt results/ 4
```

The batch runner produces a merged `all_bcf_results.tsv` with all samples.

### Output files

For each sample, three files are generated in the output directory:

1. **`<sample>_bcf.tsv`** — Tab-separated results:
   - `BCF`: B cell fraction estimate
   - `BCF_lower_95CI` / `BCF_upper_95CI`: Bootstrap 95% confidence interval
   - `median_log2_ratio`: Median log2(depth ratio) in focal region
   - `n_focal_windows`: Number of windows in focal region
   - `control_MAD`: Median absolute deviation in external control (QC metric)
   - `median_control_depth`: Median depth in external control region

2. **`<sample>_depth_profile.tsv`** — Full windowed depth profile across the IGH region

3. **`<sample>_bcf_plot.png`** — Diagnostic plot showing log2 ratios and raw depth

## Genome build

BcellExTRECT uses **GRCh38/hg38** coordinates by default. The tool auto-detects whether the BAM uses `chr14` or `14` chromosome naming.

### Key genomic regions (hg38)

- **Focal (D gene cluster)**: chr14:105,862,000-105,920,000
- **External control**: chr14:80,000,000-80,500,000
- **Full IGH extraction**: chr14:105,550,000-106,100,000

Custom segment definitions can be provided via `--segments` for other genome builds.

## Validation

### Test with 1000 Genomes LCL data

All 1000 Genomes samples are lymphoblastoid cell lines (LCLs), which are EBV-transformed B cell lines. These should show high BCF.

```bash
# Example: extract IGH + control regions from a 1000G CRAM
export REF_PATH="https://www.ebi.ac.uk/ena/cram/md5/%s"
samtools view -b -h \
  "https://ftp.sra.ebi.ac.uk/vol1/run/ERR323/ERR3239334/NA12878.final.cram" \
  chr14:80000000-80500000 chr14:105550000-106100000 \
  -o NA12878_test.bam
samtools index NA12878_test.bam

python bcell_extect.py --bam NA12878_test.bam --out results/ --sample NA12878
```

Expected results for LCLs:
- **NA12878**: BCF = 1.00 [0.98, 1.00]
- **HG00096**: BCF = 0.85 [0.82, 0.88]

BCF values for LCLs range from ~0.85 to ~1.0 depending on the specific V(D)J rearrangement pattern and which D gene segments are retained on each allele.

### Expected ranges

- **LCLs / B cell lines**: BCF ≈ 0.8–1.0
- **Whole blood (normal)**: BCF ≈ 0.02–0.15 (B cells are ~5-15% of PBMCs, ~1-3% of total WBCs)
- **B cell-infiltrated tumors**: BCF varies with tumor immune microenvironment

## HPC deployment

### SLURM example

```bash
#!/bin/bash
#SBATCH --job-name=bcell_extect
#SBATCH --array=1-100
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=0:30:00

BAM=$(sed -n "${SLURM_ARRAY_TASK_ID}p" bam_list.txt)
SAMPLE=$(basename "${BAM}" .bam)

python bcell_extect.py \
    --bam "${BAM}" \
    --out results/ \
    --sample "${SAMPLE}" \
    --skip-plot
```

### PBS/Torque example

```bash
#!/bin/bash
#PBS -N bcell_extect
#PBS -J 1-100
#PBS -l select=1:ncpus=1:mem=4gb
#PBS -l walltime=0:30:00

BAM=$(sed -n "${PBS_ARRAY_INDEX}p" bam_list.txt)
SAMPLE=$(basename "${BAM}" .bam)

python bcell_extect.py \
    --bam "${BAM}" \
    --out results/ \
    --sample "${SAMPLE}" \
    --skip-plot
```

### Resource requirements

- **Memory**: ~2-4 GB per sample
- **Runtime**: ~1-5 minutes per 30x WGS BAM
- **Disk**: Minimal (output files are small TSVs and PNGs)

## Data files

- `data/igh_segments_hg38.tsv` — Segment definitions (focal region, control regions)
- `data/igh_genes_hg38.bed` — Individual IGH gene segment coordinates from UCSC/HGNC

## References

1. Nell RJ et al. "A novel digital PCR-based method to quantify (switched) B cells reveals the extent of allelic involvement in different recombination processes in the IGH locus." *Molecular Immunology* 145:109–123 (2022). [DOI: 10.1016/j.molimm.2022.03.003](https://doi.org/10.1016/j.molimm.2022.03.003)

2. Ptashkin RN, Mandelker DL, Coombs CC et al. "Using DNA sequencing data to quantify T cell fraction and therapy response." *Nature* 597:555–560 (2021). [DOI: 10.1038/s41586-021-03894-5](https://doi.org/10.1038/s41586-021-03894-5)

3. Dou Y et al. "Genetic determinants and phenotypic consequences of blood T-cell proportions in 207,000 diverse individuals." *Nature Communications* 15:6732 (2024). [DOI: 10.1038/s41467-024-51095-1](https://doi.org/10.1038/s41467-024-51095-1)

4. Nell RJ et al. "Accurate Quantification of T Cells by Measuring Loss of Germline T-Cell Receptor Loci with Generic Single Duplex Droplet Digital PCR Assays." *J Mol Diagn* 19(2):236–243 (2017). [DOI: 10.1016/j.jmoldx.2016.10.006](https://doi.org/10.1016/j.jmoldx.2016.10.006)

## License

See repository license file.

## Citation

If you use BcellExTRECT in your research, please cite this repository and the relevant references above.
