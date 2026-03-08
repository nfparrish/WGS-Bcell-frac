#!/usr/bin/env python3
"""
BcellExTRECT: B Cell Fraction Estimation from Whole-Genome Sequencing

Estimates the fraction of B cells in a sample from WGS read depth at the
IGH locus on chromosome 14. In mature B cells, V(D)J recombination deletes
the D gene cluster (IGHD7-27 through IGHD1-1), producing a characteristic
read depth loss proportional to the B cell fraction.

Based on the principle from:
  - Nell et al., Mol Immunol 2022 (BCR ddPCR quantification)
  - Ptashkin et al., Nature 2021 (TcellExTRECT)

Usage:
    python bcell_extect.py --bam <input.bam> --out <output_dir> [options]
"""

import argparse
import logging
import os
import subprocess
import sys
from pathlib import Path

import numpy as np

logger = logging.getLogger("BcellExTRECT")

# ---------------------------------------------------------------------------
# Default IGH region definitions (GRCh38 / hg38)
# ---------------------------------------------------------------------------
DEFAULT_SEGMENTS = {
    "all":                {"chrom": "chr14", "start": 105550000, "end": 106100000},
    "focal":              {"chrom": "chr14", "start": 105862000, "end": 105920000},
}

# External control region on chr14, far from any antigen receptor locus
# Used for depth normalization; unaffected by VDJ/CSR at IGH
DEFAULT_CONTROL_REGION = {"chrom": "chr14", "start": 80000000, "end": 80500000}

# ---------------------------------------------------------------------------
# Helper: detect chr prefix
# ---------------------------------------------------------------------------

def detect_chr_prefix(bam_path: str) -> bool:
    """Return True if BAM uses 'chr14', False if '14'."""
    cmd = ["samtools", "idxstats", bam_path]
    result = subprocess.run(cmd, capture_output=True, text=True, check=True)
    for line in result.stdout.strip().split("\n"):
        fields = line.split("\t")
        if fields[0] in ("chr14", "14"):
            return fields[0] == "chr14"
    raise RuntimeError("Cannot find chromosome 14 in BAM index")

# ---------------------------------------------------------------------------
# Step 1: Extract per-base depth
# ---------------------------------------------------------------------------

def extract_depth(bam_path: str, chrom: str, start: int, end: int,
                  min_mapq: int = 20, min_baseq: int = 20) -> np.ndarray:
    """
    Extract per-base read depth using samtools depth.
    Returns array of shape (N, 2) with columns [position, depth].
    """
    region = f"{chrom}:{start}-{end}"
    cmd = [
        "samtools", "depth",
        "-q", str(min_baseq),
        "-Q", str(min_mapq),
        "-r", region,
        "-a",  # output all positions (including zero depth)
        bam_path,
    ]
    logger.info(f"Extracting depth: {region}")
    result = subprocess.run(cmd, capture_output=True, text=True, check=True)

    positions = []
    depths = []
    for line in result.stdout.strip().split("\n"):
        if not line:
            continue
        fields = line.split("\t")
        positions.append(int(fields[1]))
        depths.append(int(fields[2]))

    if not positions:
        logger.warning(f"No depth data returned for {region}")
        return np.empty((0, 2))

    return np.column_stack([np.array(positions), np.array(depths)])


# ---------------------------------------------------------------------------
# Step 2: Compute windowed depth
# ---------------------------------------------------------------------------

def windowed_depth(depth_array: np.ndarray, window_size: int = 1000,
                   step_size: int = 500) -> np.ndarray:
    """
    Compute sliding-window mean depth.
    Returns array of shape (M, 2) with columns [window_center, mean_depth].
    """
    if depth_array.shape[0] == 0:
        return np.empty((0, 2))

    positions = depth_array[:, 0]
    depths = depth_array[:, 1]
    min_pos = int(positions.min())
    max_pos = int(positions.max())

    centers = []
    means = []

    for w_start in range(min_pos, max_pos - window_size + 1, step_size):
        w_end = w_start + window_size
        mask = (positions >= w_start) & (positions < w_end)
        if mask.sum() < window_size * 0.5:  # require >=50% coverage
            continue
        centers.append(w_start + window_size // 2)
        means.append(np.mean(depths[mask]))

    return np.column_stack([np.array(centers), np.array(means)])


# ---------------------------------------------------------------------------
# Step 3: Compute log2 ratios
# ---------------------------------------------------------------------------

def compute_log2_ratios(windowed: np.ndarray, median_ctrl: float) -> np.ndarray:
    """
    Compute log2(depth / median_control_depth) for each window.
    Returns array of shape (M, 3): [position, log2ratio, depth].
    """
    positions = windowed[:, 0]
    depths = windowed[:, 1]

    if median_ctrl <= 0:
        raise RuntimeError("Median control depth is zero; cannot normalize")

    # Add pseudocount to avoid log2(0)
    depth_ratio = np.maximum(depths, 0.01) / median_ctrl
    ratios = np.log2(depth_ratio)

    return np.column_stack([positions, ratios, depths])


# ---------------------------------------------------------------------------
# Step 4: Estimate B cell fraction
# ---------------------------------------------------------------------------

def estimate_bcf(log2_data: np.ndarray, segments: dict,
                 ctrl_log2_data: np.ndarray = None) -> dict:
    """
    Estimate B cell fraction from log2 ratios in the focal region.

    BCF = 1 - 2^(median_log2_ratio_in_focal)

    Since the D gene deletion is biallelic in mature B cells, the expected
    depth ratio at the focal region is (1 - BCF), so:
        log2(1 - BCF) = median_log2_ratio
        BCF = 1 - 2^(median_log2_ratio)

    Returns dict with BCF, CI bounds, and diagnostic stats.
    """
    positions = log2_data[:, 0]
    ratios = log2_data[:, 1]

    focal = segments["focal"]
    mask = (positions >= focal["start"]) & (positions < focal["end"])

    if mask.sum() == 0:
        raise RuntimeError("No data in focal region")

    focal_ratios = ratios[mask]
    median_ratio = np.median(focal_ratios)

    # Bootstrap 95% CI
    n_boot = 2000
    boot_bcfs = []
    rng = np.random.default_rng(42)
    for _ in range(n_boot):
        sample = rng.choice(focal_ratios, size=len(focal_ratios), replace=True)
        boot_median = np.median(sample)
        boot_bcf = 1.0 - 2.0 ** boot_median
        boot_bcfs.append(boot_bcf)

    boot_bcfs = np.array(boot_bcfs)
    bcf = 1.0 - 2.0 ** median_ratio
    bcf_lower = np.percentile(boot_bcfs, 2.5)
    bcf_upper = np.percentile(boot_bcfs, 97.5)

    # Clamp to [0, 1]
    bcf = np.clip(bcf, 0.0, 1.0)
    bcf_lower = np.clip(bcf_lower, 0.0, 1.0)
    bcf_upper = np.clip(bcf_upper, 0.0, 1.0)

    # QC: MAD of external control log2 ratios
    ctrl_mad = 0.0
    if ctrl_log2_data is not None and ctrl_log2_data.shape[0] > 0:
        ctrl_ratios = ctrl_log2_data[:, 1]
        ctrl_mad = np.median(np.abs(ctrl_ratios - np.median(ctrl_ratios)))

    return {
        "bcf": bcf,
        "bcf_lower": bcf_lower,
        "bcf_upper": bcf_upper,
        "median_log2_ratio": median_ratio,
        "n_focal_windows": int(mask.sum()),
        "control_mad": ctrl_mad,
    }


# ---------------------------------------------------------------------------
# Step 5: Write output
# ---------------------------------------------------------------------------

def write_results(results: dict, sample_name: str, out_dir: str,
                  median_ctrl_depth: float):
    """Write results to TSV file."""
    os.makedirs(out_dir, exist_ok=True)
    out_path = os.path.join(out_dir, f"{sample_name}_bcf.tsv")
    with open(out_path, "w") as f:
        f.write("sample\tBCF\tBCF_lower_95CI\tBCF_upper_95CI\t"
                "median_log2_ratio\tn_focal_windows\t"
                "control_MAD\tmedian_control_depth\n")
        f.write(f"{sample_name}\t{results['bcf']:.4f}\t"
                f"{results['bcf_lower']:.4f}\t{results['bcf_upper']:.4f}\t"
                f"{results['median_log2_ratio']:.4f}\t"
                f"{results['n_focal_windows']}\t"
                f"{results['control_mad']:.4f}\t"
                f"{median_ctrl_depth:.1f}\n")
    logger.info(f"Results written to {out_path}")
    return out_path


def write_depth_profile(log2_data: np.ndarray, sample_name: str,
                        out_dir: str):
    """Write full depth profile for plotting."""
    os.makedirs(out_dir, exist_ok=True)
    out_path = os.path.join(out_dir, f"{sample_name}_depth_profile.tsv")
    with open(out_path, "w") as f:
        f.write("position\tlog2_ratio\tdepth\n")
        for i in range(log2_data.shape[0]):
            f.write(f"{int(log2_data[i, 0])}\t{log2_data[i, 1]:.4f}\t"
                    f"{log2_data[i, 2]:.1f}\n")
    return out_path


# ---------------------------------------------------------------------------
# Step 6: Plotting
# ---------------------------------------------------------------------------

def plot_depth_profile(log2_data: np.ndarray, segments: dict,
                       results: dict, sample_name: str, out_dir: str):
    """Generate diagnostic depth ratio plot."""
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        import matplotlib.patches as mpatches
    except ImportError:
        logger.warning("matplotlib not installed; skipping plot generation")
        return None

    os.makedirs(out_dir, exist_ok=True)

    positions = log2_data[:, 0]
    ratios = log2_data[:, 1]

    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(14, 8), sharex=True,
                                    gridspec_kw={"height_ratios": [3, 1]})

    # Colour points by region
    colours = np.full(len(positions), "gray", dtype=object)
    focal = segments["focal"]

    mask_focal = (positions >= focal["start"]) & (positions < focal["end"])
    colours[mask_focal] = "#F44336"

    # Top panel: log2 ratios
    ax1.scatter(positions / 1e6, ratios, c=colours, s=2, alpha=0.6, rasterized=True)
    ax1.axhline(0, color="black", linestyle="--", linewidth=0.8,
                label="External control baseline")
    ax1.axhline(results["median_log2_ratio"], color="#F44336",
                linestyle="-", linewidth=1.5, alpha=0.8)

    # Shade focal region
    ax1.axvspan(focal["start"] / 1e6, focal["end"] / 1e6,
                alpha=0.1, color="#F44336", label="Focal (D genes)")

    ax1.set_ylabel("log2(depth / control median)")
    ax1.set_title(f"BcellExTRECT — {sample_name}\n"
                  f"BCF = {results['bcf']:.3f} "
                  f"[{results['bcf_lower']:.3f}, {results['bcf_upper']:.3f}]")
    ax1.legend(loc="upper right", fontsize=8)
    ax1.set_ylim(-2, 1)

    # Bottom panel: raw depth
    depths = log2_data[:, 2]
    ax2.scatter(positions / 1e6, depths, c=colours, s=2, alpha=0.6, rasterized=True)
    ax2.set_ylabel("Read depth")
    ax2.set_xlabel("Chromosome 14 position (Mb)")

    plt.tight_layout()
    plot_path = os.path.join(out_dir, f"{sample_name}_bcf_plot.png")
    fig.savefig(plot_path, dpi=150, bbox_inches="tight")
    plt.close(fig)
    logger.info(f"Plot saved to {plot_path}")
    return plot_path


# ---------------------------------------------------------------------------
# Segment loading
# ---------------------------------------------------------------------------

def load_segments(segment_file: str = None) -> dict:
    """Load segment definitions from TSV or use defaults."""
    if segment_file is None:
        return DEFAULT_SEGMENTS.copy()

    segments = {}
    with open(segment_file) as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split("\t")
            if parts[0] == "segName":  # header
                continue
            segments[parts[0]] = {
                "chrom": parts[1],
                "start": int(parts[2]),
                "end": int(parts[3]),
            }
    return segments


# ---------------------------------------------------------------------------
# Adjust segments for chr prefix
# ---------------------------------------------------------------------------

def adjust_segments_for_chr(segments: dict, has_chr: bool) -> dict:
    """Adjust chromosome names based on BAM convention."""
    adjusted = {}
    for name, seg in segments.items():
        chrom = seg["chrom"]
        if has_chr and not chrom.startswith("chr"):
            chrom = "chr" + chrom
        elif not has_chr and chrom.startswith("chr"):
            chrom = chrom[3:]
        adjusted[name] = {"chrom": chrom, "start": seg["start"], "end": seg["end"]}
    return adjusted


# ---------------------------------------------------------------------------
# Main pipeline
# ---------------------------------------------------------------------------

def run_pipeline(bam_path: str, out_dir: str, sample_name: str = None,
                 segment_file: str = None, window_size: int = 1000,
                 step_size: int = 500, min_mapq: int = 20,
                 min_baseq: int = 20, skip_plot: bool = False,
                 control_region: dict = None):
    """Run the full BcellExTRECT pipeline."""

    if sample_name is None:
        sample_name = Path(bam_path).stem

    # Load segments
    segments = load_segments(segment_file)

    # Detect chr prefix
    has_chr = detect_chr_prefix(bam_path)
    logger.info(f"BAM uses {'chr' if has_chr else 'no chr'} prefix")
    segments = adjust_segments_for_chr(segments, has_chr)

    # Set control region
    if control_region is None:
        control_region = DEFAULT_CONTROL_REGION.copy()
    ctrl_chrom = control_region["chrom"]
    if has_chr and not ctrl_chrom.startswith("chr"):
        ctrl_chrom = "chr" + ctrl_chrom
    elif not has_chr and ctrl_chrom.startswith("chr"):
        ctrl_chrom = ctrl_chrom[3:]
    control_region["chrom"] = ctrl_chrom

    # Step 1a: Extract depth for the IGH region
    all_seg = segments["all"]
    depth_data = extract_depth(bam_path, all_seg["chrom"],
                               all_seg["start"], all_seg["end"],
                               min_mapq=min_mapq, min_baseq=min_baseq)

    if depth_data.shape[0] == 0:
        logger.error("No depth data extracted. Check BAM file and region.")
        return None

    logger.info(f"Extracted {depth_data.shape[0]:,} IGH positions")
    logger.info(f"Mean depth across IGH region: {np.mean(depth_data[:, 1]):.1f}x")

    # Step 1b: Extract depth for external control region
    ctrl_depth_data = extract_depth(bam_path, control_region["chrom"],
                                     control_region["start"],
                                     control_region["end"],
                                     min_mapq=min_mapq,
                                     min_baseq=min_baseq)

    if ctrl_depth_data.shape[0] == 0:
        logger.warning("No control region depth data; using IGH region mean")
        median_ctrl = np.median(depth_data[:, 1])
    else:
        logger.info(f"Extracted {ctrl_depth_data.shape[0]:,} control positions")
        median_ctrl = np.median(ctrl_depth_data[:, 1])

    logger.info(f"Median control depth: {median_ctrl:.1f}x")

    # Step 2: Windowed depth for IGH region
    win_depth = windowed_depth(depth_data, window_size=window_size,
                               step_size=step_size)
    logger.info(f"Computed {win_depth.shape[0]} IGH windows "
                f"(size={window_size}, step={step_size})")

    # Step 2b: Windowed depth for control (for QC)
    ctrl_win_depth = None
    ctrl_log2 = None
    if ctrl_depth_data.shape[0] > 0:
        ctrl_win_depth = windowed_depth(ctrl_depth_data,
                                         window_size=window_size,
                                         step_size=step_size)
        if ctrl_win_depth.shape[0] > 0:
            ctrl_ratio = np.maximum(ctrl_win_depth[:, 1], 0.01) / median_ctrl
            ctrl_log2 = np.column_stack([
                ctrl_win_depth[:, 0],
                np.log2(ctrl_ratio),
                ctrl_win_depth[:, 1]
            ])

    # Step 3: Log2 ratios for IGH
    log2_data = compute_log2_ratios(win_depth, median_ctrl)

    # Step 4: Estimate BCF
    results = estimate_bcf(log2_data, segments, ctrl_log2)

    logger.info(f"=== RESULTS ===")
    logger.info(f"Sample: {sample_name}")
    logger.info(f"B cell fraction (BCF): {results['bcf']:.4f}")
    logger.info(f"95% CI: [{results['bcf_lower']:.4f}, {results['bcf_upper']:.4f}]")
    logger.info(f"Median log2 ratio in focal: {results['median_log2_ratio']:.4f}")
    logger.info(f"Control MAD: {results['control_mad']:.4f}")

    # Step 5: Write outputs
    write_results(results, sample_name, out_dir, median_ctrl)
    profile_path = write_depth_profile(log2_data, sample_name, out_dir)

    # Step 6: Plot
    if not skip_plot:
        plot_depth_profile(log2_data, segments, results, sample_name, out_dir)

    return results


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def main():
    parser = argparse.ArgumentParser(
        description="BcellExTRECT: Estimate B cell fraction from WGS data",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  # Basic usage
  python bcell_extect.py --bam sample.bam --out results/

  # Custom sample name and window size
  python bcell_extect.py --bam sample.bam --out results/ \\
      --sample my_sample --window-size 2000

  # Using custom segment definitions
  python bcell_extect.py --bam sample.bam --out results/ \\
      --segments data/igh_segments_hg38.tsv
""")
    parser.add_argument("--bam", required=True, help="Input BAM file (indexed)")
    parser.add_argument("--out", required=True, help="Output directory")
    parser.add_argument("--sample", default=None,
                        help="Sample name (default: BAM filename)")
    parser.add_argument("--segments", default=None,
                        help="Segment definitions TSV (default: built-in hg38)")
    parser.add_argument("--window-size", type=int, default=1000,
                        help="Window size for depth averaging (bp, default: 1000)")
    parser.add_argument("--step-size", type=int, default=500,
                        help="Step size for sliding windows (bp, default: 500)")
    parser.add_argument("--min-mapq", type=int, default=20,
                        help="Minimum mapping quality (default: 20)")
    parser.add_argument("--min-baseq", type=int, default=20,
                        help="Minimum base quality (default: 20)")
    parser.add_argument("--skip-plot", action="store_true",
                        help="Skip plot generation")
    parser.add_argument("--verbose", "-v", action="store_true",
                        help="Verbose logging")

    args = parser.parse_args()

    logging.basicConfig(
        level=logging.DEBUG if args.verbose else logging.INFO,
        format="%(asctime)s [%(levelname)s] %(message)s",
        datefmt="%Y-%m-%d %H:%M:%S",
    )

    # Validate inputs
    if not os.path.isfile(args.bam):
        logger.error(f"BAM file not found: {args.bam}")
        sys.exit(1)

    # Check for BAM index
    bai1 = args.bam + ".bai"
    bai2 = args.bam.replace(".bam", ".bai")
    if not (os.path.isfile(bai1) or os.path.isfile(bai2)):
        logger.error("BAM index (.bai) not found. Run: samtools index <bam>")
        sys.exit(1)

    # Check samtools
    try:
        subprocess.run(["samtools", "--version"], capture_output=True, check=True)
    except FileNotFoundError:
        logger.error("samtools not found. Please install samtools.")
        sys.exit(1)

    results = run_pipeline(
        bam_path=args.bam,
        out_dir=args.out,
        sample_name=args.sample,
        segment_file=args.segments,
        window_size=args.window_size,
        step_size=args.step_size,
        min_mapq=args.min_mapq,
        min_baseq=args.min_baseq,
        skip_plot=args.skip_plot,
    )

    if results is None:
        sys.exit(1)

    print(f"\nB cell fraction: {results['bcf']:.4f} "
          f"[{results['bcf_lower']:.4f}, {results['bcf_upper']:.4f}]")


if __name__ == "__main__":
    main()
