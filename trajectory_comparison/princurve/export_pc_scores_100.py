"""Write g-PRISM PC1-PC100 scores for the 100-dimensional principal curve.

The shared comparison HDF5 stores only PC1 and PC2. This script repeats
``run_pca`` with 100 components on that same log2 matrix. Gene-wise mean 0
and variance 1 happen inside ``run_pca``. The 100 scores are not scaled again.
PC1 and PC2 signs are aligned to the stored two-component scores.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import h5py
import numpy as np

from gprism.core.tab1.pca import run_pca

N_COMPONENTS: int = 100


def export_pc_scores_100(h5_path: Path, output_path: Path) -> None:
    """Compute 100 principal-component scores and write them as CSV.

    Parameters
    ----------
    h5_path : Path
        Shared comparison HDF5. Its expression matrix and two-component
        scores are the reference.
    output_path : Path
        CSV with ``cell_id`` and ``PC1`` through ``PC100``.
    """
    with h5py.File(h5_path, "r") as handle:
        expression = np.asarray(handle["expression"][:], dtype=np.float64)
        stored = np.asarray(handle["pc_scores"][:], dtype=np.float64)
        cell_ids = [
            item.decode("ascii") if isinstance(item, bytes) else str(item)
            for item in handle["cell_id"][:]
        ]
        n_cells = int(handle.attrs["n_cells"])
        n_genes = int(handle.attrs["n_genes"])
    if expression.shape == (n_genes, n_cells):
        expression = expression.T
    if expression.shape != (n_cells, n_genes):
        raise ValueError(
            f"Expression shape {expression.shape} does not match {(n_cells, n_genes)}."
        )
    if stored.shape == (2, n_cells):
        stored = stored.T
    if stored.shape != (n_cells, 2):
        raise ValueError(f"Stored PC scores have shape {stored.shape}, expected {(n_cells, 2)}.")
    if len(cell_ids) != n_cells:
        raise ValueError("cell_id length does not match n_cells.")

    scores, variance_ratio = run_pca(
        expression, centering=True, scaling=True, n_components=N_COMPONENTS
    )
    scores = np.asarray(scores, dtype=np.float64)
    sign_flips = [False, False]
    for component in range(2):
        if float(np.dot(scores[:, component], stored[:, component])) < 0.0:
            scores[:, component] *= -1.0
            sign_flips[component] = True
    difference = np.max(np.abs(scores[:, :2] - stored))
    scale = np.max(np.abs(stored))
    relative = difference / scale
    # GUARD: a large gap means these are not the stored PC1-PC2 axes.
    if relative > 1e-3:
        raise ValueError(
            f"PC1-PC2 differ from the stored scores by relative {relative:.3g} "
            f"(max abs {difference:.3g})."
        )

    output_path.parent.mkdir(parents=True, exist_ok=True)
    header = ["cell_id", *[f"PC{index}" for index in range(1, N_COMPONENTS + 1)]]
    with output_path.open("w", encoding="utf-8") as handle:
        handle.write(",".join(header) + "\n")
        for row in range(n_cells):
            values = ",".join(f"{scores[row, component]:.10g}" for component in range(N_COMPONENTS))
            handle.write(f"{cell_ids[row]},{values}\n")
    variance_path = output_path.with_name("variance_ratio_100.csv")
    variance_lines = ["component,variance_ratio"]
    variance_lines.extend(
        f"PC{index},{float(variance_ratio[index - 1]):.10g}" for index in range(1, N_COMPONENTS + 1)
    )
    variance_path.write_text("\n".join(variance_lines) + "\n", encoding="utf-8")
    alignment_lines = [
        f"PC1 sign flipped to match stored scores: {sign_flips[0]}",
        f"PC2 sign flipped to match stored scores: {sign_flips[1]}",
        f"PC1-PC2 max abs difference: {difference:.6g}",
        f"PC1-PC2 relative difference: {relative:.6g}",
        "variance PC1-PC3: "
        + ", ".join(f"{100 * float(variance_ratio[index]):.3f}%" for index in range(3)),
    ]
    output_path.with_name("pca_alignment.txt").write_text(
        "\n".join(alignment_lines) + "\n", encoding="utf-8"
    )
    print(f"Wrote {output_path}")
    for line in alignment_lines:
        print(f"  {line}")


def parse_args() -> argparse.Namespace:
    """Parse command-line arguments."""
    comparison_dir = Path(__file__).resolve().parents[1]
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--h5",
        type=Path,
        default=comparison_dir / "data" / "imMKCL_comparison.h5",
        help="Shared comparison HDF5.",
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=comparison_dir / "output" / "princurve100d" / "pc_scores_100.csv",
        help="CSV of PC1-PC100 scores.",
    )
    return parser.parse_args()


def main() -> None:
    """Export the 100-component scores."""
    args = parse_args()
    export_pc_scores_100(args.h5.expanduser().resolve(), args.output.expanduser().resolve())


if __name__ == "__main__":
    main()
