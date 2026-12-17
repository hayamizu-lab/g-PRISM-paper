"""Export the shared imMKCL matrix used by the trajectory comparison.

The pickle is already size-factor scaled and log2(x+1)-transformed. This
script does not repeat those steps. It stores that matrix, day labels, the
g-PRISM PC1 pseudotime, and the PC1-PC2 scores of the same PCA. Principal
curve fitting uses those scores and must not scale them again.
"""

from __future__ import annotations

import argparse
import re
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

from gprism.core.tab1.pc1_direction import infer_pc1_flip
from gprism.core.tab1.pca import run_pca
from gprism.io.data_loader import load_count_matrix

EXPECTED_N_CELLS: int = 15298
EXPECTED_N_GENES: int = 15917
# scanpy PCA on this pickle explains about 28.7% on PC1. sklearn's two-component
# PCA on the same z-scored matrix should land in the same neighborhood.
PC1_VARIANCE_TARGET: float = 0.287
PC1_VARIANCE_TOLERANCE: float = 0.015
# log2(x+1) after size-factor scaling stays well below this. A larger max
# means the pickle is still on the raw-count scale.
LOG2_VALUE_MAX: float = 50.0
MARKER_GENES: tuple[str, ...] = ("HMGA1", "NFE2", "TUBB1")
_DAY_RE = re.compile(r"^(Day0|Day2|Day3)_")


def _gene_column(columns: pd.Index, matrix: np.ndarray, gene: str) -> np.ndarray:
    """Return one gene column, or raise if the name is missing or duplicated."""
    hits = np.flatnonzero(columns == gene)
    if hits.size != 1:
        raise ValueError(f"{gene} matched {hits.size} columns; expected exactly one.")
    return np.asarray(matrix[:, int(hits[0])], dtype=np.float64)


def _day_labels(cell_ids: list[str]) -> list[str]:
    """Read Day0 / Day2 / Day3 from the cell-id prefix."""
    labels: list[str] = []
    bad: list[str] = []
    for cell_id in cell_ids:
        match = _DAY_RE.match(cell_id)
        if match is None:
            bad.append(cell_id)
        else:
            labels.append(match.group(1))
    if bad:
        preview = ", ".join(bad[:5])
        raise ValueError(
            f"{len(bad)} cell ids do not start with Day0_, Day2_, or Day3_. Examples: {preview}"
        )
    return labels


def _check_matrix(matrix: np.ndarray) -> float:
    """Check shape, finiteness, and the log2 scale. Return the maximum value."""
    n_cells, n_genes = matrix.shape
    if n_cells != EXPECTED_N_CELLS or n_genes != EXPECTED_N_GENES:
        raise ValueError(
            f"Expected shape ({EXPECTED_N_CELLS}, {EXPECTED_N_GENES}), got ({n_cells}, {n_genes})."
        )
    if not np.isfinite(matrix).all():
        raise ValueError("Expression matrix contains NaN or Inf.")
    value_max = float(np.max(matrix))
    if value_max > LOG2_VALUE_MAX:
        raise ValueError(
            f"Maximum expression is {value_max:.4g}, above {LOG2_VALUE_MAX}. "
            "The matrix does not look like log2(x+1)."
        )
    return value_max


def export_comparison_h5(input_path: Path, output_path: Path) -> None:
    """Load the pickle, run PCA, and write one HDF5 file.

    Parameters
    ----------
    input_path : Path
        Cells-by-genes pickle of log2 expression.
    output_path : Path
        Destination HDF5 path. Parent directories are created.
    """
    frame = load_count_matrix(input_path)
    matrix = frame.to_numpy(dtype=np.float32, copy=False)
    value_max = _check_matrix(matrix)
    columns = frame.columns
    cell_ids = [str(cell) for cell in frame.index]
    days = _day_labels(cell_ids)
    for gene in MARKER_GENES:
        _gene_column(columns, matrix, gene)

    scores, variance_ratio = run_pca(matrix, centering=True, scaling=True, n_components=2)
    pc1 = np.asarray(scores[:, 0], dtype=np.float64)
    pc2 = np.asarray(scores[:, 1], dtype=np.float64)
    hmga1 = _gene_column(columns, matrix, "HMGA1")
    tubb1 = _gene_column(columns, matrix, "TUBB1")
    flip_pc1 = infer_pc1_flip(pc1, hmga1, tubb1)
    if flip_pc1:
        pc1 = -pc1
    pc1_ratio = float(variance_ratio[0])
    if abs(pc1_ratio - PC1_VARIANCE_TARGET) > PC1_VARIANCE_TOLERANCE:
        raise ValueError(
            f"PC1 variance ratio is {pc1_ratio:.4f}, not near "
            f"{PC1_VARIANCE_TARGET:.3f}. This is not the RECODE log2 matrix "
            "used for g-PRISM PC1."
        )

    output_path.parent.mkdir(parents=True, exist_ok=True)
    with h5py.File(output_path, "w") as handle:
        handle.create_dataset("expression", data=np.asarray(matrix, dtype=np.float32))
        handle.create_dataset("cell_id", data=np.array(cell_ids, dtype="S64"))
        handle.create_dataset("gene_symbol", data=np.array(list(columns), dtype="S64"))
        handle.create_dataset("day", data=np.array(days, dtype="S8"))
        handle.create_dataset("pc1", data=pc1)
        # Column 0 is the oriented PC1. These scores are not z-scored again.
        handle.create_dataset("pc_scores", data=np.column_stack([pc1, pc2]))
        handle.create_dataset("variance_ratio", data=np.asarray(variance_ratio, dtype=np.float64))
        handle.attrs["source_pickle"] = str(input_path)
        handle.attrs["n_cells"] = EXPECTED_N_CELLS
        handle.attrs["n_genes"] = EXPECTED_N_GENES
        handle.attrs["expression_max"] = value_max
        handle.attrs["pc1_flipped"] = bool(flip_pc1)
        handle.attrs["pc1_variance_ratio"] = pc1_ratio
        handle.attrs["pc2_variance_ratio"] = float(variance_ratio[1])
        handle.attrs["pca"] = "gprism.core.tab1.pca.run_pca"
        handle.attrs["scaling"] = "gene-wise mean 0 variance 1 before PCA only"

    print(f"Wrote {output_path}")
    print(f"  shape: {EXPECTED_N_CELLS} x {EXPECTED_N_GENES}")
    print(f"  expression max: {value_max:.4f}")
    print(f"  variance: PC1 {100 * pc1_ratio:.2f}%, PC2 {100 * float(variance_ratio[1]):.2f}%")
    print(f"  PC1 flipped: {flip_pc1}")
    print(
        "  days: " + ", ".join(f"{label}={days.count(label)}" for label in ("Day0", "Day2", "Day3"))
    )


def parse_args() -> argparse.Namespace:
    """Parse command-line arguments."""
    repository_root = Path(__file__).resolve().parents[1]
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--input",
        type=Path,
        default=repository_root / "data/hiPSC-imMKCL/04_recode_external_sfscaling_log2.pickle",
        help="Cells x genes log2 pickle.",
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=Path(__file__).resolve().parent / "data" / "imMKCL_comparison.h5",
        help="HDF5 path to write.",
    )
    return parser.parse_args()


def main() -> None:
    """Export the comparison HDF5."""
    args = parse_args()
    export_comparison_h5(args.input.expanduser().resolve(), args.output.expanduser().resolve())


if __name__ == "__main__":
    main()
