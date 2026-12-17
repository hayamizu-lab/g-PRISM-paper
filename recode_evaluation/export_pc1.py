"""Export oriented PC1 coordinates from a preprocessed cells-by-genes pickle.

The pickle must already be size-factor scaled and log2(x+1)-transformed.
This script does not repeat those steps. It runs g-PRISM PCA (gene-wise
mean 0 and variance 1, two components) and orients PC1 with ``infer_pc1_flip``.

The CSV row order matches ``load_count_matrix``, which is what
``g-prism-batch`` uses for the expression matrix.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from gprism.core.tab1.pc1_direction import infer_pc1_flip
from gprism.core.tab1.pca import run_pca
from gprism.io.data_loader import load_count_matrix
from gprism.io.export.write_tab1 import write_pc1_csv


def expression_of(columns: pd.Index, matrix: np.ndarray, gene: str) -> np.ndarray:
    """Return the expression column for one gene name.

    Parameters
    ----------
    columns : pandas.Index
        Gene names, in matrix column order.
    matrix : np.ndarray
        Expression matrix, shape (n_cells, n_genes).
    gene : str
        Gene name. Matching is case-sensitive.

    Returns
    -------
    np.ndarray
        Expression values, shape (n_cells,).

    Raises
    ------
    ValueError
        If the gene is missing or appears more than once.
    """
    hits = np.flatnonzero(columns == gene)
    if hits.size != 1:
        raise ValueError(
            f"Gene {gene!r} matched {hits.size} columns (expected exactly 1). "
            "Matching is case-sensitive."
        )
    return np.asarray(matrix[:, int(hits[0])], dtype=np.float64)


def parse_args() -> argparse.Namespace:
    """Parse CLI arguments."""
    parser = argparse.ArgumentParser(
        description=(
            "PCA of a size-factor-scaled, log2(x+1) pickle and export of oriented PC1 coordinates CSV."
        )
    )
    parser.add_argument("--input", type=str, required=True, help="Cells x genes pickle.")
    parser.add_argument(
        "--output",
        type=str,
        required=True,
        help="Destination CSV (columns: cell_label, PC1).",
    )
    parser.add_argument(
        "--immaturity-gene",
        type=str,
        default="HMGA1",
        help="Immaturity marker used only to orient PC1 (default: HMGA1).",
    )
    parser.add_argument(
        "--maturity-gene",
        type=str,
        default="TUBB1",
        help="Maturity marker used only to orient PC1 (default: TUBB1).",
    )
    return parser.parse_args()


def main() -> int:
    """Load the pickle, run PCA, and write the oriented PC1 CSV."""
    args = parse_args()
    input_path = Path(args.input).expanduser().resolve()
    output_path = Path(args.output).expanduser().resolve()
    output_path.parent.mkdir(parents=True, exist_ok=True)

    print(f"[1/3] Loading {input_path}", flush=True)
    frame = load_count_matrix(input_path)
    matrix = frame.to_numpy(dtype=np.float32, copy=False)
    columns = frame.columns
    cell_ids = [str(cell) for cell in frame.index]
    print(f"      shape: n_cells={matrix.shape[0]}, n_genes={matrix.shape[1]}", flush=True)

    print("[2/3] Gene-wise z-score, then PCA (2 components)", flush=True)
    scores, variance_ratio = run_pca(matrix, centering=True, scaling=True, n_components=2)
    pc1 = np.asarray(scores[:, 0], dtype=np.float64)
    imm = expression_of(columns, matrix, args.immaturity_gene)
    mat = expression_of(columns, matrix, args.maturity_gene)
    flip_pc1 = infer_pc1_flip(pc1, imm, mat)
    if flip_pc1:
        pc1 = -pc1
    pc1_pct = float(variance_ratio[0]) * 100.0
    pc2_pct = float(variance_ratio[1]) * 100.0
    print(
        f"      variance explained: PC1 {pc1_pct:.1f}%, PC2 {pc2_pct:.1f}%",
        flush=True,
    )
    print(f"      PC1 flipped: {flip_pc1}", flush=True)
    print(f"      PC1 range: [{pc1.min():.4f}, {pc1.max():.4f}]", flush=True)

    print(f"[3/3] Writing {output_path}", flush=True)
    write_pc1_csv(pc1, cell_ids, output_path)
    log_path = output_path.with_suffix(".log.txt")
    log_path.write_text(
        "\n".join(
            [
                f"input: {args.input}",
                "pca: gprism.core.tab1.pca.run_pca",
                "centering: True",
                "scaling: True",
                "n_components: 2",
                f"variance_ratio_pc1: {float(variance_ratio[0]):.8f}",
                f"variance_ratio_pc2: {float(variance_ratio[1]):.8f}",
                f"pc1_immaturity_gene: {args.immaturity_gene}",
                f"pc1_maturity_gene: {args.maturity_gene}",
                f"pc1_flipped: {flip_pc1}",
                f"n_cells: {matrix.shape[0]}",
                f"n_genes: {matrix.shape[1]}",
                f"csv: {args.output}",
                "",
            ]
        ),
        encoding="utf-8",
    )
    print(f"      wrote {log_path}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
