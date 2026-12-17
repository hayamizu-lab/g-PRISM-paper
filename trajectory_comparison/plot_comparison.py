"""Draw trajectory-comparison figures from the shared HDF5 file.

Kinetics plots use log2 expression on the vertical axis, never z-scores.
The top row is one comparison method. The bottom row is g-PRISM PC1 on the
same cells and the same three genes.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import h5py
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.axes import Axes  # noqa: E402

from gprism.core.tab1.pc1_direction import infer_pc1_flip  # noqa: E402
from gprism.core.tab1.pc2_direction import infer_pc2_flip  # noqa: E402
from gprism.io.export.write_tab2 import adjust_datapoint_style  # noqa: E402

MARKER_GENES: tuple[str, ...] = ("TUBB1", "NFE2", "HMGA1")
# Same day colors as dimensionality_reduction/dimred_plots.py.
DAY_COLORS: dict[str, str] = {
    "Day0": "#0000FF",
    "Day2": "#008000",
    "Day3": "#FF0000",
}
# Standard g-PRISM kinetics export panel is 3.5 inches square (write_tab2.py).
KINETICS_PANEL_IN: float = 3.5
KINETICS_DPI: int = 150
# Panel geometry matching dimensionality_reduction/imMKCL_tsne_umap (dimred_plots.py / sc_pca_plots.py).
EMBEDDING_PANEL_WIDTH_IN: float = 4.5
EMBEDDING_PANEL_HEIGHT_IN: float = 4.0
EMBEDDING_DPI: int = 300
EMBEDDING_POINT_SIZE: float = 2.0
AXIS_LABEL_FONTSIZE: float = 8.0
Y_LABEL: str = "Expression value (Preprocessed)"
PC1_X_LABEL: str = "Maturation Trajectory (PC1)"


def _decode(values: np.ndarray) -> list[str]:
    """Decode an HDF5 byte-string dataset to Python strings."""
    decoded: list[str] = []
    for value in values:
        if isinstance(value, bytes):
            decoded.append(value.decode("utf-8"))
        else:
            decoded.append(str(value))
    return decoded


def load_shared(path: Path) -> dict[str, np.ndarray | list[str]]:
    """Load cell ids, days, PC1, PC scores, and gene names from the HDF5 file.

    Parameters
    ----------
    path : Path
        Path written by ``export_imMKCL_for_comparison.py``.

    Returns
    -------
    dict
        Arrays needed by the plotting commands. Expression is not loaded.
    """
    with h5py.File(path, "r") as handle:
        return {
            "cell_id": _decode(handle["cell_id"][:]),
            "gene_symbol": _decode(handle["gene_symbol"][:]),
            "day": _decode(handle["day"][:]),
            "pc1": np.asarray(handle["pc1"][:], dtype=np.float64),
            "pc_scores": np.asarray(handle["pc_scores"][:], dtype=np.float64),
        }


def expression_columns(path: Path, genes: tuple[str, ...]) -> dict[str, np.ndarray]:
    """Read selected gene columns from the cells-by-genes expression dataset.

    Parameters
    ----------
    path : Path
        Comparison HDF5 path.
    genes : tuple of str
        Gene symbols, matched case-sensitively.

    Returns
    -------
    dict of str to np.ndarray
        log2 expression for each requested gene, shape (n_cells,).
    """
    with h5py.File(path, "r") as handle:
        symbols = _decode(handle["gene_symbol"][:])
        index = {symbol: position for position, symbol in enumerate(symbols)}
        missing = [gene for gene in genes if gene not in index]
        if missing:
            raise ValueError(f"Genes not in the matrix: {', '.join(missing)}")
        # One column slice per gene keeps the read to three columns.
        values = {
            gene: np.asarray(handle["expression"][:, index[gene]], dtype=np.float64)
            for gene in genes
        }
    return values


def _align_pseudotime(cell_ids: list[str], table: pd.DataFrame, column: str) -> np.ndarray:
    """Return pseudotime in HDF5 cell order. Missing cells stay NaN."""
    if "cell_id" not in table.columns or column not in table.columns:
        raise ValueError(f"Pseudotime CSV must contain cell_id and {column}.")
    indexed = table.drop_duplicates("cell_id").set_index("cell_id")[column]
    aligned = indexed.reindex(cell_ids)
    return np.asarray(aligned, dtype=np.float64)


def plot_kinetics(
    h5_path: Path,
    pseudotime_csv: Path,
    output_path: Path,
    method_name: str,
    pseudotime_column: str,
) -> None:
    """Plot three marker genes against one pseudotime and against PC1.

    Parameters
    ----------
    h5_path : Path
        Shared comparison HDF5.
    pseudotime_csv : Path
        CSV with ``cell_id`` and one pseudotime column.
    output_path : Path
        PNG path to write.
    method_name : str
        Label for the top-row horizontal axis.
    pseudotime_column : str
        Column name in ``pseudotime_csv``.
    """
    shared = load_shared(h5_path)
    cell_ids = shared["cell_id"]
    assert isinstance(cell_ids, list)
    expression = expression_columns(h5_path, MARKER_GENES)
    table = pd.read_csv(pseudotime_csv)
    pseudotime = _align_pseudotime(cell_ids, table, pseudotime_column)
    pc1 = shared["pc1"]
    assert isinstance(pc1, np.ndarray)
    finite = np.isfinite(pseudotime)
    if int(finite.sum()) == 0:
        raise ValueError(f"No finite values in {pseudotime_column}.")

    figure, axes = plt.subplots(
        2,
        3,
        figsize=(KINETICS_PANEL_IN * 3, KINETICS_PANEL_IN * 2),
        squeeze=False,
    )
    rows = ((method_name, pseudotime), (PC1_X_LABEL, pc1))
    for row, (x_name, x_values) in enumerate(rows):
        for column, gene in enumerate(MARKER_GENES):
            _draw_kinetics_panel(
                axes[row, column],
                x_values,
                expression[gene],
                gene=gene,
                x_label=x_name,
            )
    figure.tight_layout(pad=1.2)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(output_path, dpi=KINETICS_DPI)
    plt.close(figure)
    print(f"Wrote {output_path} ({method_name}: {int(finite.sum())} cells with pseudotime)")


def _draw_kinetics_panel(
    axis: Axes,
    x_values: np.ndarray,
    y_values: np.ndarray,
    *,
    gene: str,
    x_label: str,
) -> None:
    """Draw one individual-gene scatter without a fitted curve."""
    mask = np.isfinite(x_values) & np.isfinite(y_values)
    marker_size, alpha = adjust_datapoint_style(int(mask.sum()))
    axis.plot(
        x_values[mask],
        y_values[mask],
        "o",
        ms=marker_size,
        alpha=alpha,
        color="lightblue",
        mew=0,
    )
    axis.set_title(gene, fontsize=8, color="black", fontweight="bold", loc="left", pad=12)
    axis.set_xlabel(x_label, fontsize=6)
    axis.set_ylabel(Y_LABEL, fontsize=6)
    axis.tick_params(labelsize=6)


def _oriented_coordinates(
    h5_path: Path,
    x_values: np.ndarray,
    y_values: np.ndarray,
    *,
    flip_x: str,
    flip_y: str,
) -> tuple[np.ndarray, np.ndarray, bool, bool]:
    """Apply display-only axis flips. Pseudotime is not involved."""
    negate_x = False
    negate_y = False
    if flip_x == "immature-left":
        markers = expression_columns(h5_path, ("HMGA1", "TUBB1"))
        finite = np.isfinite(x_values)
        negate_x = infer_pc1_flip(
            x_values[finite],
            markers["HMGA1"][finite],
            markers["TUBB1"][finite],
        )
    elif flip_x != "none":
        raise ValueError("flip_x must be 'none' or 'immature-left'.")
    if flip_y == "pc2-density":
        finite = np.isfinite(y_values)
        negate_y = infer_pc2_flip(y_values[finite])
    elif flip_y != "none":
        raise ValueError("flip_y must be 'none' or 'pc2-density'.")
    if negate_x:
        x_values = -x_values
    if negate_y:
        y_values = -y_values
    return x_values, y_values, negate_x, negate_y


def plot_embedding(
    h5_path: Path,
    coords_csv: Path,
    output_path: Path,
    x_column: str,
    y_column: str,
    x_label: str,
    y_label: str,
    color: str,
    curve_csvs: list[Path],
    title: str,
    flip_x: str,
    flip_y: str,
) -> None:
    """Plot a 2D embedding colored by day or by pseudotime, with an optional curve.

    Parameters
    ----------
    h5_path : Path
        Shared comparison HDF5, used for cell order and day labels.
    coords_csv : Path
        CSV with ``cell_id`` plus the two coordinate columns. A pseudotime
        column of that name is required when ``color`` is ``pseudotime``.
    output_path : Path
        PNG path to write.
    x_column, y_column : str
        Coordinate columns in the CSV. These names are not the axis labels.
    x_label, y_label : str
        Axis labels drawn on the figure.
    color : str
        ``day`` or ``pseudotime``.
    curve_csvs : list of Path
        Optional CSVs with the same x and y column names, in curve order.
    title : str
        Figure title.
    flip_x, flip_y : str
        Display-only orientation. ``immature-left`` negates x when immature
        cells would otherwise sit on the right. ``pc2-density`` negates y
        when the dense side of that axis sits on top.
    """
    shared = load_shared(h5_path)
    cell_ids = shared["cell_id"]
    days = shared["day"]
    assert isinstance(cell_ids, list)
    assert isinstance(days, list)
    table = pd.read_csv(coords_csv).drop_duplicates("cell_id").set_index("cell_id")
    table = table.reindex(cell_ids)
    x_values = np.asarray(table[x_column], dtype=np.float64)
    y_values = np.asarray(table[y_column], dtype=np.float64)
    x_values, y_values, negate_x, negate_y = _oriented_coordinates(
        h5_path,
        x_values,
        y_values,
        flip_x=flip_x,
        flip_y=flip_y,
    )

    figure, axis = plt.subplots(figsize=(EMBEDDING_PANEL_WIDTH_IN, EMBEDDING_PANEL_HEIGHT_IN))
    if color == "day":
        for day in ("Day0", "Day2", "Day3"):
            mask = np.array([label == day for label in days]) & np.isfinite(x_values)
            axis.scatter(
                x_values[mask],
                y_values[mask],
                s=EMBEDDING_POINT_SIZE,
                c=DAY_COLORS[day],
                label=day,
                linewidths=0,
            )
        axis.legend(
            loc="best",
            markerscale=4.0,
            frameon=True,
            framealpha=0.9,
            fontsize=7,
        )
    elif color == "pseudotime":
        color_values = np.asarray(table["pseudotime"], dtype=np.float64)
        mask = np.isfinite(x_values) & np.isfinite(color_values)
        order = np.argsort(color_values[mask])
        points = axis.scatter(
            x_values[mask][order],
            y_values[mask][order],
            s=EMBEDDING_POINT_SIZE,
            c=color_values[mask][order],
            cmap="viridis",
            linewidths=0,
        )
        figure.colorbar(points, ax=axis, fraction=0.046, pad=0.04)
    else:
        raise ValueError("color must be 'day' or 'pseudotime'.")

    for curve_csv in curve_csvs:
        curve = pd.read_csv(curve_csv)
        curve_x = np.asarray(curve[x_column], dtype=np.float64)
        curve_y = np.asarray(curve[y_column], dtype=np.float64)
        if negate_x:
            curve_x = -curve_x
        if negate_y:
            curve_y = -curve_y
        axis.plot(curve_x, curve_y, color="black", linewidth=1.5)
    axis.set_xlabel(x_label, fontsize=AXIS_LABEL_FONTSIZE)
    axis.set_ylabel(y_label, fontsize=AXIS_LABEL_FONTSIZE)
    axis.set_title(title)
    figure.tight_layout()
    output_path.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(output_path, dpi=EMBEDDING_DPI)
    plt.close(figure)
    print(f"Wrote {output_path} (display_flip_x={negate_x}, display_flip_y={negate_y})")


def _add_h5_argument(parser: argparse.ArgumentParser) -> None:
    """Add the shared HDF5 argument with its default path."""
    parser.add_argument(
        "--h5",
        type=Path,
        default=Path(__file__).resolve().parent / "data" / "imMKCL_comparison.h5",
        help="Shared comparison HDF5.",
    )


def parse_args() -> argparse.Namespace:
    """Parse the kinetics or embedding subcommand."""
    parser = argparse.ArgumentParser(description=__doc__)
    subcommands = parser.add_subparsers(dest="command", required=True)

    kinetics = subcommands.add_parser("kinetics", help="Marker genes vs pseudotime and PC1.")
    _add_h5_argument(kinetics)
    kinetics.add_argument("--pseudotime", type=Path, required=True)
    kinetics.add_argument("--output", type=Path, required=True)
    kinetics.add_argument("--method-name", type=str, required=True)
    kinetics.add_argument("--pseudotime-column", type=str, default="pseudotime")

    embedding = subcommands.add_parser("embedding", help="2D embedding with optional curve.")
    _add_h5_argument(embedding)
    embedding.add_argument("--coords", type=Path, required=True)
    embedding.add_argument("--output", type=Path, required=True)
    embedding.add_argument("--x-column", type=str, required=True)
    embedding.add_argument("--y-column", type=str, required=True)
    embedding.add_argument("--x-label", type=str, required=True)
    embedding.add_argument("--y-label", type=str, required=True)
    embedding.add_argument("--color", choices=("day", "pseudotime"), required=True)
    embedding.add_argument("--curve", type=Path, action="append", default=[])
    embedding.add_argument("--title", type=str, default="Sampling Day")
    embedding.add_argument("--flip-x", choices=("none", "immature-left"), default="none")
    embedding.add_argument("--flip-y", choices=("none", "pc2-density"), default="none")
    return parser.parse_args()


def main() -> None:
    """Dispatch the selected plotting command."""
    args = parse_args()
    h5_path = args.h5.expanduser().resolve()
    if args.command == "kinetics":
        plot_kinetics(
            h5_path,
            args.pseudotime.expanduser().resolve(),
            args.output.expanduser().resolve(),
            args.method_name,
            args.pseudotime_column,
        )
        return
    plot_embedding(
        h5_path,
        args.coords.expanduser().resolve(),
        args.output.expanduser().resolve(),
        args.x_column,
        args.y_column,
        args.x_label,
        args.y_label,
        args.color,
        [path.expanduser().resolve() for path in args.curve],
        args.title,
        args.flip_x,
        args.flip_y,
    )


if __name__ == "__main__":
    main()
