"""Export Global Dynamics Map outputs for manuscript Figures 3B and 6B.

This script calls the same g-PRISM functions as the desktop application:
preprocessing, PCA and PC1 orientation, quadratic fitting, circular
classification, DynamicsTab drawing (including adjustText labels), and the
CSV / PNG / settings-text exporters. It does not reimplement those
calculations.

Run from this repository root with a Python environment that has g-PRISM-app
(or an equivalent editable install of ``gprism``) available. Default paths
are relative to the repository root; use ``--input`` / ``--output-dir`` to
override them. The large hiPSC-imMKCL ``.h5ad`` matrix is not stored in this
repository; pass ``--input`` to a local ``g-prism-qc-recode-10x`` output.

Headless drawing uses Qt's offscreen platform plugin so a display is not
required.
"""

from __future__ import annotations

import argparse
import os
import random
from dataclasses import dataclass
from pathlib import Path

# Must be set before PySide6 / matplotlib Qt imports.
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import numpy as np
import pandas as pd
from numpy.typing import NDArray
from PySide6.QtWidgets import QApplication

from gprism.configs import DropoutConfig, PreprocessConfig
from gprism.core.tab0.preprocess import run_preprocessing
from gprism.core.tab1.pc1_direction import infer_pc1_flip
from gprism.core.tab1.pca import run_pca
from gprism.core.tab3.circle_metrics import compute_tab3_circle_metrics
from gprism.core.tab3.circle_size import SIZE_METHOD_LABEL_AREA_PROP_RANGE
from gprism.core.tab3.classify_method_b import (
    assign_dynamic_class_method_b,
    compute_iqr_and_distance,
)
from gprism.core.tab3.quadratic_fitting import fit_all_genes_d2
from gprism.gui.widgets.plot_tab3_dynamics import DynamicsTab
from gprism.io.data_loader import load_count_matrix
from gprism.io.export.constants_export import TAB3_EXPORT
from gprism.io.export.write_common_txt import _settings_txt_on_off
from gprism.io.export.write_tab3 import (
    write_global_dynamics_map_png,
    write_tab3_csv,
    write_tab3_settings_and_results_txt,
)

# ---------------------------------------------------------------------------
# Paper settings (Figures 3B and 6B)
# ---------------------------------------------------------------------------

# Figure 3B annotation list (33 genes).
IMMKCL_ANNOTATION_GENES: tuple[str, ...] = (
    "GATA1",
    "GATA2",
    "NFE2",
    "TUBB1",
    "PF4",
    "VWF",
    "ZFPM1",
    "NFE2L2",
    "HMGA1",
    "FLI1",
    "KLF1",
    "ITGA2B",
    "GP1BA",
    "GP9",
    "MYC",
    "BMI1",
    "BCL2L1",
    "PCNA",
    "BUB1B",
    "MCM7",
    "CDC20",
    "CDK4",
    "ISG15",
    "CCL5",
    "RALB",
    "CUX1",
    "STAT1",
    "IFITM3",
    "CDKN2A",
    "CDKN1A",
    "CDKN2B",
    "ZC3HAV1",
    "CITED2",
)

# Figure 6B annotation list (45 genes), matching
# data/hPSC-LV-CM/GSE203375_norm_counts_TPM_markers_validonly.txt.
LVCM_ANNOTATION_GENES: tuple[str, ...] = (
    "SOX2",
    "NANOG",
    "POU5F1",
    "TBXT",
    "MSX1",
    "GATA4",
    "TNNT2",
    "NKX2-5",
    "HMGA1",
    "VRTN",
    "FGF17",
    "SP5",
    "TGFBR2",
    "STAT3",
    "MYL2",
    "MTUS1",
    "TNS1",
    "IRX4",
    "LAMA4",
    "VCAM1",
    "MYH6",
    "SMARCD3",
    "WLS",
    "TBX2",
    "TGFB2",
    "CAB39L",
    "COL2A1",
    "RARB",
    "ZFPM2",
    "DES",
    "PPIC",
    "FZD1",
    "C4A",
    "C4B",
    "CHRM2",
    "HAND2",
    "ANKRD1",
    "SYNPO2L",
    "AHNAK",
    "VSNL1",
    "SPOCK2",
    "MFSD6",
    "OGN",
    "FBLN5",
    "PHLDB2",
)


@dataclass(frozen=True)
class DatasetSpec:
    """Fixed Tab 0 / Tab 1 / Tab 3 settings for one manuscript dataset.

    Attributes
    ----------
    key : str
        CLI value for ``--dataset``.
    folder_name : str
        Subdirectory under ``global_dynamics/``.
    default_input_rel : str
        Default input path relative to the repository root.
    stem : str
        File-name stem used by the GUI Tab 3 exporters.
    data_type : str
        ``scRNA-seq`` or ``Other``, matching GUI settings text.
    expected_shape : tuple of int
        ``(n_cells, n_genes)`` required of the loaded matrix.
    immaturity_marker, maturity_marker : str
        Genes used only to orient PC1.
    expected_pc1_pct, expected_pc2_pct : str
        One-decimal-place percent strings written in the GUI settings text
        (for example ``"28.7"``).
    filter_dropouts : bool
        Tab 3 "Ignore near-zero points".
    dropout_threshold_pct : float
        Near-zero threshold in percent of the per-gene range.
    weak_pct, transient_pct, linear_pct : float
        Method B percentile thresholds.
    lower_pct, upper_pct : int
        Percentile cutoffs for circle size (expression range).
    expr_range_top_pct : float
        Percentage of genes enlarged on the map.
    annotation_genes : tuple of str
        Genes labeled on the map.
    """

    key: str
    folder_name: str
    default_input_rel: str
    stem: str
    data_type: str
    expected_shape: tuple[int, int]
    immaturity_marker: str
    maturity_marker: str
    expected_pc1_pct: str
    expected_pc2_pct: str
    filter_dropouts: bool
    dropout_threshold_pct: float
    weak_pct: float
    transient_pct: float
    linear_pct: float
    lower_pct: int
    upper_pct: int
    expr_range_top_pct: float
    annotation_genes: tuple[str, ...]


DATASETS: dict[str, DatasetSpec] = {
    "immkcl": DatasetSpec(
        key="immkcl",
        folder_name="hiPSC-imMKCL",
        default_input_rel="data/hiPSC-imMKCL/04_qc_recode_10x_denoised.h5ad",
        stem="04_qc_recode_10x_denoised",
        data_type="scRNA-seq",
        expected_shape=(15298, 15917),
        immaturity_marker="HMGA1",
        maturity_marker="TUBB1",
        expected_pc1_pct="28.7",
        expected_pc2_pct="9.8",
        filter_dropouts=True,
        dropout_threshold_pct=1.0,
        weak_pct=75.0,
        transient_pct=90.0,
        linear_pct=10.0,
        lower_pct=5,
        upper_pct=95,
        expr_range_top_pct=4.0,
        annotation_genes=IMMKCL_ANNOTATION_GENES,
    ),
    "lvcm": DatasetSpec(
        key="lvcm",
        folder_name="hPSC-LV-CM",
        default_input_rel="data/hPSC-LV-CM/GSE203375_norm_counts_TPM.csv",
        stem="GSE203375_norm_counts_TPM",
        data_type="Other",
        expected_shape=(50, 16383),
        immaturity_marker="HMGA1",
        maturity_marker="TNNT2",
        expected_pc1_pct="30.8",
        expected_pc2_pct="11.4",
        filter_dropouts=False,
        dropout_threshold_pct=1.0,
        weak_pct=50.0,
        transient_pct=90.0,
        linear_pct=10.0,
        lower_pct=0,
        upper_pct=100,
        expr_range_top_pct=3.0,
        annotation_genes=LVCM_ANNOTATION_GENES,
    ),
}


def repo_root() -> Path:
    """Return the g-PRISM-paper repository root (one level above this file)."""
    return Path(__file__).resolve().parents[1]


def parse_args() -> argparse.Namespace:
    """Parse command-line arguments."""
    parser = argparse.ArgumentParser(
        description=(
            "Run g-PRISM Global Dynamics Map analysis with the manuscript "
            "settings and write CSV, 600 dpi PNG, and settings text."
        )
    )
    parser.add_argument(
        "--dataset",
        choices=("immkcl", "lvcm", "all"),
        default="all",
        help="Which dataset to export (default: all).",
    )
    parser.add_argument(
        "--input",
        type=str,
        default=None,
        help=(
            "Count-matrix path. Allowed only with --dataset immkcl or lvcm. "
            "Default is the repository-relative path for that dataset."
        ),
    )
    parser.add_argument(
        "--output-dir",
        type=str,
        default=None,
        help=(
            "Output directory. For a single dataset this is the destination "
            "folder. For --dataset all this is the parent of hiPSC-imMKCL/ "
            "and hPSC-LV-CM/. Default: global_dynamics/."
        ),
    )
    parser.add_argument(
        "--seed",
        type=int,
        default=0,
        help="Random seed for label placement (default: 0).",
    )
    return parser.parse_args()


def _ensure_qapp() -> QApplication:
    """Return the process-wide QApplication, creating one if needed."""
    app = QApplication.instance()
    if app is None:
        app = QApplication(["export_global_dynamics"])
    return app


def expression_of(
    columns: pd.Index,
    matrix: np.ndarray,
    gene: str,
) -> NDArray[np.float64]:
    """Return one gene's expression column (case-insensitive name match).

    Parameters
    ----------
    columns : pandas.Index
        Gene names in matrix column order.
    matrix : np.ndarray
        Expression matrix, shape (n_cells, n_genes).
    gene : str
        Gene symbol. Matching ignores case, as in the GUI Tab 1 marker lookup.

    Returns
    -------
    np.ndarray
        Expression values, shape (n_cells,).

    Raises
    ------
    ValueError
        If the gene is missing or appears more than once.
    """
    gene_upper = gene.upper()
    hits = [i for i, name in enumerate(columns) if str(name).upper() == gene_upper]
    if len(hits) != 1:
        raise ValueError(
            f"Gene {gene!r} matched {len(hits)} columns (expected exactly 1). "
            "Matching ignores case."
        )
    return np.asarray(matrix[:, hits[0]], dtype=np.float64)


def _preprocess_config() -> PreprocessConfig:
    """Return Tab 0 settings used for both manuscript datasets.

    QC and gene filtering are off. Library-size scaling (median total) and
    log2(x+1) are on. Sampling is off.
    """
    return PreprocessConfig(
        filter_cells=False,
        filter_max_genes=False,
        filter_genes=False,
        filter_mt=False,
        min_genes=200,
        max_genes=8500,
        min_cells=3,
        max_pct_mt=20.0,
        library_size_scaling=True,
        size_factor=None,
        log_transform=True,
        sampling_enabled=False,
        n_cells_sample=2000,
        random_seed=None,
    )


def _circle_size_footer_bullet(spec: DatasetSpec) -> str:
    """Return the two-line circle-size footer text used by the GUI."""
    head = "Circle size: Percentile Range"
    detail = (
        f"Lower cutoff P{spec.lower_pct}, Upper cutoff P{spec.upper_pct}, "
        f"Highlight top {spec.expr_range_top_pct:.1f} %, "
        f"{SIZE_METHOD_LABEL_AREA_PROP_RANGE}"
    )
    return f"{head}\n  {detail}"


def _method_b_footer_bullets(spec: DatasetSpec) -> list[str]:
    """Return Method B footer bullet lines matching the GUI Tab 3 controller."""
    nz = spec.filter_dropouts
    nz_t = spec.dropout_threshold_pct
    return [
        "[Quadratic Curve Fitting]",
        f"- Ignore near-zero points: {_settings_txt_on_off(nz)} (threshold={nz_t}%)",
        "[Gene Classification]",
        "- Classification method: B (Circular)",
        f"- Non-Weak: IQR-scaled distance from the origin > P{spec.weak_pct:g}",
        f"- Transient: |acceleration / avg_rate| > P{spec.transient_pct:g}",
        f"- Linear: |acceleration / avg_rate| < P{spec.linear_pct:g}",
        _circle_size_footer_bullet(spec),
    ]


def _settings_and_results_dicts(
    spec: DatasetSpec,
    input_path: Path,
    n_cells: int,
    n_genes: int,
    pc1_var: float,
    pc2_var: float,
) -> tuple[dict, dict]:
    """Build the settings and results dicts consumed by the Tab 3 TXT writer."""
    settings = {
        "input_file": input_path.name,
        "data_type": spec.data_type,
        "matrix_orientation": "Row: cell, Col: gene",
        "preprocess": {
            "filter_cells": False,
            "min_genes": 200,
            "max_genes": 8500,
            "filter_mt": False,
            "max_pct_mt": 20.0,
            "filter_genes": False,
            "min_cells": 3,
            "library_size_scaling": True,
            "log_transform": True,
            "sampling_enabled": False,
            "n_cells_sample": 2000,
        },
        "pca": {
            "centering": True,
            "scaling": True,
            "immaturity_marker": spec.immaturity_marker,
            "maturity_marker": spec.maturity_marker,
        },
        "tab3": {
            "filter_dropouts": spec.filter_dropouts,
            "dropout_threshold_pct": spec.dropout_threshold_pct,
            "classification_method": "method_b",
            "weak_pct": spec.weak_pct,
            "transient_pct": spec.transient_pct,
            "linear_pct": spec.linear_pct,
            "expr_range_top_pct": spec.expr_range_top_pct,
            "lower_pct": spec.lower_pct,
            "upper_pct": spec.upper_pct,
            "annotation_genes": ", ".join(spec.annotation_genes),
        },
    }
    # Auto-flip is the GUI baseline, so the exported direction is "as inferred"
    # even when infer_pc1_flip negated PC1.
    results = {
        "input_n_cells": n_cells,
        "input_n_genes": n_genes,
        "preprocessed_n_cells": n_cells,
        "preprocessed_n_genes": n_genes,
        "pc1_var": pc1_var,
        "pc2_var": pc2_var,
        "pc1_direction": "as inferred",
    }
    return settings, results


def _prepare_dynamics_tab(app: QApplication) -> DynamicsTab:
    """Create a DynamicsTab sized to the Tab 3 export figure (inches x dpi).

    Label placement (adjustText) uses the canvas pixel size at draw time.
    Matching ``TAB3_EXPORT.figsize`` keeps placement independent of any GUI
    window.
    """
    tab = DynamicsTab()
    fig = tab.dynamic_fig
    fig.set_size_inches(TAB3_EXPORT.figsize)
    dpi = float(fig.get_dpi())
    canvas_w = int(round(TAB3_EXPORT.figsize[0] * dpi))
    canvas_h = int(round(TAB3_EXPORT.figsize[1] * dpi))
    tab.dynamic_canvas.setFixedSize(canvas_w, canvas_h)
    tab.setFixedWidth(canvas_w)
    tab.show()
    app.processEvents()
    return tab


def export_one_dataset(
    spec: DatasetSpec,
    input_path: Path,
    output_dir: Path,
    app: QApplication,
    seed: int = 0,
) -> None:
    """Load one matrix, run Tab 0–3, and write CSV / PNG / settings text.

    Parameters
    ----------
    spec : DatasetSpec
        Manuscript settings for this dataset.
    input_path : Path
        Count matrix (CSV, TSV, pickle, or h5ad).
    output_dir : Path
        Destination directory. Created if it does not exist.
    app : QApplication
        Qt application required by DynamicsTab.
    seed : int
        Random seed re-applied immediately before ``plot_dynamic`` so that
        adjustText's ``np.random`` shifts do not inherit RNG use from PCA.
    """
    if not input_path.is_file():
        raise FileNotFoundError(
            f"Input matrix not found: {input_path}\n"
            "The hiPSC-imMKCL h5ad is not stored in this repository. "
            "Pass --input to a local g-prism-qc-recode-10x output "
            "(04_qc_recode_10x_denoised.h5ad)."
        )

    output_dir.mkdir(parents=True, exist_ok=True)
    print(f"=== {spec.folder_name} ===", flush=True)
    print(f"[1/5] Loading {input_path}", flush=True)
    raw = load_count_matrix(input_path, matrix_orientation="cells_x_genes")
    print(
        f"      shape: n_cells={raw.shape[0]}, n_genes={raw.shape[1]}",
        flush=True,
    )
    if tuple(raw.shape) != spec.expected_shape:
        raise RuntimeError(
            f"Loaded matrix shape {tuple(raw.shape)} does not match the "
            f"manuscript size {spec.expected_shape} for {spec.folder_name}."
        )

    print("[2/5] Tab 0: library-size scaling + log2(x+1); QC/gene filter off", flush=True)
    expr = run_preprocessing(raw, _preprocess_config(), progress_cb=print)
    # GUARD: filters are off -> matrix size must be unchanged
    if expr.shape != raw.shape:
        raise RuntimeError(
            f"Preprocessing changed the matrix from {raw.shape} to {expr.shape}."
        )
    gene_names = [str(name) for name in expr.columns]
    X = expr.to_numpy(dtype=np.float32, copy=False)

    print("[3/5] Tab 1: PCA (centering and scaling on) and PC1 orientation", flush=True)
    scores, variance_ratio = run_pca(X, centering=True, scaling=True, n_components=2)
    pc1 = np.asarray(scores[:, 0], dtype=np.float64)
    pc1_var = float(variance_ratio[0])
    pc2_var = float(variance_ratio[1])
    pc1_pct = f"{pc1_var * 100:.1f}"
    pc2_pct = f"{pc2_var * 100:.1f}"
    print(f"      variance explained: PC1 {pc1_pct}%, PC2 {pc2_pct}%", flush=True)
    if pc1_pct != spec.expected_pc1_pct or pc2_pct != spec.expected_pc2_pct:
        raise RuntimeError(
            f"PCA variance ({pc1_pct}%, {pc2_pct}%) does not match the "
            f"manuscript values ({spec.expected_pc1_pct}%, "
            f"{spec.expected_pc2_pct}%) for {spec.folder_name}."
        )

    imm = expression_of(expr.columns, X, spec.immaturity_marker)
    mat = expression_of(expr.columns, X, spec.maturity_marker)
    flip_pc1 = infer_pc1_flip(pc1, imm, mat)
    if flip_pc1:
        pc1 = -pc1
    print(f"      PC1 auto-flip applied: {flip_pc1}", flush=True)

    print("[4/5] Tab 3: degree-2 fit, circle metrics, Method B classification", flush=True)

    def fitting_progress(current: int, total: int, phase: object | None = None) -> None:
        if current % 100 == 0 or current == total:
            print(f"      Fitting genes: {current}/{total}", flush=True)

    dropout_config = DropoutConfig(
        filter_dropouts=spec.filter_dropouts,
        dropout_threshold_pct=spec.dropout_threshold_pct,
    )
    fit_df, _dropout_masks = fit_all_genes_d2(
        X=X,
        gene_names=gene_names,
        pc1_scores=pc1,
        dropout_config=dropout_config,
        progress_callback=fitting_progress,
    )
    fit_df = compute_tab3_circle_metrics(X, gene_names, fit_df)

    avg_rate = fit_df["avg_rate"].to_numpy(dtype=np.float64)
    acceleration = fit_df["a"].to_numpy(dtype=np.float64)
    iqr_avg_rate, iqr_a, d_scaled = compute_iqr_and_distance(avg_rate, acceleration)
    print(
        f"      Method B: IQR(avg_rate)={iqr_avg_rate:.6g}, IQR(acceleration)={iqr_a:.6g}",
        flush=True,
    )
    classified_df = assign_dynamic_class_method_b(
        fit_df,
        d_scaled,
        iqr_avg_rate,
        iqr_a,
        p_weak=spec.weak_pct,
        p_transient=spec.transient_pct,
        p_linear=spec.linear_pct,
    )

    present_upper = {str(g).upper() for g in classified_df["gene"]}
    missing = [g for g in spec.annotation_genes if g.upper() not in present_upper]
    if missing:
        print(f"      WARNING: annotation genes not in matrix: {missing}", flush=True)

    print("[5/5] Drawing Global Dynamics Map and writing CSV / PNG / TXT", flush=True)
    # Re-seed so adjustText (np.random.rand for overlapping labels) does not
    # inherit RNG consumption from sklearn PCA.
    random.seed(seed)
    np.random.seed(seed)
    tab = _prepare_dynamics_tab(app)
    tab.dynamic_fig.set_size_inches(TAB3_EXPORT.figsize)
    d_threshold = float(classified_df["d_threshold"].iloc[0])
    r_transient = float(classified_df["r_transient"].iloc[0])
    r_linear = float(classified_df["r_linear"].iloc[0])
    tab.plot_dynamic(
        classified_df,
        highlight_genes=list(spec.annotation_genes),
        expr_range_top_pct=spec.expr_range_top_pct,
        lower_pct=spec.lower_pct,
        upper_pct=spec.upper_pct,
        method_b_params={
            "iqr_avg_rate": iqr_avg_rate,
            "iqr_a": iqr_a,
            "d_threshold": d_threshold,
            "r_transient": r_transient,
            "r_linear": r_linear,
        },
        method_b_footer_bullets=_method_b_footer_bullets(spec),
    )
    tab.dynamic_canvas.draw()
    app.processEvents()

    write_tab3_csv(classified_df, output_dir / f"{spec.stem}_global_dynamics.csv")
    write_global_dynamics_map_png(spec.stem, output_dir, tab)
    settings, results = _settings_and_results_dicts(
        spec,
        input_path,
        n_cells=int(raw.shape[0]),
        n_genes=int(raw.shape[1]),
        pc1_var=pc1_var,
        pc2_var=pc2_var,
    )
    write_tab3_settings_and_results_txt(
        output_dir / f"{spec.stem}_global_dynamics_settings_and_results.txt",
        settings,
        results,
        classified_df,
    )
    tab.close()
    print(f"      wrote {output_dir}", flush=True)


def _resolve_jobs(args: argparse.Namespace) -> list[tuple[DatasetSpec, Path, Path]]:
    """Resolve (spec, input_path, output_dir) jobs from CLI arguments."""
    root = repo_root()
    keys = ("immkcl", "lvcm") if args.dataset == "all" else (args.dataset,)
    if args.input is not None and args.dataset == "all":
        raise ValueError("--input cannot be used with --dataset all; run one dataset at a time.")

    parent = (
        Path(args.output_dir).expanduser().resolve()
        if args.output_dir
        else root / "global_dynamics"
    )

    jobs: list[tuple[DatasetSpec, Path, Path]] = []
    for key in keys:
        spec = DATASETS[key]
        if args.input is not None:
            input_path = Path(args.input).expanduser().resolve()
        else:
            input_path = (root / spec.default_input_rel).resolve()
        if args.dataset == "all" or args.output_dir is None:
            out_dir = parent / spec.folder_name
        else:
            out_dir = parent
        jobs.append((spec, input_path, out_dir))
    return jobs


def main() -> int:
    """Run Tab 3 export for the requested dataset(s)."""
    args = parse_args()
    random.seed(args.seed)
    np.random.seed(args.seed)

    jobs = _resolve_jobs(args)
    app = _ensure_qapp()
    for spec, input_path, output_dir in jobs:
        export_one_dataset(spec, input_path, output_dir, app, seed=args.seed)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
