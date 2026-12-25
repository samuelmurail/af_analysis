"""Export the plots of all the models of a dataset as PNG files.

`matplotlib.figure.Figure` is used instead of `pyplot`, which is not
thread-safe and may open windows: Flask runs requests in worker threads.
"""

from __future__ import annotations

import os
import re
from pathlib import Path

import numpy as np
import pandas as pd
from cmcrameri import cm
from matplotlib.figure import Figure

from af_analysis.analysis import get_pae

PLOT_DIRNAME = "af_analysis_plots"
_DPI = 150

# AlphaFold confidence intervals: (min, max, color), as in the GUI.
_PLDDT_BANDS = (
    (0, 50, "#FF7D45"),
    (50, 70, "#FFDB13"),
    (70, 90, "#65CBF3"),
    (90, 100, "#0053D6"),
)

# File prefix: (label, dataframe columns, by order of preference).
MATRICES = {
    "LIS": ("LIS", ("LIS",)),
    "cLIS": ("cLIS (LIA)", ("cLIS", "LIA")),
    "ipTM_d0": ("ipTM d0", ("ipTM_d0_matrix",)),
    "ipSAE": ("ipSAE", ("ipSAE_matrix",)),
    "ipSAE2": ("ipSAE2", ("ipSAE2_matrix",)),
    "reactifpTM": ("reactifpTM", ("reactifpTM_matrix",)),
}


def default_plot_dir(data) -> Path:
    """Return the plot sub-folder of the results directory."""
    directory = getattr(data, "dir", None)
    if not directory:
        # Merged datasets have no directory: use the one of the first model.
        pdb_files = data.df["pdb"].dropna()
        directory = os.path.dirname(str(pdb_files.iloc[0])) if len(pdb_files) else "."
    return Path(directory).resolve() / PLOT_DIRNAME


def _title(data, index) -> str:
    row = data.df.iloc[index]
    details = [
        f"{name} {row[name]}"
        for name in ("model", "seed")
        if name in data.df.columns and pd.notna(row[name])
    ]
    return "\n".join([str(row["query"]), ", ".join([f"M{index}", *details])])


def _chain_layout(data, index):
    query = data.df.iloc[index]["query"]
    chains = [str(chain) for chain in data.chains.get(query, [])]
    lengths = [int(length) for length in data.chain_length.get(query, [])]
    return chains, lengths, np.cumsum([0, *lengths])


def _new_figure(data, index, figsize):
    fig = Figure(figsize=figsize, layout="constrained")
    ax = fig.add_subplot()
    ax.set_title(_title(data, index), fontsize=9)
    return fig, ax


def plddt_figure(data, index):
    """Return the pLDDT figure of a model, or `None` without pLDDT."""
    plddt = data.get_plddt(index)
    if plddt is None or not len(plddt):
        return None
    plddt = np.asarray(plddt, dtype=float).reshape(-1)
    _, _, limits = _chain_layout(data, index)
    fig, ax = _new_figure(data, index, (8, 4))
    for low, high, color in _PLDDT_BANDS:
        ax.axhspan(low, high, color=color, alpha=0.15, linewidth=0, zorder=0)
    ax.plot(np.arange(1, len(plddt) + 1), plddt, linewidth=1.5)
    for limit in limits[1:-1]:
        ax.axvline(limit + 0.5, color="black", linewidth=1)
    ax.set(xlim=(0.5, len(plddt) + 0.5), ylim=(0, 100))
    ax.set(xlabel="Residue", ylabel="pLDDT")
    return fig


def pae_figure(data, index):
    """Return the PAE figure of a model, or `None` without PAE."""
    data_file = data.df.iloc[index].get("data_file")
    if not isinstance(data_file, str) or not data_file:
        return None
    pae = get_pae(data_file)
    if pae is None:
        return None
    chains, lengths, limits = _chain_layout(data, index)
    fig, ax = _new_figure(data, index, (6, 5.2))
    end = len(pae) + 0.5  # residues are numbered from 1, as in the pLDDT plot
    image = ax.imshow(
        np.asarray(pae, dtype=float),
        cmap=cm.vik,
        vmin=0,
        vmax=30,
        extent=(0.5, end, end, 0.5),
    )
    for limit in limits[1:-1]:
        ax.axvline(limit + 0.5, color="black", linewidth=1)
        ax.axhline(limit + 0.5, color="black", linewidth=1)
    if limits[-1] == len(pae):
        ax.set_yticks(limits[:-1] + np.array(lengths) / 2 + 0.5, chains)
    ax.set(xlabel="Scored residue", ylabel="Aligned residue")
    fig.colorbar(image, label="Predicted Aligned Error (Å)")
    return fig


def matrix_figure(data, index, name):
    """Return the figure of a chain-pair score, or `None` if not computed."""
    label, columns = MATRICES[name]
    row = data.df.iloc[index]
    values = [row[col] for col in columns if col in data.df.columns]
    value = next((v for v in values if isinstance(v, (list, np.ndarray))), None)
    if value is None or not len(value):
        return None
    matrix = np.array(value, dtype=float)
    chains, _, _ = _chain_layout(data, index)
    size = max(4.0, 0.7 * len(matrix) + 2)
    fig, ax = _new_figure(data, index, (size + 0.8, size))
    image = ax.imshow(matrix, cmap=cm.vik_r, vmin=0, vmax=1)
    for (i, j), score in np.ndenumerate(matrix):
        text = f"{score:.2f}" if np.isfinite(score) else "N/A"
        # Both ends of the colormap are dark.
        dark = np.isfinite(score) and abs(score - 0.5) > 0.35
        ax.text(
            j, i, text, ha="center", va="center", color="white" if dark else "black"
        )
    if len(chains) == len(matrix):
        ax.set_xticks(range(len(chains)), chains)
        ax.set_yticks(range(len(chains)), chains)
    ax.set(xlabel="Chain j", ylabel="Chain i")
    fig.colorbar(image, label=label)
    return fig


def export_plots(data, directory=None, progress=iter):
    """Save the plots of all models, as `<plot>_M<row>_<query>.png`.

    Parameters
    ----------
    data : af_analysis.Data
        Dataset. Score matrices are only plotted if they are computed.
    directory : str or Path, optional
        Output folder, by default a sub-folder of the results directory.
    progress : callable, optional
        Wrapper of the iterator on the models, like `tqdm`.

    Returns
    -------
    dict
        `directory`, number of files per plot (`counts`), and `errors`.
    """
    directory = Path(directory) if directory else default_plot_dir(data)
    directory.mkdir(parents=True, exist_ok=True)
    plots = {"pLDDT": plddt_figure, "PAE": pae_figure}
    for name in MATRICES:
        plots[name] = lambda data, index, name=name: matrix_figure(data, index, name)

    counts = dict.fromkeys(plots, 0)
    errors = []
    # Zero-padded, so that the files are sorted like the table.
    width = len(str(max(len(data.df) - 1, 0)))
    for index in progress(range(len(data.df))):
        query = re.sub(r"[^\w.-]+", "_", str(data.df.iloc[index]["query"]))[:100]
        for name, make_figure in plots.items():
            path = directory / f"{name}_M{index:0{width}d}_{query}.png"
            try:
                fig = make_figure(data, index)
            except Exception as exc:  # a corrupted file must not stop the export
                errors.append(f"M{index} {name}: {type(exc).__name__}: {exc}")
                continue
            if fig is not None:
                fig.savefig(path, dpi=_DPI)
                counts[name] += 1
    return {"directory": str(directory), "counts": counts, "errors": errors}
