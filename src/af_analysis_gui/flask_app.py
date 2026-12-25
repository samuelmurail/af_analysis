"""Flask GUI for af_analysis with interactive Plotly + Mol* panels."""

from __future__ import annotations

import json
import queue
import traceback
from contextlib import contextmanager
from pathlib import Path
from threading import Lock, Thread
from typing import Any

import numpy as np
import scipy.cluster.hierarchy as _sch
import scipy.spatial.distance as _ssd
from flask import (
    Flask,
    Response,
    jsonify,
    render_template,
    request,
    send_from_directory,
)

import af_analysis
from af_analysis.data import concat_data

from .export_plots import export_plots
from .superpose import superpose_files

APP_DIR = Path(__file__).resolve().parent
# cLIS matrix column written by analysis.cLIS_matrix ("LIA" in older CSVs).
_LIA_COLUMNS = ("cLIS", "LIA")

# Score matrices shown in the plot panel: endpoint name -> label, the
# dataframe columns it may be stored in, and the flag sent to the table.
_MATRIX_PANELS = {
    "lis": ("LIS", ("LIS",), "has_lis"),
    "lia": ("cLIS (LIA)", _LIA_COLUMNS, "has_lia"),
    "iptm_d0": ("ipTM d0", ("ipTM_d0_matrix",), "has_iptm_d0_matrix"),
    "ipsae": ("ipSAE", ("ipSAE_matrix",), "has_ipsae_matrix"),
    "ipsae2": ("ipSAE2", ("ipSAE2_matrix",), "has_ipsae2_matrix"),
    "reactifptm": (
        "reactifpTM",
        ("reactifpTM_matrix",),
        "has_reactifptm_matrix",
    ),
}


def _normalize_for_json(value: Any) -> Any:
    if isinstance(value, Path):
        return str(value)
    if isinstance(value, dict):
        return {str(key): _normalize_for_json(val) for key, val in value.items()}
    if isinstance(value, (list, tuple, set)):
        return [_normalize_for_json(item) for item in value]
    if hasattr(value, "tolist"):
        try:
            return _normalize_for_json(value.tolist())
        except Exception:
            return str(value)
    if isinstance(value, float):
        # NaN and Inf are not valid JSON — convert to null so JSON.parse succeeds.
        import math

        if math.isnan(value) or math.isinf(value):
            return None
        return value
    if value is None or isinstance(value, (str, int, bool)):
        return value
    return str(value)


class AppState:
    def __init__(self) -> None:
        self.lock = Lock()
        self.af_data: af_analysis.Data | None = None
        self.last_error = ""
        # {query: (superposed pdb_cpp.Coor, [pdb_files])}
        self.cluster_universes: dict = {}


class _TqdmStream:
    """Drop-in tqdm replacement that pushes progress events to a queue.

    It mirrors the subset of the tqdm API used by analysis.py so it can be
    injected as a module-level monkey-patch without changing library code.
    """

    def __init__(self, iterable=None, *, total=None, disable=False, desc=None, **_kw):
        self._iter = iter(iterable) if iterable is not None else None
        self._total = (
            total
            if total is not None
            else (len(iterable) if hasattr(iterable, "__len__") else None)
        )
        self._n = 0
        self._disable = disable
        self._desc = desc or ""
        self._q: queue.Queue | None = _PROGRESS_QUEUE

    # ── context manager ──────────────────────────────────────────────────────
    def __enter__(self):
        return self

    def __exit__(self, *_):
        if not self._disable:
            self._push(done=True)

    # ── iteration ────────────────────────────────────────────────────────────
    def __iter__(self):
        return self

    def __next__(self):
        try:
            value = next(self._iter)
        except StopIteration:
            if not self._disable:
                self._push(done=True)
            raise
        self._n += 1
        if not self._disable:
            self._push()
        return value

    # ── manual update (not used by analysis.py but keeps API complete) ────────
    def update(self, n=1):
        self._n += n
        if not self._disable:
            self._push()

    def close(self):
        pass

    # ── internal ─────────────────────────────────────────────────────────────
    def _push(self, done=False):
        if self._q is None:
            return
        try:
            self._q.put_nowait(
                {
                    "desc": self._desc,
                    "n": self._n,
                    "total": self._total,
                    "done": done,
                }
            )
        except queue.Full:
            pass  # never block the computation thread


# One queue per server process; computations stream into it.
# Bounded so a slow client can't grow memory unboundedly.
_PROGRESS_QUEUE: queue.Queue = queue.Queue(maxsize=512)

_END_EVENT = {"desc": "__end__", "n": 0, "total": 0, "done": True}

# Incremented each time a progress stream is opened; an older stream sees
# that it was superseded and stops consuming events meant for the new one.
_STREAM_GENERATION = 0
_STREAM_LOCK = Lock()


@contextmanager
def _stream_progress():
    """Send the progress of `af_analysis` to the browser while in this block.

    Every `af_analysis` module does ``from tqdm.auto import tqdm``, which
    creates an independent reference, so each of them is patched, and not
    only ``tqdm.auto``.
    """
    import sys
    import tqdm as _tqdm_mod

    patched = {}
    for name, module in list(sys.modules.items()):
        if name.startswith("af_analysis") and hasattr(module, "tqdm"):
            patched[name] = module.tqdm
            module.tqdm = _TqdmStream
    original_auto = _tqdm_mod.auto.tqdm
    _tqdm_mod.auto.tqdm = _TqdmStream
    try:
        yield
    finally:
        for name, original in patched.items():
            if name in sys.modules:
                sys.modules[name].tqdm = original
        _tqdm_mod.auto.tqdm = original_auto


def _push_end_event() -> None:
    """Put the end marker on the progress queue without ever raising.

    If no client is draining the queue it may be full of progress events;
    drop the oldest ones so the end marker always gets through.
    """
    while True:
        try:
            _PROGRESS_QUEUE.put_nowait(dict(_END_EVENT))
            return
        except queue.Full:
            try:
                _PROGRESS_QUEUE.get_nowait()
            except queue.Empty:
                pass


STATE = AppState()

app = Flask(
    __name__,
    template_folder=str(APP_DIR / "templates"),
    static_folder=str(APP_DIR / "static"),
)
# Prevent NaN/Infinity literals in JSON responses (not valid JSON, breaks browser JSON.parse).
app.config["JSON_SORT_KEYS"] = False


def _require_data() -> af_analysis.Data:
    if STATE.af_data is None:
        raise RuntimeError("Dataset is not loaded")
    return STATE.af_data


def _preferred_table_columns(df) -> list[str]:
    # Always keep these identifier columns when present.
    id_cols = ["query", "model", "seed"]
    # MDS coordinate columns are only for the scatter plot, not the table.
    excluded = {"MDS 1", "MDS 2"}
    # Add every column whose dtype is numeric (int or float).
    numeric_cols = list(df.select_dtypes(include="number").columns)
    # Also include 'cluster' explicitly (stored as category dtype, not numeric).
    extra_cols = ["cluster"]
    # Preserve id_cols first (in order), then numeric cols, then extras.
    seen = set(id_cols)
    columns = [c for c in id_cols if c in df.columns]
    columns += [c for c in numeric_cols if c not in seen and c not in excluded]
    seen.update(columns)
    columns += [c for c in extra_cols if c in df.columns and c not in seen]
    return columns


@app.get("/")
def index():
    return render_template("flask_index.html")


@app.get("/favicon.ico")
def favicon():
    return send_from_directory(
        str(APP_DIR / "static" / "img"), "favicon.ico", mimetype="image/x-icon"
    )


@app.post("/api/load")
def api_load_dataset():
    payload = request.get_json(silent=True) or {}
    directory = str(payload.get("directory", "")).strip()
    csv_path = str(payload.get("csv", "")).strip()
    format_name = str(payload.get("format", "auto")).strip() or "auto"
    reset_dataset = bool(payload.get("reset_dataset", True))

    if not directory and not csv_path:
        return jsonify({"error": "Results directory or CSV file path is required"}), 400

    # Drain stale progress events from any previous operation.
    while not _PROGRESS_QUEUE.empty():
        try:
            _PROGRESS_QUEUE.get_nowait()
        except queue.Empty:
            break

    try:
        with _stream_progress():
            if csv_path:
                new_data = af_analysis.Data(csv=csv_path, verbose=True)
            else:
                format_arg = None if format_name == "auto" else format_name
                new_data = af_analysis.Data(
                    directory=directory, format=format_arg, verbose=True
                )
        with STATE.lock:
            if reset_dataset or STATE.af_data is None:
                data = new_data
            else:
                data = concat_data([STATE.af_data, new_data])
            STATE.af_data = data
            STATE.last_error = ""
    except Exception:
        with STATE.lock:
            STATE.last_error = traceback.format_exc()
        _push_end_event()
        return (
            jsonify({"error": "Failed to load dataset", "details": STATE.last_error}),
            500,
        )

    _push_end_event()
    return jsonify(
        {
            "ok": True,
            "rows": int(len(data.df)),
            "reset_dataset": reset_dataset,
            "warning": _pae_warning(data),
        }
    )


def _pae_warning(data):
    """Warn when the loaded results hold no PAE matrix, or only some.

    Returns None when every model has one, so nothing is shown.
    """
    from af_analysis.analysis.pipeline import NO_PAE_HINTS

    total = len(data.df)
    if "data_file" in data.df.columns:
        with_pae = int(data.df["data_file"].notna().sum())
    else:
        with_pae = 0
    if not total or with_pae == total:
        return None

    if with_pae:
        message = f"{total - with_pae} of the {total} models have no PAE file."
    else:
        message = "No PAE file was found in the results."
    message += (
        " The PAE plot and the scores computed from it (pdockq2, LIS/LIA,"
        " ipTM_d0, ipSAE, ipSAE2, reactifpTM, PAE matrix) are not"
        " available"
    )
    hint = NO_PAE_HINTS.get(getattr(data, "format", None))
    return f"{message}: {hint}." if hint else f"{message}."


@app.get("/api/browse")
def api_browse():
    raw = request.args.get("path", "")
    try:
        p = Path(raw).expanduser().resolve() if raw else Path.cwd()
        if not p.is_dir():
            p = p.parent
        dirs = sorted(
            [e.name for e in p.iterdir() if e.is_dir() and not e.name.startswith(".")]
        )
        csvs = sorted(
            [e.name for e in p.iterdir() if e.is_file() and e.suffix.lower() == ".csv"]
        )
        return jsonify(
            {
                "path": str(p),
                "parent": str(p.parent) if p != p.parent else None,
                "dirs": dirs,
                "csvs": csvs,
            }
        )
    except Exception as exc:
        return jsonify({"error": str(exc)}), 500


@app.get("/api/table")
def api_table():
    try:
        data = _require_data()
    except RuntimeError as exc:
        return jsonify({"error": str(exc)}), 404

    df = data.df.reset_index(drop=True)
    columns = _preferred_table_columns(df)
    rows = []
    for idx, row in df.iterrows():
        item = {"row": int(idx)}
        for column in columns:
            item[column] = _normalize_for_json(row[column])
        rows.append(item)

    flags = {
        flag: any(
            column in df.columns
            and bool(
                df[column].apply(lambda v: isinstance(v, (list, np.ndarray))).any()
            )
            for column in matrix_columns
        )
        for _, matrix_columns, flag in _MATRIX_PANELS.values()
    }
    return jsonify(
        {
            "columns": ["row", *columns],
            "rows": rows,
            "total": int(len(df)),
            **flags,
        }
    )


@app.get("/api/row/<int:idx>")
def api_row(idx):
    """Return all columns for a single row (including hidden ones like MDS coords)."""
    try:
        data = _require_data()
    except RuntimeError as exc:
        return jsonify({"error": str(exc)}), 404

    df = data.df.reset_index(drop=True)
    if idx < 0 or idx >= len(df):
        return jsonify({"error": "Row index out of range"}), 404

    row = df.iloc[idx]
    result = {}
    for col in df.columns:
        val = row[col]
        # For large array-like values, return a compact summary string.
        if hasattr(val, "__len__") and not isinstance(val, str):
            try:
                length = len(val)
                if length > 8:
                    result[col] = f"[array, {length} elements]"
                    continue
            except Exception:
                pass
        result[col] = _normalize_for_json(val)
    return jsonify({"row": idx, "data": result})


@app.get("/api/plddt")
def api_plddt():
    try:
        data = _require_data()
    except RuntimeError as exc:
        return jsonify({"error": str(exc)}), 404

    index = request.args.get("index", default=0, type=int)
    if index < 0 or index >= len(data.df):
        return jsonify({"error": "Model index out of range"}), 400

    plddt_array = data.get_plddt(index)
    if plddt_array is None:
        return jsonify({"error": "No pLDDT data for this model"}), 404

    plddt = np.asarray(plddt_array).reshape(-1).tolist()
    residues = list(range(1, len(plddt) + 1))

    row = data.df.iloc[index]
    query = row.get("query")
    chain_ids = [str(c) for c in data.chains.get(query, [])]
    chain_lengths = [int(x) for x in data.chain_length.get(query, [])]

    boundaries = []
    running = 0
    for length in chain_lengths[:-1]:
        running += int(length)
        boundaries.append(running)

    chain_types = [str(t) for t in data.chain_type.get(query, [])]

    return jsonify(
        {
            "residues": residues,
            "plddt": plddt,
            "chain_ids": chain_ids,
            "chain_lengths": chain_lengths,
            "chain_boundaries": boundaries,
            "chain_types": chain_types,
        }
    )


@app.get("/api/pae")
def api_pae():
    from af_analysis.analysis import get_pae

    try:
        data = _require_data()
    except RuntimeError as exc:
        return jsonify({"error": str(exc)}), 404

    index = request.args.get("index", default=0, type=int)
    if index < 0 or index >= len(data.df):
        return jsonify({"error": "Model index out of range"}), 400

    row = data.df.iloc[index]
    data_file = row.get("data_file")
    if not data_file or (
        hasattr(data_file, "__class__") and str(data_file) in ("", "nan")
    ):
        return jsonify({"error": "No data file for this model"}), 404

    pae_matrix = get_pae(str(data_file))
    if pae_matrix is None:
        return jsonify({"error": "No PAE data for this model"}), 404

    pae_matrix = np.asarray(pae_matrix)
    n = pae_matrix.shape[0]
    residues = list(range(1, n + 1))

    query = row.get("query")
    chain_ids = [str(c) for c in data.chains.get(query, [])]
    chain_lengths = [int(x) for x in data.chain_length.get(query, [])]

    boundaries = []
    running = 0
    for length in chain_lengths[:-1]:
        running += int(length)
        boundaries.append(running)

    return jsonify(
        {
            "pae": pae_matrix.tolist(),
            "residues": residues,
            "chain_ids": chain_ids,
            "chain_lengths": chain_lengths,
            "chain_boundaries": boundaries,
        }
    )


def _matrix_panel(name):
    """Return the matrix of one model, for the plot panel of the GUI."""
    label, matrix_columns, _ = _MATRIX_PANELS[name]
    try:
        data = _require_data()
    except RuntimeError as exc:
        return jsonify({"error": str(exc)}), 404

    index = request.args.get("index", default=0, type=int)
    if index < 0 or index >= len(data.df):
        return jsonify({"error": "Model index out of range"}), 400

    row = data.df.iloc[index]
    matrix = None
    for column in matrix_columns:
        value = row.get(column)
        if isinstance(value, (list, np.ndarray)):
            matrix = value
            break
    if matrix is None:
        return jsonify({"error": f"No {label} data for this model"}), 404

    chain_ids = [str(c) for c in data.chains.get(row.get("query"), [])]
    return jsonify(
        {"lis": _normalize_for_json(matrix), "chain_ids": chain_ids, "label": label}
    )


for _panel in _MATRIX_PANELS:
    # /api/lis, /api/lia, /api/iptm_d0, /api/ipsae and /api/ipsae2.
    app.add_url_rule(
        f"/api/{_panel}",
        endpoint=f"api_{_panel}",
        view_func=lambda name=_panel: _matrix_panel(name),
        methods=["GET"],
    )


@app.get("/api/structure")
def api_structure():
    try:
        data = _require_data()
    except RuntimeError as exc:
        return jsonify({"error": str(exc)}), 404

    index = request.args.get("index", default=0, type=int)
    if index < 0 or index >= len(data.df):
        return jsonify({"error": "Model index out of range"}), 400

    row = data.df.iloc[index]
    pdb_path = row.get("pdb")
    if not pdb_path:
        return jsonify({"error": "No structure file for this model"}), 404

    path_obj = Path(str(pdb_path))
    if not path_obj.is_file():
        return jsonify({"error": f"Structure file not found: {path_obj}"}), 404

    ext = path_obj.suffix.lower()
    if ext in {".cif", ".mmcif"}:
        structure_format = "mmcif"
    elif ext == ".pdb":
        structure_format = "pdb"
    else:
        structure_format = "mmcif"

    try:
        structure_text = path_obj.read_text(encoding="utf-8", errors="ignore")
    except Exception:
        return (
            jsonify(
                {
                    "error": "Failed to read structure file",
                    "details": traceback.format_exc(),
                }
            ),
            500,
        )

    return jsonify(
        {"structure_text": structure_text, "structure_format": structure_format}
    )


@app.get("/api/health")
def api_health():
    loaded = STATE.af_data is not None
    rows = int(len(STATE.af_data.df)) if loaded else 0
    directory = (
        str(STATE.af_data.dir) if loaded and getattr(STATE.af_data, "dir", None) else ""
    )
    return jsonify(
        {"loaded": loaded, "rows": rows, "directory": directory, "cwd": str(Path.cwd())}
    )


@app.get("/api/export_csv")
def api_export_csv():
    """Export the full dataframe as CSV using Data.export_csv()."""
    import io

    try:
        data = _require_data()
    except RuntimeError as exc:
        return jsonify({"error": str(exc)}), 404

    buf = io.StringIO()
    data.df.to_csv(buf, index=False)
    csv_bytes = buf.getvalue().encode("utf-8")
    return Response(
        csv_bytes,
        mimetype="text/csv",
        headers={"Content-Disposition": "attachment; filename=af_analysis.csv"},
    )


@app.post("/api/export_plots")
def api_export_plots():
    """Save the plots of all models as PNG, in a sub-folder of the results."""
    try:
        data = _require_data()
    except RuntimeError as exc:
        return jsonify({"error": str(exc)}), 404

    # Drain stale progress events from any previous operation.
    while not _PROGRESS_QUEUE.empty():
        try:
            _PROGRESS_QUEUE.get_nowait()
        except queue.Empty:
            break

    try:
        result = export_plots(
            data, progress=lambda models: _TqdmStream(models, desc="Generating graphs")
        )
    except OSError as exc:
        return (
            jsonify(
                {
                    "error": f"Could not write the graphs: {exc}",
                    "details": traceback.format_exc(),
                }
            ),
            500,
        )
    finally:
        _push_end_event()
    return jsonify({"ok": True, **result})


@app.get("/api/progress/stream")
def api_progress_stream():
    """Server-Sent Events stream of tqdm progress from the current computation."""

    global _STREAM_GENERATION
    with _STREAM_LOCK:
        _STREAM_GENERATION += 1
        generation = _STREAM_GENERATION

    def generate():
        idle = 0.0
        while True:
            if generation != _STREAM_GENERATION:
                return  # a newer stream owns the queue now
            try:
                event = _PROGRESS_QUEUE.get(timeout=1.0)
            except queue.Empty:
                idle += 1.0
                if idle >= 15.0:
                    # Send a keep-alive comment so the connection stays open.
                    idle = 0.0
                    yield ": keep-alive\n\n"
                continue
            idle = 0.0
            if generation != _STREAM_GENERATION:
                # Superseded while waiting: hand the event back to the newer
                # stream instead of swallowing it.
                if event.get("desc") == "__end__":
                    _push_end_event()
                else:
                    try:
                        _PROGRESS_QUEUE.put_nowait(event)
                    except queue.Full:
                        pass
                return
            payload = json.dumps(event)
            yield f"data: {payload}\n\n"
            if event.get("done") and event.get("desc") == "__end__":
                return

    return Response(
        generate(),
        mimetype="text/event-stream",
        headers={"Cache-Control": "no-cache", "X-Accel-Buffering": "no"},
    )


# Scores the Compute dialog offers: name -> the steps of `analysis.compute`
# it runs, each with the dialog cutoffs that step takes. All the steps of one
# request are computed in a single pass over the models, so the PAE matrix and
# the structure of a model are read once whatever the number of scores.
_SCORES = {
    "pdockq": {"pdockq": ()},
    "mpdockq": {"mpdockq": ()},
    "pdockq2": {"pdockq2": ()},
    "LIS_LIA": {"LIS": ("pae_cutoff",), "cLIS": ("pae_cutoff", "dist_cutoff")},
    "iptm_d0": {"ipTM_d0": (), "ipSAE": ("pae_cutoff",)},
    "ipSAE2": {"ipSAE2": ("pae_cutoff",)},
    "iptm_d0_interface": {"ipTM_d0_interface": ()},
    "reactifpTM": {"reactifpTM": ("dist_cutoff",)},
    "iplddt": {"iplddt": ()},
    "chain_plddt": {"chain_plddt": ()},
    "PAE_matrix": {"PAE_matrix": ()},
}


def _compute_plan(scores, cutoffs):
    """Steps of `analysis.compute` and their parameters, for GUI scores.

    `cutoffs` holds one ``{"pae_cutoff": float, "dist_cutoff": float}`` dict
    per score; only the cutoffs a step actually takes are passed on, so the
    others keep the defaults of the analysis functions.
    """
    steps, params = [], {}
    for score in scores:
        given = cutoffs.get(score) or {}
        for step, names in _SCORES[score].items():
            if step in steps:
                continue
            steps.append(step)
            step_params = {name: float(given[name]) for name in names if name in given}
            if step_params:
                params[step] = step_params
    return steps, params


def _skipped_scores(scores, skipped_steps):
    """Why each GUI score could not be computed, from its skipped steps."""
    skipped = {}
    for score in scores:
        reasons = [
            skipped_steps[step] for step in _SCORES[score] if step in skipped_steps
        ]
        if reasons:
            # The steps of one score fail for the same reason.
            skipped[score] = reasons[0]
    return skipped


@app.post("/api/compute")
def api_compute():
    """Run one or several of the supported scoring functions on the dataset.

    Body JSON: { "scores": [ names of `_SCORES` ],
                 "params": { score: { "pae_cutoff": float,
                                      "dist_cutoff": float } } }
    A single score may also be given as { "score": name, "pae_cutoff": float,
    "dist_cutoff": float }, the two cutoffs applying to that score.
    Returns:   { "ok": true, "columns_added": [...],
                 "skipped": { score: reason } }
    A score that cannot be computed, because the results hold no PAE matrix
    for instance, is reported in `skipped`; the other scores are computed.
    """
    try:
        data = _require_data()
    except RuntimeError as exc:
        return jsonify({"error": str(exc)}), 404

    payload = request.get_json(silent=True) or {}
    if payload.get("scores") is None:
        scores = [str(payload.get("score", "")).strip()]
        # Old body: the cutoffs at the top level apply to the single score.
        cutoffs = {
            scores[0]: {
                "pae_cutoff": float(payload.get("pae_cutoff", 12.0)),
                "dist_cutoff": float(payload.get("dist_cutoff", 8.0)),
            }
        }
    else:
        scores = [str(score).strip() for score in payload["scores"]]
        cutoffs = payload.get("params") or {}

    unknown = [score for score in scores if score not in _SCORES]
    if unknown:
        return jsonify({"error": f"Unknown score '{unknown[0]}'"}), 400
    if not scores:
        return jsonify({"error": "No score given"}), 400

    # Drain any stale events from a previous run.
    while not _PROGRESS_QUEUE.empty():
        try:
            _PROGRESS_QUEUE.get_nowait()
        except queue.Empty:
            break

    try:
        data.verbose = True
        cols_before = set(data.df.columns)
        from af_analysis import analysis as ana

        steps, params = _compute_plan(scores, cutoffs)
        with _stream_progress():
            # A score that cannot be computed is skipped and reported, so the
            # others are still computed.
            skipped_steps = ana.compute(data, steps, on_error="skip", **params)
        cols_added = [c for c in data.df.columns if c not in cols_before]
    except Exception:
        _push_end_event()
        return (
            jsonify({"error": "Computation failed", "details": traceback.format_exc()}),
            500,
        )

    # Signal the SSE stream that computation is finished.
    _push_end_event()
    return jsonify(
        {
            "ok": True,
            "columns_added": cols_added,
            "skipped": _skipped_scores(scores, skipped_steps),
        }
    )


@app.post("/api/cluster")
def api_cluster():
    """Run hierarchical clustering on all queries.

    Body JSON: { "threshold": 2.0 }
    Returns:   { "queries": [ { "query": str, "n_clusters": int,
                                "points": [{"row", "x", "y", "cluster"}] } ] }
    """
    import sys
    import pandas as pd
    import tqdm as _tqdm_mod
    import af_analysis.clustering as _clust_mod

    try:
        data = _require_data()
    except RuntimeError as exc:
        return jsonify({"error": str(exc)}), 404

    payload = request.get_json(silent=True) or {}
    threshold = float(payload.get("threshold") or 2.0)
    align_selection = payload.get("align_selection") or "backbone"
    distance_selection = payload.get("distance_selection") or "backbone"
    rmsd_scale = bool(payload.get("rmsd_scale", False))

    # Drain stale progress events from any previous operation.
    while not _PROGRESS_QUEUE.empty():
        try:
            _PROGRESS_QUEUE.get_nowait()
        except queue.Empty:
            break

    _orig_clust = _clust_mod.tqdm
    _orig_auto = _tqdm_mod.auto.tqdm
    _clust_mod.tqdm = _TqdmStream
    _tqdm_mod.auto.tqdm = _TqdmStream

    try:
        cluster_result = _clust_mod.hierarchical(
            data.df,
            threshold=threshold,
            align_selection=align_selection,
            distance_selection=distance_selection,
            show_dendrogram=False,
            MDS_coors=True,
            rmsd_scale=rmsd_scale,
            return_universe=True,
            return_distance_matrix=True,
        )

        universes, distance_matrices = None, None
        if isinstance(cluster_result, tuple) and len(cluster_result) == 2:
            universes, distance_matrices = cluster_result
        elif isinstance(cluster_result, dict):
            universes = cluster_result

        if isinstance(universes, dict):
            STATE.cluster_universes = universes
    except _clust_mod.SelectionError as exc:
        _push_end_event()
        return jsonify({"error": str(exc), "details": traceback.format_exc()}), 400
    except Exception as exc:
        _clust_mod.tqdm = _orig_clust
        _tqdm_mod.auto.tqdm = _orig_auto
        _push_end_event()
        return (
            jsonify(
                {
                    "error": f"Clustering failed: {type(exc).__name__}: {exc}",
                    "details": traceback.format_exc(),
                }
            ),
            500,
        )
    finally:
        _clust_mod.tqdm = _orig_clust
        _tqdm_mod.auto.tqdm = _orig_auto

    _push_end_event()

    # Build per-query response using positional (reset) row indices so they
    # match the `row` field used by the table and structure endpoints.
    df = data.df.reset_index(drop=True)
    queries = []
    for query in df["query"].unique():
        qdf = df[df["query"] == query]
        points = []
        for pos_idx, row in qdf.iterrows():
            mds1 = row.get("MDS 1")
            mds2 = row.get("MDS 2")
            clust = row.get("cluster")
            if pd.isnull(mds1) or pd.isnull(mds2):
                continue
            points.append(
                {
                    "row": int(pos_idx),
                    "x": float(mds1),
                    "y": float(mds2),
                    "cluster": int(clust) if not pd.isnull(clust) else None,
                }
            )
        n_clusters = int(qdf["cluster"].dropna().nunique()) if "cluster" in qdf else 0
        dendrogram_data = None
        distmat_list = None
        dm = None  # reset per query: never reuse another query's matrix
        if distance_matrices and query in distance_matrices:
            # Keep the exact distance matrix for this query so client-side can reuse it.
            # distmat_list = distance_matrices[query].tolist()
            dm = np.array(distance_matrices[query])  # shape (n_valid, n_valid)
            distmat_list = dm.tolist()

        if dm is not None and len(points) >= 2 and dm.shape[0] == len(points):
            try:
                # dm already covers exactly the valid (non-null pdb) rows,
                # in the same order — no index remapping needed.
                Y = _ssd.squareform(dm, checks=False)
                Z = _sch.linkage(Y, method="average")
                dend = _sch.dendrogram(Z, no_plot=True)

                row_list = [p["row"] for p in points]
                dendrogram_data = {
                    "icoord": dend["icoord"],
                    "dcoord": dend["dcoord"],
                    # Map leaf positions back to the original positional row index.
                    "leaves": [int(row_list[i]) for i in dend["leaves"]],
                    "n": len(dend["leaves"]),
                    "threshold": threshold,
                }
                """
                if distmat_list is not None:
                    # Use the same distance matrix used for clustering to generate dendrogram.
                    valid_mask = (
                        qdf.get("MDS 1", pd.Series(dtype=float)).notnull()
                        & qdf.get("MDS 2", pd.Series(dtype=float)).notnull()
                    )
                    valid_idx = valid_mask[valid_mask].index.tolist()
                    # Convert to integer indices in query group (0..n-1) for matrix slicing:
                    valid_idx = [int(i) for i in range(len(qdf)) if valid_mask.iloc[i]]
                    if len(valid_idx) == len(points):
                        dm = np.array(distance_matrices[query])
                        dm = dm[np.ix_(valid_idx, valid_idx)]
                        Y = _ssd.squareform(dm, checks=False)
                    else:
                        mds_xy = np.array([[p["x"], p["y"]] for p in points])
                        Y = _ssd.pdist(mds_xy)
                else:
                    mds_xy = np.array([[p["x"], p["y"]] for p in points])
                    Y = _ssd.pdist(mds_xy)

                Z = _sch.linkage(Y, method="average")
                dend = _sch.dendrogram(Z, no_plot=True)
                row_list = [p["row"] for p in points]
                dendrogram_data = {
                    "icoord": dend["icoord"],
                    "dcoord": dend["dcoord"],
                    "leaves": [int(row_list[i]) for i in dend["leaves"]],
                    "n": len(dend["leaves"]),
                    "threshold": threshold,
                }
                """
            except Exception:
                pass

        queries.append(
            {
                "query": str(query),
                "points": points,
                "n_clusters": n_clusters,
                "dendrogram": dendrogram_data,
                "distance_matrix": distmat_list,
            }
        )

    return jsonify({"queries": queries})


@app.get("/api/superpose")
def api_superpose():
    """Return a multi-model PDB of selected rows, already aligned.

    Query params: query=<str>  rows=<comma-separated int indices>
    """
    import pandas as pd
    import pdb_cpp

    query = request.args.get("query", "")
    rows_str = request.args.get("rows", "")
    try:
        row_indices = [int(r) for r in rows_str.split(",") if r.strip()]
    except ValueError:
        return jsonify({"error": "Invalid rows parameter"}), 400

    if not row_indices:
        return jsonify({"error": "No rows specified"}), 400

    if query not in STATE.cluster_universes:
        return (
            jsonify(
                {
                    "error": "No clustering universe for this query. Run Clusterize first."
                }
            ),
            404,
        )

    coor, files = STATE.cluster_universes[query]

    try:
        data = _require_data()
    except RuntimeError as exc:
        return jsonify({"error": str(exc)}), 404

    df = data.df.reset_index(drop=True)

    # Map row indices → model indices in the superposed structures.
    frame_indices = []
    for row_idx in row_indices:
        if row_idx >= len(df):
            continue
        pdb_path = df.iloc[row_idx].get("pdb")
        if pd.isnull(pdb_path):
            continue
        try:
            frame_indices.append(files.index(str(pdb_path)))
        except ValueError:
            pass

    if not frame_indices:
        return jsonify({"error": "No valid frames found for specified rows"}), 404

    # Write aligned frames as a multi-model PDB via a temp file (the
    # pdb_cpp writer requires a real filename path).
    import tempfile, os

    tmp_fd, tmp_path = tempfile.mkstemp(suffix=".pdb")
    os.close(tmp_fd)
    try:
        models = coor.models
        selected = pdb_cpp.Coor()
        for fi in frame_indices:
            selected.add_Model(models[fi])
        if not selected.write(tmp_path):
            raise OSError(f"Could not write {tmp_path}")
        with open(tmp_path) as fh:
            pdb_text = fh.read()
    except Exception:
        return (
            jsonify(
                {
                    "error": "Failed to write superposed PDB",
                    "details": traceback.format_exc(),
                }
            ),
            500,
        )
    finally:
        try:
            os.unlink(tmp_path)
        except OSError:
            pass

    return jsonify(
        {
            "structure_text": pdb_text,
            "structure_format": "pdb",
            "n_frames": len(frame_indices),
        }
    )


@app.get("/api/align")
def api_align():
    """Return the structures of selected rows, superposed on the first one.

    Contrary to `/api/superpose`, no clustering is needed and the rows can
    belong to different queries.

    Query params: rows=<comma-separated int indices>
                  chain=<chain used for the superposition, default: all>
                  align=<0 to keep the original coordinates>
    """
    try:
        data = _require_data()
    except RuntimeError as exc:
        return jsonify({"error": str(exc)}), 404

    try:
        rows = [int(r) for r in request.args.get("rows", "").split(",") if r.strip()]
    except ValueError:
        return jsonify({"error": "Invalid rows parameter"}), 400
    if not rows:
        return jsonify({"error": "No rows specified"}), 400
    if min(rows) < 0 or max(rows) >= len(data.df):
        return jsonify({"error": "Model index out of range"}), 400

    models, chains = superpose_files(
        [data.df.iloc[row].get("pdb") for row in rows],
        chain=request.args.get("chain") or None,
        align=request.args.get("align", "1") != "0",
    )
    if all("error" in model for model in models):
        return jsonify({"error": models[0]["error"]}), 404
    return jsonify(
        {
            "models": [{"row": row, **model} for row, model in zip(rows, models)],
            "chains": chains,
        }
    )


def main(argv=None) -> int:
    import argparse

    parser = argparse.ArgumentParser(
        prog="af_analysis_gui",
        description="Launch the af_analysis web GUI.",
    )
    parser.add_argument(
        "directory",
        nargs="?",
        default=None,
        help="Path to the AlphaFold results directory to load on startup.",
    )
    parser.add_argument(
        "--host", default="127.0.0.1", help="Host to bind (default: 127.0.0.1)."
    )
    parser.add_argument(
        "--port", type=int, default=5000, help="Port to listen on (default: 5000)."
    )
    parser.add_argument(
        "--format",
        default=None,
        dest="fmt",
        help="Force a specific input format (default: auto-detect).",
    )
    args = parser.parse_args(argv)

    if args.directory:
        path = Path(args.directory).expanduser().resolve()
        try:
            if path.suffix.lower() == ".csv":
                data = af_analysis.Data(csv=str(path), verbose=True)
            else:
                data = af_analysis.Data(
                    directory=str(path), format=args.fmt, verbose=True
                )
            with STATE.lock:
                STATE.af_data = data
                STATE.last_error = ""
            print(f"Loaded {len(data.df)} models from {path}")
        except Exception:
            print(f"Warning: could not load '{path}':\n{traceback.format_exc()}")

    port = args.port
    max_tries = 10
    for attempt in range(max_tries):
        try:
            app.run(host=args.host, port=port, debug=False, threaded=True)
            break
        except OSError as exc:
            if "address already in use" in str(exc).lower() and attempt < max_tries - 1:
                print(f"Port {port} in use, trying {port + 1}...")
                port += 1
                continue
            raise

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
