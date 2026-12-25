#!/usr/bin/env python3
# coding: utf-8

import os
import queue

import pytest

flask = pytest.importorskip("flask")

import af_analysis
from af_analysis import analysis
from af_analysis_gui import flask_app

from .data_files import TEST_FILE_PATH


def _drain():
    while True:
        try:
            flask_app._PROGRESS_QUEUE.get_nowait()
        except queue.Empty:
            return


def test_push_end_event_never_raises_on_full_queue():
    _drain()
    for _ in range(flask_app._PROGRESS_QUEUE.maxsize):
        flask_app._PROGRESS_QUEUE.put_nowait({"desc": "x", "n": 0, "total": 0})
    assert flask_app._PROGRESS_QUEUE.full()

    flask_app._push_end_event()

    events = []
    while not flask_app._PROGRESS_QUEUE.empty():
        events.append(flask_app._PROGRESS_QUEUE.get_nowait())
    assert events[-1]["desc"] == "__end__"


def test_lia_endpoint_reads_clis_column():
    data_path = os.path.join(TEST_FILE_PATH, "af3_local_prot_pep_complex")
    my_data = af_analysis.Data(data_path, format="AF3_local", verbose=False)
    analysis.cLIS_matrix(my_data)

    old = flask_app.STATE.af_data
    flask_app.STATE.af_data = my_data
    try:
        client = flask_app.app.test_client()
        res = client.get("/api/lia?index=0")
        assert res.status_code == 200
        assert res.get_json()["label"] == "cLIS (LIA)"
        table = client.get("/api/table").get_json()
        assert table["has_lia"] is True
    finally:
        flask_app.STATE.af_data = old


# ── End-to-end endpoint tests ──────────────────────────────────────────────

AF3_DIR = os.path.join(TEST_FILE_PATH, "af3_local_prot_pep_complex")


@pytest.fixture
def client():
    """Flask test client with a clean app state, restored afterwards."""
    old_data = flask_app.STATE.af_data
    old_univ = flask_app.STATE.cluster_universes
    flask_app.STATE.af_data = None
    flask_app.STATE.cluster_universes = {}
    _drain()
    try:
        yield flask_app.app.test_client()
    finally:
        flask_app.STATE.af_data = old_data
        flask_app.STATE.cluster_universes = old_univ
        _drain()


@pytest.fixture
def loaded_client(client):
    res = client.post("/api/load", json={"directory": AF3_DIR, "format": "AF3_local"})
    assert res.status_code == 200, res.get_json()
    return client


def test_index_and_favicon(client):
    assert client.get("/").status_code == 200
    assert client.get("/favicon.ico").status_code == 200


def test_endpoints_without_data_return_404(client):
    health = client.get("/api/health").get_json()
    assert health["loaded"] is False and health["rows"] == 0
    for url in [
        "/api/table",
        "/api/row/0",
        "/api/plddt",
        "/api/pae",
        "/api/lis",
        "/api/lia",
        "/api/iptm_d0",
        "/api/ipsae",
        "/api/structure",
        "/api/export_csv",
    ]:
        assert client.get(url).status_code == 404, url
    assert client.post("/api/compute", json={"score": "pdockq2"}).status_code == 404
    assert client.post("/api/cluster", json={}).status_code == 404


def test_load_errors(client):
    assert client.post("/api/load", json={}).status_code == 400
    res = client.post("/api/load", json={"directory": "/does/not/exist"})
    assert res.status_code == 500
    assert res.get_json()["error"] == "Failed to load dataset"
    # The end marker is always queued, even on failure.
    events = []
    while not flask_app._PROGRESS_QUEUE.empty():
        events.append(flask_app._PROGRESS_QUEUE.get_nowait())
    assert events[-1]["desc"] == "__end__"


def test_load_and_merge(loaded_client):
    health = loaded_client.get("/api/health").get_json()
    assert health["loaded"] is True and health["rows"] == 5

    res = loaded_client.post(
        "/api/load",
        json={"directory": AF3_DIR, "format": "AF3_local", "reset_dataset": False},
    )
    assert res.get_json()["rows"] == 10


def test_load_csv(client, tmp_path):
    my_data = af_analysis.Data(AF3_DIR, format="AF3_local", verbose=False)
    csv_path = tmp_path / "data.csv"
    my_data.export_csv(str(csv_path))
    res = client.post("/api/load", json={"csv": str(csv_path)})
    assert res.status_code == 200
    assert res.get_json()["rows"] == 5


def test_browse(client, tmp_path):
    (tmp_path / "sub").mkdir()
    (tmp_path / ".hidden").mkdir()
    (tmp_path / "a.csv").write_text("x\n")
    (tmp_path / "b.txt").write_text("x\n")

    payload = client.get(f"/api/browse?path={tmp_path}").get_json()
    assert payload["dirs"] == ["sub"]
    assert payload["csvs"] == ["a.csv"]

    # A file path browses its parent directory.
    payload = client.get(f"/api/browse?path={tmp_path / 'b.txt'}").get_json()
    assert payload["path"] == str(tmp_path.resolve())

    assert client.get("/api/browse").status_code == 200


def test_table_row_and_panels(loaded_client):
    table = loaded_client.get("/api/table").get_json()
    assert len(table["rows"]) == 5
    assert "query" in table["columns"]
    assert table["has_lis"] is False

    row = loaded_client.get("/api/row/0").get_json()
    assert row["row"] == 0 and "query" in row["data"]
    assert loaded_client.get("/api/row/99").status_code in (400, 404)

    plddt = loaded_client.get("/api/plddt?index=0").get_json()
    assert len(plddt["plddt"]) == len(plddt["residues"]) > 0
    assert plddt["chain_ids"] == ["A", "B"]

    pae = loaded_client.get("/api/pae?index=0").get_json()
    assert len(pae["pae"]) > 0

    structure = loaded_client.get("/api/structure?index=0").get_json()
    assert structure["structure_format"] == "mmcif"
    assert len(structure["structure_text"]) > 0

    for url in ["/api/plddt", "/api/pae", "/api/structure", "/api/lis", "/api/lia"]:
        assert loaded_client.get(f"{url}?index=99").status_code == 400, url

    # Matrices are not computed yet.
    for url in ["/api/lis", "/api/lia", "/api/iptm_d0", "/api/ipsae"]:
        assert loaded_client.get(f"{url}?index=0").status_code == 404, url

    res = loaded_client.get("/api/export_csv")
    assert res.mimetype == "text/csv"
    assert b"query" in res.data.splitlines()[0]


def test_structure_missing_file(loaded_client):
    flask_app.STATE.af_data.df.loc[0, "pdb"] = None
    assert loaded_client.get("/api/structure?index=0").status_code == 404
    flask_app.STATE.af_data.df.loc[1, "pdb"] = "/does/not/exist.cif"
    assert loaded_client.get("/api/structure?index=1").status_code == 404


def test_compute_scores(loaded_client):
    assert loaded_client.post("/api/compute", json={"score": "nope"}).status_code == 400

    res = loaded_client.post("/api/compute", json={"score": "pdockq2"})
    assert res.status_code == 200
    assert "pdockq2_A" in res.get_json()["columns_added"]

    res = loaded_client.post(
        "/api/compute",
        json={"score": "LIS_LIA", "pae_cutoff": 12, "dist_cutoff": 8},
    )
    assert {"LIS", "cLIS"} <= set(res.get_json()["columns_added"])

    res = loaded_client.post(
        "/api/compute", json={"score": "iptm_d0", "pae_cutoff": 10}
    )
    added = set(res.get_json()["columns_added"])
    assert {"ipTM_d0_matrix", "ipSAE_matrix"} <= added

    table = loaded_client.get("/api/table").get_json()
    assert table["has_lis"] and table["has_lia"]
    for url in ["/api/lis", "/api/lia", "/api/iptm_d0", "/api/ipsae"]:
        payload = loaded_client.get(f"{url}?index=0").get_json()
        assert payload["chain_ids"] == ["A", "B"], url
        assert len(payload["lis"]) == 2, url


def test_compute_failure_is_reported(loaded_client):
    flask_app.STATE.af_data.df = flask_app.STATE.af_data.df.drop(columns=["data_file"])
    res = loaded_client.post("/api/compute", json={"score": "pdockq2"})
    assert res.status_code == 500
    assert res.get_json()["error"] == "Computation failed"


def test_cluster_and_superpose(loaded_client):
    res = loaded_client.post(
        "/api/cluster", json={"threshold": 2.0, "rmsd_scale": False}
    )
    assert res.status_code == 200, res.get_json()
    queries = res.get_json()["queries"]
    assert len(queries) == 2
    first = next(q for q in queries if len(q["points"]) == 3)
    assert first["dendrogram"]["n"] == 3
    assert sorted(first["dendrogram"]["leaves"]) == [p["row"] for p in first["points"]]

    rows = ",".join(str(p["row"]) for p in first["points"])
    sup = loaded_client.get(f"/api/superpose?query={first['query']}&rows={rows}")
    assert sup.status_code == 200
    assert sup.get_json()["n_frames"] == 3
    assert sup.get_json()["structure_text"].count("ENDMDL") == 3

    assert loaded_client.get("/api/superpose?query=x&rows=a").status_code == 400
    assert loaded_client.get("/api/superpose?query=x&rows=").status_code == 400
    assert loaded_client.get("/api/superpose?query=x&rows=0").status_code == 404
    res = loaded_client.get(f"/api/superpose?query={first['query']}&rows=99")
    assert res.status_code == 404


def test_cluster_failure_is_reported(loaded_client):
    res = loaded_client.post(
        "/api/cluster", json={"align_selection": "not a valid selection ((("}
    )
    assert res.status_code == 500


def test_progress_stream_ends_on_end_marker(client):
    flask_app._PROGRESS_QUEUE.put_nowait({"desc": "step", "n": 1, "total": 2})
    flask_app._push_end_event()
    res = client.get("/api/progress/stream")
    body = res.get_data(as_text=True)
    assert '"desc": "step"' in body
    assert body.rstrip().endswith('"done": true}')


def test_tqdm_stream_pushes_progress():
    _drain()
    bar = flask_app._TqdmStream(range(3), desc="work")
    assert list(bar) == [0, 1, 2]
    bar.update()
    bar.close()
    events = []
    while not flask_app._PROGRESS_QUEUE.empty():
        events.append(flask_app._PROGRESS_QUEUE.get_nowait())
    assert events and all(e["desc"] == "work" for e in events)


def test_normalize_for_json():
    import numpy as np

    norm = flask_app._normalize_for_json
    assert norm(np.float64(1.5)) == 1.5
    assert norm(float("nan")) is None
    assert norm(np.array([1, 2])) == [1, 2]
    assert norm({"a": np.int64(3)}) == {"a": 3}


def test_main_loads_directory_and_runs(monkeypatch, capsys):
    calls = []
    monkeypatch.setattr(flask_app.app, "run", lambda **kw: calls.append(kw))
    old = flask_app.STATE.af_data
    try:
        assert flask_app.main([AF3_DIR, "--format", "AF3_local", "--port", "5123"]) == 0
        assert calls[0]["port"] == 5123
        assert len(flask_app.STATE.af_data.df) == 5
        # A bad path only prints a warning.
        assert flask_app.main(["/does/not/exist"]) == 0
        assert "could not load" in capsys.readouterr().out
    finally:
        flask_app.STATE.af_data = old


def test_main_retries_when_port_in_use(monkeypatch):
    ports = []

    def fake_run(**kw):
        ports.append(kw["port"])
        if len(ports) == 1:
            raise OSError("Address already in use")

    monkeypatch.setattr(flask_app.app, "run", fake_run)
    assert flask_app.main(["--port", "6000"]) == 0
    assert ports == [6000, 6001]
