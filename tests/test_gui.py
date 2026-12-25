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
        "/api/ipsae2",
        "/api/reactifptm",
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


def test_load_warns_when_the_results_hold_no_pae(client):
    """Loading results without PAE answers a warning for the banner."""
    res = client.post(
        "/api/load",
        json={"directory": os.path.join(TEST_FILE_PATH, "chai1_prot_dna_ligand")},
    )
    assert res.status_code == 200
    warning = res.get_json()["warning"]
    assert "No PAE file" in warning
    # The reason names what that program writes.
    assert "Chai-1" in warning

    # A dataset with a PAE for every model is not flagged.
    res = client.post("/api/load", json={"directory": AF3_DIR, "format": "AF3_local"})
    assert res.get_json()["warning"] is None


def test_pae_warning_counts_the_models_without_pae():
    """Some models with a PAE and some without: the warning says how many."""
    my_data = af_analysis.Data(AF3_DIR, format="AF3_local", verbose=False)
    assert flask_app._pae_warning(my_data) is None

    my_data.df.loc[my_data.df.index[:2], "data_file"] = None
    warning = flask_app._pae_warning(my_data)
    assert warning.startswith("2 of the 5 models have no PAE file")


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

    res = loaded_client.post("/api/compute", json={"score": "ipSAE2", "pae_cutoff": 10})
    assert {"ipSAE2", "ipSAE2_A_B", "ipSAE2_matrix"} <= set(
        res.get_json()["columns_added"]
    )

    table = loaded_client.get("/api/table").get_json()
    assert table["has_lis"] and table["has_lia"]
    res = loaded_client.post("/api/compute", json={"score": "reactifpTM"})
    assert {"reactifpTM", "reactifpTM_A_B", "reactifpTM_matrix"} <= set(
        res.get_json()["columns_added"]
    )

    for url in [
        "/api/lis",
        "/api/lia",
        "/api/iptm_d0",
        "/api/ipsae",
        "/api/ipsae2",
        "/api/reactifptm",
    ]:
        payload = loaded_client.get(f"{url}?index=0").get_json()
        assert payload["chain_ids"] == ["A", "B"], url
        assert len(payload["lis"]) == 2, url


@pytest.mark.parametrize(
    "score, column",
    [
        ("pdockq", "pdockq"),
        ("mpdockq", "mpdockq"),
        ("iptm_d0_interface", "ipTM_interface_A_B"),
        ("iplddt", "iplddt_A_B"),
        ("chain_plddt", "plddt_A"),
        ("PAE_matrix", "PAE_fun"),
    ],
)
def test_compute_other_scores(loaded_client, score, column):
    """Every score of the Compute dialog runs and adds its columns."""
    res = loaded_client.post("/api/compute", json={"score": score})
    assert res.status_code == 200, res.get_json()
    assert column in res.get_json()["columns_added"]


def test_compute_several_scores_in_one_request(loaded_client):
    """The dialog sends every checked score at once, read once per model."""
    from af_analysis.analysis import pae as pae_module

    reads = []
    original = pae_module.get_pae
    pae_module.get_pae = lambda path: (reads.append(path), original(path))[1]
    try:
        res = loaded_client.post(
            "/api/compute",
            json={
                "scores": ["pdockq", "LIS_LIA", "iptm_d0", "ipSAE2"],
                "params": {
                    "LIS_LIA": {"pae_cutoff": 12, "dist_cutoff": 8},
                    "iptm_d0": {"pae_cutoff": 10},
                    "ipSAE2": {"pae_cutoff": 10},
                },
            },
        )
    finally:
        pae_module.get_pae = original

    assert res.status_code == 200, res.get_json()
    added = set(res.get_json()["columns_added"])
    assert {
        "pdockq",
        "LIS",
        "cLIS",
        "ipTM_d0_matrix",
        "ipSAE_matrix",
        "ipSAE2",
    } <= added
    # The PAE of each model is read once, not once per score.
    assert len(reads) == len(flask_app.STATE.af_data.df)


def test_compute_rejects_an_unknown_score_of_a_batch(loaded_client):
    res = loaded_client.post("/api/compute", json={"scores": ["pdockq", "nope"]})
    assert res.status_code == 400
    assert "nope" in res.get_json()["error"]


def test_compute_plan_only_passes_the_cutoffs_of_each_step():
    """Each step gets the cutoffs it takes, and no other."""
    steps, params = flask_app._compute_plan(
        ["LIS_LIA", "iptm_d0"],
        {"LIS_LIA": {"pae_cutoff": 11, "dist_cutoff": 7}, "iptm_d0": {"pae_cutoff": 9}},
    )
    assert steps == ["LIS", "cLIS", "ipTM_d0", "ipSAE"]
    assert params == {
        "LIS": {"pae_cutoff": 11.0},
        "cLIS": {"pae_cutoff": 11.0, "dist_cutoff": 7.0},
        "ipSAE": {"pae_cutoff": 9.0},
    }


def test_compute_without_pae_skips_and_explains(loaded_client):
    """Without PAE, the scores that need it are reported, the others run."""
    flask_app.STATE.af_data.df = flask_app.STATE.af_data.df.drop(columns=["data_file"])

    res = loaded_client.post(
        "/api/compute", json={"scores": ["pdockq", "pdockq2", "ipSAE2"]}
    )
    assert res.status_code == 200, res.get_json()
    payload = res.get_json()

    # The score that only needs the structure is computed.
    assert "pdockq" in payload["columns_added"]
    assert set(payload["skipped"]) == {"pdockq2", "ipSAE2"}
    assert "PAE" in payload["skipped"]["pdockq2"]


def test_compute_failure_is_reported(loaded_client, monkeypatch):
    """An unexpected error still answers 500, with the traceback."""
    from af_analysis import analysis as ana

    def boom(*args, **kwargs):
        raise RuntimeError("boom")

    monkeypatch.setattr(ana, "compute", boom)
    res = loaded_client.post("/api/compute", json={"score": "pdockq2"})
    assert res.status_code == 500
    assert res.get_json()["error"] == "Computation failed"
    assert "boom" in res.get_json()["details"]


def test_cluster_and_superpose(loaded_client, tmp_path):
    import numpy as np
    import pdb_cpp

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

    # The written models are superposed, and in the requested order: their RMSD
    # without any further superposition are the ones of the distance matrix.
    order = [2, 0, 1]
    rows = ",".join(str(first["points"][i]["row"]) for i in order)
    sup = loaded_client.get(f"/api/superpose?query={first['query']}&rows={rows}")
    path = tmp_path / "superposed.pdb"
    path.write_text(sup.get_json()["structure_text"])
    coor = pdb_cpp.Coor(str(path))
    index = coor.get_index_select("backbone")
    xyz = [model.xyz[index] for model in coor.models]
    for i, j in [(0, 1), (0, 2), (1, 2)]:
        rmsd = np.sqrt(((xyz[i] - xyz[j]) ** 2).sum(axis=1).mean())
        expected = first["distance_matrix"][order[i]][order[j]]
        assert rmsd == pytest.approx(expected, abs=2e-3)

    assert loaded_client.get("/api/superpose?query=x&rows=a").status_code == 400
    assert loaded_client.get("/api/superpose?query=x&rows=").status_code == 400
    assert loaded_client.get("/api/superpose?query=x&rows=0").status_code == 404
    res = loaded_client.get(f"/api/superpose?query={first['query']}&rows=99")
    assert res.status_code == 404


def _coordinates(model, tmp_path):
    import numpy as np
    import pdb_cpp

    ext = "pdb" if model["structure_format"] == "pdb" else "cif"
    path = tmp_path / f"model_{model['row']}.{ext}"
    path.write_text(model["structure_text"])
    coor = pdb_cpp.Coor(str(path))
    mask = np.array(coor.name_str) == "CA"
    return np.asarray(coor.xyz)[mask], np.array(coor.chain_str)[mask]


def test_align_without_clustering(loaded_client, tmp_path):
    import numpy as np

    df = flask_app.STATE.af_data.df
    query = df["query"].value_counts().index[0]
    rows = np.flatnonzero(df["query"] == query).tolist()
    url = "/api/align?rows=" + ",".join(map(str, rows))

    payload = loaded_client.get(url).get_json()
    models = payload["models"]
    assert payload["chains"] == ["A", "B"]
    assert [m["row"] for m in models] == rows
    assert models[0]["reference"] and models[0]["rmsd"] is None
    # The reference is returned untouched.
    raw = loaded_client.get(f"/api/structure?index={rows[0]}").get_json()
    assert models[0]["structure_text"] == raw["structure_text"]

    ref_xyz, ref_chain = _coordinates(models[0], tmp_path)
    for model in models[1:]:
        assert model["aligned"] and model["n_aligned"] == len(ref_xyz)
        xyz, _ = _coordinates(model, tmp_path)
        rmsd = np.sqrt(((xyz - ref_xyz) ** 2).sum(axis=1).mean())
        assert rmsd == pytest.approx(model["rmsd"], abs=1e-2)

    # Aligning on one chain gives the lowest RMSD on this chain.
    on_a = loaded_client.get(url + "&chain=A").get_json()["models"][1]
    assert on_a["n_aligned"] == (ref_chain == "A").sum()
    xyz_all, _ = _coordinates(models[1], tmp_path)
    all_on_a = np.sqrt(((xyz_all - ref_xyz)[ref_chain == "A"] ** 2).sum(axis=1).mean())
    assert on_a["rmsd"] <= all_on_a + 1e-3

    # Without alignment, the original coordinates are kept.
    off = loaded_client.get(url + "&align=0").get_json()["models"][1]
    raw = loaded_client.get(f"/api/structure?index={rows[1]}").get_json()
    assert off["aligned"] is False
    assert off["structure_text"] == raw["structure_text"]


def test_align_errors(loaded_client):
    assert loaded_client.get("/api/align?rows=").status_code == 400
    assert loaded_client.get("/api/align?rows=a").status_code == 400
    assert loaded_client.get("/api/align?rows=0,99").status_code == 400
    assert loaded_client.get("/api/align?rows=-1").status_code == 400

    # A missing file is reported for its row only, the next one is the reference.
    flask_app.STATE.af_data.df.loc[0, "pdb"] = None
    models = loaded_client.get("/api/align?rows=0,1,2").get_json()["models"]
    assert "error" in models[0]
    assert models[1]["reference"] is True
    assert loaded_client.get("/api/align?rows=0").status_code == 404


@pytest.mark.parametrize("ext", ["pdb", "cif"])
def test_superpose_recovers_rigid_motion(ext, tmp_path):
    """A moved copy goes back on the original, all other fields unchanged."""
    import glob

    import numpy as np

    from af_analysis_gui import superpose

    pattern = {
        "pdb": "beta_amyloid_dimer_cf_1.5.5/*.pdb",
        "cif": "fold_test_protein_arn_atp_mn/*.cif",
    }[ext]
    source = sorted(glob.glob(os.path.join(TEST_FILE_PATH, pattern)))[0]
    with open(source) as handle:
        text = handle.read()
    c, s = np.cos(1.0), np.sin(1.0)
    rotation = np.array([[c, s, 0], [-s, c, 0], [0, 0, 1]])
    file_format = superpose.structure_format(source)
    moved = tmp_path / f"moved.{ext}"
    moved.write_text(
        superpose.transform_text(text, file_format, rotation, np.array([5, -3, 8]))
    )

    (_, model), _ = superpose.superpose_files([source, str(moved)])
    assert model["rmsd"] < 0.01
    back = model["structure_text"].splitlines()
    assert len(back) == len(text.splitlines())
    n_atoms = 0
    for old, new in zip(text.splitlines(), back):
        if not old.startswith(("ATOM", "HETATM")):
            assert old == new
            continue
        n_atoms += 1
        if ext == "pdb":
            assert (old[:30], old[54:]) == (new[:30], new[54:])
            old = [old[k : k + 8] for k in (30, 38, 46)]
            new = [new[k : k + 8] for k in (30, 38, 46)]
        else:
            old, new = old.split(), new.split()
        for a, b in zip(old, new):
            assert a == b or float(a) == pytest.approx(float(b), abs=0.01)
    assert n_atoms > 0


def test_superpose_different_sequences(loaded_client, tmp_path):
    """Related sequences are matched by alignment, unrelated ones are not."""
    import glob

    from af_analysis_gui import superpose

    pattern = os.path.join(TEST_FILE_PATH, "beta_amyloid_dimer_cf_1.5.5/*.pdb")
    source = sorted(glob.glob(pattern))[0]
    truncated = tmp_path / "truncated.pdb"
    with open(source) as handle:
        truncated.write_text(
            "".join(
                line
                for line in handle
                if not (line.startswith("ATOM") and int(line[22:26]) <= 5)
            )
        )
    (_, model), _ = superpose.superpose_files([source, str(truncated)])
    assert model["n_aligned"] == 2 * 37
    assert model["rmsd"] < 0.01

    # Two unrelated proteins of the dataset: no meaningless superposition.
    df = flask_app.STATE.af_data.df
    rows = df.drop_duplicates("query").index.tolist()
    assert len(rows) == 2
    url = f"/api/align?rows={rows[0]},{rows[1]}"
    model = loaded_client.get(url).get_json()["models"][1]
    assert model["aligned"] is False and model["rmsd"] is None


PNG_FORMATS = [
    ("af3_local_prot_pep_complex", "AF3_local", 5),
    ("boltz2_results_prot_dna_ligand", None, 1),
    ("chai1_prot_dna_ligand", None, 5),
    ("fold_test_protein_arn_atp_mn", None, 5),
    ("protenix_prot_dna_ligand", None, 2),
]


@pytest.mark.parametrize("name, fmt, n_models", PNG_FORMATS)
def test_export_plots(client, tmp_path, name, fmt, n_models):
    import shutil

    results = tmp_path / name
    shutil.copytree(os.path.join(TEST_FILE_PATH, name), results)
    load = {"directory": str(results), "format": fmt or "auto"}
    assert client.post("/api/load", json=load).get_json()["rows"] == n_models

    res = client.post("/api/export_plots").get_json()
    assert res["errors"] == []
    plot_dir = results.resolve() / "af_analysis_plots"
    assert res["directory"] == str(plot_dir)
    assert res["counts"]["pLDDT"] == n_models
    files = sorted(plot_dir.iterdir())
    assert len(files) == sum(res["counts"].values())
    assert all(f.read_bytes().startswith(b"\x89PNG") for f in files)

    # The sub-folder does not disturb the next loading of the results.
    assert client.post("/api/load", json=load).get_json()["rows"] == n_models


def test_export_plots_matrices_and_errors(client, tmp_path, monkeypatch):
    import shutil

    from af_analysis_gui import export_plots

    assert client.post("/api/export_plots").status_code == 404

    results = tmp_path / "results"
    shutil.copytree(AF3_DIR, results)
    client.post("/api/load", json={"directory": str(results), "format": "AF3_local"})
    counts = client.post("/api/export_plots").get_json()["counts"]
    assert counts["PAE"] == 5 and counts["LIS"] == counts["ipSAE"] == 0

    for score in ("LIS_LIA", "iptm_d0", "ipSAE2", "reactifpTM"):
        assert client.post("/api/compute", json={"score": score}).status_code == 200
    flask_app.STATE.af_data.df.loc[0, "data_file"] = "/does/not/exist.json"
    res = client.post("/api/export_plots").get_json()
    # A missing file only affects its own plot.
    assert res["counts"] == {
        "pLDDT": 5,
        "PAE": 4,
        "LIS": 5,
        "cLIS": 5,
        "ipTM_d0": 5,
        "ipSAE": 5,
        "ipSAE2": 5,
        "reactifpTM": 5,
    }
    assert len(res["errors"]) == 1 and "M0 PAE" in res["errors"][0]

    # Merged datasets have no directory.
    merged = af_analysis.data.concat_data([flask_app.STATE.af_data])
    assert export_plots.default_plot_dir(merged).name == "af_analysis_plots"

    def fail(*args, **kwargs):
        raise PermissionError("read-only")

    monkeypatch.setattr(flask_app, "export_plots", fail)
    res = client.post("/api/export_plots")
    assert res.status_code == 500 and "read-only" in res.get_json()["error"]


@pytest.mark.parametrize("label", ["align", "distance"])
@pytest.mark.parametrize(
    "selection, message",
    [("backbon", "unknown keyword"), ("chainID Z", "does not match any atom")],
)
def test_cluster_selection_error(loaded_client, label, selection, message):
    res = loaded_client.post("/api/cluster", json={f"{label}_selection": selection})
    assert res.status_code == 400
    error = res.get_json()["error"]
    assert message in error and f"{label} selection '{selection}'" in error
    assert "(query: 6zn2_a_b_no_peptide_msa_can)" in error
    # The dataset is left unchanged.
    assert "cluster" not in flask_app.STATE.af_data.df.columns


def test_cluster_failure_is_reported(loaded_client):
    flask_app.STATE.af_data.df.loc[0, "pdb"] = "/does/not/exist.cif"
    res = loaded_client.post("/api/cluster", json={})
    assert res.status_code == 500
    assert res.get_json()["error"].startswith("Clustering failed: ")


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


def test_stream_progress_patches_every_module():
    """Each af_analysis module binds its own tqdm: all of them are patched."""
    from af_analysis.analysis import dockq, pipeline
    from af_analysis import data as af_data

    modules = [pipeline, dockq, af_data]
    originals = [module.tqdm for module in modules]
    with flask_app._stream_progress():
        assert all(module.tqdm is flask_app._TqdmStream for module in modules)
    assert [module.tqdm for module in modules] == originals


def test_compute_reports_progress(loaded_client):
    """Computing a score streams progress events to the browser."""
    _drain()
    assert (
        loaded_client.post("/api/compute", json={"score": "pdockq2"}).status_code == 200
    )
    events = []
    while not flask_app._PROGRESS_QUEUE.empty():
        events.append(flask_app._PROGRESS_QUEUE.get_nowait())
    assert any(event.get("desc") for event in events if not event.get("done"))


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
