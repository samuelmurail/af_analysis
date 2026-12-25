import seaborn as sns
import numpy as np
import matplotlib.pyplot as plt
import MDAnalysis as mda
import scipy.cluster.hierarchy  # import linkage, dendrogram, fcluster
import sklearn.manifold
import sklearn.decomposition
from MDAnalysis.analysis import align, diffusionmap, pca
from MDAnalysis.coordinates.memory import MemoryReader
import pandas as pd
import pdb_cpp
import inspect
import logging
import os
import shutil
import tempfile
from collections import Counter
from tqdm.auto import tqdm

# Autorship information
__author__ = "Alaa Reguei, Samuel Murail"
__copyright__ = "Copyright 2023, RPBS"
__credits__ = ["Samuel Murail", "Alaa Reguei"]
__license__ = "GNU General Public License version 2"
__version__ = "0.2.1"
__maintainer__ = "Samuel Murail"
__email__ = "samuel.murail@u-paris.fr"
__status__ = "Beta"


"""
The module contains functions to cluster AlphaFold models.
"""

# Logging
logger = logging.getLogger(__name__)


def _precomputed_mds(n_components=2):
    """Return an MDS estimator taking a precomputed distance matrix.

    Recent scikit-learn versions renamed `dissimilarity` to `metric` and added
    the `init` parameter. Values are set explicitly to keep the same behaviour
    (4 random initialisations) whatever the version.
    """
    kwargs = {"n_components": n_components, "n_init": 4}
    if "metric_mds" in inspect.signature(sklearn.manifold.MDS).parameters:
        kwargs.update(metric="precomputed", init="random")
    else:
        kwargs["dissimilarity"] = "precomputed"
    return sklearn.manifold.MDS(**kwargs)


def read_numerous_pdb(pdb_files, batch_size=1000):
    """Read a large number of PDB files in batches and combine
    them into a single MDAnalysis Universe.

    Discussed in:
    https://github.com/MDAnalysis/mdanalysis/issues/4590

    Parameters
    ----------
    pdb_files : list of str
        List of file paths to the PDB files to be read.
    batch_size : int, optional
        Number of PDB files to read in each batch. Default is 1000.

    Returns
    -------
    MDAnalysis.Universe
        A single MDAnalysis Universe containing the combined frames from all the PDB files.

    Notes
    -----
    - This function reads PDB files in batches to avoid memory issues.
    - Each batch of PDB files is loaded into a temporary Universe, and the positions of each frame
      are stored in a list.
    - The list of frames is then converted into a numpy array and used to create a new Universe with
      a MemoryReader, combining all the frames.

    Example
    -------
    >>> pdb_files = ['file1.pdb', 'file2.pdb', ...]
    >>> combined_universe = read_numerous_pdb(pdb_files, batch_size=1000)
    >>> print(combined_universe)
    """

    all_frames = []

    # Strip any spurious surrounding quotes that can appear when paths were
    # loaded from a CSV produced by tools that include Python string delimiters.
    pdb_files = [
        (
            f.strip("'\"")
            if isinstance(f, str)
            and len(f) >= 2
            and f[0] in ("'", '"')
            and f[-1] == f[0]
            else f
        )
        for f in pdb_files
    ]

    if any([pdb.endswith("cif") for pdb in pdb_files]):
        model = pdb_cpp.Coor(pdb_files[0])
        for file in pdb_files[1:]:
            local_model = pdb_cpp.Coor(file)
            assert (
                model.len == local_model.len
            ), "Different number of atoms between the pdb files"
            model.add_Model(local_model.models[0])
        # Write to a private temporary file and load all frames in memory so
        # the file can be removed (avoids clobbering ./tmp.pdb and races
        # between concurrent clusterings).
        tmp_dir = tempfile.mkdtemp(prefix="af_analysis_")
        tmp_pdb = os.path.join(tmp_dir, "models.pdb")
        try:
            model.write(tmp_pdb)
            u = mda.Universe(tmp_pdb, tmp_pdb)
            u.transfer_to_memory()
        finally:
            shutil.rmtree(tmp_dir, ignore_errors=True)
        return u

    for i in tqdm(
        range(0, len(pdb_files), batch_size),
        desc="reading_pdb",
        total=(len(pdb_files) + batch_size - 1) // batch_size,
    ):
        local_u = mda.Universe(pdb_files[0], pdb_files[i : i + batch_size])
        for ts in local_u.trajectory:
            all_frames.append(ts.positions.copy())
        del local_u

    # print("Convert to numpy")
    frames_array = np.array(all_frames)
    del all_frames

    # print(frames_array.shape)
    return mda.Universe(pdb_files[0], frames_array, format=MemoryReader, order="fac")


def scale(rms, d0=8.5):
    """Scaling RMS values.
    To avoid the problem of arbitrarily large RMS values that are essentially equally bad,
    this function scales RMS values using the inverse square scaling technique adapted
    from the S-score formula.

    [Sankar Basu, Björn Wallner https://doi.org/10.1371/journal.pone.0161879]

    Parameters
    ----------
    rms : float or numpy.ndarray
        RMS values as single values or matrix.

    d0 : float
        Scaling factor, fixed to 8.5 for LRMS.

    Returns
    -------
    rms_scale : float or numpy.ndarray
        Scaled RMS values as single values or matrix.
    """

    rms_scale = 1 / (1 + (rms / d0) ** 2)
    return rms_scale


def _check_selection(universe, selection, label):
    """Raise a `MDAnalysis.SelectionError` if a selection is invalid or empty.

    An empty selection is not an error for MDAnalysis, but would give null
    distances between all models.
    """
    try:
        n_atoms = universe.select_atoms(selection).n_atoms
    except mda.SelectionError as exc:
        raise mda.SelectionError(
            f"Invalid {label} selection '{selection}': {exc}"
        ) from exc
    if n_atoms == 0:
        raise mda.SelectionError(
            f"The {label} selection '{selection}' does not match any atom"
        )


def compute_distance_matrix(
    pdb_files,
    align_selection=None,
    distance_selection=None,
):
    """Compute distance matrix.

    This function computes the distance matrix of the different peptide chains.

    Parameters
    ----------
    pdb_files : list of str
        List of file paths to the PDB files to be read.
    align_selection : str, optional
        The selection string to align the protein chains (default is None or "backbone").
    distance_selection : str, optional
        The selection string to compute the distance matrix (default is None or "backbone").

    Returns
    -------
    None
        The function modifies the input DataFrame by appending the DistanceMatrix column, but does not return a value.
    """

    if align_selection is None and distance_selection is None:
        distance_selection = "backbone"
        align_selection = "backbone"
    elif align_selection is None:
        align_selection = distance_selection
    elif distance_selection is None:
        distance_selection = align_selection

    u = read_numerous_pdb(pdb_files)
    assert u.trajectory.n_frames == len(
        pdb_files
    ), f"Number of frames {u.trajectory.n_frames} different from number of files {len(pdb_files)}"

    _check_selection(u, align_selection, "align")
    _check_selection(u, distance_selection, "distance")

    logger.info("align structures")
    align.AlignTraj(u, u, select=align_selection, in_memory=True).run(verbose=True)

    logger.info("Compute distance Matrix")
    matrix = diffusionmap.DistanceMatrix(
        u,
        select=distance_selection,
    ).run(verbose=True)

    return matrix.results.dist_matrix, u


def hierarchical(
    df,
    threshold=2.0,
    align_selection=None,
    distance_selection=None,
    show_dendrogram=True,
    MDS_coors=True,
    rmsd_scale=False,
    return_universe=False,
    return_distance_matrix=False,
):
    """Clustering of AlphaFold models.

    After checking for the absence of missing values, the function starts by aligning the protein
    models using the `align_selection` variable or using `"backbone`" selection if not defined.

    Then, the function computes the distance matrix using the `distance_selection` variable or using
    the `align_selection` variable if not defined.

    The distance matrix can be scaled using the `scale` function if `rmsd_scale` is set to `True`.

    The function then computes the hierarchical clustering using the average linkage method and the
    distance matrix. The threshold value is used to cut the dendrogram and define the clusters.

    Optionally, this function can also plot the dendrogram of each PDB and the clusters distribution
    plot using the `clusters_distribution`.clust.hierarchical

    Multidimensional scaling coordinates can be computed from the distance matrix if `MDS_coors` is set
    to `True`.

    Parameters
    ----------
    df : pandas.DataFrame
        DataFrame containing AlphaFold data for the protein-peptide complex.
    threshold : float
        The value where to cut the dendrogram in order to define clusters.
    align_selection : str or dict, optional
        The selection string to align the protein chains (default is None).
    distance_selection : str or dict, optional
        The selection string to compute the distance matrix (default is None).
    show_dendrogram : bool, optional
        Whether to plot the different dendrograms of each PDB (default is `True`).
    MDS_coors : bool, optional
        Whether to compute Multidimensional scaling coordinates from the distance matrix (default is `True`).
    rmsd_scale : bool, optional
        Whether to scale the RMS values using the `scale` function (default is `False`).

    Returns
    -------
    None
        The function modifies the input DataFrame by appending the Cluster column, but does not return a value.
    """

    cluster_list = []
    MDS_1 = []
    MDS_2 = []
    universes = {} if return_universe else None
    distance_matrices = {} if return_distance_matrix else None

    query_list = df["query"].unique().tolist()

    if align_selection is None:
        align_selection = {pdb: "backbone" for pdb in query_list}
    elif isinstance(align_selection, str):
        align_selection = {pdb: align_selection for pdb in query_list}

    if distance_selection is None:
        distance_selection = {pdb: "backbone" for pdb in query_list}
    elif isinstance(distance_selection, str):
        distance_selection = {pdb: distance_selection for pdb in query_list}

    # Row positions (not labels, in case the index has duplicates) of the
    # models clustered for each query, so that results are written back to the
    # right rows whatever the row order and the missing pdb files.
    row_positions = []

    for pdb in tqdm(query_list, total=len(query_list), desc="clustering"):
        query_mask = ((df["query"] == pdb) & df["pdb"].notna()).to_numpy()
        row_positions += np.flatnonzero(query_mask).tolist()
        files = df["pdb"].to_numpy()[query_mask].tolist()

        logger.info("Read all structures")
        try:
            dist_matrix, u = compute_distance_matrix(
                files,
                align_selection=align_selection[pdb],
                distance_selection=distance_selection[pdb],
            )
        except mda.SelectionError as exc:
            raise mda.SelectionError(f"{exc} (query: {pdb})") from exc

        if rmsd_scale:
            dist_matrix = 1 - scale(dist_matrix)
            # Ensure a valid distance matrix for clustering:
            np.fill_diagonal(dist_matrix, 0.0)
            dist_matrix = np.clip(dist_matrix, 0.0, None)
            dist_matrix = 0.5 * (dist_matrix + dist_matrix.T)

        if return_universe:
            universes[pdb] = (u, list(files))
        if return_distance_matrix:
            distance_matrices[pdb] = dist_matrix.copy()

        logger.info(f"Max RMSD is {np.max(dist_matrix):.2f} A")

        logger.info("Compute Linkage clustering")
        h, _ = dist_matrix.shape
        Z = scipy.cluster.hierarchy.linkage(
            dist_matrix[np.triu_indices(h, 1)], method="average"
        )
        cluster_list += scipy.cluster.hierarchy.fcluster(
            Z, float(threshold), criterion="distance"
        ).tolist()

        logger.info(f"{len(np.unique(cluster_list))} clusters founded for {pdb}")

        # Add Multidimensional scaling coordinates from the distance matrix
        if MDS_coors:
            mds = _precomputed_mds(n_components=2)
            coordinates = mds.fit_transform(dist_matrix)
            MDS_1 += coordinates.T[0].tolist()
            MDS_2 += coordinates.T[1].tolist()

        # PCA analysis don't add any information:
        # pca = sklearn.decomposition.PCA(n_components=2)  # n_components defines how many principal components you want
        # pca_result = pca.fit_transform(coordinates)
        # coordinates = pca_result
        # print(pca_result)

        if show_dendrogram:
            # plot the dendrogram with the threshold line
            plt.figure()
            scipy.cluster.hierarchy.dendrogram(Z, color_threshold=float(threshold))
            plt.axhline(float(threshold), color="k", ls="--")
            plt.title("Hierarchical Cluster Dendrogram -{}".format(pdb))
            plt.xlabel("Data Point Indexes")
            plt.ylabel("Distance")
            plt.show()

    def _scatter(values):
        column = [None] * len(df)
        for pos, value in zip(row_positions, values):
            column[pos] = value
        return column

    df["cluster"] = _scatter(reorder_by_size(cluster_list))
    df["cluster"] = df["cluster"].astype("category")
    if MDS_coors:
        df["MDS 1"] = _scatter(MDS_1)
        df["MDS 2"] = _scatter(MDS_2)

    if return_universe and return_distance_matrix:
        return universes, distance_matrices
    if return_universe:
        return universes
    if return_distance_matrix:
        return distance_matrices
    return None


def reorder_by_size(clust_list):
    """Reorder clusters by size.

    This function reorders the clusters by size, with the largest cluster first.

    Parameters
    ----------
    clust_list : list
        List of clusters.

    Returns
    -------
    list
        The reordered list of clusters.
    """

    # Step 1: Count the occurrences of each cluster
    cluster_counts = Counter(clust_list)

    # Step 2: Sort clusters by frequency (most frequent first)
    sorted_clusters_by_frequency = [
        cluster for cluster, count in cluster_counts.most_common()
    ]

    # Step 3: Create a mapping from old cluster labels to new ones
    cluster_mapping = {
        old: new for new, old in enumerate(sorted_clusters_by_frequency, start=1)
    }
    # Treat None as a special case: it should be mapped to None
    if None in cluster_mapping:
        cluster_mapping[None] = None

    # Step 4: Relabel the clusters using the mapping
    reordered_clusters = [cluster_mapping[cluster] for cluster in clust_list]

    return reordered_clusters
