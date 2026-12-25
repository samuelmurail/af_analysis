import seaborn as sns
import numpy as np
import matplotlib.pyplot as plt
import scipy.cluster.hierarchy  # import linkage, dendrogram, fcluster
import scipy.spatial.distance
import sklearn.manifold
import sklearn.decomposition
import pandas as pd
import pdb_cpp
import inspect
import logging
import re
from collections import Counter
from tqdm.auto import tqdm

# Autorship information
__author__ = "Alaa Reguei, Samuel Murail"
__copyright__ = "Copyright 2023, RPBS"
__credits__ = ["Samuel Murail", "Alaa Reguei"]
__license__ = "GNU General Public License version 2"
__version__ = "0.3.0"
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


class SelectionError(ValueError):
    """Raised when an atom selection is invalid or does not match any atom."""


def read_numerous_pdb(pdb_files):
    """Read structure files and combine them into a single multi-model `Coor`.

    Parameters
    ----------
    pdb_files : list of str
        List of file paths to the PDB or mmCIF files to be read. All files must
        contain the same atoms, in the same order.

    Returns
    -------
    pdb_cpp.Coor
        A single object containing one model per structure file.

    Example
    -------
    >>> pdb_files = ['file1.pdb', 'file2.pdb', ...]
    >>> coor = read_numerous_pdb(pdb_files)
    >>> print(coor.model_num)
    """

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

    coor = None
    for file in tqdm(pdb_files, desc="reading_pdb", total=len(pdb_files)):
        local_coor = pdb_cpp.Coor(file)
        if local_coor.len == 0:
            raise ValueError(f"No atom could be read from {file}")
        if coor is None:
            coor = local_coor
            continue
        if local_coor.len != coor.len:
            raise ValueError(
                f"Different number of atoms between {pdb_files[0]} ({coor.len}) "
                f"and {file} ({local_coor.len})"
            )
        coor.add_Model(local_coor.models[0])

    return coor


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


def _select_indices(coor, selection, label):
    """Return the atom indices of a selection.

    `chainID` and `segid`, the keywords of the MDAnalysis selection language
    used by previous versions, are accepted as synonyms of `chain`.

    Raises a `SelectionError` if the selection is invalid or empty, as an empty
    selection would give null distances between all models.
    """
    try:
        indices = coor.get_index_select(
            re.sub(r"\b(chainID|segid)\b", "chain", selection)
        )
    except (RuntimeError, ValueError) as exc:
        raise SelectionError(f"Invalid {label} selection '{selection}': {exc}") from exc
    if len(indices) == 0:
        raise SelectionError(
            f"The {label} selection '{selection}' does not match any atom"
        )
    return np.asarray(indices)


def _superpose(xyz, indices):
    """Superpose all models on the first one, using the Kabsch algorithm.

    Parameters
    ----------
    xyz : numpy.ndarray
        Coordinates, of shape (n_models, n_atoms, 3).
    indices : numpy.ndarray
        Indices of the atoms used for the superposition.

    Returns
    -------
    numpy.ndarray
        The superposed coordinates of all atoms.
    """
    selected = xyz[:, indices]
    centers = selected.mean(axis=1, keepdims=True)
    centered = selected - centers
    u, _, vt = np.linalg.svd(centered.transpose(0, 2, 1) @ centered[0])
    # Avoid improper rotations (mirror images).
    u[:, :, 2] *= np.sign(np.linalg.det(u @ vt))[:, None]
    return (xyz - centers) @ (u @ vt) + centers[0]


def compute_distance_matrix(
    pdb_files,
    align_selection=None,
    distance_selection=None,
):
    """Compute distance matrix.

    This function superposes all models on the first one, and computes the RMSD between all
    pairs of models. Selections use the `pdb_cpp` syntax, e.g. `"backbone and chain A"`.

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
    tuple
        The RMSD matrix (`numpy.ndarray`), and the superposed models (`pdb_cpp.Coor`, one model per file).
    """

    if align_selection is None and distance_selection is None:
        distance_selection = "backbone"
        align_selection = "backbone"
    elif align_selection is None:
        align_selection = distance_selection
    elif distance_selection is None:
        distance_selection = align_selection

    coor = read_numerous_pdb(pdb_files)
    assert coor.model_num == len(
        pdb_files
    ), f"Number of models {coor.model_num} different from number of files {len(pdb_files)}"

    align_indices = _select_indices(coor, align_selection, "align")
    distance_indices = _select_indices(coor, distance_selection, "distance")

    logger.info("align structures")
    xyz = _superpose(
        np.array([model.xyz for model in coor.models], dtype=float), align_indices
    )
    # `coor.models` returns copies: coordinates are set through the active model.
    for i, model_xyz in enumerate(xyz):
        coor.active_model = i
        coor.xyz = model_xyz
    coor.active_model = 0

    logger.info("Compute distance Matrix")
    # The RMSD is the euclidean distance between the flattened coordinates,
    # divided by the square root of the number of atoms.
    distances = scipy.spatial.distance.pdist(
        xyz[:, distance_indices].reshape(len(xyz), -1)
    )
    matrix = scipy.spatial.distance.squareform(
        distances / np.sqrt(len(distance_indices))
    )

    return matrix, coor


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
    return_universe : bool, optional
        Whether to return the superposed models, as a dictionary
        `{query: (pdb_cpp.Coor, [pdb files])}` (default is `False`).
    return_distance_matrix : bool, optional
        Whether to return the distance matrices, as a dictionary
        `{query: numpy.ndarray}` (default is `False`).

    Returns
    -------
    None, dict or tuple of dict
        The function modifies the input DataFrame by appending the `cluster` column. It only returns
        a value if `return_universe` and/or `return_distance_matrix` is `True`.

    Notes
    -----
    Selections use the `pdb_cpp` syntax, e.g. `"backbone and chain A"`. `chainID` and `segid` are
    accepted as synonyms of `chain`.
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
            dist_matrix, coor = compute_distance_matrix(
                files,
                align_selection=align_selection[pdb],
                distance_selection=distance_selection[pdb],
            )
        except SelectionError as exc:
            raise SelectionError(f"{exc} (query: {pdb})") from exc

        if rmsd_scale:
            dist_matrix = 1 - scale(dist_matrix)
            # Ensure a valid distance matrix for clustering:
            np.fill_diagonal(dist_matrix, 0.0)
            dist_matrix = np.clip(dist_matrix, 0.0, None)
            dist_matrix = 0.5 * (dist_matrix + dist_matrix.T)

        if return_universe:
            universes[pdb] = (coor, list(files))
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
