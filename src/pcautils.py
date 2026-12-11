from __future__ import print_function
from __future__ import division
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from sklearn.preprocessing import StandardScaler
from sklearn.cluster import DBSCAN
from sklearn.neighbors import NearestNeighbors
from CIFcurator.rigidcoreutils import kabsch

# NOV2026: PCA of a structural ensemble, used by CIFcurator_analysis.py (common mode).
#
# The PCA, the distance features, the DBSCAN clustering and the plots are taken from the PCA notebooks:
#   - Cartesian PCA ('superpose'): PCA_pdb_vs_AF_cartesian_coordPCA_6nov2026.ipynb (TIM)
#   - pairwise-distance PCA ('distance'): PLOT_PCA_PER_SUBTYPE_AND_CLUSTER.ipynb (Cas9)
#   - DBSCAN on the standardized PC1-3 (StandardScaler + sklearn DBSCAN, eps 1.2, min_samples 2) and the plots
#     plot_pca_pairwise_projections_by_source / _by_cluster / _by_domain: both notebooks.
#     DEC2026: the standardized DBSCAN is --dbscan-scale standardized; by default DBSCAN runs on the PCs in Angstrom.
# Changes to the notebook code are marked 'NEW': the plots draw into axes given by the report (instead of
# plt.show / savefig), the number of PCs plotted follows --n-pcs, and palettes are extended when there are more
# groups than colours.
#
# The superposition (frames) is not in the notebooks, which aligned the structures with PyMOL beforehand: here the
# structures are put in the frame of the rigid-core superposition (find_core.py), or fitted onto the mean.

SOURCE_COLORS = {"AlphaFold": "#2a78d6", "PDB": "#eb6834", "Other": "#8a8984"}   # DEC2026: Other = neither PDB nor AlphaFold DB
DOMAIN_COLORS = {"Archaea": "#6250d6", "Eukaryote": "#1baf7a", "Prokaryote": "#eda100", "Synthetic": "#e34948"}
# High-contrast, colorblind-safe colors (plot_pca_pairwise_projections_by_cluster)
CLUSTER_COLORS = ["#D5732A",  # orange
                  "#2AD573",  # green
                  "#732AD5",  # purple
                  "red"]
# NEW: used after the notebook colours when there are more groups than colours
EXTRA_COLORS = ['#2a78d6', '#eda100', '#1baf7a', '#6250d6', '#8a5a44', '#d64fa0', '#52514e', '#b5b4af']


############
#  FRAMES  #
############

def iterative_fit(X, fit_mask, n_iter=10):
    """
    Superposes every structure onto the running mean, using only the positions in `fit_mask` (the superposition of
    find_core.py, without trimming).

    Parameters
    ----------
    X : numpy.ndarray
        Coordinates, shape (structures, positions, 3), without missing points on the fitted positions.
    fit_mask : numpy.ndarray of bool
        Positions used for the fit.
    n_iter : int, optional
        Number of rounds of superposition onto the mean.

    Returns
    -------
    numpy.ndarray
        The superposed coordinates (all positions), same shape as X.
    """
    C = X.copy()
    target = C[0, fit_mask]
    for it in range(n_iter):
        for i in range(len(C)):
            R, t = kabsch(C[i, fit_mask], target)
            C[i] = C[i] @ R.T + t
        target = C[:, fit_mask].mean(0)
    return C


def frame_from_core(X, fitted, common):
    """
    Puts the common positions of every structure in the frame of the rigid-core superposition.

    For each structure, the rigid transform that maps its coordinates onto its coordinates fitted by
    rigidcoreutils.superposition_core is found and applied, so the atoms are exactly the common positions and only
    the frame changes.

    Returns
    -------
    C : numpy.ndarray
        Coordinates of the common positions in the core frame, shape (structures, common positions, 3).
    ok : numpy.ndarray of bool
        Structures that the rigid-core analysis could superpose (the others cannot be placed in the core frame).
    """
    P = X[:, common]
    F = fitted[:, common]
    C = np.full_like(P, np.nan)
    ok = ~np.isnan(F[:, :, 0]).all(1)
    for i in np.flatnonzero(ok):
        sel = ~np.isnan(F[i, :, 0])
        if sel.sum() < 3:
            ok[i] = False
            continue
        R, t = kabsch(P[i, sel], F[i, sel])
        C[i] = P[i] @ R.T + t
    return C, ok


#########
#  PCA  #
#########

def pca_svd(X):
    """
    PCA via SVD of the mean-centred feature matrix (PCA notebooks).

    Parameters
    ----------
    X : numpy.ndarray
        Feature matrix (M structures, features): the flattened coordinates (M, 3N) or the distance vectors (M, P).

    Returns
    -------
    proj : numpy.ndarray
        Projection scores of each structure on each PC.
    explained_ratio : numpy.ndarray
        Fraction of the variance explained by each PC.
    Vt : numpy.ndarray
        The PCs (loadings), shape (PCs, features).
    """
    M = X.shape[0]
    # --- Mean center ---
    X_mean = X.mean(axis=0, keepdims=True)
    X0 = X - X_mean
    # --- PCA via SVD ---
    U, S, Vt = np.linalg.svd(X0, full_matrices=False)
    explained_var = (S**2) / (M - 1)
    explained_ratio = explained_var / explained_var.sum()
    # --- Project structures onto PCs ---
    proj = U * S
    return proj, explained_ratio, Vt


def coords_to_distvec(coords, tri_idx=None):
    """
    coords: (N, 3)
    returns: (P,) where P = N*(N-1)/2 (upper triangle, no diagonal)
    """
    # Pairwise distances: D_ij = ||x_i - x_j||
    diff = coords[:, None, :] - coords[None, :, :]      # (N, N, 3)
    D = np.sqrt(np.sum(diff * diff, axis=-1))           # (N, N)

    if tri_idx is None:
        tri_idx = np.triu_indices(D.shape[0], k=1)
    return D[tri_idx], tri_idx


def pair_from_ordinal(k, n):
    """
    DEC2026: positions (i, j), i < j, of the pairs number k in the row-major order of np.triu_indices(n, k=1).
    Memory is proportional to n and len(k), not to n**2.
    """
    k = np.asarray(k, dtype=np.int64)
    starts = np.concatenate([[0], np.cumsum(np.arange(n - 1, 0, -1, dtype=np.int64))])   # first ordinal of each row
    i = np.searchsorted(starts, k, side='right') - 1
    j = k - starts[i] + i + 1
    return i, j


def distance_features(all_coords, max_pairs=300000, seed=0):
    """
    Distance-feature matrix X of shape (M, P) (PLOT_PCA_PER_SUBTYPE_AND_CLUSTER.ipynb).

    NEW: if there are more than `max_pairs` pairs, a random subset of `max_pairs` pairs is used (fixed seed), so the
    matrix fits in memory for large proteins.

    Returns
    -------
    X : numpy.ndarray
        Shape (structures, pairs).
    tri_idx : tuple of numpy.ndarray
        Indices (i, j) of the positions of each pair.
    """
    n = all_coords.shape[1]
    total = n * (n - 1) // 2
    if total > max_pairs:
        print('WARNING: {0} distance pairs, a random subset of {1} is used (--max-pairs)'.format(total, max_pairs))
        # DEC2026: the pair numbers (row-major order of np.triu_indices) are sampled first and only those are turned
        # into (i, j), so the full upper triangle (3 GB at 20000 positions) is never built; same pairs as before
        pick = np.sort(np.random.default_rng(seed).choice(total, max_pairs, replace=False))
        tri_idx = pair_from_ordinal(pick, n)
    else:
        tri_idx = np.triu_indices(n, k=1)
    # DEC2026: only the selected pairs are computed (not the full N x N x 3 difference array of each structure), so
    # --max-pairs also bounds the memory
    pi, pj = tri_idx
    X = np.stack([np.sqrt(((c[pi] - c[pj]) ** 2).sum(-1)) for c in all_coords], axis=0)   # (M, P)
    return X, tri_idx


############
#  DBSCAN  #
############

def dbscan_clusters(pcs, eps=1.0, min_samples=2, scale='angstrom', norm=1.0):
    """
    DBSCAN on the PC scores.

    DEC2026: by default (scale 'angstrom') the scores are only divided by `norm`, one number for the whole bank, so
    every PC keeps its weight (a PC with 60% of the variance counts more than one with 5%) and eps is in Angstrom:
    with norm = sqrt(positions) (--pca superpose) the distance between two structures is their RMSD along the PCs
    used; with norm = sqrt(pairs) (--pca distance) it is the root-mean-square change of their interatomic distances.
    scale 'standardized' gives every PC unit variance first, as in the PCA notebooks (eps then has no unit).

    Parameters
    ----------
    pcs : numpy.ndarray
        PC scores (structures, PCs), from pca_svd.
    eps : float
        DBSCAN neighbourhood radius (Angstrom with scale 'angstrom').
    min_samples : int
        DBSCAN min_samples (the structure itself included).
    scale : str
        'angstrom' or 'standardized'.
    norm : float
        Divisor of the scores with scale 'angstrom'.

    Returns
    -------
    labels : numpy.ndarray of int
        Cluster of each structure; -1 is noise.
    X_scaled : numpy.ndarray
        The scaled PCs that were clustered.
    """
    if scale == 'standardized':
        X_scaled = StandardScaler().fit_transform(pcs)
    elif scale == 'angstrom':
        X_scaled = np.asarray(pcs, float) / float(norm)
    else:
        raise ValueError('scale must be angstrom or standardized, not {0!r}'.format(scale))
    labels = DBSCAN(eps=eps, min_samples=min_samples).fit_predict(X_scaled)
    return labels, X_scaled


def k_distance(X_scaled, k):
    """NEW: distance of each structure to its k-th nearest neighbour (itself excluded), sorted, to help choose eps."""
    d, _ = NearestNeighbors(n_neighbors=k + 1).fit(X_scaled).kneighbors(X_scaled)
    return np.sort(d[:, -1])


def plot_k_distance(X_scaled, k, eps, unit='standardized PCs'):
    """NEW: sorted k-distance plot with the chosen eps marked. DEC2026: unit = label of the distance (y axis)."""
    d = k_distance(X_scaled, k)
    fig, ax = plt.subplots(figsize=(7, 4))
    ax.plot(np.arange(len(d)), d, color='#2a78d6', lw=2)
    ax.axhline(eps, color='#eb6834', lw=1.5, ls='--', label='eps = {0}'.format(eps))
    ax.set_xlabel('structures, sorted')
    ax.set_ylabel('distance to neighbour {0} ({1})'.format(k, unit))
    ax.set_title('k-distance plot: a good eps sits near the elbow of the curve', loc='left', fontsize=11)
    ax.legend()
    ax.grid(alpha=0.3)
    fig.tight_layout()
    return fig


###########
#  PLOTS  #
###########

def _pairs(n_pcs):
    # NEW: the notebooks plot PC1-3; with --n-pcs other than 3 the pairs follow
    pairs = [(i, j) for i in range(n_pcs) for j in range(i + 1, n_pcs)]
    titles = ["PC{0} vs PC{1}".format(i + 1, j + 1) for i, j in pairs]
    return pairs, titles


def _palette(n):
    # NEW: the notebook colours first, then more when there are more groups
    colors = CLUSTER_COLORS + EXTRA_COLORS
    return [colors[k % len(colors)] for k in range(n)]


def _axes(axes, n, figsize):
    if axes is None:
        fig, axes = plt.subplots(1, n, figsize=figsize, squeeze=False)
        return fig, list(axes[0])
    return axes[0].figure, list(axes)


def plot_pca_pairwise_projections_by_source(pc123, source, explained_ratio, s=80, alpha=0.7, figsize=(15, 4.5),
                                            axes=None, n_pcs=3, label_size=16, title_size=20, legend_ax=0):
    """Pairwise PC plots coloured by source, PDB or AlphaFold (PCA_pdb_vs_AF_cartesian_coordPCA_6nov2026.ipynb)."""
    pairs, titles = _pairs(n_pcs)

    source = np.asarray(source)
    point_colors = np.array([SOURCE_COLORS[x] for x in source])

    # Random draw order so that neither source systematically hides the other
    order = np.random.default_rng(0).permutation(len(source))

    fig, axes = _axes(axes, len(pairs), figsize)

    for ax, (i, j), title in zip(axes, pairs, titles):
        ax.scatter(
            pc123[order, i], pc123[order, j],
            c=point_colors[order], s=s, alpha=alpha, edgecolors="black", linewidths=1
        )
        ax.set_xlabel(f"PC{i+1} ({explained_ratio[i]*100:.1f}% var)", fontsize=label_size)
        ax.set_ylabel(f"PC{j+1} ({explained_ratio[j]*100:.1f}% var)", fontsize=label_size)
        ax.set_title(title, fontsize=title_size)
        ax.grid(True, alpha=0.3)

    legend_handles = [
        plt.Line2D([0], [0], marker='o', linestyle='',
                   markerfacecolor=col, markeredgecolor='black',
                   markersize=8, label=f"{name} (n={np.sum(source == name)})")
        for name, col in SOURCE_COLORS.items() if np.sum(source == name)   # DEC2026: only the sources present
    ]
    axes[legend_ax].legend(handles=legend_handles, title="Source",
                           loc="upper left", bbox_to_anchor=(1.02, 1.0))
    return fig


def plot_pca_pairwise_projections_by_cluster(pc123, orgtype, explained_ratio, s=80, alpha=0.7, figsize=(15, 4.5),
                                             axes=None, n_pcs=3, label_size=16, title_size=20, legend_ax=0,
                                             legend_title="Cluster"):
    """Pairwise PC plots coloured by DBSCAN cluster (PCA notebooks); also used for --color-by columns."""
    pairs, titles = _pairs(n_pcs)

    # Ensure consistent colors across plots for each Orgtype
    orgtype = np.asarray(orgtype)
    unique = np.sort(np.unique(orgtype))
    type_to_idx = {t: i for i, t in enumerate(unique)}
    type_idx = np.vectorize(type_to_idx.get)(orgtype)

    # High-contrast, colorblind-safe colors (NEW: extended when there are more than 4 groups)
    cmap = ListedColormap(_palette(len(unique)))

    fig, axes = _axes(axes, len(pairs), figsize)

    for ax, (i, j), title in zip(axes, pairs, titles):
        ax.scatter(
            pc123[:, i], pc123[:, j],
            c=type_idx, cmap=cmap, vmin=-0.5, vmax=len(unique) - 0.5,   # NEW: one colour per group, exactly
            s=s, alpha=alpha, edgecolors="black", linewidths=1
        )
        ax.set_xlabel(f"PC{i+1} ({explained_ratio[i]*100:.1f}% var)", fontsize=label_size)
        ax.set_ylabel(f"PC{j+1} ({explained_ratio[j]*100:.1f}% var)", fontsize=label_size)
        ax.set_title(title, fontsize=title_size)
        ax.grid(True, alpha=0.3)

    # Shared legend: Orgtype -> color
    legend_colors = [cmap(type_to_idx[t]) for t in unique]
    legend_handles = [
        plt.Line2D([0], [0], marker='o', linestyle='',
                   markerfacecolor=col, markeredgecolor='none',
                   markersize=8, label=str(t))
        for t, col in zip(unique, legend_colors)
    ]
    axes[legend_ax].legend(handles=legend_handles, title=legend_title,
                           loc="upper left", bbox_to_anchor=(1.02, 1.0))
    return fig


def plot_pca_pairwise_projections_by_domain(pc123, domain, explained_ratio, s=80, alpha=0.7, figsize=(15, 4.5),
                                            axes=None, n_pcs=3, label_size=16, title_size=20, legend_ax=0,
                                            legend_title="Evolutionary Domain"):
    """Pairwise PC plots coloured by evolutionary domain (PCA_pdb_vs_AF_cartesian_coordPCA_6nov2026.ipynb)."""
    pairs, titles = _pairs(n_pcs)

    domain = np.asarray(domain)
    # NEW: values that are not in DOMAIN_COLORS (Mixed, Not in table, missing, ...) get the extra colours
    colors = dict(DOMAIN_COLORS)
    for k, x in enumerate(sorted(set(domain) - set(colors))):
        colors[x] = EXTRA_COLORS[k % len(EXTRA_COLORS)]
    colors = {x: c for x, c in colors.items() if np.sum(domain == x)}
    point_colors = np.array([colors[x] for x in domain])

    # Random draw order so that no domain systematically hides another
    order = np.random.default_rng(0).permutation(len(domain))

    fig, axes = _axes(axes, len(pairs), figsize)

    for ax, (i, j), title in zip(axes, pairs, titles):
        ax.scatter(
            pc123[order, i], pc123[order, j],
            c=point_colors[order], s=s, alpha=alpha, edgecolors="black", linewidths=1
        )
        ax.set_xlabel(f"PC{i+1} ({explained_ratio[i]*100:.1f}% var)", fontsize=label_size)
        ax.set_ylabel(f"PC{j+1} ({explained_ratio[j]*100:.1f}% var)", fontsize=label_size)
        ax.set_title(title, fontsize=title_size)
        ax.grid(True, alpha=0.3)

    legend_handles = [
        plt.Line2D([0], [0], marker='o', linestyle='',
                   markerfacecolor=col, markeredgecolor='black',
                   markersize=8, label=f"{name} (n={np.sum(domain == name)})")
        for name, col in colors.items()
    ]
    axes[legend_ax].legend(handles=legend_handles, title=legend_title,
                           loc="upper left", bbox_to_anchor=(1.02, 1.0))
    return fig
