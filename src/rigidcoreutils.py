from __future__ import print_function
from __future__ import division
import sys
import numpy as np

# NOV2026: rigid-core analysis of a residue-standardized bank, ported from the rigid-core bundle
# (find_core.py, rigid_distance_core.py, clique.py, enum_cliques.py, enumerate_rigid_bodies.py) with the method
# unchanged. It is used by CIFcurator_analysis.py (common mode).
#
#   1. superposition_core: iterative least-squares fit of every structure onto the running mean, with a ladder of
#      cutoffs from 20 A down to 2 A; positions that spread beyond each cutoff are dropped.
#   2. pair_distance_stats: standard deviation of every interatomic distance over the bank (no superposition).
#   3. rigid_bodies: pairs with a small standard deviation are 'rigid'; maximal cliques of rigid pairs are
#      enumerated and grouped into rigid bodies.

LADDER = [20.0, 16.0, 13.0, 10.0, 8.0, 6.5, 5.0, 4.0, 3.5, 3.0, 2.5, 2.0]
SEED_OCC = 0.90       # a protein position must be in 90% of the structures to seed the core
MIN_FIT = 40          # core points a structure needs before it can be superposed
MIN_CORE = 30         # refuse to shrink the core below this (and below MIN_FIT, see superposition_core)
SWEEPS = 4            # superposition/trim sweeps per cutoff
MIN_PAIR_OBS = 100    # ceiling; scaled down for banks smaller than this
MIN_PAIR_STRUCTURES = 10  # DEC2026: floor of min_pair_obs; with fewer structures the rigid-body analysis is skipped
SCAN_CUTOFFS = (0.25, 0.5, 0.75, 1.0, 1.25, 1.5, 2.0)
MIN_CLIQUE = 50       # smallest clique enumerated when looking for rigid bodies
MAX_BODIES = 6
CLIQUE_CAP = 4000000  # DEC2026: steps of the rigid-body clique search before it stops (CIFcurator_analysis.py --clique-cap)


class CliqueSearchTooLarge(RuntimeError):
    """DEC2026: the rigid-body clique search reached its step limit; the caller reports it and goes on."""


def kabsch(P, Q):
    """
    Least-squares superposition of two sets of points.

    Returns the rotation R and translation t that minimise |P R^T + t - Q|.
    """
    pc, qc = P.mean(0), Q.mean(0)
    U, S, Vt = np.linalg.svd((P - pc).T @ (Q - qc))
    D = np.diag([1.0, 1.0, np.sign(np.linalg.det(Vt.T @ U.T))])
    R = Vt.T @ D @ U.T
    return R, qc - R @ pc


def superposition_core(X, kinds, eligible, verbose=True):
    """
    Common rigid core by annealed iterative trimming (find_core.py).

    Proteins such as Cas9 swing whole domains through tens of angstroms, so a single trim at a tight cutoff
    removes every position at once. Instead the cutoff is lowered down a ladder: at each step all structures are
    superposed onto the running mean using the positions still in the core, the spread of each position about the
    mean is recomputed, and positions spreading beyond the cutoff are dropped.

    Parameters
    ----------
    X : numpy.ndarray
        Coordinates, shape (structures, positions, 3), NaN where a structure has no point.
    kinds : list of str
        'protein' or 'nucleic' for each position.
    eligible : numpy.ndarray of bool
        Positions allowed in the core (the occupancy set).
    verbose : bool, optional
        If True, prints the cutoff ladder.

    Returns
    -------
    dict
        'core' (bool per position), 'spread' (A, per position), 'target' (mean coordinates), 'fitted' (coordinates
        of every structure in the core frame, NaN for structures that could not be superposed), 'was_fitted'
        (bool per structure), 'rmsd' (core RMSD of each structure), 'n_core_points' (core points per structure),
        'history' (cutoff, core size, protein, nucleic).
    """
    ns = X.shape[0]
    have = ~np.isnan(X[:, :, 0])
    occ = have.sum(0)
    is_protein = np.array([k == 'protein' for k in kinds], dtype=bool)
    core = eligible & is_protein & (occ >= SEED_OCC * ns)
    seed_kind = 'protein'
    if core.sum() < MIN_FIT:
        # DEC2026: banks without enough protein (e.g. RNA only) are seeded with their nucleic-acid positions
        nucleic_seed = eligible & ~is_protein & (occ >= SEED_OCC * ns)
        if nucleic_seed.sum() >= MIN_FIT:
            core, seed_kind = nucleic_seed, 'nucleic'
        else:
            raise ValueError('only {0} protein and {1} nucleic-acid positions are present in 90% of the structures; '
                             'the superposition needs at least {2} of one kind'.format(
                                 int(core.sum()), int(nucleic_seed.sum()), MIN_FIT))
    target = X[int(np.argmax(have[:, core].sum(1)))].copy()
    fitted = np.full_like(X, np.nan)
    was_fitted = np.zeros(ns, bool)
    spread = np.full(X.shape[1], np.nan)
    if verbose:
        print('seed core: {0} {1} positions'.format(int(core.sum()), seed_kind))
        print('{0:>7} {1:>7} {2:>8} {3:>8} {4:>10}'.format('cutoff', 'core', 'protein', 'nucleic', 'med.spread'))

    history = []
    for cut in LADDER:
        for sweep in range(SWEEPS):
            fitted[:] = np.nan
            was_fitted[:] = False
            for i in range(ns):
                sel = core & have[i] & ~np.isnan(target[:, 0])
                if sel.sum() < MIN_FIT:
                    continue
                was_fitted[i] = True
                R, t = kabsch(X[i, sel], target[sel])
                m = have[i]
                fitted[i, m] = X[i, m] @ R.T + t
            with np.errstate(invalid='ignore'), _quiet_nanmean():
                target = np.nanmean(fitted, axis=0)
                spread = np.sqrt(np.nanmean(((fitted - target) ** 2).sum(-1), axis=0))
            new = eligible & (spread < cut) & ~np.isnan(spread)
            # NOV2026: the original find_core.py stops below MIN_CORE (30), but a structure needs MIN_FIT (40) core
            # points to be superposed, so a core of 30-39 positions left no structure superposed in the next sweep.
            if new.sum() < max(MIN_CORE, MIN_FIT):
                if verbose:
                    print('  stopping: cutoff {0:.1f} A would leave only {1} positions'.format(cut, int(new.sum())))
                cut = None
                break
            # DEC2026: enough positions in total, but every structure may miss a different few of them; then none
            # could be superposed on the new core, so the last core that could be used is kept
            if not (have[:, new].sum(1) >= MIN_FIT).any():
                if verbose:
                    print('  stopping: at cutoff {0:.1f} A no structure has {1} of the {2} core positions'.format(
                        cut, MIN_FIT, int(new.sum())))
                cut = None
                break
            if np.array_equal(new, core):
                break
            core = new
        if cut is None:
            break
        p = int((core & is_protein).sum())
        if verbose:
            print('{0:6.1f}A {1:7d} {2:8d} {3:8d} {4:9.2f}A'.format(cut, int(core.sum()), p, int(core.sum()) - p,
                                                                 np.median(spread[core])))
        history.append((cut, int(core.sum()), p, int(core.sum()) - p))

    if not was_fitted.any():
        # DEC2026: no structure has MIN_FIT points of the seed core (each misses different positions)
        raise ValueError('no structure has {0} positions of the seed core, so none could be superposed'.format(
            MIN_FIT))
    rmsd = np.full(ns, np.nan)
    npts = np.zeros(ns, int)
    for i in range(ns):
        sel = core & have[i] & ~np.isnan(fitted[i, :, 0])
        npts[i] = sel.sum()
        if sel.any():
            rmsd[i] = np.sqrt(((fitted[i, sel] - target[sel]) ** 2).sum(-1).mean())
    if verbose:
        print('final core: {0} positions; {1} of {2} structures superposed; core RMSD median {3:.2f} A'.format(
            int(core.sum()), int(was_fitted.sum()), ns, np.nanmedian(rmsd)))
    # DEC2026: the search stops early when the next cutoff would leave too few positions; final_cutoff is then the
    # last cutoff reached (None if not even the first one), not LADDER[-1]
    final_cutoff = history[-1][0] if history else None
    return {'core': core, 'spread': spread, 'target': target, 'fitted': fitted, 'was_fitted': was_fitted,
            'rmsd': rmsd, 'n_core_points': npts, 'history': history, 'seed_kind': seed_kind,
            'final_cutoff': final_cutoff, 'stopped_early': final_cutoff != LADDER[-1]}


class _quiet_nanmean(object):
    """Silences the 'Mean of empty slice' warning of numpy for positions no structure has."""

    def __enter__(self):
        import warnings
        self._w = warnings.catch_warnings()
        self._w.__enter__()
        warnings.simplefilter('ignore', category=RuntimeWarning)

    def __exit__(self, *args):
        self._w.__exit__(*args)


def min_pair_obs(ns):
    """
    How many structures a pair must appear in before its standard deviation is used.

    A fixed 100 would empty the whole matrix on a bank of fewer than 100 structures, so the threshold scales with
    the bank, and never goes below MIN_PAIR_STRUCTURES (10); CIFcurator_analysis.py skips the rigid-body analysis
    for banks smaller than that.
    """
    return max(MIN_PAIR_STRUCTURES, min(MIN_PAIR_OBS, int(0.5 * ns)))


def pair_distance_stats(X):
    """
    Mean and standard deviation of every interatomic distance over the bank (rigid_distance_core.py).

    No superposition is used: a pair with a small standard deviation keeps its distance in every structure.

    Parameters
    ----------
    X : numpy.ndarray
        Coordinates, shape (structures, positions, 3), NaN where a structure has no point.

    Returns
    -------
    count, mean, sd : numpy.ndarray
        Each (positions, positions). mean and sd are NaN for pairs seen in fewer than min_pair_obs structures.
    """
    ns, nk, _ = X.shape
    have = ~np.isnan(X[:, :, 0])
    cnt = np.zeros((nk, nk), np.int32)
    s1 = np.zeros((nk, nk), np.float64)
    s2 = np.zeros((nk, nk), np.float64)
    for i in range(ns):
        m = have[i]
        if m.sum() < 2:
            continue
        P = X[i, m]
        D = np.sqrt(((P[:, None, :] - P[None, :, :]) ** 2).sum(-1))
        idx = np.flatnonzero(m)
        cnt[np.ix_(idx, idx)] += 1
        s1[np.ix_(idx, idx)] += D
        s2[np.ix_(idx, idx)] += D * D
    with np.errstate(invalid='ignore', divide='ignore'):
        mean = s1 / cnt
        sd = np.sqrt(np.clip(s2 / cnt - mean ** 2, 0, None))
    thr = min_pair_obs(ns)
    sd[cnt < thr] = np.nan
    mean[cnt < thr] = np.nan
    np.fill_diagonal(sd, 0.0)
    np.fill_diagonal(mean, 0.0)
    return cnt, mean, sd


def rigid_adjacency(sd, cutoff):
    """Graph of rigid pairs: True where the standard deviation of the distance is below the cutoff."""
    a = np.zeros(sd.shape, bool)
    with np.errstate(invalid='ignore'):
        a[~np.isnan(sd) & (sd < cutoff)] = True
    np.fill_diagonal(a, False)
    return a


def _dyn_greedy(adj, start, rng, jitter=0.0):
    """
    Grows a clique from `start`, each step taking the candidate with the most neighbours among the candidates.

    DEC2026: the neighbour counts are kept up to date as candidates leave (same picks as recounting the submatrix at
    every step, much faster on large banks).
    """
    clique = [start]
    P = adj[start].copy()
    P[start] = False
    cnt = adj[:, P].sum(1).astype(np.int64)    # neighbours of every vertex among the candidates
    while P.any():
        idx = np.flatnonzero(P)
        score = cnt[idx].astype(float)
        if jitter:
            score += rng.random(len(idx)) * jitter
        v = idx[int(np.argmax(score))]
        clique.append(int(v))
        newP = P & adj[v]
        newP[v] = False
        gone = P & ~newP
        cnt -= adj[:, gone].sum(1)
        P = newP
    return sorted(clique)


def maximum_clique(adj, rng=None, restarts=60, cap=None, return_exact=False):
    """
    Largest clique of the rigid-pair graph (clique.py).

    A dynamic greedy search with restarts gives a clique of size L. Every larger clique lies inside the L-core
    (vertices of degree >= L). DEC2026: a size-bounded search (enumerate_maximal_cliques, minsize L + 1) then looks
    there for a larger clique, instead of the exact networkx search, which could run for hours on large banks
    (Cas9-sized: 900-vertex L-core). The search stops after `cap` steps; the greedy clique is then kept and is a
    lower bound of the largest clique.

    Parameters
    ----------
    cap : int, optional
        Steps of the size-bounded search (default CLIQUE_CAP).
    return_exact : bool, optional
        DEC2026: also return whether the clique is proven to be the largest.

    Returns
    -------
    list of int
        Positions of the largest clique found; with return_exact, (positions, exact).
    """
    rng = np.random.default_rng(0) if rng is None else rng
    cap = CLIQUE_CAP if cap is None else cap
    n = adj.shape[0]
    deg = adj.sum(1)
    best = []
    for s in list(np.argsort(-deg)[:restarts]):
        if deg[s] + 1 <= len(best):
            break
        for j in (0.0, 2.0, 5.0):
            c = _dyn_greedy(adj, int(s), rng, jitter=j)
            if len(c) > len(best):
                best = c
    L = len(best)
    keep = np.ones(n, bool)
    while True:
        d = adj[np.ix_(keep, keep)].sum(1)
        idx = np.flatnonzero(keep)
        bad = idx[d < L]
        if len(bad) == 0:
            break
        keep[bad] = False
    idx = np.flatnonzero(keep)
    exact = True
    if len(idx) > L:
        try:
            larger = enumerate_maximal_cliques(adj[np.ix_(idx, idx)], L + 1, cap=cap)
        except CliqueSearchTooLarge:
            larger, exact = [], False
        if larger:
            best = sorted(int(idx[v]) for v in max(larger, key=len))
    return (best, exact) if return_exact else best


def cutoff_scan(sd, cutoffs=SCAN_CUTOFFS, cap=None):
    """
    Size of the largest rigid clique at a series of standard-deviation cutoffs.

    Returns
    -------
    list of tuple
        (cutoff, rigid pairs, graph density, largest clique size, exact). DEC2026: exact is False when the search
        reached its limit (`cap` steps); the size is then a lower bound.
    """
    nk = sd.shape[0]
    rng = np.random.default_rng(0)
    rows = []
    for cut in cutoffs:
        adj = rigid_adjacency(sd, cut)
        ne = int(adj.sum() // 2)
        clique, exact = maximum_clique(adj, rng, cap=cap, return_exact=True)
        rows.append((cut, ne, 2.0 * ne / max(1, nk * (nk - 1)), len(clique), exact))
    return rows


def enumerate_maximal_cliques(adj, minsize, cap=CLIQUE_CAP):
    """
    Every maximal clique of at least `minsize` vertices (enum_cliques.py).

    Bron-Kerbosch with a pivot and a size bound: a branch is abandoned as soon as it cannot reach `minsize`, which
    makes the enumeration finish on graphs whose total number of maximal cliques is astronomical. Sets are Python
    integers used as bitsets.

    Returns
    -------
    list of set
        The maximal cliques, as sets of positions.
    """
    n = adj.shape[0]
    nbr = [0] * n
    for v in range(n):
        b = 0
        for u in np.flatnonzero(adj[v]):
            b |= 1 << int(u)
        nbr[v] = b
    out = []
    calls = [0]

    def bits(x):
        while x:
            low = x & -x
            yield low.bit_length() - 1
            x ^= low

    def bk(R, P, Xs, rsize):
        calls[0] += 1
        if calls[0] > cap:
            raise CliqueSearchTooLarge('the clique search reached its limit of {0} steps'.format(cap))
        psize = bin(P).count('1')
        if rsize + psize < minsize:
            return
        if P == 0:
            if Xs == 0 and rsize >= minsize:
                out.append(R)
            return
        best, bestc = -1, -1
        for u in bits(P | Xs):
            c = bin(P & nbr[u]).count('1')
            if c > bestc:
                best, bestc = u, c
        for v in bits(P & ~nbr[best]):
            bv = 1 << v
            bk(R | bv, P & nbr[v], Xs & nbr[v], rsize + 1)
            P &= ~bv
            Xs |= bv
            if rsize + bin(P).count('1') + 1 < minsize:
                return

    limit = sys.getrecursionlimit()
    sys.setrecursionlimit(max(limit, 20000))
    try:
        bk(0, (1 << n) - 1, 0, 0)
    finally:
        sys.setrecursionlimit(limit)
    return [set(bits(m)) for m in out]


def group_cliques(cliques, adj, jaccard=0.5, density=0.60):
    """
    Groups maximal cliques into rigid bodies (enumerate_rigid_bodies.py).

    Stage 1: greedy first-match assignment by Jaccard similarity to each family's first (largest) clique.
    Stage 2: families are merged while the fraction of rigid pairs between them is at least `density`,
    best pair first.

    Returns
    -------
    list of list of set
        The cliques of each body, bodies sorted by the size of their largest clique.
    """
    fams = []
    for c in sorted(cliques, key=len, reverse=True):
        for f in fams:
            if len(c & f[0]) / len(c | f[0]) >= jaccard:
                f[1].append(c)
                break
        else:
            fams.append((c, [c]))
    members = [list(f[1]) for f in fams]
    clusters = [sorted(set().union(*m)) for m in members]

    def cross(a, b):
        block = adj[np.ix_(clusters[a], clusters[b])]
        return float(block.mean()) if block.size else 0.0

    while len(clusters) > 1:
        best, score = None, density
        for a in range(len(clusters)):
            for b in range(a + 1, len(clusters)):
                d = cross(a, b)
                if d >= score:
                    best, score = (a, b), d
        if best is None:
            break
        a, b = best
        clusters[a] = sorted(set(clusters[a]) | set(clusters[b]))
        members[a] = members[a] + members[b]
        del clusters[b]
        del members[b]
    members.sort(key=lambda m: -max(len(c) for c in m))
    return members


def rigid_bodies(sd, cutoff=2.0, minsize=MIN_CLIQUE, verbose=True, cap=CLIQUE_CAP):
    """
    Every rigid body of the bank, from the enumeration of maximal rigid cliques.

    Parameters
    ----------
    sd : numpy.ndarray
        Standard deviation of each interatomic distance, from pair_distance_stats.
    cutoff : float, optional
        A pair is rigid when its standard deviation is below this (A).
    minsize : int, optional
        Smallest clique enumerated.
    cap : int, optional
        DEC2026: steps of the clique search before it stops with CliqueSearchTooLarge (a very large or noisy bank).

    Returns
    -------
    list of dict
        One per body (at most MAX_BODIES), largest first: 'largest' (positions of its largest clique), 'members'
        (positions in any of its cliques), 'core90' (positions in at least 90% of its cliques), 'n_cliques'.
    """
    adj = rigid_adjacency(sd, cutoff)
    cliques = enumerate_maximal_cliques(adj, minsize, cap=cap)
    if not cliques:
        if verbose:
            print('no rigid clique of {0} or more positions at stdev < {1:.1f} A'.format(minsize, cutoff))
        return []
    fams = group_cliques(cliques, adj)
    if verbose:
        print('stdev < {0:.1f} A: {1} maximal cliques of size >= {2}, in {3} rigid bodies'.format(
            cutoff, len(cliques), minsize, len(fams)))
    bodies = []
    for fam in fams[:MAX_BODIES]:
        count = {}
        for c in fam:
            for i in c:
                count[i] = count.get(i, 0) + 1
        bodies.append({'largest': sorted(max(fam, key=len)),
                       'members': sorted(count),
                       'core90': sorted(i for i, c in count.items() if c >= 0.9 * len(fam)),
                       'n_cliques': len(fam),
                       'clique_count': count})
    return bodies


def body_separation(sd, bodies):
    """
    Median standard deviation of the distances within and between the largest cliques of the first two bodies.

    Returns
    -------
    list of tuple
        (label, median, 90th percentile), or an empty list with fewer than two bodies. Median and percentile are NaN
        when no pair of that selection was observed.
    """
    if len(bodies) < 2:
        return []
    A, B = bodies[0]['largest'], bodies[1]['largest']

    def stats(ii, jj, same):
        w = sd[np.ix_(ii, jj)]
        w = w[np.triu_indices(len(ii), 1)] if same else w.ravel()
        w = w[~np.isnan(w)]
        if w.size == 0:     # DEC2026: no pair observed in any structure (e.g. disjoint fragments): not available
            return float('nan'), float('nan')
        return float(np.median(w)), float(np.percentile(w, 90))

    return [('within body 1',) + stats(A, A, True), ('within body 2',) + stats(B, B, True),
            ('between bodies 1 and 2',) + stats(A, B, False)]


# ------------------ FIGURES ---------------------
BLUE, ORANGE, GREEN = '#2a78d6', '#eb6834', '#008300'
INK, MUTED = '#0b0b0b', '#52514e'


def plot_spread_profile(numbers, spread, core, chain_labels=None, axes=None, cutoff=LADDER[-1]):
    """
    Spread of each position about the mean of the superposed structures, against residue number (log scale),
    with the positions of the rigid core marked and the last cutoff reached by the core search as a dashed line
    (plot_spread_profile.py).

    Parameters
    ----------
    numbers : list of int
        Bank residue number of each position.
    spread : numpy.ndarray
        Spread of each position (A), from superposition_core.
    core : numpy.ndarray of bool
        Positions of the rigid core.
    chain_labels : list of str, optional
        Chain of each position; with several chains, one panel is drawn per chain.
    axes : list of matplotlib Axes, optional
        One per chain (NEW: the report draws the plot under the section text); a new figure if not given.
    cutoff : float or None, optional
        DEC2026: last cutoff reached by the core search (superposition_core 'final_cutoff'; 2 A unless the search
        stopped early). None draws no line.

    Returns
    -------
    matplotlib.figure.Figure
    """
    import matplotlib.pyplot as plt
    SURF = '#fcfcfb'
    chain_labels = chain_labels if chain_labels is not None else [''] * len(numbers)
    chains = list(dict.fromkeys(chain_labels))
    if axes is None:
        fig, axes = plt.subplots(len(chains), 1, figsize=(9, 3.3 * len(chains)), dpi=200, squeeze=False)
        axes = list(axes[:, 0])
        fig.patch.set_facecolor(SURF)
    fig = axes[0].figure
    for ax, ch in zip(axes, chains):
        pts = sorted((numbers[i], spread[i], core[i]) for i in range(len(numbers))
                     if chain_labels[i] == ch and not np.isnan(spread[i]))
        if not pts:
            ax.axis('off')
            continue
        x, y = [], []
        for k, p in enumerate(pts):
            if k and p[0] - pts[k - 1][0] > 5:      # break the line over unobserved stretches
                x.append(np.nan)
                y.append(np.nan)
            x.append(p[0])
            y.append(p[1])
        c = [p for p in pts if p[2]]
        xmax = max(p[0] for p in pts)
        ax.set_facecolor(SURF)
        ax.plot(x, y, lw=1.0, color=BLUE, zorder=3, label='spread of each residue')
        ax.scatter([p[0] for p in c], [p[1] for p in c], s=10, color=ORANGE, zorder=4, linewidths=0.6,
                   edgecolors=SURF, label='residue of the rigid core ({0})'.format(len(c)))
        if cutoff is not None:
            ax.axhline(cutoff, color=ORANGE, lw=1.0, ls=(0, (4, 3)), zorder=2,
                       label='{0:g} Å core cutoff (last step of the core search)'.format(cutoff))
            ax.text(xmax, cutoff * 1.075, '{0:g} Å core cutoff'.format(cutoff), ha='right', va='bottom',
                    fontsize=7, color=ORANGE)
        ax.set_yscale('log')
        ys = [v for v in y if not np.isnan(v)]
        ax.set_ylim(max(0.2, min(ys) * 0.7), max(ys) * 1.6)
        ax.set_xlim(0, xmax * 1.02)
        ax.set_yticks([0.5, 1, 2, 5, 10, 20])
        ax.set_yticklabels(['0.5', '1', '2', '5', '10', '20'])
        ax.set_xlabel('residue number' + (' (chain {0})'.format(ch) if ch else ''), fontsize=8.5, color=INK)
        ax.set_ylabel('positional spread (Å)', fontsize=8.5, color=INK)
        ax.tick_params(labelsize=7.5, colors=MUTED, length=3)
        for s in ('top', 'right'):
            ax.spines[s].set_visible(False)
        for s in ('left', 'bottom'):
            ax.spines[s].set_color('#c9c8c3')
        ax.grid(axis='y', color='#e6e5e0', lw=0.6, zorder=0)
        ax.set_axisbelow(True)
        ax.legend(loc='upper left', bbox_to_anchor=(0.0, -0.2), ncol=3, fontsize=7, frameon=False)
    axes[0].set_title('Spread of each residue about the mean over the superposed structures\n'
                      'orange: residues of the common rigid core', fontsize=9, color=INK, loc='left', pad=12)
    return fig


def plot_pair_sd_matrix(sd, order, bodies, protein_count=None):
    """
    Standard deviation of every interatomic distance, positions ordered by residue number, with the largest clique
    of the first two rigid bodies marked along the edges (plot_pair_sd_matrix.py). The colour scale is fixed
    (0-3 A) so different banks can be compared.

    Parameters
    ----------
    sd : numpy.ndarray
        From pair_distance_stats.
    order : list of int
        Order in which positions are drawn.
    bodies : list of dict
        From rigid_bodies.
    protein_count : int, optional
        Number of protein positions at the start of `order`; a line separates them from the nucleic ones.

    Returns
    -------
    matplotlib.figure.Figure
    """
    import matplotlib.pyplot as plt
    from matplotlib.colors import LinearSegmentedColormap
    pos = {v: i for i, v in enumerate(order)}
    M = sd[np.ix_(order, order)]
    n = len(order)
    ramp = LinearSegmentedColormap.from_list('b', ['#123a6b', '#2a78d6', '#a8c6ea', '#eef3fa'])
    fig, ax = plt.subplots(figsize=(7.5, 7.0))
    ax.set_facecolor('#dedcd6')
    im = ax.imshow(M, cmap=ramp, vmin=0, vmax=3.0, interpolation='nearest')
    edge = max(4, n // 40)
    for gi, (body, col) in enumerate(zip(bodies[:2], (ORANGE, GREEN))):
        for i in body['largest']:
            p = pos[i]
            ax.add_patch(plt.Rectangle((-2 * edge, p - 0.5), 1.5 * edge, 1, color=col, lw=0, clip_on=False))
            ax.add_patch(plt.Rectangle((p - 0.5, n + 0.5 * edge), 1, 1.5 * edge, color=col, lw=0, clip_on=False))
        ax.plot([], [], 's', color=col, ms=6, label='body {0} (largest clique, {1})'.format(gi + 1, len(body['largest'])))
    if protein_count is not None and 0 < protein_count < n:
        ax.axhline(protein_count - 0.5, color=INK, lw=0.6)
        ax.axvline(protein_count - 0.5, color=INK, lw=0.6)
    if bodies:
        ax.legend(loc='upper left', bbox_to_anchor=(0.0, -0.04), frameon=False, fontsize=8, ncol=2)
    cb = fig.colorbar(im, ax=ax, fraction=0.042, pad=0.03, extend='max')
    cb.set_label('stdev of d[i][j] (Å)')
    ax.set_xticks([])
    ax.set_yticks([])
    for s in ax.spines.values():
        s.set_visible(False)
    ax.set_title('Conservation of every interatomic distance across the bank\n'
                 'dark = rigid pair; positions ordered by chain and residue number', loc='left', fontsize=10)
    fig.tight_layout()
    return fig
