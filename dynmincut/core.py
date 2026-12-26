"""Exact finite models of fully dynamic exact global minimum cut.

A graph on n labelled vertices is a bitmask over the m = n(n-1)/2 possible
undirected edges.  A cut is a nonempty proper vertex subset S (canonicalised
to contain vertex 0); its value is the number of crossing edges present.
lambda(G) is the minimum cut value, computed by enumerating all
2^(n-1)-1 partitions -- an exact oracle, no sampling anywhere.

Dynamic model: one update toggles one edge (insert if absent, delete if
present).  Every cut value moves by at most 1, so |lambda' - lambda| <= 1.
We study exactly, over full censuses of all graphs (n = 4, 5, 6):

* the distribution of lambda, min degree delta, vertex connectivity kappa,
  the number of minimum partitions, and the gap to the second cut value;
* how lambda moves under a uniformly random toggle, split by insert/delete
  and conditioned on lambda (the low-connectivity regime of the paper);
* cached-witness repair: keep one old minimum partition (or k of them, or
  all of them) and update its value in O(1) per toggle instead of
  recomputing -- when is the cached answer exact, when does it overestimate,
  and how large must the witness family be;
* edge sensitivity: which edges are critical for deletion / insertion;
* Karger's random contraction, with exact success probability by DP over
  set partitions, against the classic 2/(n(n-1)) bound;
* adversarial toggle sequences (BFS): fewest toggles to change lambda, or
  to fool a never-recomputed cached partition by >= 1 / >= 2;
* the toggle random walk on all graphs (n = 4): exact hitting times by
  Fraction Gaussian elimination, and rebuild-every-T repair policies;
* lower-bound certificates from edge-disjoint spanning-tree packing
  (packing <= lambda, since every tree crosses every cut), the interval
  certificate [packing(G'), cached witness] after one toggle, and
  edge-sampling sparsification.

All probabilities are fractions.Fraction.  Standard library only.
"""

from collections import deque
from fractions import Fraction
from itertools import combinations
from functools import lru_cache


# --------------------------------------------------------------------------
# Basic graph machinery
# --------------------------------------------------------------------------

def edges_of(n):
    """All possible undirected edges (i, j), i < j, in fixed order."""
    return [(i, j) for i in range(n) for j in range(i + 1, n)]


def edge_index(n):
    return {e: k for k, e in enumerate(edges_of(n))}


def partitions(n):
    """Canonical cut sides: subsets S containing vertex 0, S != all vertices.

    Returned as vertex bitmasks.  There are 2^(n-1) - 1 of them.
    """
    out = []
    for mask in range(1 << n):
        if mask & 1 and mask != (1 << n) - 1:
            out.append(mask)
    return out


@lru_cache(maxsize=None)
def _cut_edge_masks(n):
    """For each canonical partition, the bitmask of edges crossing it."""
    es = edges_of(n)
    out = []
    for s in partitions(n):
        cm = 0
        for k, (i, j) in enumerate(es):
            if ((s >> i) & 1) != ((s >> j) & 1):
                cm |= 1 << k
        out.append(cm)
    return tuple(out)


def cut_values(n, g):
    """Value of every canonical partition cut, in partitions(n) order."""
    return [bin(g & cm).count("1") for cm in _cut_edge_masks(n)]


def mincut(n, g):
    """(lambda, tuple of canonical minimum partitions)."""
    vals = cut_values(n, g)
    lam = min(vals)
    parts = partitions(n)
    return lam, tuple(parts[i] for i, v in enumerate(vals) if v == lam)


def lam_of(n, g):
    return min(cut_values(n, g))


def degrees(n, g):
    deg = [0] * n
    for k, (i, j) in enumerate(edges_of(n)):
        if (g >> k) & 1:
            deg[i] += 1
            deg[j] += 1
    return deg


def min_degree(n, g):
    return min(degrees(n, g))


def connected(n, g, removed=0):
    """Is the graph induced on vertices not in `removed` connected?"""
    verts = [v for v in range(n) if not (removed >> v) & 1]
    if len(verts) <= 1:
        return True
    idx = edge_index(n)
    seen = {verts[0]}
    stack = [verts[0]]
    while stack:
        u = stack.pop()
        for v in verts:
            if v in seen:
                continue
            e = (min(u, v), max(u, v))
            if (g >> idx[e]) & 1:
                seen.add(v)
                stack.append(v)
    return len(seen) == len(verts)


def vertex_connectivity(n, g):
    """kappa(G): smallest vertex removal disconnecting G or leaving <=1 vertex.

    Complete graph: kappa = n - 1 by convention.
    """
    if g == (1 << (n * (n - 1) // 2)) - 1:
        return n - 1
    for k in range(n):
        for rem in combinations(range(n), k):
            mask = 0
            for v in rem:
                mask |= 1 << v
            if not connected(n, g, mask):
                return k
    return n - 1


def stoer_wagner(n, g):
    """Classic Stoer-Wagner global min cut value (independent check)."""
    # adjacency matrix of weights (contractions create multi-edges)
    w = [[0] * n for _ in range(n)]
    for k, (i, j) in enumerate(edges_of(n)):
        if (g >> k) & 1:
            w[i][j] += 1
            w[j][i] += 1
    alive = list(range(n))
    best = None
    while len(alive) > 1:
        added = [alive[0]]
        weights = {v: w[alive[0]][v] for v in alive[1:]}
        while len(added) < len(alive):
            nxt = max(weights, key=lambda v: weights[v])
            added.append(nxt)
            del weights[nxt]
            for v in weights:
                weights[v] += w[nxt][v]
        s, t = added[-2], added[-1]
        cut_t = sum(w[t][v] for v in alive if v != t)
        if best is None or cut_t < best:
            best = cut_t
        for v in alive:
            w[s][v] += w[t][v]
            w[v][s] += w[v][t]
        alive.remove(t)
    return best


def all_graphs(n):
    return range(1 << (n * (n - 1) // 2))


def complete(n):
    return (1 << (n * (n - 1) // 2)) - 1


def cycle_graph(n):
    idx = edge_index(n)
    g = 0
    for i in range(n):
        e = (min(i, (i + 1) % n), max(i, (i + 1) % n))
        g |= 1 << idx[e]
    return g


def path_graph(n):
    idx = edge_index(n)
    g = 0
    for i in range(n - 1):
        g |= 1 << idx[(i, i + 1)]
    return g


def star_graph(n):
    idx = edge_index(n)
    g = 0
    for i in range(1, n):
        g |= 1 << idx[(0, i)]
    return g


# --------------------------------------------------------------------------
# Census helpers
# --------------------------------------------------------------------------

def census_lambda(n):
    """Dict lambda -> count over all graphs; also delta/kappa relations."""
    lam_dist = {}
    lam_eq_delta = 0
    unique_min = 0
    min_parts_total = 0
    max_min_parts = 0
    second_gap = {}
    total = 0
    for g in all_graphs(n):
        vals = sorted(cut_values(n, g))
        lam = vals[0]
        lam_dist[lam] = lam_dist.get(lam, 0) + 1
        if lam == min_degree(n, g):
            lam_eq_delta += 1
        cnt = vals.count(lam)
        if cnt == 1:
            unique_min += 1
        min_parts_total += cnt
        max_min_parts = max(max_min_parts, cnt)
        # gap to the smallest cut value strictly above lambda (if any)
        above = [v for v in vals if v > lam]
        if above:
            gap = above[0] - lam
            second_gap[gap] = second_gap.get(gap, 0) + 1
        total += 1
    return {
        "total": total,
        "lam_dist": lam_dist,
        "lam_eq_delta": Fraction(lam_eq_delta, total),
        "unique_min": Fraction(unique_min, total),
        "mean_min_parts": Fraction(min_parts_total, total),
        "max_min_parts": max_min_parts,
        "second_gap": second_gap,
    }


def census_kappa_lambda_delta(n):
    """Counts of (kappa, lambda, delta) triples over all graphs."""
    triples = {}
    strict_both = 0
    total = 0
    for g in all_graphs(n):
        kap = vertex_connectivity(n, g)
        lam = lam_of(n, g)
        delta = min_degree(n, g)
        assert kap <= lam <= delta
        triples[(kap, lam, delta)] = triples.get((kap, lam, delta), 0) + 1
        if kap < lam < delta:
            strict_both += 1
        total += 1
    return {"triples": triples, "strict_both": Fraction(strict_both, total),
            "total": total}


# --------------------------------------------------------------------------
# One toggle: how lambda moves
# --------------------------------------------------------------------------

def toggle_stats(n):
    """Over all (graph, edge) pairs: lambda change split by insert/delete."""
    m = n * (n - 1) // 2
    stats = {}
    for g in all_graphs(n):
        lam = lam_of(n, g)
        for e in range(m):
            insert = not (g >> e) & 1
            lam2 = lam_of(n, g ^ (1 << e))
            key = ("insert" if insert else "delete", lam, lam2 - lam)
            stats[key] = stats.get(key, 0) + 1
    return stats


def toggle_change_by_lambda(n):
    """P(lambda changes | lambda, insert/delete) as exact Fractions."""
    stats = toggle_stats(n)
    out = {}
    for kind in ("insert", "delete"):
        lams = sorted({k[1] for k in stats if k[0] == kind})
        for lam in lams:
            tot = sum(c for k, c in stats.items()
                      if k[0] == kind and k[1] == lam)
            changed = sum(c for k, c in stats.items()
                          if k[0] == kind and k[1] == lam and k[2] != 0)
            out[(kind, lam)] = (Fraction(changed, tot), tot)
    return out


# --------------------------------------------------------------------------
# Cached-witness repair
# --------------------------------------------------------------------------

def _crosses(n, part_mask, e):
    i, j = edges_of(n)[e]
    return ((part_mask >> i) & 1) != ((part_mask >> j) & 1)


def witness_family(n, g, k=None):
    """The k lexicographically-first minimum partitions (all if k is None)."""
    _, parts = mincut(n, g)
    return parts if k is None else parts[:k]


def cached_estimate(n, g, family, e):
    """Estimate lambda(G toggle e) from a witness family of old min partitions.

    Each witness value updates by +-1 depending on whether e crosses it;
    the estimate is the minimum updated witness value (an upper bound on
    the true lambda', since every witness is a real cut of the new graph).
    """
    lam = lam_of(n, g)
    insert = not (g >> e) & 1
    best = None
    for p in family:
        v = lam + (1 if _crosses(n, p, e) else 0) * (1 if insert else -1)
        if best is None or v < best:
            best = v
    return best


def repair_stats(n, k=None, use_delta=False):
    """Error census of cached-witness repair over all (graph, edge) pairs.

    k = number of cached minimum partitions (None = all of them).
    use_delta: estimate = min(cached, delta(G')) -- the trivial degree bound.
    Returns dict with error distribution split by insert/delete.
    """
    m = n * (n - 1) // 2
    err = {}
    fam_sizes = []
    for g in all_graphs(n):
        fam = witness_family(n, g, k)
        fam_sizes.append(len(fam))
        for e in range(m):
            g2 = g ^ (1 << e)
            est = cached_estimate(n, g, fam, e)
            if use_delta:
                est = min(est, min_degree(n, g2))
            true = lam_of(n, g2)
            kind = "insert" if not (g >> e) & 1 else "delete"
            key = (kind, est - true)
            err[key] = err.get(key, 0) + 1
    return {"err": err,
            "mean_family": Fraction(sum(fam_sizes), len(fam_sizes)),
            "max_family": max(fam_sizes)}


def critical_edges(n):
    """Edge sensitivity census.

    For a present edge: deletion-critical iff lambda drops (equivalently the
    edge lies in some minimum cut).  For an absent edge: insertion-critical
    iff lambda rises (equivalently it crosses every minimum cut).
    Returns exact fractions over all (graph, edge) pairs plus a check of the
    two characterisations.
    """
    m = n * (n - 1) // 2
    del_tot = del_crit = ins_tot = ins_crit = 0
    char_ok = True
    for g in all_graphs(n):
        lam, parts = mincut(n, g)
        for e in range(m):
            lam2 = lam_of(n, g ^ (1 << e))
            if (g >> e) & 1:
                del_tot += 1
                crit = lam2 == lam - 1
                del_crit += crit
                if crit != any(_crosses(n, p, e) for p in parts):
                    char_ok = False
            else:
                ins_tot += 1
                crit = lam2 == lam + 1
                ins_crit += crit
                if crit != all(_crosses(n, p, e) for p in parts):
                    char_ok = False
    return {
        "delete_critical": Fraction(del_crit, del_tot),
        "insert_critical": Fraction(ins_crit, ins_tot),
        "characterisation_ok": char_ok,
    }


# --------------------------------------------------------------------------
# Karger random contraction, exact
# --------------------------------------------------------------------------

def _set_partitions(n):
    """All set partitions of range(n) as tuples of block bitmasks (sorted)."""
    if n == 0:
        return [()]
    out = []
    for part in _set_partitions(n - 1):
        v = 1 << (n - 1)
        out.append(tuple(sorted(part + (v,))))
        for i, block in enumerate(part):
            new = list(part)
            new[i] = block | v
            out.append(tuple(sorted(new)))
    return out


def karger_success(n, g):
    """Exact probability that one Karger contraction run finds a min cut.

    At each step pick a uniformly random present edge whose endpoints lie in
    different blocks and merge those blocks.  DP over set partitions with
    Fraction probabilities.  Success: the final two blocks form a minimum
    partition of G.
    """
    lam, min_parts = mincut(n, g)
    min_sides = set()
    full = (1 << n) - 1
    for p in min_parts:
        min_sides.add(frozenset((p, full ^ p)))
    es = edges_of(n)
    present = [e for e in range(len(es)) if (g >> e) & 1]

    @lru_cache(maxsize=None)
    def dp(blocks):
        if len(blocks) == 2:
            return Fraction(1) if frozenset(blocks) in min_sides else Fraction(0)
        block_of = {}
        for bi, b in enumerate(blocks):
            for v in range(n):
                if (b >> v) & 1:
                    block_of[v] = bi
        crossing = []
        for e in present:
            i, j = es[e]
            if block_of[i] != block_of[j]:
                crossing.append((block_of[i], block_of[j]))
        if not crossing:
            # disconnected with >2 blocks: final cut value 0 = lambda only
            # if the remaining blocks can still merge into a min partition;
            # no edges left to contract, so the run is stuck: success iff
            # some coarsening into 2 blocks is a min partition, which the
            # uniform process never reaches -- count as failure unless the
            # current blocks already refine a min side and lambda == 0 and
            # we declare the run reports the best 2-block coarsening.
            return Fraction(0)
        total = Fraction(0)
        for a, b in crossing:
            merged = blocks[a] | blocks[b]
            new = tuple(sorted([blocks[i] for i in range(len(blocks))
                                if i not in (a, b)] + [merged]))
            total += dp(new)
        return total / len(crossing)

    start = tuple(sorted(1 << v for v in range(n)))
    return dp(start)


def karger_census(n):
    """Success probability over all connected graphs; worst case vs bound."""
    bound = Fraction(2, n * (n - 1))
    worst = None
    worst_graphs = 0
    total = Fraction(0)
    count = 0
    below_bound = 0
    for g in all_graphs(n):
        if lam_of(n, g) == 0:
            continue
        p = karger_success(n, g)
        total += p
        count += 1
        if worst is None or p < worst:
            worst = p
            worst_graphs = 1
        elif p == worst:
            worst_graphs += 1
        if p < bound:
            below_bound += 1
    return {"mean": total / count, "worst": worst, "worst_graphs": worst_graphs,
            "bound": bound, "below_bound": below_bound, "count": count}


# --------------------------------------------------------------------------
# Adversarial toggle sequences (BFS over graph space)
# --------------------------------------------------------------------------

def bfs_distances(n, start, goal_pred):
    """Fewest toggles from start to any graph satisfying goal_pred."""
    m = n * (n - 1) // 2
    if goal_pred(start):
        return 0
    seen = {start}
    frontier = [start]
    dist = 0
    while frontier:
        dist += 1
        nxt = []
        for g in frontier:
            for e in range(m):
                g2 = g ^ (1 << e)
                if g2 in seen:
                    continue
                if goal_pred(g2):
                    return dist
                seen.add(g2)
                nxt.append(g2)
        frontier = nxt
    return None


def fooling_distance(n, g, margin=1):
    """Fewest toggles after which a never-recomputed cached min partition
    overestimates lambda by at least `margin`.

    The cached partition is the lexicographically first minimum partition
    of g; its value in the reached graph is compared with the true lambda.
    """
    lam, parts = mincut(n, g)
    witness = parts[0]
    wmask = _cut_edge_masks(n)[partitions(n).index(witness)]

    def goal(g2):
        cached = bin(g2 & wmask).count("1")
        return cached - lam_of(n, g2) >= margin

    return bfs_distances(n, g, goal)


def lambda_change_distance(n, g):
    """Fewest toggles to reach a graph with a different lambda."""
    lam = lam_of(n, g)
    return bfs_distances(n, g, lambda g2: lam_of(n, g2) != lam)


# --------------------------------------------------------------------------
# Toggle random walk: exact hitting times and rebuild policies
# --------------------------------------------------------------------------

def _solve_linear(A, b):
    """Solve A x = b exactly (Fractions, Gaussian elimination)."""
    n = len(b)
    M = [row[:] + [b[i]] for i, row in enumerate(A)]
    for col in range(n):
        piv = next(r for r in range(col, n) if M[r][col] != 0)
        M[col], M[piv] = M[piv], M[col]
        pv = M[col][col]
        M[col] = [x / pv for x in M[col]]
        for r in range(n):
            if r != col and M[r][col] != 0:
                f = M[r][col]
                M[r] = [x - f * y for x, y in zip(M[r], M[col])]
    return [M[i][n] for i in range(n)]


def hitting_time(n, start, target_pred):
    """Expected toggles (uniform random edge each step) to first reach a
    graph satisfying target_pred, starting from `start` (0 if already there).
    Exact via linear equations over the 2^m graph states."""
    m = n * (n - 1) // 2
    states = [g for g in all_graphs(n) if not target_pred(g)]
    if start not in states:
        return Fraction(0)
    index = {g: i for i, g in enumerate(states)}
    N = len(states)
    A = [[Fraction(0)] * N for _ in range(N)]
    b = [Fraction(1)] * N
    for g in states:
        i = index[g]
        A[i][i] = Fraction(1)
        for e in range(m):
            g2 = g ^ (1 << e)
            if g2 in index:
                A[i][index[g2]] -= Fraction(1, m)
    sol = _solve_linear(A, b)
    return sol[index[start]]


def rebuild_policy_error(n, period, steps=None):
    """Repair with one cached witness, rebuilt from scratch every `period`
    toggles; between rebuilds the cached partition value is the estimate.

    Exact expected error (estimate - true lambda, always >= 0) averaged over
    a uniform starting graph and uniform random toggles, over one full
    period (steps = period by default; age 0 is the rebuild moment).
    State: (graph, witness partition index); DP over ages with Fractions.
    """
    if steps is None:
        steps = period
    m = n * (n - 1) // 2
    parts = partitions(n)
    part_index = {p: i for i, p in enumerate(parts)}
    cut_masks = _cut_edge_masks(n)
    # dist[(g, witness_idx)] = probability
    dist = {}
    total_graphs = 1 << m
    for g in all_graphs(n):
        _, min_parts = mincut(n, g)
        w = part_index[min_parts[0]]
        dist[(g, w)] = dist.get((g, w), Fraction(0)) + Fraction(1, total_graphs)
    errors = []
    for age in range(steps + 1):
        err = Fraction(0)
        wrong = Fraction(0)
        for (g, w), p in dist.items():
            cached = bin(g & cut_masks[w]).count("1")
            e = cached - lam_of(n, g)
            err += p * e
            if e > 0:
                wrong += p
        errors.append((err, wrong))
        if age == steps:
            break
        nxt = {}
        for (g, w), p in dist.items():
            for e in range(m):
                g2 = g ^ (1 << e)
                if (age + 1) % period == 0:
                    _, min_parts = mincut(n, g2)
                    w2 = part_index[min_parts[0]]
                else:
                    w2 = w
                nxt[(g2, w2)] = nxt.get((g2, w2), Fraction(0)) + p / m
        dist = nxt
    return errors


# --------------------------------------------------------------------------
# Tree-packing lower-bound certificate
# --------------------------------------------------------------------------

def _is_spanning_tree(n, mask):
    if bin(mask).count("1") != n - 1:
        return False
    return connected(n, mask)


def tree_packing(n, g):
    """Maximum number of edge-disjoint spanning trees in G (exact DP over
    edge subsets).  Every spanning tree crosses every cut at least once, so
    packing <= lambda: a packing is a lower-bound certificate.  (The
    Nash-Williams/Tutte theorem characterises the packing number; the
    guarantee in the other direction is only packing >= floor(lambda/2).)"""
    m = n * (n - 1) // 2
    trees = [mask for mask in range(1 << m)
             if mask & ~g == 0 and _is_spanning_tree(n, mask)]
    # DP over subsets of g: best[used] = max trees packed using exactly `used`
    best = {0: 0}
    for t in trees:
        for used, k in list(best.items()):
            if used & t == 0:
                nu = used | t
                if best.get(nu, -1) < k + 1:
                    best[nu] = k + 1
    return max(best.values())


def packing_census(n):
    gap = {}
    for g in all_graphs(n):
        lam = lam_of(n, g)
        d = lam - tree_packing(n, g)
        gap[d] = gap.get(d, 0) + 1
    return gap


# --------------------------------------------------------------------------
# Edge-sampling sparsification
# --------------------------------------------------------------------------

def sampling_preservation(n, q):
    """Keep each present edge independently with probability q (Fraction).
    Exact P(lambda of sampled graph == lambda of G), averaged over all G,
    and conditioned on lambda >= 1 / lambda >= 2."""
    m = n * (n - 1) // 2
    out = {}
    for cond_name, cond in (("all", lambda lam: True),
                            ("lam>=1", lambda lam: lam >= 1),
                            ("lam>=2", lambda lam: lam >= 2)):
        total = Fraction(0)
        count = 0
        for g in all_graphs(n):
            lam = lam_of(n, g)
            if not cond(lam):
                continue
            present = [e for e in range(m) if (g >> e) & 1]
            p_keep = Fraction(0)
            for sub in range(1 << len(present)):
                prob = Fraction(1)
                g2 = 0
                for i, e in enumerate(present):
                    if (sub >> i) & 1:
                        prob *= q
                        g2 |= 1 << e
                    else:
                        prob *= (1 - q)
                if lam_of(n, g2) == lam:
                    p_keep += prob
            total += p_keep
            count += 1
        out[cond_name] = total / count if count else None
    return out


# --------------------------------------------------------------------------
# Multigraph variant (edge multiplicities 0..2), n = 4
# --------------------------------------------------------------------------

def multigraph_census(n=4, max_mult=2):
    """All multiplicity vectors in {0..max_mult}^m: lambda distribution and
    P(lambda changes) under a uniformly random +-1 step on a random edge
    (clamped moves that would leave [0, max_mult] are skipped)."""
    m = n * (n - 1) // 2
    es = edges_of(n)
    parts = partitions(n)
    lam_dist = {}
    change = Fraction(0)
    moves = 0

    def lam_mult(mult):
        best = None
        for s in parts:
            v = sum(mult[k] for k, (i, j) in enumerate(es)
                    if ((s >> i) & 1) != ((s >> j) & 1))
            if best is None or v < best:
                best = v
        return best

    def rec(k, cur):
        nonlocal change, moves
        if k == m:
            lam = lam_mult(cur)
            lam_dist[lam] = lam_dist.get(lam, 0) + 1
            for e in range(m):
                for d in (-1, 1):
                    if 0 <= cur[e] + d <= max_mult:
                        moves += 1
                        cur[e] += d
                        if lam_mult(cur) != lam:
                            change += 1
                        cur[e] -= d
            return
        for v in range(max_mult + 1):
            cur.append(v)
            rec(k + 1, cur)
            cur.pop()

    rec(0, [])
    return {"lam_dist": lam_dist,
            "p_change": Fraction(change, moves) if moves else None}


def stealth_fooling_distance(n, g, margin=1):
    """Fewest toggles to fool the cached witness by >= margin while lambda
    stays equal to its original value at every intermediate graph.

    Returns None if unreachable under the constraint.
    """
    lam, parts = mincut(n, g)
    witness = parts[0]
    wmask = _cut_edge_masks(n)[partitions(n).index(witness)]
    m = n * (n - 1) // 2

    def goal(g2):
        return bin(g2 & wmask).count("1") - lam >= margin

    if goal(g):
        return 0
    seen = {g}
    frontier = [g]
    dist = 0
    while frontier:
        dist += 1
        nxt = []
        for cur in frontier:
            for e in range(m):
                g2 = cur ^ (1 << e)
                if g2 in seen or lam_of(n, g2) != lam:
                    continue
                if goal(g2):
                    return dist
                seen.add(g2)
                nxt.append(g2)
        frontier = nxt
    return None


def interval_certificate_census(n):
    """After one toggle, the interval [packing(G'), cached-1-witness] always
    contains lambda(G').  Census of its width over all (graph, edge) pairs;
    width 0 means the value is certified exact without a full recompute."""
    from collections import Counter
    m = n * (n - 1) // 2
    width = Counter()
    for g in all_graphs(n):
        fam = witness_family(n, g, 1)
        for e in range(m):
            g2 = g ^ (1 << e)
            lo = tree_packing(n, g2)
            hi = cached_estimate(n, g, fam, e)
            assert lo <= lam_of(n, g2) <= hi
            width[hi - lo] += 1
    return dict(width)
