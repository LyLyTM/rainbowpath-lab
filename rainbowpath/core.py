"""Rainbow paths in graph collections: exact small-scale lab.

Reconstruction from the abstract of arXiv:2612.37283 (Zhang & You).
A collection G = (G_1, ..., G_{n-1}) of graphs on the same n vertices.
A path is rainbow if its edges can be assigned distinct colours i with
each edge present in G_i.  sigma_2(G) is the minimum degree sum over
nonadjacent vertex pairs (None / +infinity for a complete graph).

Graphs are edge bitmasks over the lexicographic edge list.  Collections
are tuples of masks.  Everything is exact (DP over vertex mask x last
vertex x colour mask) and cross-checked against permutation oracles.
Standard library only.
"""
import itertools
import math
import random
from collections import Counter, defaultdict

INF = math.inf


# ---------------------------------------------------------------- basics
def edge_list(n):
    return [(i, j) for i in range(n) for j in range(i + 1, n)]


def edge_index(n):
    return {e: k for k, e in enumerate(edge_list(n))}


def mask_of(n, pairs):
    idx = edge_index(n)
    m = 0
    for i, j in pairs:
        m |= 1 << idx[(min(i, j), max(i, j))]
    return m


def complete_mask(n):
    return (1 << (n * (n - 1) // 2)) - 1


def adjacency(mask, n):
    adj = [0] * n
    for k, (i, j) in enumerate(edge_list(n)):
        if mask >> k & 1:
            adj[i] |= 1 << j
            adj[j] |= 1 << i
    return adj


def degrees(mask, n):
    return [bin(a).count("1") for a in adjacency(mask, n)]


def sigma2(mask, n):
    """Minimum degree sum of two nonadjacent vertices; INF if complete."""
    adj = adjacency(mask, n)
    deg = [bin(a).count("1") for a in adj]
    best = INF
    for i in range(n):
        for j in range(i + 1, n):
            if not (adj[i] >> j & 1):
                best = min(best, deg[i] + deg[j])
    return best


def min_sigma2(coll, n):
    return min(sigma2(m, n) for m in coll)


def union_mask(coll):
    u = 0
    for m in coll:
        u |= m
    return u


def edge_multiplicities(coll, n):
    """For each edge, in how many graphs of the collection it appears."""
    return [sum(1 for m in coll if m >> k & 1)
            for k in range(n * (n - 1) // 2)]


# ------------------------------------------------- rainbow path DP (exact)
def rainbow_dp(coll, n, start):
    """dp[(vmask, last, cmask)] = # rainbow paths from `start` with those
    vertex/colour sets, counted with colour assignments.

    Returns dict.  State count is O(2^n * n * 2^(n-1)).
    """
    nbr = [adjacency(m, n) for m in coll]
    layer = {(1 << start, start, 0): 1}
    dp = dict(layer)
    for _size in range(1, n):
        nxt = {}
        for (vmask, last, cmask), val in layer.items():
            for c in range(len(coll)):
                if cmask >> c & 1:
                    continue
                cand = nbr[c][last] & ~vmask
                ncmask = cmask | (1 << c)
                while cand:
                    b = cand & -cand
                    w = b.bit_length() - 1
                    key = (vmask | b, w, ncmask)
                    nxt[key] = nxt.get(key, 0) + val
                    cand ^= b
        dp.update(nxt)
        layer = nxt
        if not layer:
            break
    return dp


def rainbow_lengths(coll, n, x, y):
    """Set of vertex-counts ell for which a rainbow x-y path on ell
    vertices exists."""
    dp = rainbow_dp(coll, n, x)
    return {bin(vmask).count("1")
            for (vmask, last, cmask) in dp if last == y}


def rainbow_ham_pairs(coll, n):
    """Set of unordered endpoint pairs joined by a rainbow Hamiltonian
    path (uses every colour exactly once when len(coll) == n-1)."""
    full_v = (1 << n) - 1
    pairs = set()
    for s in range(n):
        dp = rainbow_dp(coll, n, s)
        for (vmask, last, cmask) in dp:
            if vmask == full_v and last != s:
                pairs.add(tuple(sorted((s, last))))
    return pairs


def has_rainbow_ham(coll, n):
    return bool(rainbow_ham_pairs(coll, n))


def count_rainbow_ham(coll, n):
    """Number of (directed vertex path, colour assignment) rainbow
    Hamiltonian paths."""
    full_v = (1 << n) - 1
    total = 0
    for s in range(n):
        dp = rainbow_dp(coll, n, s)
        for (vmask, last, cmask), val in dp.items():
            if vmask == full_v:
                total += val
    return total


def is_rainbow_panconnected(coll, n):
    """Every pair x,y joined by rainbow paths of every vertex-count
    between the shortest rainbow x-y path and n (abstract definition)."""
    for x in range(n):
        dp = rainbow_dp(coll, n, x)
        lens = defaultdict(set)
        for (vmask, last, cmask) in dp:
            if last != x:
                lens[last].add(bin(vmask).count("1"))
        for y in range(n):
            if y == x:
                continue
            L = lens.get(y, set())
            if not L or set(range(min(L), n + 1)) - L:
                return False
    return True


def panconnected_violations(coll, n):
    """List of (x, y, missing_lengths) for rainbow panconnectedness."""
    out = []
    for x in range(n):
        dp = rainbow_dp(coll, n, x)
        lens = defaultdict(set)
        for (vmask, last, cmask) in dp:
            if last != x:
                lens[last].add(bin(vmask).count("1"))
        for y in range(x + 1, n):
            L = lens.get(y, set())
            if not L:
                out.append((x, y, tuple(range(2, n + 1))))
            else:
                miss = tuple(sorted(set(range(min(L), n + 1)) - L))
                if miss:
                    out.append((x, y, miss))
    return out


# ------------------------------------------------------- union (ordinary)
def union_lengths(coll, n, x, y):
    adj = adjacency(union_mask(coll), n)
    seen = {(1 << x, x)}
    frontier = {(1 << x, x)}
    lens = set()
    for size in range(1, n):
        nxt = set()
        for vmask, last in frontier:
            cand = adj[last] & ~vmask
            w = 0
            while cand:
                if cand & 1:
                    st = (vmask | (1 << w), w)
                    if st not in seen:
                        seen.add(st)
                        nxt.add(st)
                        if w == y:
                            lens.add(size + 1)
                cand >>= 1
                w += 1
        frontier = nxt
    return lens


def is_union_panconnected(coll, n):
    for x in range(n):
        for y in range(x + 1, n):
            L = union_lengths(coll, n, x, y)
            if not L or set(range(min(L), n + 1)) - L:
                return False
    return True


def has_union_ham(coll, n):
    adj = adjacency(union_mask(coll), n)
    dp = {(1 << s, s) for s in range(n)}
    for size in range(1, n):
        nxt = set()
        for vmask, last in dp:
            if bin(vmask).count("1") != size:
                continue
            cand = adj[last] & ~vmask
            w = 0
            while cand:
                if cand & 1:
                    nxt.add((vmask | (1 << w), w))
                cand >>= 1
                w += 1
        dp = nxt
    return bool(dp)


# ------------------------------------------------------------- oracles
def _matching_exists(coll, n, path):
    idx = edge_index(n)
    es = [idx[(min(path[i], path[i + 1]), max(path[i], path[i + 1]))]
          for i in range(len(path) - 1)]
    for c in itertools.permutations(range(len(coll)), len(es)):
        if all(coll[c[i]] >> es[i] & 1 for i in range(len(es))):
            return True
    return False


def brute_rainbow_lengths(coll, n, x, y):
    res = set()
    others = [v for v in range(n) if v not in (x, y)]
    for r in range(len(others) + 1):
        for mid in itertools.permutations(others, r):
            p = (x,) + mid + (y,)
            if _matching_exists(coll, n, p):
                res.add(len(p))
    return res


def brute_ham_pairs(coll, n):
    pairs = set()
    for p in itertools.permutations(range(n)):
        if _matching_exists(coll, n, p):
            pairs.add(tuple(sorted((p[0], p[-1]))))
    return pairs


# ------------------------------------------------------------- families
def join_clique_independent(n, k):
    """K_k joined to an independent set of n-k vertices (clique first)."""
    pairs = []
    for i in range(n):
        for j in range(i + 1, n):
            if i < k:            # clique-clique or clique-independent
                pairs.append((i, j))
    return mask_of(n, pairs)


def identical(mask, n):
    return tuple([mask] * (n - 1))


def cycle_mask(n):
    return mask_of(n, [(i, (i + 1) % n) for i in range(n)])


def star_mask(n, centre=0):
    return mask_of(n, [(centre, v) for v in range(n) if v != centre])


def perfect_matchings_n4():
    return [mask_of(4, [(0, 1), (2, 3)]),
            mask_of(4, [(0, 2), (1, 3)]),
            mask_of(4, [(0, 3), (1, 2)])]


def complete_minus_matching(n, shift=0):
    """K_n minus a perfect/near-perfect matching rotated by `shift`."""
    full = complete_mask(n)
    pairs = []
    order = [(i + shift) % n for i in range(n)]
    for a in range(0, n - 1, 2):
        pairs.append((order[a], order[a + 1]))
    return full & ~mask_of(n, pairs)


def random_collection(n, p, rng):
    m = n * (n - 1) // 2
    coll = []
    for _ in range(n - 1):
        mask = 0
        for k in range(m):
            if rng.random() < p:
                mask |= 1 << k
        coll.append(mask)
    return tuple(coll)


# ------------------------------------------------- rainbow Hamiltonian cycle
def has_rainbow_ham_cycle(coll, n):
    """Collection of n graphs; rainbow Hamiltonian cycle (analogue of the
    abstract's Ore-type corollary, whose exact hypotheses are not in the
    abstract).  Fix start 0 to break rotation."""
    idx = edge_index(n)
    nbr = [adjacency(m, n) for m in coll]
    dp = {(1, 0, 0)}
    for size in range(1, n):
        nxt = set()
        for vmask, last, cmask in dp:
            for c in range(len(coll)):
                if cmask >> c & 1:
                    continue
                cand = nbr[c][last] & ~vmask
                w = 0
                while cand:
                    if cand & 1:
                        nxt.add((vmask | (1 << w), w, cmask | (1 << c)))
                    cand >>= 1
                    w += 1
        dp = nxt
    full_v = (1 << n) - 1
    for vmask, last, cmask in dp:
        if vmask != full_v:
            continue
        e = idx[(0, last)]
        for c in range(len(coll)):
            if not (cmask >> c & 1) and (coll[c] >> e & 1):
                return True
    return False


# ------------------------------------------------------------- census n=4
def census_n4():
    """Exact census of all 64^3 ordered collections on n=4 vertices,
    computed over colour-unordered representatives with multinomial
    weights (all properties used are colour-permutation invariant)."""
    n = 4
    sig = [sigma2(m, n) for m in range(64)]
    rows = {}
    exceptions = []          # min sigma >= 2, no rainbow Hamiltonian path
    for coll in itertools.combinations_with_replacement(range(64), 3):
        w = 1 if coll[0] == coll[2] else (3 if coll[0] == coll[1]
                                          or coll[1] == coll[2] else 6)
        ms = min(sig[m] for m in coll)
        pairs = rainbow_ham_pairs(coll, n)
        rpan = is_rainbow_panconnected(coll, n)
        upan = is_union_panconnected(coll, n)
        for t in range(0, 5):
            if ms < t:
                continue
            r = rows.setdefault(t, Counter())
            r["total"] += w
            r["no_ham"] += w if not pairs else 0
            r["rainbow_pan"] += w if rpan else 0
            r["union_pan"] += w if upan else 0
            r["union_only_pan"] += w if (upan and not rpan) else 0
            r["missing_pairs_%d" % (6 - len(pairs))] += w
            r["pan_and_all_pairs"] += w if (rpan and len(pairs) == 6) else 0
        if ms >= 2 and not pairs:
            exceptions.append((coll, w))
    return rows, exceptions


def classify_exception(coll):
    """Structural label for an n=4 exception collection."""
    if len(set(coll)) == 1:
        m = coll[0]
        degs = sorted(degrees(m, 4))
        if degs == [0, 2, 2, 2]:
            return "identical triangle+isolated"
        if degs == [1, 1, 1, 3]:
            return "identical star K1,3"
        if degs == [1, 1, 1, 1]:
            return "identical perfect matching"
        return "identical other %s" % degs
    if set(coll) == set(perfect_matchings_n4()):
        return "three distinct perfect matchings (1-factorisation)"
    return "other"


# ------------------------------------------------------------- local search
def rainbow_ham_stats(coll, n):
    """(endpoint pairs, #directed rainbow Hamiltonian paths with colour
    assignments) in one DP pass per start vertex."""
    full_v = (1 << n) - 1
    pairs, total = set(), 0
    for s in range(n):
        for (vmask, last, cmask), val in rainbow_dp(coll, n, s).items():
            if vmask == full_v and last != s:
                pairs.add(tuple(sorted((s, last))))
                total += val
    return pairs, total


def _pairs_score(coll, n):
    """(missing endpoint pairs, -log10(1+#rainbow Ham paths)): the second
    component is a continuous proxy guiding search before any pair is
    actually destroyed."""
    pairs, total = rainbow_ham_stats(coll, n)
    return (n * (n - 1) // 2 - len(pairs), -math.log10(1 + total))


def _pan_score(coll, n):
    """(union panconnected bonus, #missing (pair,length), -#present
    (pair,length)) lexicographic, to maximise."""
    v = panconnected_violations(coll, n)
    missing = sum(len(miss) for _, _, miss in v)
    present = 0
    for x in range(n):
        lens = defaultdict(set)
        for (vmask, last, cmask) in rainbow_dp(coll, n, x):
            if last > x:
                lens[last].add(bin(vmask).count("1"))
        present += sum(len(s) for s in lens.values())
    return (1 if is_union_panconnected(coll, n) else 0, missing, -present)


def destroy_search(n, sigma_floor, rng, steps=4000, objective="pairs",
                   seed_coll=None):
    """Local search over collections with every sigma_2 >= sigma_floor,
    maximising damage (missing rainbow-Hamiltonian endpoint pairs, or
    rainbow-panconnectedness violations with union panconnected).

    Moves delete or add one edge in one graph; equal/better moves are
    accepted, worse moves with small probability.  Starts from
    `seed_coll` if given (e.g. a structured extremal family), else from
    complete graphs.  Returns (best_coll, best_score_tuple).
    """
    m = n * (n - 1) // 2
    coll = list(seed_coll) if seed_coll is not None else \
        [complete_mask(n)] * (n - 1)
    score_fn = _pairs_score if objective == "pairs" else _pan_score
    cur = score_fn(tuple(coll), n)
    best, best_coll = cur, tuple(coll)
    for _ in range(steps):
        c = rng.randrange(n - 1)
        k = rng.randrange(m)
        trial = list(coll)
        trial[c] ^= 1 << k
        if sigma2(trial[c], n) < sigma_floor:
            continue
        s = score_fn(tuple(trial), n)
        if s >= cur or rng.random() < 0.01:
            coll, cur = trial, s
            if s > best:
                best, best_coll = s, tuple(coll)
    return best_coll, best


def one_factorisation(n):
    """Round-robin 1-factorisation of K_n for even n: n-1 perfect
    matchings.  Each has sigma_2 = 2; the union is K_n."""
    assert n % 2 == 0
    rounds = []
    players = list(range(n))
    for r in range(n - 1):
        pairs = []
        for i in range(n // 2):
            a, b = players[i], players[n - 1 - i]
            pairs.append((a, b))
        rounds.append(mask_of(n, pairs))
        players = [players[0]] + [players[-1]] + players[1:-1]
    return tuple(rounds)


def join_with_independent(n, indep):
    """K_{n-|I|} joined to independent set I (missing edges = pairs in I)."""
    indep = set(indep)
    pairs = [(i, j) for i in range(n) for j in range(i + 1, n)
             if i not in indep or j not in indep]
    return mask_of(n, pairs)


def rotated_join(n, k):
    """Collection whose i-th graph is K_k join I_{n-k} with the clique
    rotated by i: same sigma_2 = 2k as the identical join collection,
    but the missing edges move between colours."""
    coll = []
    for s in range(n - 1):
        clique = {(s + i) % n for i in range(k)}
        indep = set(range(n)) - clique
        coll.append(join_with_independent(n, indep))
    return tuple(coll)
