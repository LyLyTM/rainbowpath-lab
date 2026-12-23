"""Benchmark 8 tables for rainbowpath-lab.  Run: python3 -m benchmarks.bench"""
import itertools
import random
import time
from collections import Counter

from rainbowpath.core import (
    census_n4, classify_exception, complete_mask, complete_minus_matching,
    cycle_mask, destroy_search, has_rainbow_ham, has_rainbow_ham_cycle,
    has_union_ham, identical, is_rainbow_panconnected,
    is_union_panconnected, join_clique_independent, join_with_independent,
    min_sigma2, one_factorisation, panconnected_violations,
    rainbow_ham_pairs, rainbow_ham_stats, random_collection, rotated_join,
    sigma2,
)


def fmt(x):
    return "inf" if x == float("inf") else str(x)


def table1_census():
    print("== Table 1: exact census n=4 (64^3 ordered collections) ==")
    print("t  total   no_rham  rainbow_pan  union_pan  union_only")
    rows, exceptions = census_n4()
    for t in range(5):
        r = rows[t]
        print(t, r["total"], r["no_ham"], r["rainbow_pan"], r["union_pan"],
              r["union_only_pan"])
    print("thresholds: n-2=2 (Ham classification), n=4 (pairs), "
          "n+floor(n/2)-2=4 (panconnected)")
    return rows, exceptions


def table2_exceptions(exceptions):
    print("\n== Table 2: the 17 exceptions at sigma2>=2, n=4 ==")
    labels = Counter()
    for coll, w in exceptions:
        labels[classify_exception(coll)] += w
    for lab, c in sorted(labels.items()):
        print(c, lab)
    print("mechanism (matchings): first and last edge of a 4-vertex path "
          "are disjoint, hence in the same perfect matching, hence the "
          "same colour -- rainbow impossible although union = K4")


def table3_missing(rows):
    print("\n== Table 3: missing rainbow-Hamiltonian endpoint pairs, n=4 ==")
    for t in (2, 3, 4):
        dist = {k: rows[t]["missing_pairs_%d" % k] for k in range(7)
                if rows[t]["missing_pairs_%d" % k]}
        print("sigma2>=", t, dist)
    print("all-pairs-joined but not panconnected at t=2:",
          rows[2]["missing_pairs_0"] - rows[2]["rainbow_pan"])


def table4_join():
    print("\n== Table 4: identical join K_k + I_{n-k} collections ==")
    print("n k sigma2  ham  missing_pairs  rainbow_pan  union_pan")
    for n in range(4, 9):
        for k in range(1, n):
            coll = identical(join_clique_independent(n, k), n)
            pairs = rainbow_ham_pairs(coll, n)
            print(n, k, fmt(sigma2(coll[0], n)), bool(pairs),
                  n * (n - 1) // 2 - len(pairs),
                  is_rainbow_panconnected(coll, n),
                  is_union_panconnected(coll, n))


def table5_colour():
    print("\n== Table 5: colour obstruction vs density ==")
    for n in (4, 6, 8, 10):
        coll = one_factorisation(n)
        pairs, cnt = rainbow_ham_stats(coll, n)
        print("1-factorisation n=%d sigma2=%s union=K_n ham=%s missing=%d "
              "count=%d" % (n, fmt(min_sigma2(coll, n)), bool(pairs),
                            n * (n - 1) // 2 - len(pairs), cnt))
    for n in (6, 8):
        f = one_factorisation(n)
        coll = tuple(f[i] | f[(i + 1) % (n - 1)] for i in range(n - 1))
        print("union of 2 matchings n=%d sigma2=%s missing=%d rpan=%s"
              % (n, fmt(min_sigma2(coll, n)),
                 n * (n - 1) // 2 - len(rainbow_ham_pairs(coll, n)),
                 is_rainbow_panconnected(coll, n)))
    for n, k in ((6, 1), (6, 2), (6, 3), (7, 2), (7, 3)):
        coll = rotated_join(n, k)
        print("rotated join n=%d k=%d sigma2=%s missing=%d rpan=%s "
              "(identical join: see Table 4)"
              % (n, k, fmt(min_sigma2(coll, n)),
                 n * (n - 1) // 2 - len(rainbow_ham_pairs(coll, n)),
                 is_rainbow_panconnected(coll, n)))
    for n in (6, 7):
        coll = tuple(complete_minus_matching(n, s) for s in range(n - 1))
        print("K_n minus rotated matching n=%d sigma2=%s missing=%d rpan=%s"
              % (n, fmt(min_sigma2(coll, n)),
                 n * (n - 1) // 2 - len(rainbow_ham_pairs(coll, n)),
                 is_rainbow_panconnected(coll, n)))


def table6_random():
    print("\n== Table 6: random collections (seeded) ==")
    for n, ps, trials in ((6, [0.15, 0.2, 0.25, 0.3, 0.4], 200),
                          (8, [0.15, 0.2, 0.3], 100)):
        for p in ps:
            rng = random.Random(42)
            rh = uh = rp = 0
            ms = []
            for _ in range(trials):
                c = random_collection(n, p, rng)
                rh += has_rainbow_ham(c, n)
                uh += has_union_ham(c, n)
                if n == 6:
                    rp += is_rainbow_panconnected(c, n)
                s = min_sigma2(c, n)
                ms.append(s if s != float("inf") else 2 * n)
            print("n=%d p=%.2f rainbow_ham=%.3f union_ham=%.3f "
                  "rainbow_pan=%s mean_min_sigma2=%.2f"
                  % (n, p, rh / trials, uh / trials,
                     ("%.3f" % (rp / trials)) if n == 6 else "-",
                     sum(ms) / trials))


def table7_search():
    print("\n== Table 7: local search / near-threshold families ==")
    for n in (5, 6, 7):
        for floor in (n - 2, n - 1, n):
            rng = random.Random(7)
            k = min(n - 1, max(1, (floor + 1) // 2))
            seed = identical(join_clique_independent(n, k), n)
            coll, score = destroy_search(n, floor, rng, steps=400,
                                         objective="pairs", seed_coll=seed)
            print("destroy pairs n=%d floor=%d missing=%d/%d min_sigma2=%s"
                  % (n, floor, score[0], n * (n - 1) // 2,
                     fmt(min_sigma2(coll, n))))
    # panconnected near threshold: random independent sets in join graphs
    for n, isz, trials in ((5, 3, 200), (6, 3, 60), (7, 4, 30)):
        rng = random.Random(5)
        subsets = list(itertools.combinations(range(n), isz))
        up = rp = uo = 0
        for _ in range(trials):
            coll = tuple(join_with_independent(n, set(rng.choice(subsets)))
                         for _ in range(n - 1))
            u = is_union_panconnected(coll, n)
            r = is_rainbow_panconnected(coll, n)
            up += u
            rp += r
            uo += u and not r
        print("join-I random n=%d |I|=%d sigma2=%d thr=%d union_pan=%d/%d "
              "rainbow_pan=%d union_only=%d"
              % (n, isz, 2 * (n - isz), n + n // 2 - 2, up, trials, rp, uo))


def table8_cycle_timing():
    print("\n== Table 8: rainbow Hamiltonian cycle analogue (n graphs) "
          "+ DP timing ==")
    for n in (5, 6, 7):
        for name, coll in (
                ("identical cycle", tuple([cycle_mask(n)] * n)),
                ("identical join k=n//2",
                 tuple([join_clique_independent(n, n // 2)] * n)),
                ("K_n minus rotated matching",
                 tuple(complete_minus_matching(n, s) for s in range(n)))):
            print("n=%d %s sigma2=%s cycle=%s"
                  % (n, name, fmt(min_sigma2(coll, n)),
                     has_rainbow_ham_cycle(coll, n)))
    for n, coll in ((6, identical(complete_mask(6), 6)),
                    (8, identical(complete_mask(8), 8)),
                    (10, one_factorisation(10))):
        t = time.time()
        pairs, cnt = rainbow_ham_stats(coll, n)
        print("DP n=%d pairs=%d count=%d secs=%.2f"
              % (n, len(pairs), cnt, time.time() - t))


def main():
    t0 = time.time()
    rows, exceptions = table1_census()
    table2_exceptions(exceptions)
    table3_missing(rows)
    table4_join()
    table5_colour()
    table6_random()
    table7_search()
    table8_cycle_timing()
    print("\ntotal secs %.1f" % (time.time() - t0))


if __name__ == "__main__":
    main()
