"""10 exact tables for dynmincut-lab.  Run: python3 -m benchmarks.run_benchmarks"""

from fractions import Fraction

from dynmincut.core import (
    all_graphs, cached_estimate, census_kappa_lambda_delta, census_lambda,
    complete, critical_edges, cycle_graph, fooling_distance,
    hitting_time, interval_certificate_census, karger_census,
    karger_success, lam_of, mincut, multigraph_census, packing_census,
    path_graph, rebuild_policy_error, repair_stats, sampling_preservation,
    star_graph, stealth_fooling_distance, toggle_change_by_lambda,
    witness_family,
)


def f(x):
    return f"{float(x):.4f}"


def table1():
    print("== 1. Census lambda / delta / #minimum partitions (all graphs) ==")
    for n in (4, 5, 6):
        c = census_lambda(n)
        conn_max = max(len(mincut(n, g)[1]) for g in all_graphs(n)
                       if lam_of(n, g) > 0)
        print(f"n={n} graphs={c['total']} lambda dist={c['lam_dist']} "
              f"P(lam=delta)={f(c['lam_eq_delta'])} "
              f"P(unique min)={f(c['unique_min'])} "
              f"E[#min parts]={f(c['mean_min_parts'])} "
              f"max#parts={c['max_min_parts']} "
              f"connected max#parts={conn_max} (bound n(n-1)/2={n*(n-1)//2}) "
              f"second-gap dist={c['second_gap']}")


def table2():
    print("\n== 2. One toggle: P(lambda changes | lambda, insert/delete), n=5 ==")
    stats = toggle_change_by_lambda(5)
    for kind in ("insert", "delete"):
        row = {lam: f(p) for (k, lam), (p, _) in sorted(stats.items())
               if k == kind}
        print(f"{kind}: {row}")


def table3():
    print("\n== 3. Cached-witness repair error, n=5 (10240 graph-edge pairs) ==")
    for k in (1, 2, 3, None):
        r = repair_stats(5, k)
        ins_err = sum(c for (kind, e), c in r["err"].items()
                      if kind == "insert" and e > 0)
        del_err = sum(c for (kind, e), c in r["err"].items()
                      if kind == "delete" and e > 0)
        label = "all" if k is None else str(k)
        print(f"k={label}: mean family={f(r['mean_family'])} "
              f"max family={r['max_family']} "
              f"insert overestimate={ins_err}/5120={ins_err/5120:.4f} "
              f"delete overestimate={del_err}/5120={del_err/5120:.4f}")
    r = repair_stats(5, 1, use_delta=True)
    ins_err = sum(c for (kind, e), c in r["err"].items()
                  if kind == "insert" and e > 0)
    del_err = sum(c for (kind, e), c in r["err"].items()
                  if kind == "delete" and e > 0)
    print(f"k=1 + degree bound min(cached, delta'): "
          f"insert overestimate={ins_err}/5120={ins_err/5120:.4f} "
          f"delete overestimate={del_err}/5120={del_err/5120:.4f}")


def table4():
    print("\n== 4. Edge sensitivity (critical edges), n=5 ==")
    c = critical_edges(5)
    print(f"P(present edge deletion-critical)={c['delete_critical']}="
          f"{f(c['delete_critical'])}  "
          f"P(absent edge insertion-critical)={c['insert_critical']}="
          f"{f(c['insert_critical'])}  "
          f"characterisations verified={c['characterisation_ok']}")


def table5():
    print("\n== 5. Karger contraction exact success (connected graphs) ==")
    for n in (4, 5, 6):
        c = karger_census(n)
        print(f"n={n} graphs={c['count']} mean={f(c['mean'])} "
              f"worst={c['worst']}={f(c['worst'])} "
              f"({c['worst_graphs']} graphs) bound 2/(n(n-1))={f(c['bound'])} "
              f"below bound={c['below_bound']} "
              f"cycle={karger_success(n, cycle_graph(n))} "
              f"complete={f(karger_success(n, complete(n)))}")


def table6():
    print("\n== 6. Adversarial toggles: fooling a never-recomputed witness ==")
    from collections import Counter
    for margin in (1, 2, 3):
        c = Counter(fooling_distance(5, g, margin) for g in all_graphs(5))
        print(f"n=5 margin>={margin}: distance dist={dict(sorted(c.items()))}")
    for margin in (1, 2):
        c = Counter(stealth_fooling_distance(5, g, margin)
                    for g in all_graphs(5))
        print(f"n=5 stealth (lambda constant) margin>={margin}: "
              f"distance dist={dict(sorted(c.items(), key=lambda kv: str(kv[0])))}")


def table7():
    print("\n== 7. Toggle random walk n=4: hitting times + rebuild policies ==")
    print(f"E[K4 -> disconnected]={hitting_time(4, complete(4), lambda g: lam_of(4, g) == 0)}"
          f"={f(hitting_time(4, complete(4), lambda g: lam_of(4, g) == 0))}")
    print(f"E[empty -> connected]={hitting_time(4, 0, lambda g: lam_of(4, g) >= 1)}"
          f"={f(hitting_time(4, 0, lambda g: lam_of(4, g) >= 1))}")
    print(f"E[empty -> lambda>=2]={hitting_time(4, 0, lambda g: lam_of(4, g) >= 2)}"
          f"={f(hitting_time(4, 0, lambda g: lam_of(4, g) >= 2))}")
    print(f"E[cycle4 -> lambda!=2]={hitting_time(4, cycle_graph(4), lambda g: lam_of(4, g) != 2)}"
          f"={f(hitting_time(4, cycle_graph(4), lambda g: lam_of(4, g) != 2))}")
    for period in (2, 3, 5, 10):
        errs = rebuild_policy_error(4, period)
        ages = [(f(e), f(w)) for e, w in errs[1:-1]]
        print(f"rebuild every {period}: (E[error], P(wrong)) by age={ages}")


def table8():
    print("\n== 8. Tree-packing lower-bound certificate + interval width ==")
    for n in (4, 5):
        print(f"n={n} gap lambda-packing dist={packing_census(n)}")
    print(f"n=5 interval [packing(G'), cached] width dist="
          f"{interval_certificate_census(5)} (of 10240 pairs)")


def table9():
    print("\n== 9. Whitney kappa <= lambda <= delta census, n=5 ==")
    c = census_kappa_lambda_delta(5)
    print(f"P(kappa<lambda<delta)={c['strict_both']} of {c['total']} graphs")
    strict = {k: v for k, v in sorted(c["triples"].items())
              if k[0] < k[1] or k[1] < k[2]}
    print(f"triples with a strict inequality: {strict}")


def table10():
    print("\n== 10. Edge-sampling sparsification + multigraph variant ==")
    for q in (Fraction(1, 2), Fraction(3, 4), Fraction(9, 10)):
        r = sampling_preservation(5, q)
        print(f"n=5 keep prob q={q}: P(lambda preserved) "
              + " ".join(f"{k}={f(v)}" for k, v in r.items()))
    mg = multigraph_census(4, 2)
    print(f"multigraph n=4 multiplicities 0..2: lambda dist={mg['lam_dist']} "
          f"P(lambda changes under +-1 step)={mg['p_change']}={f(mg['p_change'])}")


if __name__ == "__main__":
    table1()
    table2()
    table3()
    table4()
    table5()
    table6()
    table7()
    table8()
    table9()
    table10()
