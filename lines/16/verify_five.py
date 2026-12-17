"""Check k=16 p=11 table coverage independently via the collapsed primal graph."""

from ast import literal_eval
from collections import Counter, defaultdict
from itertools import combinations, permutations, product
from pathlib import Path


def get_rules():
    rules = defaultdict(list)
    for line in (Path(__file__).parent / "rare5_data.hpp").read_text().splitlines():
        if not line.lstrip().startswith("{{"):
            continue
        residue, rows = literal_eval(
            line.strip().rstrip(",").replace("{", "[").replace("}", "]")
        )
        assert len(rows) == len(residue) == 5 and residue == sorted(residue)
        for i, r in enumerate(rows):
            assert len(r) == 6
            assert not any(r) or r[i + 1] == 1 and not any(r[i + 2 :])
        rules[tuple(residue)].append([r for r in rows if any(r)])
    return rules


def graphs(n):
    # Node 0 is the contracted component. Only that node can have parallel edges.
    pairs = list(combinations(range(n), 2))
    for mult in product(*(range(7 if i == 0 else 2) for i, j in pairs)):
        if sum(mult) != 6:
            continue
        g = tuple(e for e, m in zip(pairs, mult) for _ in range(m))
        if any(sum(v in e for e in g) < 3 for v in range(n)):
            continue
        for marker in set(g):
            edge = list(g)
            edge.remove(marker)
            for s, t in [marker, marker[::-1]]:
                yield edge, s, t


def balance(n, edge, s, t, v, w):
    b = [0] * n
    b[s] = -w
    b[t] = w
    for (a, d), x in zip(edge, v):
        b[a] += x
        b[d] -= x
    return b


def feasible(n, edge, s, t):
    # TU of incidence with unit bounds. The convex hull of the binary flows
    # is the entire normalized real flow polytope.
    for signs in product((1, -1), repeat=5):
        directed = [e if q == 1 else e[::-1] for e, q in zip(edge, signs)]
        if any((a == t and t != 0) or (b == s and s != 0) for a, b in directed):
            continue
        flows = [
            x
            for x in product((0, 1), repeat=5)
            if not any(balance(n, directed, s, t, x, 1))
        ]
        if not flows:
            continue
        cols = set(zip(*flows))
        if len(cols) < 5 or any(len(set(c)) < 2 for c in cols):
            continue
        yield directed, flows


def residues(n, edge, s, t):
    for p in product(range(11), repeat=n - 2):
        z = dict(zip(sorted(set(range(n)) - {s, t}), p))
        z[s] = 0
        z[t] = 1
        diffs = [(z[b] - z[a]) % 11 for a, b in edge]
        if not all(diffs):
            continue
        if any(
            q % 11 for q in balance(n, edge, s, t, [pow(d, -1, 11) for d in diffs], 16)
        ):
            continue
        yield z


def check():
    rules = get_rules()
    seen = Counter()
    for n in range(2, 5):
        for edge, s, t in graphs(n):
            seen["graphs"] += 1
            res = list(residues(n, edge, s, t))
            if not res:
                continue
            seen["potentials"] += len(res)
            for directed, flows in feasible(n, edge, s, t):
                for z in res:
                    seen["patterns"] += 1
                    a = tuple((z[j] - z[i]) % 11 for i, j in directed)
                    key = tuple(sorted(a))
                    for order in permutations(range(5)):
                        if tuple(a[j] for j in order) != key:
                            continue
                        seen["orderings"] += 1
                        v = [[1] + [flow[j] for j in order] for flow in flows]

                        def matches(rows, v=v):
                            return all(
                                not sum(r * x for r, x in zip(row, u))
                                for row in rows
                                for u in v
                            )

                        assert any(map(matches, rules[key])), (
                            edge,
                            s,
                            t,
                            directed,
                            z,
                            flows,
                            order,
                            key,
                        )
    print("Verified", sum(map(len, rules.values())), "rules across", dict(seen))


if __name__ == "__main__":
    check()
