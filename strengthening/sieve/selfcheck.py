"""Cross-check the aggregated counts by direct filtering on representative branches."""

from residue import candidates, tags
from sieve import branch_data, shapes


def checks():
    branches = branch_data()
    total = 0
    for Wvals in branches.values():
        W = min(Wvals, key=lambda x: abs(x - 231813120000))
        _, _, _D, widths = shapes(W)
        for mode, mask, selected in candidates(W):
            m19, u19 = tags(W, 19)
            _m11, u11 = tags(W, 11)
            support = {"cycle": {5, 14}, "central": {10}, "outer": {5, 15, 17, 2}}
            expected = []
            for w in widths:
                if mode == "absent":
                    if w % 19 == 0:
                        continue
                elif bool(W % 19) == bool(w % 19):
                    rr = (w // (19**m19)) * pow(u19, -1, 19) % 19
                    if not m19:
                        rr = pow(23 * rr, -1, 19)
                    if rr not in support[mode]:
                        continue
                if mask == "single":
                    if w % 121 == 0:
                        continue
                elif w % 11 == 0 and w % 121 != 0 and w // 11 % 11 != u11:
                    continue
                expected.append(w)
            assert selected == expected
            total += 1
    print(total, "representative subcases match direct filtering")


if __name__ == "__main__":
    checks()
