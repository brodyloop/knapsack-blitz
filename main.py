"""Exact 0/1 knapsack solver — SWAR-packed DP with per-case dispatch.

Reads a batch of cases from /input/<id>.in, writes one answer per line to
/output/<id>.out. Python 3.13 stdlib only.

Method, chosen per case:
  * all items fit          -> sum of values
  * meet-in-the-middle     -> n <= 30 and DP would be big
  * SWAR capacity DP       -> n*W small (packed big-int lanes, one lane per
                              capacity, lane holds best value for weight <= c)
  * SWAR value DP          -> n*total_value small (one lane per value, lane
                              holds min weight to reach value >= v)

SWAR packing: each lane is L value bits plus one guard bit. Adding a small
int to a replicated constant adds it to every lane at once; the elementwise
max/min of two packed integers is done with one subtraction that leaves the
guard bit set exactly where the first operand wins, expanded to a lane mask.
"""

import os


# ---------------------------------------------------------------- SWAR helpers

def _repunit(lanes, lw):
    """Integer with a 1 bit at the start of each of `lanes` lanes of width lw."""
    rep = 1
    k = 1
    while k < lanes:
        rep |= rep << (k * lw)
        k <<= 1
    rep &= (1 << (lanes * lw)) - 1
    return rep


# ---------------------------------------------------------------- solvers

def _swar_capacity(items, W, total_v, max_v):
    """Packed DP over capacities. Lane c = best value with weight <= c."""
    lanes = W + 1
    L = (total_v + max_v).bit_length()
    lw = L + 1
    rep = _repunit(lanes, lw)
    guard = rep << L
    valmask = rep * ((1 << L) - 1)
    mask = (1 << (lanes * lw)) - 1
    dp = 0
    for w, v in items:
        # add v to every lane, then shift up by w lanes: lane c becomes
        # dp[c-w] + v for c >= w, 0 below (item cannot fit there)
        added = ((dp + v * rep) << (w * lw)) & mask
        # elementwise max(dp, added) in 9 big-int ops: the guard-biased
        # difference (added|guard) - dp has its guard bit set exactly where
        # added >= dp, and no cross-lane borrow, so masking it is lane-local
        d = (added | guard) - dp
        h = (d >> L) & rep
        m = (h << L) - h
        dp = dp + ((d & valmask) & m)
    return (dp >> (W * lw)) & ((1 << L) - 1)


def _swar_value(items, W, total_v, max_w):
    """Packed DP over values. Lane j = min weight to reach value >= j."""
    lanes = total_v + 1
    inf = W + 2
    L = (inf + max_w).bit_length()
    lw = L + 1
    rep = _repunit(lanes, lw)
    guard = rep << L
    mask = (1 << (lanes * lw)) - 1
    dp = inf * rep - inf  # every lane INF except lane 0 = 0
    valmask = rep * ((1 << L) - 1)
    for w, v in items:
        # shift up by v lanes, then add w to every lane: lane j becomes
        # dp[j-v] + w for j >= v, and w below (the item alone reaches
        # value v >= j, at weight w)
        added = ((dp << (v * lw)) + w * rep) & mask
        # elementwise min(dp, added): guard-biased difference (dp|guard) -
        # added has its guard bit set exactly where dp >= added
        d = (dp | guard) - added
        h = (d >> L) & rep
        m = (h << L) - h
        dp = dp - ((d & valmask) & m)
    # largest lane j with dp[j] <= W: guard bit set iff W >= dp[j]
    d = (((W * rep) | guard) - dp) & guard
    if not d:
        return 0
    return (d.bit_length() - 1 - L) // lw


def _mitm(items, W):
    """Meet in the middle, n <= 30. Pareto-filtered halves + two pointers.

    Each half's frontier is pruned after every item (a dominated subset sum
    can never be part of an optimum), so the working lists stay near the
    frontier size (~10^2) instead of 2**(n/2). Safety valve: if a frontier
    ever explodes past 8192 entries, finish that half raw and filter once.
    """
    n = len(items)
    h = n // 2
    left, right = items[:h], items[h:]

    def frontier(part):
        subs = [(0, 0)]
        raw = False
        for w, v in part:
            if raw:
                subs += [(sw + w, sv + v) for sw, sv in subs if sw + w <= W]
                continue
            new = [(sw + w, sv + v) for sw, sv in subs if sw + w <= W]
            merged = sorted(subs + new)
            pruned = []
            best = -1
            for fw, fv in merged:
                if fv > best:
                    pruned.append((fw, fv))
                    best = fv
            subs = pruned
            if len(subs) > 8192:
                raw = True
        if raw:
            subs.sort()
            pruned = []
            best = -1
            for fw, fv in subs:
                if fv > best:
                    pruned.append((fw, fv))
                    best = fv
            subs = pruned
        return subs

    A = frontier(left)
    B = frontier(right)
    aws = [w for w, _ in A]
    ans = 0
    j = len(A) - 1
    for w, v in B:
        rem = W - w
        while j >= 0 and aws[j] > rem:
            j -= 1
        if j >= 0:
            tot = v + A[j][1]
            if tot > ans:
                ans = tot
    return ans


def _plain_capacity(items, W):
    """Small-case list DP (exact weight, answer = max over capacities)."""
    dp = [0] * (W + 1)
    for w, v in items:
        for c in range(W, w - 1, -1):
            nv = dp[c - w] + v
            if nv > dp[c]:
                dp[c] = nv
    return max(dp)


# ---------------------------------------------------------------- dispatch

def solve_case(W, items):
    usable = []
    total_w = 0
    total_v = 0
    max_v = 0
    max_w = 0
    for w, v in items:
        if w <= W and v > 0:
            usable.append((w, v))
            total_w += w
            total_v += v
            if v > max_v:
                max_v = v
            if w > max_w:
                max_w = w
    n = len(usable)
    if n == 0:
        return 0
    if total_w <= W:
        return total_v

    # Group by weight: for one weight, only the floor(W/w) best values can
    # ever be taken together, so drop the rest. Big win when many items
    # share a weight (e.g. N=20000, W=60 -> at most ~282 survive).
    # Dict-grouped (no full sort of all items).
    if n > 200:
        by_weight = {}
        for w, v in usable:
            lst = by_weight.get(w)
            if lst is None:
                by_weight[w] = [v]
            else:
                lst.append(v)
        grouped = []
        for w, vals in by_weight.items():
            keep = W // w
            if len(vals) > keep:
                vals.sort(reverse=True)
                vals = vals[:keep]
            for v in vals:
                grouped.append((w, v))
        if len(grouped) < n:
            usable = grouped
            n = len(usable)
            total_v = 0
            max_v = 0
            total_w = 0
            for w, v in usable:
                total_v += v
                total_w += w
                if v > max_v:
                    max_v = v
            if total_w <= W:
                return total_v

    nW = n * W
    nV = n * total_v
    cap_ok = nW <= 2_000_000
    val_ok = nV <= 2_000_000

    # Tiny cases: plain list DP is cheaper than building packed ints.
    if n * W <= 2000:
        return _plain_capacity(usable, W)

    if n <= 30:
        # MITM (incrementally pruned) costs ~0.05 ms on typical frontiers;
        # a SWAR DP costs roughly dp_cost * 5e-7 ms (measured grid). Prefer
        # MITM unless the DP is clearly cheaper, or no DP bound applies.
        if cap_ok:
            Lcap = (total_v + max_v).bit_length()
            cap_cost = n * (W + 1) * Lcap
        else:
            cap_cost = 1 << 62
        if val_ok:
            Lval = (W + 2 + max_w).bit_length()
            val_cost = n * (total_v + 1) * Lval
        else:
            val_cost = 1 << 62
        dp_cost = cap_cost if cap_cost < val_cost else val_cost
        if dp_cost > 60000:
            return _mitm(usable, W)
        if cap_cost <= val_cost:
            return _swar_capacity(usable, W, total_v, max_v)
        return _swar_value(usable, W, total_v, max_w)

    if cap_ok and (not val_ok or W + 1 <= total_v + 1):
        return _swar_capacity(usable, W, total_v, max_v)
    if val_ok:
        return _swar_value(usable, W, total_v, max_w)
    if cap_ok:
        return _swar_capacity(usable, W, total_v, max_v)
    # Unreachable per the bounty bounds (some bound always holds), but fall
    # back to the value DP rather than failing.
    return _swar_value(usable, W, total_v, max_w)


# ---------------------------------------------------------------- entry point

def main():
    names = os.listdir("/input")
    in_path = os.path.join("/input", names[0])
    with open(in_path, "rb") as f:
        data = f.read()
    nums = list(map(int, data.split()))
    t = nums[0]
    idx = 1
    out = []
    for _ in range(t):
        n = nums[idx]
        W = nums[idx + 1]
        idx += 2
        items = []
        for _ in range(n):
            items.append((nums[idx], nums[idx + 1]))
            idx += 2
        out.append(str(solve_case(W, items)))
    os.makedirs("/output", exist_ok=True)
    stem = names[0]
    if stem.endswith(".in"):
        stem = stem[:-3]
    with open(os.path.join("/output", stem + ".out"), "w") as f:
        f.write("\n".join(out) + "\n")


if __name__ == "__main__":
    main()
