"""Exact 0/1 knapsack solver (Python 3.13, standard library only).

Reads a batch of cases and writes one optimal value per case.

Input format: first line T, then per case a line "N W" followed by N lines
"weight value". In the grading sandbox the batch is read from
$MAKEFUN_INPUT_DIR/<id>.in (default /input) and the answers are written to
$MAKEFUN_OUTPUT_DIR/<id>.out (default /output); when no input directory is
present the program falls back to standard input / standard output.

Method per case (always exact):
  * items heavier than W and zero-value items are dropped; zero-weight
    items are always taken;
  * if every remaining item fits, the answer is the sum of values;
  * otherwise the cheapest exact method is chosen from the case shape:
    packed-field SWAR dynamic programming over capacities, packed-field
    SWAR dynamic programming over values, meet in the middle (n <= 30),
    or branch and bound with a fractional-knapsack bound (n <= 30, tried
    first with a node cap and abandoned for meet in the middle).
  * within one weight group only the best floor(W / w) values can ever be
    used, so the rest are discarded before solving.
"""

import os
import sys
from bisect import bisect_right

# ---------------------------------------------------------------------------
# Packed-field (SWAR) dynamic programming.
#
# A packed integer holds one field per capacity (or per value); each field
# is B bits wide with its top bit kept clear as a guard.  A whole DP row is
# updated with a handful of big-integer operations instead of a Python loop
# over the capacities.
# ---------------------------------------------------------------------------


def _swar_setup(nfields, bits):
    mask = (1 << (nfields * bits)) - 1
    ones = mask // ((1 << bits) - 1)
    return mask, ones, ones << (bits - 1)


def _swar_max(a, b, mask, guard, bits):
    """Per-field max of two packed integers (fields < 2**(bits-1)).

    e holds a - b in its low bits wherever a >= b (guard bit set there);
    the expanded guard mask keeps exactly those differences, so adding
    them to b yields a where a wins and b elsewhere.
    """
    e = (a | guard) - b
    s = e & guard
    m = s - (s >> (bits - 1))
    return b + (e & m)


def _swar_min(a, b, mask, guard, bits):
    """Per-field min of two packed integers (fields < 2**(bits-1))."""
    e = (a | guard) - b
    s = e & guard
    m = s - (s >> (bits - 1))
    return a - (e & m)


def dp_weight(items, cap, total_value):
    """Max value with total weight <= cap. items: (weight, value)."""
    bits = total_value.bit_length() + 2
    nfields = cap + 1
    mask, ones, guard = _swar_setup(nfields, bits)
    dp = 0
    for w, v in items:
        # add v to every field, then shift: field c becomes the best value
        # of a subset of weight c plus this item, at field c + w.
        cand = ((dp + v * ones) << (w * bits)) & mask
        dp = _swar_max(dp, cand, mask, guard, bits)
    # fold to a prefix maximum: field c then holds the best value with
    # weight at most c, so the answer is the top field.
    k = 1
    while k < nfields:
        dp = _swar_max(dp, (dp << (k * bits)) & mask, mask, guard, bits)
        k <<= 1
    return dp >> (cap * bits)


def dp_value(items, cap, total_value):
    """Max value with total weight <= cap, DP over values (min weight)."""
    total_weight = 0
    for w, _v in items:
        total_weight += w
    bits = total_weight.bit_length() + 2
    nfields = total_value + 1
    mask, ones, guard = _swar_setup(nfields, bits)
    inf = total_weight
    dp = inf * ones - inf  # field 0 = 0, the rest unreachable (inf)
    lowfill = {}
    for w, v in items:
        fill = lowfill.get(v)
        if fill is None:
            fill = inf * (ones & ((1 << (v * bits)) - 1))
            lowfill[v] = fill
        # add w to every field, then shift: field j becomes the cheapest
        # weight of a subset of value j - v plus this item, at field j.
        # Fields below v are unreachable through this item: refill inf.
        cand = ((dp + w * ones) << (v * bits)) & mask
        cand |= fill
        dp = _swar_min(dp, cand, mask, guard, bits)
    # Largest value whose field (min weight) fits in the capacity, scanned
    # in blocks from the top so the scan stays linear in the field count.
    field = (1 << bits) - 1
    hi = nfields
    while hi > 0:
        take = 128 if hi >= 128 else hi
        lo = hi - take
        chunk = (dp >> (lo * bits)) & ((1 << (take * bits)) - 1)
        vals = []
        c = chunk
        for _ in range(take):
            vals.append(c & field)
            c >>= bits
        for j in range(take - 1, -1, -1):
            if vals[j] <= cap:
                return lo + j
        hi = lo
    return 0


# ---------------------------------------------------------------------------
# Meet in the middle (n <= 30).
# ---------------------------------------------------------------------------


def _subsets(items, cap):
    res = [0]
    for w, v in items:
        step = (w << 64) | v
        res += [s + step for s in res if (s >> 64) + w <= cap]
    return res


def _prune(keys):
    keys.sort()
    out_w = []
    out_v = []
    best = -1
    for s in keys:
        v = s & 0xFFFFFFFFFFFFFFFF
        if v > best:
            out_w.append(s >> 64)
            out_v.append(v)
            best = v
    return out_w, out_v


def meet_in_middle(items, cap):
    half = len(items) // 2
    w1, v1 = _prune(_subsets(items[:half], cap))
    w2, v2 = _prune(_subsets(items[half:], cap))
    best = 0
    for a, b in zip(w1, v1):
        i = bisect_right(w2, cap - a) - 1
        if i >= 0:
            tot = b + v2[i]
            if tot > best:
                best = tot
    return best


# ---------------------------------------------------------------------------
# Branch and bound (n <= 30), density order, fractional-knapsack bound from
# prefix sums via binary search.  Returns None when the node cap is hit.
# ---------------------------------------------------------------------------


def branch_and_bound(items, cap, node_cap=3000):
    order = sorted(items, key=lambda t: t[1] / t[0], reverse=True)
    n = len(order)
    pref_w = [0] * (n + 1)
    pref_v = [0] * (n + 1)
    for i, (w, v) in enumerate(order):
        pref_w[i + 1] = pref_w[i] + w
        pref_v[i + 1] = pref_v[i] + v
    best = 0
    left = cap
    for w, v in order:
        if w <= left:
            left -= w
            best += v
    nodes = 0
    stack = [(0, cap, 0)]
    while stack:
        i, left, val = stack.pop()
        nodes += 1
        if nodes > node_cap:
            return None
        if i == n:
            if val > best:
                best = val
            continue
        j = bisect_right(pref_w, pref_w[i] + left, i, n + 1) - 1
        bound = val + (pref_v[j] - pref_v[i])
        if j < n:
            rem = left - (pref_w[j] - pref_w[i])
            w, v = order[j]
            bound += v * rem / w
        if bound <= best:
            continue
        w, v = order[i]
        stack.append((i + 1, left, val))
        if w <= left:
            stack.append((i + 1, left - w, val + v))
    return best


# ---------------------------------------------------------------------------
# Per-case driver.
# ---------------------------------------------------------------------------


def solve_case(items, cap):
    """items: raw (weight, value) pairs of one case. Returns the optimum."""
    base = 0
    usable = []
    sum_w = 0
    sum_v = 0
    for w, v in items:
        if v <= 0 or w > cap:
            continue
        if w == 0:
            base += v
            continue
        usable.append((w, v))
        sum_w += w
        sum_v += v
    if not usable:
        return base
    if sum_w <= cap:
        return base + sum_v
    n = len(usable)
    # At most cap // w items of weight w can ever fit: keep the best ones.
    if n > 4 * cap and cap > 0:
        groups = {}
        for w, v in usable:
            groups.setdefault(w, []).append(v)
        usable = []
        for w, vs in groups.items():
            k = cap // w
            if k < len(vs):
                vs.sort(reverse=True)
                vs = vs[:k]
            usable.extend((w, v) for v in vs)
        n = len(usable)
        sum_v = 0
        for _w, v in usable:
            sum_v += v
    # Choose the cheapest exact method by estimated work (common units).
    cost_w = None
    if n * cap <= 2000000:
        cost_w = n * (cap + 1) * (sum_v.bit_length() + 2)
    cost_v = None
    total_w = 0
    if n * sum_v <= 2000000:
        for w, _v in usable:
            total_w += w
        cost_v = n * (sum_v + 1) * (total_w.bit_length() + 2)
    cost_m = None
    if n <= 30:
        cost_m = (1 << (n // 2)) * 1500
    if n <= 30:
        # Branch and bound is usually far faster than meet in the middle
        # when the densities spread out; when they are nearly equal it
        # explodes, so skip it there and let the cost choice decide.
        lo = None
        hi = None
        for w, v in usable:
            d = v / w
            if lo is None or d < lo:
                lo = d
            if hi is None or d > hi:
                hi = d
        if hi > lo * 1.2:
            got = branch_and_bound(usable, cap)
            if got is not None:
                return base + got
    best_cost = None
    best_method = None
    for method, cost in (("w", cost_w), ("v", cost_v), ("m", cost_m)):
        if cost is not None and (best_cost is None or cost < best_cost):
            best_cost = cost
            best_method = method
    if best_method == "w":
        return base + dp_weight(usable, cap, sum_v)
    if best_method == "v":
        return base + dp_value(usable, cap, sum_v)
    return base + meet_in_middle(usable, cap)


# ---------------------------------------------------------------------------
# Input / output.
# ---------------------------------------------------------------------------


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    in_path = None
    try:
        names = os.listdir(in_dir)
    except OSError:
        names = []
    for name in names:
        if name.endswith(".in"):
            in_path = os.path.join(in_dir, name)
            break
    out_path = None
    if in_path is not None:
        out_name = os.path.basename(in_path)[:-3] + ".out"
        out_path = os.path.join(out_dir, out_name)
    if in_path is not None:
        with open(in_path, "rb") as fh:
            data = fh.read()
    else:
        data = sys.stdin.buffer.read()
    nums = list(map(int, data.split()))
    pos = 0
    t = nums[pos]
    pos += 1
    out_lines = []
    for _ in range(t):
        n = nums[pos]
        cap = nums[pos + 1]
        pos += 2
        items = []
        for _i in range(n):
            items.append((nums[pos], nums[pos + 1]))
            pos += 2
        out_lines.append(str(solve_case(items, cap)))
    text = "\n".join(out_lines) + "\n"
    if out_path is not None:
        with open(out_path, "w") as fh:
            fh.write(text)
    else:
        sys.stdout.write(text)


if __name__ == "__main__":
    main()
