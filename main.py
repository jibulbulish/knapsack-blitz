"""Exact 0/1 knapsack solver (Python 3.13, standard library only).

Reads a batch from /input/<id>.in, writes one answer line per case to
/output/<id>.out.  Every answer is the exact optimal total value.

Methods (chosen per case by estimated cost):
  * all-fit shortcut: every usable item fits -> sum of values.
  * SWAR packed DP over capacity: the dp array (one lane per capacity,
    holding the best value) is packed into a single Python int; each item
    is one shift, one add and one per-lane max, all done by big-int ops.
  * SWAR packed DP over values: dp[x] = minimum weight for value x,
    packed the same way, per-lane min instead of max.
  * Meet in the middle for n <= 34.
  * Pareto-frontier DP as a slow-but-correct fallback.

Reductions applied before solving:
  * drop items heavier than W and items of value 0;
  * group by equal weight (keep the floor(W/w) best values) and by equal
    value (keep the floor(total_v/v) lightest weights);
  * LP pegging (exact integer arithmetic): items whose reduced cost
    proves they are in every / in no optimal solution are fixed in / out,
    using the fractional-knapsack bound.  Only exact bounds are used, so
    fixing never changes the optimum.
"""

import os
import sys
from bisect import bisect_right

# --------------------------------------------------------------------------
# SWAR packed DP over capacity: dp[c] = max value with total weight <= c.
# One lane per capacity, B bits per lane (B = total value bits + 1 guard).
# --------------------------------------------------------------------------


# Cached SWAR constants, keyed by (lanes, B): (ones, hi, mask, lane_mask).
# The same (W, B) recurs across the many small cases of a batch.
_CAPC = {}


def _cap_consts(lanes, B):
    key = (lanes, B)
    c = _CAPC.get(key)
    if c is None:
        lane_mask = (1 << B) - 1
        ones = ((1 << (lanes * B)) - 1) // lane_mask
        c = (ones, ones << (B - 1), (1 << (lanes * B)) - 1, lane_mask)
        _CAPC[key] = c
    return c


def dp_cap(items, W, total_v):
    B = total_v.bit_length() + 1
    lanes = W + 1
    ones, hi, mask, lane_mask = _cap_consts(lanes, B)
    dp = 0
    bm1 = B - 1
    for w, v in items:
        # candidate: take this item (value added to every lane, then shifted)
        added = ((dp + v * ones) << (w * B)) & mask
        # per-lane max(dp, added): hi bits of ((dp + hi) - added) mark dp >= added
        ge = ((dp + hi) - added) & hi
        t = ge >> bm1
        sel = ge | (ge - t)       # all B bits of lanes where dp >= added
        dp = added ^ ((dp ^ added) & sel)
    return (dp >> (W * B)) & lane_mask


# --------------------------------------------------------------------------
# SWAR packed DP over values: dp[x] = min weight for total value exactly x.
# Lane values < 2**K are real weights, >= 2**K means unreachable.
# B = K + 3 leaves room for the unreachable marker plus additions.
# --------------------------------------------------------------------------


def dp_val(items, total_v, total_w, W):
    K = total_w.bit_length()
    B = K + 3
    lanes = total_v + 1
    ones, hi, mask, lane_mask = _cap_consts(lanes, B)
    inf = 1 << K
    dp = (inf * ones) ^ inf      # lane 0 = 0, all others unreachable
    bm1 = B - 1
    lowinf = {}                  # v -> INF in lanes 0..v-1 (the shift fills them with 0,
    # which min() would wrongly read as "reachable with weight 0")
    for w, v in items:
        li = lowinf.get(v)
        if li is None:
            li = inf * (((1 << (v * B)) - 1) // lane_mask)
            lowinf[v] = li
        added = (((dp + w * ones) << (v * B)) & mask) | li
        # per-lane min(dp, added): hi bits of ((added + hi) - dp) mark added >= dp
        ge = ((added + hi) - dp) & hi
        t = ge >> bm1
        sel = ge | (ge - t)       # all B bits of lanes where added >= dp
        dp = added ^ ((dp ^ added) & sel)
    wc = W if W < total_w else total_w
    ok = ((wc * ones + hi) - dp) & hi   # hi bits where dp[x] <= wc
    m = ok >> bm1
    return (m.bit_length() - 1) // B


# --------------------------------------------------------------------------
# Meet in the middle.
# --------------------------------------------------------------------------


def mitm(items, W):
    n = len(items)
    h = n // 2
    left = items[:h]
    right = items[h:]
    lw = [0]
    lv = [0]
    for w, v in left:
        lw += [x + w for x in lw]
        lv += [x + v for x in lv]
    pairs = sorted(zip(lw, lv))
    fw = []
    fv = []
    best = -1
    for a, b in pairs:
        if a > W:
            break
        if b > best:
            best = b
            fw.append(a)
            fv.append(b)
    rw = [0]
    rv = [0]
    for w, v in right:
        rw += [x + w for x in rw]
        rv += [x + v for x in rv]
    ans = 0
    br = bisect_right
    for a, b in zip(rw, rv):
        if a > W:
            continue
        i = br(fw, W - a) - 1
        if i >= 0:
            t = b + fv[i]
            if t > ans:
                ans = t
    return ans


# --------------------------------------------------------------------------
# Pareto-frontier DP (exact fallback).
# --------------------------------------------------------------------------


def frontier(items, W):
    fr = [(0, 0)]
    for w, v in items:
        new = [(a + w, b + v) for (a, b) in fr if a + w <= W]
        if not new:
            continue
        merged = sorted(fr + new)
        out = []
        best = -1
        for a, b in merged:
            if b > best:
                best = b
                out.append((a, b))
        fr = out
    return fr[-1][1] if fr else 0


# --------------------------------------------------------------------------
# Grouping reductions (exchange argument within an equal-weight / equal-value
# class: only the best few of a class can ever be used).
# --------------------------------------------------------------------------


def group_by_weight(items, W):
    by = {}
    for w, v in items:
        d = by.get(w)
        if d is None:
            by[w] = [v]
        else:
            d.append(v)
    out = []
    for w, vs in by.items():
        k = W // w
        if len(vs) > k:
            vs.sort(reverse=True)
            vs = vs[:k]
        out.extend((w, v) for v in vs)
    return out


def group_by_value(items, total_v):
    by = {}
    for w, v in items:
        d = by.get(v)
        if d is None:
            by[v] = [w]
        else:
            d.append(w)
    out = []
    for v, ws in by.items():
        k = total_v // v
        if len(ws) > k:
            ws.sort()
            ws = ws[:k]
        out.extend((w, v) for w in ws)
    return out


# --------------------------------------------------------------------------
# LP pegging: fix items in / out using the fractional-knapsack bound.
# All arithmetic is exact integers; the density order is verified exactly.
# Returns (core_items, capacity_left, fixed_in_value).
# --------------------------------------------------------------------------


def peg_fix(items, W):
    cur = list(items)
    cap = W
    offset = 0
    for _round in range(3):
        n = len(cur)
        if n < 20:
            break
        tw = 0
        tv = 0
        for w, v in cur:
            tw += w
            tv += v
        if tw <= cap:
            return [], cap, offset + tv
        dens = [v / w for w, v in cur]
        idx = sorted(range(n), key=dens.__getitem__, reverse=True)
        ws = [cur[i][0] for i in idx]
        vs = [cur[i][1] for i in idx]
        # Verify the density order exactly (adjacent cross-multiplication);
        # repair the rare float mis-ordering with bubble passes.
        for _pass in range(6):
            swapped = False
            for i in range(n - 1):
                if vs[i] * ws[i + 1] < vs[i + 1] * ws[i]:
                    ws[i], ws[i + 1] = ws[i + 1], ws[i]
                    vs[i], vs[i + 1] = vs[i + 1], vs[i]
                    swapped = True
            if not swapped:
                break
        else:
            from functools import cmp_to_key
            pairs = sorted(
                zip(ws, vs),
                key=cmp_to_key(lambda a, b: (b[1] * a[0]) - (a[1] * b[0])),
            )
            ws = [p[0] for p in pairs]
            vs = [p[1] for p in pairs]
        pw = [0]
        pv = [0]
        s = 0
        for w in ws:
            s += w
            pw.append(s)
        s = 0
        for v in vs:
            s += v
            pv.append(s)
        k = bisect_right(pw, cap) - 1  # items 0..k-1 fully taken, k is the break item
        if k >= n:
            return [], cap, offset + tv
        wb = ws[k]
        vb = vs[k]
        rem = cap - pw[k]
        # Lower bound: greedy by density (continue past the break item),
        # greedy by value, best single item.
        lb = pv[k]
        g = pv[k]
        r = rem
        for i in range(k + 1, n):
            if ws[i] <= r:
                r -= ws[i]
                g += vs[i]
        if g > lb:
            lb = g
        order_v = sorted(range(n), key=vs.__getitem__, reverse=True)
        g2 = 0
        r = cap
        for i in order_v:
            if ws[i] <= r:
                r -= ws[i]
                g2 += vs[i]
        if g2 > lb:
            lb = g2
        mv = max(vs)
        if mv > lb:
            lb = mv
        # gap = fractional optimum - lb, as a numerator over wb.
        gap_num = pv[k] * wb + rem * vb - lb * wb
        if gap_num < 0:
            break  # cannot happen for a valid bound; play safe, do not fix
        fixed_w = 0
        fixed_v = 0
        core = []
        changed = False
        for i in range(n):
            wi = ws[i]
            vi = vs[i]
            if wi * vb - vi * wb > gap_num:
                changed = True  # fix out: even the best solution with it is < lb
                continue
            if vi * wb - wi * vb > gap_num:
                changed = True  # fix in: every optimal solution holds it
                fixed_w += wi
                fixed_v += vi
                continue
            core.append((wi, vi))
        if not changed:
            break
        offset += fixed_v
        cap -= fixed_w
        cur = core
        if not cur:
            return [], cap, offset
    return cur, cap, offset


# --------------------------------------------------------------------------
# Per-case solver.
# --------------------------------------------------------------------------


def solve_case(items, W):
    usable = [(w, v) for (w, v) in items if w <= W and v > 0]
    if not usable:
        return 0
    tw = 0
    tv = 0
    for w, v in usable:
        tw += w
        tv += v
    if tw <= W:
        return tv
    n = len(usable)
    if n > 3 * W and W <= 100000:
        usable = group_by_weight(usable, W)
        n = len(usable)
        tw = 0
        tv = 0
        for w, v in usable:
            tw += w
            tv += v
        if tw <= W:
            return tv
    if n > 3 * tv and tv <= 100000:
        usable = group_by_value(usable, tv)
        n = len(usable)
        tw = 0
        tv = 0
        for w, v in usable:
            tw += w
            tv += v
        if tw <= W:
            return tv
    offset = 0
    if n >= 20:
        core, cap, off = peg_fix(usable, W)
        usable, W, offset = core, cap, off
        if not usable:
            return offset
        n = len(usable)
        tw = 0
        tv = 0
        for w, v in usable:
            tw += w
            tv += v
        if tw <= W:
            return offset + tv
    # choose the cheapest exact method
    bc = tv.bit_length() + 1
    cap_bits = (W + 1) * bc
    cap_cost = n * cap_bits / 30.0 if cap_bits <= 4000000 else float("inf")
    bv = tw.bit_length() + 3
    val_bits = (tv + 1) * bv
    val_cost = n * val_bits / 30.0 if val_bits <= 4000000 else float("inf")
    mitm_cost = (1 << (n // 2 + 1)) * 30.0 if n <= 34 else float("inf")
    if cap_cost < float("inf") and cap_cost <= val_cost and cap_cost <= mitm_cost:
        return offset + dp_cap(usable, W, tv)
    if val_cost < float("inf") and val_cost <= mitm_cost:
        return offset + dp_val(usable, tv, tw, W)
    if mitm_cost < float("inf"):
        return offset + mitm(usable, W)
    return offset + frontier(usable, W)


# --------------------------------------------------------------------------
# I/O: read /input/<id>.in, write /output/<id>.out.
# --------------------------------------------------------------------------


def main():
    data = None
    stem = "out"
    try:
        names = sorted(os.listdir("/input"))
    except OSError:
        names = []
    if names:
        fn = names[0]
        stem = fn[:-3] if fn.endswith(".in") else fn
        with open("/input/" + fn, "rb") as f:
            data = f.read()
    else:
        data = sys.stdin.buffer.read()
    nums = list(map(int, data.split()))
    if not nums:
        return
    p = 0
    t = nums[0]
    p = 1
    out = []
    for _ in range(t):
        n = nums[p]
        wcap = nums[p + 1]
        p += 2
        items = [(nums[p + 2 * i], nums[p + 2 * i + 1]) for i in range(n)]
        p += 2 * n
        out.append(str(solve_case(items, wcap)))
    try:
        os.makedirs("/output", exist_ok=True)
        with open("/output/" + stem + ".out", "w") as f:
            f.write("\n".join(out) + "\n")
    except OSError:
        sys.stdout.write("\n".join(out) + "\n")


if __name__ == "__main__":
    main()
