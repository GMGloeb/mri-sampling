"""Arithmetic of spoke orderings: continued fractions, A*, exact prefix-gap statistics.

Conventions (from PROTOCOL.md §2):
  * N evenly spaced spokes on [0, pi); grid index x_n = n*p mod N, gcd(p, N) = 1.
  * A(p/N) = largest partial quotient after the leading 0, with a final quotient of 2 written as 1,1.
  * A*(p, N) = min(A(p/N), A((N-p)/N)).
  * Gaps are measured in grid units on the cyclic grid Z/N.
  * M(p, N) = max_{3<=w<=N} w * maxgap(w) / N ; also mean over the same w and the worst max/min gap ratio.
"""
import math
import numpy as np
from numba import njit


def cf(p, N):
    """Partial quotients [a0; a1, ..., ak] of p/N."""
    a = []
    x, y = p, N
    while y:
        a.append(x // y)
        x, y = y, x % y
    return a


def A_of(p, N):
    q = cf(p, N)[1:]
    if not q:
        return 0
    if len(q) >= 2 and q[-1] == 2:
        q = q[:-1] + [1, 1]
    return max(q)


def Astar(p, N):
    return min(A_of(p, N), A_of(N - p, N))


@njit(cache=True)
def _A_nb(p, N):
    x, y = p, N
    # skip a0
    a0 = x // y
    x, y = y, x - a0 * y
    best = 0
    last = 0
    second_last_exists = False
    cnt = 0
    while y:
        a = x // y
        x, y = y, x - a * y
        if cnt >= 1:
            if last > best:
                best = last
        last = a
        cnt += 1
    # handle the final quotient
    if cnt >= 2 and last == 2:
        if 1 > best:
            best = 1
    else:
        if last > best:
            best = last
    return best


@njit(cache=True)
def Astar_nb(p, N):
    a = _A_nb(p, N)
    b = _A_nb(N - p, N)
    return a if a < b else b


@njit(cache=True)
def gap_stats(order, N, wmin=3):
    """Exact prefix gap statistics for an ordering `order` (a permutation of 0..N-1 on the cyclic grid).

    Returns (M, mean_over_w, worst_ratio, maxgap_arr, mingap_arr) where maxgap_arr[w], mingap_arr[w]
    are the largest/smallest cyclic gap among the first w points (w = 1..N).
    Max gap is computed backwards with a doubly linked list (gaps only merge when points are removed),
    min gap forwards by brute insertion into a sorted array (O(N^2) worst, used only for small N),
    so use gap_stats_mult for multiplicative orderings where min gap has an O(1) update.
    """
    nxt = np.empty(N, np.int64)
    prv = np.empty(N, np.int64)
    for i in range(N):
        nxt[i] = (i + 1) % N
        prv[i] = (i - 1) % N
    maxgap = np.zeros(N + 1, np.int64)
    cur = 1
    maxgap[N] = 1
    for w in range(N, 1, -1):
        x = order[w - 1]
        a = prv[x]
        b = nxt[x]
        nxt[a] = b
        prv[b] = a
        g = (b - a) % N
        if g == 0:
            g = N
        if g > cur:
            cur = g
        maxgap[w - 1] = cur
    maxgap[1] = N
    # min gap forward: sorted insertion
    mingap = np.zeros(N + 1, np.int64)
    srt = np.empty(N, np.int64)
    srt[0] = order[0]
    m = 1
    mingap[1] = N
    curmin = N
    for w in range(2, N + 1):
        x = order[w - 1]
        # binary search
        lo, hi = 0, m
        while lo < hi:
            mid = (lo + hi) // 2
            if srt[mid] < x:
                lo = mid + 1
            else:
                hi = mid
        for j in range(m, lo, -1):
            srt[j] = srt[j - 1]
        srt[lo] = x
        m += 1
        left = srt[lo - 1] if lo > 0 else srt[m - 1] - N
        right = srt[lo + 1] if lo + 1 < m else srt[0] + N
        d1 = x - left
        d2 = right - x
        if d1 < curmin:
            curmin = d1
        if d2 < curmin:
            curmin = d2
        mingap[w] = curmin
    M = 0.0
    s = 0.0
    cnt = 0
    worst_ratio = 0.0
    for w in range(wmin, N + 1):
        v = w * maxgap[w] / N
        if v > M:
            M = v
        s += v
        cnt += 1
        r = maxgap[w] / mingap[w]
        if r > worst_ratio:
            worst_ratio = r
    return M, s / cnt, worst_ratio, maxgap, mingap


@njit(cache=True)
def gap_stats_mult(p, N, wmin=3):
    """Same as gap_stats for the multiplicative ordering x_n = n p mod N, in O(N).
    Min gap among first w points = min_{1<=k<w} ||k p||_N (all pairwise differences are k p, |k| < w)."""
    nxt = np.empty(N, np.int64)
    prv = np.empty(N, np.int64)
    for i in range(N):
        nxt[i] = (i + 1) % N
        prv[i] = (i - 1) % N
    maxgap = np.zeros(N + 1, np.int64)
    cur = 1
    maxgap[N] = 1
    for w in range(N, 1, -1):
        x = ((w - 1) * p) % N
        a = prv[x]
        b = nxt[x]
        nxt[a] = b
        prv[b] = a
        g = (b - a) % N
        if g == 0:
            g = N
        if g > cur:
            cur = g
        maxgap[w - 1] = cur
    maxgap[1] = N
    mingap = np.zeros(N + 1, np.int64)
    mingap[1] = N
    curmin = N
    for w in range(2, N + 1):
        r = ((w - 1) * p) % N
        d = r if r < N - r else N - r
        if d < curmin:
            curmin = d
        mingap[w] = curmin
    M = 0.0
    s = 0.0
    cnt = 0
    worst_ratio = 0.0
    for w in range(wmin, N + 1):
        v = w * maxgap[w] / N
        if v > M:
            M = v
        s += v
        cnt += 1
        rr = maxgap[w] / mingap[w]
        if rr > worst_ratio:
            worst_ratio = rr
    return M, s / cnt, worst_ratio, maxgap, mingap


def mult_order(p, N):
    return (np.arange(N, dtype=np.int64) * p) % N


def prefix_gaps(points, period):
    """Sorted cyclic gaps of a set of points on a circle of length `period`."""
    a = np.sort(np.asarray(points, dtype=float) % period)
    return np.diff(np.append(a, a[0] + period))


def distinct_gaps(points, period, rtol=1e-9):
    g = np.sort(prefix_gaps(points, period))
    if len(g) == 0:
        return 0
    d = [g[0]]
    for x in g[1:]:
        if abs(x - d[-1]) > rtol * period:
            d.append(x)
    return len(d)


PHI = (1 + 5 ** 0.5) / 2


def fib_upto(n):
    f = [1, 1]
    while f[-1] < n:
        f.append(f[-1] + f[-2])
    return f


def smallest_p_with_Astar(N, A, pmax=None):
    for p in range(1, N // 2 + 1):
        if math.gcd(p, N) == 1 and Astar(p, N) == A:
            return p
    return None
