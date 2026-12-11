"""Minimum Spanning Tree Blitz -- exact MST total weight, fastest solver.

Reads one graph from standard input (first line: vertex count n and edge
count m, then one line per edge with two 0-based endpoints and an integer
weight) and prints one integer: the exact total weight of the minimum
spanning tree, or -1 when the graph is not connected.

Method: Kruskal with iterative union-find (path halving + union by size),
stopping as soon as n-1 edges are taken. The sort dominates, so the input
is ordered by weight with the fastest available sort:

* large inputs (>= 2 MB) and NumPy present: ``np.fromstring`` parses the
  whole input into one int64 array (no per-token Python objects), and
  ``np.argsort`` orders the edges; the union-find loop then consumes the
  edges in blocks of 1M, converting each block to Python ints with
  ``tolist()`` (C speed, bounded memory, early exit usually means only
  the lightest blocks are ever materialised);
* otherwise (small input, or no NumPy): a stdlib-only path that parses
  the input in 8 MB chunks into an ``array('q')`` and sorts packed
  single-int edge keys ``((w - wmin) << 42) | (u << 21) | v`` (valid
  for n < 2**21), falling back to tuple sort for gigantic vertex counts
  and to an arbitrary-precision list parse if a weight ever exceeds
  int64.

Deterministic: same input, byte-identical output, every run. No network,
no randomness, no wall-clock use, no files read except the graph itself
(stdin, or the case's ``.in`` file under ``$MAKEFUN_INPUT_DIR`` when
stdin is empty). Pure Python 3.13, standard library only apart from the
optional NumPy fast path.
"""

import gc
import sys

# Use the NumPy path only when the input is big enough that its import
# (~0.1 s CPU) is repaid by the faster parse/sort; small inputs are
# faster on the stdlib path alone.
_NP_MIN_BYTES = 2_000_000
# Edges converted to Python ints per union-find block (bounds memory).
_BLOCK = 1_000_000
# Packed-key layout: 21 bits per endpoint, weight above bit 42.
_BITS = 21
_MASK = (1 << _BITS) - 1


def _kruskal(pairs, parent, size, total, taken, need):
    """Union-find over (weight, u, v) triples already in weight order.

    Returns (total, taken, done): done is True once n-1 edges are taken.
    """
    for w, u, v in pairs:
        while parent[u] != u:
            parent[u] = parent[parent[u]]
            u = parent[u]
        while parent[v] != v:
            parent[v] = parent[parent[v]]
            v = parent[v]
        if u != v:
            if size[u] < size[v]:
                u, v = v, u
            parent[v] = u
            size[u] += size[v]
            total += w
            taken += 1
            if taken == need:
                return total, taken, True
    return total, taken, False


def _kruskal_packed(keys, parent, size, total, taken, need, wmin):
    """Union-find over packed edge keys, in sorted order."""
    for key in keys:
        u = (key >> _BITS) & _MASK
        v = key & _MASK
        while parent[u] != u:
            parent[u] = parent[parent[u]]
            u = parent[u]
        while parent[v] != v:
            parent[v] = parent[parent[v]]
            v = parent[v]
        if u != v:
            if size[u] < size[v]:
                u, v = v, u
            parent[v] = u
            size[u] += size[v]
            total += (key >> (2 * _BITS)) + wmin
            taken += 1
            if taken == need:
                return total, taken, True
    return total, taken, False


def _solve_numpy(data):
    import numpy as np

    arr = np.fromstring(data, dtype=np.int64, sep=" ")
    if arr.size < 2:
        return -1
    n = int(arr[0])
    m = int(arr[1])
    if n <= 1:
        return 0
    m = min(m, (arr.size - 2) // 3)
    if m <= 0:
        return -1
    ws = arr[4:2 + 3 * m:3]
    us = arr[2:2 + 3 * m:3]
    vs = arr[3:2 + 3 * m:3]
    order = np.argsort(ws, kind="quicksort")
    parent = list(range(n))
    size = [1] * n
    total = 0
    taken = 0
    need = n - 1
    for s in range(0, m, _BLOCK):
        idx = order[s:s + _BLOCK]
        total, taken, done = _kruskal(
            zip(ws[idx].tolist(), us[idx].tolist(), vs[idx].tolist()),
            parent, size, total, taken, need)
        if done:
            return total
    return total if taken == need else -1


def _solve_array(data):
    """Stdlib-only path: chunked parse into array('q'), packed sort."""
    from array import array

    a = array("q")
    chunk = 8 * 1024 * 1024
    start = 0
    total_len = len(data)
    while start < total_len:
        end = data.rfind(b"\n", start, min(total_len, start + chunk))
        if end <= start:
            end = total_len
        a.extend(map(int, data[start:end].split()))
        start = end + 1
    if len(a) < 2:
        return -1
    n = a[0]
    m = a[1]
    if n <= 1:
        return 0
    m = min(m, (len(a) - 2) // 3)
    if m <= 0:
        return -1
    parent = list(range(n))
    size = [1] * n
    need = n - 1
    if n < 1 << _BITS:
        wmin = min(a[4:2 + 3 * m:3])
        keys = [((w - wmin) << (2 * _BITS)) | (u << _BITS) | v
                for w, u, v in zip(a[4:2 + 3 * m:3],
                                   a[2:2 + 3 * m:3],
                                   a[3:2 + 3 * m:3])]
        del a
        keys.sort()
        total, taken, _ = _kruskal_packed(keys, parent, size, 0, 0, need, wmin)
        return total if taken == need else -1
    edges = list(zip(a[4:2 + 3 * m:3], a[2:2 + 3 * m:3], a[3:2 + 3 * m:3]))
    del a
    edges.sort()
    total, taken, _ = _kruskal(edges, parent, size, 0, 0, need)
    return total if taken == need else -1


def _solve_list(data):
    """Last resort: arbitrary-precision weights (list parse, packed sort)."""
    a = list(map(int, data.split()))
    if len(a) < 2:
        return -1
    n = a[0]
    m = a[1]
    if n <= 1:
        return 0
    m = min(m, (len(a) - 2) // 3)
    if m <= 0:
        return -1
    parent = list(range(n))
    size = [1] * n
    need = n - 1
    if n < 1 << _BITS:
        wmin = min(a[4:2 + 3 * m:3])
        keys = [((w - wmin) << (2 * _BITS)) | (u << _BITS) | v
                for w, u, v in zip(a[4:2 + 3 * m:3],
                                   a[2:2 + 3 * m:3],
                                   a[3:2 + 3 * m:3])]
        del a
        keys.sort()
        total, taken, _ = _kruskal_packed(keys, parent, size, 0, 0, need, wmin)
        return total if taken == need else -1
    edges = list(zip(a[4:2 + 3 * m:3], a[2:2 + 3 * m:3], a[3:2 + 3 * m:3]))
    del a
    edges.sort()
    total, taken, _ = _kruskal(edges, parent, size, 0, 0, need)
    return total if taken == need else -1


def _read_input_file():
    """Read the case's .in file when stdin is empty (grader fallback)."""
    import os

    d = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    try:
        names = sorted(fn for fn in os.listdir(d) if fn.endswith(".in"))
    except OSError:
        return b""
    if not names:
        return b""
    try:
        with open(os.path.join(d, names[0]), "rb") as f:
            return f.read()
    except OSError:
        return b""


def _solve(data):
    if not data:
        return -1
    if len(data) >= _NP_MIN_BYTES:
        try:
            return _solve_numpy(data)
        except Exception:
            pass
    try:
        return _solve_array(data)
    except Exception:
        return _solve_list(data)


def main():
    gc.disable()
    data = sys.stdin.buffer.read()
    if not data:
        data = _read_input_file()
    sys.stdout.write(str(_solve(data)) + "\n")


if __name__ == "__main__":
    main()
