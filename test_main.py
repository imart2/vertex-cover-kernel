"""Tests for main.py: known cases, edge cases, and fuzz vs brute force.

Run with: python3 test_main.py
"""

import random

from main import solve_batch, solve_graph


def brute(n, edges):
    adj = [0] * n
    for u, v in edges:
        adj[u] |= 1 << v
        adj[v] |= 1 << u
    best = n
    for mask in range(1 << n):
        size = mask.bit_count()
        if size >= best:
            continue
        if all((mask >> v) & 1 or not (adj[v] & ~mask) for v in range(n)):
            best = size
    return best


def check(n, edges, expected):
    flat = [x for edge in edges for x in edge]
    got = solve_graph(n, flat)
    assert got == expected, (n, edges, expected, got)


def main():
    # Public sample batch.
    sample = (b"3\n5 5\n0 1\n1 2\n2 3\n3 4\n4 0\n"
              b"4 6\n0 1\n0 2\n0 3\n1 2\n1 3\n2 3\n"
              b"4 3\n0 1\n1 2\n2 3\n")
    assert solve_batch(sample) == "3\n3\n2\n"

    # Edge cases.
    check(1, [], 0)                       # single isolated vertex
    check(40, [], 0)                      # no edges
    check(40, [(0, 1)], 1)                # one edge, 38 isolated
    check(2, [(0, 1), (1, 0), (0, 1)], 1)  # duplicate edges
    check(3, [(0, 1), (1, 2), (2, 0)], 2)  # triangle
    check(5, [(i, (i + 1) % 5) for i in range(5)], 3)    # C5
    check(40, [(i, (i + 1) % 40) for i in range(40)], 20)  # C40
    check(40, [(i, i + 1) for i in range(39)], 20)       # path
    check(40, [(0, i) for i in range(1, 40)], 1)         # star
    complete40 = [(u, v) for u in range(40) for v in range(u + 1, 40)]
    check(40, complete40, 39)
    check(40, complete40 + [(v, u) for u, v in complete40], 39)  # doubled
    bipartite = [(u, v) for u in range(20) for v in range(20, 40)]
    check(40, bipartite, 20)              # K20,20
    check(6, [(0, 1), (1, 2), (2, 0), (3, 4), (4, 5), (5, 3)], 4)  # 2 triangles

    # Fuzz against brute force, including duplicate/reversed edges.
    rng = random.Random(20261214)
    for _ in range(1500):
        n = rng.randint(1, 15)
        p = rng.choice([0.0, 0.1, 0.3, 0.5, 0.8, 1.0])
        edges = [(u, v) for u in range(n) for v in range(u + 1, n)
                 if rng.random() < p]
        noisy = edges + [(v, u) for u, v in edges[:4]]
        rng.shuffle(noisy)
        check(n, noisy, brute(n, edges))
    print("all tests passed")


if __name__ == "__main__":
    main()
