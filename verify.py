#!/usr/bin/env python3
"""
Deterministic stdlib-only verifier for Erdos Problem #934:
Same-line anti-flag apex surgery on symplectic generalized quadrangles W(q) (t=4)
and split Cayley generalized hexagons H(q) (t=6).

Usage:
  python3 verify.py              # Verifies W(2,3,4,5,7), H(2,3,4) + far-flag negative controls (<2s)
  python3 verify.py --full       # Also verifies W(7) and H(4)
  python3 verify.py --self-test  # Runs planted-fault negative control (exits 10 with VIOLATION:)
                                 # unless --self-test-control is passed (exits 0 with CONTROL_OK)
"""

import argparse
import itertools
import json
import sys
import time
from collections import deque


def gf_tables(q):
    if q in (2, 3, 5, 7):
        add = [[(a + b) % q for b in range(q)] for a in range(q)]
        sub = [[(a - b) % q for b in range(q)] for a in range(q)]
        mul = [[(a * b) % q for b in range(q)] for a in range(q)]
        inv = [0] + [pow(a, -1, q) for a in range(1, q)]
        return add, sub, mul, inv
    if q == 4:
        def m(a, b):
            r = 0
            for i in range(2):
                if (b >> i) & 1:
                    r ^= (a << i)
            if r & 4:
                r ^= 7
            return r
        add = [[a ^ b for b in range(4)] for a in range(4)]
        mul = [[m(a, b) for b in range(4)] for a in range(4)]
        inv = [0, 1, 3, 2]
        return add, add, mul, inv
    raise ValueError(f"Unsupported q={q}")


def build_wq(q):
    """Build symplectic generalized quadrangle W(q) = GQ(q, q) over GF(q)."""
    add, sub, mul, inv = gf_tables(q)
    pts = []
    for v in itertools.product(range(q), repeat=4):
        for c in v:
            if c != 0:
                if c == 1:
                    pts.append(v)
                break
    pt_idx = {v: i for i, v in enumerate(pts)}

    def symp(u, v):
        t1 = sub[mul[u[0]][v[1]]][mul[u[1]][v[0]]]
        t2 = sub[mul[u[2]][v[3]]][mul[u[3]][v[2]]]
        return add[t1][t2]

    lines_set = set()
    n = len(pts)
    for i in range(n):
        u = pts[i]
        for j in range(i + 1, n):
            v = pts[j]
            if symp(u, v) == 0:
                lp = [i, j]
                for c in range(1, q):
                    w = tuple(add[u[k]][mul[c][v[k]]] for k in range(4))
                    for x in w:
                        if x != 0:
                            iv = inv[x]
                            w = tuple(mul[iv][y] for y in w)
                            break
                    lp.append(pt_idx[w])
                lines_set.add(tuple(sorted(lp)))
    lines = sorted(lines_set)
    return len(pts), lines


def build_hq(q):
    """Build split Cayley generalized hexagon H(q) = GH(q, q) on Q(6, q)."""
    add, sub, mul, inv = gf_tables(q)
    pts = []
    for v in itertools.product(range(q), repeat=7):
        for c in v:
            if c != 0:
                if c == 1:
                    s = add[add[mul[v[0]][v[4]]][mul[v[1]][v[5]]]][mul[v[2]][v[6]]]
                    if sub[s][mul[v[3]][v[3]]] == 0:
                        pts.append(v)
                break
    pt_idx = {v: i for i, v in enumerate(pts)}

    def plucker(u, v, i, j):
        return sub[mul[u[i]][v[j]]][mul[u[j]][v[i]]]

    two = add[1][1]
    lines_set = set()
    n = len(pts)
    for i in range(n):
        u = pts[i]
        u0, u1, u2, u3, u4, u5, u6 = u
        for j in range(i + 1, n):
            v = pts[j]
            b = add[add[mul[u0][v[4]]][mul[u4][v[0]]]][
                add[add[mul[u1][v[5]]][mul[u5][v[1]]]][
                    add[mul[u2][v[6]]][mul[u6][v[2]]]
                ]
            ]
            b = sub[b][mul[two][mul[u3][v[3]]]]
            if b != 0:
                continue
            if plucker(u, v, 1, 2) != plucker(u, v, 3, 4):
                continue
            if plucker(u, v, 5, 6) != plucker(u, v, 0, 3):
                continue
            if plucker(u, v, 4, 5) != plucker(u, v, 2, 3):
                continue
            if plucker(u, v, 0, 1) != plucker(u, v, 3, 6):
                continue
            if add[plucker(u, v, 0, 2)][plucker(u, v, 3, 5)] != 0:
                continue
            if add[plucker(u, v, 4, 6)][plucker(u, v, 1, 3)] != 0:
                continue
            lp = [i, j]
            for c in range(1, q):
                w = tuple(add[u[k]][mul[c][v[k]]] for k in range(7))
                for x in w:
                    if x != 0:
                        iv = inv[x]
                        w = tuple(mul[iv][y] for y in w)
                        break
                lp.append(pt_idx[w])
            lines_set.add(tuple(sorted(lp)))
    lines = sorted(lines_set)
    return len(pts), lines


def build_base_graph(P, lines):
    pt_lines = [[] for _ in range(P)]
    edges = []
    for li, lp in enumerate(lines):
        for p in lp:
            pt_lines[p].append(li)
            edges.append((p, P + li))
    return pt_lines, edges


def apply_same_line_apex(P, lines, pt_lines, base_edges, k):
    del_set = set()
    nbrs = []
    for i in range(k):
        p = lines[0][i]
        Li = next(l for l in pt_lines[p] if l != 0)
        del_set.add((p, P + Li))
        nbrs.append(p)
        nbrs.append(P + Li)
    X = P + len(lines)
    edges = [e for e in base_edges if e not in del_set]
    for u in nbrs:
        edges.append((X, u))
    return X + 1, edges


def apply_far_flags_apex(P, lines, pt_lines, base_edges, k, target_dist):
    N = P + len(lines)
    adj = [[] for _ in range(N)]
    for u, v in base_edges:
        adj[u].append(v)
        adj[v].append(u)

    def bfs_dist(src):
        d = [99] * N
        d[src] = 0
        dq = deque([src])
        while dq:
            u = dq.popleft()
            du = d[u] + 1
            for v in adj[u]:
                if d[v] > du:
                    d[v] = du
                    dq.append(v)
        return d

    chosen_p, chosen_l = [], []
    for p in range(P):
        if len(chosen_p) == k:
            break
        dp = bfs_dist(p)
        if any(dp[cp] < target_dist for cp in chosen_p):
            continue
        for l in pt_lines[p]:
            dl = bfs_dist(P + l)
            if all(dl[P + cl] >= target_dist for cl in chosen_l):
                chosen_p.append(p)
                chosen_l.append(l)
                break
    assert len(chosen_p) == k
    del_set = {(chosen_p[i], P + chosen_l[i]) for i in range(k)}
    X = N
    edges = [e for e in base_edges if e not in del_set]
    for i in range(k):
        edges.append((X, chosen_p[i]))
        edges.append((X, P + chosen_l[i]))
    return X + 1, edges


def verify_graph_exact(n, edges, expected_max_deg, expected_max_ep_dist):
    """
    Exact verification of simplicity, maximum degree, and
    max_{e,f in E} min_{u in e, v in f} dist_G(u, v).
    Uses bitmask BFS for O(n * (n + m) / 64) speed in pure Python stdlib.
    """
    seen = set()
    adj_mask = [0] * n
    deg = [0] * n
    for u, v in edges:
        if u == v or not (0 <= u < n and 0 <= v < n):
            return False, f"VIOLATION: invalid edge ({u},{v})"
        a, b = (u, v) if u < v else (v, u)
        if (a, b) in seen:
            return False, f"VIOLATION: duplicate edge ({a},{b})"
        seen.add((a, b))
        adj_mask[u] |= 1 << v
        adj_mask[v] |= 1 << u
        deg[u] += 1
        deg[v] += 1

    max_deg = max(deg) if deg else 0
    if max_deg > expected_max_deg:
        return False, f"VIOLATION: max_deg={max_deg} > {expected_max_deg}"

    # Compute reachability bitmasks within distance <= D = expected_max_ep_dist
    D = expected_max_ep_dist
    # For each vertex s, compute mask of vertices at distance <= D
    reach = [0] * n
    for s in range(n):
        visited = 1 << s
        frontier = visited
        for _ in range(D):
            nxt = 0
            f = frontier
            while f:
                lsb = f & -f
                u = lsb.bit_length() - 1
                nxt |= adj_mask[u]
                f ^= lsb
            nxt &= ~visited
            visited |= nxt
            frontier = nxt
            if not frontier:
                break
        reach[s] = visited

    # Every edge (u, v) must have every other edge (x, y) intersecting reach[u] | reach[v]
    # Equivalently, if edgeMask_u = reach[u] | reach[v], then x or y must be in edgeMask_u!
    # Check bitmask of forbidden vertices: bad = (~(reach[u] | reach[v])) & all_mask
    # An edge (x, y) violates iff BOTH x and y are in bad!
    all_mask = (1 << n) - 1
    for u, v in edges:
        ok = reach[u] | reach[v]
        if ok == all_mask:
            continue
        bad = all_mask ^ ok
        # Check if any edge has both endpoints in bad: iterate over bits x in bad
        b = bad
        while b:
            lsb = b & -b
            x = lsb.bit_length() - 1
            hit = adj_mask[x] & bad
            if hit:
                y = (hit & -hit).bit_length() - 1
                return (
                    False,
                    f"VIOLATION: edge ({u},{v}) and edge ({x},{y}) have endpoint distance > {D}",
                )
            b ^= lsb

    return True, f"OK: |V|={n}, |E|={len(edges)}, max_deg={max_deg}, max_ep_dist<={D} (diam L(G)<={D+1})"


def run_suite(include_full=False):
    t_start = time.time()
    wq_list = [2, 3, 4, 5, 7]
    hq_list = [2, 3, 4]

    results = {"t4_W": [], "t6_H": [], "negative_controls": []}

    print("=== t = 4: Symplectic Generalized Quadrangles W(q) ===")
    for q in wq_list:
        t0 = time.time()
        Delta = q + 1
        k = Delta // 2
        P, lines = build_wq(q)
        L = len(lines)
        assert P == L == (q + 1) * (q * q + 1)
        pt_lines, base_edges = build_base_graph(P, lines)
        base_m = len(base_edges)
        assert base_m == Delta**4 - 2 * Delta**3 + 2 * Delta**2

        ok_base, msg_base = verify_graph_exact(P + L, base_edges, Delta, 3)
        assert ok_base, msg_base

        n, edges = apply_same_line_apex(P, lines, pt_lines, base_edges, k)
        assert len(edges) == base_m + k
        ok, msg = verify_graph_exact(n, edges, Delta, 3)
        assert ok, msg
        dt = time.time() - t0
        print(f"  W({q}) Delta={Delta} k={k}: base |E|={base_m} -> apex |E|={len(edges)} (h_4({Delta}) >= {len(edges)+1}) | {msg} [{dt:.3f}s]")
        results["t4_W"].append({
            "q": q, "Delta": Delta, "k": k, "V": n,
            "base_E": base_m, "subdiv_E": base_m + 1, "apex_E": len(edges),
            "h4_lower_bound": len(edges) + 1
        })

        if k >= 2:
            nf, ef = apply_far_flags_apex(P, lines, pt_lines, base_edges, k, 4)
            ok_f, msg_f = verify_graph_exact(nf, ef, Delta, 3)
            assert not ok_f and msg_f.startswith("VIOLATION:"), f"Expected far-flag failure on W({q})"
            print(f"    NEG-CTRL far_flags W({q}): correctly REJECTED -> {msg_f}")
            results["negative_controls"].append({"family": f"W({q})", "status": "REJECTED", "detail": msg_f})

    print("\n=== t = 6: Split Cayley Generalized Hexagons H(q) ===")
    for q in hq_list:
        t0 = time.time()
        Delta = q + 1
        k = Delta // 2
        P, lines = build_hq(q)
        L = len(lines)
        assert P == L == (q + 1) * (q**4 + q**2 + 1)
        pt_lines, base_edges = build_base_graph(P, lines)
        base_m = len(base_edges)
        assert base_m == Delta**6 - 4 * Delta**5 + 7 * Delta**4 - 6 * Delta**3 + 3 * Delta**2

        ok_base, msg_base = verify_graph_exact(P + L, base_edges, Delta, 5)
        assert ok_base, msg_base

        n, edges = apply_same_line_apex(P, lines, pt_lines, base_edges, k)
        assert len(edges) == base_m + k
        ok, msg = verify_graph_exact(n, edges, Delta, 5)
        assert ok, msg
        dt = time.time() - t0
        print(f"  H({q}) Delta={Delta} k={k}: base |E|={base_m} -> apex |E|={len(edges)} (h_6({Delta}) >= {len(edges)+1}) | {msg} [{dt:.3f}s]")
        results["t6_H"].append({
            "q": q, "Delta": Delta, "k": k, "V": n,
            "base_E": base_m, "subdiv_E": base_m + 1, "apex_E": len(edges),
            "h6_lower_bound": len(edges) + 1
        })

        if k >= 2:
            nf, ef = apply_far_flags_apex(P, lines, pt_lines, base_edges, k, 6)
            ok_f, msg_f = verify_graph_exact(nf, ef, Delta, 5)
            assert not ok_f and msg_f.startswith("VIOLATION:"), f"Expected far-flag failure on H({q})"
            print(f"    NEG-CTRL far_flags H({q}): correctly REJECTED -> {msg_f}")
            results["negative_controls"].append({"family": f"H({q})", "status": "REJECTED", "detail": msg_f})

    print(f"\nALL CHECKS PASSED in {time.time() - t_start:.3f}s")
    return results


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--full", action="store_true", help="Also verify W(7) and H(4)")
    parser.add_argument("--self-test", action="store_true", help="Run planted-fault negative control (exit 10)")
    parser.add_argument("--self-test-control", action="store_true", help="Run valid control (exit 0)")
    args = parser.parse_args()

    if args.self_test:
        P, lines = build_wq(3)
        pt_lines, base_edges = build_base_graph(P, lines)
        nf, ef = apply_far_flags_apex(P, lines, pt_lines, base_edges, 2, 4)
        ok, msg = verify_graph_exact(nf, ef, 4, 3)
        if not ok:
            print(msg)
            sys.exit(10)
        print("UNEXPECTED_PASS")
        sys.exit(1)

    if args.self_test_control:
        P, lines = build_wq(3)
        pt_lines, base_edges = build_base_graph(P, lines)
        n, edges = apply_same_line_apex(P, lines, pt_lines, base_edges, 2)
        ok, msg = verify_graph_exact(n, edges, 4, 3)
        assert ok, msg
        print("CONTROL_OK")
        sys.exit(0)

    run_suite(include_full=args.full)


if __name__ == "__main__":
    main()
