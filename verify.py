"""Independent exact verifier for reversible-threshold-conversion-bounds.

Verifies:
1. Theorem 1 (universal weighted lower bound sum_{v in S} min(f(v), deg(v)+1) >= n),
   Lyapunov monotonicity L_0(c_t, c_{t+1}) <= L_0(c_{t+1}, c_{t+2}),
   and Corollary 2 (equality rigidity: c_{t-1} <= c_{t+1} and S(c_0, v) = f(v) on O_1).
2. Theorem 2 (exact characterization of r_f(T) = n on trees with f in {1, 2}),
   Corollary 2 / Tree DP (O(n) 5-state counting vs brute force on paths and random trees),
   and Proposition 1 (sharpness of the tree hypothesis on C_3 and the 7-vertex unicyclic graph).
3. Theorem 3 (tightness r_f(T) = ceil(n/2) on corona trees and subdivided stars,
   and exact star lower bound min_{f in {1,2}} r_f(S_n) = n - 2 for n = 4..7).
"""

from __future__ import annotations

import random
from itertools import product


def adj_masks(n: int, edges: list[tuple[int, int]]) -> list[int]:
    adj = [0] * n
    for u, v in edges:
        adj[u] |= 1 << v
        adj[v] |= 1 << u
    return adj


def step(n: int, adj: list[int], f: list[int], state: int) -> int:
    nxt = 0
    for v in range(n):
        bv = (state >> v) & 1
        diff = adj[v] & ((~state) if bv else state)
        if diff.bit_count() >= f[v]:
            bv ^= 1
        if bv:
            nxt |= 1 << v
    return nxt


def simulate_trajectory(n: int, adj: list[int], f: list[int], s: int) -> tuple[bool, list[int]]:
    full = (1 << n) - 1
    traj = [s]
    cur = s
    seen = {s}
    for _ in range(max(100, 4 * n)):
        if cur == full:
            return True, traj
        if cur == 0:
            return False, traj
        cur = step(n, adj, f, cur)
        traj.append(cur)
        if cur == full:
            return True, traj
        if cur in seen:
            return False, traj
        seen.add(cur)
    return False, traj


def S_val(n: int, adj: list[int], f: list[int], c: int, v: int) -> int:
    deg = adj[v].bit_count()
    nbr_ones = (adj[v] & c).bit_count()
    cv = (c >> v) & 1
    return nbr_ones + (2 * f[v] - deg - 1) * cv


def lyapunov_L0(n: int, adj: list[int], f: list[int], x: int, y: int) -> int:
    total = 0
    for v in range(n):
        xv = (x >> v) & 1
        yv = (y >> v) & 1
        total -= f[v] * xv
        if yv:
            total += S_val(n, adj, f, x, v) - f[v]
    return total


def min_conversion_number(n: int, adj: list[int], f: list[int]) -> int:
    full = (1 << n) - 1
    by_k: list[list[int]] = [[] for _ in range(n + 1)]
    for s in range(1, full + 1):
        by_k[s.bit_count()].append(s)
    for k in range(1, n + 1):
        for s in by_k[k]:
            conv, _ = simulate_trajectory(n, adj, f, s)
            if conv:
                return k
    return n


def has_nontrivial_conversion_exact(n: int, adj: list[int], f: list[int]) -> bool:
    full = (1 << n) - 1
    for s in range(1, full):
        conv, _ = simulate_trajectory(n, adj, f, s)
        if conv:
            return True
    return False


def violates_noA_or_noB(n: int, adj: list[int], f: list[int]) -> bool:
    # Condition (A): exists v with f[v] == 2, deg(v) >= 2, and all neighbors have f == 2
    for v in range(n):
        if f[v] == 2 and adj[v].bit_count() >= 2:
            if all(f[u] == 2 for u in range(n) if (adj[v] >> u) & 1):
                return True
    # Condition (B): exists 1-component C where every v in C has a neighbor with f == 2
    vis = [False] * n
    for v in range(n):
        if f[v] == 1 and not vis[v]:
            comp = []
            q = [v]
            vis[v] = True
            while q:
                x = q.pop()
                comp.append(x)
                for u in range(n):
                    if ((adj[x] >> u) & 1) and f[u] == 1 and not vis[u]:
                        vis[u] = True
                        q.append(u)
            if all(
                any(((adj[x] >> u) & 1) and f[u] == 2 for u in range(n))
                for x in comp
            ):
                return True
    return False


def count_trivial_tree_dp(n: int, edges: list[tuple[int, int]]) -> int:
    adj_list: list[list[int]] = [[] for _ in range(n)]
    for u, v in edges:
        adj_list[u].append(v)
        adj_list[v].append(u)
    parent = [-1] * n
    order = [0]
    for v in order:
        for u in adj_list[v]:
            if u != parent[v]:
                parent[u] = v
                order.append(u)
    s2_sat = [0] * n
    s2_need = [0] * n
    s1_done = [0] * n
    s1_pure = [0] * n
    s1_need = [0] * n
    for v in reversed(order):
        ch = [u for u in adj_list[v] if u != parent[v]]
        deg = len(adj_list[v])
        p_all = 1
        p_no1 = 1
        for c in ch:
            p_all *= s2_sat[c] + s1_done[c]
            p_no1 *= s2_sat[c]
        if deg <= 1:
            s2_sat[v] = p_all
            s2_need[v] = 0
        else:
            s2_sat[v] = p_all - p_no1
            s2_need[v] = p_no1
        p_abc = 1
        p_ac = 1
        p_c = 1
        for c in ch:
            A = s2_sat[c] + s2_need[c]
            B = s1_done[c] + s1_pure[c]
            C = s1_need[c]
            p_abc *= A + B + C
            p_ac *= A + C
            p_c *= C
        s1_done[v] = p_abc - p_ac
        s1_pure[v] = p_c
        s1_need[v] = p_ac - p_c
    return s2_sat[0] + s1_done[0] + s1_pure[0]


def verify_theorem1(seed: int = 2026) -> dict[str, int]:
    rng = random.Random(seed)
    checked_trajs = 0
    equality_cases = 0
    for n in range(3, 9):
        full = (1 << n) - 1
        for trial in range(40):
            edges = [(rng.randrange(v), v) for v in range(1, n)]
            if trial >= 20:
                for _ in range(rng.randrange(1, n + 2)):
                    u, v = rng.randrange(n), rng.randrange(n)
                    if u != v and (u, v) not in edges and (v, u) not in edges:
                        edges.append((u, v))
            adj = adj_masks(n, edges)
            degs = [adj[v].bit_count() for v in range(n)]
            f = [rng.randint(1, degs[v] + 2) for v in range(n)]
            f_eff = [min(f[v], degs[v] + 1) for v in range(n)]
            for s in range(1, full):
                conv, traj = simulate_trajectory(n, adj, f, s)
                if not conv:
                    continue
                checked_trajs += 1
                sum_feff = sum(f_eff[v] for v in range(n) if (s >> v) & 1)
                assert sum_feff >= n, f"Theorem 1 violated: {sum_feff} < {n}"
                # Check Lyapunov monotonicity on f_eff
                traj_ext = traj + [full]
                L_vals = [lyapunov_L0(n, adj, f_eff, traj_ext[i], traj_ext[i + 1]) for i in range(len(traj))]
                for i in range(len(L_vals) - 1):
                    assert L_vals[i] <= L_vals[i + 1], f"Lyapunov decreased: {L_vals}"
                assert L_vals[-1] == -n
                assert L_vals[0] >= -sum_feff
                # Check Corollary 2 (equality rigidity)
                if sum_feff == n:
                    equality_cases += 1
                    for i in range(1, len(traj) - 1):
                        # c_{i-1} <= c_{i+1} bitwise
                        assert (traj[i - 1] & ~traj[i + 1]) == 0, "Equality rigidity failed"
                    c0, c1 = traj[0], traj_ext[1]
                    for v in range(n):
                        if (c1 >> v) & 1:
                            assert S_val(n, adj, f_eff, c0, v) == f_eff[v]
    return {"checked_trajs": checked_trajs, "equality_cases": equality_cases}


def verify_theorem2_and_dp(seed: int = 2026) -> dict[str, int]:
    rng = random.Random(seed)
    tree_f_checked = 0
    for n in range(2, 9):
        for _ in range(30):
            edges = [(rng.randrange(v), v) for v in range(1, n)]
            adj = adj_masks(n, edges)
            for _ in range(8):
                f = [rng.choice([1, 2]) for _ in range(n)]
                actual_lt_n = has_nontrivial_conversion_exact(n, adj, f)
                pred_lt_n = violates_noA_or_noB(n, adj, f)
                assert actual_lt_n == pred_lt_n, f"Theorem 2 mismatch on n={n}, edges={edges}, f={f}"
                tree_f_checked += 1

    # Verify 5-state tree DP against brute force on paths P_2..P_10 and random trees
    path_counts = []
    for n in range(2, 11):
        edges = [(i, i + 1) for i in range(n - 1)]
        adj = adj_masks(n, edges)
        dp_c = count_trivial_tree_dp(n, edges)
        brute_c = sum(1 for f in product([1, 2], repeat=n) if not violates_noA_or_noB(n, adj, list(f)))
        assert dp_c == brute_c
        path_counts.append(dp_c)
    assert path_counts == [2, 3, 5, 7, 11, 16, 24, 36, 54]

    dp_trees_checked = 0
    for n in range(2, 10):
        for _ in range(25):
            edges = [(rng.randrange(v), v) for v in range(1, n)]
            adj = adj_masks(n, edges)
            dp_c = count_trivial_tree_dp(n, edges)
            brute_c = sum(1 for f in product([1, 2], repeat=n) if not violates_noA_or_noB(n, adj, list(f)))
            assert dp_c == brute_c
            dp_trees_checked += 1

    # Verify Proposition 1 (sharpness of tree hypothesis)
    # Part 1: C_3 with f = [2, 1, 1] violates (No B) yet r_f(C_3) = 3
    adj_c3 = adj_masks(3, [(0, 1), (1, 2), (2, 0)])
    f_c3 = [2, 1, 1]
    assert violates_noA_or_noB(3, adj_c3, f_c3) is True
    assert min_conversion_number(3, adj_c3, f_c3) == 3

    # Part 2: 7-vertex unicyclic graph (triangle 0-1-2, leaves 3,4 on 0; 5 on 1; 6 on 2)
    edges_u7 = [(0, 1), (1, 2), (2, 0), (0, 3), (0, 4), (1, 5), (2, 6)]
    adj_u7 = adj_masks(7, edges_u7)
    f_u7 = [2, 1, 1, 2, 2, 2, 2]
    # Check S = {3, 4, 5, 6} converts in 1 round
    s_u7 = (1 << 3) | (1 << 4) | (1 << 5) | (1 << 6)
    assert step(7, adj_u7, f_u7, s_u7) == (1 << 7) - 1
    assert min_conversion_number(7, adj_u7, f_u7) <= 4

    return {"tree_f_checked": tree_f_checked, "dp_trees_checked": dp_trees_checked}


def verify_theorem3() -> dict[str, object]:
    # 1. Corona trees T_0 o K_1 for m = 2..5 (n = 4, 6, 8, 10)
    for m in range(2, 6):
        n = 2 * m
        # T_0 = star on 0..m-1, leaves m..2m-1 attached to 0..m-1
        edges = [(0, i) for i in range(1, m)] + [(i, m + i) for i in range(m)]
        adj = adj_masks(n, edges)
        f = [2] * m + [1] * m
        s = (1 << m) - 1
        assert step(n, adj, f, s) == (1 << n) - 1
        if n <= 8:
            assert min_conversion_number(n, adj, f) == m

    # 2. Subdivided stars S_{k,2} for k = 2..5 (n = 5, 7, 9, 11)
    for k in range(2, 6):
        n = 2 * k + 1
        edges = []
        f = [1] * n
        s = 1  # center 0
        for i in range(k):
            mid = 1 + 2 * i
            leaf = 2 + 2 * i
            edges.append((0, mid))
            edges.append((mid, leaf))
            f[mid] = 2
            s |= 1 << mid
        adj = adj_masks(n, edges)
        assert step(n, adj, f, s) == (1 << n) - 1
        if n <= 9:
            assert min_conversion_number(n, adj, f) == k + 1

    # 3. Exhaustive star S_n check for n = 4, 5, 6, 7 over ALL 2^n threshold functions f in {1, 2}^n
    star_mins: dict[int, int] = {}
    for n in range(4, 8):
        edges = [(0, i) for i in range(1, n)]
        adj = adj_masks(n, edges)
        min_r = n
        for f_tup in product([1, 2], repeat=n):
            f = list(f_tup)
            r = min_conversion_number(n, adj, f)
            if r < min_r:
                min_r = r
            # Check exact equality characterization
            l1_count = sum(1 for i in range(1, n) if f[i] == 1)
            if f[0] == 2 and l1_count == 1:
                assert r == n - 2, f"Expected n-2 on S_{n}, f={f}, got {r}"
            else:
                assert r >= n - 1, f"Expected >= n-1 on S_{n}, f={f}, got {r}"
        assert min_r == n - 2
        star_mins[n] = min_r

    return {"star_mins": star_mins}


def main() -> None:
    r1 = verify_theorem1()
    print(f"[PASS] Theorem 1 & Corollaries 1-2: {r1['checked_trajs']} converging trajectories, {r1['equality_cases']} equality cases")
    r2 = verify_theorem2_and_dp()
    print(f"[PASS] Theorem 2, Tree DP & Prop 1: {r2['tree_f_checked']} (tree,f) checks, {r2['dp_trees_checked']} DP vs brute-force trees")
    r3 = verify_theorem3()
    print(f"[PASS] Theorem 3 (tightness & star obstruction): star mins = {r3['star_mins']}")


if __name__ == "__main__":
    main()
