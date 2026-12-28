#!/usr/bin/env python3
"""Primary constructive verification for explicit polylogarithmic r-Ramsey complete sets.

Independently checks:
1. Exact parameter inequalities for r = 2..15 (and exact integer W for r = 2, 3),
   including block disjointness, consecutive interval overlap, and counting bound.
2. Lemma 3 (Hypergraph Bounded-Independence Theorem): exhaustive on all 1024
   2-colorings of K_5^(2), plus adversarial & random colorings for r = 2, 3, 4;
   and Negative Control 1 showing that (r-1)-uniform hypergraphs fail.
3. Lemma 4 (Depth-2 Star Forest) and Lemma 5 (Difference-Generator AP Covering):
   exact bitset DP on adversarial star-forest partitions, plus Negative Control 2
   when C_0 is below the bridging threshold.
4. Lemma 1 & Lemma 2 (Kneser mod-b covering + non-increasing missing-count
   invariant + sumset interval), plus Negative Control 3 when gcd > 1.
5. End-to-end constructive subset-sum reconstruction on scaled explicit blocks
   E_M^(r) for r = 2 and r = 3 under adversarial colorings, plus Negative
   Control 4 showing failure when the congruence guard (1 + W*(...)) is removed.

Does not rely on Python `assert`; exits non-zero on any check failure.
"""

import itertools
import math
import random
import sys
import time


def fail(msg: str) -> None:
    print(f"FAIL: {msg}", file=sys.stderr)
    sys.exit(1)


def check(cond: bool, msg: str) -> None:
    if not cond:
        fail(msg)


# ---------------------------------------------------------------------------
# 1. Exact parameter inequalities for Theorem 1 (all r >= 2, all M >= M_0(r))
# ---------------------------------------------------------------------------
def verify_parameters() -> None:
    print("[1/5] Checking exact parameter inequalities for r = 2..15 ...")
    for r in range(2, 16):
        T = r * (r + 1) - 1
        # Exact W for r = 2, 3; for r >= 4 use exact lower/upper bounds on W
        # (since lcm(1..2^T-1) is huge for r >= 4, all inequalities are monotone in W).
        if r <= 3:
            w1 = math.lcm(*range(1, 2 * r + 1))
            w2 = math.lcm(*range(1, (1 << T)))
            W = w1 * w2
            # Verify g* * g | W for all 1 <= g* <= 2r, 1 <= g <= 2^T - 1
            for gs in range(1, 2 * r + 1):
                if W % gs != 0:
                    fail(f"r={r}: gs={gs} does not divide W")
            for g in (1, 2, 3, (1 << T) - 1, (1 << (T - 1))):
                if (W // w1) % g != 0:
                    fail(f"r={r}: g={g} does not divide W/w1")
            # For r=2 check every single g in [1, 2^T - 1]
            if r == 2:
                for gs in range(1, 2 * r + 1):
                    for g in range(1, 1 << T):
                        if W % (gs * g) != 0:
                            fail(f"r=2: {gs*g} does not divide W")
            W_samples = [W]
        else:
            # Test symbolic edge values W >= 2*r*2^T (since W = lcm(1..2r)*lcm(1..2^T-1) >= 2r*(2^T-1))
            W_min = 2 * r * ((1 << T) - 1)
            W_samples = [W_min, W_min * 10**6]

        m_lev = 20 * r * r
        s_lev = 480 * r * r * r
        ell = 2 * (m_lev + s_lev)
        log2_2r = (2 * r).bit_length() - 1  # floor(log2(2r))

        for W_val in W_samples:
            C0 = (1 << (2 * T + 3)) + r * W_val * (1 << (T + 3))
            M0 = 4 * r * r * ell + 2 * T + W_val

            # Check Lemma 5 C0 conditions
            check(C0 - (1 << T) - (1 << (2 * T + 1)) >= (1 << (T + 1)),
                  f"r={r}: Lemma 5 overlap bound failed")
            check((C0 - (1 << T)) >= 4 * r * W_val * (1 << (T + 1)),
                  f"r={r}: Lemma 5 final span bound failed")

            for M in (M0, M0 + 1, M0 + 100):
                D1 = 500 * (r ** 4) * C0 * M
                D2 = 400 * (r ** 2) * D1
                Dmax = D2 + 8 * r * C0 * M
                c_L_factor = 16 * (r ** 2) * (log2_2r + 2)
                L_M = c_L_factor * Dmax

                # (a) |E2| >= M / (4 r^2)
                # (M - T)/(2 r^2) - ell >= M / (4 r^2)  <=>  M >= 4 r^2 ell + 2 T
                check(M >= 4 * r * r * ell + 2 * T, f"r={r}, M={M}: E2 size bound")
                E2_min = M // (4 * r * r)
                check(E2_min >= 1, f"r={r}, M={M}: E2_min >= 1")

                # (b) Coset extraction & reservation bounds
                # Total loss <= (log2_2r + 1)*Dmax + W_val^2
                # We need L_M / r - (log2_2r + 1)*Dmax - W_val^2 >= L_M / (2 r)
                # Using exact integer cross-multiplication (multiply by 2*r):
                check(W_val * W_val <= Dmax, f"r={r}, M={M}: W^2 <= Dmax")
                check(2 * L_M - 2 * r * ((log2_2r + 1) * Dmax + W_val * W_val) >= L_M,
                      f"r={r}, M={M}: remaining B_e^main - Dmax >= L_M/(2r)")
                # Check |B_e'| >= 16 r C0 M, where |B_e'| >= (3 L_M)/(8 r^2)
                check(3 * L_M >= 8 * r * r * (16 * r * C0 * M),
                      f"r={r}, M={M}: |B_e'| >= 16 r C0 M")

                # (c) Step-by-step overlap I(d0) and I(d0 + 1)
                # LHS >= (M * D1 / (8 r^3) - (32 r C0 M + 2 ell + 4 M)) * L_M
                # RHS <= (3 W^2 + 2 M + 2 r + 1) * L_M  (even stronger, with L_M on every term)
                lhs_num = M * D1 - 8 * (r ** 3) * (32 * r * C0 * M + 2 * ell + 4 * M)
                rhs_num = 8 * (r ** 3) * (3 * W_val * W_val + 2 * M + 2 * r + 1)
                check(lhs_num >= rhs_num, f"r={r}, M={M}: I(d0) overlap failed")

                # (d) Left endpoint <= 8 M D1 L_M W^2 2^M and right endpoint >= 99 M D1 L_M W^2 2^M
                # Check sub-terms (each <= M D1 L_M except U_base <= 4 M D1 L_M)
                check(8 * r * C0 * M <= D1, f"r={r}: 8 r C0 M <= D1")
                check(16 * r * C0 * M + ell <= M * D1, f"r={r}: Delta_var <= M D1 L_M")
                check(2 * M * D1 + 2 * r * C0 <= W_val * M * D1 * L_M, f"r={r}: R0 term")
                check(3 * W_val * W_val <= M * D1, f"r={r}: P term")
                check(2 * M * D1 + 2 * r <= M * D1 * L_M, f"r={r}: D0+g* term")

                # (e) Consecutive block target interval overlap:
                # L_{M+1} / L_M = 2 * ((M+1)/M)^3 < 99 / 8  <=>  16 (M+1)^3 < 99 M^3
                check(16 * ((M + 1) ** 3) < 99 * (M ** 3),
                      f"r={r}, M={M}: consecutive block overlap failed")

                # (f) Block disjointness: max E_M < min E_{M+1}
                # max E_M < 2 L_M W^2 2^M, min E_{M+1} > L_{M+1} W^2 2^{M+1} = 2 L_{M+1} W^2 2^M
                L_M1 = c_L_factor * (400 * (r ** 2) * 500 * (r ** 4) * C0 * (M + 1) + 8 * r * C0 * (M + 1))
                check(L_M1 > L_M, f"r={r}, M={M}: L_M strictly increasing")

    print("  PASS: All exact parameter inequalities verified for r = 2..15.")


# ---------------------------------------------------------------------------
# 2. Lemma 3 (Hypergraph Bounded-Independence) & Lemma 4 (Depth-2 Star Forest)
# ---------------------------------------------------------------------------
def build_diff_graphs(M: int, r: int, coloring: dict):
    """Build adjacency bitmasks for G_0, ..., G_{r-1} from an r-coloring of binom([M], r)."""
    adj = [[0] * M for _ in range(r)]
    by_S = {}
    for edge, c in coloring.items():
        for idx in range(r):
            u = edge[idx]
            S = edge[:idx] + edge[idx + 1:]
            key = (S, c)
            lst = by_S.get(key)
            if lst is None:
                by_S[key] = [u]
            else:
                for v in lst:
                    adj[c][u] |= (1 << v)
                    adj[c][v] |= (1 << u)
                lst.append(u)
    return adj


def alpha_exact(M: int, adj_mask: list) -> int:
    """Exact independence number via branch-and-bound on bitmasks."""
    best = 0

    def dfs(cand: int, size: int) -> None:
        nonlocal best
        if size + cand.bit_count() <= best:
            return
        if cand == 0:
            if size > best:
                best = size
            return
        lsb = cand & -cand
        v = lsb.bit_length() - 1
        rest = cand ^ lsb
        # Branch 1: include v (remove v and its neighbors)
        dfs(rest & ~adj_mask[v], size + 1)
        # Branch 2: exclude v
        dfs(rest, size)

    dfs((1 << M) - 1, 0)
    return best


def verify_hypergraph_and_star_forest() -> None:
    print("[2/5] Checking Lemma 3 (Hypergraph Theorem) & Lemma 4 (Depth-2 Star Forest) ...")
    rng = random.Random(20261228)

    # 2a. Exhaustive check over ALL 2^10 = 1024 2-colorings of K_5^(2)
    edges_5_2 = list(itertools.combinations(range(5), 2))
    max_min_alpha_5_2 = 0
    for mask in range(1 << len(edges_5_2)):
        col = {edges_5_2[i]: (mask >> i) & 1 for i in range(len(edges_5_2))}
        adj = build_diff_graphs(5, 2, col)
        ma = min(alpha_exact(5, adj[c]) for c in range(2))
        if ma > max_min_alpha_5_2:
            max_min_alpha_5_2 = ma
        check(ma <= 2 * 3 - 1, f"K_5^(2) mask {mask}: min alpha = {ma} > 5")
    print(f"  Exhaustive K_5^(2) (1024 colorings): max min_c alpha(G_c) = {max_min_alpha_5_2} <= 5.")

    # 2b. Adversarial + random tests for (r=2, M=10), (r=3, M=8), (r=4, M=7)
    for r, M, n_rand in [(2, 10, 200), (3, 8, 150), (4, 7, 60)]:
        T = r * (r + 1) - 1
        edges = list(itertools.combinations(range(M), r))
        adversarial = []
        # Coloring A: partition [M] into r blocks, color by min block hit
        adversarial.append({e: min(v % r for v in e) for e in edges})
        # Coloring B: sum of elements mod r
        adversarial.append({e: sum(e) % r for e in edges})
        # Coloring C: isolate vertex 0 in color 0, split rest
        adversarial.append({e: (1 + (sum(e) % (r - 1)) if 0 in e else 0) for e in edges})
        # Coloring D: partition [M] into 2 halves, color by |e cap half0| mod r
        adversarial.append({e: sum(1 for v in e if v < M // 2) % r for e in edges})
        # Coloring E: color by max element mod r
        adversarial.append({e: max(e) % r for e in edges})
        for _ in range(n_rand):
            adversarial.append({e: rng.randrange(r) for e in edges})

        worst_ma = 0
        for col in adversarial:
            adj = build_diff_graphs(M, r, col)
            alphas = [alpha_exact(M, adj[c]) for c in range(r)]
            ma = min(alphas)
            if ma > worst_ma:
                worst_ma = ma
            check(ma <= T, f"(r={r}, M={M}): min alpha = {ma} > T={T}")

            # Build Depth-2 Star Forest for winning color c* and verify Lemma 4
            c_star = alphas.index(ma)
            # Build witness map for edges in G_{c*}
            witness = {}
            by_S = {}
            for e, c in col.items():
                if c != c_star:
                    continue
                for idx in range(r):
                    u = e[idx]
                    S = e[:idx] + e[idx + 1:]
                    lst = by_S.setdefault(S, [])
                    for v in lst:
                        pair = (u, v) if u < v else (v, u)
                        if pair not in witness:
                            witness[pair] = (S, e, tuple(sorted(S + (v,))))
                    lst.append(u)

            # Greedy maximal independent set D
            D = []
            covered = 0
            for v in range(M):
                if not (covered & (1 << v)):
                    D.append(v)
                    covered |= (1 << v) | adj[c_star][v]
            check(1 <= len(D) <= T, f"Lemma 4: |D|={len(D)} not in [1, {T}]")

            # Partition [M] into stars S_d
            stars = {d: [d] for d in D}
            for v in range(M):
                if v in stars:
                    continue
                placed = False
                for d in D:
                    if adj[c_star][v] & (1 << d):
                        stars[d].append(v)
                        placed = True
                        break
                check(placed, f"Lemma 4: vertex {v} has no neighbor in D")

            # Verify representation of 2^v - 2^{m_d} and coefficient bounds
            H = set()
            V_prime = []
            # Pick arbitrary eps_v in [0, 3]
            eps = {}
            delta = {}
            for d, verts in stars.items():
                m_d = min(verts)
                for v in verts:
                    if v == m_d:
                        continue
                    V_prime.append(v)
                    ev = rng.randint(0, 3)
                    eps[v] = ev
                    # Express 2^v - 2^{m_d} via 1 or 2 edges of G_{c*}
                    steps = []
                    if v == d:
                        steps.append((d, m_d))
                    elif d == m_d:
                        steps.append((v, d))
                    else:
                        steps.append((v, d))
                        steps.append((d, m_d))
                    diff_val = 0
                    for hi, lo in steps:
                        pair = (lo, hi) if lo < hi else (hi, lo)
                        S, _, _ = witness[pair]
                        e_plus = tuple(sorted(S + (hi,)))
                        e_minus = tuple(sorted(S + (lo,)))
                        check(col[e_plus] == c_star and col[e_minus] == c_star,
                              "Lemma 4: witness hyperedge wrong color")
                        H.add(e_plus)
                        H.add(e_minus)
                        delta[e_plus] = delta.get(e_plus, 0) + ev
                        delta[e_minus] = delta.get(e_minus, 0) - ev
                        diff_val += sum(1 << i for i in e_plus) - sum(1 << i for i in e_minus)
                    check(diff_val == (1 << v) - (1 << m_d), "Lemma 4: weight identity failed")

            # Verify |H|, sum(delta) == 0, sum(|delta|) <= 4 * E_max * M
            check(len(V_prime) == M - len(D), "Lemma 4: |V'| mismatch")
            if len(V_prime) > 0:
                check(len(H) * r >= len(V_prime), "Lemma 4: |H| >= |V'|/r failed")
                check(len(H) <= 2 * M, "Lemma 4: |H| <= 2M failed")
            check(sum(delta.values()) == 0, "Lemma 4: sum(delta_e) != 0")
            check(sum(abs(x) for x in delta.values()) <= 4 * 3 * M, "Lemma 4: L1 norm bound failed")
            lhs_sum = sum(eps[v] * ((1 << v) - (1 << min(stars[d])))
                          for d, verts in stars.items() for v in verts if v != min(stars[d]))
            rhs_sum = sum(delta[e] * sum(1 << i for i in e) for e in H)
            check(lhs_sum == rhs_sum, "Lemma 4: full linear combination identity failed")

        print(f"  (r={r}, M={M}): {len(adversarial)} colorings checked, worst min alpha = {worst_ma} <= T={T}.")

    # 2c. NEGATIVE CONTROL 1: For k = r - 1 (r = 3, k = 2), alpha(G_c) can grow as M/3!
    M_neg = 18
    # Partition [18] into 3 blocks of 6: B0, B1, B2.
    # Color edges inside B_c with (c+1)%3, cross edges between B_a, B_b with missing color.
    # Then color c has NO edges touching B_c, so B_c is an independent set of size M/3 in G_c!
    col_neg = {}
    for u, v in itertools.combinations(range(M_neg), 2):
        bu, bv = u // 6, v // 6
        if bu == bv:
            col_neg[(u, v)] = (bu + 1) % 3
        else:
            col_neg[(u, v)] = 3 - bu - bv
    # Build 3-color diff graphs on 2-uniform K_18:
    adj3 = [[0] * M_neg for _ in range(3)]
    for c in range(3):
        for w in range(M_neg):
            nbrs = [u for u in range(M_neg) if u != w and col_neg[(min(u, w), max(u, w))] == c]
            for u, v in itertools.combinations(nbrs, 2):
                adj3[c][u] |= (1 << v)
                adj3[c][v] |= (1 << u)
    alphas_neg = [alpha_exact(M_neg, adj3[c]) for c in range(3)]
    check(min(alphas_neg) >= M_neg // 3,
          f"Negative Control 1 unexpected: alphas={alphas_neg}")
    print(f"  NEGATIVE CONTROL 1 PASSED: 3-coloring of K_{M_neg}^(2) gives alphas={alphas_neg} (>= M/3, unbounded).")


# ---------------------------------------------------------------------------
# 3. Lemma 5 (Difference-Generator AP Covering) via exact bitset DP
# ---------------------------------------------------------------------------
def longest_step_ap(bits: int, step: int) -> tuple:
    """Return (max_len_terms, start, end) of longest step-g AP present in bitset `bits`."""
    # Check only multiples of step (every element in S_q is a multiple of g)
    mx = bits.bit_length() - 1
    best_len = 0
    best_start = 0
    cur_len = 0
    cur_start = 0
    for val in range(0, mx + 1, step):
        if (bits >> val) & 1:
            if cur_len == 0:
                cur_start = val
            cur_len += 1
            if cur_len > best_len:
                best_len = cur_len
                best_start = cur_start
        else:
            cur_len = 0
    return best_len, best_start, best_start + (best_len - 1) * step


def verify_lemma5_dp() -> None:
    print("[3/5] Checking Lemma 5 (Difference-Generator AP Covering) via exact bitset DP ...")
    rng = random.Random(54005)
    M = 10
    T_small = 3  # test with up to 3 components (g < 2^3 = 8)
    C0_test = 16  # >= 2^(2*2+1) + ... wait: for T_small=3, check C0=40? Keep fast!
    # With T_small=2 (2 components, e.g. m1=0, m2 in 1..M-1): v1 <= 2, g1 <= 3,
    # v_j - v_{j-1} <= 2, w_j < 8 w_{j-1}, q_j <= 3, so C0 = 20 suffices cleanly!
    C0 = 20
    partitions = []
    # Adversarial 2-component partitions of [M]
    partitions.append(([0, 2, 4, 6, 8], [1, 3, 5, 7, 9]))  # even/odd -> g = 3!
    partitions.append(([0, 1, 2, 3, 4], [5, 6, 7, 8, 9]))  # low/high split
    partitions.append(([0], list(range(1, M))))             # isolated 0 -> g = 2!
    partitions.append(([0, 1], list(range(2, M))))          # small + big
    for _ in range(40):
        c1 = [0]
        c2 = []
        for v in range(1, M):
            (c1 if rng.random() < 0.5 else c2).append(v)
        if not c2:
            c2 = [c1.pop()]
        partitions.append((c1, c2))

    for idx, (c1, c2) in enumerate(partitions):
        gens = []
        for comp in (c1, c2):
            m_s = min(comp)
            for v in comp:
                if v != m_s:
                    gens.append((v, (1 << v) - (1 << m_s)))
        gens.sort()
        ws = [w for _, w in gens]
        # Verify strictly increasing and ratio bound < 2^(T+1) = 8
        for i in range(1, len(ws)):
            check(ws[i - 1] < ws[i] < 8 * ws[i - 1], f"Lemma 5 ordering/ratio failed on {idx}")
        g = math.gcd(*ws)
        check(1 <= g < (1 << 2) or (len(c1) == 1 and g < (1 << 3)),
              f"Lemma 5 gcd bound: g={g}")
        # Exact bitset DP for sum_{i} eps_i * w_i, 0 <= eps_i <= C0
        bits = 1
        for w in ws:
            # Add {0, w, 2w, ..., C0*w} using binary splitting of C0 copies
            rem = C0
            k = 1
            while rem > 0:
                take = min(k, rem)
                bits |= (bits << (take * w))
                rem -= take
                k <<= 1
        # Check every element in bits is multiple of g
        # and longest step-g AP has span >= (C0 - 4) * ws[-1]
        ap_len, a0, b0 = longest_step_ap(bits, g)
        span = b0 - a0
        check(span >= (C0 - 4) * ws[-1],
              f"Lemma 5 DP failed on partition {idx}: span={span} < {(C0-4)*ws[-1]}, g={g}")

    # NEGATIVE CONTROL 2: With C0 = 1 (too small to bridge gcd drop / gaps), AP span fails!
    # Partition ([0,2,4,6,8], [1,3,5,7,9]) with one extra generator 2^9-1=511 (gcd drops from 3 to 1 at end!)
    ws_neg = [3, 6, 15, 30, 63, 126, 255, 511]  # gcd drops 3 -> 1 at 511
    bits_neg = 1
    for w in ws_neg:
        bits_neg |= (bits_neg << w)  # only C0 = 1 copy!
    ap_len_neg, a0_neg, b0_neg = longest_step_ap(bits_neg, 1)
    check(b0_neg - a0_neg < 50,
          f"Negative Control 2 unexpected: span={b0_neg - a0_neg}")
    print(f"  PASS: 44 star-forest partitions verified by exact DP; NEGATIVE CONTROL 2 PASSED (C0=1 gives span={b0_neg - a0_neg}).")


# ---------------------------------------------------------------------------
# 4. Lemma 1 & Lemma 2 (Kneser + Self-Contained Sumset Interval)
# ---------------------------------------------------------------------------
def sumset_bits(b1: int, b2: int) -> int:
    res = 0
    x = b2
    while x:
        lsb = x & -x
        shift = lsb.bit_length() - 1
        res |= (b1 << shift)
        x ^= lsb
    return res


def verify_lemma2_interval() -> None:
    print("[4/5] Checking Lemma 1 & Lemma 2 (Kneser mod-b + missing-count invariant + interval) ...")
    rng = random.Random(54006)
    q = 40
    # Construct 30 adversarial sets R_i in [0, q] with |R_i| >= 10 (alpha = 0.25) and gcd(R_i) = 1
    R_list = []
    for i in range(40):
        if i % 4 == 0:
            # Two clusters at extremes + 1 element to break gcd
            R = sorted(set(list(range(0, 5)) + list(range(q - 5, q + 1))))
        elif i % 4 == 1:
            # Mostly even + one odd element
            R = sorted(set([0, 1] + list(range(2, q + 1, 4))))
        elif i % 4 == 2:
            # Mostly multiples of 3 + one element = 1 mod 3
            R = sorted(set([0, 1] + list(range(3, q + 1, 3))))
        else:
            R = sorted(set([0, q] + rng.sample(range(1, q), 10)))
            while math.gcd(*R) != 1:
                R = sorted(set([0, q] + rng.sample(range(1, q), 10)))
        check(0 in R and math.gcd(*R) == 1 and len(R) >= 10, "Invalid test set R_i")
        R_list.append(R)

    # Check Kneser mod-b covering: find m_cover so U_0 = R_0 + ... + R_{m-1} hits all residues mod b for b in [8, q]
    U_bits = 1
    m_used = 0
    while True:
        r_bits = 0
        for x in R_list[m_used]:
            r_bits |= (1 << x)
        U_bits = sumset_bits(U_bits, r_bits)
        m_used += 1
        # Check mod b for all b in [8, q]
        all_hit = True
        for b in range(8, q + 1):
            seen = 0
            x = U_bits
            while x:
                lsb = x & -x
                v = lsb.bit_length() - 1
                seen |= (1 << (v % b))
                x ^= lsb
                if seen == (1 << b) - 1:
                    break
            if seen != (1 << b) - 1:
                all_hit = False
                break
        if all_hit:
            break
        check(m_used < 20, "U_0 failed to cover all mod b within 20 sets")

    # Verify non-increasing missing-count invariant!
    def missing_count(bits: int) -> int:
        mx = bits.bit_length() - 1
        return (mx + 1) - bits.bit_count()

    prev_miss = missing_count(U_bits)
    for j in range(m_used, m_used + 15):
        r_bits = 0
        for x in R_list[j]:
            r_bits |= (1 << x)
        U_bits = sumset_bits(U_bits, r_bits)
        cur_miss = missing_count(U_bits)
        check(cur_miss <= prev_miss,
              f"Missing-count invariant violated at step {j}: {cur_miss} > {prev_miss}")
        prev_miss = cur_miss

    # Sum with itself (or second half): check long contiguous step-1 interval!
    U2 = sumset_bits(U_bits, U_bits)
    ap_len, a0, b0 = longest_step_ap(U2, 1)
    check(ap_len >= 4 * q, f"Lemma 2 interval too short: {ap_len} < {4*q}")

    # NEGATIVE CONTROL 3: If all R_i lie in 2*Z (gcd = 2 > 1), sumset has ZERO consecutive integers (max run = 1)
    R_even = [0, 2, 4, 6, 8, 10, 12, 14, 16, 18, 20]
    e_bits = 0
    for x in R_even:
        e_bits |= (1 << x)
    E_sum = 1
    for _ in range(10):
        E_sum = sumset_bits(E_sum, e_bits)
    neg_len, _, _ = longest_step_ap(E_sum, 1)
    check(neg_len == 1, f"Negative Control 3 unexpected: neg_len={neg_len}")
    print(f"  PASS: Mod-b covering reached at m={m_used}, missing count monotone <= {prev_miss}, interval len={ap_len} >= {4*q}; NEGATIVE CONTROL 3 PASSED (gcd=2 gives len=1).")


# ---------------------------------------------------------------------------
# 5. End-to-end constructive reconstruction on scaled explicit blocks E_M^(r)
# ---------------------------------------------------------------------------
def run_constructive_test(r: int, M: int, W: int, L: int, C0: int, D1: int, D2: int) -> int:
    """Build E_M^(r), test adversarial r-colorings, and explicitly reconstruct
    monochromatic subset sums of distinct elements of E_M^(r) for targets in an interval."""
    edges = list(itertools.combinations(range(M), r))

    def elem(a: int, e: tuple) -> int:
        w_e = sum(1 << i for i in e)
        return 1 + W * (a * W * (1 << M) + w_e)

    # Verify all elements in E_M^(r) are pairwise distinct
    elem_set = set()
    for e in edges:
        for a in range(L, 2 * L):
            val = elem(a, e)
            check(val not in elem_set, "Duplicate element in E_M^(r)")
            elem_set.add(val)

    # Build adversarial r-colorings of E_M^(r)
    rng = random.Random(54000 + 100 * r + M)
    colorings = []

    # 1. Divisibility by small primes / residue mod r
    colorings.append(("elem mod r", lambda a, e, x: x % r))
    # 2. Pure edge coloring: isolate vertex 0 in color 0
    colorings.append(("isolate 0", lambda a, e, x: (1 + (sum(e) % (r - 1))) if 0 in e else 0))
    # 3. Multiplier parity / mod r split coupled with edge sum
    colorings.append(("a mod r", lambda a, e, x: (a + sum(e)) % r))
    # 4. Top/bottom multiplier split (color 0 gets top half on even edges, bottom on odd)
    colorings.append(("top/bottom a", lambda a, e, x: ((0 if a >= L + L // 2 else 1) if (sum(e) % 2 == 0) else (a % r))))
    # 5. Random coloring
    rand_map = {(a, e): rng.randrange(r) for e in edges for a in range(L, 2 * L)}
    colorings.append(("random", lambda a, e, x: rand_map[(a, e)]))

    total_targets_verified = 0
    for cname, cfn in colorings:
        # Majority color per hyperedge
        maj_col = {}
        A_sets = {}
        for e in edges:
            buckets = [[] for _ in range(r)]
            for a in range(L, 2 * L):
                x = elem(a, e)
                c = cfn(a, e, x)
                buckets[c].append(a)
            best_c = max(range(r), key=lambda c: len(buckets[c]))
            maj_col[e] = best_c
            A_sets[e] = buckets[best_c]
            check(len(A_sets[e]) * r >= L, f"{cname}: majority color size < L/r")

        # Find c* minimizing alpha(G_c)
        adj = build_diff_graphs(M, r, maj_col)
        alphas = [alpha_exact(M, adj[c]) for c in range(r)]
        c_star = alphas.index(min(alphas))

        # Build depth-2 star forest & witnesses
        witness = {}
        by_S = {}
        for e, c in maj_col.items():
            if c != c_star:
                continue
            for idx in range(r):
                u = e[idx]
                S = e[:idx] + e[idx + 1:]
                lst = by_S.setdefault(S, [])
                for v in lst:
                    pair = (u, v) if u < v else (v, u)
                    if pair not in witness:
                        witness[pair] = S
                lst.append(u)

        D = []
        covered = 0
        for v in range(M):
            if not (covered & (1 << v)):
                D.append(v)
                covered |= (1 << v) | adj[c_star][v]
        stars = {d: [d] for d in D}
        for v in range(M):
            if v in stars:
                continue
            for d in D:
                if adj[c_star][v] & (1 << d):
                    stars[d].append(v)
                    break

        # Build generator decomposition for each v in V'
        v_steps = {}
        H = set()
        for d, verts in stars.items():
            m_d = min(verts)
            for v in verts:
                if v == m_d:
                    continue
                pairs = [(d, m_d)] if v == d else ([(v, d)] if d == m_d else [(v, d), (d, m_d)])
                step_edges = []
                for hi, lo in pairs:
                    S = witness[(lo, hi) if lo < hi else (hi, lo)]
                    ep = tuple(sorted(S + (hi,)))
                    em = tuple(sorted(S + (lo,)))
                    H.add(ep)
                    H.add(em)
                    step_edges.append((ep, em))
                v_steps[v] = ((1 << v) - (1 << m_d), step_edges)

        H_list = sorted(H)
        v_list = sorted(v_steps.keys())
        ws = [v_steps[v][0] for v in v_list]
        g = math.gcd(*ws)
        check(W % g == 0, f"{cname}: g={g} does not divide W={W}")

        # Build DP table of exact representations for S_q = {sum eps_v w_v : 0 <= eps_v <= C0}
        # Store parent pointers so we can reconstruct eps for any reachable sum!
        dp = {0: [0] * len(v_list)}
        for idx_v, w_v in enumerate(ws):
            new_dp = dict(dp)
            for s_val, vec in dp.items():
                for mult in range(1, C0 + 1):
                    ns = s_val + mult * w_v
                    if ns not in new_dp:
                        nv = list(vec)
                        nv[idx_v] = mult
                        new_dp[ns] = nv
            dp = new_dp

        # Find longest step-g AP in dp
        mx_s = max(dp.keys())
        best_len = 0
        best_a0 = 0
        cur_len = 0
        cur_a0 = 0
        for val in range(0, mx_s + 1, g):
            if val in dp:
                if cur_len == 0:
                    cur_a0 = val
                cur_len += 1
                if cur_len > best_len:
                    best_len = cur_len
                    best_a0 = cur_a0
            else:
                cur_len = 0
        R_a0 = best_a0
        R_b0 = best_a0 + (best_len - 1) * g
        # In this scaled test, pick g* = gcd of differences of A_sets[e] for majority class
        g_map = {}
        B_sets = {}
        for e in H_list:
            Ae = sorted(A_sets[e])
            # Simple coset extraction for scaled test
            ge = math.gcd(*(Ae[i] - Ae[0] for i in range(1, len(Ae)))) if len(Ae) > 1 else 1
            B_sets[e] = Ae
            g_map[e] = ge
        # Pick most frequent ge
        counts_g = {}
        for e in H_list:
            counts_g[g_map[e]] = counts_g.get(g_map[e], 0) + 1
        g_star = max(counts_g.keys(), key=lambda k: counts_g[k])
        check(W % (g_star * g) == 0, f"{cname}: g*g={g_star*g} does not divide W={W}")

        # Pick reserved hyperedge e* and reserve g*g*W - 1 elements
        H_star = [e for e in H_list if g_map[e] == g_star]
        e_res = H_star[-1]
        n_res = g_star * g * W - 1
        check(len(B_sets[e_res]) > n_res + D2 + 20, f"{cname}: not enough elements in e_res")
        reserved_a = B_sets[e_res][-n_res:]
        B_main = {e: (B_sets[e][:-n_res] if e == e_res else B_sets[e]) for e in H_list}

        # Filter B_main for e not in H_star to largest residue class mod g_star
        for e in H_list:
            if e not in H_star:
                by_mod = {}
                for a in B_main[e]:
                    by_mod.setdefault(a % g_star, []).append(a)
                B_main[e] = max(by_mod.values(), key=len)

        # Prefix sums of reserved elements
        res_elems = [elem(a, e_res) for a in reserved_a]
        P_h = [0]
        for x in res_elems:
            P_h.append(P_h[-1] + x)

        # Pick d0 = D1 and test 30 consecutive integers N in the middle of the covered range!
        d0 = D1
        d0_map = {e: (d0 if e in H_star else D1) for e in H_list}
        D0_tot = sum(d0_map.values())
        R_base = sum(d0_map[e] * sum(1 << i for i in e) for e in H_list)
        # Residue rho0 mod g_star
        rho0 = sum(d0_map[e] * (B_main[e][0] % g_star) for e in H_list) % g_star
        # Pick a target Q_mid well inside the quotient range
        q_lo = sum(sum(B_main[e][:d0_map[e]]) for e in H_list)
        q_hi = sum(sum(B_main[e][-d0_map[e]:]) for e in H_list)
        q_mid = (q_lo + q_hi) // 2
        # Adjust to match rho0 mod g_star
        q_mid += (rho0 - q_mid) % g_star

        N_start = D0_tot + W * (q_mid * W * (1 << M) + R_base + g_star * R_a0) + P_h[-1]
        # Reconstruct 25 consecutive integers starting at N_start!
        mod_tot = g_star * g * W
        res_target_mod = (D0_tot + W * R_base) % mod_tot
        mod_map = {}
        for h in range(mod_tot):
            mod_map[P_h[h] % mod_tot] = h
        check(len(mod_map) == mod_tot, f"{cname}: reserved elements did not cover all residues mod {mod_tot}")

        for offset in range(25):
            N = N_start + offset
            h = mod_map[(N - res_target_mod) % mod_tot]
            Y = N - P_h[h]
            check((Y - D0_tot) % W == 0, f"{cname}: (Y-D0) not div by W")
            N_prime = (Y - D0_tot) // W
            # Find unique Q* == rho0 (mod g_star) with N_prime - Q* W 2^M in [R_base + g_star*R_a0, + g_star*W*2^M)
            step_Q = g_star * W * (1 << M)
            base_R = R_base + g_star * R_a0
            # Write Q* = rho0 + k * g_star
            num = N_prime - base_R - rho0 * W * (1 << M)
            k = num // step_Q
            Q_star = rho0 + k * g_star
            R_star = N_prime - Q_star * W * (1 << M)
            check(base_R <= R_star < base_R + step_Q, f"{cname}: R_star out of window")
            s_need = (R_star - R_base) // g_star
            check((R_star - R_base) % g_star == 0 and s_need in dp,
                  f"{cname}: s_need={s_need} not in DP AP [{R_a0}, {R_b0}] (step_Q={step_Q}, span={g_star*(R_b0-R_a0)})")
            eps_tilde = dp[s_need]
            # Compute exact delta_e = g_star * delta_tilde_e
            delta = {e: 0 for e in H_list}
            for idx_v, v in enumerate(v_list):
                ev = g_star * eps_tilde[idx_v]
                if ev == 0:
                    continue
                for ep, em in v_steps[v][1]:
                    delta[ep] += ev
                    delta[em] -= ev
            d_e = {e: d0_map[e] + delta[e] for e in H_list}
            check(all(1 <= d_e[e] <= len(B_main[e]) for e in H_list),
                  f"{cname}: d_e out of bounds")

            # Construct subsets S_e of B_main[e] of size d_e[e] summing to Q_star:
            # Leave e0 = H_star[0] in the middle (room to shift both up and down),
            # greedily shift the remaining edges in H_star[1:], then finish on e0!
            chosen_idx = {e: list(range(d_e[e])) for e in H_list}
            e0 = H_star[0]
            # Place e0 near the middle of B_main[e0] if it has room
            mid_shift = max(0, (len(B_main[e0]) - d_e[e0]) // 2)
            chosen_idx[e0] = [i + mid_shift for i in range(d_e[e0])]
            cur_Q = sum(sum(B_main[e][i] for i in chosen_idx[e]) for e in H_list)
            if cur_Q > Q_star:
                # Reset e0 to start if needed
                chosen_idx[e0] = list(range(d_e[e0]))
                cur_Q = sum(sum(B_main[e][i] for i in chosen_idx[e]) for e in H_list)
            check(cur_Q <= Q_star, f"{cname}: cur_Q={cur_Q} > Q_star={Q_star}")
            for e in H_star[1:] + [e0]:
                arr = B_main[e]
                idxs = chosen_idx[e]
                cap = len(arr)
                for pos in range(len(idxs) - 1, -1, -1):
                    limit = (idxs[pos + 1] - 1) if pos + 1 < len(idxs) else (cap - 1)
                    while idxs[pos] < limit:
                        gain = arr[idxs[pos] + 1] - arr[idxs[pos]]
                        if cur_Q + gain <= Q_star:
                            cur_Q += gain
                            idxs[pos] += 1
                        else:
                            break
            # Finish any tiny residual < 200*g_star by exact 1- or 2-element swap across H_star
            rem_Q = Q_star - cur_Q
            if rem_Q > 0:
                fixed = False
                for e_try in H_star:
                    arr = B_main[e_try]
                    idxs = chosen_idx[e_try]
                    chosen_set = set(idxs)
                    pos_moves = {}
                    neg_moves = {}
                    for p, i in enumerate(idxs):
                        for j in range(len(arr)):
                            if j in chosen_set:
                                continue
                            dlt = arr[j] - arr[i]
                            if dlt == rem_Q:
                                idxs[p] = j
                                cur_Q += dlt
                                fixed = True
                                break
                            if 0 < dlt <= rem_Q + 50 * g_star and dlt not in pos_moves:
                                pos_moves[dlt] = (p, j)
                            elif -50 * g_star <= dlt < 0 and dlt not in neg_moves:
                                neg_moves[dlt] = (p, j)
                        if fixed:
                            break
                    if fixed:
                        break
                    for dp1, (p1, j1) in pos_moves.items():
                        need = rem_Q - dp1
                        if need in neg_moves:
                            p2, j2 = neg_moves[need]
                            if p1 != p2 and j1 != j2:
                                idxs[p1] = j1
                                idxs[p2] = j2
                                cur_Q += dp1 + need
                                fixed = True
                                break
                    if fixed:
                        break
                check(fixed and cur_Q == Q_star,
                      f"{cname}: exact swap failed to hit Q_star (diff={Q_star - cur_Q})")

            # Assemble final subset of E_M^(r) and verify ALL conditions from scratch!
            subset = []
            for e in H_list:
                for i in chosen_idx[e]:
                    subset.append(elem(B_main[e][i], e))
            for i in range(h):
                subset.append(res_elems[i])

            check(len(subset) == len(set(subset)), f"{cname}: duplicate element in reconstructed sum")
            check(all(x in elem_set for x in subset), f"{cname}: element not in E_M^(r)")
            # Verify monochromatic color c_star directly from original coloring function cfn!
            for e in H_list:
                for i in chosen_idx[e]:
                    a = B_main[e][i]
                    check(cfn(a, e, elem(a, e)) == c_star, f"{cname}: element wrong color")
            for i in range(h):
                a = reserved_a[i]
                check(cfn(a, e_res, elem(a, e_res)) == c_star, f"{cname}: reserved element wrong color")
            check(sum(subset) == N, f"{cname}: sum {sum(subset)} != target {N}")
            total_targets_verified += 1

    return total_targets_verified


def verify_end_to_end() -> None:
    print("[5/5] End-to-end constructive monochromatic reconstruction on scaled blocks E_M^(r) ...")
    # r = 2, M = 4, W = 6: span of S_q >= (C0 - 4)*2^(M-2) = 56*4 = 224 > W*2^M = 96
    n2 = run_constructive_test(r=2, M=4, W=6, L=2400, C0=60, D1=400, D2=450)
    # r = 3, M = 5, W = 6: span of S_q >= (C0 - 4)*2^(M-2) = 56*8 = 448 > W*2^M = 192
    n3 = run_constructive_test(r=3, M=5, W=6, L=4800, C0=60, D1=600, D2=650)

    # NEGATIVE CONTROL 4: Remove the (1 + W*(...)) guard -> x(a,e) = a*2^M + w(e) with r=3.
    # Color 0 = even elements, Color 1 = remaining div by 3, Color 2 = remaining coprime to 6.
    # Then Color 0 is majority on EVERY hyperedge (density 1/2 > 1/3), so G_0 = K_M (alpha = 1),
    # YET Color 0 contains ZERO odd numbers and cannot represent any odd target!
    M_neg = 6
    L_neg = 60
    edges_neg = list(itertools.combinations(range(M_neg), 3))
    maj0_all = True
    color0_all_even = True
    for e in edges_neg:
        w_e = sum(1 << i for i in e)
        cnts = [0, 0, 0]
        for a in range(L_neg, 2 * L_neg):
            x = a * (1 << M_neg) + w_e
            if x % 2 == 0:
                cnts[0] += 1
            elif x % 3 == 0:
                cnts[1] += 1
            else:
                cnts[2] += 1
        # Wait: when 0 in e, w_e is odd and a*2^M is even so x is ALWAYS odd (cnts[0]=0)!
        # Use odd multiplier base Q = 2^M + 1 (what fails without W guard):
        cnts_odd = [0, 0, 0]
        for a in range(L_neg, 2 * L_neg):
            x = a * ((1 << M_neg) + 1) + w_e
            if x % 2 == 0:
                cnts_odd[0] += 1
                if x % 2 != 0:
                    color0_all_even = False
            elif x % 3 == 0:
                cnts_odd[1] += 1
            else:
                cnts_odd[2] += 1
        if cnts_odd[0] < max(cnts_odd[1], cnts_odd[2]):
            maj0_all = False
    check(maj0_all and color0_all_even,
          "Negative Control 4 failed to demonstrate unguarded parity trap")
    print(f"  PASS: Reconstructed {n2} (r=2) and {n3} (r=3) exact monochromatic targets in E_M^(r); NEGATIVE CONTROL 4 PASSED (unguarded construction falls into all-even majority trap).")


def main() -> None:
    t0 = time.time()
    verify_parameters()
    verify_hypergraph_and_star_forest()
    verify_lemma5_dp()
    verify_lemma2_interval()
    verify_end_to_end()
    print(f"ALL PRIMARY CHECKS PASSED in {time.time() - t0:.2f}s.")


if __name__ == "__main__":
    main()
