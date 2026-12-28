#!/usr/bin/env python3
"""Independent verification for explicit polylogarithmic r-Ramsey complete sets.

Written separately from verify_primary.py using independent methods:
1. Exact rational (fractions.Fraction) check of every inequality in the paper,
   plus direct summation verification of the counting function |A_r cap [1, N]|.
2. Direct check of Kneser's theorem (2-set and m-set) on composite cyclic groups
   Z_b, plus Negative Control A showing naive Cauchy-Davenport fails for composite b.
3. Independent hypergraph witness finder (directly executing the double-counting
   proof on disjoint J_1, ..., J_r of size r+1 to produce an explicit edge inside
   some I_c), plus Negative Control B showing (r+1)-colorings of K_M^(r) have
   unbounded min_c alpha(G_c).
4. Independent iterative coset extraction verification (testing random deletions)
   and blind subset-sum DP (without using the proof's reconstruction algorithm)
   on a miniature explicit block, with Positive Control and Negative Control C.

Does not rely on Python `assert`; exits non-zero on any check failure.
"""

from fractions import Fraction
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
# 1. Rational-arithmetic audit of all theorem inequalities & counting bound
# ---------------------------------------------------------------------------
def verify_rational_inequalities() -> None:
    print("[1/4] Exact Fraction audit of all theorem inequalities and counting bound ...")
    for r in range(2, 16):
        T = r * r + r - 1
        # Check exact W for r=2, 3 and lower-bound W for r=4..15
        if r <= 3:
            W = math.lcm(*range(1, 2 * r + 1)) * math.lcm(*range(1, 1 << T))
        else:
            W = 2 * r * ((1 << T) - 1)

        alpha = Fraction(1, 2 * r)
        m_lev = math.ceil(5 / (alpha * alpha))
        s_lev = math.ceil(12 * m_lev / alpha)
        ell = 2 * (m_lev + s_lev)
        check(m_lev == 20 * r * r and s_lev == 480 * r * r * r,
              f"r={r}: m_lev/s_lev mismatch")

        # Verify Lemma 2 constants directly with exact Fractions
        # For any b in [3/4 alpha q, q], max elements per mod b class <= q/b + 1 <= 4/(3 alpha) + 1 <= 7/(3 alpha)
        max_per_class = Fraction(4, 3) / alpha + 1
        check(max_per_class <= Fraction(7, 3) / alpha, "max_per_class bound")
        mod_b_density = alpha / (Fraction(7, 3) / alpha)
        check(mod_b_density == Fraction(3, 7) * alpha * alpha, "mod_b_density")
        # Kneser step gain >= (1/2) * mod_b_density * b
        total_kneser_gain = m_lev * Fraction(1, 2) * mod_b_density
        check(total_kneser_gain > 1, f"r={r}: Kneser gain {total_kneser_gain} <= 1")
        # M_s >= s_lev * (3/4) * alpha * q >= 9 * m_lev * q
        M_s_coeff = s_lev * Fraction(3, 4) * alpha
        check(M_s_coeff >= 9 * m_lev, f"r={r}: M_s_coeff {M_s_coeff} < 9 m_lev")
        # Interval length >= (9 - 2) * m_lev * q = 7 * m_lev * q >= 7 * q
        check(M_s_coeff - 2 * m_lev >= 7, f"r={r}: Lemma 2 interval length < 7 q")

        C0 = (1 << (2 * T + 3)) + r * W * (1 << (T + 3))
        M0 = 4 * r * r * ell + 2 * T + W
        log2_2r = (2 * r).bit_length() - 1

        # Verify Lemma 5 span directly with Fractions
        # Span >= (C0 - 2^T) * 2^(M - T - 1) >= 4 r W * 2^M >= 2 g* W * 2^M
        span_coeff = Fraction(C0 - (1 << T), 1 << (T + 1))
        check(span_coeff >= 4 * r * W, f"r={r}: Lemma 5 span_coeff too small")

        # Verify Theorem 1 inequalities at M = M0 and M = 2*M0
        for M in (M0, 2 * M0):
            D1 = 500 * (r ** 4) * C0 * M
            D2 = 400 * (r ** 2) * D1
            Dmax = D2 + 8 * r * C0 * M
            c_L = 16 * (r ** 2) * (log2_2r + 2)
            L_M = c_L * Dmax

            # |E2| >= (M - T)/(2 r^2) - ell >= M / (4 r^2)
            E2_lb = Fraction(M - T, 2 * r * r) - ell
            check(E2_lb >= Fraction(M, 4 * r * r), f"r={r}, M={M}: E2_lb failed")

            # Coset extraction & reservation: |B_e^main| - Dmax >= L_M / (2 r)
            # Loss <= (log2_2r + 1) * Dmax + W^2
            rem_frac = Fraction(L_M, r) - (log2_2r + 1) * Dmax - W * W
            check(rem_frac >= Fraction(L_M, 2 * r), f"r={r}, M={M}: rem_frac < L_M/(2r)")

            # Seed span: g* * (7 * floor((L_M - 1) / g*) - 1) > 5 * L_M for all g* in [1, 2r]
            for gs in range(1, 2 * r + 1):
                q_prime = (L_M - 1) // gs
                check(gs * (7 * q_prime - 1) > 5 * L_M, f"r={r}, gs={gs}: seed span <= 5 L_M")

            # Step-by-step overlap between I(d0) and I(d0 + 1) in units of L_M * W^2 * 2^M:
            width_unit = Fraction(M, 4 * r * r) * D1 * Fraction(1, 2 * r)
            var_unit = 2 * (16 * r * C0 * M + ell) + 4 * M
            shift_unit = 3 * W * W + 2 * M + 2 * r + 1
            check(width_unit - var_unit >= shift_unit, f"r={r}, M={M}: I(d0) overlap failed")

            # Global left <= 8 M D1 L_M W^2 2^M and right >= 99 M D1 L_M W^2 2^M
            left_unit = (
                4 * M * D1
                + (16 * r * C0 * M + ell)
                + Fraction(2 * M * D1 + 2 * r * C0, W * L_M)
                + 3 * W * W
                + Fraction(2 * M * D1 + 2 * r, L_M)
            )
            right_unit = Fraction(M, 4 * r * r) * D2 - (16 * r * C0 * M + ell)
            if not (left_unit <= 8 * M * D1):
                fail(f"r={r}, M={M}: left_unit > 8 M D1")
            if not (right_unit >= 99 * M * D1):
                fail(f"r={r}, M={M}: right_unit < 99 M D1")

            # Consecutive block overlap: 8*(M+1)^3*2 < 99*M^3
            check(Fraction(2 * (M + 1) ** 3, M ** 3) < Fraction(99, 8),
                  f"r={r}, M={M}: block overlap ratio failed")

    # Direct summation check of the counting bound sum_{M=M0}^{K} c_r M binom(M, r) <= (c_r / r!) K^(r+2)
    for r in (2, 3, 4, 5):
        for K in (r + 1, 10, 25, 50):
            exact_sum = sum(M * math.comb(M, r) for M in range(r, K + 1))
            bound = Fraction(K ** (r + 2), math.factorial(r))
            check(exact_sum <= bound, f"Counting sum bound failed for r={r}, K={K}")
    print("  PASS: All rational inequalities and counting-function bounds verified.")


# ---------------------------------------------------------------------------
# 2. Independent Kneser Theorem check in composite Z_b + Negative Control A
# ---------------------------------------------------------------------------
def stabilizer(S: set, b: int) -> set:
    return {x for x in range(b) if all((s + x) % b in S for s in S)}


def sumset_mod(A: set, B: set, b: int) -> set:
    return {(a + x) % b for a in A for x in B}


def verify_kneser() -> None:
    print("[2/4] Independently checking Kneser's theorem (2-set & m-set) in composite Z_b ...")
    rng = random.Random(77054)
    checked = 0
    for b in (6, 12, 15, 20, 24, 30):
        for _ in range(40):
            # 2-set check
            A = set(rng.sample(range(b), rng.randint(1, b)))
            B = set(rng.sample(range(b), rng.randint(1, b)))
            AB = sumset_mod(A, B, b)
            H = stabilizer(AB, b)
            AH = sumset_mod(A, H, b)
            BH = sumset_mod(B, H, b)
            check(len(AB) >= len(AH) + len(BH) - len(H),
                  f"2-set Kneser failed in Z_{b}")
            checked += 1

        # m-set check (m = 4)
        for _ in range(20):
            sets = [set(rng.sample(range(b), rng.randint(1, max(2, b // 3)))) for _ in range(4)]
            T_set = sets[0]
            for S in sets[1:]:
                T_set = sumset_mod(T_set, S, b)
            H = stabilizer(T_set, b)
            rhs = sum(len(sumset_mod(S, H, b)) for S in sets) - 3 * len(H)
            check(len(T_set) >= rhs, f"4-set Kneser failed in Z_{b}")
            checked += 1

    # NEGATIVE CONTROL A: Naive Cauchy-Davenport |A+B| >= min(b, |A|+|B|-1) FAILS in composite Z_12!
    # Take A = B = {0, 3, 6, 9} (subgroup of order 4 in Z_12): |A+B| = 4 < min(12, 4 + 4 - 1) = 7!
    A_cd = {0, 3, 6, 9}
    AB_cd = sumset_mod(A_cd, A_cd, 12)
    check(len(AB_cd) == 4 and len(AB_cd) < min(12, 2 * len(A_cd) - 1),
          "Negative Control A failed")
    print(f"  PASS: {checked} Kneser instances verified; NEGATIVE CONTROL A PASSED (naive CD fails in Z_12: |A+A|=4 < 7).")


# ---------------------------------------------------------------------------
# 3. Independent Hypergraph Double-Counting Witness + Negative Control B
# ---------------------------------------------------------------------------
def verify_hypergraph_double_counting() -> None:
    print("[3/4] Independently checking Hypergraph Double-Counting Proof & Negative Control B ...")
    rng = random.Random(88054)

    # Directly verify the double-counting proof: given ANY r-coloring of K_M^(r)
    # and ANY r candidate vertex subsets I_0, ..., I_{r-1} each of size r(r+1),
    # the proof's disjoint extraction J_0, ..., J_{r-1} of size r+1 MUST produce
    # an explicit edge {x, x'} in G_c inside J_c subseteq I_c for some c!
    witnesses_found = 0
    for r, M in [(2, 7), (3, 12)]:
        s = r * (r + 1)
        # Note for r=3, s=12, M=12: binom(12, 3) = 220 hyperedges (tiny & fast!)
        edges = list(itertools.combinations(range(M), r))
        for trial in range(40):
            col = {e: rng.randrange(r) for e in edges}
            # Choose arbitrary sets I_0, ..., I_{r-1} of size s (with arbitrary overlap!)
            I_sets = [set(rng.sample(range(M), s)) for _ in range(r)]
            # Execute the proof's greedy disjoint extraction of J_c of size r+1
            used = set()
            J_sets = []
            for c in range(r):
                avail = sorted(I_sets[c] - used)
                check(len(avail) >= r + 1, "Disjoint extraction failed")
                Jc = avail[: r + 1]
                J_sets.append(Jc)
                used.update(Jc)
            # Scan J_0 x ... x J_{r-1} and locate an explicit collision witness (c, S, x, x')
            found = False
            for c in range(r):
                other_lists = [J_sets[j] for j in range(r) if j != c]
                for S_tuple in itertools.product(*other_lists):
                    hits = []
                    for x in J_sets[c]:
                        e = tuple(sorted(S_tuple + (x,)))
                        if col[e] == c:
                            hits.append(x)
                    if len(hits) >= 2:
                        # Explicitly verify this witnesses an edge in G_c inside I_c!
                        x1, x2 = hits[0], hits[1]
                        check(x1 in I_sets[c] and x2 in I_sets[c] and x1 != x2,
                              "Witness vertices not distinct in I_c")
                        e1 = tuple(sorted(S_tuple + (x1,)))
                        e2 = tuple(sorted(S_tuple + (x2,)))
                        check(col[e1] == c and col[e2] == c, "Witness color mismatch")
                        found = True
                        break
                if found:
                    break
            check(found, f"Double-counting proof failed to find collision for r={r}, trial={trial}")
            witnesses_found += 1

    # NEGATIVE CONTROL B: (r+1)-coloring of r-uniform K_M^(r) fails bounded independence!
    # Take r = 2, 3 colors on K_15^(2), partition into 3 blocks of 5 (same cyclic avoidance):
    # Every color misses its entire block of 5 vertices -> min_c alpha(G_c) >= 5 = M/(r+1) (unbounded).
    M_b = 15
    col_b = {}
    for u, v in itertools.combinations(range(M_b), 2):
        bu, bv = u // 5, v // 5
        col_b[(u, v)] = (bu + 1) % 3 if bu == bv else (3 - bu - bv)
    # Verify independently that each block B_c of size 5 is independent in G_c
    for c in range(3):
        Bc = list(range(5 * c, 5 * c + 5))
        for u, v in itertools.combinations(Bc, 2):
            for w in range(M_b):
                if w == u or w == v:
                    continue
                e1 = (min(u, w), max(u, w))
                e2 = (min(v, w), max(v, w))
                if col_b[e1] == c and col_b[e2] == c:
                    fail(f"Negative Control B unexpected edge in block {c}")
    print(f"  PASS: {witnesses_found} explicit double-counting collision witnesses constructed; NEGATIVE CONTROL B PASSED ((r+1)-coloring of K_15^(2) gives independent sets of size 5 in every color).")


# ---------------------------------------------------------------------------
# 4. Independent Iterative Coset Extraction + Blind DP Positive/Negative Controls
# ---------------------------------------------------------------------------
def iterative_coset_extract(Ae: list, D_max: int):
    """Independent implementation of the iterative coset extraction lemma."""
    B = sorted(Ae)
    g = 1
    steps = 0
    while True:
        # Check if there exists k >= 2 (minimal prime factor suffices!) and residue u mod (k*g)
        # such that at most D_max elements of B lie outside u + (k*g)Z
        improved = False
        # Only need to test prime k up to len(B) (actually k <= 2r when |B| > L/(2r))
        # Test small primes p = 2, 3, 5, 7, 11, 13, 17, 19, 23
        for p in (2, 3, 5, 7, 11, 13, 17, 19, 23):
            mod = p * g
            buckets = {}
            for x in B:
                buckets.setdefault(x % mod, []).append(x)
            best_bucket = max(buckets.values(), key=len)
            if len(B) - len(best_bucket) <= D_max:
                B = best_bucket
                g = mod
                steps += 1
                improved = True
                break
        if not improved:
            break
    return B, g, steps


def verify_coset_and_blind_dp() -> None:
    print("[4/4] Independently checking Iterative Coset Extraction & Blind Subset-Sum DP ...")
    rng = random.Random(99054)

    # 4a. Test iterative coset extraction on adversarial sets A_e subseteq [L, 2L) of size >= L/r
    r = 3
    D_max = 10
    L = 16 * r * r * (2 + 2) * D_max  # = 5760
    adv_sets = [
        # Almost all multiples of 2 + 5 odd outliers (should extract g = 2!)
        sorted(set(list(range(L, 2 * L, 2))[: L // r] + [L + 1, L + 3, L + 5, L + 7, L + 9])),
        # Almost all multiples of 6 + 4 multiples of 2 + 3 odd outliers (should extract g = 6? No, size >= L/3 means max g <= 3!)
        sorted(set(list(range(L, 2 * L, 3))[: L // r] + [L + 1, L + 2, L + 4, L + 5])),
        # All consecutive bottom third (g = 1)
        list(range(L, L + L // r)),
        # Random subset of size L // r
        sorted(rng.sample(range(L, 2 * L), L // r)),
    ]
    for idx, Ae in enumerate(adv_sets):
        B, g_star, steps = iterative_coset_extract(Ae, D_max)
        check(1 <= g_star <= 2 * r, f"Coset extract {idx}: g_star={g_star} > 2r")
        check(steps <= (2 * r).bit_length() - 1, f"Coset extract {idx}: too many steps {steps}")
        check(len(B) >= (3 * L) // (4 * r), f"Coset extract {idx}: |B|={len(B)} too small")
        check(all((x - B[0]) % g_star == 0 for x in B), f"Coset extract {idx}: not in coset")
        # Verify EVERY random deletion of size D_max preserves exact diff-gcd == g_star!
        for _ in range(50):
            del_set = set(rng.sample(B, D_max))
            R = [x for x in B if x not in del_set]
            g_R = math.gcd(*(x - R[0] for x in R[1:]))
            check(g_R == g_star, f"Coset extract {idx}: deletion changed gcd {g_R} != {g_star}")

    # 4b. POSITIVE CONTROL: Blind exact bitset subset-sum DP on a miniature explicit block E_3^(2)!
    # Elements x(a, e) = 1 + W * (a * W * 2^3 + w(e)) for M=3, r=2 (3 edges: {0,1}=3, {0,2}=5, {1,2}=6).
    # Note M=3, W=2, a in [1, 16]: 48 elements, max sum ~ 20000 -> blind bitset DP is instant!
    M_mini = 3
    W_mini = 2
    L_mini = 16
    edges_mini = [(0, 1), (0, 2), (1, 2)]
    elems_mini = [1 + W_mini * (a * W_mini * (1 << M_mini) + ((1 << u) + (1 << v)))
                  for (u, v) in edges_mini for a in range(1, L_mini + 1)]
    check(len(elems_mini) == len(set(elems_mini)), "Miniature block has duplicates")

    def blind_max_run(nums: list) -> int:
        bits = 1
        for x in nums:
            bits |= (bits << x)
        s = bin(bits)[2:]
        return max(len(chunk) for chunk in s.split("0"))

    # Under adversarial 2-colorings of this miniature block, check union of monochromatic subset sums
    # covers a substantial contiguous interval of consecutive integers!
    adv_cols_mini = [
        ("parity of index", lambda i, x: i % 2),
        ("x mod 2 (all x are odd!)", lambda i, x: x % 2),
        ("x mod 3 == 0", lambda i, x: 0 if x % 3 == 0 else 1),
        ("first half / second half", lambda i, x: 0 if i < len(elems_mini) // 2 else 1),
        ("isolate edge (0,1)", lambda i, x: 0 if i < L_mini else 1),
        ("random", lambda i, x: rng.randrange(2)),
    ]
    min_union_run = 10**9
    for cname, cfn in adv_cols_mini:
        c0_bits = 1
        c1_bits = 1
        for i, x in enumerate(elems_mini):
            if cfn(i, x) == 0:
                c0_bits |= (c0_bits << x)
            else:
                c1_bits |= (c1_bits << x)
        union_bits = c0_bits | c1_bits
        s = bin(union_bits)[2:]
        best_run = max(len(chunk) for chunk in s.split("0"))
        if best_run < min_union_run:
            min_union_run = best_run
        check(best_run >= 100, f"Positive Control failed on '{cname}': best_run={best_run}")

    # 4c. NEGATIVE CONTROL C: Remove the +1 congruence guard (elements = W*(a*W*2^M + w(e)), all even!)
    # Then NO coloring can cover ANY odd integer, so max consecutive run in Sigma(C0) U Sigma(C1) is 1!
    elems_corrupt = [W_mini * (a * W_mini * (1 << M_mini) + ((1 << u) + (1 << v)))
                     for (u, v) in edges_mini for a in range(1, L_mini + 1)]
    corrupt_run = blind_max_run(elems_corrupt)
    check(corrupt_run == 1, f"Negative Control C unexpected: corrupt_run={corrupt_run}")
    print(f"  PASS: Iterative coset extraction verified (200 deletion trials); POSITIVE CONTROL PASSED (blind DP min union run = {min_union_run} >= 100); NEGATIVE CONTROL C PASSED (corrupted block gives run = 1).")


def main() -> None:
    t0 = time.time()
    verify_rational_inequalities()
    verify_kneser()
    verify_hypergraph_double_counting()
    verify_coset_and_blind_dp()
    print(f"ALL INDEPENDENT CHECKS PASSED in {time.time() - t0:.2f}s.")


if __name__ == "__main__":
    main()
