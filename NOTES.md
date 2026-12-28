# Research Notes and Prior-Art Log (Erdős Problem #54)

## 1. Initial Triage and Status Checks (Section 1 of BRIEF)

1. `python3 ops/mm.py 54`:
   - Output: `54 | open for partials | counted partials: 0 | set aside: 0`.
2. `python3 ops/status.py 54`:
   - Output: `54 | status: solved | claim: answered | updated 2026-10-08 | claims 1: 2021_04_30_conlon_fox_pham`.
3. `COUNTED.md` check for `^54:` and `python3 -I ops/rev.py 2xydnu`:
   - Only one prior submission (`2xydnu`, 2026-12-26, **REFUTED**): finite table for $a_2(M)$ (smallest set whose 2-colorings cover $[1, M]$), refuted at $M = 40, 41$ where $\{1, \dots, 13, 16\}$ covers $[1, 41]$. Zero verified submissions on #54.
4. Exact statement checks:
   - `FormalConjectures/ErdosProblems/54.lean`: `404: Not Found`.
   - `erdosproblemaday.com/problem/54`: Status `SOLVED` (community DB 2025-08-31), prize `$100`, topics `number theory, ramsey theory`, `Statement in Lean: not yet`, `Solution in Lean: no`.
   - `erdosproblemaday.com/report/54`: `Not found`.
   - `grandchallenge/MATH-PROGRAMME` `governance/erdos_compendium/editorial/0054.md` and `rjwalters/lean-genius` `research/problems/erdos-54-wip-01/problem.md` + `knowledge.md` and `plby/lean-proofs` `src/latest/ErdosProblems/Erdos54.lean`: confirmed exact definition of Ramsey $2$-complete set (distinct-element monochromatic subset sums covering all sufficiently large integers) and noted that the Conlon–Fox–Pham upper bound is probabilistic and that an explicit (derandomized) construction remained open.
5. `python3 ops/ghtree.py 54`:
   - Hits: `grandchallenge/MATH-PROGRAMME` (`0054.md`), `rjwalters/lean-genius` (partial stub formalizing definitions + axioms), `plby/lean-proofs` (Lean 4 formalization of Conlon–Fox–Pham's probabilistic upper bound), plus unrelated numbered data files in `erdos-resultados` and `math`.
6. `python3 -I ops/hexagrep.py '\b54\b' 'Ramsey.*2-complete|2-complete|Conlon.*Fox.*Pham'`:
   - `matches 0`.
7. `grep -iE '(^|[^0-9])54([^0-9]|$)|2-complete|conlon.*pham' ops/nistal.txt`:
   - Only 1 unrelated hit (`ceria-jurrius-c54`, q-matroids).
8. `sh ops/ghprior.sh 54`:
   - Relevant repos: `Svyable/erdos-54` (Lean port of Boris Alexeev's formalization of Conlon–Fox–Pham's probabilistic upper bound), `vibemathing/problem-erdosproblems-54` (intake repo), `plby/lean-proofs` (Lean formalization of CFP). No explicit deterministic construction repos.
9. `python3 -I ops/ztitle.py 54`:
   - 2128 total (mostly non-math "54" hits such as election rolls and agriculture); zero explicit Ramsey-complete papers.
10. `python3 -I ops/prior.py 'Erdős Problem 54' 'Ramsey 2-complete' 'Conlon Fox Pham'`:
    - DataCite (`Conlon Fox Pham`, 16 hits): Conlon–Fox–Pham `arXiv:2104.14766` ("Subset sums, completeness and colorings", 2021), Conlon–Fox–Pham `arXiv:2105.15195` ("The upper logarithmic density of monochromatic subset sums", 2022), Romman Zenodo 25175355 (Dec 2026, Conjecture 10 on logarithmic density), Uyar Zenodo 24765163 (Lean formalization of #360), Jin–Mao `arXiv:2610.20742` (Subset sum algorithm), and unrelated papers.
11. OpenAlex citation check of `W3158858093` (`10.48550/arxiv.2104.14766`, 21 citing works) and title searches `title.search:"Ramsey complete"` / `"Ramsey-complete"`:
    - None of the 21 citing works studies explicit/deterministic constructions of $r$-Ramsey complete sets.
12. Opened primary papers:
    - Conlon, Fox, and Pham, *Subset sums, completeness and colorings*, `arXiv:2104.14766v1` (75 pages, downloaded via `ops/axget.py`). Confirmed Section 1.1.1 (p. 3: Burr–Erdős $O(\log^3 n)$ for $r=2$ and inability to obtain $n^{o(1)}$ for $r=3$), Section 2.1 (Graham Lemma 2.1, Lev Lemma 2.2, Cochrane–Ostergaard–Spencer Lemma 2.3, Lemmas 2.5–2.7), Section 2.2 & 3.1 (probabilistic Lemma 2.8), and Section 3.3 (lower bound Theorem 3.5).
    - DeVos, *A short proof of Kneser's addition theorem for abelian groups*, `arXiv:1303.3539v1` (3 pages, downloaded via `ops/axget.py`). Verified exact statement and proof of Kneser's addition theorem.

## 2. Post-Result Prior-Art Searches (Section 4 of BRIEF)

After identifying the exact result (explicit polylogarithmic $r$-Ramsey complete sets $A_r$ with $|A_r \cap [1, N]| = O_r((\log N)^{r+2})$, explicit single-block $r$-Ramsey covering sets $E_M^{(r)}$, explicit $O_r((\log N)^{r+1})$ Spencer sure-sum sets, and the hypergraph difference-graph bounded-independence lemma $\alpha(G_{c^*}) \le r^2 + r - 1$):

1. `sh ops/ghname.sh 'ramsey complete' 'conlon fox' 'fox pham' 'burr erdos' 'ramsey subset sums' 'explicit ramsey complete' 'monochromatic subset sums'`:
   - Found Lean formalizations of Conlon–Fox–Pham's probabilistic Theorem 1.1 (`Svyable/erdos-54`, `Svyable/erdos-55`, `ojrad13o/erdos-55-ramsey-complete-lean`, `itsdanielyc/jsp-000076-ramsey`, `itsdanielyc/jsp-000077-ramsey`) and finite table repos (`davidbp87-droid/erdos-54-finite-ramsey-2-complete`, `davidbp87-droid/erdos-55-finite-ramsey-3-complete`). Zero repositories with explicit deterministic constructions of $r$-Ramsey complete sets.
2. `gh api -X GET search/issues`:
   - `q='Ramsey complete'`: only graph Ramsey PRs/issues (`atlas-lean`, `open-math-agents`, `lean4human`).
   - `q='repo:1337isnot1337/solved-conjectures 54'`: unrelated issues (#54 circulant permanent, Hayman–Lingham 2.54, etc.).
   - `q='Conlon Fox Pham'`: Justin Sun Prize Lean formalization awards (`JSP-000076`, `JSP-000077`, `JSP-000298`, `JSP-000699`), DeepMind `formal-conjectures` PRs for #54 and #843. Zero explicit construction claims.
3. Branch inspection (`gh api repos/.../branches`):
   - `Svyable/erdos-54`: only `main`.
   - `vibemathing/problem-erdosproblems-54`: only `main`.
   - `plby/lean-proofs`: `Erdos119`, `Erdos990`, `cdc`, `favorite`, `main`, `mw`, `other`, `other2`, `unit-fractions` (none containing an explicit deterministic $r$-Ramsey construction).
4. `python3 -I ops/dcs.py 'descriptions.description:"Ramsey complete"' 'descriptions.description:"Ramsey-complete"' 'titles.title:"Ramsey complete"' 'titles.title:"Ramsey-complete"' 'creators.name:Conlon AND titles.title:subset' 'creators.name:Pham AND titles.title:subset'`:
   - Returned 10 unique records total (Conlon–Fox–Pham 2021, Conlon talk video `10.5446/57698`, Hegyvári 2026 random binary subset sums, Chappelon 2013 graph Ramsey, etc.). Zero explicit $r$-Ramsey complete constructions.
5. Web searches (`"explicit" "Ramsey-complete" OR "Ramsey complete"`, `"Suresums" Spencer explicit OR deterministic`, `"r-Ramsey complete" explicit OR deterministic`):
   - Confirmed no published explicit polylogarithmic $r$-Ramsey complete construction for $r \ge 3$ or explicit single-block $r$-Ramsey covering sets.

## 3. Failed Attempts and Self-Audit Corrections

1. **Attempt 1 (Smooth numbers $\{2^a 3^b 5^c\}$):**
   - Easily proved $\{p_1^{a_1} \cdots p_k^{a_k}\}$ is never $k$-Ramsey complete (Color $i$ = multiples of $p_i$ for $i < k$, Color $k$ = $\{p_k^{a_k}\}$). Investigated whether $\{2^a 3^b 5^c\}$ is $2$-Ramsey complete; neither a quick counterexample coloring nor a clean proof emerged, and even if true for $r=2$ it would not extend cleanly to general $r$ without deep smooth-number structure. Abandoned in favor of explicit binary/hypergraph gadgets.
2. **Attempt 2 (Single shifted powers of $2$: $\{a \cdot 2^m + 2^j\}$):**
   - Defeated immediately by the half-split $2$-coloring ($j < m/2$ Red, $j \ge m/2$ Blue): Red spans at most $L 2^{m/2} \ll 2^m$ and Blue consists entirely of multiples of $2^{m/2}$.
3. **Attempt 3 (2-uniform edge gadget $\{a \cdot 2^M + 2^i + 2^j\}$ for $r \ge 3$):**
   - Worked for $r = 2$ (via radius-2 spanning trees rooted at $0$), and initially combined with a baton-handoff induction for $r = 3$, which ran into two pitfalls:
     - Parameter circularity when $L_m$ depended on $L^2$ (fixed by placing $a \in [L, 2L)$ and fixing $d_0$ independent of $L$).
     - For $r = 3$ directly on $K_M^{(2)}$, an explicit $3$-coloring (partition into 3 blocks $B_0, B_1, B_2$, cyclic avoidance) forces every color to have an independent set of size $M/3$ in $G_c$ (verified as Negative Control 1).
   - **Breakthrough:** Lifting from $K_M^{(2)}$ to the $r$-uniform hypergraph $K_M^{(r)}$ with weights $w(e) = \sum_{i \in e} 2^i$ gives the 5-line Hypergraph Bounded-Independence Lemma ($\alpha(G_{c^*}) \le r^2 + r - 1$) for ALL $r \ge 2$ at once!
4. **Self-Audit Catch A (All-even majority trap without congruence guard):**
   - Without $1 + W(\cdot)$, for $r = 3$ on $a(2^M+1) + w(e)$, coloring all even elements Color 0 makes Color 0 the majority on every hyperedge (density $1/2 > 1/3$), yet Color 0 can never represent any odd integer (verified as Negative Control 4).
   - Fixed by embedding every element in $1 + W(a W 2^M + w(e))$ with $W = \operatorname{lcm}(1,\dots,2r)\cdot\operatorname{lcm}(1,\dots,2^T-1)$, forcing every element to be $\equiv 1 \pmod W$ and giving $g^* g W - 1$ reserved elements all congruent to $1 + W w(e^*) \pmod{g^* g W}$ (coprime to $g^* g W$).
5. **Self-Audit Catch B (Coupling of quotient residue mod $g^*$ with remainder choice $\varepsilon$):**
   - If $\delta_e(\varepsilon)$ is arbitrary, $\sum a \pmod{g^*}$ depends on $\varepsilon$, preventing independent choice of $Q^*$ and $R^*$.
   - Fixed cleanly by scaling $\varepsilon = g^* \tilde{\varepsilon}$ (so $g^* \mid \delta_e(\varepsilon)$ for all $e \in \mathcal{H}$) and restricting $B_e$ ($e \in \mathcal{H} \setminus \mathcal{H}^*$) to a single residue class modulo $g^*$, making $\rho_0(d_0) \pmod{g^*}$ completely independent of $\varepsilon$, while $g^* g \mid W$ guarantees $R^* = N' - Q^* W 2^M \equiv N' \equiv R_{\mathrm{base}}(d_0) \pmod{g^* g}$.
6. **Self-Audit Catch C (Top-half vs. bottom-half multiplier coloring):**
   - For a single fixed $d_0$, putting all of $A_e$ in $[L, 1.5L)$ vs $[1.5L, 2L)$ gives disjoint quotient intervals.
   - Fixed cleanly by letting $d_0$ range over $[D_1, D_2]$ with $D_2 = 400 r^2 D_1$, proving step-by-step overlap $I(d_0) \cap I(d_0 + 1) \ne \emptyset$ and coloring-independent global target interval $[8 M D_1 L_M W^2 2^M,\ 99 M D_1 L_M W^2 2^M]$.
7. **Self-Audit Catch D (Self-contained proof of Lemma 2 via Kneser):**
   - Verified Kneser's theorem directly from DeVos (`arXiv:1303.3539`), proved the $m$-fold induction cleanly in Lemma 1, and proved Lemma 2 with explicit exact constants $m = 20 r^2$, $s = 480 r^3$, $\ell = 960 r^3 + 40 r^2$ verified by exact `fractions.Fraction` arithmetic.

## 4. Doubts and Weakest Points

- **Doubt 1 (Can the exponent $r + 2$ be lowered toward $2$?):** Our construction uses $\binom{M}{r}$ hyperedges and $L_M = O_r(M)$ multipliers, giving $|A_r \cap [1, N]| = O_r((\log N)^{r+2})$. Lowering this to $O_r((\log N)^2)$ deterministically appears to require explicit additive-combinatorial expanders / derandomization of Conlon–Fox–Pham Lemma 2.8, which remains open.
- **Doubt 2 (Size of $W$ and $M_0(r)$):** Because $W = \operatorname{lcm}(1, \dots, 2r) \cdot \operatorname{lcm}(1, \dots, 2^T - 1)$ with $T = r^2 + r - 1$, $M_0(r)$ is huge even for $r = 2$ ($W \approx 8.66 \times 10^{14}$). Thus direct end-to-end subset-sum reconstruction in Python is necessarily run on scaled-down parameters ($M = 4, 5$, $W = 6$) while the full-scale theorem inequalities are verified symbolically/exactly in arbitrary-precision integer and rational arithmetic.
- **Doubt 3 (Sharpness of Lemma 3):** Empirically, $\max_\chi \min_c \alpha(G_c)$ equals $r$ on all tested instances ($r = 2, 3, 4$), whereas Lemma 3 proves $r^2 + r - 1$. Tightening $T$ from $r^2 + r - 1$ to $r$ is a clean standalone extremal-hypergraph problem that would drastically reduce $W$ without changing the proof architecture.
