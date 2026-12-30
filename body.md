The printed asymptotic question of Erdős Problem #54 (and its $r$-color extension #55) was already answered by Conlon, Fox, and Pham (2021, arXiv:2104.14766), who proved the optimal order $\Theta(r(\log N)^2)$ via a probabilistic construction. Here we give a new, hand-proved, **explicit (deterministic, closed-form)** construction of single-block $r$-Ramsey covering sets and $r$-Ramsey complete sets of polylogarithmic size for every integer $r \ge 2$.

### Statement
A set $A \subseteq \mathbb{Z}_{>0}$ is **$r$-Ramsey complete** if for every $r$-coloring $A = C_1 \cup \dots \cup C_r$, every sufficiently large integer lies in $\bigcup_{c=1}^r \Sigma(C_c)$, where $\Sigma(S)$ is the set of finite sums of distinct elements of $S$. Problem #54 asks how sparse a $2$-Ramsey complete set can be; the open derandomization problem asks for explicit (deterministic) sparse constructions of $r$-Ramsey complete sets and single-block $r$-Ramsey covering sets (analogous to Conlon–Fox–Pham Lemma 2.8 and Spencer's sure-sums problem).

### Known
- Burr and Erdős (1985; cited via Conlon–Fox–Pham, arXiv:2104.14766) proved $|A \cap [1, N]| \ge c(\log N)^2$ infinitely often for any $2$-Ramsey complete $A$, constructed an entirely $2$-Ramsey complete sequence with $|A \cap [1, N]| \le C(\log N)^3$, and noted they could not obtain even $N^{o(1)}$ for $r = 3$.
- Conlon, Fox, and Pham (2021, arXiv:2104.14766, Theorem 1.1) proved existence of an $r$-Ramsey complete set with $|A \cap [1, N]| \le C r(\log N)^2$ for all $r \ge 2$, and proved no set with $|A \cap [1, N]| \le \frac{r-1}{140}(\log_2 N)^2$ eventually is $r$-Ramsey complete. Their upper bound is purely probabilistic.
- No prior explicit $N^{o(1)}$ or polylogarithmic $r$-Ramsey complete construction for $r \ge 3$ (or explicit single-block polylogarithmic $r$-Ramsey covering sets for $r \ge 2$) was found in our searches.

### Result
All results are **proved by hand** for all integers $r \ge 2$. Set $T := r^2 + r - 1$, $W := \operatorname{lcm}(1,\dots,2r)\cdot\operatorname{lcm}(1,\dots,2^T-1)$, $C_0 := 2^{2T+3} + r W 2^{T+3}$, $\ell := 960 r^3 + 40 r^2$, $M_0(r) := 4 r^2 \ell + 2T + W$, and for $M \ge M_0(r)$ set $D_1(M) := 500 r^4 C_0 M$, $D_2(M) := 400 r^2 D_1(M)$, $D_{\max}(M) := D_2(M) + 8 r C_0 M$, and $L_M := 16 r^2(\lfloor \log_2(2r)\rfloor + 2) D_{\max}(M) = c_L(r) M$. Define
$$E_M^{(r)} := \left\{ 1 + W\!\left(a W 2^M + \sum_{i \in e} 2^i\right) : a \in [L_M, 2 L_M) \cap \mathbb{Z},\ e \in \binom{\{0,\dots,M-1\}}{r} \right\}.$$
- **Theorem 1 (Explicit single-block $r$-Ramsey covering):** For all $r \ge 2$ and $M \ge M_0(r)$, $E_M^{(r)} \subset (L_M W^2 2^M, 2 L_M W^2 2^M)$ has size $L_M \binom{M}{r} = \Theta_r(M^{r+1})$, and every $r$-coloring of $E_M^{(r)}$ has a color class $C_{c^*}$ with $\Sigma(C_{c^*}) \supseteq [8 M D_1(M) L_M W^2 2^M,\ 99 M D_1(M) L_M W^2 2^M] \cap \mathbb{Z}$.
- **Theorem 2 (Explicit polylogarithmic $r$-Ramsey complete sets):** For all $r \ge 2$, the disjoint union $A_r := \bigcup_{M \ge M_0(r)} E_M^{(r)}$ is strictly increasing and $r$-Ramsey complete (every $N \ge N_0(r) := 8 M_0 D_1(M_0) L_{M_0} W^2 2^{M_0}$ is a monochromatic subset sum of one block $E_M^{(r)}$), with $|A_r \cap [1, N]| \le \frac{c_L(r)}{r!}(\log_2 N)^{r+2}$ for all $N \ge 2$.
- **Corollary 3 (Explicit sure-sum sets):** For all $r \ge 2$ and $N \ge N_0(r)$, one block $E_M^{(r)} \subset [1, N]$ of size $O_r((\log N)^{r+1})$ guarantees $N$ as a monochromatic subset sum in every $r$-coloring.

### Method
1. **Hypergraph Bounded-Independence Lemma:** Color each $e \in \binom{[M]}{r}$ by its majority color among $a \in [L_M, 2 L_M)$ ($|A_e| \ge L_M/r$). Define $G_c$ on $[M]$ by $\{u,v\} \in E(G_c)$ iff $\exists S$ of size $r-1$ with $\chi(S \cup \{u\}) = \chi(S \cup \{v\}) = c$. Double counting on disjoint $J_1, \dots, J_r$ of size $r+1$ proves $\alpha(G_{c^*}) \le T = r^2 + r - 1$ for some $c^*$.
2. **Depth-2 Star Forest & Difference-Generator AP:** A maximal independent set $D$ of $G_{c^*}$ ($|D| \le T$) partitions $[M]$ into stars $S_d$ with minimums $m_d$. Each $2^v - 2^{m_d}$ telescopes into at most two hyperedge differences with zero coefficient sum and bounded $\ell_1$-norm. Coset-bridging and Graham's lemma yield a step-$g$ AP ($1 \le g < 2^T$) of span $\ge 4 r W 2^M$.
3. **Coset Extraction, Quotient Sumset, and Congruence Guard:** Iterative coset extraction yields a robust step $g^* \le 2r$. Scaling difference coefficients by $g^*$ fixes the quotient residue mod $g^*$ independently of the remainder. A self-contained sumset interval lemma (via Kneser's theorem in $\mathbb{Z}_b$ and a non-increasing missing-count invariant) plus swapping gives a step-$g^*$ quotient AP on $[U(d_0), V(d_0)]$. Varying $d_0 \in [D_1, D_2]$ ensures coloring-independent overlap, while $g^* g W - 1$ reserved elements all $\equiv 1 + W w(e^*) \pmod{g^* g W}$ (coprime to $g^* g W$) cover all residue classes.

### How to check
Run `sh run_all.sh` (~17 s). It runs `code/verify_primary.py` and `code/verify_independent.py`, checking exact integer/rational inequalities ($r = 2,\dots,15$, exact $W$ for $r=2,3$), Kneser's theorem in composite $\mathbb{Z}_b$, exhaustive $K_5^{(2)}$ and adversarial $r = 2,3,4$ hypergraphs, DP checks of Lemmas 2 and 5, blind DP on a scaled block $E_3^{(2)}$, end-to-end reconstruction of 250 targets in scaled blocks $E_M^{(2)}, E_M^{(3)}$, and 7 negative controls.

### What is not ours
The problem and asymptotic $\Theta(r(\log N)^2)$ resolution are due to Burr–Erdős (1985) and Conlon–Fox–Pham (2021). We invoke Kneser's theorem (via DeVos, arXiv:1303.3539) and Graham's lemma (via Conlon–Fox–Pham, Lemma 2.1).

### Status
Partial result next to solved Erdős Problem #54: explicit polylogarithmic $r$-Ramsey complete sets and single-block $r$-Ramsey covering sets for all $r \ge 2$ (gap remains to the probabilistic $O(r(\log N)^2)$, and for $r=2$ Burr–Erdős's bound is $O((\log N)^3)$; $N_0(r) \ge 2^W$ is enormous).
