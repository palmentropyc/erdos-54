# Explicit Polylogarithmic $r$-Ramsey Complete Sets via Hypergraph Difference Graphs (Next to Erdős Problem #54)

## 1. Statement and Context

For a set $S \subseteq \mathbb{Z}_{>0}$ of positive integers, let
$$\Sigma(S) := \left\{ \sum_{x \in F} x : F \subseteq S \text{ finite} \right\}$$
denote the set of finite subset sums of distinct elements of $S$. For an integer $r \ge 2$, a set $A \subseteq \mathbb{Z}_{>0}$ is **$r$-Ramsey complete** (or **Ramsey $r$-complete**) if for every $r$-coloring $A = C_1 \cup \dots \cup C_r$, every sufficiently large positive integer belongs to $\bigcup_{c=1}^r \Sigma(C_c)$. It is **entirely $r$-Ramsey complete** if every positive integer belongs to $\bigcup_{c=1}^r \Sigma(C_c)$ for every $r$-coloring of $A$.

**Status of the printed question (Erdős Problem #54).** Erdős Problem #54 asks for the sparsest possible counting function $|A \cap [1, N]|$ of a $2$-Ramsey complete set $A$ (with the $r$-color extension recorded as Erdős Problem #55). This asymptotic question was **already answered** by Conlon, Fox, and Pham (2021, [arXiv:2104.14766](https://arxiv.org/abs/2104.14766), Theorem 1.1):
- **Lower bound:** There is an absolute constant $c > 0$ (explicitly $\frac{r-1}{140} (\log_2 N)^2$ in their Theorem 3.5) such that no set $A$ satisfying $|A \cap [1, N]| \le c r (\log N)^2$ for all sufficiently large $N$ is $r$-Ramsey complete.
- **Upper bound (probabilistic):** There is an absolute constant $C > 0$ such that for every $r \ge 2$, there *exists* an $r$-Ramsey complete set $A$ with $|A \cap [1, N]| \le C r (\log N)^2$ for all $N$.

Prior to Conlon–Fox–Pham, Burr and Erdős (1985; cited via Conlon–Fox–Pham [arXiv:2104.14766, Section 1.1.1]) constructed an entirely $2$-Ramsey complete sequence with $|A \cap [1, N]| \le C (\log N)^3$, while proving the $\Omega((\log N)^2)$ lower bound for $r = 2$. As Conlon, Fox, and Pham note in Section 1.1.1, even for $r = 3$, Burr and Erdős were unable to construct an $r$-Ramsey complete sequence with $|A \cap [1, N]| = N^{o(1)}$. Meanwhile, the Conlon–Fox–Pham upper bound is **purely probabilistic** (their Lemma 2.8 selects $C r \log x$ independent random integers from $[x, 2x)$ with no prime divisor at most $(\log x)/2$), leaving open the problem of giving **explicit (deterministic, closed-form)** constructions of sparse $r$-Ramsey complete sets—in particular, any explicit $N^{o(1)}$ or polylogarithmic construction for $r \ge 3$, and any explicit single-block $r$-Ramsey covering sets analogous to Conlon–Fox–Pham Lemma 2.8 and Spencer's sure-sums problem (Spencer 1981; cited via Conlon–Fox–Pham [arXiv:2104.14766, Section 1.1.1]).

**Two limits of the result, stated at once.** (1) The construction starts at $M_0(r) \ge W$, and the first integers it covers are of order $2^{W}$ or larger, where $W = \operatorname{lcm}(1, \dots, 2r) \cdot \operatorname{lcm}(1, \dots, 2^{r^2 + r - 1} - 1)$; so the threshold $N_0(r)$ after which every integer is covered is enormous. (2) For $r = 2$ the bound $O((\log N)^4)$ is a factor $\log N$ worse than the set of Burr and Erdős with $O((\log N)^3)$ elements. What is new is the explicit construction for $r \ge 3$.

## 2. Main Results

All theorems and lemmas in this paper are **proved by hand**. Independent Python scripts verify the exact arithmetic parameter inequalities, test every lemma on exhaustive/adversarial instances with negative controls, and perform end-to-end monochromatic subset-sum reconstruction on scaled blocks.

Fix an integer $r \ge 2$, and define the explicit positive integer constants depending only on $r$:
$$\begin{aligned}
T &:= r(r + 1) - 1 = r^2 + r - 1, \\
W &:= \operatorname{lcm}(1, 2, \dots, 2r) \cdot \operatorname{lcm}(1, 2, \dots, 2^T - 1), \\
C_0 &:= 2^{2T + 3} + r W \cdot 2^{T + 3}, \\
m_{\mathrm{lev}} &:= 20 r^2, \qquad s_{\mathrm{lev}} := 480 r^3, \qquad \ell := 2(m_{\mathrm{lev}} + s_{\mathrm{lev}}) = 960 r^3 + 40 r^2, \\
M_0(r) &:= 4 r^2 \ell + 2 T + W.
\end{aligned}$$
For each integer $M \ge M_0(r)$, define the linear-in-$M$ parameters:
$$\begin{aligned}
D_1(M) &:= 500 r^4 C_0 M, \\
D_2(M) &:= 400 r^2 D_1(M), \\
D_{\max}(M) &:= D_2(M) + 8 r C_0 M, \\
L_M &:= 16 r^2 \bigl(\lfloor \log_2(2r) \rfloor + 2\bigr) D_{\max}(M) =: c_L(r) \cdot M,
\end{aligned}$$
where $c_L(r) := 16 r^2 (\lfloor \log_2(2r) \rfloor + 2)(200000 r^6 + 8 r) C_0$.

For each integer $M \ge M_0(r)$, define the explicit finite set of positive integers
$$E_M^{(r)} := \left\{ x(a, e) := 1 + W \left( a W 2^M + \sum_{i \in e} 2^i \right) : a \in [L_M, 2 L_M) \cap \mathbb{Z},\ e \in \binom{\{0, 1, \dots, M - 1\}}{r} \right\}.$$

### Theorem 1 (Explicit Single-Block $r$-Ramsey Covering Sets — proved by hand)
For every integer $r \ge 2$ and every integer $M \ge M_0(r)$:
1. The elements $x(a, e)$ are pairwise distinct, so $|E_M^{(r)}| = L_M \binom{M}{r} \le \frac{c_L(r)}{r!} M^{r+1}$, and every element of $E_M^{(r)}$ lies in the open interval $(L_M W^2 2^M,\ 2 L_M W^2 2^M)$.
2. For every $r$-coloring $E_M^{(r)} = C_1 \cup \dots \cup C_r$, there exists a color class $C_{c^*}$ whose distinct-element subset sums contain the entire coloring-independent interval
$$\Sigma(C_{c^*}) \supseteq I_M^{\mathrm{target}} := \Bigl[\, 8 M D_1(M) L_M W^2 2^M,\ 99 M D_1(M) L_M W^2 2^M \,\Bigr] \cap \mathbb{Z}.$$

### Theorem 2 (Explicit Polylogarithmic $r$-Ramsey Complete Sets — proved by hand)
For every integer $r \ge 2$, the explicitly defined union
$$A_r := \bigcup_{M = M_0(r)}^\infty E_M^{(r)}$$
is a set of pairwise distinct positive integers (with $\max E_M^{(r)} < \min E_{M+1}^{(r)}$ for every $M \ge M_0(r)$) satisfying:
1. **$r$-Ramsey completeness (uniform and single-block):** Setting $N_0(r) := 8 M_0(r) D_1(M_0(r)) L_{M_0(r)} W^2 2^{M_0(r)}$, for every $r$-coloring $A_r = C_1 \cup \dots \cup C_r$ and every integer $N \ge N_0(r)$, there exists $M \ge M_0(r)$ and a color $c^* \in \{1, \dots, r\}$ such that $N \in \Sigma(C_{c^*} \cap E_M^{(r)})$.
2. **Polylogarithmic counting function:** For all real $N \ge 2$,
$$|A_r \cap [1, N]| \le \frac{c_L(r)}{r!} (\log_2 N)^{r + 2}.$$
In particular, $A_r \cup \{1, 2, \dots, N_0(r) - 1\}$ is an explicit **entirely** $r$-Ramsey complete set with $|(A_r \cup [1, N_0(r)-1]) \cap [1, N]| = O_r((\log N)^{r+2})$ for $N \ge 2$.

### Corollary 3 (Explicit Polylogarithmic Sure-Sum Sets — proved by hand)
For every integer $r \ge 2$ and every integer $N \ge N_0(r)$, let $M \ge M_0(r)$ be the unique integer such that $N \in [8 M D_1(M) L_M W^2 2^M,\ 8 (M+1) D_1(M+1) L_{M+1} W^2 2^{M+1})$. Then $S := E_M^{(r)}$ is an explicit subset of $[1, N]$ of size $|S| = L_M \binom{M}{r} \le \frac{c_L(r)}{r!} (\log_2 N)^{r+1}$ such that every $r$-coloring of $S$ represents $N$ as a monochromatic subset sum.

---

## 3. Auxiliary Lemmas

We keep the proof completely elementary and modular. The only classical external result invoked is **Kneser's Addition Theorem** (Kneser 1953; see the self-contained 3-page proof by DeVos, [arXiv:1303.3539](https://arxiv.org/abs/1303.3539), Theorem 1), from which we derive our sumset interval lemma (Lemma 2) directly in a few lines. (As noted in Remark 1 below, citing Lev's theorem [arXiv:2104.14766, Lemma 2.2] instead of Lemma 2 reduces $\ell$ from $960 r^3 + 40 r^2$ to $4 r + 2$ without changing the exponent $r+2$.)

### Lemma 1 ($m$-fold Kneser Inequality)
Let $(G, +)$ be a finite abelian group and $A_1, \dots, A_m \subseteq G$ ($m \ge 1$) be nonempty subsets. Let $H := \operatorname{Stab}_G(A_1 + \dots + A_m) := \{x \in G : A_1 + \dots + A_m + x = A_1 + \dots + A_m\}$. Then
$$|A_1 + \dots + A_m| \ge \sum_{i=1}^m |A_i + H| - (m - 1)|H|.$$

*Proof.* We induct on $m$. For $m = 1$, $A_1 + H = A_1$ and the bound is an equality. For $m = 2$, this is Kneser's theorem (DeVos, [arXiv:1303.3539](https://arxiv.org/abs/1303.3539), Theorem 1). For $m \ge 3$, set $S := A_1 + \dots + A_{m-1}$ and $T := S + A_m$, so $H = \operatorname{Stab}_G(T)$. Applying the $m = 2$ case to $(S, A_m)$ yields
$$|T| \ge |S + H| + |A_m + H| - |H|.$$
Let $\pi : G \to G/H$ be the quotient homomorphism, and put $\bar{A}_i := \pi(A_i)$ and $\bar{S} := \bar{A}_1 + \dots + \bar{A}_{m-1} = \pi(S + H)$. Let $L := \operatorname{Stab}_G(S + H) \supseteq H$. Since $(S + H) + A_m = S + A_m + H = T$, every $x \in L$ satisfies $T + x = (S + H + x) + A_m = (S + H) + A_m = T$, so $x \in \operatorname{Stab}_G(T) = H$. Hence $L = H$, i.e., $\operatorname{Stab}_{G/H}(\bar{S}) = \{0\}$. By the induction hypothesis in $G/H$,
$$|\bar{S}| \ge \sum_{i=1}^{m-1} |\bar{A}_i| - (m - 2).$$
Multiplying by $|H|$ gives $|S + H| \ge \sum_{i=1}^{m-1} |A_i + H| - (m - 2)|H|$, and substituting into the previous display completes the induction. $\blacksquare$

### Lemma 2 (Self-Contained Sumset Interval Lemma)
Let $\alpha \in (0, 1]$ and let $q \ge 1$ be an integer such that $\alpha q \ge 4$. Set $m := \lceil 5/\alpha^2 \rceil$, $s := \lceil 12 m / \alpha \rceil$, and $\ell := 2(m + s)$. Suppose $R_1, \dots, R_\ell \subseteq \mathbb{Z}$ are sets each contained in an interval of $q + 1$ consecutive integers, each satisfying $|R_i| \ge \alpha q$, and none contained in an arithmetic progression of common difference $> 1$. Then $R_1 + \dots + R_\ell$ contains an interval of at least $7 q$ consecutive integers.

*Proof.* Translating each $R_i$ by $-\min(R_i)$ shifts the sumset without changing interval lengths, so we may assume $0 \in R_i \subseteq [0, b_i]$ where $b_i := \max(R_i) \le q$. Since $|R_i| \ge \alpha q \ge 4$, we have $b_i \ge |R_i| - 1 \ge \frac{3}{4} \alpha q$, and the arithmetic progression hypothesis gives $\gcd(R_i) = 1$.

**Step 1 (Covering all moduli $b \in [\frac{3}{4}\alpha q, q]$).** Let $U_0 := R_1 + \dots + R_m$ and fix any integer $b \in [\frac{3}{4}\alpha q, q]$. For each $i \in \{1, \dots, m\}$, each residue class modulo $b$ intersects $[0, q]$ in at most $\lfloor q/b \rfloor + 1 \le \frac{4}{3\alpha} + 1 \le \frac{7}{3\alpha}$ integers (as $\alpha \le 1$). Hence the reduction $\bar{R}_i := R_i \bmod b \subseteq \mathbb{Z}_b$ has size
$$|\bar{R}_i| \ge \frac{|R_i|}{7/(3\alpha)} \ge \frac{3\alpha^2}{7} q \ge \frac{3\alpha^2}{7} b.$$
Put $T := U_0 \bmod b = \bar{R}_1 + \dots + \bar{R}_m \subseteq \mathbb{Z}_b$ and $H := \operatorname{Stab}_{\mathbb{Z}_b}(T)$. Suppose for contradiction that $T \ne \mathbb{Z}_b$. Then $H$ is a proper subgroup of $\mathbb{Z}_b$. Since $0 \in R_i$ and $\gcd(R_i) = 1$, $\bar{R}_i$ generates $\mathbb{Z}_b$ and therefore cannot be contained in $H$, so $\bar{R}_i + H$ meets at least two cosets of $H$. Consequently,
$$|\bar{R}_i + H| - |H| \ge \max\bigl(|\bar{R}_i| - |H|,\ |H|\bigr) \ge \frac{1}{2}|\bar{R}_i| \ge \frac{3\alpha^2}{14} b.$$
By Lemma 1,
$$|T| \ge |H| + \sum_{i=1}^m \bigl(|\bar{R}_i + H| - |H|\bigr) > m \cdot \frac{3\alpha^2}{14} b \ge \frac{15}{14} b > b,$$
a contradiction. Thus $U_0$ hits all $b$ residue classes modulo $b$, simultaneously for every integer $b \in [\frac{3}{4}\alpha q, q]$.

**Step 2 (Non-increasing missing-count invariant).** Define $U_j := U_{j-1} + R_{m+j}$ for $j = 1, \dots, s$, with $M_j := \max(U_j) = M_{j-1} + b_{m+j}$. Since $\{0, b_{m+j}\} \subseteq R_{m+j}$, we have $U_j \supseteq U_{j-1} \cup (U_{j-1} + b_{m+j})$. Because $U_{j-1} \supseteq U_0$ hits every residue class modulo $b_{m+j} \in [\frac{3}{4}\alpha q, q]$, taking the maximum element of $U_{j-1}$ in each residue class modulo $b_{m+j}$ and adding $b_{m+j}$ yields $b_{m+j}$ pairwise distinct elements of $(U_{j-1} + b_{m+j}) \setminus U_{j-1}$. Therefore $|U_j| \ge |U_{j-1}| + b_{m+j}$ (cf. Conlon–Fox–Pham [arXiv:2104.14766, Lemma 2.5]). Subtracting from $M_j + 1 = M_{j-1} + 1 + b_{m+j}$ yields
$$|[0, M_j] \setminus U_j| \le |[0, M_{j-1}] \setminus U_{j-1}| \le \dots \le |[0, M_0] \setminus U_0| \le M_0 \le m q.$$
Moreover, $M_s \ge \sum_{j=1}^s b_{m+j} \ge s \cdot \frac{3}{4}\alpha q \ge 9 m q$.

**Step 3 (Pairing two dense sumsets).** Applying Steps 1–2 identically to $R_{m+s+1}, \dots, R_{2(m+s)}$ produces $U'_s \subseteq [0, M'_s]$ with $M'_s \ge 9 m q$ and $|[0, M'_s] \setminus U'_s| \le m q$. Put $N^* := \min(M_s, M'_s) \ge 9 m q$. For any integer $x \in [2 m q + 1, N^*]$, among the $x + 1 \ge 2 m q + 2$ integers $a \in [0, x]$, at most $m q$ fail to lie in $U_s$ and at most $m q$ satisfy $x - a \notin U'_s$ (as $0 \le x - a \le x \le M'_s$). By pigeonhole, some $a \in [0, x]$ has $a \in U_s$ and $x - a \in U'_s$, so $x \in U_s + U'_s$. Thus $U_s + U'_s$ contains $[2 m q + 1, N^*]$, an interval of $N^* - 2 m q \ge 7 m q \ge 7 q$ consecutive integers. $\blacksquare$

### Lemma 3 (Hypergraph Bounded-Independence Theorem)
Let $r \ge 2$, $M \ge r(r + 1)$, and let $\chi : \binom{[M]}{r} \to \{1, \dots, r\}$ be an $r$-coloring of the $r$-subsets of $[M] := \{0, 1, \dots, M - 1\}$. For each $c \in \{1, \dots, r\}$, define the **difference graph** $G_c$ on vertex set $[M]$ by declaring $\{u, v\} \in E(G_c)$ ($u \ne v$) if and only if there exists an $(r - 1)$-subset $S \subseteq [M] \setminus \{u, v\}$ such that
$$\chi(S \cup \{u\}) = \chi(S \cup \{v\}) = c.$$
Then there exists a color $c^* \in \{1, \dots, r\}$ whose independence number satisfies
$$\alpha(G_{c^*}) \le T := r(r + 1) - 1.$$

*Proof.* Suppose for contradiction that $\alpha(G_c) \ge r(r + 1)$ for every $c \in \{1, \dots, r\}$, and choose an independent set $I_c \subseteq [M]$ of $G_c$ with $|I_c| = r(r + 1)$. Inductively for $c = 1, \dots, r$, we have
$$\left|I_c \setminus \bigcup_{j=1}^{c-1} J_j\right| \ge r(r + 1) - (c - 1)(r + 1) \ge r + 1,$$
so we may select pairwise disjoint subsets $J_1 \subseteq I_1, \dots, J_r \subseteq I_r$ each of size $r + 1$.

Consider the $(r + 1)^r$ tuples $(x_1, \dots, x_r) \in J_1 \times \dots \times J_r$. Because $J_1, \dots, J_r$ are pairwise disjoint, each tuple determines a distinct $r$-subset $e(x_1, \dots, x_r) := \{x_1, \dots, x_r\} \in \binom{[M]}{r}$. Fix a color $c \in \{1, \dots, r\}$ and fix the $(r - 1)$-tuple $(x_j)_{j \ne c} \in \prod_{j \ne c} J_j$ (there are $(r + 1)^{r-1}$ such choices), setting $S := \{x_j : j \ne c\}$. At most **one** element $x_c \in J_c \subseteq I_c$ can satisfy $\chi(S \cup \{x_c\}) = c$: if two distinct $x_c, x'_c \in J_c$ did, then $\{x_c, x'_c\}$ would be an edge of $G_c$, contradicting the independence of $I_c$. Therefore at most $(r + 1)^{r-1}$ tuples in $J_1 \times \dots \times J_r$ receive color $c$. Summing over all $r$ colors yields
$$(r + 1)^r \le \sum_{c=1}^r (r + 1)^{r-1} = r (r + 1)^{r-1},$$
a contradiction. $\blacksquare$

### Lemma 4 (Depth-2 Star Forest Decomposition)
Under the hypotheses of Lemma 3, let $c^* \in \{1, \dots, r\}$ satisfy $\alpha(G_{c^*}) \le T$. Write $w(e) := \sum_{i \in e} 2^i$ for $e \in \binom{[M]}{r}$. Then there exist a subset $V' \subseteq \{1, 2, \dots, M - 1\}$ of size $|V'| \ge M - T$, a map $m : V' \to [M] \setminus V'$ with $m(v) < v$ for every $v \in V'$, and a family $\mathcal{H} \subseteq \chi^{-1}(c^*)$ of distinct color-$c^*$ hyperedges satisfying
$$\frac{M - T}{r} \le |\mathcal{H}| \le 2 M,$$
such that for every integer vector $\varepsilon = (\varepsilon_v)_{v \in V'} \in \mathbb{Z}_{\ge 0}^{V'}$ with $0 \le \varepsilon_v \le E_{\max}$, there exist integers $(\delta_e(\varepsilon))_{e \in \mathcal{H}}$ satisfying:
1. $\sum_{v \in V'} \varepsilon_v (2^v - 2^{m(v)}) = \sum_{e \in \mathcal{H}} \delta_e(\varepsilon) w(e)$;
2. $\sum_{e \in \mathcal{H}} \delta_e(\varepsilon) = 0$;
3. $\sum_{e \in \mathcal{H}} |\delta_e(\varepsilon)| \le 4 E_{\max} M$ (in particular, $|\delta_e(\varepsilon)| \le 4 E_{\max} M$ for all $e \in \mathcal{H}$);
4. If $q \in \mathbb{Z}_{\ge 1}$ divides $\varepsilon_v$ for all $v \in V'$, then $q \mid \delta_e(\varepsilon)$ for all $e \in \mathcal{H}$.

*Proof.* Let $D \subseteq [M]$ be any maximal independent set of $G_{c^*}$. Then $1 \le |D| \le \alpha(G_{c^*}) \le T$, and every $v \in [M] \setminus D$ is adjacent in $G_{c^*}$ to at least one $p(v) \in D$. Partition $[M]$ into stars $S_d := \{d\} \cup \{v \in [M] \setminus D : p(v) = d\}$ for $d \in D$, and set $m_d := \min(S_d)$. Define $V' := \bigcup_{d \in D} (S_d \setminus \{m_d\}) = [M] \setminus \{m_d : d \in D\}$, and for $v \in S_d \setminus \{m_d\}$ set $m(v) := m_d$. Since $0 = \min([M])$ equals $m_d$ for the star containing $0$, we have $0 \notin V'$ and $|V'| = M - |D| \ge M - T$, with $m(v) < v$ for all $v \in V'$.

For each edge $\{u, x\} \in E(G_{c^*})$ appearing below, fix one witnessing $(r - 1)$-set $S_{u,x} \subseteq [M] \setminus \{u, x\}$ with $\chi(S_{u,x} \cup \{u\}) = \chi(S_{u,x} \cup \{x\}) = c^*$, so that
$$w(S_{u,x} \cup \{u\}) - w(S_{u,x} \cup \{x\}) = 2^u - 2^x.$$
Now for each $d \in D$ with $|S_d| \ge 2$:
- If $d > m_d$, then $\{d, m_d\} \in E(G_{c^*})$; let $e^+(d) := S_{d, m_d} \cup \{d\}$ and $e^-(d) := S_{d, m_d} \cup \{m_d\}$. Then $w(e^+(d)) - w(e^-(d)) = 2^d - 2^{m_d}$.
- For each $v \in S_d \setminus \{d, m_d\}$, we have $\{v, d\} \in E(G_{c^*})$; let $e_1^+(v) := S_{v, d} \cup \{v\}$ and $e_1^-(v) := S_{v, d} \cup \{d\}$. Then:
  - if $d = m_d$, $w(e_1^+(v)) - w(e_1^-(v)) = 2^v - 2^{m_d}$;
  - if $d > m_d$, $\bigl(w(e_1^+(v)) - w(e_1^-(v))\bigr) + \bigl(w(e^+(d)) - w(e^-(d))\bigr) = (2^v - 2^d) + (2^d - 2^{m_d}) = 2^v - 2^{m_d}$.

Let $\mathcal{H} \subseteq \chi^{-1}(c^*)$ be the set of all distinct hyperedges among $\{e^+(d), e^-(d)\}$ (over $d \in D$ with $d > m_d$) and $\{e_1^+(v), e_1^-(v)\}$ (over $v \in V' \setminus D$). Each $v \in V'$ contributes at most one new pair of hyperedges (since $e^\pm(d)$ is shared by all $v \in S_d$), so $|\mathcal{H}| \le 2 |V'| \le 2 M$. Conversely, every $v \in V'$ belongs to at least one hyperedge in $\mathcal{H}$ (namely $e^+(d)$ when $v = d$, or $e_1^+(v)$ when $v \ne d$), and each hyperedge has size $r$, so $|\mathcal{H}| \ge |V'|/r \ge (M - T)/r$.

Expanding $\sum_{v \in V'} \varepsilon_v (2^v - 2^{m(v)})$ into the telescoping differences above defines integer coefficients $\delta_e(\varepsilon)$ linearly in $\varepsilon$. Each term $\varepsilon_v$ adds at most two pairs $(+\varepsilon_v, -\varepsilon_v)$ to the coefficients, immediately yielding properties (1)–(4) by linearity and the triangle inequality. $\blacksquare$

### Lemma 5 (Difference-Generator Arithmetic Progression Lemma)
Let $V' = \{v_1 < v_2 < \dots < v_q\} \subseteq \{1, \dots, M - 1\}$ satisfy $q = M - t$ with $1 \le t \le T$ and $M \ge 2 T + 2$. For each $v \in V'$, let $w_v := 2^v - 2^{m(v)}$ with $0 \le m(v) < v$. Let $g := \gcd(w_{v_1}, \dots, w_{v_q})$, and let $C_0 := 2^{2T + 3} + r W \cdot 2^{T + 3}$. Then:
1. $1 \le g < 2^T$ (in particular, $g \cdot g^* \mid W$ for every $g^* \in \{1, \dots, 2r\}$).
2. The set
$$S_q := \left\{ \sum_{j=1}^q \tilde{\varepsilon}_{v_j} w_{v_j} : 0 \le \tilde{\varepsilon}_{v_j} \le C_0 \right\}$$
contains a step-$g$ arithmetic progression $[a_0, b_0] \cap g\mathbb{Z}$ with $0 \le a_0 < b_0 < C_0 \cdot 2^M$ and span
$$b_0 - a_0 \ge 4 r W \cdot 2^M.$$

*Proof.* For every $v \in V'$, since $0 \le m(v) \le v - 1$, we have
$$2^{v-1} \le w_v = 2^v - 2^{m(v)} < 2^v.$$
Because $v_1 < v_2 < \dots < v_q$ are strictly increasing integers, $w_{v_{j-1}} < 2^{v_{j-1}} \le 2^{v_j - 1} \le w_{v_j}$, so $w_{v_1} < w_{v_2} < \dots < w_{v_q}$. Moreover, since $[M] \setminus V'$ has size $t \le T$ and contains $0$, at most $t - 1 \le T - 1$ elements of $\{1, \dots, M - 1\}$ are absent from $V'$. Consequently:
- Among $\{1, \dots, T\}$, at least one lies in $V'$, so $v_1 \le T$ and $1 \le g \le w_{v_1} < 2^T$, proving (1).
- For every $j \in \{2, \dots, q\}$, at most $T - 1$ integers lie strictly between $v_{j-1}$ and $v_j$, so $v_j \le v_{j-1} + T$, giving
$$w_{v_j} < 2^{v_j} \le 2^{v_{j-1} + T} = 2^{T + 1} \cdot 2^{v_{j-1} - 1} \le 2^{T + 1} w_{v_{j-1}}.$$
- Among $\{M - T, \dots, M - 1\}$ (all $> 0$ as $M > T$), at least one lies in $V'$, so $v_q \ge M - T$ and $w_{v_q} \ge 2^{M - T - 1}$.

For $1 \le j \le q$, let $g_j := \gcd(w_{v_1}, \dots, w_{v_j})$ and $S_j := \{\sum_{i=1}^j \tilde{\varepsilon}_{v_i} w_{v_i} : 0 \le \tilde{\varepsilon}_{v_i} \le C_0\}$. We prove by induction on $j$ that $S_j$ contains a step-$g_j$ arithmetic progression $[a_j, b_j] \cap g_j\mathbb{Z}$ (with $g_j \mid a_j, b_j$) of span $b_j - a_j \ge (C_0 - 2^T) w_{v_j}$.

For $j = 1$, $g_1 = w_{v_1}$ and $S_1 = [0, C_0 w_{v_1}] \cap g_1\mathbb{Z}$ has span $C_0 w_{v_1} \ge (C_0 - 2^T) w_{v_1}$.

For $j \ge 2$, suppose $S_{j-1} \supseteq [a, b] \cap g_{j-1}\mathbb{Z}$ with $g_{j-1} \mid a, b$ and $b - a \ge (C_0 - 2^T) w_{v_{j-1}}$. Let $q_j := g_{j-1} / g_j \in \mathbb{Z}_{\ge 1}$. Since $q_j \le g_{j-1} \le g_1 = w_{v_1} < 2^T$, we have $0 \le q_j - 1 < 2^T$. Because $\gcd(g_{j-1}, w_{v_j}) = g_j$, the multiples $0, w_{v_j}, \dots, (q_j - 1) w_{v_j}$ form a complete set of coset representatives of $g_j\mathbb{Z} / g_{j-1}\mathbb{Z}$. Set $a' := a + (q_j - 1) w_{v_j}$ and $b' := b$. Both $a'$ and $b'$ are divisible by $g_j$, and
$$b' - a' = (b - a) - (q_j - 1) w_{v_j} \ge (C_0 - 2^T) w_{v_{j-1}} - 2^T \cdot 2^{T+1} w_{v_{j-1}} = (C_0 - 2^T - 2^{2T+1}) w_{v_{j-1}} \ge 2^{T+1} w_{v_{j-1}} > w_{v_j},$$
using $C_0 > 2^{2T+3}$. Every integer $z \in [a', b'] \cap g_j\mathbb{Z}$ satisfies $z \equiv t w_{v_j} \pmod{g_{j-1}}$ for a unique $t \in \{0, \dots, q_j - 1\}$, and $z - t w_{v_j} \in [a, b] \cap g_{j-1}\mathbb{Z} \subseteq S_{j-1}$, whence $z \in S_{j-1} + \{0, w_{v_j}, \dots, (q_j - 1) w_{v_j}\}$. Adding the remaining $K_{\mathrm{rem}} := C_0 - (q_j - 1) > C_0 - 2^T$ copies of $w_{v_j}$ one by one (Graham's lemma, [arXiv:2104.14766, Lemma 2.1], scaled by $g_j$, valid since $g_j \mid w_{v_j}$ and $b' - a' \ge w_{v_j}$) yields $[a', b' + K_{\mathrm{rem}} w_{v_j}] \cap g_j\mathbb{Z} \subseteq S_j$, whose span is at least $K_{\mathrm{rem}} w_{v_j} \ge (C_0 - 2^T) w_{v_j}$.

At $j = q$, we obtain $[a_0, b_0] \cap g\mathbb{Z} \subseteq S_q$ with span
$$b_0 - a_0 \ge (C_0 - 2^T) w_{v_q} \ge (C_0 - 2^T) 2^{M - T - 1} \ge r W \cdot 2^{T + 3} \cdot 2^{M - T - 1} = 4 r W \cdot 2^M.$$
Finally, $b_0 \le \max(S_q) = C_0 \sum_{j=1}^q w_{v_j} < C_0 \sum_{k=0}^{M-1} 2^k < C_0 \cdot 2^M$. $\blacksquare$

### Lemma 6 (Iterative Coset Extraction)
Let $r \ge 2$, $D \ge 1$, and $L \ge 16 r^2 (\lfloor \log_2(2r) \rfloor + 2) D$ be integers. Let $A \subseteq [L, 2L) \cap \mathbb{Z}$ satisfy $|A| \ge L / r$. Then there exist an integer $g^* \in \{1, 2, \dots, 2r\}$ and a subset $B \subseteq A$ such that:
1. $B$ is contained in a single residue class modulo $g^*$;
2. $|B| \ge |A| - \lfloor \log_2(2r) \rfloor D \ge \frac{15 L}{16 r}$;
3. For every subset $X \subseteq B$ with $|X| \le D$, the complement $R := B \setminus X$ satisfies $|R| \ge \frac{7 L}{8 r}$ and is not contained in any arithmetic progression of common difference strictly greater than $g^*$.

*Proof.* Initialize $B^{(0)} := A$ and $g_0 := 1$. Repeat the following step while possible: if there exist an integer $k \ge 2$ and a residue class $u \pmod{k g_t}$ such that $|B^{(t)} \setminus (u + k g_t\mathbb{Z})| \le D$, set $B^{(t+1)} := B^{(t)} \cap (u + k g_t\mathbb{Z})$ and $g_{t+1} := k g_t$.

At step $t$, we have $g_t \ge 2^t$ and $|B^{(t)}| \ge \frac{L}{r} - t D$. As long as $t \le \lfloor \log_2(2r) \rfloor + 1$, our hypothesis on $L$ gives $t D \le \frac{L}{16 r^2} \le \frac{L}{32 r}$, so $|B^{(t)}| \ge \frac{31 L}{32 r} > \frac{L}{2 r} + 1$. On the other hand, since $B^{(t)}$ lies in a single residue class modulo $g_t$ inside $[L, 2L)$, we have $|B^{(t)}| \le \lceil L / g_t \rceil \le \frac{L}{g_t} + 1$. Comparing the two bounds forces $g_t < 2 r$, hence $2^t \le g_t \le 2 r - 1$, so $t \le \lfloor \log_2(2r) \rfloor$. Thus the loop terminates at some $t^* \le \lfloor \log_2(2r) \rfloor$ with $g^* := g_{t^*} \in \{1, \dots, 2r\}$ and $B := B^{(t^*)}$ satisfying (1) and $|B| \ge \frac{L}{r} - \lfloor \log_2(2r) \rfloor D \ge \frac{15 L}{16 r}$.

For (3), let $X \subseteq B$ with $|X| \le D$ and $R := B \setminus X$. Then $|R| \ge |B| - D \ge \frac{L}{r} - (\lfloor \log_2(2r) \rfloor + 1) D \ge \frac{7 L}{8 r}$. Since $R \subseteq B$, every difference in $R$ is divisible by $g^*$. If $R$ were contained in an arithmetic progression of common difference $d > g^*$, then $R$ would lie in a single residue class modulo $\operatorname{lcm}(d, g^*) = k g^*$ for some integer $k \ge 2$, contradicting the termination condition since $|B \setminus R| = |X| \le D$. $\blacksquare$

---

## 4. Proofs of Theorems 1, 2, and Corollary 3

### Proof of Theorem 1
Fix $r \ge 2$ and $M \ge M_0(r) = 4 r^2 \ell + 2 T + W$. Write $D_1 = D_1(M)$, $D_2 = D_2(M)$, $D_{\max} = D_{\max}(M)$, and $L = L_M$.

**Part 1 (Distinctness and range).** For each $e \in \binom{[M]}{r}$, $0 < w(e) = \sum_{i \in e} 2^i < 2^M \le W 2^M$. Hence $(x(a, e) - 1)/W = a W 2^M + w(e)$ uniquely determines the quotient $a$ and remainder $w(e)$ upon division by $W 2^M$, and the binary expansion of $w(e)$ uniquely recovers $e$. Thus all $L \binom{M}{r}$ elements of $E_M^{(r)}$ are pairwise distinct. Moreover, for $a \in [L, 2L - 1]$,
$$L W^2 2^M < x(a, e) \le 1 + W\bigl((2L - 1) W 2^M + 2^M - 1\bigr) < 2 L W^2 2^M$$
since $1 + W(2^M - 1) < W 2^M < W^2 2^M$ (as $W \ge 2$).

**Part 2 ($r$-Ramsey covering of $I_M^{\mathrm{target}}$).** Let $E_M^{(r)} = C_1 \cup \dots \cup C_r$ be any $r$-coloring.

**Step 1 (Majority coloring and star-forest extraction).** For each hyperedge $e \in \binom{[M]}{r}$, let $\chi(e) \in \{1, \dots, r\}$ be a color attaining the maximum cardinality of $A_e(c) := \{a \in [L, 2L) : x(a, e) \in C_c\}$, and write $A_e := A_e(\chi(e))$. By pigeonhole, $|A_e| \ge L / r$ for every $e$.

Apply Lemma 3 to $\chi$ to obtain a color $c^* \in \{1, \dots, r\}$ with $\alpha(G_{c^*}) \le T$. Apply Lemma 4 to $G_{c^*}$ to obtain $V' \subseteq \{1, \dots, M - 1\}$ with $|V'| \ge M - T$, the map $m : V' \to [M] \setminus V'$, and the set $\mathcal{H} \subseteq \chi^{-1}(c^*)$ of distinct color-$c^*$ hyperedges with $\frac{M - T}{r} \le |\mathcal{H}| \le 2 M$. Let $g := \gcd\{2^v - 2^{m(v)} : v \in V'\}$. By Lemma 5, $1 \le g < 2^T$ and $S_q = \{\sum_{v \in V'} \tilde{\varepsilon}_v (2^v - 2^{m(v)}) : 0 \le \tilde{\varepsilon}_v \le C_0\}$ contains a step-$g$ progression $[a_0, b_0] \cap g\mathbb{Z}$ with $0 \le a_0 < b_0 < C_0 2^M$ and $b_0 - a_0 \ge 4 r W 2^M$.

**Step 2 (Coset extraction, pigeonhole on $g^*$, and reserved elements).** For every $e \in \mathcal{H}$, apply Lemma 6 to $A_e$ with deletion budget $D := D_{\max}$ (valid by definition of $L = L_M$), producing $g^*(e) \in \{1, \dots, 2r\}$ and $B_e \subseteq A_e$ with $|B_e| \ge \frac{15 L}{16 r}$. By pigeonhole over the $2r$ possible values of $g^*(e)$, there exists $g^* \in \{1, \dots, 2r\}$ such that
$$\mathcal{H}^* := \{e \in \mathcal{H} : g^*(e) = g^*\}$$
has size
$$|\mathcal{H}^*| \ge \frac{|\mathcal{H}|}{2r} \ge \frac{M - T}{2 r^2}.$$
Because $M \ge M_0(r) \ge 4 r^2 \ell + 2 T$, we have $|\mathcal{H}^*| - \ell \ge \frac{M}{4 r^2} \ge 1$. Partition $\mathcal{H}^* = E_1 \sqcup E_2$ with $|E_1| = \ell$ and $|E_2| = |\mathcal{H}^*| - \ell \ge \frac{M}{4 r^2} \ge 1$.

Note that $g^* \in \{1, \dots, 2r\}$ and $g \in \{1, \dots, 2^T - 1\}$, so by definition of $W$,
$$g^* g \mid W, \qquad g^* g W \mid W^2, \qquad \text{and } g^* g W - 1 < W^2.$$
Pick one hyperedge $e^* \in E_2$. Since $M \ge W$ and $C_0 > W$, we have $W^2 \le W M \le C_0 M < D_{\max} \le \frac{L}{16 r^2}$. Reserve $g^* g W - 1$ elements $a_1^*, \dots, a_{g^* g W - 1}^*$ from $B_{e^*}$, set $B_{e^*}^{\mathrm{main}} := B_{e^*} \setminus \{a_1^*, \dots, a_{g^* g W - 1}^*\}$, and set $B_e^{\mathrm{main}} := B_e$ for all other $e \in \mathcal{H}^*$. For every $e \in \mathcal{H}^*$,
$$|B_e^{\mathrm{main}}| \ge \frac{15 L}{16 r} - W^2 \ge \frac{7 L}{8 r}, \qquad |B_e^{\mathrm{main}}| - D_{\max} \ge \frac{3 L}{4 r} > \frac{L}{2 r}.$$
For each $e \in \mathcal{H} \setminus \mathcal{H}^*$, partition $B_e$ by residue classes modulo $g^*$ and let $B_e' \subseteq B_e$ be a largest residue class; then all elements of $B_e'$ are congruent to a single residue $r_e \pmod{g^*}$, and
$$|B_e'| \ge \frac{|B_e|}{g^*} \ge \frac{15 L}{32 r^2} \ge 15 D_{\max} > 16 r C_0 M.$$
For each $e \in \mathcal{H}^*$, let $r_e \pmod{g^*}$ denote the unique residue class containing $B_e^{\mathrm{main}}$.

**Step 3 (Parameterized quotient sumsets for fixed $d_0 \in [D_1, D_2]$).** Fix any integer $d_0 \in [D_1, D_2]$. Define baseline counts
$$d_0(e) := \begin{cases} d_0 & \text{if } e \in \mathcal{H}^*, \\ 8 r C_0 M & \text{if } e \in \mathcal{H} \setminus \mathcal{H}^*, \end{cases}$$
and set $D_0(d_0) := \sum_{e \in \mathcal{H}} d_0(e)$, $R_{\mathrm{base}}(d_0) := \sum_{e \in \mathcal{H}} d_0(e) w(e)$, and $\rho_0(d_0) := \sum_{e \in \mathcal{H}} d_0(e) r_e \pmod{g^*}$.

Now let $\tilde{\varepsilon} \in \{0, 1, \dots, C_0\}^{V'}$ be arbitrary, and put $\varepsilon := g^* \tilde{\varepsilon}$ (so $0 \le \varepsilon_v \le g^* C_0 \le 2 r C_0$). By Lemma 4 (with $E_{\max} = 2 r C_0$), we obtain integers $\delta_e(\varepsilon)$ for $e \in \mathcal{H}$ with:
- $\sum_{e \in \mathcal{H}} \delta_e(\varepsilon) w(e) = g^* \sum_{v \in V'} \tilde{\varepsilon}_v (2^v - 2^{m(v)})$;
- $\sum_{e \in \mathcal{H}} \delta_e(\varepsilon) = 0$;
- $\sum_{e \in \mathcal{H}} |\delta_e(\varepsilon)| \le 8 r C_0 M$;
- $g^* \mid \delta_e(\varepsilon)$ for every $e \in \mathcal{H}$.

Set $d_e(\varepsilon) := d_0(e) + \delta_e(\varepsilon)$. Then:
- For $e \in \mathcal{H}^*$, $1 \le D_1 - 8 r C_0 M \le d_e(\varepsilon) \le D_2 + 8 r C_0 M = D_{\max} < |B_e^{\mathrm{main}}|$.
- For $e \in \mathcal{H} \setminus \mathcal{H}^*$, $0 \le d_e(\varepsilon) \le 16 r C_0 M < |B_e'|$.
- $\sum_{e \in \mathcal{H}} d_e(\varepsilon) = D_0(d_0)$, independent of $\varepsilon$.
- For any choice of $d_e(\varepsilon)$-subsets $S_e \subseteq B_e^{\mathrm{main}}$ ($e \in \mathcal{H}^*$) and $S_e \subseteq B_e'$ ($e \in \mathcal{H} \setminus \mathcal{H}^*$), since $g^* \mid \delta_e(\varepsilon)$,
$$\sum_{e \in \mathcal{H}} \sum_{a \in S_e} a \equiv \sum_{e \in \mathcal{H}} (d_0(e) + \delta_e(\varepsilon)) r_e \equiv \sum_{e \in \mathcal{H}} d_0(e) r_e \equiv \rho_0(d_0) \pmod{g^*},$$
**completely independent of $\varepsilon$**.

We now show that, for fixed $d_0$ and $\varepsilon$, the quotient set
$$\mathcal{Q}(d_0, \varepsilon) := \Phi_{\mathrm{other}}(\varepsilon) + \sum_{e \in \mathcal{H}^*} \Sigma_{d_e(\varepsilon)}(B_e^{\mathrm{main}})$$
(where $\Phi_{\mathrm{other}}(\varepsilon) := \sum_{e \in \mathcal{H} \setminus \mathcal{H}^*} \min \Sigma_{d_e(\varepsilon)}(B_e')$, and $\Sigma_k(B)$ denotes the sums of $k$ distinct elements of $B$) contains every integer congruent to $\rho_0(d_0) \pmod{g^*}$ in a common interval $[U(d_0), V(d_0)]$ independent of $\varepsilon$.

- *Seed progression on $E_1$:* Label $E_1 = \{e_1, \dots, e_\ell\}$. For each $i \in \{1, \dots, \ell\}$, let $X_i$ be the $d_{e_i}(\varepsilon) - 1$ smallest elements of $B_{e_i}$ and $R_i := B_{e_i} \setminus X_i$. Since $|X_i| < D_{\max}$, Lemma 6(3) guarantees $|R_i| \ge \frac{7 L}{8 r} > \frac{L}{2 r}$ and that $R_i$ lies in no arithmetic progression of common difference $> g^*$. Rescaling $R_i' := \{(a - \min(R_i))/g^* : a \in R_i\} \subseteq [0, q']$ with $q' := \lfloor (L - 1)/g^* \rfloor \le L/g^*$, we have $|R_i'| \ge \frac{L}{2r} \ge \frac{1}{2r} q'$ (and $\frac{1}{2r} q' \ge 4$), with $R_i'$ in no arithmetic progression of common difference $> 1$. By Lemma 2 with $\alpha = \frac{1}{2r}$ (which gives $m = 20 r^2$, $s = 480 r^3$, $\ell = 960 r^3 + 40 r^2$), $\sum_{i=1}^\ell R_i'$ contains an interval of at least $7 q'$ consecutive integers. Rescaling back by $g^*$ and adding $\sum_{i=1}^\ell (\sum X_i + \min R_i)$, the set $\sum_{i=1}^\ell (\sum X_i + R_i) \subseteq \sum_{i=1}^\ell \Sigma_{d_{e_i}(\varepsilon)}(B_{e_i})$ contains a step-$g^*$ progression $[A_{\mathrm{seed}}(\varepsilon), B_{\mathrm{seed}}(\varepsilon)] \cap (\rho_{\mathrm{seed}} + g^*\mathbb{Z})$ with
  $$B_{\mathrm{seed}}(\varepsilon) - A_{\mathrm{seed}}(\varepsilon) \ge g^*(7 q' - 1) \ge 7 g^*\!\left(\frac{L}{g^*} - 1\right) - g^* = 7 L - 8 g^* > 5 L > L$$
  and
  $$\sum_{i=1}^\ell \min \Sigma_{d_{e_i}(\varepsilon)}(B_{e_i}) \le A_{\mathrm{seed}}(\varepsilon) \le B_{\mathrm{seed}}(\varepsilon) \le \sum_{i=1}^\ell \min \Sigma_{d_{e_i}(\varepsilon)}(B_{e_i}) + \ell L.$$
- *Swapping across $E_2$:* Let $S^{\min}(\varepsilon) := \sum_{e \in E_2} \min \Sigma_{d_e(\varepsilon)}(B_e^{\mathrm{main}})$ and $S^{\max}(\varepsilon) := \sum_{e \in E_2} \max \Sigma_{d_e(\varepsilon)}(B_e^{\mathrm{main}})$. Starting from the tuple of smallest $d_e(\varepsilon)$-subsets of $B_e^{\mathrm{main}}$ ($e \in E_2$) and successively shifting one chosen element in one $B_e^{\mathrm{main}}$ to the next larger element of $B_e^{\mathrm{main}}$ until reaching the largest $d_e(\varepsilon)$-subsets yields a finite sequence of sums $S^{\min}(\varepsilon) = \sigma_0 < \sigma_1 < \dots < \sigma_K = S^{\max}(\varepsilon)$ in $\sum_{e \in E_2} \Sigma_{d_e(\varepsilon)}(B_e^{\mathrm{main}})$ such that $0 < \sigma_{t+1} - \sigma_t < L$ and $g^* \mid (\sigma_{t+1} - \sigma_t)$ for every $t$. Because $B_{\mathrm{seed}}(\varepsilon) - A_{\mathrm{seed}}(\varepsilon) > L > \sigma_{t+1} - \sigma_t$, the translates $[A_{\mathrm{seed}}(\varepsilon) + \sigma_t,\ B_{\mathrm{seed}}(\varepsilon) + \sigma_t] \cap (\rho_{\mathrm{seed}} + \sigma_0 + g^*\mathbb{Z})$ overlap consecutively and cover every integer congruent to $\rho_{\mathrm{seed}} + \sigma_0 \pmod{g^*}$ in $[A_{\mathrm{seed}}(\varepsilon) + S^{\min}(\varepsilon),\ B_{\mathrm{seed}}(\varepsilon) + S^{\max}(\varepsilon)]$.
- *Uniform endpoints independent of $\varepsilon$:* Adding $\Phi_{\mathrm{other}}(\varepsilon)$, $\mathcal{Q}(d_0, \varepsilon)$ covers every integer congruent to $\rho_0(d_0) \pmod{g^*}$ in $[U(d_0, \varepsilon), V(d_0, \varepsilon)]$, where
  $$U(d_0, \varepsilon) := \Phi_{\mathrm{other}}(\varepsilon) + A_{\mathrm{seed}}(\varepsilon) + S^{\min}(\varepsilon), \qquad V(d_0, \varepsilon) := \Phi_{\mathrm{other}}(\varepsilon) + B_{\mathrm{seed}}(\varepsilon) + S^{\max}(\varepsilon).$$
  Define the $\varepsilon = 0$ baseline endpoints
  $$U_{\mathrm{base}}(d_0) := \Phi_{\mathrm{other}}(0) + \sum_{e \in \mathcal{H}^*} \min \Sigma_{d_0}(B_e^{\mathrm{main}}), \quad V_{\mathrm{base}}(d_0) := \Phi_{\mathrm{other}}(0) + \sum_{e \in E_1} \min \Sigma_{d_0}(B_e) + \sum_{e \in E_2} \max \Sigma_{d_0}(B_e^{\mathrm{main}}).$$
  Changing each count $d_0(e)$ by $\delta_e(\varepsilon)$ shifts $\min \Sigma_{d_e}(\cdot)$ or $\max \Sigma_{d_e}(\cdot)$ by at most $|\delta_e(\varepsilon)| \cdot 2 L$ (as all elements lie in $[L, 2L)$). Putting $\Delta_{\mathrm{var}} := (16 r C_0 M + \ell) L \ge (2 \sum_{e \in \mathcal{H}} |\delta_e(\varepsilon)| + \ell) L$, we obtain for every $\varepsilon$:
  $$U(d_0, \varepsilon) \le U(d_0) := U_{\mathrm{base}}(d_0) + \Delta_{\mathrm{var}}, \qquad V(d_0, \varepsilon) \ge V(d_0) := V_{\mathrm{base}}(d_0) - \Delta_{\mathrm{var}}.$$
  Thus $\mathcal{Q}(d_0, \varepsilon)$ contains $[U(d_0), V(d_0)] \cap (\rho_0(d_0) + g^*\mathbb{Z})$ for every $\varepsilon = g^* \tilde{\varepsilon}$.

**Step 4 (Combining quotient, remainder, and reserved elements for fixed $d_0$).** Set $R_0(d_0) := R_{\mathrm{base}}(d_0) + g^* a_0$ and $R_1(d_0) := R_{\mathrm{base}}(d_0) + g^* b_0$. By Lemma 5, as $\tilde{\varepsilon}$ varies over $\{0, \dots, C_0\}^{V'}$, the remainder sum $R_{\mathrm{base}}(d_0) + \sum_{e \in \mathcal{H}} \delta_e(\varepsilon) w(e)$ hits every integer in $[R_0(d_0), R_1(d_0)]$ congruent to $R_{\mathrm{base}}(d_0) \pmod{g^* g}$, and the span is
$$R_1(d_0) - R_0(d_0) = g^* (b_0 - a_0) \ge 4 r g^* W 2^M > g^* W 2^M.$$
Take any integer $Y$ satisfying
$$Y \equiv D_0(d_0) + W R_{\mathrm{base}}(d_0) \pmod{g^* g W}$$
and
$$D_0(d_0) + W\bigl(U(d_0) W 2^M + R_0(d_0) + g^* W 2^M\bigr) \le Y \le D_0(d_0) + W\bigl(V(d_0) W 2^M + R_0(d_0)\bigr).$$
Write $Y - D_0(d_0) = W N'$, where $N' \equiv R_{\mathrm{base}}(d_0) \pmod{g^* g}$. Since $Q \cdot W 2^M$ steps by $g^* W 2^M$ as $Q$ runs over $\rho_0(d_0) + g^*\mathbb{Z}$, there is a unique integer $Q^* \equiv \rho_0(d_0) \pmod{g^*}$ such that
$$R^* := N' - Q^* W 2^M \in \bigl[R_0(d_0),\ R_0(d_0) + g^* W 2^M\bigr).$$
From the bounds on $Y$, we have $U(d_0) W 2^M < N' - R^* = Q^* W 2^M \le V(d_0) W 2^M$, so $Q^* \in [U(d_0), V(d_0)]$. Also $R^* \in [R_0(d_0), R_1(d_0)]$, and since $g^* g \mid W$, we have $R^* = N' - Q^* W 2^M \equiv N' \equiv R_{\mathrm{base}}(d_0) \pmod{g^* g}$. Hence there exists $\tilde{\varepsilon} \in \{0, \dots, C_0\}^{V'}$ producing remainder sum $R^*$, and for that $\varepsilon = g^* \tilde{\varepsilon}$ there exist subsets $S_e \subseteq B_e^{\mathrm{main}}$ ($e \in \mathcal{H}^*$) and $S_e \subseteq B_e'$ ($e \in \mathcal{H} \setminus \mathcal{H}^*$) of sizes $d_e(\varepsilon)$ with total multiplier sum $Q^*$. Summing the corresponding distinct elements $x(a, e) \in C_{c^*}$ gives
$$\sum_{e \in \mathcal{H}} \sum_{a \in S_e} x(a, e) = D_0(d_0) + W\bigl(Q^* W 2^M + R^*\bigr) = D_0(d_0) + W N' = Y.$$

Now consider the $g^* g W - 1$ reserved elements $x_i^* := x(a_i^*, e^*) \in C_{c^*}$, which are disjoint from all elements used above (since $a_i^* \notin B_{e^*}^{\mathrm{main}}$). Put $P_h := \sum_{i=1}^h x_i^*$ for $0 \le h < g^* g W$. Because $g^* g W \mid W^2$, every reserved element satisfies
$$x_i^* = 1 + W^2 a_i^* 2^M + W w(e^*) \equiv u := 1 + W w(e^*) \pmod{g^* g W}.$$
Every prime dividing $g^* g W$ divides $W$ (since $g^* g \mid W$), while $u \equiv 1 \pmod{W}$, so $\gcd(u, g^* g W) = 1$. Therefore $P_h \equiv h u \pmod{g^* g W}$ runs through a complete residue system modulo $g^* g W$ as $h$ varies over $\{0, \dots, g^* g W - 1\}$. It follows that $\Sigma(C_{c^*})$ contains every integer in the interval
$$I(d_0) := \Bigl[\, D_0(d_0) + W\bigl(U(d_0) W 2^M + R_0(d_0) + g^* W 2^M\bigr) + P_{g^* g W - 1},\quad D_0(d_0) + W\bigl(V(d_0) W 2^M + R_0(d_0)\bigr) \,\Bigr] \cap \mathbb{Z}.$$

**Step 5 (Overlap across $d_0 \in [D_1, D_2]$ and global endpoints).** For each $e \in E_2$, write $B_e^{\mathrm{main}} = \{b_1 < \dots < b_{s_e}\}$. For every $j \in \{1, \dots, d_0\}$, $b_{s_e - d_0 + j} - b_j \ge (s_e - d_0) g^* \ge |B_e^{\mathrm{main}}| - D_{\max} \ge \frac{L}{2r}$, so
$$V_{\mathrm{base}}(d_0) - U_{\mathrm{base}}(d_0) = \sum_{e \in E_2} \bigl(\max \Sigma_{d_0}(B_e^{\mathrm{main}}) - \min \Sigma_{d_0}(B_e^{\mathrm{main}})\bigr) \ge |E_2| d_0 \frac{L}{2r} \ge \frac{M D_1}{8 r^3} L = \frac{125}{2} r C_0 M^2 L.$$
When $d_0$ increases to $d_0 + 1$:
- $U(d_0 + 1) - U(d_0) = U_{\mathrm{base}}(d_0 + 1) - U_{\mathrm{base}}(d_0) \le |\mathcal{H}^*| \cdot 2 L \le 4 M L$;
- $D_0(d_0 + 1) - D_0(d_0) = |\mathcal{H}^*| \le 2 M$;
- $R_0(d_0 + 1) - R_0(d_0) = \sum_{e \in \mathcal{H}^*} w(e) < 2 M \cdot 2^M$, so $W(R_0(d_0 + 1) - R_0(d_0)) / (W^2 2^M) \le 2 M$;
- $P_{g^* g W - 1} < W^2 \cdot (2 L W^2 2^M) < 3 W^2 L \cdot W^2 2^M$.

Dividing the gap between the right endpoint of $I(d_0)$ and the left endpoint of $I(d_0 + 1)$ by $W^2 2^M$, we obtain
$$\begin{aligned}
&\frac{\max I(d_0) - \min I(d_0 + 1)}{W^2 2^M} \\
&\quad \ge V(d_0) - U(d_0 + 1) - (3 W^2 L + 2 M + 2 r + 1) \\
&\quad \ge \frac{125}{2} r C_0 M^2 L - (32 r C_0 M + 2 \ell + 4 M) L - (3 W^2 + 2 M + 2 r + 1) L > 0,
\end{aligned}$$
where the last inequality uses $W \le M$, $W < C_0$, and $\ell < M$ (all immediate from $M \ge M_0(r) = 4 r^2 \ell + 2 T + W$). Since $\min I(d_0)$ and $\max I(d_0)$ are strictly increasing in $d_0$, we have $\min I(d_0) < \min I(d_0 + 1) < \max I(d_0) < \max I(d_0 + 1)$ for every $d_0 \in [D_1, D_2 - 1]$; thus every $I(d_0)$ ($d_0 \in [D_1, D_2]$) is nonempty and consecutive intervals overlap, so $\bigcup_{d_0 = D_1}^{D_2} I(d_0)$ is a single contiguous interval of integers containing $[\min I(D_1), \max I(D_2)] \cap \mathbb{Z}$.

Finally, we bound the two outer endpoints:
- At $d_0 = D_1$: since $8 r C_0 M \le D_1$, $U_{\mathrm{base}}(D_1) \le |\mathcal{H}| \cdot D_1 \cdot 2 L \le 4 M D_1 L$, $\Delta_{\mathrm{var}} \le M D_1 L$, $R_0(D_1)/(W 2^M) \le (2 M D_1 + 2 r C_0)/W \le M D_1 L$, $P_{g^* g W - 1}/(W^2 2^M) \le 3 W^2 L \le M D_1 L$, and $D_0(D_1)/(W^2 2^M) + g^* \le 2 M D_1 + 2 r \le M D_1 L$. Summing gives $\min I(D_1) \le 8 M D_1 L W^2 2^M$.
- At $d_0 = D_2 = 400 r^2 D_1$: since $D_0(D_2), R_0(D_2) \ge 0$,
$$\frac{\max I(D_2)}{W^2 2^M} \ge V(D_2) \ge |E_2| D_2 L - \Delta_{\mathrm{var}} \ge \frac{M}{4 r^2} (400 r^2 D_1) L - M D_1 L = 99 M D_1 L.$$

Hence $\Sigma(C_{c^*}) \supseteq I_M^{\mathrm{target}} = [8 M D_1 L W^2 2^M,\ 99 M D_1 L W^2 2^M] \cap \mathbb{Z}$, completing the proof of Theorem 1. $\blacksquare$

### Proof of Theorem 2 and Corollary 3
By Theorem 1(1), for every $M \ge M_0(r)$,
$$\max E_M^{(r)} < 2 L_M W^2 2^M < 2 L_{M+1} W^2 2^M = L_{M+1} W^2 2^{M+1} < \min E_{M+1}^{(r)}$$
because $L_M = c_L(r) M$ is strictly increasing in $M$. Hence the blocks $E_M^{(r)}$ lie in strictly increasing, pairwise disjoint intervals, so $A_r = \bigcup_{M \ge M_0(r)} E_M^{(r)}$ has strictly distinct elements.

For consecutive target intervals $I_M^{\mathrm{target}} = [L_M^{\mathrm{cov}}, R_M^{\mathrm{cov}}]$, note that $D_1(M) \propto M$ and $L_M \propto M$, so $L_M^{\mathrm{cov}} = \kappa_r M^3 2^M$ and $R_M^{\mathrm{cov}} = \frac{99}{8} L_M^{\mathrm{cov}}$. Since $M \ge M_0(r) > 1000$,
$$\frac{L_{M+1}^{\mathrm{cov}}}{L_M^{\mathrm{cov}}} = 2\left(1 + \frac{1}{M}\right)^3 < 3 < \frac{99}{8} = \frac{R_M^{\mathrm{cov}}}{L_M^{\mathrm{cov}}},$$
so $L_{M+1}^{\mathrm{cov}} < R_M^{\mathrm{cov}}$ for every $M \ge M_0(r)$. Consequently,
$$\bigcup_{M = M_0(r)}^\infty I_M^{\mathrm{target}} = [N_0(r), \infty) \cap \mathbb{Z}.$$
Given any $r$-coloring of $A_r$ and any integer $N \ge N_0(r)$, choose $M \ge M_0(r)$ with $N \in I_M^{\mathrm{target}}$; restricting the coloring to $E_M^{(r)}$ and applying Theorem 1(2) yields a color $c^*$ with $N \in \Sigma(C_{c^*} \cap E_M^{(r)})$. This proves Theorem 2(1).

For the counting function, every element of $E_M^{(r)}$ exceeds $L_M W^2 2^M > 2^M$, so $E_M^{(r)} \cap [1, N] = \emptyset$ whenever $M \ge \log_2 N$. Hence for all $N \ge 2$,
$$|A_r \cap [1, N]| \le \sum_{M = M_0(r)}^{\lfloor \log_2 N \rfloor} L_M \binom{M}{r} \le \frac{c_L(r)}{r!} \sum_{M = 1}^{\lfloor \log_2 N \rfloor} M^{r+1} \le \frac{c_L(r)}{r!} (\log_2 N)^{r+2},$$
proving Theorem 2(2).

Finally, for Corollary 3, given $N \ge N_0(r)$, pick the unique $M \ge M_0(r)$ with $L_M^{\mathrm{cov}} \le N < L_{M+1}^{\mathrm{cov}}$. Since $L_{M+1}^{\mathrm{cov}} < R_M^{\mathrm{cov}}$, we have $N \in I_M^{\mathrm{target}}$; and since $\max E_M^{(r)} < 2 L_M W^2 2^M < 8 M D_1(M) L_M W^2 2^M = L_M^{\mathrm{cov}} \le N$, we have $E_M^{(r)} \subset [1, N]$ and $2^M < N$, so $|E_M^{(r)}| \le \frac{c_L(r)}{r!} (\log_2 N)^{r+1}$. $\blacksquare$

---

## 5. Remarks, What Is Computational, and Limits

**Remark 1 (Sharper $\ell$ via Lev's theorem).** If one invokes Lev's theorem on intervals in sumsets (Lev 2010; stated as Lemma 2.2 in Conlon–Fox–Pham [arXiv:2104.14766, p. 10]) in place of our self-contained Lemma 2, then $\ell$ drops from $960 r^3 + 40 r^2$ to $4 r + 2$, reducing the threshold $M_0(r)$ while keeping the same asymptotic exponent $O_r((\log N)^{r+2})$.

**What is computational.** Nothing in the proofs of Theorems 1–2 or Corollary 3 relies on computation; every theorem and lemma above is proved by hand. Two separately written Python scripts (`code/verify_primary.py` and `code/verify_independent.py`) provide independent sanity checks:
- Exact integer and exact rational (`fractions.Fraction`) checks of every inequality in Lemmas 2, 5, 6 and Theorems 1–2 for $r = 2, \dots, 15$ (with exact $W$ for $r = 2, 3$), plus direct summation checks of the counting bound.
- Exhaustive verification of Lemma 3 over all $1024$ $2$-colorings of $K_5^{(2)}$ (finding $\max \min_c \alpha(G_c) = 2 \le 5$), adversarial/random checks for $r = 2, 3, 4$, explicit double-counting collision witness reconstruction, and negative controls showing that $(r-1)$-uniform hypergraphs and $(r+1)$-colorings of $r$-uniform hypergraphs have unbounded $\min_c \alpha(G_c)$.
- Direct verification of Kneser's theorem on composite $\mathbb{Z}_b$ (with a negative control showing naive Cauchy–Davenport fails in $\mathbb{Z}_{12}$), exact bitset DP checks of Lemmas 2 and 5 (with negative controls), iterative coset extraction tests under random deletions, blind DP verification on a miniature $48$-element block $E_3^{(2)}$ (finding a contiguous union run of $\ge 3231$ consecutive integers under every tested coloring, vs. run $1$ without the $+1$ guard), and end-to-end constructive reconstruction of $250$ exact monochromatic subset-sum targets in scaled blocks $E_M^{(2)}$ and $E_M^{(3)}$.

**Limits and open questions.**
1. For $r = 2$, our counting bound $O((\log N)^4)$ is one logarithm larger than Burr and Erdős's $O((\log N)^3)$ construction (though our sets additionally satisfy single-block $2$-Ramsey covering).
2. For general $r \ge 2$, our exponent $r + 2$ grows linearly with $r$, whereas the probabilistic construction of Conlon–Fox–Pham achieves the optimal $O(r (\log N)^2)$. Constructing an explicit $r$-Ramsey complete set with $|A_r \cap [1, N]| = O_r((\log N)^2)$ (or even $(\log N)^{O(1)}$ with exponent independent of $r$) remains open.
3. Our constant $c_L(r)$ grows doubly exponentially in $r^2$ via $W = \operatorname{lcm}(1, \dots, 2r) \cdot \operatorname{lcm}(1, \dots, 2^{r^2+r-1} - 1)$. Improving the hypergraph independence bound $\alpha(G_{c^*}) \le r^2 + r - 1$ toward the empirically observed value $r$ would shrink $T$ from $O(r^2)$ to $O(r)$, reducing $W$ accordingly.

## References (Opened Primary Sources)
- D. Conlon, J. Fox, and H. T. Pham, *Subset sums, completeness and colorings*, [arXiv:2104.14766v1](https://arxiv.org/abs/2104.14766) (2021). (Also source for our citations of Burr–Erdős 1985 [9], Graham 1964 [26], Lev 2010 [30], and Spencer 1981 [37].)
- M. DeVos, *A short proof of Kneser's addition theorem for abelian groups*, [arXiv:1303.3539v1](https://arxiv.org/abs/1303.3539) (2013).
