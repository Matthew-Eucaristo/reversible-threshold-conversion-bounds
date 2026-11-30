# Universal Lower Bounds and Tree Characterizations for Minimum Conversion Sets of $f$-Reversible Processes

Analytical resolution of the open question in Section 6 of **Volker Turau**, *Minimum Conversion Sets of $f$-reversible Processes on Paths* ([arXiv:2611.37577](https://arxiv.org/abs/2611.37577), November 30, 2026):

> *"It is an open question, whether the results hold for trees in which all nodes have threshold $1$ or $2$."*

## Main Results

1. **Theorem 1 (Universal Weighted Lower Bound — all graphs, all positive thresholds):**
   For every finite simple graph $G = (V, E)$ on $n$ vertices and every threshold function $f: V \to \mathbb{Z}_{\ge 1}$, every conversion set $S \subseteq V$ of the $f$-reversible process satisfies

```math
\sum_{v \in S} \min(f(v),\; \deg_G(v) + 1) \ge n.
```

   The proof uses a 5-line asymmetric Goles–Olivos Lyapunov functional $L_0(x, y)$ that is monotonically non-decreasing along every trajectory with $L_0(\mathbf{1}, \mathbf{1}) = -n$ and $L_0(c_0, c_1) \ge -\sum_{v \in O_0} f(v)$.

   - **Corollary 1 (Settles Turau's Open Question on Theorem 1 in full generality):** If $f(v) \le k$ for all $v \in V$, then $r_f(G) \ge \lceil n/k \rceil$. In particular, for **every** graph $G$ (hence every tree $T$) with $f: V \to \{1, 2\}$,

```math
r_f(G) \ge \max(\lceil n/2 \rceil,\; |f^{-1}(1)|) \ge \lceil n/2 \rceil.
```

   - **Corollary 2 (Equality Rigidity):** Whenever $\sum_{v \in S} f(v) = n$ (e.g., $n$ even, $f \in \{1, 2\}$, $|S| = n/2$), the trajectory satisfies even- and odd-step monotonicity $c_{t-1}(v) \le c_{t+1}(v)$ for all $v \in V, t \ge 1$, and exact threshold balance $S(c_0, v) = f(v)$ for every $v \in O_1$.

2. **Theorem 2 (Exact Characterization & Linear-Time Counting of $r_f(T) = n$ on Trees):**
   For any tree $T$ on $n \ge 2$ vertices and $f: V(T) \to \{1, 2\}$, we have $r_f(T) = n$ if and only if:
   - **(No A):** every vertex $v$ with $f(v) = 2$ and $\deg_T(v) \ge 2$ has at least one neighbour in $f^{-1}(1)$; and
   - **(No B):** every connected component of $T[f^{-1}(1)]$ contains an interior $1$-vertex $x$ with $N_T(x) \subseteq f^{-1}(1)$.

   This generalizes Turau's Theorems 2 and 3 from paths $P_n$ to all trees, yields an $O(n)$ 5-state bottom-up tree DP for counting $|\{f \in \{1, 2\}^{V(T)} : r_f(T) = n\}|$, and is sharp to trees (**Proposition 1**: fails on $C_3$ and on a 7-vertex unicyclic graph).

3. **Theorem 3 (Tightness & Star Obstruction for $r_f(T) = \lceil n/2 \rceil$):**
   - Corona trees $T_0 \circ K_1$ ($n = 2m$) and subdivided stars $S_{k,2}$ ($n = 2k + 1$) attain $r_f(T) = \lceil n/2 \rceil$.
   - Conversely, every star $S_n$ ($n \ge 4$) satisfies $r_f(S_n) \ge n - 2$ for all $f: V(S_n) \to \{1, 2\}$, with equality iff $f(c) = 2$ and exactly one leaf has threshold $1$. Thus $\lceil n/2 \rceil$ is **not** attained by every tree (for $n \ge 6$, $\min_{f \in \{1,2\}^V} r_f(S_n) = n - 2 > \lceil n/2 \rceil$).

## Remaining Open Questions

- Complete structural characterization of all pairs $(T, f)$ with $f: V(T) \to \{1, 2\}$ achieving $r_f(T) = \lceil n/2 \rceil$ on arbitrary trees (generalizing Turau's Theorems 5 and 6 for paths).
- Computational complexity of deciding $r_f(T) \le k$ on trees with $f \in \{1, 2\}$.

## Verification

```bash
python3 -W error verify.py
python3 -W error -m unittest -v test_verify.py
```

- `proof.tex`: complete self-contained LaTeX proof of Theorems 1–3, Corollaries 1–2, and Proposition 1.
- `verify.py` / `test_verify.py`: exact verifier checking Theorem 1 & Lyapunov monotonicity/rigidity on thousands of converging trajectories, Theorem 2 & the 5-state $O(n)$ tree DP against brute force, Proposition 1, and Theorem 3 (exhaustive over all $2^n$ threshold functions on $S_4, S_5, S_6, S_7$).
