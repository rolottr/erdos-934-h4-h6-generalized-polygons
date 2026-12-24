# Erdős Problem #934: Improved Lower Bounds for $h_4(\Delta)$ and $h_6(\Delta)$ via Same-Line Anti-Flag Apex Surgery on Generalized Polygons

**Claim scope:** `PARTIAL` — Erdős Problem #934 remains **open** in general (determining $h_t(\Delta)$ for $t \ge 3$). This repository proves an elementary, unified infinite-family lower bound for **both** $h_4(\Delta)$ and $h_6(\Delta)$ whenever $\Delta - 1 = q \ge 2$ is a prime power, strictly beating the classical generalized-polygon incidence graphs ($W(q)$, $H(q)$) and their 1-edge subdivisions for every prime power $q \ge 3$, and provides dual independent computational verification (stdlib-only Python and portable C++17) with sharp negative controls.

---

## 1. Problem Background and Prior Work

For positive integers $t, \Delta$, the Erdős–Nešetřil parameter $h_t(\Delta)$ is the smallest integer such that every simple graph $G$ of maximum degree at most $\Delta$ with $h_t(\Delta)$ edges contains two edges whose endpoints are at graph distance at least $t$ (equivalently, $h_t(\Delta) - 1$ is the maximum number of edges in a simple graph of maximum degree $\Delta$ whose line graph $L(G)$ has diameter at most $t$, i.e., every pair of edges $e, f \in E(G)$ satisfies $\min_{u \in e, v \in f} d_G(u, v) \le t - 1$).

- **Cambie, Cames van Batenburg, Davies, Kang (CCJK22, `arXiv:2103.11898`):** Proved $h_t(\Delta) \le \frac{3}{2}\Delta^t + 1$ for all $t, \Delta$, and noted that the bipartite point–line incidence graphs of the symplectic generalized quadrangle $W(q)$ ($t=4$) and split Cayley generalized hexagon $H(q)$ ($t=6$) give:
  - $h_4(\Delta) \ge \Delta^4 - 2\Delta^3 + 2\Delta^2 + 1$ (and $+2$ via subdividing one edge),
  - $h_6(\Delta) \ge \Delta^6 - 4\Delta^5 + 7\Delta^4 - 6\Delta^3 + 3\Delta^2 + 1$ (and $+2$ via subdividing one edge),
  for every prime power $q = \Delta - 1$.
- **KMP26 (`arXiv:2607.02698`):** Disproved the $t=3$ conjecture $\limsup h_3(\Delta)/\Delta^3 \le 1$, noting that $t \ge 4$ remains wide open.
- **Prior computational/constructive results for small cases and $t=3$:**
  - `Asaka-Astronage/erdos-934-786` established exact $h_4(3) = 47$ (matching our $q = 2$ instance with $46$ edges).
  - `josepho-erdos/erdos-934-h3` (EPAD `89xnh8`) introduced anti-flag apex surgery on projective planes $PG(2, q)$ ($t = 3$), obtaining $h_3(\Delta) \ge \Delta^3 - \Delta^2 + \Delta + \lfloor \Delta/2 \rfloor + 1$.

---

## 2. Main Theorem (Unified for $t = 4$ and $t = 6$)

**Theorem.** Let $m \in \{4, 6\}$, let $\mathcal{Q} = (\mathcal{P}, \mathcal{L}, I)$ be any finite generalized $m$-gon of order $(q, q)$ with $q \ge 2$ and $\Delta = q + 1$, and let $B$ be its $\Delta$-regular bipartite point–line incidence graph (girth $2m$, diameter $m$). Fix any line $\ell^* \in \mathcal{L}$, set $k = \lfloor \Delta/2 \rfloor$, choose $k$ distinct points $p_1, \dots, p_k \in \ell^*$, and for each $i \in \{1, \dots, k\}$ choose a line $L_i \ni p_i$ with $L_i \ne \ell^*$. Let $G$ be the simple graph obtained from $B$ by deleting the $k$ edges $F = \{p_1 L_1, \dots, p_k L_k\}$ and adding a single new apex vertex $X$ adjacent to all $2k$ vertices in $S = \{p_1, \dots, p_k, L_1, \dots, L_k\}$. Then:

1. $\Delta(G) = \Delta$ and $|E(G)| = |E(B)| + \lfloor \Delta/2 \rfloor$.
2. Every pair of edges $e, f \in E(G)$ satisfies $\min_{u \in e, v \in f} d_G(u, v) \le m - 1$, i.e., $\operatorname{diam}(L(G)) \le m$.

**Corollary.** For every prime power $q \ge 2$ and $\Delta = q + 1$:
- **($t = 4$, via $W(q) = GQ(q, q)$):**
  $$h_4(\Delta) \ge \Delta^4 - 2\Delta^3 + 2\Delta^2 + \lfloor \Delta/2 \rfloor + 1.$$
- **($t = 6$, via $H(q) = GH(q, q)$):**
  $$h_6(\Delta) \ge \Delta^6 - 4\Delta^5 + 7\Delta^4 - 6\Delta^3 + 3\Delta^2 + \lfloor \Delta/2 \rfloor + 1.$$

Both bounds strictly improve the 1-edge subdivision of $W(q)$ and $H(q)$ by $+\lfloor \Delta/2 \rfloor - 1 \ge 1$ for every prime power $q \ge 3$ ($\Delta \ge 4$).

---

## 3. Verified Explicit Instances & Comparison Table

### $t = 4$ (Symplectic Generalized Quadrangles $W(q)$)

| $q$ | $\Delta$ | $k = \lfloor \Delta/2 \rfloor$ | $\|V(G)\|$ | Base $W(q)$ $\|E\|$ | 1-Edge Subdiv. $\|E\|$ | **Same-Line Apex $\|E\|$** | **New $h_4(\Delta)$ Lower Bound** | Far-Flag Neg. Ctrl `max_ep_dist` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | 3 | 1 | 31 | 45 | 46 | **46** | $h_4(3) \ge 47$ (tight) | — ($k=1$) |
| 3 | 4 | 2 | 81 | 160 | 161 | **162** | **$h_4(4) \ge 163$** | 4 (rejected) |
| 4 | 5 | 2 | 171 | 425 | 426 | **427** | **$h_4(5) \ge 428$** | 4 (rejected) |
| 5 | 6 | 3 | 313 | 936 | 937 | **939** | **$h_4(6) \ge 940$** | 4 (rejected) |
| 7 | 8 | 4 | 801 | 3200 | 3201 | **3204** | **$h_4(8) \ge 3205$** | 4 (rejected) |

### $t = 6$ (Split Cayley Generalized Hexagons $H(q)$)

| $q$ | $\Delta$ | $k = \lfloor \Delta/2 \rfloor$ | $\|V(G)\|$ | Base $H(q)$ $\|E\|$ | 1-Edge Subdiv. $\|E\|$ | **Same-Line Apex $\|E\|$** | **New $h_6(\Delta)$ Lower Bound** | Far-Flag Neg. Ctrl `max_ep_dist` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | 3 | 1 | 127 | 189 | 190 | **190** | $h_6(3) \ge 191$ | — ($k=1$) |
| 3 | 4 | 2 | 729 | 1456 | 1457 | **1458** | **$h_6(4) \ge 1459$** | 6 (rejected) |
| 4 | 5 | 2 | 2731 | 6825 | 6826 | **6827** | **$h_6(5) \ge 6828$** | 6 (rejected) |

---

## 4. Complete Self-Contained Proof

### Basic properties
Because $B$ has girth $2m \ge 8$ (no 4-cycles or 6-cycles), the lines $L_1, \dots, L_k$ are pairwise distinct: if $L_i = L_j$ for $i \ne j$, then $p_i - \ell^* - p_j - L_i - p_i$ would be a 4-cycle. For the same reason, $p_i \notin L_j$ whenever $i \ne j$, and $F = \{p_1 L_1, \dots, p_k L_k\}$ is a matching of size $k = \lfloor \Delta/2 \rfloor \le q < q + 1$.
- Every vertex in $S = \{p_1, \dots, p_k, L_1, \dots, L_k\}$ loses 1 incident edge ($p_i L_i$) and gains 1 incident edge to $X$, keeping degree $\Delta$.
- $\deg_G(X) = 2k = 2\lfloor \Delta/2 \rfloor \le \Delta$.
- All other vertices retain degree $\Delta$, and $|E(G)| = |E(B)| - k + 2k = |E(B)| + \lfloor \Delta/2 \rfloor$.
- Every edge $p_i \ell^*$ survives in $G$ because $L_i \ne \ell^*$.

We recall a standard fact: **in a graph of girth $> L$, every closed walk of length $L \ge 1$ must contain a consecutive backtrack $x - y - x$** (including across the wrap-around). Indeed, the edges traversed by the walk form a subgraph with at most $L$ edges, hence a forest; any non-empty closed walk in a forest must enter and immediately leave a vertex of maximum depth in its tree along the same edge.

Now let $e, f \in E(G)$ be any two edges. We prove $\min_{u \in e, v \in f} d_G(u, v) \le m - 1$.

### Case 1: Both $e$ and $f$ are incident to $X$
Then $e$ and $f$ share $X$, so $\min d_G = 0 \le m - 1$.

### Case 2: Exactly one edge is incident to $X$
Suppose $e = (X, s)$ with $s \in S$, and $f = (b, B_0) \in E(B) \setminus F$ ($b \in \mathcal{P}$, $B_0 \in \mathcal{L}$).
- If $s = p_i \in \mathcal{P}$, let $P$ be the shortest path in $B$ from $p_i$ to the line $B_0$. Since $B$ is bipartite of diameter $m$, $P$ has odd length $\le m - 1$. If $P$ avoids $F$, then $d_G(p_i, B_0) \le m - 1$. Otherwise, let $e_j \in F$ be the **last** deleted edge along $P$ (closest to $B_0$), and let $v \in \{p_j, L_j\} \subseteq S$ be the endpoint of $e_j$ closer to $B_0$. The suffix of $P$ from $v$ to $B_0$ survives in $G$ and has length at most $(m - 1) - 1 = m - 2$, so $X - v \leadsto B_0$ is a path in $G$ of length at most $1 + (m - 2) = m - 1$.
- If $s = L_i \in \mathcal{L}$, the identical argument applied to the shortest path in $B$ from $L_i$ to the point $b$ gives $d_G(\{X, L_i\}, b) \le m - 1$.

### Case 3: Both $e = (a, A)$ and $f = (b, B_0)$ lie in $E(B) \setminus F$
Here $a, b \in \mathcal{P}$ and $A, B_0 \in \mathcal{L}$. Let $P_1$ be a shortest path in $B$ from $a$ to $B_0$, and $P_2$ a shortest path in $B$ from $b$ to $A$. Both have odd length $\le m - 1$. If either $P_1$ or $P_2$ avoids $F$, then $d_G(a, B_0) \le m - 1$ or $d_G(b, A) \le m - 1$ and we are done.

Suppose **both** $P_1$ and $P_2$ intersect $F$. Along $P_1 = (v_0, v_1, \dots, v_{L_1})$ ($v_0 = a, v_{L_1} = B_0, L_1 \le m - 1$), let $r_1$ be the first index with $(v_{r_1}, v_{r_1+1}) \in F$ and $s_1$ the last index with $(v_{s_1}, v_{s_1+1}) \in F$. Set $u_1 = v_{r_1} \in S$, $w_1 = v_{s_1+1} \in S$, $d_1 = r_1$, and $d'_1 = L_1 - (s_1 + 1)$. Then $a \leadsto u_1$ and $w_1 \leadsto B_0$ survive in $G$, and
$$d_1 + d'_1 = L_1 - 1 - (s_1 - r_1) \le m - 2.$$
Define $u_2, w_2 \in S$ and $d_2, d'_2$ analogously along $P_2$ (from $b$ to $A$), so $d_2 + d'_2 \le m - 2$.

Via the apex $X$, $G$ contains the two walks:
$$a \leadsto u_1 - X - u_2 \leadsto b \quad (\text{length } d_1 + d_2 + 2), \qquad B_0 \leadsto w_1 - X - w_2 \leadsto A \quad (\text{length } d'_1 + d'_2 + 2).$$
Their combined length is
$$(d_1 + d_2 + 2) + (d'_1 + d'_2 + 2) = (d_1 + d'_1) + (d_2 + d'_2) + 4 \le 2(m - 2) + 4 = 2m.$$
If this sum is at most $2m - 1$, then one of the two walks has length at most $m - 1$, and we are done.

Thus we may assume equality throughout: $L_1 = L_2 = m - 1$, $r_1 = s_1$, $r_2 = s_2$ (so each of $P_1, P_2$ contains **exactly one** deleted edge: say $p_i L_i$ on $P_1$ and $p_r L_r$ on $P_2$), and
$$d_1 + d_2 = m - 2, \qquad d'_1 + d'_2 = m - 2.$$
Because $B$ is bipartite and $a, b$ are points, the parity of $d_1$ determines the orientation in which $P_1$ traverses $p_i L_i$ (even $d_1$: $p_i$ first, $L_i$ second; odd $d_1$: $L_i$ first, $p_i$ second), and likewise for $d_2$ on $P_2$.

- **Boundary cases $(d_1, d_2) \in \{(0, m-2), (m-2, 0)\}$:**
  - If $d_1 = 0$ and $d'_2 = 0$, then $a = p_i$ and $A = L_r$. Since $(a, A) \in E(B) \setminus F$, $i = r$ is impossible (as $p_i L_i \in F$) and $i \ne r$ is impossible (as $p_i \notin L_r$).
  - Symmetrically, $d'_1 = 0$ and $d_2 = 0$ yields $b = p_r \in B_0 = L_i$, impossible.

- **Case $(d_1, d_2) = (1, m-3)$ (covers $(1, 1)$ for $m = 4$ and $(1, 3)$ for $m = 6$; $(3, 1)$ is symmetric by swapping $e \leftrightarrow f$):**
  Here $d_1 = 1$ gives $a \in L_i \setminus \{p_i\}$, and $d'_2 = 1$ gives $p_r \in A$ with $A \ne L_r$. Consider the closed walk of length 6 (or 4 if $i = r$) in $B$:
  $$W_6 = (a, L_i, p_i, \ell^*, p_r, A, a) \qquad (\text{or } (a, L_i, p_i, A, a) \text{ if } i = r).$$
  We check there is no backtrack: $a \ne p_i$ ($P_1$ is simple); $L_i \ne \ell^*$ (construction); $A \ne L_r$ ($P_2$ is simple); $A \ne \ell^*$ (else $a \in \ell^* \cap L_i = \{p_i\}$); $A \ne L_i$ (if $i = r$ we already know $A \ne L_r$; if $i \ne r$ then $p_r \in A = L_i$ contradicts $p_r \notin L_i$); and $a \ne p_r$ (else $p_r = a \in L_i \cap \ell^* = \{p_i\}$ so $a = p_i$). Hence $W_6$ is a non-backtracking closed walk of length $\le 6$ in a graph of girth $2m \ge 8$, impossible.
  This already **completes the proof for $m = 4$**.

- **Remaining case for $m = 6$: $(d_1, d_2) = (2, 2)$:**
  Here $P_1 = (a - M_1 - p_i - L_i - v_1 - B_0)$ and $P_2 = (b - M_2 - p_r - L_r - v_2 - A)$, where $b - M_2 - p_r$ and $L_r - v_2 - A$ lie entirely in $E(B) \setminus F$. Consider the length-8 closed walk in $B$:
  $$W_8 = (a, M_1, p_i, \ell^*, p_r, L_r, v_2, A, a).$$
  Since $B$ has girth $12 > 8$, $W_8$ must contain a consecutive backtrack among its 8 triples. By simplicity of $P_1, P_2$ and $L_r \ne \ell^*$, only four triples can possibly backtrack:
  1. **$M_1 = A$:** Then $p_i \in A$, reducing $W_8$ to the closed walk $(p_i, \ell^*, p_r, L_r, v_2, A, p_i)$ of length 6 (or $(p_i, L_i, v_2, A, p_i)$ of length 4 if $i = r$). Since $v_2 \in L_r \setminus \{p_r\}$, we have $v_2 \notin \ell^*$, hence $A \ne \ell^*$ and $v_2 \ne p_i$; also $A \ne L_r$ and $p_r \ne v_2$ ($P_2$ is simple). Thus this shorter walk has no backtrack, contradicting girth 12.
  2. **$M_1 = \ell^*$:** Then $a \in \ell^*$.
     - If $a = p_r$, then $b - M_2 - p_r = a$ is a surviving path in $G$ of length $2 \le 5$, and we are done!
     - If $a \ne p_r$, then $(a, \ell^*, p_r, L_r, v_2, A, a)$ has length 6 with no backtrack (since $v_2 \notin \ell^*$, so $v_2 \ne a$ and $A \ne \ell^*$), contradicting girth 12.
  3. **$i = r$:** Then $W_8$ reduces to $(a, M_1, p_i, L_i, v_2, A, a)$ of length 6. Here $M_1 \ne A$ (already excluded), $M_1 \ne L_i$ ($P_1$ simple), $L_i \ne A$ ($P_2$ simple), $a \ne p_i$, $p_i \ne v_2$. The only possible backtrack is $a = v_2$, handled next.
  4. **$a = v_2$:** Then $a = v_2 \in L_r \setminus \{p_r\}$, so $a L_r$ is the surviving edge $v_2 L_r$ of $P_2$. Combined with the surviving prefix $b - M_2 - p_r$ of $P_2$, the path
     $$a - L_r - X - p_r - M_2 - b$$
     lies entirely in $G$ and has length $5 = m - 1$, and we are done!

In every case $\min_{u \in e, v \in f} d_G(u, v) \le m - 1$, completing the proof for both $m = 4$ and $m = 6$. $\blacksquare$

---

## 5. Why the Common-Line Condition Is Sharp (Negative Control)

Both verifiers include a structural negative control (`far_flags`): instead of choosing $p_1, \dots, p_k$ on a common line $\ell^*$, choose $k$ mutually distant flags $(p_i, L_i)$ at distance $m$ in $B$. For every tested $q \ge 3$ ($W(3), W(4), W(5), W(7)$ and $H(3), H(4)$), this breaks $\operatorname{diam}(L(G)) \le m$ (producing explicit edge pairs with endpoint distance $4 > 3$ for $W(q)$ and $6 > 5$ for $H(q)$), demonstrating that the collinearity of $p_1, \dots, p_k$ on $\ell^*$ is genuinely essential.

---

## 6. Reproduction & Verification

```sh
# 1. Pure Python stdlib verifier (verifies W(2,3,4,5,7), H(2,3,4) + all negative controls in ~1.3s)
python3 verify.py

# 2. Planted-fault self-test (exits 10 with VIOLATION:) and valid control (exits 0 with CONTROL_OK)
python3 verify.py --self-test
python3 verify.py --self-test-control

# 3. Independent portable C++17 verifier (constructs and verifies all 8 instances + 6 negative controls in <0.2s)
g++ -O3 -std=c++17 verify_independent.cpp -o verify_independent && ./verify_independent

# 4. Integrity check
shasum -a 256 -c SHA256SUMS
```
