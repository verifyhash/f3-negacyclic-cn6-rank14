# Symmetric Rank-14 Bilinear Multiplication in $\mathbb{F}_3[x]/(x^6 + 1)$ and $\mathbb{F}_9[t]/(t^3)$

This release establishes a new upper bound on the bilinear complexity (tensor rank of multiplication) of length-6 negacyclic convolution over $\mathbb{F}_3$:

$$\mathbf{R}_{\mathbb{F}_3}\!\bigl(\mathrm{C}_6^-\bigr) \le \mathbf{R}_{\mathbb{F}_3}^{\mathrm{sym}}\!\bigl(\mathrm{C}_6^-\bigr) \le \mathbf{14}, \qquad \mathrm{C}_6^- := \mathbb{F}_3[x]/(x^6 + 1),$$

strictly improving the previously published upper bound of **15** (Bărbulescu, Detrey, Estibals, and Zimmermann, WAIFI 2012; confirmed as the best-known upper bound in Wang, arXiv:2603.07280v11, August 2026, Table 7) and narrowing the open interval from $[12, 15]$ to **$[12, 14]$**.

Moreover, the rank-14 algorithm is **100% symmetric** ($U = V$): every bilinear product evaluates the same $\mathbb{F}_3$-linear form on both multiplicands,

$$A(x) B(x) \bmod (x^6 + 1) \;=\; \sum_{r=1}^{14} u_r(A)\, u_r(B)\, w_r(x), \qquad u_r, w_r \in \mathbb{F}_3^6.$$

No claim of optimality is made: the exact bilinear complexity $\mathbf{R}_{\mathbb{F}_3}(\mathrm{C}_6^-)$ remains open in $\{12, 13, 14\}$.

---

## 1. Summary of Verified Bilinear Tensors

All five explicit symmetric ($U = V$) bilinear multiplication tensors in `tensors/` are generated deterministically from the primary $\mathrm{C}_6^-$ rank-14 witness via exact $\mathbb{F}_3$-algebra isomorphisms and the Chinese Remainder Theorem, and verified over all $d^3$ tensor entries (which proves exactness on all $3^{2d}$ input pairs by $\mathbb{F}_3$-bilinearity).

| File | $\mathbb{F}_3$-Algebra | Dim $d$ | Prior Published Bounds | This Release Rank $R$ | Symmetric ($U = V$) | $\mathrm{nnz}(U)$ | $\mathrm{nnz}(W)$ |
|---|---|---:|---|---:|:---:|---:|---:|
| `tensors/f3_cn6_sym_r14.txt` | $\mathrm{C}_6^- = \mathbb{F}_3[x]/(x^6 + 1)$ | 6 | LB **12** [AGW88, Blä05, Wan26]; UB **15** [BDEZ12, Wan26] | **14** (`-1`) | Yes | 47 | 47 |
| `tensors/f9_t3_sym_r14.txt` | $\mathbb{F}_9[t]/(t^3)$ over $\mathbb{F}_3$ ($\mathbb{F}_9 = \mathbb{F}_3[i]/(i^2+1)$) | 6 | Compositional product $\mathbf{R}_{\mathbb{F}_9}(T_3)\cdot\mu_3(2) = 5 \cdot 3 = \mathbf{15}$ | **14** (`-1`) | Yes | 36 | 40 |
| `tensors/f3_q1_cube_sym_r14.txt` | $\mathbb{F}_3[x]/((x^2 + x + 2)^3) = \mathbb{F}_3[x]/(x^6 + x^3 + 2)$ | 6 | Isomorphic to $\mathrm{C}_6^-$ via $y \mapsto x + 1$ (prior UB **15**) | **14** (`-1`) | Yes | 50 | 57 |
| `tensors/f3_q2_cube_sym_r14.txt` | $\mathbb{F}_3[x]/((x^2 + 2x + 2)^3) = \mathbb{F}_3[x]/(x^6 + 2x^3 + 2)$ | 6 | Isomorphic to $\mathrm{C}_6^-$ via $y \mapsto x - 1$ (prior UB **15**) | **14** (`-1`) | Yes | 51 | 54 |
| `tensors/f3_c12_sym_r24.txt` | $\mathrm{C}_{12} = \mathbb{F}_3[x]/(x^{12} - 1)$ | 12 | CRT $T_3 \times T_3 \times \mathrm{C}_6^-$ using [BDEZ12]: $5 + 5 + 15 = \mathbf{25}$ | **24** (`-1` vs CRT-25) | Yes | 182 | 194 |

---

## 2. Why the Rank-15 Barrier Existed and How Rank 14 Breaks It

In characteristic 3, the Frobenius endomorphism factors $x^6 + 1$ as a single primary cube:

$$x^6 + 1 \;=\; (x^2 + 1)^3 \;\in\; \mathbb{F}_3[x].$$

Because $x^2 + 1$ is irreducible over $\mathbb{F}_3$, the quotient $\mathrm{C}_6^- = \mathbb{F}_3[x]/(x^6 + 1)$ is a local Artinian $\mathbb{F}_3$-algebra with residue field $\mathbb{F}_9 = \mathbb{F}_3[i]/(i^2 + 1)$ and nilpotent maximal ideal $\mathfrak{m} = (x^2 + 1)$ satisfying $\mathfrak{m}^3 = 0$. Unlike over $\mathbb{Q}$ (where $x^6 + 1 = (x^2+1)(x^4 - x^2 + 1)$ splits via CRT), no CRT splitting exists over $\mathbb{F}_3$.

Moreover, setting $\Phi(i) = x^3$ and $\Phi(t) = x^2 + 1$ gives an explicit $\mathbb{F}_3$-algebra isomorphism:

$$\Phi : \mathbb{F}_9[t]/(t^3) \;\xrightarrow{\;\sim\;}\; \mathbb{F}_3[x]/(x^6 + 1), \qquad (x^3)^2 = x^6 \equiv -1 \pmod{x^6 + 1}, \quad (x^2+1)^3 \equiv 0 \pmod{x^6 + 1}.$$

The natural compositional construction evaluates multiplication in $\mathbb{F}_9[t]/(t^3)$ via $\mathbf{R}_{\mathbb{F}_9}(T_3) = 5$ multiplications in $\mathbb{F}_9$ and expands each $\mathbb{F}_9$ multiplication via $\mathbf{R}_{\mathbb{F}_3}(\mathbb{F}_9) = 3$ multiplications in $\mathbb{F}_3$, yielding $5 \times 3 = 15$ nonscalar multiplications.

By running a ternary bit-sliced flip-graph search (with projective canonicalization, multi-term fiber Gaussian collapse, targeted plus/split transitions, and $\mathrm{Aut}(\mathrm{C}_6^-)$ sparsification), we found a **non-compositional, symmetric rank-14 decomposition** that couples coefficients across the $t$-filtration $(1, t, t^2)$ and the $\mathbb{F}_9$-basis $(1, i)$, strictly breaking the $5 \times 3 = 15$ tensor-product barrier.

---

## 3. Explicit Symmetric Rank-14 Formula in the $\mathbb{F}_9[t]/(t^3)$ Basis

Write an element of $\mathbb{F}_9[t]/(t^3)$ in the $\mathbb{F}_3$-basis $(1, i, t, it, t^2, it^2)$ (with $i^2 = -1 \equiv 2 \pmod 3$) as
$A = a_0 + a_1 i + a_2 t + a_3 it + a_4 t^2 + a_5 it^2$ and $B = b_0 + b_1 i + b_2 t + b_3 it + b_4 t^2 + b_5 it^2$.
In this basis (`tensors/f9_t3_sym_r14.txt`), our symmetric rank-14 scheme requires only **36 nonzeros in $U$** (average 2.57 terms per linear form; 13 of 14 forms have $\le 3$ terms) and **40 nonzeros in $W$**:

| $r$ | Linear form $u_r(a)$ (with $v_r(b) = u_r(b)$) | Output contribution $w_r \in \mathbb{F}_9[t]/(t^3)$ |
|---:|---|---|
| 1 | $a_5$ | $i - it$ |
| 2 | $a_4$ | $1 - t$ |
| 3 | $a_3 - a_5$ | $i + it + it^2$ |
| 4 | $a_1 + a_4$ | $1 - t - it^2$ |
| 5 | $a_0 - a_5$ | $-i + it - t^2$ |
| 6 | $a_1 + a_3 + a_5$ | $i$ |
| 7 | $a_1 + a_2 + a_3$ | $t - it - t^2$ |
| 8 | $a_1 - a_2 + a_3$ | $t + it - t^2$ |
| 9 | $a_0 + a_3 - a_5$ | $-i - it - t^2 - it^2$ |
| 10 | $a_0 + a_2 + a_3$ | $-t + it - it^2$ |
| 11 | $a_0 + a_2 - a_3$ | $-t - it + it^2$ |
| 12 | $a_0 + a_1 - a_4$ | $-1 + t + t^2 - it^2$ |
| 13 | $a_0 - a_1 + a_4$ | $-1 + t - t^2 - it^2$ |
| 14 | $a_0 - a_1 - a_3 - a_5$ | $-i - t^2$ |

Then $A \cdot B \equiv \sum_{r=1}^{14} u_r(a)\, u_r(b)\, w_r \pmod{t^3}$ identically over $\mathbb{F}_3$.

---

## 4. Explicit Canonical Rank-14 Tensor for $\mathrm{C}_6^- = \mathbb{F}_3[x]/(x^6 + 1)$

Transporting via $\Phi$ and applying the automorphism $x \mapsto 1 - x^4 - x^5 \in \mathrm{Aut}(\mathrm{C}_6^-)$ (`tensors/f3_cn6_sym_r14.txt`, with `2` denoting $-1 \in \mathbb{F}_3$ and digits ordered from $x^0$ to $x^5$) gives 4 monomial-to-monomial terms and 10 multi-term products (`nnz(U) = 47`, `nnz(W) = 47`):

```text
# u_0..u_5  v_0..v_5  w_0..w_5   (all entries in F_3 = {0, 1, 2})
000001 000001 020000
000010 000010 002000
000100 000100 000100
010000 010000 000002
010221 010221 012201
011110 011110 002222
012120 012120 002121
102011 102011 211020
102210 102210 201220
110022 110022 222001
112010 112010 201021
120021 120021 212002
122102 122102 110211
112221 112221 212221
```

---

## 5. Exact Algebraic Corollaries

1. **All three irreducible-quadratic cube quotients over $\mathbb{F}_3$:** Over $\mathbb{F}_3$, the only monic irreducible quadratics are $x^2 + 1$, $x^2 + x + 2 = (x-1)^2 + 1$, and $x^2 + 2x + 2 = (x+1)^2 + 1$. Substituting $y \mapsto x + 1$ and $y \mapsto x - 1$ yields explicit symmetric rank-14 tensors for $\mathbb{F}_3[x]/((x^2+x+2)^3)$ (`tensors/f3_q1_cube_sym_r14.txt`) and $\mathbb{F}_3[x]/((x^2+2x+2)^3)$ (`tensors/f3_q2_cube_sym_r14.txt`).
2. **Length-12 cyclic convolution $\mathrm{C}_{12} = \mathbb{F}_3[x]/(x^{12} - 1)$:** Over $\mathbb{F}_3$,
   $$x^{12} - 1 \;=\; (x^4 - 1)^3 \;=\; (x - 1)^3 (x + 1)^3 (x^2 + 1)^3,$$
   so by the Chinese Remainder Theorem $\mathrm{C}_{12} \cong T_3 \times T_3 \times \mathrm{C}_6^-$. Since $T_3 = \mathbb{F}_3[t]/(t^3)$ admits the symmetric rank-5 scheme $\{a_0 b_0,\; a_1 b_1,\; a_2 b_2,\; (a_0+a_1)(b_0+b_1),\; (a_0+a_2)(b_0+b_2)\}$, combining two copies with our symmetric rank-14 $\mathrm{C}_6^-$ scheme yields an explicit **symmetric rank-24** tensor for $\mathrm{C}_{12}$ (`tensors/f3_c12_sym_r24.txt`), improving the $5 + 5 + 15 = 25$ CRT bound obtained from Bărbulescu et al. (2012).

---

## 6. Independent Verification

Zero-dependency Python 3, SageMath, and Magma verifiers are bundled:

```bash
sha256sum -c SHA256SUMS
python3 verify_f3_cn6_r14.py
# Optional computer-algebra verification:
sage verify_sage.sage
magma verify_magma.m
```

`verify_f3_cn6_r14.py` verifies:
- SHA-256 integrity of every tensor file against `tensors/index.json`;
- Exact dimensions, rank, symmetry ($U = V$), nonzero counts, and full $\mathbb{F}_3$-rank of $U$ and $W$;
- Exact tensor contraction $\sum_{r=1}^R u_{r,i} v_{r,j} w_{r,k} \equiv T_{i,j,k} \pmod 3$ over all $d^3$ entries (216 entries for each $d = 6$ algebra; 1,728 entries for $\mathrm{C}_{12}$), which proves exactness on all $3^{2d}$ input pairs by bilinearity;
- Exhaustive squaring checks over all $3^6 = 729$ elements for $\mathrm{C}_6^-$ and $\mathbb{F}_9[t]/(t^3)$, plus 2,000 random pairs per algebra;
- Direct checks of all polynomial factorizations and the isomorphism $\Phi$;
- Mandatory mutation controls confirming that perturbing any single entry of $W$ or $U$ causes verification to fail.

---

## 7. References

- **[AGW88]** A. Averbuch, Z. Galil, and S. Winograd, *"Classification of all the minimal bilinear algorithms for computing the coefficients of the product of two polynomials modulo a polynomial, Part I: The algebra $G[u]/\langle Q(u)^l\rangle$, $l > 1$,"* Theoretical Computer Science, vol. 58, no. 1–3, pp. 17–56, 1988.
- **[Blä05]** M. Bläser, *"A complete characterization of the algebras of minimal bilinear complexity,"* SIAM Journal on Computing, vol. 34, no. 2, pp. 277–298, 2005.
- **[BDEZ12]** R. Bărbulescu, J. Detrey, N. Estibals, and P. Zimmermann, *"Finding Optimal Formulae for Bilinear Maps,"* in Arithmetic of Finite Fields (WAIFI 2012), LNCS 7369, pp. 168–186, Springer, 2012.
- **[KM23]** M. Kauers and J. Moosbauer, *"Flip graphs for matrix multiplication,"* in Proceedings of the 2023 International Symposium on Symbolic and Algebraic Computation (ISSAC 2023), pp. 381–388, 2023.
- **[CK25]** S. Chen and M. Kauers, *"Flip Graphs for Polynomial Multiplication,"* arXiv:2502.06264, 2025.
- **[Wan26]** C. Wang, *"Automated Lower Bounds for Bilinear Complexity over Finite Fields,"* arXiv:2603.07280v11, August 2026 (Table 7: $\mathrm{C}_6^-$ over $\mathbb{F}_3$, LB = 12, prev UB = 15).

---

## License

Released under the [MIT License](LICENSE).
