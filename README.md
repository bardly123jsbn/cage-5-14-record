# New World Record Upper Bound for the $(5, 14)$-Cage: $n(5, 14) \le 205{,}320$

> **Status (19 December 2026).** The bound n(5,14) ≤ 205,320 given here was the `leaps-in-bounds` record when it was merged (PR #548, 16 December 2026) and is correct as a graph. It is no longer the best known: `YusufEfeEser` certified n(5,14) ≤ 158,928 on 18 December 2026. Read "new world record" below as of the date of submission.

**Author:** Andrew Ramos (with computational AI assistance)
**Date:** 15 December 2026
**Status:** Verified exact $(5, 14)$-graph on `PGL(2, 59)` of order **205,320** — officially merged into [`daniel-munro/leaps-in-bounds#548`](https://github.com/daniel-munro/leaps-in-bounds/pull/548) on Dec 16, 2026, improving the December 10, 2026 record of `300,696` (`PGL(2, 67)`, `pinetail-a` / PR #391) by **$-95{,}376$ vertices ($-31.72\%$)** and Hashimoto's 2026 bound of `388,944` (`PGL(2, 73)`) by **$-183{,}624$ vertices ($-47.21\%$)**.

## Summary of Construction

A $(k, g)$-cage is a $k$-regular graph of girth $g$ with the minimum possible number of vertices $n(k, g)$.

We construct an explicit connected, bipartite, vertex-transitive $5$-regular Cayley graph of **exact girth 14** and **diameter 12** on the projective general linear group $\mathrm{PGL}(2, 59)$ of order
$$|\mathrm{PGL}(2, 59)| = 59 \cdot (59^2 - 1) = 205{,}320.$$

The symmetric generating set $S \subset \mathrm{PGL}(2, 59) \setminus \mathrm{PSL}(2, 59)$ consists of **two inverse pairs and one involution**, all with non-square determinants modulo $59$ (guaranteeing bipartiteness and eliminating all odd cycles):

| Generator | Matrix $\pmod{59}$ | Inverse in $S$ | Determinant $\pmod{59}$ | Legendre $\left(\frac{\det}{59}\right)$ | Type |
|---|---|---|---|---:|---|
| $g_1$ | $\begin{pmatrix} 1 & 3 \\ 51 & 37 \end{pmatrix}$ | $g_2$ | $2$ | $-1$ | Inverse pair |
| $g_2$ | $\begin{pmatrix} 1 & 35 \\ 5 & 8 \end{pmatrix}$ | $g_1$ | $10$ | $-1$ | Inverse pair |
| $g_3$ | $\begin{pmatrix} 1 & 47 \\ 54 & 43 \end{pmatrix}$ | $g_4$ | $42$ | $-1$ | Inverse pair |
| $g_4$ | $\begin{pmatrix} 1 & 14 \\ 55 & 11 \end{pmatrix}$ | $g_3$ | $8$ | $-1$ | Inverse pair |
| $g_5$ | $\begin{pmatrix} 1 & 50 \\ 34 & 58 \end{pmatrix}$ | $g_5$ | $10$ | $-1$ | Involution |

*(We also obtained an intermediate record of $226{,}920$ vertices on $\mathrm{PGL}(2, 61)$ before finding this strictly smaller $205{,}320$-vertex graph on $\mathrm{PGL}(2, 59)$.)*

## Record Progression for $n(5, 14)$

| Source | Group / Method | Order $N$ | Improvement |
|---|---|---:|---:|
| Hashimoto (2026) | $\mathrm{PGL}(2, 73)$ | $388{,}944$ | — |
| `pinetail-a` (`leaps-in-bounds` PR #391, Dec 2026) | $\mathrm{PGL}(2, 67) \setminus \mathrm{PSL}(2, 67)$ | $300{,}696$ | $-88{,}248$ |
| **This work (Dec 15, 2026)** | **$\mathrm{PGL}(2, 59) \setminus \mathrm{PSL}(2, 59)$** | **$205{,}320$** | **$-95{,}376$ ($-31.7\%$)** |

## Independent Verification (< 3 seconds, Zero Dependencies)

```bash
python3 verify_cage_5_14.py
```

Expected output:
```
VALID: Cayley graph on PGL(2,59)\PSL(2,59), N=205320, k=5, exact girth=14, diameter=12, bipartite=True
```

To regenerate the canonical `sparse6` witness (`1,625,456` bytes, SHA-256 `2dc55106fcd3590e02d1a002475390684af5344ba61ca4bd8aaefe687c4b6a11`):
```bash
python3 cage-5-14-upper-205320.py > cage-5-14-upper-205320.s6
```

## Disclosure of AI Assistance
The 16-thread Numba-JIT $\mathrm{PGL}(2, p)$ greedy Cayley search engine, sparse6 generator, independent BFS verifier, and documentation were developed with computational AI assistance, directed and reviewed by Andrew Ramos. All mathematical claims are verified deterministically by exact group arithmetic and full connected-component BFS.
