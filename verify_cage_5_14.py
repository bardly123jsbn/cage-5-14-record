"""Zero-dependency independent verifier for the (5, 14)-Cayley graph on PGL(2, 59)."""
from collections import deque

def main():
    p = 59
    gens_raw = [
        (1, 3, 51, 37),
        (1, 35, 5, 8),
        (1, 47, 54, 43),
        (1, 14, 55, 11),
        (1, 50, 34, 58),
    ]
    inv = [0] + [pow(x, p - 2, p) for x in range(1, p)]

    def norm(a, b, c, d):
        a %= p; b %= p; c %= p; d %= p
        for v in (a, b, c, d):
            if v != 0:
                iv = inv[v]
                return ((a * iv) % p, (b * iv) % p, (c * iv) % p, (d * iv) % p)
        raise ValueError("singular matrix")

    def mul(x, y):
        return norm(
            x[0] * y[0] + x[1] * y[2],
            x[0] * y[1] + x[1] * y[3],
            x[2] * y[0] + x[3] * y[2],
            x[2] * y[1] + x[3] * y[3],
        )

    def mat_inv(x):
        return norm(x[3], -x[1], -x[2], x[0])

    G = [norm(*g) for g in gens_raw]
    id_el = (1, 0, 0, 1)

    assert len(set(G)) == 5, "Generators not distinct"
    assert id_el not in G, "Identity in generator set"
    G_set = set(G)
    for g in G:
        assert mat_inv(g) in G_set, f"Inverse missing for {g}"
        det = (g[0] * g[3] - g[1] * g[2]) % p
        assert pow(det, (p - 1) // 2, p) == p - 1, f"Generator {g} not in odd coset PGL\\PSL"

    dist = {id_el: 0}
    parent = {id_el: None}
    q = deque([id_el])
    girth = 10**9
    while q:
        u = q.popleft()
        du = dist[u]
        for g in G:
            v = mul(u, g)
            assert v != u, "Self-loop detected"
            if v == parent[u]:
                continue
            if v in dist:
                assert (du + dist[v]) % 2 == 1, "Odd cycle detected (not bipartite)!"
                cyc = du + dist[v] + 1
                if cyc < girth:
                    girth = cyc
            else:
                dist[v] = du + 1
                parent[v] = u
                q.append(v)

    n = len(dist)
    assert n == p * (p * p - 1) == 205320, f"Unexpected order {n}"
    assert girth == 14, f"Unexpected girth {girth}"
    print(f"VALID: Cayley graph on PGL(2,{p})\\PSL(2,{p}), N={n}, k=5, exact girth={girth}, diameter={max(dist.values())}, bipartite=True")

if __name__ == "__main__":
    main()
