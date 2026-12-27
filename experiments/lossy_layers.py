"""What happens to the state space when a round is not a bijection?

A tiny copy of the same round (constant -> activation -> Cauchy matrix) with q = 251 and 2 lanes,
so that all 63,001 states can be enumerated. Three activations are compared.

Run:  python experiments/lossy_layers.py
"""
import hashlib
q, n = 251, 2
M = [[pow(i + j + 4, -1, q) for j in range(n)] for i in range(n)]
C = [[int(hashlib.sha256(f"toy|{r}|{l}".encode()).hexdigest(), 16) % q for l in range(n)] for r in range(36)]
acts = {
    "x^3 (bijective, like the real S-box)": lambda v: pow(v, 3, q),
    "x^2 (not bijective)": lambda v: v * v % q,
    "ReLU-like (upper half -> 0)": lambda v: v if v <= q // 2 else 0,
}
for name, f in acts.items():
    states = {(a, b) for a in range(q) for b in range(q)}
    line = []
    for r in range(36):
        nxt = set()
        for s in states:
            t = [f((s[i] + C[r][i]) % q) for i in range(n)]
            nxt.add(tuple(sum(M[i][j] * t[j] for j in range(n)) % q for i in range(n)))
        states = nxt
        if r + 1 in (1, 2, 6, 12, 36):
            line.append(f"{r + 1}: {len(states):6d} ({100 * len(states) / q**n:5.1f}%)")
    print(f"{name:38s} " + "  ".join(line))
