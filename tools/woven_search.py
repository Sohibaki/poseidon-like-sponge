"""Interleaved parallel states ("woven sheets"): a search over (number of sheets, number of rounds).

Question: can several parallel copies of the 12-lane state, cross-fed into one another, reach
the same security with fewer rounds than the single-state design? (Answer of this experiment: no.)

Round function (every sheet has 12 lanes):
    u = (x + constant) ^ 17                     on every lane of every sheet
    sheet s  <-  A . u[s]  +  B . u[s-1]        own sheet + feed from the previous sheet (the ring is closed)
  [A | B] is a 12 x 24 Cauchy matrix.

Judge. There are no published round-number formulas for this structure, so two quantities are measured:
    D(P) = rounds until every output lane depends on every input lane   (measured at full size)
    R    = rounds until the degree reaches the field size: 17^(r-1) >= q-1   (checked on a scaled field)
    minimum rounds = margin * max(D, R)        (--judge sum uses margin * (D + R), which is stricter)
  This judge sees only these two weaknesses. Passing it does not mean that a combination is secure.

Run:    python tools/woven_search.py                (needs numpy)
        python tools/woven_search.py --objective short
        python tools/woven_search.py --judge sum
"""
import argparse
import hashlib
import math
import random
import sys
import time

try:
    import numpy as np
except ImportError:
    sys.exit("this script needs numpy:  pip install numpy")

Q = (1 << 61) - 1
ALPHA = 17
SHEET = 12                 # lanes per sheet
CAPACITY = 5               # hidden lanes (305 bits)
LANE_BYTES = 7
HEADER = 11
SHEETS = (3, 24)
LAYERS = (1, 36)


# ---------------------------------------------------------------- permutation at full size
def cauchy_ab(w, q):
    """[A | B]: a w x 2w Cauchy matrix."""
    full = [[pow((i + 1) + (w + 1 + j), -1, q) for j in range(2 * w)] for i in range(w)]
    return [r[:w] for r in full], [r[w:] for r in full]


def constants(p, layers, width, q, tag="woven"):
    return [[int(hashlib.sha256(f"{tag}|{p}|{l}|{i}".encode()).hexdigest(), 16) % q for i in range(width)]
            for l in range(layers)]


def layer(state, consts, a, b, p, w, q, alpha):
    u = [pow((v + c) % q, alpha, q) for v, c in zip(state, consts)]
    out = []
    for s in range(p):
        own, prev = u[s * w:(s + 1) * w], u[((s - 1) % p) * w:((s - 1) % p + 1) * w]
        out += [(sum(a[i][j] * own[j] for j in range(w)) + sum(b[i][j] * prev[j] for j in range(w))) % q
                for i in range(w)]
    return out


def diffusion_layers(p):
    """Measured at full size: one input lane is changed; how many rounds until every lane differs?"""
    a, b = cauchy_ab(SHEET, Q)
    width = p * SHEET
    cs = constants(p, p + 4, width, Q)
    rng = random.Random(p)
    x = [rng.randrange(Q) for _ in range(width)]
    y = x[:]
    y[0] = (y[0] + 1) % Q
    for l in range(p + 4):
        x, y = layer(x, cs[l], a, b, p, SHEET, Q, ALPHA), layer(y, cs[l], a, b, p, SHEET, Q, ALPHA)
        if all(u != v for u, v in zip(x, y)):
            return l + 1
    return None


def mixing_is_invertible(p):
    """Full rank of the mixing matrix of the whole state (12P x 12P) modulo q."""
    a, b = cauchy_ab(SHEET, Q)
    n = p * SHEET
    m = [[0] * n for _ in range(n)]
    for s in range(p):
        for i in range(SHEET):
            for j in range(SHEET):
                m[s * SHEET + i][s * SHEET + j] = a[i][j]
                m[s * SHEET + i][((s - 1) % p) * SHEET + j] = b[i][j]
    for c in range(n):
        piv = next((r for r in range(c, n) if m[r][c]), None)
        if piv is None:
            return False
        m[c], m[piv] = m[piv], m[c]
        inv, rowc = pow(m[c][c], -1, Q), m[c]
        for r in range(c + 1, n):
            if m[r][c]:
                f = m[r][c] * inv % Q
                m[r] = [(x - f * y) % Q for x, y in zip(m[r], rowc)]
    return True


def degree_layers(q, alpha):
    """First r with alpha^(r-1) >= q - 1 (the first S-box layer is free for an attacker)."""
    return next(r for r in range(1, 200) if alpha ** (r - 1) >= q - 1)


# ---------------------------------------------------------------- judge check on a scaled field
def toy_break_point(p, w=4, q=8191, max_layers=30, repeats=2):
    """Scaled field: one input lane takes all q values. Returns the largest number of rounds for which
    at least one output lane still has a zero sum (i.e. is distinguishable from random).
    The sum of a random lane is also zero with probability 1/q, so the test is repeated with
    `repeats` independent choices of the other inputs and only a zero that repeats in the same lane counts."""
    alpha = 3
    while math.gcd(alpha, q - 1) != 1:
        alpha += 2
    a, b = cauchy_ab(w, q)
    width = p * w
    big = np.zeros((width, width), dtype=np.int64)
    for s in range(p):
        big[s * w:(s + 1) * w, s * w:(s + 1) * w] = a
        big[s * w:(s + 1) * w, ((s - 1) % p) * w:((s - 1) % p + 1) * w] = b
    cs = np.array(constants(p, max_layers, width, q, "toy"), dtype=np.int64)
    states = []
    for rep in range(repeats):
        side = np.random.default_rng(1000 * p + rep).integers(0, q, size=width, dtype=np.int64)
        st = np.tile(side, (q, 1))
        st[:, 0] = np.arange(q)
        states.append(st)
    last_weak = 0
    for l in range(max_layers):
        zero = np.ones(width, dtype=bool)
        for k in range(repeats):
            u = (states[k] + cs[l]) % q
            acc, base, e = np.ones_like(u), u, alpha
            while e:
                if e & 1:
                    acc = acc * base % q
                base = base * base % q
                e >>= 1
            states[k] = acc @ big.T % q
            zero &= states[k].sum(axis=0) % q == 0
        if zero.any():
            last_weak = l + 1
    return last_weak, degree_layers(q, alpha)


# ---------------------------------------------------------------- cost and fitness
def layer_mults(p):
    return p * (SHEET * 5 + 2 * SHEET * SHEET)          # S-boxes + two 12x12 blocks per sheet


def cost(p, layers, objective):
    rate = (p * SHEET - CAPACITY) * LANE_BYTES
    perm = layers * layer_mults(p)
    if objective == "bulk":
        return perm / rate
    return perm * (math.ceil((HEADER + 32 + 2) / rate) + math.ceil(32 / rate) - 1)


class Judge:
    def __init__(self, mode, margin):
        self.mode, self.margin, self.r_deg = mode, margin, degree_layers(Q, ALPHA)
        self.diff = {p: diffusion_layers(p) for p in range(SHEETS[0], SHEETS[1] + 1)}

    def required(self, p):
        d = self.diff[p]
        base = d + self.r_deg if self.mode == "sum" else max(d, self.r_deg)
        return math.ceil(self.margin * base)


def fitness(g, judge, objective):
    p, layers = g
    short = judge.required(p) - layers
    return 1e9 + 1e5 * short if short > 0 else cost(p, layers, objective)


# ---------------------------------------------------------------- genetic algorithm
RANGES = (SHEETS, LAYERS)


def genetic_search(judge, objective, seed=1, pop_size=30, generations=40, verbose=True):
    rng = random.Random(seed)
    cache = {}

    def fit(g):
        if g not in cache:
            cache[g] = fitness(g, judge, objective)
        return cache[g]

    def mutate(g):
        out = []
        for v, (lo, hi) in zip(g, RANGES):
            if rng.random() < 0.35:
                v = rng.randint(lo, hi) if rng.random() < 0.2 else v + rng.choice((-2, -1, 1, 2))
            out.append(min(hi, max(lo, v)))
        return tuple(out)

    pop = [tuple(rng.randint(lo, hi) for lo, hi in RANGES) for _ in range(pop_size)]
    for gen in range(generations + 1):
        pop.sort(key=fit)
        if verbose and gen % 10 == 0:
            f = fit(pop[0])
            print(f"    generation {gen:2d}: best (sheets, layers) = {pop[0]}  cost {f:10.1f}" if f < 1e9
                  else f"    generation {gen:2d}: best (sheets, layers) = {pop[0]}  (still unsafe)")
        if gen == generations:
            break
        nxt = pop[:2]
        while len(nxt) < pop_size:
            p1, p2 = min(rng.sample(pop, 3), key=fit), min(rng.sample(pop, 3), key=fit)
            nxt.append(mutate(tuple(x if rng.random() < 0.5 else y for x, y in zip(p1, p2))))
        pop = nxt
    return pop[0], fit(pop[0]), len(cache)


def exhaustive(judge, objective):
    grid = [(p, l) for p in range(SHEETS[0], SHEETS[1] + 1) for l in range(LAYERS[0], LAYERS[1] + 1)]
    best = min(grid, key=lambda g: fitness(g, judge, objective))
    return best, fitness(best, judge, objective), len(grid)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--objective", choices=("bulk", "short"), default="bulk")
    ap.add_argument("--judge", choices=("max", "sum"), default="max")
    ap.add_argument("--margin", type=float, default=2.0)
    ap.add_argument("--seed", type=int, default=1)
    args = ap.parse_args()
    t_start = time.time()

    print("[1] Every layer is reversible (mixing matrix of the whole woven state has full rank)")
    bad = [p for p in range(SHEETS[0], SHEETS[1] + 1) if not mixing_is_invertible(p)]
    print(f"    sheets 3..24: {'all invertible' if not bad else 'NOT invertible for ' + str(bad)}")

    print("\n[2] Judge check on a scaled field (q = 8191, 4 lanes per sheet): where does the weakness really stop?")
    print("    sheets | measured: weak up to | model: max(D, R) - 1")
    ok = True
    for p in range(SHEETS[0], SHEETS[1] + 1):
        weak, r_toy = toy_break_point(p)
        model = max(p - 1, r_toy) - 1
        ok &= weak == model
        if p in (3, 4, 5, 6, 7, 8, 12, 16, 20, 24) or weak != model:
            print(f"    {p:6d} | {weak:20d} | {model}" + ("" if weak == model else "   <-- mismatch"))
    print(f"    model matches the measurement for every sheet count 3..24: {ok}")

    judge = Judge(args.judge, args.margin)
    print(f"\n[3] Judge at full size (judge = {args.judge}, margin x{args.margin}): R = {judge.r_deg} layers for the degree")
    print("    sheets | width | D (measured) | minimum layers | per byte at minimum | 32-byte input at minimum")
    for p in range(SHEETS[0], SHEETS[1] + 1):
        need = judge.required(p)
        if need <= LAYERS[1]:
            line = f"{cost(p, need, 'bulk'):19.1f} | {cost(p, need, 'short'):,.0f}"
        else:
            line = "        no safe choice up to 36 layers"
        print(f"    {p:6d} | {p * SHEET:5d} | {judge.diff[p]:12d} | {need:14d} | {line}")

    print(f"\n[4] Genetic algorithm (objective: {args.objective})")
    best, best_fit, evals = genetic_search(judge, args.objective, args.seed)
    print(f"    result: {best[0]} sheets, {best[1]} layers, cost {best_fit:.1f}   ({evals} combinations evaluated)")
    ex, ex_fit, total = exhaustive(judge, args.objective)
    print(f"    exhaustive search of all {total} combinations: {ex[0]} sheets, {ex[1]} layers, cost {ex_fit:.1f}")
    hits = sum(abs(genetic_search(judge, args.objective, s, verbose=False)[1] - ex_fit) < 1e-9 for s in range(1, 31))
    print(f"    genetic algorithm found the optimum: {abs(best_fit - ex_fit) < 1e-9}; over 30 seeds: {hits}/30")

    print("\n[5] Same question, all four settings (exhaustive optimum)")
    for mode in ("max", "sum"):
        j = Judge(mode, args.margin)
        for obj in ("bulk", "short"):
            g, f, _ = exhaustive(j, obj)
            txt = f"{g[0]} sheets, {g[1]} layers, cost {f:,.1f}" if f < 1e9 else "no safe combination"
            print(f"    judge {mode:3s}, objective {obj:5s}: {txt}")

    print("\n[6] The single-state design (one sheet of 12 lanes, dense matrix) for comparison")
    single = lambda layers, obj: (layers * 204 / 49) if obj == "bulk" else layers * 204
    r = judge.r_deg
    print(f"    by the designers' formulas (20 layers):              {single(20, 'bulk'):6.1f} per byte, {single(20, 'short'):,} for a 32-byte input")
    print(f"    by this same judge (D = 1, R = {r}; {math.ceil(args.margin * (1 + r if args.judge == 'sum' else max(1, r)))} layers): "
          f"{single(math.ceil(args.margin * (1 + r if args.judge == 'sum' else max(1, r))), 'bulk'):6.1f} per byte, "
          f"{single(math.ceil(args.margin * (1 + r if args.judge == 'sum' else max(1, r))), 'short'):,} for a 32-byte input")
    print(f"\ndone in {time.time() - t_start:.0f} s")
