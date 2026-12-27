"""Parameter search for PoseidonLikeSponge: which combination of lanes and rounds is cheapest?

Genes:        (rate lanes, capacity lanes, rounds)
Objective:    lowest cost in modular multiplications, subject to the security constraints
Constraints:  1) capacity of at least 256 bits (for a 128-bit security target)
              2) at least as many rounds as the Poseidon designers' formulas give for that
                 state width, times a margin factor (--margin)

Important: this program does not discover security. Among the combinations that the published
formulas allow, it finds the cheapest. If those formulas are optimistic, so is the answer.
The search space is small (23,040 combinations), so the result of the genetic algorithm is
checked against an exhaustive search on every run.

Run:
    python tools/param_search.py                     cost per byte for long messages, no extra margin
    python tools/param_search.py --margin 1.8        36 rounds instead of 20 at the optimum width
    python tools/param_search.py --objective short   cost of hashing a 32-byte input
    python tools/param_search.py --try-core          also runs the optimum through the core module
"""
import argparse
import math
import os
import random
import sys
import time

Q = (1 << 61) - 1
ALPHA = 17               # S-box exponent; fixed for this field
SBOX_MULTS = 5           # x^17 = four squarings + one multiplication
LANE_BYTES = 7           # bytes per rate lane
SECURITY = 128
HEADER_BYTES = 11        # initial frame of the core with an empty domain

RATE_RANGE = (1, 24)
CAP_RANGE = (1, 12)
ROUND_RANGE = (1, 80)


# ---------------------------------------------------------------- round-number constraint
def required_rounds(t: int, m: int = SECURITY) -> int:
    """Minimum number of full rounds for a state of t lanes, by the formulas of the Poseidon
    designers' script (hadeshash, calc_round_numbers.py) with R_P = 0, plus the customary +2.
    alpha = 17 is outside the published tables, so this number is an estimate."""
    lg = math.log2(Q)
    n = math.ceil(lg)
    la2 = math.log(2, ALPHA)
    statistical = 6 if m <= math.floor(lg - (ALPHA - 1) / 2.0) * (t + 1) else 10
    interpolation = 1 + math.ceil(la2 * min(m, n)) + math.ceil(math.log(t, ALPHA))
    groebner1 = la2 * min(m, lg)
    groebner2 = t - 1 + la2 * min(m / (t + 1), lg / 2)
    groebner3 = (t - 2 + m / (2 * math.log2(ALPHA))) / (t - 1)
    r = math.ceil(max(statistical, interpolation, groebner1, groebner2, groebner3))
    r += r % 2
    while not _extra_check(t, r, m):       # additional check from ePrint 2023/537
        r += 2
    return r + 2


def _extra_check(t: int, r_f: int, m: int) -> bool:
    r_temp = t // 3
    over = (r_f - 1) * t + r_temp + r_temp * (r_f / 2) + ALPHA
    under = r_temp * (r_f / 2) + ALPHA
    return math.ceil(2 * math.log2(math.comb(int(over), int(under)))) >= m


# ---------------------------------------------------------------- cost and fitness
def perm_mults(rate: int, cap: int, rounds: int) -> int:
    t = rate + cap
    return rounds * (t * SBOX_MULTS + t * t)


def cost(rate: int, cap: int, rounds: int, objective: str) -> float:
    rate_bytes = rate * LANE_BYTES
    if objective == "bulk":                                   # multiplications per byte of a long message
        return perm_mults(rate, cap, rounds) / rate_bytes
    absorb = math.ceil((HEADER_BYTES + 32 + 2) / rate_bytes)  # 32-byte input + padding
    squeeze = math.ceil(32 / rate_bytes) - 1                  # 32-byte digest
    return perm_mults(rate, cap, rounds) * (absorb + squeeze)


def violations(rate: int, cap: int, rounds: int, margin: float):
    need_cap = math.ceil(2 * SECURITY / Q.bit_length())
    need_rounds = math.ceil(required_rounds(rate + cap) * margin)
    return max(0, need_cap - cap), max(0, need_rounds - rounds)


def fitness(g, objective: str, margin: float) -> float:
    """Lower is better. An unsafe combination is penalised in proportion to its distance from the constraints."""
    v_cap, v_rounds = violations(*g, margin)
    if v_cap or v_rounds:
        return 1e9 + 1e7 * v_cap + 1e5 * v_rounds
    return cost(*g, objective)


# ---------------------------------------------------------------- genetic algorithm
RANGES = (RATE_RANGE, CAP_RANGE, ROUND_RANGE)


def random_genome(rng):
    return tuple(rng.randint(lo, hi) for lo, hi in RANGES)


def mutate(g, rng, rate=0.35):
    out = []
    for v, (lo, hi) in zip(g, RANGES):
        if rng.random() < rate:
            v = rng.randint(lo, hi) if rng.random() < 0.2 else v + rng.choice((-2, -1, 1, 2))
        out.append(min(hi, max(lo, v)))
    return tuple(out)


def crossover(a, b, rng):
    return tuple(x if rng.random() < 0.5 else y for x, y in zip(a, b))


def genetic_search(objective, margin, seed=1, pop_size=40, generations=60, elite=2, verbose=True):
    rng = random.Random(seed)
    cache = {}

    def fit(g):
        if g not in cache:
            cache[g] = fitness(g, objective, margin)
        return cache[g]

    pop = [random_genome(rng) for _ in range(pop_size)]
    history = []
    for gen in range(generations + 1):
        pop.sort(key=fit)
        best = pop[0]
        history.append(fit(best))
        if verbose and (gen % 10 == 0 or gen == generations):
            feasible = sum(fit(g) < 1e9 for g in pop)
            label = f"{fit(best):10.1f}" if fit(best) < 1e9 else "  (unsafe)"
            print(f"    generation {gen:3d}: best {best} cost {label}   safe genomes in population: {feasible}/{pop_size}")
        if gen == generations:
            break
        nxt = pop[:elite]
        while len(nxt) < pop_size:
            p1 = min(rng.sample(pop, 3), key=fit)             # tournament selection
            p2 = min(rng.sample(pop, 3), key=fit)
            nxt.append(mutate(crossover(p1, p2, rng), rng))
        pop = nxt
    return pop[0], fit(pop[0]), len(cache), history


def exhaustive(objective, margin):
    best, best_fit, count = None, float("inf"), 0
    for r in range(RATE_RANGE[0], RATE_RANGE[1] + 1):
        for c in range(CAP_RANGE[0], CAP_RANGE[1] + 1):
            for k in range(ROUND_RANGE[0], ROUND_RANGE[1] + 1):
                count += 1
                f = fitness((r, c, k), objective, margin)
                if f < best_fit:
                    best, best_fit = (r, c, k), f
    return best, best_fit, count


def describe(g, objective, margin):
    r, c, k = g
    return (f"{r} rate + {c} capacity lanes (width {r + c}), {k} layers | "
            f"{perm_mults(r, c, k)} mults per permutation, {cost(r, c, k, 'bulk'):.0f} per byte, "
            f"{cost(r, c, k, 'short'):.0f} for a 32-byte input | required layers for this width: "
            f"{math.ceil(required_rounds(r + c) * margin)}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--objective", choices=("bulk", "short"), default="bulk")
    ap.add_argument("--margin", type=float, default=1.0, help="multiplier on the required number of layers")
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--try-core", action="store_true")
    args = ap.parse_args()

    assert required_rounds(8) == 20, "width 8 must give 18 + 2 (value from the designers' script)"
    print(f"objective: {args.objective}   margin: x{args.margin}   security target: {SECURITY} bits")
    print("required layers by width (formula + 2, before margin):",
          {t: required_rounds(t) for t in (6, 8, 10, 12, 14, 16, 18, 20, 24, 30)})

    print("\n[1] Genetic algorithm")
    t0 = time.time()
    best, best_fit, evals, _ = genetic_search(args.objective, args.margin, args.seed)
    print(f"    result: {describe(best, args.objective, args.margin)}")
    print(f"    {evals} distinct combinations evaluated in {time.time() - t0:.2f} s")

    print("\n[2] Check against exhaustive search of the same space")
    t0 = time.time()
    ex_best, ex_fit, count = exhaustive(args.objective, args.margin)
    print(f"    optimum: {describe(ex_best, args.objective, args.margin)}")
    print(f"    all {count} combinations in {time.time() - t0:.2f} s")
    print(f"    genetic algorithm found the true optimum: {abs(best_fit - ex_fit) < 1e-9}")
    hits = sum(abs(genetic_search(args.objective, args.margin, s, verbose=False)[1] - ex_fit) < 1e-9 for s in range(1, 31))
    print(f"    over 30 different seeds it found the optimum {hits}/30 times")

    print("\n[3] Reference points")
    for name, g in (("default of this repository (7 + 5 lanes)", (7, 5, math.ceil(required_rounds(12) * args.margin))),
                    ("narrow state (3 + 5 lanes)", (3, 5, math.ceil(required_rounds(8) * args.margin))),
                    ("wide state (6 + 24 lanes)", (6, 24, math.ceil(required_rounds(30) * args.margin)))):
        print(f"    {name:42s} {describe(g, args.objective, args.margin)}")

    if args.try_core:
        sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
        import poseidon_like_sponge as sp
        print("\n[4] Optimum run through the core module")
        p = sp.Params(rate_lanes=ex_best[0], capacity_lanes=ex_best[1], rounds=ex_best[2])
        k = sp.cost(p)
        print(f"    core accepts the parameters; its own cost figure: {k['mults_per_permutation']} per permutation, "
              f"{k['mults_per_byte']:.0f} per byte")
        print(f"    optimum equals the core's default parameter set: {p == sp.STANDARD}")
        data = b"a" * 4096
        for label, params in (("optimum", p), ("3 + 5 lanes", sp.Params(rate_lanes=3, capacity_lanes=5, rounds=max(ex_best[2], 20)))):
            t0 = time.time()
            d = sp.PoseidonLikeSponge(params=params).update(data).hexdigest()
            print(f"    {label:12s} 4 KiB in {(time.time() - t0) * 1000:6.0f} ms (pure Python)   digest {d[:16]}...")
