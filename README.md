# PoseidonLikeSponge

> **Experimental research code.** The permutation has had no external cryptanalysis, the
> implementation is not constant time, and nothing here has been audited.
> **Do not use it to protect anything of value.** For real systems use SHA-2 or SHA-3.

PoseidonLikeSponge is a sponge hash over the prime field F_q with q = 2^61 − 1. Its permutation
follows the Poseidon round structure (add constants, power S-box, MDS matrix) with full rounds
only, and it is wrapped in a byte-oriented sponge with explicit framing.

This repository is a design study. It asks three questions and answers them with code that
anyone can run:

1. How should the width and the number of rounds of such a permutation be chosen?
2. Which properties of the construction can be tested directly, and what do those tests show?
3. Do "more width", "parallel copies" or "a network-like shape" buy security that rounds do not?

It does not propose a new standard and it claims no advantage over SHA-3 in software.

## At a glance

| | |
|---|---|
| Field | q = 2^61 − 1 |
| State | 12 lanes (732 bits): 7 rate lanes + 5 capacity lanes |
| Round | add constants → x^17 → 12×12 Cauchy (MDS) matrix |
| Rounds | 20 full rounds (the minimum allowed by the round-number formulas for this width) |
| Rate | 49 bytes per permutation (7 bytes per rate lane) |
| Generic bounds, 32-byte digest | collision 2^128, preimage ≥ 2^152, if the permutation behaves ideally |
| Cost | 4,080 multiplications mod q per permutation, 83 per input byte |
| Implementation | pure Python reference, standard library only |

## Quick start

```
python poseidon_like_sponge.py              # parameters, claims, two digests
python test_poseidon_like_sponge.py         # 30 checks, a few seconds
python test_poseidon_like_sponge.py --full  # adds the exhaustive MDS check (about two minutes)
```

```python
from poseidon_like_sponge import PoseidonLikeSponge, digest

digest(b"abc").hex()
# '8631601599336b243619192f13ba09e6c20ddc7e60fb36c747aff8956d61d931'

h = PoseidonLikeSponge(domain=b"my-protocol/v1", digest_bytes=32)
h.update(b"part one").update(b"part two")
h.hexdigest()
```

The input is bytes. Text must be encoded (and normalised, if needed) by the caller; the hash
does not do it.

## What the tests check

| # | Test | Result |
|---|---|---|
| 1 | Six fixed test vectors | pass |
| 2 | Agreement with a second implementation written separately (40 random cases) | pass |
| 3 | Framing, padding and streaming: look-alike Unicode strings, domain/data boundary, digest length binding, every input length 0..110, all 151 split points of a streamed message | pass |
| 4 | Weak parameters are refused: too few rounds for the width, fewer than 5 capacity lanes, other fields | pass |
| 5 | The 20-round permutation is a bijection (explicit inverse) | pass |
| 6 | The matrix is MDS: all 2,704,155 square submatrices are invertible (`--full`) | pass |
| 7 | Reduced rounds on a scaled field (q = 8191): the degree test distinguishes 1–4 rounds and stops working at 5 | as predicted |
| 8 | State-merge collision attack on scaled copies: cost 2^8.1 with no capacity lane and 2^14.1 with one, against a model of 2^7.8 and 2^14.3 | as predicted |

Tests 7 and 8 are attacks, run at a size where they finish. They show that the two mechanisms
the design relies on (rounds for algebraic degree, capacity lanes for the generic bounds)
behave as the theory says. At full size the degree test alone needs 16 rounds, and the
state-merge attack costs about 2^166.

## What the tests do not show

- **Security of the permutation.** No test here can establish it. The generic bounds above
  hold only if the permutation is indistinguishable from a random one.
- **That 20 rounds are enough.** The number comes from the round-number formulas of the
  Poseidon designers (`calc_round_numbers.py` of the hadeshash project) with zero partial
  rounds and the customary +2 margin. The S-box exponent 17 is outside the tables that
  accompany those formulas, and the cryptanalysis of this family is still moving
  (ePrint 2023/537, 2025/954, 2026/1905). `Params(rounds=36)` buys margin at 150
  multiplications per byte.
- **Preimage resistance of 256 bits.** The capacity is 305 bits, so the generic preimage bound
  is 2^152, not 2^256, and digests longer than 32 bytes do not gain collision resistance
  beyond 152 bits.
- **Side-channel resistance.** Python integer arithmetic is not constant time.
- **Speed.** About 1 KiB in 14–22 ms in pure Python. No optimised implementation exists; at 83
  61-bit modular multiplications per byte it is expected to stay far slower than SHA-3 in
  software. This family of permutations pays off inside arithmetic circuits (zero-knowledge
  proofs), where standard, reviewed instances exist.
- **Fitness as a password or seed KDF.** It is a fast hash.

## Parameter search

`tools/param_search.py` searches (rate lanes, capacity lanes, rounds) for the cheapest
combination that satisfies two constraints: at least 256 bits of capacity, and at least the
number of rounds the formulas require for that width. A genetic algorithm and an exhaustive
search of all 23,040 combinations give the same answer on every run:

| Objective | Optimum | Cost |
|---|---|---|
| Long messages | 7 + 5 lanes, 20 rounds | 83 multiplications per byte |
| 32-byte input | 7 + 5 lanes, 20 rounds | 4,080 multiplications |
| Long messages, margin ×1.8 | 7 + 5 lanes, 36 rounds | 150 per byte |

The search optimises cost under published formulas. It cannot discover security, and it always
chooses the smallest number of rounds the constraint allows.

## Experiments

Each script in `experiments/` and `tools/woven_search.py` tests one tempting idea.
See [`experiments/README.md`](experiments/README.md) for details and measured output.

| Idea | Result |
|---|---|
| A wider state can replace rounds | No. Widths 4 to 24 are all distinguishable up to the same 4 rounds on the scaled field. |
| Parallel copies can replace rounds | No. 1 to 16 parallel copies, outputs added: the same 4 rounds. |
| Rounds that lose information are harder to invert | They are weaker. A non-bijective activation shrinks 63,001 states to 1,063 after 36 rounds; a ReLU-like one shrinks them to 2. |
| A network shape 6 → 30 → … → 30 → 1 is one-way | No. With 3 hidden layers a second input with the same output is found in under a second, with 4 in about a minute. |
| Cross-fed parallel states need fewer rounds | No. More sheets need more rounds, and the best combination is not cheaper than the single state under the same judge. |

## Repository layout

```
poseidon_like_sponge.py        core: parameters, permutation, sponge, claims, cost
test_poseidon_like_sponge.py   tests 1-9 and a BIP-39 demo
tools/param_search.py          genetic + exhaustive search over lanes and rounds
tools/woven_search.py          search over cross-fed parallel states (needs numpy)
experiments/                   five small experiments, one of them with a C helper
docs/DESIGN.md                 specification and design rationale
```

## References

- L. Grassi, D. Khovratovich, C. Rechberger, A. Roy, M. Schofnegger. *Poseidon: A New Hash
  Function for Zero-Knowledge Proof Systems.* USENIX Security 2021.
- hadeshash project, `calc_round_numbers.py` (round-number formulas used in `required_rounds`).
- IACR ePrint 2023/537, 2025/954 and 2026/1905 (algebraic cryptanalysis of Poseidon).
- G. Bertoni, J. Daemen, M. Peeters, G. Van Assche. *On the Indifferentiability of the Sponge
  Construction.* EUROCRYPT 2008.
- A. Joux. *Multicollisions in Iterated Hash Functions.* CRYPTO 2004.
- NIST FIPS 202, *SHA-3 Standard.*

## License

MIT, see [LICENSE](LICENSE).
