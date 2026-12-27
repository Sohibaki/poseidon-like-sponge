# Experiments

Each script tests one idea about how to get security "for free". All of them use the same
round structure as the main design. Most run on a scaled field (q = 8191, S-box x^11) so that
the degree test can enumerate a whole lane.

**The degree (zero-sum) test.** Fix all input lanes but one, let that lane take every value of
the field, and add up each output lane. If an output lane is a polynomial of degree below q − 1
in the varying input, its sum is zero. A random function gives a zero sum with probability 1/q.
On the scaled field the degree after r rounds is 11^(r−1), which first exceeds q − 1 at r = 5.

## width_vs_depth.py — does a wider state replace rounds?

```
width  4: layers 1..6 distinguishable = [True, True, True, True, False, False]  -> weak up to 4 layers
width  8: ... -> weak up to 4 layers
width 12: ... -> weak up to 4 layers
width 16: ... -> weak up to 4 layers
width 24: ... -> weak up to 4 layers
```

No. Width sets the size of the hidden state; it does not raise the degree.

## parallel_sheets.py — do parallel copies replace rounds?

P independent copies with their own constants, outputs added.

```
 1 sheet(s): ... -> weak up to 4 layers
 2 sheet(s): ... -> weak up to 4 layers
 4 sheet(s): ... -> weak up to 4 layers
 8 sheet(s): ... -> weak up to 4 layers
16 sheet(s): ... -> weak up to 4 layers
```

No. Adding polynomials of the same degree does not raise the degree.

## lossy_layers.py — are rounds that lose information harder to invert?

q = 251, 2 lanes, all 63,001 states enumerated; number of distinct states after 1, 6 and 36
rounds:

| Activation | 1 round | 6 rounds | 36 rounds |
|---|---|---|---|
| x^3 (bijective) | 63,001 | 63,001 | 63,001 |
| x^2 (not bijective) | 15,876 | 5,108 | 1,063 |
| ReLU-like (upper half → 0) | 15,876 | 182 | 2 |

A round that is not a bijection maps several states to one. That is a collision inside the
permutation, and the damage compounds.

## mlp_attack.py — is a network shape 6 → 30 → … → 30 → 1 one-way?

A feed-forward function over the full-size field with fixed public weights. With five inputs
fixed, the output is one polynomial of degree 17^k in the sixth. The script builds it, finds its
roots for a target output, and checks that the input it found differs from the original one.

| Hidden layers | Degree | Time |
|---|---|---|
| 1 | 17 | < 0.1 s |
| 2 | 289 | < 0.1 s |
| 3 | 4,913 | 0.6 s |
| 4 | 83,521 | about a minute |

With the simple Karatsuba arithmetic used here each extra layer costs roughly a hundred times
more; asymptotically fast polynomial arithmetic would scale almost linearly in the degree.
Six layers (degree 24,137,569) were not run. Independently of the depth, a single 61-bit output
allows collisions after about 2^30.5 evaluations.

Needs numpy and a C compiler:

```
cc -O3 -shared -fPIC -o libpoly.so polylib.c
python mlp_attack.py 1 2 3
```

## ../tools/woven_search.py — do cross-fed parallel states need fewer rounds?

P sheets of 12 lanes; each round, sheet s receives its own S-box outputs through one 12×12
block and those of sheet s−1 through another (the ring is closed). There are no published
round-number formulas for this structure, so the script measures two things and requires
margin × max(D, R) rounds: D, the rounds until every output depends on every input
(P − 1, measured at full size), and R = 16, the rounds until the degree saturates. The model is
checked on the scaled field for every P from 3 to 24.

| Sheets | Minimum rounds (margin 2) | Multiplications per byte |
|---|---|---|
| 3 | 32 | 154.0 |
| 17 | 32 | 135.9 |
| 18 | 34 | 144.2 |
| 19 | 36 | 152.5 |
| 20–24 | 38–46 | — (above the 36-round limit of the search) |

For comparison, the single 12-lane state judged the same way needs 32 rounds and 133.2
multiplications per byte, and 6,528 multiplications for a 32-byte input against 33,408 for the
cheapest woven variant. With the stricter judge (`--judge sum`) only 3 sheets with 36 rounds
remain.

Two cautions. The optimum changes with the judge, which means the result says more about the
judge than about the design. And a single zero sum can occur by chance (probability 1/q per
lane); the script therefore repeats the test with independent inputs and counts only zeros that
repeat in the same lane.
