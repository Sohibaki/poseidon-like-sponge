# Changelog

## 4.0 — first public release

- 12-lane state (7 rate + 5 capacity lanes), 20 full rounds, 49-byte rate.
- Round order: add constants, S-box, matrix.
- Framing binds format version, parameters, digest length and domain; streaming interface.
- The minimum number of rounds is computed from the state width.
- Test suite: fixed vectors, second implementation, framing and padding, guards, explicit
  inverse, MDS check, reduced-round degree test, state-merge attack on scaled copies.
- Parameter search and five experiments.

Format versions 1 to 3 were internal drafts and were not published. Their digests differ from
those of version 4.
