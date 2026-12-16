# Divisor Sum Sprint: Fastest Python

[![make.fun](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/vedreal/divisor-sprint-01/rank.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/vedreal/divisor-sprint-01/reward.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)

`main.py` (Python 3.13, standard library only) reads `N` (1 to 128) and `N`
integers `X` with `2 <= X <= 2^62 - 1` from the single file in `/input`,
and writes `sigma(X)`, the exact sum of all positive divisors of each `X`,
one per line, to `/output/<id>.out`. With no `/input` directory it falls
back to stdin/stdout for local runs.

## Algorithm

Sigma needs the prime factorisation, and the hard inputs are products of
two primes near `2^31`, so the program spends work in this order:

1. **Small factors by primorial gcd.** The factor 2 comes from the
   trailing-zero count. Odd primes up to 97 are grouped into three chunks;
   one C-speed `gcd(X, chunk product)` per chunk says which small primes
   can divide `X` at all, and only those are trial-divided out with their
   exponents. Primes and hard semiprimes skip trial division almost free,
   instead of paying a Python loop over the primes below 1000.
2. **Squares, cubes, close primes.** `isqrt` takes apart `p^2`, `(pq)^2`,
   `p^4`, ... and a float cube root, corrected and verified exactly, takes
   apart `p^3` and friends, so prime powers never reach Pollard rho. A few
   Fermat steps split products of close primes at once.
3. **Deterministic Miller-Rabin.** Bases 2, 7, 61 below 4,759,123,141;
   2, 3, 5, 7, 11 below 1,152,302,898,747; otherwise the seven bases
   2, 325, 9375, 28178, 450775, 9780504, 1795265022, which decide every
   integer below `2^64`. Strong pseudoprimes and Carmichael numbers are
   judged exactly, and small leftovers are prime by the trial bound.
4. **Pollard rho, Brent form.** The difference product is accumulated
   unreduced over blocks of 32 steps with one gcd per block (no modular
   reduction of the product each step). The polynomial is `x^2 + 7` from
   `y = 2`, not the `x^2 + 1` from 2 that some test numbers are built to
   defeat; a run whose cycle closes without a factor retries with the
   next constant.
5. **Pollard p-1 for the hard remainder.** Rho first runs only up to phase
   `r = 512`, peeling off every composite with a modest factor. A
   composite still standing is probably a product of two large primes, so
   it gets a two-stage p-1 attempt: `gcd(2^lcm(1..2000) - 1, n)`, then the
   result raised to `lcm(1..8000)/lcm(1..2000)` for the 8000 stage (with
   the 4000 stage to separate factors when both `p-1` and `q-1` are
   8000-smooth). In simulation about 20% of 31-bit primes have `p - 1`
   8000-smooth, and for those the factor falls out of a couple of C-speed
   `pow` calls instead of ~sqrt(p) Python rho steps. If p-1 finds nothing,
   rho resumes exactly where it paused, so the attempt costs only the
   `pow` calls.
6. **Sigma and caching.** `sigma` is the product over prime powers of
   `(p^(e+1) - 1) / (p - 1)` in exact Python integers (answers can pass
   `2^64`). Duplicate inputs are answered once; primality and split
   results are cached across numbers that share a leftover factor.

## Benchmarks

Local machine, Python 3.12 (the grader runs 3.13), in-process, best of 7
interleaved runs. "Reference-style" is a local clone of the approach the
kit describes for its reference: trial division by the primes below 1000,
Miller-Rabin to the seven bases, Pollard-Brent with a gcd every 128 steps
and the product reduced mod n each step.

| Public example | This entry | Reference-style |
| --- | ---: | ---: |
| ex1-example (7 numbers) | 22.1 ms | 35.9 ms |
| ex2-edges (23 numbers) | 39.5 ms | 104.0 ms |
| p1-practice (49 numbers) | 81.8 ms | 107.0 ms |
| p2-full (128 numbers) | 71.2 ms | 114.6 ms |

Twenty random products of two 31-bit primes factor in about 412 ms total
(best of 5), about 21 ms each; with the p-1 stages disabled the same set
takes about 569 ms. A naive divisor enumeration is not in the race at all:
it needs about `sqrt(X)` divisions, roughly `2^31` for the hard inputs.

## Tests

- All four public examples (`ex1-example`, `ex2-edges`, `p1-practice`,
  `p2-full`) match the kit reference output byte for byte, run as
  `python3 -P -s main.py`.
- Every integer from 2 to 3000 checked against brute-force divisor sums,
  plus random values up to `10^7` against divisor-pair enumeration.
- Constructed large cases with known sigma: products of two 31-bit primes,
  prime squares and cubes, squares of semiprimes, smooth numbers with
  mixed exponents, and duplicated inputs.
- Edge inputs from the kit, including `2`, `2^61`, `3^39`, `2^62 - 1`, the
  largest prime below `2^62`, strong pseudoprimes (2047, 3215031751,
  341550071728321), a Carmichael number (561), and a sigma past `2^64`,
  all match the reference output.
- The `/input/<id>.in` to `/output/<id>.out` file path is exercised
  directly, and the embedded p-1 exponent constants are verified against
  `math.lcm`.

## License

MIT, see `LICENSE`.
