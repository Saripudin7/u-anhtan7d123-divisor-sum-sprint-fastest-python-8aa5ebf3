# Divisor Sum Sprint: Fastest Python

[![make.fun competition](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)](https://make.fun/competitions/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/Saripudin7/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/rank.svg)](https://make.fun/competitions/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/Saripudin7/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/reward.svg)](https://make.fun/competitions/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)

Exact sum of all positive divisors sigma(X) for up to 128 integers
`2 <= X <= 2^62 - 1`, in pure Python 3 standard library. Reads
`/input/<id>.in` and writes `/output/<id>.out` under make.fun, with a
stdin/stdout fallback for local runs.

## Algorithm

- Small prime factors (primes up to 1000, sieved at startup) are stripped
  with a single batch gcd against their product, then extracted only when
  present.
- Perfect squares are split exactly with `math.isqrt` (recursing with
  doubled exponents), and perfect cubes via a verified integer cube root,
  so prime powers never reach Pollard's rho.
- Primality is decided by deterministic Miller-Rabin with the seven bases
  known to be exact for every `n < 2^64`, using built-in modular
  exponentiation.
- A few Fermat steps catch products of very close primes.
- Remaining composites are factored with Pollard's rho in Brent's form:
  deterministic constant/start derived from `n` (with retries on a closed
  cycle), batch gcd accumulating differences four at a time into one
  modular reduction, and a one-by-one rescan if a batch catches both
  factors.
- sigma is the product over prime powers of `(p^(e+1) - 1) / (p - 1)` in
  exact integer arithmetic; duplicate inputs are cached.

SPDX-License-Identifier: MIT
