# Divisor Sum Sprint: Fastest Python

[![make.fun](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
![rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/lisi359/divisor-sum/rank.svg)
![reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/lisi359/divisor-sum/reward.svg)

Entry for [Divisor Sum Sprint: Fastest Python on make.fun](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3).

`main.py` (Python 3.13, standard library only) reads `/input/<id>.in` and
writes `/output/<id>.out`: sigma(X), the sum of all positive divisors of
each of up to 128 integers below 2^62, one exact integer per line (the sum
can pass 2^64). Small factors are stripped with a single gcd against the
primorial of the odd primes up to 47; primality is the deterministic
seven-base Miller-Rabin test for n < 2^64; composites are split with
Pollard's rho (Brent cycle search, gcd batched every 128 steps, retrying
with the next constant when a cycle closes without a factor), with a
square check for prime powers. Sigma is accumulated multiplicatively from
the factorisation, (p^(e+1) - 1) / (p - 1) per prime power.
Local check: `python3 -P -s main.py < sample.txt`.
