import os
import sys
from math import gcd, isqrt

# Product of the odd primes up to 47: one C-speed gcd strips every small
# factor these numbers usually carry, instead of trial-dividing by each.
_SMALL = (3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47)
_PRIMORIAL = 614889782588491410  # 3*5*...*47

# Deterministic Miller-Rabin bases for n < 2**64.
_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    # Callers only pass n coprime to every prime up to 47 (sigma() strips
    # those first, and every divisor it recurses on inherits that), so no
    # small-prime trial division is needed before Miller-Rabin. A composite
    # such n is at least 53*53.
    if n < 2809:
        return n >= 2
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    # Bases 2, 7, 61 decide every n < 2**32; the seven bases decide < 2**64.
    for a in (2, 7, 61) if n < 4294967296 else _BASES:
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1:
                break
        else:
            return False
    return True


def _brent(n):
    """One nontrivial factor of composite n (Pollard rho, Brent cycles)."""
    c = 1
    while True:
        y = (n // 2 + c) % n
        r = 1
        q = 1
        g = 1
        m = 128
        ys = y
        x = y
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                for _ in range(min(m, r - k)):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += m
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
            if g == n:
                c += 1
                continue
        return g


def _collect(n, counts):
    """Add the prime factorisation of n (coprime to primes <= 47) to counts."""
    if n == 1:
        return
    if is_prime(n):
        counts[n] = counts.get(n, 0) + 1
        return
    r = isqrt(n)
    if r * r == n:
        _collect(r, counts)
        _collect(r, counts)
        return
    d = _brent(n)
    _collect(d, counts)
    _collect(n // d, counts)


def sigma(n):
    """Sum of all positive divisors of n, exact (may exceed 2**64)."""
    ans = 1
    # Strip factors of two in one step: sigma(2**e) = 2**(e+1) - 1.
    low = n & -n
    if low > 1:
        ans = (low << 1) - 1
        n //= low
        if n == 1:
            return ans
    # Strip odd small primes via a single gcd against their primorial.
    g = gcd(n, _PRIMORIAL)
    if g > 1:
        for p in _SMALL:
            if g % p == 0:
                term = 1
                power = 1
                while n % p == 0:
                    n //= p
                    power *= p
                    term += power
                ans *= term
                if n == 1:
                    return ans
    counts = {}
    _collect(n, counts)
    for p, e in counts.items():
        if e == 1:
            ans *= p + 1
        else:
            ans *= (pow(p, e + 1) - 1) // (p - 1)
    return ans


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    try:
        names = [f for f in os.listdir(in_dir) if f.endswith(".in")]
    except OSError:
        names = []
    if names:
        name = names[0]
        with open(os.path.join(in_dir, name), "rb") as fh:
            data = fh.read()
    else:
        name = None
        data = sys.stdin.buffer.read()
    nums = data.split()
    cache = {}
    lines = []
    for tok in nums[1:]:
        n = int(tok)
        ans = cache.get(n)
        if ans is None:
            ans = str(sigma(n))
            cache[n] = ans
        lines.append(ans)
    text = "\n".join(lines) + "\n"
    if name is not None:
        os.makedirs(out_dir, exist_ok=True)
        with open(os.path.join(out_dir, name[:-3] + ".out"), "w") as fh:
            fh.write(text)
    else:
        sys.stdout.write(text)


if __name__ == "__main__":
    main()
