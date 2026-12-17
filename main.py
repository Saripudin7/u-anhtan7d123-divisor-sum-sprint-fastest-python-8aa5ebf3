# SPDX-License-Identifier: MIT
"""Divisor Sum Sprint: exact sigma(X) for X < 2**62, fastest Python.

Reads /input/<id>.in and writes /output/<id>.out when run by make.fun
(the only file in /input); falls back to stdin/stdout locally.
Input: N, then N integers X. Output: sigma(X) per line.
"""
import os
import sys
from math import gcd, isqrt, prod

# --- small primes up to 1000 (sieve) and their product for batch gcd ---
_sieve = bytearray(b"\x01") * 1001
_sieve[0:2] = b"\x00\x00"
for _i in range(2, 32):
    if _sieve[_i]:
        _sieve[_i * _i :: _i] = b"\x00" * len(_sieve[_i * _i :: _i])
PRIMES = [i for i in range(2, 1001) if _sieve[i]]
SMALL_PRODUCT = prod(PRIMES)
del _sieve, _i

# Deterministic Miller-Rabin bases for every n < 2**64 (Sinclair set).
_MR_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    if n < 2:
        return False
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in _MR_BASES:
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def pollard_brent(n):
    """Return a proper factor of composite n (deterministic retries)."""
    seed = ((n ^ (n >> 33)) * 2685821657736338717) & 0xFFFFFFFFFFFFFFFF
    attempt = 0
    while True:
        c = 1 + (seed + attempt * 1000003) % 1000003
        y = 2 + (seed >> 21) % 1000003 + attempt
        g = 1
        r = 1
        ys = y
        steps = 0
        x = y
        while g == 1 and r <= 4194304:
            x = y
            left = r
            while left >= 4:
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                left -= 4
            while left:
                y = (y * y + c) % n
                left -= 1
            k = 0
            while k < r and g == 1:
                ys = y
                batch = 64 if r < 4096 else 256
                steps = batch if r - k > batch else r - k
                # Batch gcd: accumulate differences four at a time into q,
                # one modular reduction per four steps.
                q = 1
                left = steps
                while left >= 4:
                    y = (y * y + c) % n
                    d = x - y
                    y = (y * y + c) % n
                    d *= x - y
                    y = (y * y + c) % n
                    d *= x - y
                    y = (y * y + c) % n
                    q = q * d * (x - y) % n
                    left -= 4
                while left:
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                    left -= 1
                g = gcd(q, n)
                k += steps
            r <<= 1
        if 1 < g < n:
            return g
        if g == n:
            # A batch product caught both factors (or a zero difference):
            # rescan that batch one difference at a time.
            y = ys
            for _ in range(steps):
                y = (y * y + c) % n
                g = gcd(x - y, n)
                if 1 < g < n:
                    return g
        attempt += 1  # cycle closed without a factor: new constant/start


def collect(n, mult, fac):
    """Add prime exponents of n (times mult) into dict fac."""
    g = gcd(n, SMALL_PRODUCT)
    if g > 1:
        for p in PRIMES:
            if g % p == 0:
                e = 0
                while n % p == 0:
                    n //= p
                    e += 1
                fac[p] = fac.get(p, 0) + mult * e
                while g % p == 0:
                    g //= p
                if g == 1:
                    break
        if n == 1:
            return
    r = isqrt(n)
    if r * r == n:
        collect(r, mult * 2, fac)
        return
    if is_prime(n):
        fac[n] = fac.get(n, 0) + mult
        return
    # Cube of a prime/composite: float root is only a guess, verified exact.
    r = round(n ** (1.0 / 3.0))
    while (r + 1) * (r + 1) * (r + 1) <= n:
        r += 1
    while r * r * r > n:
        r -= 1
    if r * r * r == n:
        collect(r, mult * 3, fac)
        return
    # Fermat: a few steps catch products of very close primes cheaply.
    if n > 1000000000000:
        a = isqrt(n) + 1
        for _ in range(64):
            b2 = a * a - n
            b = isqrt(b2)
            if b * b == b2 and a - b > 1:
                collect(a - b, mult, fac)
                collect(a + b, mult, fac)
                return
            a += 1
    d = pollard_brent(n)
    collect(d, mult, fac)
    collect(n // d, mult, fac)


def sigma(x):
    fac = {}
    collect(x, 1, fac)
    result = 1
    for p, e in fac.items():
        result *= (p ** (e + 1) - 1) // (p - 1)
    return result


def main():
    try:
        names = os.listdir("/input")
    except OSError:
        names = []
    if names:
        name = names[0]
        with open("/input/" + name, "rb") as fh:
            data = fh.read()
    else:
        name = None
        data = sys.stdin.buffer.read()
    nums = list(map(int, data.split()))
    if not nums:
        return
    xs = nums[1 : 1 + nums[0]]
    cache = {}
    out = []
    append = out.append
    for x in xs:
        v = cache.get(x)
        if v is None:
            v = sigma(x)
            cache[x] = v
        append(str(v))
    text = "\n".join(out) + "\n"
    if name is not None:
        out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
        with open("/output/" + out_name, "w") as fh:
            fh.write(text)
    else:
        sys.stdout.write(text)


if __name__ == "__main__":
    main()
