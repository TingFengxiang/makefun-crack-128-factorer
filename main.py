"""Factor up to 128 integers below 2^62 into primes, fast.

Reads /input/<id>.in and writes /output/<id>.out when the judge
mounts them, otherwise reads stdin and prints. Small factors are
stripped by trial division, primality is deterministic Miller-Rabin
for this range, prime squares split by exact integer square root,
and hard composites split with Pollard-Brent.
"""
import os
import sys
from math import gcd, isqrt

# Deterministic Miller-Rabin bases for n < 2^64
# (covers the whole input range, max 4611686018427387903 < 2^62).
BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def small_primes(limit=1000):
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, int(limit ** 0.5) + 1):
        if sieve[i]:
            sieve[i * i :: i] = b"\x00" * len(sieve[i * i :: i])
    return [i for i, v in enumerate(sieve) if v]


SMALL = small_primes()


def is_prime(n):
    if n < 2:
        return False
    for p in SMALL[:25]:
        if p * p > n:
            return True
        if n % p == 0:
            return n == p
    d = n - 1
    r = 0
    while d % 2 == 0:
        d //= 2
        r += 1
    for a in BASES:
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(r - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def pollard_brent(n, seed=1):
    if n % 2 == 0:
        return 2
    if n % 3 == 0:
        return 3
    y = seed + 1
    c = seed
    m = 512
    g = 1
    r = 1
    q = 1
    while g == 1:
        x = y
        for _ in range(r):
            y = (y * y + c) % n
        k = 0
        while k < r and g == 1:
            ys = y
            for _ in range(min(m, r - k)):
                y = (y * y + c) % n
                q = q * abs(x - y) % n
            g = gcd(q, n)
            k += m
        r <<= 1
        if r > 1 << 22:  # restart with a new polynomial, practically unreachable
            return pollard_brent(n, seed + 1)
    if g == n:
        g = 1
        while g == 1:
            ys = (ys * ys + c) % n
            g = gcd(abs(x - ys), n)
        if g == n:
            return pollard_brent(n, seed + 1)
    return g


def factor(n, out):
    if n == 1:
        return
    if is_prime(n):
        out.append(n)
        return
    root = isqrt(n)
    if root * root == n:
        # Exact square (often a prime square): split without Pollard.
        factor(root, out)
        factor(root, out)
        return
    d = pollard_brent(n)
    factor(d, out)
    factor(n // d, out)


def strip_small_factors(v):
    """Divide out every prime factor up to 1000; return (rest, factors)."""
    rest = v
    factors = []
    for p in SMALL:
        if rest == 1 or p * p > rest:
            break
        while rest % p == 0:
            factors.append(p)
            rest //= p
    return rest, factors


def solve_text(text):
    nums = list(map(int, text.split()))
    if not nums:
        return ""
    count = nums[0]
    values = nums[1 : 1 + count]
    lines = []
    cache = {}
    for v in values:
        hit = cache.get(v)
        if hit is None:
            rest, factors = strip_small_factors(v)
            if rest > 1:
                factor(rest, factors)
            factors.sort()
            hit = " ".join(map(str, factors))
            cache[v] = hit
        lines.append(hit)
    return "\n".join(lines) + "\n"


def main():
    inputs = []
    if os.path.isdir("/input"):
        inputs = sorted(f for f in os.listdir("/input") if f.endswith(".in"))
    if inputs:
        os.makedirs("/output", exist_ok=True)
        for name in inputs:
            with open(os.path.join("/input", name)) as fh:
                result = solve_text(fh.read())
            with open(os.path.join("/output", name[:-3] + ".out"), "w") as fh:
                fh.write(result)
    else:
        sys.stdout.write(solve_text(sys.stdin.read()))


if __name__ == "__main__":
    main()
