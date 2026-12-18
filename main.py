# Crack 128 Big Numbers — fastest Python factorer entry.
# Numbers stay below 2^62, so deterministic Miller-Rabin with a handful of
# bases decides primality, small factors fall to batched gcd against a
# primorial, and whatever composite remains goes to Brent's Pollard rho.
# Deterministic throughout: the rho polynomial constants walk a fixed list.

import os
from math import gcd

# Product of the primes up to 43: one gcd strips every small factor at once.
SMALL_PRIMORIAL = 2 * 3 * 5 * 7 * 11 * 13 * 17 * 19 * 23 * 29 * 31 * 37 * 41 * 43
SMALL_PRIMES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43)


def is_prime(n):
    if n < 2:
        return False
    for p in SMALL_PRIMES:
        if n % p == 0:
            return n == p
    d = n - 1
    r = 0
    while d % 2 == 0:
        d //= 2
        r += 1
    # The known 7-base set that is exact below 2^64; the first prime bases
    # alone are fooled by strong pseudoprimes such as 341550071728321.
    for a in (2, 325, 9375, 28178, 450775, 9780504, 1795265022):
        if a % n == 0:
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


def pollard_brent(n):
    if n % 2 == 0:
        return 2
    if n % 3 == 0:
        return 3
    for c in (1, 2, 3, 5, 7, 11, 13, 17, 19, 23):
        y = 2
        r = 1
        q = 1
        g = 1
        m = 128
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
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(abs(x - ys), n)
        if g != n:
            return g
    return n


def factor_into(n, out):
    if n == 1:
        return
    if is_prime(n):
        out.append(n)
        return
    d = pollard_brent(n)
    factor_into(d, out)
    factor_into(n // d, out)


def factor(n):
    out = []
    # Strip small primes first: cheap, and it shrinks the rho work.
    g = gcd(n, SMALL_PRIMORIAL)
    while g > 1:
        for p in SMALL_PRIMES:
            while n % p == 0:
                out.append(p)
                n //= p
        if n == 1:
            break
        g = gcd(n, SMALL_PRIMORIAL)
    if n > 1:
        factor_into(n, out)
    out.sort()
    return out


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    names = [name for name in os.listdir(in_dir) if name.endswith(".in")]
    names.sort()
    os.makedirs(out_dir, exist_ok=True)
    for name in names:
        with open(os.path.join(in_dir, name)) as fh:
            data = fh.read().split()
        if not data:
            continue
        count = int(data[0])
        numbers = [int(tok) for tok in data[1:1 + count]]
        lines = [" ".join(str(p) for p in factor(n)) for n in numbers]
        target = os.path.join(out_dir, name[:-3] + ".out")
        with open(target, "w") as fh:
            fh.write("\n".join(lines) + "\n")
        os.chmod(target, 0o644)


if __name__ == "__main__":
    main()
