"""sigma(X), sum of divisors, for up to 128 integers X < 2^62.

Trial division by the primes <= 97, deterministic Miller-Rabin
(valid below 2^64), Pollard-Brent with batched gcd for the rest.
"""
import os
import sys
from math import gcd, isqrt

SMALL = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47,
         53, 59, 61, 67, 71, 73, 79, 83, 89, 97)
BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):  # n odd, > 97, no factor <= 97
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in BASES:
        if a % n == 0:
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


def pollard(n):  # nontrivial factor of odd composite n
    c = 1
    while True:
        y, r, q, g = 2, 1, 1, 1
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                for _ in range(min(128, r - k)):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += 128
            r *= 2
        if g == n:  # batch overshot: walk it back one step at a time
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g < n:
            return g
        c += 1  # this constant closed without a factor; try the next


def factor(n, out):
    if n == 1:
        return
    if is_prime(n):
        out[n] = out.get(n, 0) + 1
        return
    r = isqrt(n)
    if r * r == n:  # perfect square: factor the root, double exponents
        sub = {}
        factor(r, sub)
        for p, e in sub.items():
            out[p] = out.get(p, 0) + 2 * e
        return
    d = pollard(n)
    factor(d, out)
    factor(n // d, out)


def sigma(x):
    fac, n = {}, x
    for p in SMALL:
        if p * p > n:
            break
        while n % p == 0:
            fac[p] = fac.get(p, 0) + 1
            n //= p
    if n > 1:
        factor(n, fac)
    total = 1
    for p, e in fac.items():
        total *= (p ** (e + 1) - 1) // (p - 1)
    return total


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    names = sorted(f for f in os.listdir(in_dir) if f.endswith(".in")) \
        if os.path.isdir(in_dir) else []
    if names:
        with open(os.path.join(in_dir, names[0]), "rb") as f:
            data = f.read()
    else:
        data = sys.stdin.buffer.read()
    nums = list(map(int, data.split()))
    cache, lines = {}, []
    for x in nums[1:1 + nums[0]] if nums else []:
        if x not in cache:
            cache[x] = sigma(x)
        lines.append(str(cache[x]))
    text = "\n".join(lines) + ("\n" if lines else "")
    if names:
        os.makedirs(out_dir, exist_ok=True)
        with open(os.path.join(out_dir, names[0][:-3] + ".out"), "w") as f:
            f.write(text)
    else:
        sys.stdout.write(text)


if __name__ == "__main__":
    main()
