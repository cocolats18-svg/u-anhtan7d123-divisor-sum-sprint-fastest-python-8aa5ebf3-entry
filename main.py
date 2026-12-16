"""Divisor Sum Sprint: sigma(X) for up to 128 integers below 2^62.

Per number: one gcd against the primorial of the primes below 1000 strips
every small factor (far cheaper than 168 trial divisions); a square check
settles prime squares without factoring; tiered deterministic Miller-Rabin
(the seven-base set that decides every integer below 2^64, with smaller
proven base sets below their thresholds) certifies primes; Brent's variant
of Pollard's rho, batched four steps between reductions and started from
constants derived from the number itself, splits the rest.  Sigma is the
product over prime powers of (p^(e+1) - 1) / (p - 1).
"""
import os
from math import gcd, isqrt

SMALL = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59,
         61, 67, 71, 73, 79, 83, 89, 97, 101, 103, 107, 109, 113, 127, 131,
         137, 139, 149, 151, 157, 163, 167, 173, 179, 181, 191, 193, 197,
         199, 211, 223, 227, 229, 233, 239, 241, 251, 257, 263, 269, 271,
         277, 281, 283, 293, 307, 311, 313, 317, 331, 337, 347, 349, 353,
         359, 367, 373, 379, 383, 389, 397, 401, 409, 419, 421, 431, 433,
         439, 443, 449, 457, 461, 463, 467, 479, 487, 491, 499, 503, 509,
         521, 523, 541, 547, 557, 563, 569, 571, 577, 587, 593, 599, 601,
         607, 613, 617, 619, 631, 641, 643, 647, 653, 659, 661, 673, 677,
         683, 691, 701, 709, 719, 727, 733, 739, 743, 751, 757, 761, 769,
         773, 787, 797, 809, 811, 821, 823, 827, 829, 839, 853, 857, 859,
         863, 877, 881, 883, 887, 907, 911, 919, 929, 937, 941, 947, 953,
         967, 971, 977, 983, 991, 997)
BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
PRIMORIAL = 1
for _p in SMALL:
    PRIMORIAL *= _p
del _p


def is_prime(n):
    # Caller guarantees n > 1000 with no prime factor below 1000.
    if n < 1373653:
        bases = (2, 3)
    elif n < 4759123141:
        bases = (2, 7, 61)
    elif n < 2152302898747:
        bases = (2, 3, 5, 7, 11)
    elif n < 3474749660383:
        bases = (2, 3, 5, 7, 11, 13)
    else:
        bases = BASES
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in bases:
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


def rho(n):
    # Brent cycle search; the polynomial and start derive from n (splitmix
    # style) so no single planted (c, start) pair can stall every number,
    # and a failed cycle retries with the next constant.  Differences are
    # multiplied into q four at a time between reductions mod n, and the
    # gcd is taken once per 256 steps.
    z = (n ^ (n >> 30)) * 0xBF58476D1CE4E5B9 & 0xFFFFFFFFFFFFFFFF
    c = 1 + z % 100003
    y_start = 2 + (z >> 17) % 1000003
    while True:
        y = y_start
        r = 1
        q = 1
        g = 1
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                lim = r - k
                if lim > 256:
                    lim = 256
                i = 0
                while i < lim:
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    q %= n
                    i += 4
                g = gcd(q, n)
                k += 256
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if g != n:
            return g
        c += 1
        y_start += 1


def factor(n, out, mult=1):
    # n > 1, no prime factor below 1000.  Squares are unwound by doubling
    # the exponent multiplier instead of factoring the root separately.
    while True:
        r = isqrt(n)
        if r * r == n:
            n = r
            mult <<= 1
            continue
        if is_prime(n):
            out[n] = out.get(n, 0) + mult
            return
        d = rho(n)
        factor(d, out, mult)
        n //= d
        if n == 1:
            return


def sigma(n):
    if n == 1:
        return 1
    fac = {}
    g = gcd(n, PRIMORIAL)
    if g > 1:
        # g is the squarefree kernel of n's small part; walk the small
        # primes only until g is exhausted (its leftover, once p*p > g,
        # is itself prime).
        for p in SMALL:
            if g == 1:
                break
            if p * p > g:
                p = g
                g = 1
            elif g % p:
                continue
            else:
                while g % p == 0:
                    g //= p
            e = 0
            while n % p == 0:
                n //= p
                e += 1
            fac[p] = e
    if n > 1:
        factor(n, fac)
    total = 1
    for p, e in fac.items():
        total *= (p ** (e + 1) - 1) // (p - 1) if e > 1 else p + 1
    return total


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = [f for f in os.listdir(in_dir) if f.endswith(".in")][0]
    with open(os.path.join(in_dir, name), "rb") as fh:
        nums = list(map(int, fh.read().split()))
    cache = {}
    lines = []
    for x in nums[1:1 + nums[0]]:
        v = cache.get(x)
        if v is None:
            v = sigma(x)
            cache[x] = v
        lines.append(str(v))
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, name[:-3] + ".out"), "w") as fh:
        fh.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
