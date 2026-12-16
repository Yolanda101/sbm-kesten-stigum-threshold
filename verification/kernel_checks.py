"""Exact small kernels and an independent binary finite-n likelihood computation."""

from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import combinations
from math import comb, exp, factorial, pi, sqrt


def pairings(stubs):
    """Enumerate perfect matchings of distinct, labeled half-edges."""
    if not stubs:
        yield ()
        return
    for j in range(1, len(stubs)):
        rest = stubs[1:j] + stubs[j + 1:]
        for tail in pairings(rest):
            yield ((stubs[0], stubs[j]),) + tail


@lru_cache(maxsize=None)
def nonzero_flows(edges, vertices, q):
    """Inclusion-exclusion over zero edges, retaining isolated vertices."""
    total = 0
    for mask in range(1 << len(edges)):
        parent = list(range(vertices))

        def root(v):
            while parent[v] != v:
                v = parent[v]
            return v

        components = vertices
        used = 0
        for i, (v, w) in enumerate(edges):
            if mask & (1 << i):
                used += 1
                x, y = root(v), root(w)
                if x != y:
                    parent[x] = y
                    components -= 1
        total += (-1) ** (len(edges) - used) * q ** (used - vertices + components)
    return total


def kernel_masses(degree, vertices, moduli):
    types = Counter()
    for matching in pairings(tuple(range(degree * vertices))):
        edges = tuple(sorted((a // degree, b // degree) for a, b in matching))
        types[edges] += 1
    stubs = degree * vertices
    assert sum(types.values()) == factorial(stubs) // (2 ** (stubs // 2) * factorial(stubs // 2))
    normalizer = factorial(vertices) * factorial(degree) ** vertices
    return {
        q: Fraction(sum(count * nonzero_flows(edges, vertices, q) ** 2
                        for edges, count in types.items()), normalizer)
        for q in moduli
    }


def binary_coefficients(n, cutoff):
    """Two independent binary replicas reduce to one uniform spin per vertex."""
    pairs = comb(n, 2)
    plain = [0] * (cutoff + 1)
    signed = [0] * (cutoff + 1)
    for plus in range(n // 2 + 1):
        multiplicity = comb(n, plus) * (1 if 2 * plus == n else 2)
        net = pairs - 2 * plus * (n - plus)
        # Multiply by the conditional expected value of the planted pair sign:
        # it equals net/pairs by permutation symmetry.
        prev, curr = 0, 1
        for j in range(cutoff + 1):
            plain[j] += multiplicity * curr
            signed[j] += multiplicity * net * curr
            numerator = net * curr - (pairs - j + 1) * prev
            nxt, remainder = divmod(numerator, j + 1)
            assert remainder == 0
            prev, curr = curr, nxt
    for table, divisor in ((plain, 2**n), (signed, pairs * 2**n)):
        assert all(value % divisor == 0 for value in table)
        table[:] = [value // divisor for value in table]
    return plain, signed


def binary_support_counts(n):
    """Enumerate supports with even degrees or prescribed odd boundary {0,1}."""
    edges = list(combinations(range(n), 2))
    a, b = [0] * (len(edges) + 1), [0] * (len(edges) + 1)
    for mask in range(1 << len(edges)):
        boundary = 0
        for j, (v, w) in enumerate(edges):
            if mask & (1 << j):
                boundary ^= (1 << v) | (1 << w)
        if boundary == 0:
            a[mask.bit_count()] += 1
        if boundary == 3:
            b[mask.bit_count()] += 1
    return a, b


def boundary_integral(power):
    # Midpoint quadrature after x=u^2 removes the integrable singularity.
    steps = 12000
    return sum(2 * ((j + 0.5) / steps) ** power *
               exp(-((j + 0.5) / steps) ** 4 / 3)
               for j in range(steps)) / steps


def main():
    for n in (3, 4, 5, 6):
        assert binary_coefficients(n, comb(n, 2)) == binary_support_counts(n)
    print("Binary replica polynomials match all graph supports for n = 3, 4, 5, 6.")
    for k in (1, 2):
        cubic = kernel_masses(3, 2 * k, (2, 3, 4, 5))
        quartic = kernel_masses(4, k, (2,))[2]
        assert cubic[2] == 0
        if k == 1:
            for q, mass in cubic.items():
                assert mass == Fraction(((q - 1) * (q - 2)) ** 2, 12)
        # H_k/Gamma(2k+1/2) = 1/(sqrt(pi) 6^k k!).
        assert quartic == Fraction(factorial(4*k), 4**(2*k) * factorial(2*k) *
                                   6**k * factorial(k))
        print(f"excess {k}: cubic weights " +
              ", ".join(f"q={q}: {mass}" for q, mass in cubic.items()) +
              f"; binary quartic weight {quartic}")
    print("Binary boundary at D=sqrt(n), r=1; normalized graph and pair squared norms:")
    scale = exp(-0.75) / sqrt(pi)
    for d_cut in (8, 16, 32, 64):
        n = d_cut ** 2
        a, b = binary_coefficients(n, d_cut)
        graph = sum(Fraction(x, n**j) for j, x in enumerate(a))
        pair = sum(Fraction(x, n**j) for j, x in enumerate(b))
        print(f"n={n:4d}, D={d_cut:2d}: {float(graph)/sqrt(d_cut):.7f}, "
              f"{float(n*pair)/d_cut**1.5:.7f}")
    print(f"limiting integrals: {scale*boundary_integral(0):.7f}, "
          f"{2*scale*boundary_integral(2):.7f}")


if __name__ == "__main__":
    main()
