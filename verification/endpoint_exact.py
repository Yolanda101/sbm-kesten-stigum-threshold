#!/usr/bin/env python3
"""Exact Bayes overlap for a noiseless balanced three-block SBM on six vertices.

For each observed graph, search all 3**6 predicted label vectors.  Fractions
and integer counts are exact.  No simulation or external package is used.
"""
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, permutations, product
from math import comb, factorial

N, Q = 6, 3
K = N // 2


def edge_masks():
    return {edge: 1 << i for i, edge in enumerate(combinations(range(N), 2))}


def graph_posteriors(truths):
    """Each compatible balanced labeling has the same likelihood at fixed G."""
    masks = edge_masks()
    posteriors = defaultdict(list)
    for idx, labels in enumerate(truths):
        eligible = [mask for (u, v), mask in masks.items() if labels[u] == labels[v]]
        assert len(eligible) == K
        for k in range(K + 1):
            for edges in combinations(eligible, k):
                posteriors[sum(edges)].append(idx)
    return posteriors


def score_table(actions, truths):
    """Return maximum numbers of vertex agreements over label permutations."""
    relabelings = list(permutations(range(Q)))
    label_orbits = [
        {tuple(perm[label] for label in truth) for perm in relabelings}
        for truth in truths
    ]
    return [
        [
            max(sum(u == v for u, v in zip(action, relabeled)) for relabeled in orbit)
            for orbit in label_orbits
        ]
        for action in actions
    ]


def accuracy(rates, p):
    return sum(
        comb(K, k) * p**k * (1 - p)**(K - k) * rate
        for k, rate in enumerate(rates)
    )


def main():
    alphabet = range(Q)
    actions = list(product(alphabet, repeat=N))
    is_balanced = [all(action.count(c) == 2 for c in alphabet) for action in actions]
    truths = [action for action, balanced in zip(actions, is_balanced) if balanced]
    posterior = graph_posteriors(truths)
    scores = score_table(actions, truths)
    assert (len(truths), len(actions), len(posterior)) == (90, 729, 76)

    graph_counts = Counter()
    optimal_rates = defaultdict(set)
    balanced_rates = defaultdict(set)
    optimal_shapes = defaultdict(set)
    for mask, feasible in posterior.items():
        k = mask.bit_count()
        graph_counts[k] += 1
        # Complete the partial matching on the remaining vertices and label
        # its three pairs. All compatible labelings occur exactly once.
        remaining_pairs = K - k
        assert len(set(feasible)) == len(feasible) == (
            factorial(Q) * factorial(2 * remaining_pairs)
            // (2**remaining_pairs * factorial(remaining_pairs))
        )
        totals = [sum(row[i] for i in feasible) for row in scores]
        best = max(totals)
        best_balanced = max(total for total, ok in zip(totals, is_balanced) if ok)
        divisor = len(feasible) * N
        optimal_rates[k].add(Fraction(best, divisor))
        balanced_rates[k].add(Fraction(best_balanced, divisor))
        shapes = {
            tuple(sorted((action.count(c) for c in alphabet), reverse=True))
            for action, total in zip(actions, totals) if total == best
        }
        optimal_shapes[k].add(tuple(sorted(shapes)))

    rates = [Fraction(19, 30), Fraction(5, 6), Fraction(1), Fraction(1)]
    balanced = [Fraction(3, 5), Fraction(7, 9), Fraction(1), Fraction(1)]
    print("balanced latent labels:", len(truths))
    print("estimated label vectors:", len(actions))
    print("distinct observed graphs:", len(posterior))
    for k in range(K + 1):
        expected_graphs = factorial(N) // (factorial(N - 2*k) * 2**k * factorial(k))
        assert graph_counts[k] == expected_graphs
        assert optimal_rates[k] == {rates[k]}
        assert balanced_rates[k] == {balanced[k]}
        assert len(optimal_shapes[k]) == 1
        shapes = next(iter(optimal_shapes[k]))
        print(f"k={k}: graphs={expected_graphs}, optimal={rates[k]}, "
              f"balanced-optimal={balanced[k]}, optimal shapes={shapes}")

    half = Fraction(1, 2)
    assert accuracy(rates, half) == Fraction(107, 120)
    assert accuracy(balanced, half) == Fraction(13, 15)
    print("Bayes accuracy at p=1/2:", accuracy(rates, half))
    print("Best balanced-output accuracy at p=1/2:", accuracy(balanced, half))
    # The Bernstein curve of degree three is the unconditional exact risk for
    # all p. Equality at four distinct points identifies a cubic uniquely.
    for p in map(Fraction, (0, '1/3', '1/2', 1)):
        cubic = (19 + 18*p - 3*p*p - 4*p**3) / 30
        assert accuracy(rates, p) == cubic
    print("Bayes accuracy for 0 <= p <= 1: (19 + 18p - 3p^2 - 4p^3)/30")


if __name__ == "__main__":
    main()
