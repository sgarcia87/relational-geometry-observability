"""Finite checks for the point-versus-moment observability note (stdlib only)."""
from collections import defaultdict, Counter
from itertools import combinations, product
from math import prod, comb


def components(n, edges, support):
    groups = [{i} for i in range(n) if i in support]
    for i, j in edges:
        if i not in support or j not in support:
            continue
        a = next(g for g in groups if i in g)
        b = next(g for g in groups if j in g)
        if a is not b:
            groups.remove(a)
            groups.remove(b)
            groups.append(a | b)
    return sorted(map(sorted, groups))


def observation(x, edges):
    return tuple(a*a for a in x) + tuple(x[i]*x[j] for i, j in edges)


def canonical(x, edges):
    y = list(x)
    for g in components(len(x), edges, {i for i, a in enumerate(x) if a}):
        if x[g[0]] < 0:
            for i in g:
                y[i] = -x[i]
    return tuple(y)


def graph_check():
    cases = states = fibres = 0
    for n in range(1, 5):
        pairs = list(combinations(range(n), 2))
        for mask in range(1 << len(pairs)):
            edges = [e for j, e in enumerate(pairs) if mask >> j & 1]
            table = defaultdict(list)
            for x in product((-2, -1, 0, 1, 2), repeat=n):
                table[observation(x, edges)].append(x)
            seen = set()
            for xs in table.values():
                keys = {canonical(x, edges) for x in xs}
                assert len(keys) == 1 and not (keys & seen)
                seen |= keys
                x = xs[0]
                c = len(components(n, edges, {i for i, a in enumerate(x) if a}))
                assert len(xs) == 2**c
            cases += 1
            states += 5**n
            fibres += len(table)
    return cases, states, fibres


def cube_check():
    n = 12
    X = list(product((-1, 1), repeat=n))
    all_edges = list(combinations(range(n), 2))
    block_edges = [e for e in all_edges if e[0]//4 == e[1]//4]
    path_edges = [(i, i+1) for i in range(n-1)]
    for edges, classes, size in [(all_edges, 2048, 2), (block_edges, 512, 8),
                                 (path_edges, 2048, 2), ([], 1, 4096)]:
        C = Counter(observation(x, edges) for x in X)
        assert len(C) == classes and set(C.values()) == {size}
    target = (0, 1, 2, 3)
    A = [x for x in X if prod(x[i] for i in target) == 1]
    B = [x for x in X if prod(x[i] for i in target) == -1]
    assert len(A) == len(B) == 2048
    tested = 0
    for d in range(4):
        for s in combinations(range(n), d):
            assert sum(prod(x[i] for i in s) for x in A) == sum(prod(x[i] for i in s) for x in B)
            tested += 1
    assert sum(prod(x[i] for i in target) for x in A) == 2048
    assert sum(prod(x[i] for i in target) for x in B) == -2048
    # Equality of separate quadratic means does not imply equality of joint quadratic laws.
    a = Counter(observation(x, all_edges) for x in A)
    b = Counter(observation(x, all_edges) for x in B)
    assert not (a.keys() & b.keys())
    assert len(a) == len(b) == 1024
    assert 2**n - 1 - comb(n, 2) == 4029
    assert 2**(n-1) - 1 - comb(n, 2) == 1981
    return tested, len(a), len(b)


def stack_check():
    A = '00001010100110110111'
    B = '00001011001010111011'
    def regs(w):
        r = [0]
        for v in w:
            r.append((r[-1]+2*int(v)-1)%3)
        assert r[-1] == 0
        return r[:-1]
    def profile(r):
        n = len(r)
        c = tuple(tuple(sum((r[(i+d)%n]-r[i])%3 == k for i in range(n))
                        for k in range(3)) for d in range(1, n))
        return min(c, tuple((a, c, b) for a, b, c in c))
    def triple(r, a, b):
        n = len(r)
        def T(u):
            return sum(r[i] == r[(i+u)%n] == r[(i+b)%n] for i in range(n))
        return T(a) if 2*a == b else T(a)+T(b-a)
    def win(w, k, j):
        z = w+w
        return sum(min(z[i:i+k].count('1'), z[i:i+k].count('0')) == j
                   for i in range(len(w)))
    ra, rb = regs(A), regs(B)
    assert profile(ra) == profile(rb)
    assert (win(A, 8, 2), win(B, 8, 2)) == (3, 1)
    assert (triple(ra, 2, 5), triple(rb, 2, 5)) == (4, 5)
    assert (triple(ra, 3, 6), triple(rb, 3, 6)) == (1, 0)
    assert (win(A, 9, 2), win(B, 9, 2)) == (1, 0)
    return 'homometric pair and three extra observations OK'


if __name__ == '__main__':
    print('Graphs, point-state checks, fibres:', graph_check())
    print('Q12: equal low-order moments, disjoint quadratic joint-law supports:', cube_check())
    print(stack_check())
