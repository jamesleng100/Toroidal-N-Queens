"""Check the two-orbit residue in notes/period_new.md by finite field rank.
Run with python3 experiments/period_new_orbits.py.
"""
from collections import Counter
from itertools import combinations, product

FORMS = ((1, 0), (0, 1), (1, 1), (1, -1))


def rank(p, cases, modulus):
    """Sparse modular row reduction, two p-orbits A=0..p-1 and B=p..2p-1."""
    basis = {}
    for color, label in enumerate(cases):
        if isinstance(label, int):
            edges = [(i, p+(i+label) % p) for i in range(p)]
        else:
            edges = []
            if "A" in label:
                edges.extend((i, 0) for i in range(1,p))
            if "B" in label:
                edges.extend((i+p, p) for i in range(1,p))
            if label == "A=B":
                edges.append((0,p))
        for i,j in edges:
            row = {}
            for axis, a in enumerate(FORMS[color]):
                if a:
                    row[2*i+axis] = a % modulus
                    row[2*j+axis] = -a % modulus
            while row:
                first = min(row)
                mult = row[first]
                if first not in basis:
                    inv = pow(mult, -1, modulus)
                    basis[first] = {z: (inv*a) % modulus for z,a in row.items()}
                    break
                for z,a in basis[first].items():
                    x = (row.get(z,0)-mult*a) % modulus
                    if x:
                        row[z] = x
                    else:
                        row.pop(z, None)
    return len(basis)


def checked_counts(p):
    # One gauge shift sets the first matched offset to 0.
    # Dilation gives factor p-1 at the first nonzero remaining offset.
    contributions, supports = Counter(), Counter()
    for count in (2,3,4):
        for matching in combinations(range(4), count):
            others = [i for i in range(4) if i not in matching]
            for rest in product(["","A","B","AB","A=B"], repeat=4-count):
                if any(count + sum(x in z for z in rest) < 3 for x in "AB"):
                    continue
                for shifts in product(range(p), repeat=count-1):
                    a = next((x for x in shifts if x), 0)
                    if a > 1:
                        continue
                    cases = [None]*4
                    for i,t in zip(matching, (0,)+shifts):
                        cases[i] = t
                    for i,t in zip(others, rest):
                        cases[i] = t
                    base_rank = rank(p, cases, 1000000007)
                    if rank(p, cases, p) == base_rank:
                        continue
                    assert base_rank == 4*p-2
                    assert all(t != "A=B" for t in cases)
                    multiplicity = (p-1) if a else 1
                    weights = (-1)**count
                    for t in rest:
                        weights *= (p-1)**len(t)
                    contributions[count] += multiplicity*weights
                    supports[count] += multiplicity
    assert supports == {2: 12*(p-1), 3: 12*(p-1), 4: (p-1)*(p-3)}
    residue = {k: v % p for k,v in contributions.items()}
    assert residue == {2: -12 % p, 3: -4 % p, 4: 3 % p}
    print(p, "two-orbit weights by matching count", residue,
          "residue", (sum(contributions.values()) * pow(2,-1,p)) % p)


if __name__ == "__main__":
    for prime in (5,7,11,13,17,19,23):
        checked_counts(prime)
