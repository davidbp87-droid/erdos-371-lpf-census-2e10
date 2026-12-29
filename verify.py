#!/usr/bin/env python3
"""Independent checks: brute force by trial division, OEIS/EPAD anchors,
internal consistency of results.txt, negative controls."""
import re, sys
def P(n):
    if n == 1: return 1
    d, best = 2, 1
    while d * d <= n:
        while n % d == 0: best, n = d, n // d
        d += 1 if d == 2 else 2
    return max(best, n)
def level(p, n):
    return (p**4 <= n) + 2*(p*p <= n) + 4*(p**4 <= n**3)
def stats(X):
    ps = [P(n) for n in range(X + 3)]
    pair = sum(ps[n] < ps[n+1] for n in range(1, X + 1))
    perm = [0]*6; tie = 0; joint = [[0]*3 for _ in range(3)]
    order = {(0,1,2):5,(0,2,1):3,(1,0,2):4,(1,2,0):1,(2,0,1):2,(2,1,0):0}
    for n in range(2, X + 1):
        la, lb = level(ps[n], n), level(ps[n+1], n)
        for x in range(3):
            for y in range(3):
                if la >> x & 1 and lb >> y & 1: joint[x][y] += 1
        a, b, c = ps[n], ps[n+1], ps[n+2]
        if a == c: tie += 1
        else:
            rank = tuple(sorted(range(3), key=lambda i: (a,b,c)[i]))
            perm[order[rank]] += 1
    return pair, perm, tie, joint
# brute anchors (OEIS A070089 counts; EPAD x3y4tf at 1e10 checked in results)
assert stats(1000)[0] == 511
assert stats(10000)[0] == 5009
pair, perm, tie, joint = stats(100000)
assert (pair, tie) == (50080, 1), (pair, tie)
assert perm == [16207,16253,16866,16847,17460,16365], perm
print("brute <=100000 PASS", pair, perm, joint)
# parse results.txt
rows = {}
for line in open("results.txt"):
    m = re.match(r"(\d+) (\d+) \[([\d ]+)\] (\d+) \[\[(.*)\]\]", line)
    if m:
        X = int(m.group(1)); rows[X] = (int(m.group(2)),
            [int(v) for v in m.group(3).split()], int(m.group(4)),
            [int(v) for v in re.findall(r"\d+", m.group(5))])
assert rows, "no rows"
anchors = {10**6:500149, 10**7:4999951, 10**8:49997566,
           10**9:499992458, 10**10:4999983167}
for X, v in anchors.items():
    assert rows[X][0] == v, (X, rows[X][0], v)
print("OEIS/EPAD anchors PASS")
for X, (pair, perm, tie, joint) in sorted(rows.items()):
    assert sum(perm) + tie == X - 1, (X, sum(perm), tie)  # triples n=2..X
    assert joint[8] >= joint[4] >= joint[0]
    assert all(joint[i] <= X - 1 for i in range(9))
    # joint marginals monotone in each index
    for i in range(3):
        assert joint[3*i] <= joint[3*i+1] <= joint[3*i+2]
        assert joint[i] <= joint[3+i] <= joint[6+i]
print("consistency PASS rows", sorted(rows))
# negative controls: mutated anchor / perm sum must be caught
try:
    assert rows[10**10][0] == 4999983168; sys.exit("control failed")
except AssertionError: pass
bad = list(rows[max(rows)][1]); bad[0] += 1
assert sum(bad) + rows[max(rows)][2] != max(rows) - 1
print("negative controls PASS")
print("ALL PASS")
