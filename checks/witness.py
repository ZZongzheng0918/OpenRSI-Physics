import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from verify import parse, classes, pairs, poles, rooted, pattern, end_vertices, closure

T = parse("125 235 345 146 137 578 679")
S = T
counts, bad = classes(S)
sig = (0, 1, 0, 0, 0, 0, 0)
assert counts[sig] == 1 and sig not in bad
V = end_vertices(S)
[(A, rank)] = [(edges, r) for edges, r in rooted(S) if pattern(S, r) == sig]
assert all("127389456".index(str(i)) < "127389456".index(str(j)) for i, j in A)
assert set(pairs(S)) - poles(S) == {(1,3), (1,4), (2,5), (3,5), (5,7), (6,7)}
print("Sorted triples", S, "signature", sig)
print("Rooted order", sorted(rank, key=rank.get))
for path, walk in [("123","153"), ("134","154"), ("235","215"),
                   ("345","315"), ("785","715"), ("796","716")]:
    i, j = int(path[0]), int(path[-1])
    assert (i, j) in A and walk[0] == path[0] and walk[-1] == path[-1]
    arcs = set(A) - {(i, j)}
    for word, cost in [(path[::-1], 0), (walk, 1)]:
        steps = [(int(a),int(b)) for a,b in zip(word,word[1:])]
        assert all((a,b) in arcs or (b,a) in arcs for a,b in steps)
        assert sum(e in arcs for e in steps) == cost
    D = closure(A, V, (i, j))
    assert D[j][i] == 0 and D[i][j] == 1
    print(i, j, "return", D[j][i], "outward", D[i][j])
