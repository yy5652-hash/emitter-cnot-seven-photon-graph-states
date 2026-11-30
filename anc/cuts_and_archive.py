"""Cut-rank facts and archive census for rows 73 and 92 (written from scratch).

Reads the authors' archived MAT file (data only; no code from the authors' repository is run).
Usage: cuts_and_archive.py PATH_TO/2e3_graphs_np_7_prune_off.mat
"""
import sys
import hashlib
from itertools import combinations, permutations
import numpy as np
import scipy.io
from emitter_lib import parse_edges, adj_matrix, cut_rank, prefix_profile, graph_amplitudes

ROW92 = "13 15 16 24 25 26 27 34 36 37 45 57"
ROW73 = "13 14 15 16 17 23 27 34 37 45 56 67"
N = 7
PAIRS = [(i, j) for i in range(N) for j in range(i + 1, N)]


def edges_of(A):
    return [(i + 1, j + 1) for i, j in PAIRS if A[i, j]]


def mask_of(A):
    m = 0
    for k, (i, j) in enumerate(PAIRS):
        if A[i, j]:
            m |= 1 << k
    return m


def A_of_mask(m):
    A = np.zeros((N, N), dtype=np.uint8)
    for k, (i, j) in enumerate(PAIRS):
        if (m >> k) & 1:
            A[i, j] = A[j, i] = 1
    return A


PERM_TABLES = []
for perm in permutations(range(N)):
    tab = []
    for k, (i, j) in enumerate(PAIRS):
        a, b = sorted((perm[i], perm[j]))
        tab.append(PAIRS.index((a, b)))
    PERM_TABLES.append(tab)


def relabel(m, tab):
    out = 0
    k = 0
    while m:
        if m & 1:
            out |= 1 << tab[k]
        m >>= 1
        k += 1
    return out


def canon(m):
    return min(relabel(m, t) for t in PERM_TABLES)


def local_complement(m, v):
    A = A_of_mask(m)
    nb = [u for u in range(N) if A[v, u]]
    for a, b in combinations(nb, 2):
        A[a, b] ^= 1
        A[b, a] ^= 1
    return mask_of(A)


def lc_orbit(m):
    seen = {m}
    todo = [m]
    while todo:
        x = todo.pop()
        for v in range(N):
            y = local_complement(x, v)
            if y not in seen:
                seen.add(y)
                todo.append(y)
    return seen


def section(t):
    print(f"\n## {t}")


def main():
    path = sys.argv[1]
    data = open(path, "rb").read()
    print("archive sha256", hashlib.sha256(data).hexdigest())
    mat = scipy.io.loadmat(path)
    print("fields n, prune, tryLC =", int(mat["n"][0, 0]), int(mat["prune"][0, 0]), int(mat["tryLC"][0, 0]))
    rows = []
    for r in range(mat["Adj"].shape[1]):
        A = np.array(mat["Adj"][0, r]).astype(np.uint8)
        rows.append((mask_of(A), int(mat["CNOTs"][0, r]), int(mat["CNOTs_Opt"][0, r]), int(mat["ne"][0, r])))
    for r, es in ((92, ROW92), (73, ROW73)):
        m, c, co, ne = rows[r - 1]
        same = m == mask_of(adj_matrix(parse_edges(es)))
        print(f"row {r}: edges {' '.join(f'{i}{j}' for i, j in edges_of(A_of_mask(m)))}  "
              f"matches stated edges: {same}; CNOTs={c} CNOTs_Opt={co} ne={ne}")

    # ---------------- does the stored emitter count match the natural order?
    section("stored emitter counts versus prefix cut rank of the natural order")
    agree_nat = agree_other = 0
    other = (3, 6, 1, 7, 2, 5, 4)
    for m, c, co, ne in rows:
        Am = A_of_mask(m)
        agree_nat += ne == max(prefix_profile(Am, (1, 2, 3, 4, 5, 6, 7)))
        agree_other += ne == max(prefix_profile(Am, other))
    print(f"rows with ne = max prefix cut rank of 1234567: {agree_nat}/{len(rows)}; "
          f"of the control order {''.join(map(str, other))}: {agree_other}/{len(rows)}")

    # ---------------- row 92
    section("row 92: cut ranks")
    A = adj_matrix(parse_edges(ROW92))
    low = [S for S in combinations(range(N), 3) if cut_rank(A, S) < 3]
    print("triples of cut rank < 3:", [''.join(str(s + 1) for s in S) for S in low],
          "ranks", sorted({cut_rank(A, S) for S in low}))
    print("low triples == triples containing {4,7}:",
          set(low) == {S for S in combinations(range(N), 3) if 3 in S and 6 in S})
    widths = {}
    for o in permutations(range(1, N + 1)):
        w = max(prefix_profile(A, o))
        widths[w] = widths.get(w, 0) + 1
    print("max prefix cut rank over all 5040 orders:", widths)
    print("prefix profile of 1234567:", prefix_profile(A, (1, 2, 3, 4, 5, 6, 7)))
    # G - 7
    keep = [0, 1, 2, 3, 4, 5]
    A6 = A[np.ix_(keep, keep)]
    r1 = {cut_rank(A6, S) for S in combinations(range(6), 1)}
    r2 = {cut_rank(A6, S) for S in combinations(range(6), 2)}
    r3 = {cut_rank(A6, S) for S in combinations(range(6), 3)}
    print(f"G-7: cut ranks of singletons {r1}, of all 15 pairs {r2}, of all 20 triples {r3}")
    # <0|_7 |G>  is proportional to |G-7>
    g7 = graph_amplitudes(parse_edges(ROW92))
    sub = g7[[y for y in range(1 << 7) if not (y >> 6) & 1]]
    g6 = graph_amplitudes([(i, j) for i, j in parse_edges(ROW92) if 7 not in (i, j)])[:64]
    print("<0|_7 |G> equals |G-7> amplitude by amplitude:", bool(np.array_equal(sub, g6)))
    print("cut ranks of the 21 pairs of G:", {''.join(str(s + 1) for s in S): cut_rank(A, S)
          for S in combinations(range(N), 2) if cut_rank(A, S) != 2}, "(all others 2)")
    print("photons 4 and 7 are non-adjacent twins:",
          A[3, 6] == 0 and all(A[3, u] == A[6, u] for u in range(N) if u not in (3, 6)))

    # ---------------- row 73
    section("row 73: cut ranks for the archived order 1234567")
    B = adj_matrix(parse_edges(ROW73))
    print("prefix profile of 1234567:", prefix_profile(B, (1, 2, 3, 4, 5, 6, 7)))
    print("cut ranks of all 21 pairs:", {cut_rank(B, S) for S in combinations(range(N), 2)})
    bad = 0
    for rest in permutations(range(1, N)):
        cyc = (0,) + rest
        if not any(cut_rank(B, [cyc[(s + t) % N] for t in range(3)]) == 3 for s in range(N)):
            bad += 1
    print("cyclic orders (720) with NO contiguous triple of cut rank 3:", bad)

    # ---------------- archive classes
    section("archive census (relabelling, and relabelling + local complementation)")
    canon_rows = {}
    for r, (m, c, co, ne) in enumerate(rows, start=1):
        canon_rows.setdefault(canon(m), []).append(r)
    for r, es in ((73, ROW73), (92, ROW92)):
        m0 = mask_of(adj_matrix(parse_edges(es)))
        iso = canon_rows[canon(m0)]
        print(f"rows isomorphic to row {r}: " + ", ".join(f"{x}(Opt={rows[x-1][2]},ne={rows[x-1][3]})" for x in iso))
        orb = lc_orbit(m0)
        orb_can = {canon(x) for x in orb}
        cls = sorted(x for k in orb_can for x in canon_rows.get(k, []))
        if r == 92:
            print(f"  labelled LC orbit size {len(orb)}; archive rows LC+relabel equivalent to row {r}: "
                  + ", ".join(f"{x}(Opt={rows[x-1][2]},ne={rows[x-1][3]})" for x in cls))
        else:
            hist = {}
            for x in cls:
                hist[rows[x-1][2]] = hist.get(rows[x-1][2], 0) + 1
            print(f"  labelled LC orbit size {len(orb)}; {len(cls)} archive rows LC+relabel equivalent "
                  f"to row {r}; histogram of CNOTs_Opt: {dict(sorted(hist.items()))}")
        if r == 92:
            with open("out/row92_class_rows.txt", "w") as f:
                for x in cls:
                    f.write(f"{x} {' '.join(f'{i}{j}' for i, j in edges_of(A_of_mask(rows[x-1][0])))}\n")


if __name__ == "__main__":
    main()
