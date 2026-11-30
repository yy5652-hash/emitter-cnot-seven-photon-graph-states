"""Depth-first search for emitter protocols with few emitter-emitter CZ gates (written from scratch).

Model searched (Clifford sub-model, used only to FIND witnesses; every witness is then
re-checked by the exact state-vector simulator in verify_protocols.py):
  * 3 single-qubit emitters and 7 photons, all starting in |0>;
  * photons are emitted in a fixed order; emission of photon p from emitter e is a CNOT e->p
    whose control axis on e is X, Y or Z, followed by any single-qubit Clifford on p;
  * free: Pauli-axis measurement of an emitter followed by reset to |0>;
  * cost 1: a CZ between two emitters with arbitrary control axes (a CNOT/CZ up to
    single-qubit Cliffords);
  * success: after all photons are emitted, the photons' unsigned stabiliser group equals
    that of |G> (signs are fixed afterwards by Pauli feed-forward on photons).
States are unsigned stabiliser groups; the unsigned update of a measurement does not depend on
the outcome.  Pruning: a stabiliser supported only on already emitted photons must lie in the
target group, because those photons receive no further quantum gates.

Usage: search_protocol.py EDGES ORDER BUDGET   e.g.  "13 15 ..." 1234567 4
Prints a gate list in the text format read by verify_protocols.py, or NONE.
"""
import sys
import resource
MEM_LIMIT = 1800 * 2**20   # bytes; keeps two concurrent runs under 4 GB
from emitter_lib import (NE, NQ, EM, pq, pz, symp, parse_edges, graph_stabilisers, TO_Z, LC6,
                         apply_lc, apply_cnot, apply_cz, measure_z, subgroup_avoiding, rref_key)

def inv_string(gs):
    # inverse of a word in H,S: reverse and replace S by S^3 (H is self-inverse)
    out = ""
    for g in reversed(gs):
        out += "SSS" if g == "S" else "H"
    return out


def main():
    edges = parse_edges(sys.argv[1])
    order = [int(c) for c in sys.argv[2]]
    budget = int(sys.argv[3])
    T = graph_stabilisers(edges)

    def in_T(p):
        return all(symp(p, t) == 0 for t in T)

    def ok_prefix(gens, k):
        unem = [pq(j) for j in order[k:]]
        sub = subgroup_avoiding(gens, list(range(NE)) + unem)
        return all(in_T(p) for p in sub), len(sub)

    def decoupled(gens, e):
        others = [q for q in range(NQ) if q != e]
        return len(subgroup_avoiding(gens, others)) > 0

    memo = {}
    path = []
    nodes = [0]

    def dfs(gens, k, b):
        nodes[0] += 1
        if nodes[0] % 200000 == 0:
            rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss  # bytes on macOS
            print(f"# progress nodes {nodes[0]} memo {len(memo)} maxrss_MB {rss // 2**20}", flush=True)
            if rss > MEM_LIMIT:
                print("# ABORTED: memory guard reached; search incomplete", flush=True)
                sys.exit(3)
        key = (k, rref_key(gens))
        if memo.get(key, -1) >= b:
            return False
        memo[key] = b
        if k == len(order):
            good, dim = ok_prefix(gens, k)
            if good and dim == len(order):
                return True
        if k < len(order):
            p = order[k]
            for e in range(NE):
                for ax, gs in TO_Z.items():
                    g1 = apply_lc(gens, e, gs)
                    g1 = apply_cnot(g1, e, pq(p))
                    g1 = apply_lc(g1, e, inv_string(gs))
                    for lc in LC6:
                        g2 = apply_lc(g1, pq(p), lc)
                        good, _ = ok_prefix(g2, k + 1)
                        if not good:
                            continue
                        path.append(f"E {EM[e]} {p} {ax} {lc or '-'}")
                        if dfs(g2, k + 1, b):
                            return True
                        path.pop()
        for e in range(NE):
            if decoupled(gens, e):
                continue
            for ax, gs in TO_Z.items():
                g1 = apply_lc(gens, e, gs)
                g1 = measure_z(g1, e)          # emitter now carries Z_e: reset frame
                good, _ = ok_prefix(g1, k)
                if not good:
                    continue
                path.append(f"M {EM[e]} {ax}")
                if dfs(g1, k, b):
                    return True
                path.pop()
        if b > 0:
            for a in range(NE):
                for c in range(a + 1, NE):
                    for axa, gsa in TO_Z.items():
                        for axc, gsc in TO_Z.items():
                            g1 = apply_lc(gens, a, gsa)
                            g1 = apply_lc(g1, c, gsc)
                            g1 = apply_cz(g1, a, c)
                            g1 = apply_lc(g1, a, inv_string(gsa))
                            g1 = apply_lc(g1, c, inv_string(gsc))
                            path.append(f"CZ {EM[a]} {EM[c]} {axa} {axc}")
                            if dfs(g1, k, b - 1):
                                return True
                            path.pop()
        return False

    gens0 = [pz(q) for q in range(NQ)]
    found = dfs(gens0, 0, budget)
    print(f"# edges {sys.argv[1]} order {sys.argv[2]} budget {budget} nodes {nodes[0]} memo {len(memo)}")
    if found:
        # emitters still entangled at the end are measured (free); add explicit final measurements
        for line in path:
            print(line)
        print("END")
    else:
        print("NONE")


if __name__ == "__main__":
    main()
