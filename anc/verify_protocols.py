"""Exact branch-by-branch verification of emitter protocols (written from scratch).

Two input formats are accepted.

(1) search format (output of search_protocol.py), one operation per line:
      E e p AX LC      emit photon p from emitter e: rotate axis AX of e to Z, CNOT e->p,
                       undo the rotation, then apply the gate word LC ('-' = none) to p
      CZ e f AXe AXf   CZ between emitters e,f in the rotated axes (one charged gate)
      M e AX           measure emitter e along AX, reset to |0> (X if outcome 1)
      END
(2) primitive format (one line of whitespace separated tokens), as used in the round-4 note:
      Hq Sq Zq         single-qubit gates (q = a,b,c or a photon label)
      Cxy              CNOT x->y
      Mep P            measure emitter e in Z, reset; if the outcome is 1 apply Pauli P to photon p

Every gate is applied exactly with Gaussian-integer amplitudes.  For every outcome string the
final state is compared, amplitude by amplitude, with |G> up to a Z-type Pauli correction Z^v on
the photons; the correction is reported and is checked to be an affine function of the outcomes.
"""
import sys
from itertools import product
from emitter_lib import (NE, NP, NQ, EM, pq, parse_edges, ExactState, match_graph, TO_Z)


def qubit(tok):
    return EM.index(tok) if tok in EM else pq(int(tok))


def apply_word(st, q, word):
    for g in word:
        if g == "H":
            st.h(q)
        elif g == "S":
            st.s(q)
        else:
            raise ValueError(word)


def inv_word(word):
    out = ""
    for g in reversed(word):
        out += "SSS" if g == "S" else "H"
    return out


def compile_search(lines):
    """turn the search format into a list of primitive operations."""
    ops = []
    for ln in lines:
        f = ln.split()
        if not f or f[0].startswith("#") or f[0] == "END":
            continue
        if f[0] == "E":
            e, p, ax, lc = EM.index(f[1]), int(f[2]), f[3], f[4]
            w = TO_Z[ax]
            ops += [
                ("G", e, w),
                ("CNOT", e, pq(p)),
                ("EMIT", e, p),
                ("G", e, inv_word(w)),
            ]
            if lc != "-":
                ops.append(("G", pq(p), lc))
        elif f[0] == "CZ":
            a, c, axa, axc = EM.index(f[1]), EM.index(f[2]), f[3], f[4]
            ops += [("G", a, TO_Z[axa]), ("G", c, TO_Z[axc]), ("CZ", a, c),
                    ("G", a, inv_word(TO_Z[axa])), ("G", c, inv_word(TO_Z[axc]))]
        elif f[0] == "M":
            e, ax = EM.index(f[1]), f[2]
            ops += [("G", e, TO_Z[ax]), ("MEAS", e, None, None)]
        else:
            raise ValueError(ln)
    return ops


def compile_primitive(text):
    ops = []
    for tok in text.split():
        k = tok[0]
        if k in "HSZ":
            q = qubit(tok[1:])
            ops.append(("G", q, k) if k != "Z" else ("PZ", q))
        elif k == "C":
            x, y = qubit(tok[1]), qubit(tok[2:])
            ops.append(("CNOT", x, y))
            if x < NE and y >= NE:
                ops.append(("EMIT", x, y - NE + 1))
        elif k == "M":
            e = EM.index(tok[1])
            p, P = int(tok[2:-1]), tok[-1]
            ops.append(("MEAS", e, pq(p), P))
        else:
            raise ValueError(tok)
    return ops


def check_model(ops, order):
    """structural checks: emission order, one emission per photon, photon gates only after their
    emission and only single-qubit, charged gates = emitter-emitter two-qubit gates."""
    emitted = []
    charged = 0
    for op in ops:
        if op[0] == "EMIT":
            emitted.append(op[2])
        elif op[0] in ("CNOT", "CZ"):
            x, y = op[1], op[2]
            if x < NE and y < NE:
                charged += 1
            elif x < NE <= y:
                p = y - NE + 1
                assert p not in emitted, "photon used twice"
            else:
                raise AssertionError("photon used as control or photon-photon gate")
        elif op[0] in ("G", "PZ"):
            q = op[1]
            if q >= NE:
                assert (q - NE + 1) in emitted, "photon gate before emission"
    assert emitted == order, (emitted, order)
    return charged


def run(ops, edges):
    meas_idx = [i for i, op in enumerate(ops) if op[0] == "MEAS"]
    # emitters touched after their last measurement get a final Z measurement (free)
    last_use = {}
    for i, op in enumerate(ops):
        if op[0] == "EMIT":
            continue
        for q in op[1:3]:
            if isinstance(q, int) and q is not None and q < NE:
                last_use[q] = (i, op[0])
    final_meas = [e for e, (i, kind) in last_use.items() if kind != "MEAS"]
    nm = len(meas_idx) + len(final_meas)
    results = []
    for outs in product((0, 1), repeat=nm):
        st = ExactState()
        k = 0
        for op in ops:
            kind = op[0]
            if kind == "G":
                apply_word(st, op[1], op[2])
            elif kind == "PZ":
                st.z(op[1])
            elif kind == "CNOT":
                st.cnot(op[1], op[2])
            elif kind == "CZ":
                st.cz(op[1], op[2])
            elif kind == "MEAS":
                m = outs[k]
                k += 1
                st.project(op[1], m)
                if m:
                    st.x(op[1])
                    if op[2] is not None:
                        getattr(st, op[3].lower())(op[2])
        for e in final_meas:
            m = outs[k]
            k += 1
            st.project(e, m)
            if m:
                st.x(e)
        n2 = st.norm2()
        if n2 == 0:
            results.append((outs, 0, st.nH, None))
            continue
        ok, v = match_graph(st, edges)
        results.append((outs, n2, st.nH, v if ok else "FAIL"))
    return results, nm


def affine_check(results, nm):
    """is v(outs) = v0 xor sum_i outs_i w_i on the nonzero branches?"""
    good = [(o, v) for o, n2, _, v in results if n2 and v != "FAIL"]
    if not good:
        return None
    base = dict(good)
    zero = tuple([0] * nm)
    if zero not in base:
        return None
    v0 = base[zero]
    w = []
    for i in range(nm):
        e = tuple(1 if j == i else 0 for j in range(nm))
        w.append(base[e] ^ v0 if e in base else None)
    for o, v in good:
        pred = v0
        for i, b in enumerate(o):
            if b:
                if w[i] is None:
                    return None
                pred ^= w[i]
        if pred != v:
            return None
    return v0, w


def bits_to_labels(v):
    return "".join(str(j + 1) for j in range(NP) if (v >> j) & 1) or "-"


def report(name, ops, edges, order):
    charged = check_model(ops, order)
    results, nm = run(ops, edges)
    nH = results[0][2]
    total = 1 << nH
    print(f"== {name}")
    print(f"   emission order {''.join(map(str, order))}; charged emitter-emitter gates: {charged}; "
          f"measurements: {nm}; Hadamards: {nH}")
    allok = True
    s = 0
    for outs, n2, _, v in results:
        s += n2
        if n2 == 0:
            print(f"   branch {''.join(map(str, outs))}: probability 0")
            continue
        from fractions import Fraction
        prob = Fraction(n2, total)
        flag = "OK" if v != "FAIL" else "FAIL"
        allok &= v != "FAIL"
        print(f"   branch {''.join(map(str, outs))}: probability {prob}; photons = Z[{bits_to_labels(v) if v != 'FAIL' else '?'}] |G>  {flag}")
    from fractions import Fraction
    print(f"   total probability of verified branches: {Fraction(s, total)}")
    aff = affine_check(results, nm)
    if aff:
        v0, w = aff
        print(f"   correction affine in outcomes: Z[{bits_to_labels(v0)}] always, plus "
              + ", ".join(f"Z[{bits_to_labels(x)}] if m{i+1}=1" for i, x in enumerate(w)))
    verdict = allok and s == total
    print(f"   VERDICT: {'VERIFIED' if verdict else 'FAILED'}")
    return verdict, charged


def main():
    edges = parse_edges(sys.argv[1])
    order = [int(c) for c in sys.argv[2]]
    fmt, path = sys.argv[3], sys.argv[4]
    text = open(path).read()
    if fmt == "search":
        ops = compile_search(text.splitlines())
    else:
        ops = compile_primitive(text)
    ok, charged = report(path, ops, edges, order)
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
