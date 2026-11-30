"""Independent helpers for the emitter-CNOT check (written from scratch, 2026-11-30).

Conventions
-----------
* Qubits 0,1,2 are the emitters a,b,c.  Photon j (label 1..7) is qubit 2+j.
* A Pauli on NQ qubits is an int: bit q is the X part, bit NQ+q the Z part (phases ignored).
* Single-qubit Cliffords are written as gate strings over {'H','S'} applied left to right.
* The exact simulator keeps unnormalised Gaussian-integer amplitudes (H = [[1,1],[1,-1]]).
"""
from itertools import combinations
import numpy as np

NE = 3            # emitters
NP = 7            # photons
NQ = NE + NP      # qubits
EM = "abc"


def pq(j):
    """qubit index of photon label j (1-based)."""
    return NE + j - 1


# ---------------------------------------------------------------- graphs
def parse_edges(s):
    return [(int(e[0]), int(e[1])) for e in s.split()]


def adj_matrix(edges, n=NP):
    A = np.zeros((n, n), dtype=np.uint8)
    for i, j in edges:
        A[i - 1, j - 1] = A[j - 1, i - 1] = 1
    return A


def gf2_rank(rows):
    """rank over GF(2) of a list of int bit-rows."""
    basis = []
    for r in rows:
        for b in basis:
            r = min(r, r ^ b)
        if r:
            basis.append(r)
    return len(basis)


def cut_rank(A, S):
    """GF(2) rank of the adjacency block A[S, complement]."""
    n = A.shape[0]
    S = sorted(S)
    T = [t for t in range(n) if t not in S]
    rows = []
    for s in S:
        r = 0
        for k, t in enumerate(T):
            if A[s, t]:
                r |= 1 << k
        rows.append(r)
    return gf2_rank(rows)


def prefix_profile(A, order):
    """cut ranks of the prefixes of an emission order (labels 1-based)."""
    return [cut_rank(A, [o - 1 for o in order[:k]]) for k in range(len(order) + 1)]


# ---------------------------------------------------------------- Paulis
def px(q):
    return 1 << q


def pz(q):
    return 1 << (NQ + q)


def symp(p1, p2):
    x1, z1 = p1 & ((1 << NQ) - 1), p1 >> NQ
    x2, z2 = p2 & ((1 << NQ) - 1), p2 >> NQ
    return bin((x1 & z2) ^ (z1 & x2)).count("1") & 1


def graph_stabilisers(edges):
    """unsigned generators K_j = X_j prod_{k~j} Z_k on the photon qubits."""
    nb = {j: set() for j in range(1, NP + 1)}
    for i, j in edges:
        nb[i].add(j)
        nb[j].add(i)
    gens = []
    for j in range(1, NP + 1):
        p = px(pq(j))
        for k in nb[j]:
            p |= pz(pq(k))
        gens.append(p)
    return gens


# Unsigned single-qubit Clifford action on (x,z) bits for a gate string.
def lc_bitmap(gs):
    def act(x, z):
        for g in gs:
            if g == "H":
                x, z = z, x
            elif g == "S":
                z ^= x
            else:
                raise ValueError(g)
        return x, z
    return {(x, z): act(x, z) for x in (0, 1) for z in (0, 1)}


LC6 = ["", "H", "S", "HS", "SH", "HSH"]          # the six unsigned single-qubit Cliffords
TO_Z = {"Z": "", "X": "H", "Y": "SH"}           # gate strings sending that axis to Z


def apply_lc(gens, q, gs):
    m = lc_bitmap(gs)
    out = []
    for p in gens:
        x = (p >> q) & 1
        z = (p >> (NQ + q)) & 1
        nx, nz = m[(x, z)]
        p &= ~((1 << q) | (1 << (NQ + q)))
        p |= (nx << q) | (nz << (NQ + q))
        out.append(p)
    return out


def apply_cnot(gens, c, t):
    out = []
    for p in gens:
        xc = (p >> c) & 1
        zt = (p >> (NQ + t)) & 1
        p ^= xc << t          # X_c -> X_c X_t
        p ^= zt << (NQ + c)   # Z_t -> Z_c Z_t
        out.append(p)
    return out


def apply_cz(gens, a, b):
    out = []
    for p in gens:
        xa = (p >> a) & 1
        xb = (p >> b) & 1
        p ^= xb << (NQ + a)
        p ^= xa << (NQ + b)
        out.append(p)
    return out


def measure_z(gens, q):
    """unsigned stabiliser update for a Z measurement of qubit q (outcome independent)."""
    anti = [i for i, p in enumerate(gens) if (p >> q) & 1]
    if not anti:
        return list(gens)
    i0 = anti[0]
    g0 = gens[i0]
    out = list(gens)
    for i in anti[1:]:
        out[i] ^= g0
    out[i0] = pz(q)
    return out


def subgroup_avoiding(gens, cols):
    """basis of the subgroup of <gens> with no support on the qubits in cols."""
    mask = 0
    for q in cols:
        mask |= (1 << q) | (1 << (NQ + q))
    rows = list(gens)
    piv_rows = []
    rest = []
    # eliminate on the masked bits first
    for r in rows:
        for pr, pb in piv_rows:
            if (r >> pb) & 1:
                r ^= pr
        if r & mask:
            pb = (r & mask).bit_length() - 1
            # reduce existing pivot rows and rest rows
            piv_rows = [((pr ^ r) if (pr >> pb) & 1 else pr, b) for pr, b in piv_rows]
            rest = [(x ^ r) if (x >> pb) & 1 else x for x in rest]
            piv_rows.append((r, pb))
        else:
            rest.append(r)
    # rest rows have no masked support; reduce to a basis
    basis = []
    for r in rest:
        for b in basis:
            r = min(r, r ^ b)
        if r:
            basis.append(r)
    return basis


def rref_key(gens):
    basis = []
    for r in gens:
        for b in basis:
            r = min(r, r ^ b)
        if r:
            basis.append(r)
    # full reduction
    basis.sort(reverse=True)
    changed = True
    while changed:
        changed = False
        for i in range(len(basis)):
            hb = basis[i].bit_length() - 1
            for j in range(len(basis)):
                if j != i and (basis[j] >> hb) & 1:
                    basis[j] ^= basis[i]
                    changed = True
        basis.sort(reverse=True)
    return tuple(basis)


# ---------------------------------------------------------------- exact simulator
class ExactState:
    """unnormalised state vector with Gaussian-integer amplitudes on NQ qubits."""

    def __init__(self):
        self.re = np.zeros(1 << NQ, dtype=np.int64)
        self.im = np.zeros(1 << NQ, dtype=np.int64)
        self.re[0] = 1
        self.nH = 0
        self.idx = np.arange(1 << NQ)

    def copy(self):
        s = ExactState.__new__(ExactState)
        s.re, s.im, s.nH, s.idx = self.re.copy(), self.im.copy(), self.nH, self.idx
        return s

    def _bit(self, q):
        return (self.idx >> q) & 1

    def h(self, q):
        lo = self.idx[self._bit(q) == 0]
        hi = lo | (1 << q)
        for arr in (self.re, self.im):
            a, b = arr[lo].copy(), arr[hi].copy()
            arr[lo], arr[hi] = a + b, a - b
        self.nH += 1

    def s(self, q, dag=False):
        m = self._bit(q) == 1
        r, i = self.re[m].copy(), self.im[m].copy()
        if not dag:
            self.re[m], self.im[m] = -i, r
        else:
            self.re[m], self.im[m] = i, -r

    def x(self, q):
        perm = self.idx ^ (1 << q)
        self.re, self.im = self.re[perm], self.im[perm]

    def z(self, q):
        m = self._bit(q) == 1
        self.re[m] *= -1
        self.im[m] *= -1

    def y(self, q):          # Y = i X Z
        self.z(q)
        self.x(q)
        self.re, self.im = -self.im, self.re.copy()

    def cnot(self, c, t):
        m = self._bit(c) == 1
        perm = np.where(m, self.idx ^ (1 << t), self.idx)
        self.re, self.im = self.re[perm], self.im[perm]

    def cz(self, a, b):
        m = (self._bit(a) & self._bit(b)) == 1
        self.re[m] *= -1
        self.im[m] *= -1

    def project(self, q, outcome):
        m = self._bit(q) != outcome
        self.re[m] = 0
        self.im[m] = 0

    def norm2(self):
        return int((self.re * self.re + self.im * self.im).sum())


def graph_amplitudes(edges):
    """+-1 amplitudes of |G> on photon bit strings y (bit j-1 = photon j)."""
    amp = np.ones(1 << NP, dtype=np.int64)
    for y in range(1 << NP):
        s = 0
        for i, j in edges:
            s ^= ((y >> (i - 1)) & 1) & ((y >> (j - 1)) & 1)
        amp[y] = -1 if s else 1
    return amp


def photon_part(st):
    """amplitudes with all emitters in |0>, indexed by photon bit string."""
    full = np.arange(1 << NP) << NE
    return st.re[full], st.im[full]


def match_graph(st, edges):
    """Return (ok, zcorr) with zcorr a photon bitmask v such that Z^v * state = c * |G> exactly,
    and the emitter-nonzero part of the state is zero."""
    em_nonzero = (st.idx & ((1 << NE) - 1)) != 0
    if np.any(st.re[em_nonzero]) or np.any(st.im[em_nonzero]):
        return False, None
    re, im = photon_part(st)
    g = graph_amplitudes(edges)
    c_re, c_im = re[0] * g[0], im[0] * g[0]
    if c_re == 0 and c_im == 0:
        return False, None
    # find v from single-photon amplitudes: psi(e_j) = c * g(e_j) * (-1)^{v_j}
    v = 0
    for j in range(NP):
        y = 1 << j
        if re[y] == -c_re * g[y] and im[y] == -c_im * g[y] and (c_re or c_im):
            v |= y
    sign = np.array([-1 if bin(y & v).count("1") & 1 else 1 for y in range(1 << NP)], dtype=np.int64)
    ok = np.array_equal(re * sign, c_re * g) and np.array_equal(im * sign, c_im * g)
    return bool(ok), v
