# Ancillary files for PAPER_emitter.tex

Everything here was written from scratch for the note and runs offline. We used Python 3.12 with numpy 2.5.5 and scipy 1.18.1, and set `OMP_NUM_THREADS=1`. No code from the authors' repository is run. Their Fig. 3 archive `2e3_graphs_np_7_prune_off.mat` (SHA-256 `9504cf00b6c0f230d011faff78f94ff8086b115a4ba2f24666dd1ff9c3ba2a49`) is read only as data with `scipy.io.loadmat`.

```
bash run_all.sh PATH/TO/2e3_graphs_np_7_prune_off.mat
```

Pass the archive path relative to the directory you run the command from, or use an absolute path. The script takes about 30 s. Add `--with-search` to repeat the witness searches, which take a few minutes.

| file | role |
|---|---|
| `emitter_lib.py` | Graph cut ranks over GF(2); unsigned Pauli/stabilizer updates; exact state-vector simulator with unnormalized Gaussian-integer amplitudes |
| `cuts_and_archive.py` | Reads the archive. Prints the records for rows 73 and 92, all cut-rank facts in Lemma 3, and the classes under relabelling and labelled local complementation |
| `search_protocol.py` | Depth-first search over unsigned stabilizer groups for protocols with a given number of emitter-emitter CZ gates (Clifford sub-model). Used only to find protocols |
| `verify_protocols.py` | Exact branch-by-branch check of a protocol. Reports branch probabilities, the Pauli correction for each branch, the count of charged gates and the emission order |
| `protocols/` | Protocol A (`row92_order1234567.txt`), its order-1234756 variant, Protocol B (`row73_order1234567.txt`), the 11 class protocols, and the four-CNOT table from the earlier exploratory notes (`round4_stated_row92_order1234756.txt`, primitive format) |
| `out/` | Outputs of `run_all.sh`. The two `search_row*_b3.txt` files are budget-3 consistency searches that were stopped by hand before completion, so they are inconclusive |
| `SHA256SUMS` | Checksums of the paper and the listed ancillary files, with paths relative to the paper root. Run `shasum -a 256 -c anc/SHA256SUMS` from that directory |

Search format, one operation per line:
- `E e p AX LC` emits photon `p` from emitter `e`. The `AX` axis of `e` is rotated to Z (X: `H`; Y: `S` then `H`), then CNOT e->p, then the rotation is undone. After that the gate word `LC` is applied to the photon, read left to right in time order.
- `CZ e f AXe AXf` is one charged CZ, taken in the rotated axes.
- `M e AX` measures `e` along `AX` and resets it to |0>.

The correction printed by the verifier is a Z-type Pauli on the photons. It is applied by feed-forward at the end.

Some census properties and individual branch probabilities are reported rather than enforced as assertions. Their reported values should be compared with the expected results below.

Expected results:
- Rows 92 and 73 are stored with `ne=3` and `CNOTs_Opt=5`.
- Every one of the 5040 orders of row 92 has maximum prefix cut rank 3.
- `G-7` has cut ranks 1/2/3 on all sets of size 1/2/3.
- No cyclic order of row 73 avoids a rank-3 consecutive triple.
- 11 archive rows are LC+relabel equivalent to row 92, and all are stored with 5.
- Every protocol prints `VERDICT: VERIFIED` with eight branches of probability 1/8.
- Both negative controls fail.
