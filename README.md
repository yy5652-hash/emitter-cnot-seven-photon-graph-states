# Four emitter–emitter CNOTs suffice where a published optimizer archive records five: two seven-photon graph states

**Yi Yu**

Zenodo: [doi:10.5281/zenodo.24696377](https://doi.org/10.5281/zenodo.24696377) (version 1.0; all versions: [doi:10.5281/zenodo.24696376](https://doi.org/10.5281/zenodo.24696376))

Takou, Barnes and Economou released an optimizer for emitter-based generation of photonic graph states, together with an archive of 2000 random seven-photon graphs and the optimized number of emitter–emitter CNOT gates found for each (their Fig. 3). We look at two archived graphs, rows 92 and 73. Both are stored with three emitters and an optimized count of five CNOTs (raw counts seven and eight). For each we give an explicit protocol with three emitters, the archived emission order $1,\dots,7$ and four emitter–emitter CNOTs. We check it exactly, branch by branch, with Gaussian-integer amplitudes. We also prove that four is a lower bound. For row 92 the bound holds in every emission order and for any number of emitters, with arbitrary single-qubit operations, measurements and feed-forward. The other ten archived graphs that are equivalent to row 92 under relabelling and local complementation are also stored with five CNOTs, and each has a verified four-CNOT protocol in its archived order. The lower bound comes from a short tensor-network cut argument: networks of maximum degree three with at most one independent cycle cannot carry the entanglement of a six-qubit absolutely maximally entangled graph state. Scripts and outputs are provided.

**Files**
- `PAPER_emitter.pdf` and `PAPER_emitter.tex`
- `anc/`: scripts, recorded outputs and SHA-256 checksums; see `anc/README.md` for the replay command.

**Review.** AI-assisted reviews only. GPT-6 Pro (OpenAI) and a Claude referee (Anthropic) reviewed the release version; their findings were applied in this version, and both confirmed the final changes. **There has been no human peer review.**

**AI use.** Anthropic Claude Code (Claude Opus 5.5) and OpenAI Codex (GPT-6.2) were used for derivations, scripts, checks and writing; OpenAI ChatGPT (GPT-6 Pro) for referee reports and literature checks; DeepSeek for applying the agreed referee edits. The author is responsible for the content.

**License.** The paper and the README files: [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The scripts and data in `anc/`: MIT (see `LICENSE`).
