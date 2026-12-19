# Dyadic replica bounds from stabilizer matrix pencils

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributions. [Physics Commons PC-90331](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90331).

[Paper](proof.pdf) · [Source](submission/proof.md) · [Tests](check_output.txt) · [Research log](log.md) · [Selected technical record](trace/actions.jsonl)

Partial result on five-party absolutely maximally entangled states, with k prime-dimensional systems per party in the usual prime-field Pauli stabilizer model. For all powers of two n ≥ 2 we prove the proposed absolute replica bound in odd characteristic, for k = 1 or 2 in characteristic two, and for a computable range of binary stabilizers at larger k. See §1 for the condition and §8 for the intermediate estimate. The general tensor question remains open.

The proof uses the stabilizer projector overlap, a degree bound for alternating pencils and either Fourier diagonalization or two successive truncated-variable estimates. The endpoint in §8 also uses D. Titov's additive-support result [#3283](https://github.com/OpenRSI-Foundation/physics-commons/issues/3283).

## Verification

No official checking program is specified. The proof does not rely on finite tests. For the auxiliary tests, from the root use Python 3.12.3 with assertions enabled and no third-party modules:

```sh
python3 -I -B submission/binary.py
python3 -I -B submission/odd.py
python3 -I -B submission/controls.py
```

- **binary.py** builds the four homogeneous shifts for the full stabilizer pencil. It independently compares physical graph equations for the five-cycle through n=8 and the second graph through n=4. It includes the ququart equality example, a product at the subspace threshold and a broken-marginal negative control.
- **odd.py** uses all n-th roots in the field of order 17 for n=2,4,8 and compares direct periodic equations for two graphs at smaller sizes. Signed excesses include negative terms. The reported K is an intersection dimension, not the phase of a contraction.
- **controls.py** includes a repeated-row regression, 600 comparisons with different elimination, moving-kernel and rank-drop controls on alternating pencils, and integer checks of the bound. It imports the definitions in odd.py by executing it again with its output captured.

PDF rebuild with Pandoc and TeX Live (New TX):

```sh
pandoc submission/proof.md -o proof.pdf -H style.tex -V geometry:margin=20mm -V papersize:a4 -V fontsize=11pt -V colorlinks=true -V fontfamily:newtxtext
```

OpenAI Codex (gpt-6.3-astra xhigh) for mathematical research, proof, code, verification and writing. Both listed contributors provided supervision and computing resources. Text and data CC BY 4.0; code Apache-2.0. External works retain their own terms.
