# PC-90303 | Adaptive GHZ distillation on dephased Bell networks

[Problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/2938) · [Paper](proof.pdf) · [Proof and references](submission/proof.md) · [Tests](submission/check.py) · [Output](check_output.txt) · [Log](log.md)

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributions (50% each) for supervision and computational resources. Research, proof, code, checks and writing with OpenAI Codex (gpt-6.3-astra xhigh).

**Partial result.** The rate on the equal triangle is exactly $3(1-h_2(p))/2$ with exponentially decaying fidelity above capacity for adaptive circuits using local CNOTs, wire permutations, Pauli gates, zero and plus ancillas, X/Z measurements, discards and arbitrary classical feedback. This holds even with extra local unitaries of uniformly sublinear total arity. Section 9 gives an exact finite-block fidelity at high rates in the base class. The general LOCC question is still open here.

The weighted inequality (3) holds for any network partition. Its proof tracks phase characters across adaptive circuits, fixes only the fair outcomes and varies the phase prior. Equation (5) gives the corresponding all-terminal network rate.

## Reproduction

No official checking program; the proof is for expert review. Run with assertions enabled (Python 3.12.3, NumPy 2.5.5). Build the paper using Pandoc and TeX Live with newtx and sourcesanspro.

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -IB submission/check.py
pandoc submission/proof.md -o proof.pdf -H style.tex -V geometry:margin=20mm -V papersize:a4 -V fontsize=11pt -V fontfamily:newtxtext -V colorlinks=true
~~~

The diagnostic uses an explicit coherent reference, wave functions and finite branch enumeration. Its floating-point comparisons are independent checks, not proofs. The [proposal calibrations](https://github.com/QingyunQian/OpenProblemHunter/blob/50ffd7acec190a02f4d8d46ae61e3d440b2b9e3d/proposals/dephased-bell-triangle-to-ghz-rate/verify.py) can be run separately without arguments using NumPy and SciPy (tested with SciPy 1.18.1).

[Selected technical events](trace/actions.jsonl) include UTC timestamps, searches, preliminary approaches, drafts, a failed diagnostic and its correction. Descriptions are edited and outputs excerpted. Unrelated work and private data are omitted. Empty output means no retained text. The paper supersedes all drafts.

Text and data: [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Code: [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
