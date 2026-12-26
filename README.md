# A fourth-root law for tidal recovery from clocks

**Dale James Raymond** · 26 December 2026 · Version 1.0.0

[Published preprint and complete archive (Zenodo)](https://doi.org/10.5281/zenodo.25651887) · [ORCID](https://orcid.org/0009-0001-1682-8529)

This preprint asks how accurately tidal curvature can be recovered from noisy clock reception timestamps under specified vacuum-spacetime and experimental assumptions. Its four sharp cases have leading error $(C+o(1))D_{\rm tide}^{3/4}\delta^{1/4}$ with $C^4=(6/5)\sigma\tau$. The paper distinguishes the classical optimal-recovery ingredients from the claimed physical transfer, matching lower constructions and fixed-class nonconvergence example.

| Case | Leading coefficient C (rounded) |
|---|---:|
| One sense, fixed polarisation basis | 1.0466351394 |
| One sense, arbitrary polarisation | 1.0849573183 |
| Either sense on a line, or any plane direction | 1.2446659546 |
| Nonlinear collisions on one fixed axis | 1.2902389624 |

## Read and reproduce

- [Paper (PDF)](deposit/Fourth_Root_Law_Tidal_Recovery_v1_0_0.pdf) and [standalone LaTeX source](deposit/Fourth_Root_Law_Tidal_Recovery_v1_0_0.tex).
- [Original deposit README](deposit/README.md) and [exact deposit manifest](deposit/MANIFEST.json).
- [Scalar and vector constants](deposit/replay/four_rows/constants_producer.py) and [symbolic collision checks](deposit/replay/collision/collision_cas.py).

The `deposit/` directory mirrors the nine files of the public Zenodo v1.0.0 ZIP; the ZIP itself remains on Zenodo. The following reproduces the symbolic checks using Python 3.12 and SymPy 1.14.0:

```sh
python -m pip install sympy==1.14.0
cd deposit
python replay/run_replay.py
```

The manifest and two producer outputs were verified against the public deposit during repository setup. Replay checks algebraic identities and reproduces recorded output bytes; it is not an independent referee report or a verification of the analytic existence, uniform-remainder or limiting proofs. The sharp general-vacuum coefficient and query complexity remain open.

The manuscript acknowledges generative AI assistance. The deposit is licensed [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
