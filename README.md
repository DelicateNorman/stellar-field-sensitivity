# The weakest stellar magnetic signal

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal proposers (50% each, including equal supervision and computing resources).

[24-page note](proof.pdf) · [Source](proof.md) · [Audit](log.md) · [Selected development records](development.jsonl)

Section 1 asks about the worst visibility of an axisymmetric exterior potential field in a continuous weak-field cumulative Stokes V profile, at normalized Gaussian width τ/√L. The limiting rate is open in this submission. All supporting results are for review.

- Sections 3–9: magnetic strip integration, positive lowering, and an alternating coefficient extremizer.
- Sections 10–14: endpoint laws, constraints and the scalar reduction.
- Sections 15–20: strict loss, continuity bounds and the determinant problem.
- Sections 21–24: finite rate tests, what would resolve the question, and literature.

## Checks

Tested with Python 3.12.3 and assertions enabled.

```sh
python -m pip install python-flint==0.9.0 sympy==1.14.0 numpy==2.5.5 scipy==1.18.1
python -B lowering.py
python -B enclose.py
python -B alternate.py
python -B disk.py
```

[lowering.py](lowering.py) checks symbolic identities through degree 18. [enclose.py](enclose.py) uses real balls, moments, a tail bound and inverse powers; see Section 21. At τ=1 the scalar rate at degree 64 lies between 3.85360 and 3.85361. The physical rate for 60 degrees at degree 32 lies between 3.51979 and 3.52001. [alternate.py](alternate.py) checks the low-degree physical rows by a different kernel expansion and principal minors. [disk.py](disk.py) integrates on the disk directly as a floating-point diagnostic. These finite tests cannot decide the infinite-degree limit.

PDF: Pandoc with pdflatex and [layout.tex](layout.tex), A4, 12 pt newtxtext and 1.15 inch margins.

Text and data: [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Code: [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
