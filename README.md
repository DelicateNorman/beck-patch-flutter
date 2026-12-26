# How wide should a damping patch be under follower loading?

See [proof.pdf](proof.pdf) for the open question, the proposed partial theorem and its supporting derivation. The beam is the zero-tip-mass Beck column with dimensionless follower load one. Does a half-width above the cubic threshold guarantee spectral stability at every positive drag strength for all sufficiently small geometries?

## Reproduction

Run `sh run.sh` from this folder. Compare against output.txt. We used Python 3.12.3, python-flint 0.9.0, SymPy 1.14.0 and mpmath. Leave Python assertions enabled. Run figure.py with NumPy, SciPy and Matplotlib to regenerate nodes.png. Compile proof.tex twice with pdfLaTeX and newtx.

## Strict instability records

Run disk.py with an optional JSON filename, default unstable.json. A nonempty array of objects is required. Use these fields, all mandatory.

- epsilon, s, h and gain give the placement scale, tip distance to center, half-width and total drag. The checker requires 0 < epsilon < 1/2, epsilon/2 < s < epsilon, 0 < h < epsilon/2 and gain > 0. Each record defines its own width coefficient h/epsilon³.
- k is a positive JSON integer used in scaling the state.
- re, im and radius give a complex center and disk radius. Require 0 < radius < 1/2, re > radius and |center| + 1 < k².

Use JSON integers or rational strings accepted by Python Fraction, including decimal strings, except for k. Duplicate keys are rejected. Strict comparisons on intervals may reject valid data at a boundary or with insufficient precision. The checker certifies one unstable zero inside each accepted disk via Section 12. Printed coordinates are rounded centers. Use the file values for the actual disks.

## Additional checks

- constants.py brackets the limiting threshold and checks identities for the boundary equations.
- controls.py alters geometry, scaling, gain, location and record format. All 49 adverse inputs are rejected.
- independent.py propagates spatial exponentials, then separately shoots the direct and adjoint modes from the free end. The last table uses epsilon=s at the midpoint of the two nodes, with h equal to the displayed coefficient times s³. Products are patch averages for shapes with unit hyperbolic part at the tip, multiplied by b⁴.
- audit.md records limitations. The log and selected action excerpts describe the work.

## Credit and reuse

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST) contributed equally as proposers, 50% each, including supervision and computing resources. OpenAI Codex (gpt-6.3-astra high) assisted with research, derivations, checks, programming, graphics and writing.

Original text, data and figures are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
