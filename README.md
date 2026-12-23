# Decoding, Fisher information and memory at the entropy threshold of noisy Ramsey readout

Computational supplement by Ching-Ling Hsu. This repository contains simulations and analytical illustrations. It contains no laboratory measurements.

## Reproduce from the repository root

Use Linux with GNU C++, Python 3.12 and at least 1 GB of free memory. Use the supplied block sizes only. The C++ recurrence uses 32-bit counts.

```bash
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
bash reproduce.sh
```

Each invocation builds in a fresh run.* directory. The last step checks every CSV cell against reference/, checks two break-even visibilities and one angular crossing, and checks for four PDF headers. Numeric comparisons use absolute tolerance 1e-9, relaxed to 1e-7 for the optimized p column in visibility.csv. PDF metadata and layout may vary. To check an existing run, use python validate.py followed by its directory path.

## Methods and files

src/analyze.py compares Fisher matrices from exact integer type counts with probability propagation at absolute tolerance 1e-10 and zero relative tolerance. The circuit calculations use complex steps of 1e-18 and centered differences of step 1e-6. Checks on paired information and on derivatives in the offset sweep use absolute tolerance 1e-8. These thresholds are numerical consistency checks.
Seed 20261223. In joint.csv, each row describes a matrix and a setting. The columns field gives the decimal images of successive basis vectors, least significant bit first. The a field denotes the target limiting coordinate or a fixed-p control. MAP and decoder are exact success probabilities for the known-parameter and universal rules. The flag column records a tie. R11, R12, R22 are normalized Fisher matrix entries, low and high its eigenvalues, eta its phase Schur complement. The compressed prefix denotes the count report including ties. grouped.csv gives averages and standard errors across matrices. Different settings reuse the same draws. Circuit labels in gate.py and figures.py use zero-based indices.

The type recurrence counts inputs exactly. Floating-point matrix calculations are checked against independent probability propagation. Finite computations do not establish the limiting theorems. The gate model is a simulated population replacement channel. No laboratory data are included.

The extra field.csv contains the field multiplier in the polynomial basis (low bit for constant term) and normalized matrix statistics at criticality, using seed 30261223. visibility.csv records optimized excitation probabilities and phase-information ratios for the two paired designs. curves.txt includes break-even visibilities. memory.py draws the conceptual family diagram without simulation. Storage rates in Section 5 are analytical statements. All four figure PDFs are required beside the TeX file.

Section 6 and Figure 2 give analytic asymptotic rates. In window.py the finite TV computation uses the same critical draws as Table 1 at m = 0.10. tv.csv measures distance to the uniform string law only. offset.csv contains the six-gate phase FI divided by the centered local reference with known and fitted visibility respectively. Offsets use radians in the phase convention of Section 2. The calculation checks complex-step derivatives against finite differences and verifies even symmetry. window.txt gives the main summaries. No numerical calculation establishes the asymptotic converses.

## Citation and reuse

Cite Ching-Ling Hsu, *Decoding, Fisher information and memory at the entropy threshold of noisy Ramsey readout*, computational supplement, with the full Git commit identifier used. Public access is provided for inspection. No separate reuse license is granted.

## Readout sensitivity and finite-size controls

The runner defaults to python3. Set PYTHON to an interpreter path to override it. The following additional CSVs are generated and verified alongside the original six.

* readout.csv gives the six-CNOT paired FI divided by the local bound and the crossing in flip probability m for each visibility at gate replacement probability 0.001. The optimizer samples 161 equally spaced populations on the physical interval, refines local maxima and solves for a crossing on [0.01, 0.15]. It does not prove global optimality.
* safe.csv gives the probability of a safe true count bin at criticality for m = 0.10 using binomial CDFs and the specified logarithmic width schedule. This is not a simulation error.
* paired.csv uses the same twenty ideal n = 16 mixers as the critical study at m = 0.10, evaluated at p = 0.04. Its R11 is the paired phase fraction at unit visibility.
* scan.csv gives the best nonidentity word found at each sampled m for visibility 0.998 and gate replacement probability 0.001. Breadth-first search visits 20,160 binary invertible linear maps, retaining the first shortest word per map in lexicographic control-target order. The identity achieves ratio 1. Words in the CSV use one-based control-target pairs. Each word is scored on 501 equally spaced p values including both endpoints. Near ties within 1e-12 are immaterial. Selected scores are cross-checked against gate.py. Other decompositions and continuous optima may differ. No claim of impossibility follows from a grid search.
