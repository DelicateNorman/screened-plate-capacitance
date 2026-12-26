# Does screening increase the capacitance advantage of a circular plate?

**Resolved on 26 December 2026.** The capacitance advantage is strictly increasing for every nondisk. The [Physics Commons review](https://github.com/OpenRSI-Foundation/physics-commons/issues/8541#issuecomment-8093703270) identified Borell’s hitting probability theorem and the rotation averaging argument. We missed this application in the original submission. Our [four-page addendum](resolution.pdf) ([source](resolution.tex)) justifies the thin-plate limit and gives a positive lower bound on the derivative at every positive screening parameter. The proposal was declined.

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST) · equal proposer contributions of 50% each · 26 December 2026

[Fourteen-page paper](proof.pdf) · [Source](proof.tex) · [Audit](audit.md) · [Recorded output](check_output.txt) · [Log](log.md) · [Selected dated excerpts](actions.jsonl)

![Proven bounds in the area and screening plane](regions.png)

For a convex planar conductor of perimeter 2π in a uniform medium, subtract its unit-potential screened capacitance from that of the unit disk. Does this difference ever decrease as inverse screening length increases? The paper gives a pointwise lower bound on the difference, strict derivative bounds in the two extreme regimes for each nondisk, and a uniform derivative gap above 1/20 for plate areas at most 1/3. The orange region marks the range left by the original estimates. The resolution covers it.

## Reproduction

Run `sh run.sh` with assertions enabled. We used Python 3.12.3, python-flint 0.9.0 and mpmath 1.3.0. No external data is needed.

- [verify.py](verify.py) checks 55,000 closed parameter cells with 112-bit real balls. The analytic parts are in Sections 1–8 of the paper.
- [second.py](second.py) recomputes a different enclosure on 70,400 cells at 224 bits, using the beta function, an expansion around the maximum chord length and reciprocal integration.
- [compare.py](compare.py) implements the separate polygon test of Sections 10–12. [sample.json](sample.json) is an example with a positive derivative difference.
- [controls.py](controls.py) checks rejection of 17 wrong or insufficient inputs, one-sided charge handling, scaling and independent quadratures.

Build the paper with `latexmk -pdf proof.tex` using newtx and Helvetica. The optional [figure.py](figure.py) uses Matplotlib and NumPy.

## Testing a proposed reversal

Use `python3 -B compare.py sample.json` and replace the sample argument with your own file. Use quoted rational numbers (integer, fraction or decimal strings) for all physical quantities.

| Field | Meaning |
|---|---|
| k | Positive inverse screening length in input units |
| vertices | Distinct rational coordinate pairs in counterclockwise order, forming a convex polygon with no redundant vertices |
| plate | Trial charges supported inside the polygon |
| disk | Trial charges for the disk centered at the origin, whose radius R equals the polygon perimeter divided by 2π |
| mesh | Positive integer number of subdivisions per coordinate of each bounding square or rectangle |
| bits | Real-ball precision as an integer at least 32 |

Each trial-charge list is nonempty. A row [left, right, bottom, top, mass] describes an axis-parallel rectangle of positive area carrying the stated positive **total mass**, spread uniformly. Patches may overlap. Each list may be rescaled by an arbitrary positive common factor. Plate patches must lie inside the polygon. For the disk upper derivative bound the patches may extend outside the disk. If strict containment of every disk patch is not verified, the program uses zero as the disk derivative lower bound.

The program normalizes the perimeter to 2π. The new screening is kR and the printed bounds are for the derivative difference in normalized units. A strictly negative upper expression would disprove monotonicity. A strictly positive lower expression establishes the sign for that example only. Any overlap with zero is inconclusive. Increase precision to address roundoff, refine observation meshes and subdivide the charge patches to reduce integration errors. A poor trial density may need to be replaced. The checker does not fit the trial charges.

OpenAI Codex (gpt-6.3-astra high) assisted with the question, research, derivations, code, checks and writing. Original text and data CC BY 4.0. Original code Apache-2.0. External sources retain their terms.
