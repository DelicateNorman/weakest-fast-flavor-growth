# Minimum peak growth of fast neutrino modes

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal proposers.

The [research note](proof.pdf) treats the least possible peak growth rate among reflected angular populations of prescribed flux and second moment. Its small-flux correction is exponentially small. The exponent is determined by a lattice spacing at small velocities. Whether the correction has a constant prefactor remains open.

![Four positive beams and the resulting scaled growth curve](peaks.png)

## Reproduction

Run `sh run.sh` in a Python environment with NumPy and SciPy. Tested with Python 3.12.3, NumPy 2.5.5 and SciPy 1.18.1. Run without Python optimization for the optional numerical assertions.

- [certify.py](certify.py) uses only the standard library. It verifies [rational data](bench.json) for bounds on the limiting growth, the slope of the dual support line and the strict cut bound. It also rejects seven altered inputs. The test for positivity is described in Section 4.
- Each row of the dual data contains a wave number to growth ratio and a mass. The upper and tilt entries give a velocity and a mass. The second velocity follows from the prescribed mean in Section 4. The last pair contains the constant and linear coefficients of the auxiliary majorant.
- [independent.py](independent.py) evaluates a trial curve, solves the original signed matrix eigenproblem, samples the two trial measures from the rational certificate and compares two forms of the lattice sum. This script supplies numerical checks. The shown lattice spacings are test values and do not specify the unknown optimal spacing.
- See [output.txt](output.txt) for a reference transcript. With Matplotlib 3.11.2 run `python3 -B figure.py` in the source folder to rebuild the illustration. Use `latexmk -pdf proof.tex` with TeX Live including newtx for the paper.

Read the [audit](audit.md) for scope, related questions and independent checks and the [development record](log.md) for the selected trajectory.
