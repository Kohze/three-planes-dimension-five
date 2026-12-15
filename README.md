# The spectrum of approximation by three-planes in dimension five

Robin Gounder and Samuel Schmidt · 15 December 2026

[Preprint and reproducibility package · v1.0.0](https://github.com/Kohze/three-planes-dimension-five/releases/tag/v1.0.0)

The preprint gives a nine-arc classification of the joint spectrum for three-planes in dimension five. The supporting programs check finite inequalities, polynomial certificates and examples. The return and limiting arguments are written proofs. This preprint has not been independently peer reviewed.

[Read the paper](output/pdf/The-Spectrum-of-Approximation-by-Three-Planes-in-Dimension-Five.pdf) · [LaTeX source](The-Spectrum-of-Approximation-by-Three-Planes-in-Dimension-Five.tex) · [Expected output](checks.txt)

## Main results

1. A finite list of polynomial inequalities decides membership in the classical joint spectrum of uniform and ordinary approximation by three-planes in dimension five.
2. The lower boundary is continuous with nine successive arcs. The two gaps in the quadratic formula each require a short and a long return.
3. At each internal crossing the neighboring ordinary exponent of approximation by four-planes has exactly two possible values. The allowable period dilations form two multiplicatively independent geometric progressions.
4. A separate four-form example fails closure under coordinatewise minimum. It does not assert minimality.

## Verification

The verification was tested on Python 3.11.5. Run the following in this folder with normal assertions enabled.

```
python verify_files.py
python -m pip install sympy==1.14.0
python -B verify.py
python -B membership.py 5 10
```

The membership program accepts two integers, decimal strings or fractions for finite a and b. The example is on the boundary. The norm calculation alone requires SymPy. To check the main theorem with standard Python run check_first.py, check_second.py and cover.py in sequence. The first two use rational interval arithmetic, with explicit derivative formulas in the first script and interval differentiation in the second. The third converts 96 inequalities to Bernstein coefficients over four intervals. All 672 coefficients must be positive.

The program replay.py reads the printed data in the LaTeX source, cross-checks the four families and reconstructs 164 rational periods with 5,494 individual moves. The 1,201 sample quotients in the same file exercise the membership program. These finite samples supplement the proofs. The script rank_four.py checks strict separation in the final corollary.

Run `python build.py` for the PDF. This requires XeLaTeX with Times New Roman and the packages in the preamble. It uses three passes and rejects unresolved references or overflow. The figure is embedded in the LaTeX source. Rebuilding can change PDF metadata. Check the original manifest before rebuilding.

The code does not mechanize the full proof. The return lemmas, equality and limiting arguments, and transfer from systems to arithmetic use the written proofs and published results. There is no Lean claim for this manuscript.
