# A Fermi sea before the first click

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal proposer contributions.

[Question and proof](proof.pdf) · [Text](proof.md) · [Development notes](log.md) · [Selected actions](actions.jsonl)

The open question asks for the coefficient of log time after five larger corrections. We prove the expansion up to a bounded multiple of log time and show that the transient and stationary probabilities have a finite positive limiting ratio.

## Reproduction

Tested with Python 3.12.3, python-flint 0.9.0, NumPy 2.5.5, SciPy 1.18.1 and mpmath 1.3.0.

~~~sh
python3 -m pip install python-flint numpy scipy mpmath
sh run.sh
~~~

Compare with [output.txt](output.txt).

* [verify.py](verify.py) uses only python-flint and the standard library. At times 1, 2 and 4 it computes infinite-chain enclosures using Taylor degrees 40, 56 and 84. It uses 384-bit ball arithmetic with a trace-norm error allowance, as detailed in Section 11. Each [bound pair](bounds.json) gives a strict interval in units of 10 to the power minus 12. Nine altered certificates are tested for rejection.
* [audit.py](audit.py) computes matrix exponentials on boxes of radii 32 and 48 using the restriction of the infinite projection in the finite determinant. It checks complementary fillings, four step-kernel normalizations and the bulk integral. At 65 decimal digits it compares the retained powers with the auxiliary Barnes expression, which omits other errors of order log time. This last check does not yield the unknown coefficient for the physical problem.

To rebuild the note use Pandoc, pdfLaTeX and TeX Live with the NewTX and Source Sans fonts.

~~~sh
pandoc proof.md -o proof.pdf -H layout.tex --pdf-engine=pdflatex -V geometry:margin=1.06in -V papersize:a4 -V fontsize=12pt -V colorlinks=true -V fontfamily=newtxtext
~~~

Text and data under CC BY 4.0. Code under Apache-2.0.
