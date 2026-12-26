# Exchange between two giant atoms with high-order decay zeros

[Paper](proof.pdf) · [Checks and scope](audit.md) · [Development record](log.md)

Two emitters couple to alternating sites in a reciprocal Markov waveguide. How strong can their coherent exchange be when individual decay has to vanish to increasingly high order? The paper reduces the limit to a problem about nonnegative sequences with a prescribed Fourier gap. It gives a sharp answer for identical profiles and shows why independent ones can do better.

![Contact amplitudes and finite exchange optima](exchange.png)

## Reproduction

The checks were run with Python 3.12.3, python-flint 0.9.0, mpmath 1.3.0 and NumPy 2.5.5. Use a Python environment with these dependencies and run the commands below from this directory.

```sh
sh run.sh >reproduced.txt
diff -u output.txt reproduced.txt
```

[verify.py](verify.py) enumerates finite designs and encloses the independent trial value. [check.py](check.py) tests altered certificates and performs separate floating-point checks. Use normal Python with assertions enabled. No network access or external data are needed for the checks. To regenerate the figure use `python3 figure.py` with Matplotlib 3.11.2. To rebuild the paper use `latexmk -pdf proof.tex` with TeX Live including newtx.

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal proposer contributions. Text and data under CC BY 4.0. Code under Apache-2.0.
