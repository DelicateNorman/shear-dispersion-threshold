# When does a stripe optimize shear dispersion?

We ask whether a shear depending on one coordinate stays globally optimal right up to its first transverse instability, at fixed root mean square speed. The [research note](proof.pdf) gives the precise exponential-moment objective, the elliptic-function family and partial results. The intermediate range of elliptic parameters remains open.

![A stripe and a competing two-coordinate shear below the threshold](flow.png)

## Reproduction

Work from this directory. Tested with Python 3.12.3, python-flint 0.9.0 and SymPy 1.14.0. The Fourier checker alone needs only python-flint.

```sh
sh run.sh > result.txt
diff -u output.txt result.txt
```

- [algebra.py](algebra.py) derives the three positive coefficient vectors in Section 6 and the reduced small-tilt coefficient.
- [fourier.py](fourier.py) checks the fifteen trial polynomials in [examples.json](examples.json) at transverse costs below the critical cost. These illustrate strict improvements in the regime where they are predicted.
- [controls.py](controls.py) tests bad inputs, the exact critical ratio and general phases. [grid.py](grid.py) independently evaluates every archived example by tensor quadrature and the arithmetic-geometric mean.

## Testing a counterexample

Use `python3 -B fourier.py candidate.json` with **one** JSON object. In this mode the ratio must be exactly [1,1]. Take one of the archived objects as a format example. It will fail after changing its ratio to one because the claimed improvement does not persist.

- Each of m, ratio and gain is a pair of integers with a positive denominator. Here m is the elliptic parameter in (0,1), ratio is the transverse cost divided by the critical cost and gain is a strictly positive lower bound on the improvement of the test quotient over the stripe.
- The field encoded by terms is the real **trial function f** of Section 1. Obtain the shear by centering its square and dividing by the standard deviation of that square.
- Each entry [a,b,u,v] gives coefficient u+iv at integer mode (a,b) of exp(i(aX+by)) in the two angle variables. Include only a positive first index, or a zero first index with nonnegative second index. The conjugate partner is implicit. The zero mode must be real. Omit zero coefficients and never repeat a mode. Overall scale is immaterial.
- The script uses exact integer convolution, followed by ball arithmetic at 256 bits. Increase ctx.prec if a comparison is inconclusive. Failure to certify one proposal does not prove optimality.

## Optional numerical explorations

With NumPy 2.5.5, SciPy 1.18.1 and Matplotlib 3.11.2, run the following separately. A single BLAS thread was used during development.

```sh
python3 -B scan.py
python3 -B roundoff.py
python3 -B variation.py
python3 -B build.py
python3 -B figure.py
latexmk -pdf proof.tex
```

The [finite search](scan.py) reports m, ratio, minimum and maximum final gains over six initializations. Numerical optimization results can depend on the platform. Compare [scan.txt](scan.txt) and the more precise [rounded checks](roundoff.txt). The [rounding script](roundoff.py) repeats the optimization and rechecks individual rounded polynomials. The [variation check](variation.py) extracts coefficients by sampling the original objective. The [builder](build.py) writes generated.json. The [figure script](figure.py) reads the archived examples. The PDF uses TeX Live with newtx.

Read the [audit](audit.md), [development record](log.md) and [selected technical excerpts](actions.jsonl).

## Credit and reuse

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST) contributed equally as proposers, 50% each, including supervision and computing resources. OpenAI Codex (gpt-6.3-astra high) assisted with research, derivations, checks, programming, graphics and writing.

Original text, data and figures are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
