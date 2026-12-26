# Long returns from the Kerr throat

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST) · Equal proposer credit · 26 December 2026

Start with [the seven-page note](proof.pdf). Sections 1–5 prove a two-term expansion for the unnormalized tail of the Boyer–Lindquist delay of returning marginally bound timelike geodesics. Section 6 gives checks and scope. Whether a fractional term survives after the next logarithm and constant is the open question.

## Reproduce

Run **sh run.sh** here. A reference run is in [output.txt](output.txt). In a fresh Python 3.12 environment, install the tested numerical packages with

~~~sh
python3 -m pip install python-flint==0.9.0 sympy==1.14.0 mpmath==1.3.0 scipy==1.18.1 numpy==2.5.5 matplotlib==3.11.2
sh run.sh
~~~

Optional rebuilds use **python3 -B figure.py** to redraw [the illustration](throat.png) and **latexmk -pdf proof.tex** with a TeX installation including newtx. The PDF and illustration are already included.

- [check.py](check.py) checks [data.json](data.json). A and K are decimal strings rounded to 30 places. R gives the coefficients on X³, uX², bX, k²X, b², k², uk². Time uses r(2X−b)/Δ, r², r and a²cos²θ. Measure gives the reduced rational multiplier of x²m/d in the absolute Jacobian for (b,k²/2) versus (x,h). Log gives the limiting radial coefficient and three times that coefficient in the volume. The script derives these identities and checks rounded constants, then rejects 21 altered inputs. It does not mechanize the asymptotic estimates.
- [delay.py](delay.py) computes both radial legs by adaptive quadrature, adding the integrated polar term exactly up to numerical rounding. Call delay(x,u,w,phi) with mpmath numbers, using the chart in Section 1. Set working precision high enough to resolve the distance to the capture boundary. The examples test the first radial logarithm.
- [independent.py](independent.py) integrates the second-order radial equation with two signs of Mino time and repeats the leading-volume normalization through numerical double integration. The True flags report tolerance tests.

Numerical tests are diagnostics. The proof uses analytic estimates. See [audit.md](audit.md) for scope and [log.md](log.md) for the development record. Materials released under CC BY 4.0.
