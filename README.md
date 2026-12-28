# Diameter, inverse distances and reflected copies

Juan Camilo Osorio Oviedo · 28 December 2026 · Preprint for review

[Paper](diam100.pdf) · [LaTeX source](diam100.tex) · [Research notes](RESEARCH.md) · [Erdős 100](https://erdosproblemaday.com/problem/100)

Let $P$ be a planar set of $n$ points of diameter $D$. Suppose the distinct values of the distances, including zero, are separated by at least one. Write

$$
L=\frac{D}{n^2}\sum_{x\ne y\in P}\frac{1}{|x-y|},
$$

where the sum is over ordered pairs of distinct points. The paper proves

$$
\frac nD\ll L\log(2+L).
$$

This gives the desired linear lower bound for every family with uniformly bounded $L$, including a scale-by-scale ball growth condition with any exponent greater than one. Equally spaced collinear points show that $L$ itself can be unbounded.

A second theorem gives a necessary condition for sublinear diameter. For independent uniform anchors $a,b$ in $P$ and a uniform rotation $R$, with probability at least $1-O((m D^2/n^2)^{1/3})$ there is an orientation-reversing isometry $h$ taking $a$ to $b$ and mapping $m$ points $x$ of $P$, including $a$, back into $P$ with $|h(x)-b-R(x-a)|\le 1/8$. Those points lie in a strip of width $1/8$.

Both results are partial. The unrestricted question remains open here.

## Reproduce the checks

Run the following commands in this directory with Python 3.10 or later and a TeX installation containing the packages imported by the source.

```sh
python -B check.py
latexmk -norc -pdf -interaction=nonstopmode -halt-on-error -outdir=build diam100.tex
```

The script tests every subset of size at least two of a 3 by 3 grid, an equally spaced line, and a narrow noncollinear example with its reflection. It uses six fixed rational rotations per pair of sets. Its integer tests cover 69,762 anchored configurations, including 13,356 with a unique direct extension of the full matching and four with a unique reversing extension. The energy table uses floating point and illustrates two different growth patterns. The proof does not depend on these tests.

## Contributions

Juan Camilo Osorio Oviedo commissioned the work and authorized submission. OpenAI Codex developed the mathematics, text and code. Separate AI agents reviewed the arguments adversarially. No human peer review or proof-assistant verification is claimed.
