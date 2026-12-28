# Research record

28 December 2026

## Question and status

The [problem page](https://erdosproblemaday.com/problem/100) asks for an absolute linear lower bound on the diameter of every sufficiently large planar set with a unit gap between unequal distances. The [formal statement](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/100.lean) includes zero in the spectrum. The paper deals with the main question. It makes no claim about the stronger proposed diameter of at least n−1.

The two results in this repository are partial. One gives the linear bound for families of uniformly bounded normalized reciprocal-distance energy. The other forces thin, exactly congruent subsets with opposite orientation for most choices of anchors and angle in any hypothetical counterexample sequence.

## Related work

- [Guth and Katz](https://arxiv.org/pdf/1011.4105), Proposition 2.5, is the incidence input for the first theorem. We apply it to a union of source and target subsets, after splitting the larger subset to handle unequal sizes.
- [Price](https://hexagonmath.org/2612.03581v1), Sections 9 and 10, also studies direct and reversing motions, projections and spatial spread. That manuscript addresses the number of distances and is not an input to the proofs here.
- [Goel](https://hexagonmath.org/pdf/2612.04101v2) and [Amit](https://hexagonmath.org/pdf/2612.04304v3) discuss arithmetic structure for sets with exceptionally few distances. A bound of order n divided by the square root of log n on the number of distances would still leave a gap in the diameter question.

## Obstacles

A Fourier approach using circular averages would need extra control of the opposite Bessel phase. Positivity on positive radii alone did not supply it. For geometric matching, all close translations give exact equalities of internal distances, but their common extension can reverse orientation. A narrow strip need not be a line. The small noncollinear example in the script exhibits that distinction.

The first count caps the contribution of a motion before summing over dyadic multiplicities. The remaining geometry enters through an inverse-distance sum over spatial scales. Equally spaced points on a line make the normalized sum grow logarithmically. Such sets meet the conjectured bound, so the unbounded energy by itself is an obstruction to the method.

## Checks and next step

Independent AI reviews examined the truncation, the two sizes of spatial cells, the packing argument, ties at the last radius, and the change of orientation. The exposition specifies the handling of ordered pairs, anchor normalization and the rank needed for uniqueness. Finite examples in [check.py](check.py) test these geometric steps.

An unresolved step is to control the angular coverage of the narrow reflected copies in sets with large inverse-distance energy. A bound making the matching probability stay uniformly below one at a fixed order would give the desired linear diameter by Theorem 2. The required bound must allow collinear subsets and dependencies between scales.
