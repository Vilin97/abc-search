# Tighten the gap for B(0.5)

The competition tracks the largest $c$ among coprime positive integer triples
$a+b=c$ with $c^2>\operatorname{rad}(abc)^3$. Call that maximum $B(0.5)$.
The radical is the product of the distinct primes dividing $abc$. The strict
inequality is equivalent to quality greater than 1.5.

![Verified lower and upper bounds over time](bounds.svg)

**[Live standings and exact gap ratio](standings.md)** · [Record history](history.json)

## Two ways to improve the bracket

- **Raise the lower bound $L$.** Submit a triple with $c>L$. Include the
  exact prime factorizations and a certificate that checks primality,
  positivity, $a+b=c$, $\gcd(a,b)=1$, and $c^2>\operatorname{rad}(abc)^3$.
- **Lower the upper bound $U$.** Prove that every triple with $c>U$ fails
  the strict quality test, for some $U$ below the current upper bound.
  Include a complete argument or a checkable proof. For a computational
  proof, include the covered ranges, a reproducible verifier, and a proof that
  the remaining unsearched range contains no qualifying triple. A certified
  exclusion on a finite interval is welcome as a milestone.

Open a pull request with your result, supporting evidence, and the name
you want credited. A reviewer must verify the evidence before the result
enters the standings. The ledger dates new records by acceptance and begins
with the two bounds available when the discovery was certified. Every accepted
record shrinks $U/L$. When $U=L$, the maximum is known exactly.

## Reading the chart

The horizontal axis records acceptance time in UTC. Each line holds its last
verified value until a new record. The vertical axis applies $\log_2$
repeatedly until the result lies in $[1,2)$. Its coordinate is the number
of those steps plus $\log_2$ of the remaining value. One extra level in a
power tower therefore adds one unit. The vertical distance shows the gap on
that scale. The exact ratio $U/L$ is shown separately in the standings.

The initial lower bound comes from the [certified triple](../REPORT.md).
The upper bound uses Theorem A with $\varepsilon=0.5$ and
$N=1+\lceil1/\varepsilon\rceil=3$. The notation $\mathrm{tow}_h(t)$
means $\mathrm{tow}_0(t)=t$ and
$\mathrm{tow}_{h+1}(t)=2^{\mathrm{tow}_h(t)}$.
[Effective $abc$ theorem](https://github.com/openai/math/blob/main/preprints/The-abc-conjecture-December-11-2026/build/main.tex#L2388-L2409) ·
[Independent Lean verification](https://math.mit.edu/~drew/abc/#effectiveabc)

## Updating the standings

After review, append the accepted result to [the ledger](history.json),
advance its `as_of` time, and run `python3 competition/build.py` from the
repository root. Use a decimal string for an integer or
`{"height": 6, "seed": "3000000000000000"}` for a power tower.
The generator checks record order and strict improvement using exact
comparisons. The cited evidence supplies the mathematical certification.
