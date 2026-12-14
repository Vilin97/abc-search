# Discovery of an abc triple of quality 1.519559806450413…

The search found the following triple on 14 December 2026 at 09:49 UTC.
It sets the starting lower bound for the [B(0.5) competition](competition/README.md).

| Term | Integer | Prime factorization |
| --- | ---: | --- |
| a | 27988912741646175895027712 | 2⁶⁵ × 13² × 67² |
| b | 187591496752050873621328125 | 3³ × 5⁷ × 17² × 19 × 503⁶ |
| c | 215580409493697049516355837 | 7¹⁷ × 359³ × 20029 |

The radical R = rad(abc) is **213678916211268690**. The exact difference
c² − R³ is **36718615863277185115329002957080281959360594311061569**,
and c exceeds **613474845886230468750**. The quality log(c)/log(R),
rounded to 60 significant digits, is
**1.51955980645041324790179313326631657937396166450237830182459**.

## Verification

The following standard-library Python certificate checks primality by trial
division and verifies all the integer conditions. The factorizations and
conditions were independently checked in PARI/GP and proved in Lean 4.36.0.
Rational bounds for the logarithms verified the reported rounding.

```python
from math import gcd, isqrt, prod

factors = [
    [(2, 65), (13, 2), (67, 2)],
    [(3, 3), (5, 7), (17, 2), (19, 1), (503, 6)],
    [(7, 17), (359, 3), (20029, 1)],
]
primes = {p for row in factors for p, _ in row}
assert all(p >= 2 and all(p % d for d in range(2, isqrt(p) + 1)) for p in primes)
a, b, c = (prod(p**e for p, e in row) for row in factors)
assert (a, b, c) == (27988912741646175895027712,
                     187591496752050873621328125,
                     215580409493697049516355837)
assert min(a, b, c) > 0 and a + b == c and gcd(a, b) == 1
r = prod(primes)
assert r == 213678916211268690 and c > 613474845886230468750
assert c**2 - r**3 == 36718615863277185115329002957080281959360594311061569 > 0
print("Verified")
```

## Discovery and novelty

The winning S-unit search reduced a lattice of signed exponents on
2, 3, 5, 11, 13 and 17, allowed three additional prime powers, and matched
sums and differences modulo 7¹⁵. The winning sum is divisible by 7¹⁷.
A separate modular enumeration recovered the triple from the summands’
prime sets without using the winning exponents.

This triple has the largest c among the published examples with quality
above 1.5 that we checked. The two catalogues checked on 14 December 2026
contained 303 distinct triples, of which 13 had quality above 1.5.
[NumberDB high-quality triples](https://numberdb.org/Abc-triples_of_high_quality) ·
[Benne de Weger’s special cases](https://math.deweger.net/abcgain/tables/specialcases.txt)

The largest prior example in that comparison was Abderrahmane Nitaj’s
triple, with c = 2 × 3³ × 5²³ × 953 = 613474845886230468750 and quality
approximately 1.544433538. The new triple’s c is about 351,409 times
as large. [Nitaj’s table](https://nitaj.users.lmno.cnrs.fr/abc.html) ·
[NumberDB’s catalogue](https://numberdb.org/Abc-triples_of_high_quality)
