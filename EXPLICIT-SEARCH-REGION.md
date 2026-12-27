# Explicitly searched region for counterexamples

Final snapshot taken on 27 December 2026 at 05:10:09 UTC.

This record describes the finite search cells that were explicitly generated
and checked. It is an audit of completed search work. It does not claim that
every integer in the numerical interval was enumerated, because the search
methods have method-specific support, height, radical and lattice coverage
limits documented in [SEARCH.md](SEARCH.md).

## Common acceptance floor

The hillclimb searches used

```text
F = 215580409493697049516355837
```

Every reported candidate was checked with integer arithmetic for positivity,
`a + b = c`, `gcd(a,b) = 1`, exact factorization and the strict inequality
`c² > rad(abc)³`. No independently certified qualifying triple with `c > F`
was found. The earlier public campaign also searched above its original floor
`613474845886230468750`.

## Completed explicit checks

| Campaign | Completed shards | Exact or engine checks | Additional aggregate |
|---|---:|---:|---|
| Public `abc-search` campaign | 1,351,685 | 19,047,355,904,499 | 124,588 candidate reports |
| minisforum2 hillclimb lower search | 346,647 | 5,151,446,476,528 | 8,640 reviewed reports |
| Doppio CPU joins | 25,380 | 887 | No pending or running jobs at shutdown |
| Americano GPU joins | 21,128 | 416,538 host-side exact checks | 922,857,695,088 pool records across 348,552 modulus passes |
| Azure batch | 696 | 696,713,381 | Completed before shutdown |

The strongest audited lower-search report had quality
`1.48053382597883855018113969850710110542153168211563886459666`, below the
required threshold of `1.5`. Reports can overlap between methods, so these
counts measure completed engine work rather than unique triples.

## Height envelope

Completed specialized hillclimb shards contain explicit height ceilings through

```text
2^120 = 1329227995784915872903807060280344576
```

The ceiling belongs to individual method cells. It does not mean that every
`c` below that ceiling was enumerated. GPU pool searches used narrower packed
term ranges and exact CPU checks after modular filtering.

## Shutdown

The two Astra workers, the hillclimb submission timer, the public status timers,
the local search services, the Doppio CPU session and the Americano GPU session
were stopped after the final snapshot. Interrupted shards were returned to
`pending` in their checkpoints and were excluded from the completed totals.

The accepted public bracket at shutdown was

```text
215580409493697049516355837 ≤ B(0.5)
  ≤ tow_3(1689500753429460233903008012917997394)
```

