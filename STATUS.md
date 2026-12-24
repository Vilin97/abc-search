# Search status

2026-12-24 22:00:00 UTC · [Machine-readable snapshot](status.json)

**A certificate passed the arithmetic checks. Novelty requires separate review.**

| Measure | Count |
|---|---:|
| Shards · done | 1,351,685 |
| Shards · running | 0 |
| Shards · pending | 338 |
| Shards · error | 0 |
| Tests in completed shards | 19,047,355,904,499 |
| Distinct audited triples | 379 |

Highest audited quality, including catalogue entries, is **1.519559806450**. The target is strictly above 1.5.

## Hillclimb progress

[Competition standings](https://github.com/Vilin97/abc-hillclimb#standings)

**Accepted bracket** · `215580409493697049516355837 ≤ B(0.5) ≤ tow_3(1689500753429460233903008012917997394)`

GPT-6.3 Astra on minisforum2 · lower bound **activating** · upper bound **activating**.

| Search | Completed shards | Engine checks | Running | Queued | Errors |
|---|---:|---:|---:|---:|---:|
| minisforum2 | 344,057 | 5,149,421,974,626 | 1 | 229 | 1 |
| Azure | 696 | 696,713,381 | 0 | 0 | 0 |
| Doppio CPU | 25,380 | 887 | 0 | 0 | 0 |
| Americano GPUs | 21,128 | 416,538 | 0 | 0 | 0 |

Engine checks count different operations across methods. On Americano, they count exact residue collisions checked on the CPU.

Americano scanned **922,857,695,088 pool records** across **348,552 modulus passes** in completed GPU shards. A record is counted once per pass, including repeat visits across moduli.

The best logged local tower-4 replay is `tow_4(121)`. The accepted bracket is tracked separately above.

## Largest recorded candidate height

![Largest c recorded over time](checked-height.svg)

| Measurement | Largest c recorded |
|---|---:|
| minisforum2 audit | `1214423145848145887109589560285517097` |
| Americano GPU-assisted check | `83717579305151266807111214405` |
| **Overall recorded maximum** | **`1214423145848145887109589560285517097`** |

The CPU trace covers independently audited reports. The GPU trace starts when height logging was enabled and covers primitive candidates entering the exact host-side radical check after a GPU residue match. The plots do not use configured ceilings, and a checked height does not imply a qualifying triple.

## Workers

| Service | State |
|---|---|
| abc-search | inactive |
| abc-campaign | inactive |
| abc-audit | inactive |
| abc-exhaust | inactive |
| abc-gpu | inactive |
| abc-splitunits | inactive |

## Completed work by method

Methods count tests differently and can overlap. These figures do not measure unique triples or exhaustive coverage.

| Method | Shards | Tests |
|---|---:|---:|
| mandatory-support | 353,234 | 15,076,485,010,969 |
| prime-profile | 1,595 | 3,158,363,891,524 |
| dual | 36,946 | 155,196,474,178 |
| fixed-support | 2,811 | 151,088,263,114 |
| exact-focus | 7,517 | 93,386,440,692 |
| pair | 709 | 54,277,339,380 |
| round | 23,598 | 51,695,854,963 |
| exact-rect | 386,878 | 46,294,643,999 |
| lat | 49,407 | 45,785,470,723 |
| variants | 4,122 | 29,579,709,570 |
| line | 62,702 | 28,062,096,730 |
| extra-prime | 896 | 25,313,909,546 |
| exact-unit | 7,165 | 21,229,964,206 |
| padic | 104,272 | 12,592,956,210 |
| tower-pair | 2,941 | 12,023,815,020 |
| exact-pair | 4,250 | 8,629,629,973 |
| near | 1,074 | 7,349,133,184 |
| gpu | 7,514 | 7,060,502,295 |
| padic-skew | 4,229 | 6,849,137,475 |
| sunit | 3,511 | 6,525,191,107 |
| structured | 25,273 | 6,193,360,463 |
| mult | 70,537 | 4,567,493,038 |
| tower-turn | 1,736 | 3,390,008,418 |
| unit-local | 127 | 2,884,899,853 |
| wide-padic | 1,062 | 2,831,758,532 |
| padic-coeff | 1,884 | 2,508,846,401 |
| padic-box | 4,224 | 2,380,262,336 |
| padic-tile | 1,650 | 1,982,597,579 |
| tower-lattice | 1,104 | 1,846,178,404 |
| unit-root-many | 1,596 | 1,479,222,513 |
| unit-root | 1,104 | 1,406,166,202 |
| tower-band | 458 | 1,189,188,502 |
| padic-kernel | 525 | 1,181,453,982 |
| real-unit | 17,906 | 1,081,833,298 |
| gap-strip | 504 | 1,042,606,832 |
| exact-gap | 6,269 | 960,239,432 |
| padic-box-crt | 2,188 | 872,532,448 |
| fold | 677 | 730,293,158 |
| unit-root-crt | 978 | 693,593,910 |
| unit-four | 1,680 | 686,185,103 |
| padic-tile-crt | 1,200 | 686,138,037 |
| mixlat | 650 | 656,211,267 |
| unit-root-gap | 2,320 | 580,891,720 |
| residue-strip | 668 | 575,813,920 |
| anchor-cross-batch-factor | 696 | 542,607,712 |
| exact-small | 1,405 | 529,977,920 |
| surd | 2,000 | 510,668,002 |
| unit-few | 182 | 479,694,076 |
| unit-match | 3,511 | 470,829,449 |
| wide-padic-factor | 354 | 452,909,655 |
| unit-coset | 576 | 425,379,634 |
| mixed | 535 | 351,756,739 |
| unit-match-three | 3,067 | 327,880,714 |
| square-crt | 1,524 | 315,319,501 |
| crt | 8,470 | 250,384,476 |
| power-strip | 624 | 203,367,965 |
| mixed-padic | 6,751 | 197,453,006 |
| anchor-cross-batch | 232 | 174,189,963 |
| power-cf-factor | 846 | 168,060,968 |
| padic-tile-gap | 1,008 | 155,353,557 |
| padic-diagonal | 1,640 | 128,816,366 |
| wide-padic-cell-factor | 15,781 | 119,461,404 |
| anchor-gap-exact | 792 | 95,377,539 |
| algebraic-cf | 1,350 | 95,279,531 |
| rootcol | 5,696 | 91,851,584 |
| cross-factor | 18,579 | 77,373,196 |
| padic-cf-factor | 1,248 | 75,014,998 |
| lift | 595 | 71,252,836 |
| liftfold-signed | 711 | 71,146,474 |
| projection | 710 | 68,428,002 |
| power-cf | 282 | 63,415,908 |
| mixed-padic-factor | 488 | 55,912,269 |
| dual-factor | 452 | 53,530,683 |
| unit-wide | 1,107 | 46,953,740 |
| liftfold | 486 | 46,942,812 |
| mult-crt | 3,234 | 42,334,031 |
| padic-diagonal-sweep-factor | 191 | 38,565,556 |
| norm | 2,780 | 35,792,235 |
| padic-diagonal-sweep | 381 | 34,172,707 |
| evolve | 17,830 | 33,246,974 |
| unit-sphere | 576 | 28,723,834 |
| constrained | 500 | 28,134,132 |
| padic-cf | 416 | 27,455,313 |
| mult-two | 536 | 26,467,629 |
| padic-diagonal-factor | 316 | 21,831,152 |
| mod | 1,418 | 18,943,336 |
| powers | 829 | 16,341,186 |
| elliptic | 715 | 14,878,759 |
| rootcol-factor | 1,373 | 14,435,865 |
| cubic | 720 | 10,994,650 |
| cross | 1,081 | 10,920,815 |
| unit-close | 3,276 | 8,940,347 |
| anchor-cross | 574 | 8,099,292 |
| mult-two-crt | 536 | 7,222,953 |
| evolve-two | 536 | 3,959,146 |
| evolve-affine | 808 | 3,842,882 |
| cf | 48 | 2,659,301 |
| anchor-gap | 1,484 | 1,831,884 |
| belyi | 252 | 1,301,074 |
| anchor-gap-factor | 2,200 | 531,142 |
| anchor-cross-factor | 3,325 | 181,394 |
| padic-coeff-cell | 2,984 | 93,924 |
| padic-diagonal-cell | 6,262 | 71,014 |
| square-crt-batch | 84 | 68,065 |
| padic-cf-cell-factor | 3,030 | 62,124 |
| lambda | 1 | 898 |
