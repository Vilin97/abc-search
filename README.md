# Searching for high-quality abc triples

**[Live search status](STATUS.md)** · [Explicitly searched region](EXPLICIT-SEARCH-REGION.md) · [JSON snapshot](status.json) · [Update history](https://github.com/Vilin97/abc-search/commits/main/STATUS.md)

The search looks for a new triple of positive integers satisfying all four conditions

- `a + b = c`
- `gcd(a,b) = 1`
- `c > 613474845886230468750`
- `c² > rad(abc)³`

The radical is the product of the distinct prime factors of all three integers. The last test is equivalent to quality `log(c) / log(rad(abc)) > 1.5`. Acceptance uses integer arithmetic. Lower floating-point thresholds in search code retain near misses for further exploration.

## How it runs

The search host runs CPU and GPU workers, records shards in SQLite and publishes aggregate status every two hours at even UTC hours. Git history preserves earlier snapshots. The timer publishes only STATUS.md and status.json. Source changes are reviewed separately. Raw results, third-party catalogues, local dependencies and working databases stay on the search host.

- **Search engine** — search.cpp and methods.inc implement lattice reduction, S-unit lookups, p-adic lifting, modular collisions and bounded enumeration. gpu_cross.py filters residues before host checks.
- **Scheduling** — runner.py handles checkpoints. campaign.py and exhaust.py extend the queue. splitunits.py partitions prime supports for additional searches.
- **Verification** — audit.py factors candidates. verify.py checks the factorizations and recursive Lucas primality proofs, recomputes the radical and tests both strict inequalities. A proof of the arithmetic alone cannot establish novelty.

See [Search methods and checks](SEARCH.md) for the residue, p-adic, S-unit and prime-profile searches, their coverage limits and the optional filters.

## Run a small CPU search

Use Linux with Python 3.13, a C++20 compiler, GNU Make and GMP development headers. On Debian or Ubuntu the build packages are g++, make and libgmp-dev.

```sh
python3 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
make engine
make verify-control
make test
mkdir -p runs/pools
./search gen runs/pools/simple.bin 1 10000000000000000000000 100 43
./search near runs/pools/simple.bin 613474845886230468750 1.32 503 0 40000 64
.venv/bin/python runner.py init
.venv/bin/python runner.py status
```

To process the example queue, run `.venv/bin/python runner.py service --workers 2`. The service waits for more work after the queue drains. Stop it with Ctrl+C. Restarting the service requeues interrupted CPU shards. Use one runner per database.

This example uses a small generated pool. The full campaign also uses custom pools, ABC@home data and high-quality triple catalogues. The systemd templates assume a prepared workspace. The GPU worker requires a compatible OpenGL compute environment.

## Check a certificate

Run `python3 verify.py path/to/certificate.json` with Python 3.11 or newer. Verification of an existing certificate uses only the standard library. The self-test uses SymPy to construct a published control at the exact size cutoff and checks that the production verifier rejects it.
