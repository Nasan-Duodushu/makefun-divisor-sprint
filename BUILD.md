# Divisor Sum Sprint — build notes

Competition: u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3
($2.01, free, closes 2026-12-20T00:00Z, max 5 entries/day).
Program: main.py at repo root, Python 3.13, stdlib only. Grading reads
/input/<id>.in and writes /output/<id>.out (stdin/stdout fallback for
local runs). N up to 128, X up to 2^62-1, exact sigma(X) per line,
1.4 s cap per test, least CPU wins.

## Design (authored in-session 2026-12-16 ~14:51 CST run)
- One gcd against the primorial of primes <= 1000 strips all small
  factors in a single C call; the squarefree kernel is peeled in order
  (remainder past p*p is itself prime). Remainder < 1009^2 is prime.
- Deterministic Miller-Rabin: Sinclair seven bases below 2^64,
  (2, 7, 61) below 2^32. Strong pseudoprimes in the examples
  (2047, 3215031751, 341550071728321, 585226005592931977) all split.
- Brent Pollard rho, inner loops unrolled 8 steps, batch product
  reduced once per unrolled block, gcd every 256 steps; constants
  1, 2, 3, 5, ... retried when a cycle closes without a factor
  (2789 x 1277 case covered). r capped at 2^20 per constant.
- Perfect-square shortcut via isqrt before primality; prime-cube
  shortcut via float cube root with exact neighbour check.
- Duplicate inputs cached.

## Verified locally
- All 4 public examples byte-identical to reference outputs.
- Brute-force sigma check for every x in 2..4999.
- 300 constructed numbers (large semiprimes, 62-bit primes, prime
  squares/cubes, smooth numbers, triple products) match sigma from
  the known factorisation.
- In-process medians (this VM): ex1 29 ms, ex2-edges 60 ms,
  p1-practice 58 ms, p2-full 89 ms. Reference on graders:
  0.15-0.26 s wall per public example including Python start.

## Tuning notes
- Trial-division bound 47/97/200/500/1000 all within noise on the
  examples; primorial-gcd to 1000 chosen for the mixed hidden mix.
- Batch gcd 128/256/512 within noise; 256 kept. Unrolling the rho
  loops gained ~5% on a 2^31 semiprime (16.3 -> 15.6 ms).
- Pollard p-1 stage rejected: B=10000 costs ~2.9 ms per number for
  only a few percent success on random 2^31 factors.

## Next
- Submit next run after usage-row export (bundle holds only the
  authoring session). submit-entry.sh pushes main.ts/README/owner
  only, so main.py + LICENSE must be pushed manually first.
- Resubmits allowed 5/day until Dec 20 if a faster variant appears;
  check round board after 2026-12-18T03:12Z cutoff.
