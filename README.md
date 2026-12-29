# Erdős #371 — exact census to 2·10^10 (finite partial result)

**Claim.** Let P(n) be the largest prime factor of n (P(1)=1). Exactly
counted, for every X in results.txt (decades to 10^10 and every 10^9 to
2·10^10): A(X) = #{1≤n≤X : P(n) < P(n+1)}; the six strict order patterns
of (P(n),P(n+1),P(n+2)) for 2≤n≤X; and the joint Dickman counts
#{2≤n≤X : P(n)≤n^a, P(n+1)≤n^b} for a,b ∈ {1/4,1/2,3/4} (exact integer
threshold tests). Headline: A(2·10^10)=9999984932 (ratio 0.4999992466, 2A-X=-30136), extending the EPAD 10^10 frontier by a factor 2; A(10^10)=4999983167 reproduced exactly. Full table in results.txt.

This is a finite partial result only. It does not prove the density-1/2
statement of Erdős #371 (for which an OpenAI proof claim of Oct 2026 is
recorded by Erdős Problem a Day), and #371 carries no prize (teorth
problems.yaml, read 2026-12-29: open, prize no, OEIS A070089).

## Prior frontier / novelty check (2026-12-29, before computing; rechecked before publishing)
- OEIS A070089: page, Links and b-file read in full. Terms n with
  P(n)<P(n+1); b-file 1000 terms ending 1981; comments give counts to
  10^9 (Greathouse 2015): 500149 / 4999951 / 49997566 / 499992458 at
  10^6..10^9. No count at 10^10 or beyond in OEIS.
- Erdős Problem a Day: submission x3y4tf (VERIFIED 2026-12-25) gives
  A(10^10)=4999983167; the site report gives counts to 10^10. No larger
  census located there.
- Zenodo/DataCite: DataCite queries "Erdos 371" and "A070089" returned
  no records (2026-12-29); direct Zenodo API returned 403 (declared gap,
  covered via DataCite). December-2026 claims located concern the
  density proof (OpenAI, Oct 2026), not a larger census.
- Negative searches are not proof of priority.

## Method
census.c: segmented divide-out sieve (primes ≤200000 > √(2·10^10+2);
remainder >1 is prime, hence P(n)), OpenMP over blocks, checkpoint.txt
written atomically after each 10^9 segment, `--resume` continues.
Run: `nice -n 10 ./census 20000000000` (log in census.log).

## Verification
- verify2.c: independent full-array marking implementation (no
  segmentation/divide-out/OpenMP); agrees exactly with census.c at
  X=10^7 and X=10^8 (all pair/pattern/joint counts).
- verify.py: brute-force trial division to 10^5, OEIS/EPAD anchors
  (incl. A(10^10)=4999983167), internal consistency, negative controls.
- Kill/resume tested in a clean copy: run to 10^8, then `--resume` to
  2·10^8, totals identical to an uninterrupted 2·10^8 run in the same clean copy

## Authorship / disclosure
Signed: David Balsa <davidbp87@gmail.com>. Consent to publish: yes.
Produced with Muse (Meta), model Spark 1.3, at David Balsa's direction;
David authorised the work and did not personally check the mathematics
or code. No peer review. Computer-assisted finite result; no Lean proof.
