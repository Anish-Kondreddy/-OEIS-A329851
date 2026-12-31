# A329851 — exact finite-difference sums

A Python/NumPy implementation of [OEIS A329851](https://oeis.org/A329851),
for n = 0..19. It also counts permutations whose nth difference is zero,
which provides a cross-check against [OEIS A131502](https://oeis.org/A131502).

The published prefixes examined during preparation end at n=13 for A329851
and n=18 for A131502. The six A329851 values for n=14..19 are proposed
extensions, not yet accepted by OEIS.

## Files

- `solver.py`: exact solver, individual or all indices, optional core histograms.
- `validate.py`: four validation checks, with the reference data embedded.
- `results.csv`: exact outputs from the validation run.
- `oeis/b329851.txt`: complete A329851 indexed table (n=0..19).
- `oeis/data.txt`: suggested visible OEIS Data field (n=0..18).

## Run

Install Python 3.10+ and NumPy. Open PowerShell or a terminal in this folder.

```powershell
py -3 -m pip install numpy
py -3 solver.py
py -3 solver.py 19
py -3 solver.py 19 --workers 8
py -3 validate.py --output reproduced.csv
```

On Linux, replace `py -3` with `python3`. Default workers: 4.
The largest histogram layers need several GB of available RAM
(about 4.7 GB of arrays at n=19, plus Python overhead). Runtime depends
on hardware and threads. Native Windows execution has not been tested here.

The solver prints five columns: index, A329851, full zero differences
on the A131502 domain, A131502, and actual permutation coverage. A131502
halves the number of zero differences for n>=1 because reversal pairs
distinct permutations. Using 0..n instead of 1..(n+1) does not change
differences for n>=1. At n=0 the zeroth difference is the original value:
A329851 uses {0}, while A131502 uses {1}. The reported zero count is
therefore 0 at n=0, consistently with A131502. The permutation count is 1.

### Inspect a histogram

```powershell
py -3 solver.py 7 --histogram
py -3 solver.py 19 --histogram 0,1,2,3,4,5,6,7,8,9,10,11
```

With no subset argument, `--histogram` prints the first final core
histogram. With a comma-separated subset, it prints that core's scores and
nonzero frequencies, followed by the frequency sum. Scores are restored to
the original scale. Choose the number of values corresponding to the core
size (n+1 for n<=7; twelve at n=19).

**Important:** when outside weights exist, this is a partial core histogram,
not the full distribution of final differences. The reported
`zero_differences` column counts full zero differences after combining
both groups. Do not compare the number of zero core scores directly with
A131502. At n=0 the printed histogram describes A329851's {0}, while the
reported zero count describes A131502's {1}. Printing a full distribution at large n is not part of this
implementation; obtaining the zero count does not require it.

## Mathematics and algorithm

For a permutation p of 0..n, its nth difference is

```text
D = sum_i (-1)^(n-i) C(n,i) p[i].
```

The sign convention (-1)^i differs only by an overall sign, which does
not affect absolute values or zeros. The binomial identity follows from
taking a difference of neighbouring coefficient rows (Pascal's identity).

Split the weights into a core and an outside block. The chosen core
coefficients share a remainder r modulo a positive scale g. Replace a
core weight w by c=(w-r)/g. For a fixed core value set S, recover its
original score as r*sum(S)+g*j, where j is the reduced score.

The dictionary maps each subset S to (minimum score, frequency array).
If H(S,j) counts arrangements of S against the first |S| core weights,
then removing the final assigned value v gives

```text
H(empty,0) = 1
H(S,j) = sum_{v in S} H(S without v, j - c[|S|-1]*v).
```

Each arrangement has exactly one final value, so this recurrence
counts all arrangements without overlap. Histogram arrays contain
consecutive integer score bins and are built by shifting and adding
the smaller arrays. Only the previous layer is retained; final core
histograms are constructed on demand.

For a completed core histogram h indexed from its minimum, define
offset = r*sum(S) + g*minimum_score. For each outside weighted sum u,
let x = -offset-u. The exact contribution is sum_l h[l]*|g*l-x|.
Let j be the number of bins with g*l <= x, clamped to the available
range. Define C[j] = sum_{l<j} h[l] and W[j] = sum_{l<j} g*l*h[l].
Separating bins below and above x gives

```text
contribution = x*(2*C[j]-C[-1]) + W[-1] - 2*W[j].
```

A zero full score occurs when x is a multiple of g and x/g lies
within the histogram. The frequency at that bin is added to the zero
count. Equal outside weights, sign reversal for odd n, and reflection
of all values v -> n-v allow repeated calculations to be grouped; their
exact multiplicities are restored. Worker threads share the read-only
previous histogram layer.

Each core has at most 12! arrangements, fitting uint32 histogram
counters. For n>=1 every full score is bounded by n*2^(n-1);
a 512-payoff batch fits int64 for n<=19. Final totals use Python integers,
so even values larger than 64 bits are exact.

## Validation

```powershell
py -3 validate.py
```

The original Linux run passed all four checks for n=0..19. This revision
uses the A131502-domain zero-count convention at n=0; the affected case
and small cases n=0..8 were rechecked. The n>=1 calculations and results
are unchanged. This command recomputes all terms and performs the checks:

1. Literal repeated differences over every permutation for n=0..8
   (both absolute sums and zero counts).
2. Agreement with the published A329851 terms for n=0..13.
3. Agreement with the published A131502 terms for n=0..18, with the
   n=0 convention handled explicitly.
4. Sum of actual histogram frequencies, including outside and symmetry
   multiplicities, equals (n+1)! for every n=0..19.

The candidate new terms were also compared with the earlier exact C++
solver and its separate verification implementations during preparation.
This package contains the Python implementation, not those independent
C++ verifiers. The two implementations share mathematical ideas, so
agreement is not external peer review or a claim of an original theorem.

## GitHub and OEIS

Upload this folder's contents to a new repository, with `README.md` at
its root. No local executables, personal details or credentials are needed.
Choose a license yourself if you intend to grant reuse rights.

Before submitting, personally rerun the validation, understand the
algorithm, and check whether the proposed terms have since been added.
Read the official [AI policy](https://oeis.org/wiki/Use_of_AI_for_OEIS_Submissions),
[Style Sheet](https://oeis.org/wiki/Style_Sheet),
[b-file instructions](https://oeis.org/SubmitB.html) and
[Contributor's License Agreement](https://oeis.org/wiki/The_OEIS_Contributor%27s_License_Agreement).

1. Sign in to OEIS and edit [A329851](https://oeis.org/A329851).
2. Compare its current [b-file](https://oeis.org/A329851/b329851.txt).
   Preserve the earlier values, credit and any relevant provenance.
3. Use `oeis/data.txt` for the main Data field. Upload
   `oeis/b329851.txt` as a b-file to include all terms through n=19.
   The visible data ends at 18 to respect the approximate 260-character
   convention.
4. Preserve existing authors and comments. Credit a(14)..a(19) in
   Extensions and optionally link the GitHub repository.
5. Save, review all changes, and describe the computation and your
   actual verification in your own words in the editor discussion.
   Be transparent about significant AI assistance, and propose for review.

A329851 was introduced by Peter Kagey; OEIS credits Alois P. Heinz
for a(10) and Giovanni Resta for a(11)..a(13). The published A131502
extension to n=18 is credited to Bert Dobbelaere. The code, mathematical
explanations and computational checks in this repository were developed
with substantial ChatGPT assistance. The human contributor must verify the
work personally and take responsibility for any submission.
No claim of worldwide priority or editorial acceptance is made, and no
submission has been made. The A131502 zero count is used for checking here,
not prepared as a separate OEIS submission.
