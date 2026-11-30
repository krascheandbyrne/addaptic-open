# Math and statistics functions: the API

*Agreed 2026-11-30; built, to be released in Addaptic 1.3.0.*

Addaptic 1.3.0 adds what the HP-15C has and the engine lacks:

- statistics on pairs of values;
- matrices up to 16 × 16, real or complex;
- the error function and the normal distribution;
- a root finder and an integrator for a function the host supplies.

The 15C's other functions are already in the engine: Γ, x!, Cy,x, Py,x,
the hyperbolics, complex numbers and polar conversion.

Statistics and matrices need no approximation. The data are finite numbers,
so every sum, product and elimination can be worked out exactly. Each answer
is then one exact fraction, or the square root of one, and the engine
rounds it once. So every digit is correct, ties included, at any precision.
The 15C rounds at every step, and the error grows with the size of the data
and the matrix.

The error function and the normal distribution are correctly rounded as
the engine's other transcendental functions are.

A root or an integral of a function the engine cannot see inside is a
different case, and the section on it says what is promised there.

The rest stays with the host, as with finance:
- the stack and registers;
- where a calculator keeps its data and matrices;
- how it records a function.


## Conventions

- **Three prefixes**, one for each kind of function:
  - `lzs_` for statistics and probability;
  - `lzm_` for matrices;
  - `lzn_` for the numerical root finder and integrator.

  They follow `lzf_` for finance and `lzp_` for the programmer functions.
- **The target is required**, as in finance. A null target or operand gives
  `kFailed`, a constant target `kTargetIsConstant`. Operands are never
  modified, and every operand is read before any target is written, so a
  target may also be an operand: a matrix may be inverted in place.
- **Correctly rounded** means the exact value, rounded once at the working
  precision -- places after the point, as everywhere in the engine -- in the
  target's rounding mode, or to a whole number when its rounding digit is
  the units. Where the
  exact value fits, it is written short: the mean of 1 and 2 is 1.5.
- **An answer comes back in the base of the first operand.** Operands in
  other bases are read exactly as the fractions they are, so mixing bases
  changes nothing but the base of the answer.
- **Errors** are reported as elsewhere: the target zeroed and flagged, and
  a code returned. These functions use the existing codes:
  - `kFailed`: an argument outside the domain, or sizes that don't match;
  - `kDivideByZero`: a singular matrix inverted or solved;
  - `kUndefinedResult`: a statistic with too few points, or whose data
    don't vary;
  - `kTooLarge`: an answer past the answer limit;
  - `kNoSolution` (7): a root that can't be found. Finance's code, moved
    from LZFinance.h to LZNumber.h so that both optional pairs can use it.
- **Every function is thread-safe**, as the rest of the engine is. The
  callbacks of the root finder and the integrator are the host's
  responsibility.


## Statistics

The 15C's Σ+ takes y from the Y register and x from the X register. These
functions take the whole list of points instead of running totals:

- Σ− can take away exactly the point that was added.
- The sums are formed exactly, however long the list.
- Nothing is lost to a cancellation like nΣx² − (Σx)².

```cpp
long	lzs_mean			( CLZNumber** x, long count, CLZNumber* targetNumber );
long	lzs_weighted_mean	( CLZNumber** x, CLZNumber** weights, long count, CLZNumber* targetNumber );
long	lzs_variance		( CLZNumber** x, long count, bool sample, CLZNumber* targetNumber );
long	lzs_deviation		( CLZNumber** x, long count, bool sample, CLZNumber* targetNumber );
long	lzs_covariance		( CLZNumber** y, CLZNumber** x, long count, bool sample, CLZNumber* targetNumber );

long	lzs_regression		( CLZNumber** y, CLZNumber** x, long count,
							  CLZNumber* slopeTarget, CLZNumber* interceptTarget );
long	lzs_estimate_y		( CLZNumber** y, CLZNumber** x, long count, CLZNumber* xGiven, CLZNumber* targetNumber );
long	lzs_estimate_x		( CLZNumber** y, CLZNumber** x, long count, CLZNumber* yGiven, CLZNumber* targetNumber );
long	lzs_correlation		( CLZNumber** y, CLZNumber** x, long count, CLZNumber* targetNumber );
```

- **`lzs_mean`** is the exact sum over n, rounded once. `lzs_weighted_mean`
  is Σwx / Σw. Negative weights are
  allowed, but a nought sum of weights is `kUndefinedResult`.
- **Sample or population.** `sample` true divides by n − 1, as the 15C's s
  does; false divides by n. A sample of fewer than two points, or a
  population of none, is `kUndefinedResult`.
- **The deviation** is the square root of the variance. That variance is
  an exact fraction, so its root is rounded once, decided exactly. The
  same goes for the correlation, below.
- **The regression** is the least-squares line y = slope·x + intercept,
  the 15C's L.R.:
  - Both answers are exact fractions, each rounded once.
  - x values that are all equal give `kUndefinedResult`.
  - The targets must differ.
  - The 15C puts the intercept in X and the slope in Y; the host decides
    where they go.
- **The estimates** are the 15C's ŷ and its x̂ counterpart:
  - ŷ = slope·x + intercept, worked out exactly from the sums and rounded
    once, not from the rounded slope and intercept.
  - x̂ inverts the same line. It is `kUndefinedResult` when the slope is
    nought.
- **The correlation** r is Sxy / √(Sxx·Syy), with the sign of Sxy. It is
  `kUndefinedResult` when x or y doesn't vary.

Every answer here is a fraction p/q of exact integers, or its square root.
A fraction is rounded from its quotient and remainder, so a tie is seen as
one. A square root is rounded from an integer square root and its
remainder. Nothing needs a cap or a guard width, whatever the data.


## Probability

```cpp
long	lzs_erf				( CLZNumber* x, CLZNumber* targetNumber );
long	lzs_erfc			( CLZNumber* x, CLZNumber* targetNumber );
long	lzs_normal_density	( CLZNumber* x, CLZNumber* targetNumber );	// φ(x)
long	lzs_normal			( CLZNumber* x, CLZNumber* targetNumber );	// Φ(x), the lower tail
long	lzs_normal_upper	( CLZNumber* x, CLZNumber* targetNumber );	// 1 − Φ(x), the upper tail
long	lzs_normal_inverse	( CLZNumber* p, CLZNumber* targetNumber );	// Φ⁻¹(p), 0 < p < 1
```

- **Standard normal.** For a mean μ and deviation σ, the host passes
  (x − μ)/σ, and for the inverse it takes μ + σ·Φ⁻¹(p).
- **Correctly rounded at every argument**, in every mode. The upper tail
  is its own function, so a host never takes 1 − Φ itself. Far out, a tail
  rounds to nought at the places, but not in every mode: erfc(30), about
  2.6 × 10⁻³⁹¹, is 0 at 36 places to the nearest, and one in the last place
  rounded toward the ceiling. Beyond where the tail is under a quarter of
  the last place it is known without working it out, so a huge argument
  costs nothing.
- **The method.** Each comes back to one series with every term positive,
  e^(−y/2) Σ yⁿ / (2n+1)!!, which gives erf with y = 2x² and Φ − ½ with
  y = x². It is worked in binary fixed point with a bound on its error, at
  a width that widens until the bound lies on one side of every place the
  rounding could change; the cap is 4,096 bits past the first width, after
  which the middle of the bound stands. Φ⁻¹ is Newton's method on Φ, in the
  same fixed point, and its rounding is checked against Φ exactly where it
  can be: Φ rises, so the root lies between two places when Φ there
  brackets p, and on one side of the half between them as Φ at the half
  does.
- **Exact answers:** erf(0) is 0, erfc(0) is 1, Φ(0) is 1/2 and Φ⁻¹(1/2)
  is 0. A p of 0 or 1 or beyond is `kFailed`.


## Matrices

```cpp
struct LZMatrix
{
	long		rows;
	long		columns;
	CLZNumber**	elements;		// rows × columns pointers, row by row
};

struct LZCMatrix
{
	long		rows;
	long		columns;
	CLZComplex**	elements;
};

constexpr long	kMaxMatrixSize = 16;	// rows and columns, each
```

- **The host owns the elements, the targets' too.** A target matrix must
  already have the answer's shape. If it has the wrong shape, or any
  dimension is beyond 16, the call fails with `kFailed`.
- **Every function has a real form and a complex one.** The complex form
  takes the same name with `_complex` added, and `LZCMatrix` in place of
  `LZMatrix`. The 15C stores a complex matrix in a partitioned real form.
  Here complex is native, so there is nothing to partition.

```cpp
long	lzm_determinant		( LZMatrix* a, CLZNumber* targetNumber );
long	lzm_inverse			( LZMatrix* a, LZMatrix* target );
long	lzm_solve			( LZMatrix* a, LZMatrix* b, LZMatrix* target );		// X with AX = B
long	lzm_transpose		( LZMatrix* a, LZMatrix* target );
long	lzm_add				( LZMatrix* a, LZMatrix* b, LZMatrix* target );
long	lzm_subtract		( LZMatrix* a, LZMatrix* b, LZMatrix* target );
long	lzm_multiply		( LZMatrix* a, LZMatrix* b, LZMatrix* target );
long	lzm_scale			( LZMatrix* a, CLZNumber* x, LZMatrix* target );		// x·A
long	lzm_row_norm		( LZMatrix* a, CLZNumber* targetNumber );			// max over rows of Σ|aij|
long	lzm_frobenius_norm	( LZMatrix* a, CLZNumber* targetNumber );			// √Σ|aij|²

long	lzm_determinant_complex	( LZCMatrix* a, CLZComplex* targetNumber );
// ... and so on for each, and lzm_conjugate_transpose for the complex form.
```

- **How the answers are exact.** Each element is an integer over a power
  of its base. Scaled by a common denominator, the matrix becomes integers,
  or Gaussian integers in the complex form. Bareiss's fraction-free
  elimination works on these exactly. It divides only where the division
  comes out whole, so no fractions appear.
  - The determinant is the last pivot over the scale.
  - The inverse and a solution come from the fraction-free Gauss-Jordan
    form of the same method, on A beside I or B: the left block ends as
    d·I and the right as d·A⁻¹B, d the last pivot.

  Every element of an answer is then a fraction of exact integers,
  rounded once.
- **A singular matrix gives `kDivideByZero`**, from `lzm_inverse` and
  `lzm_solve` alike. Elimination is exact, so singular means exactly
  singular. The 15C instead nudges a nought pivot and gives a large,
  meaningless answer. A nearly singular matrix here gets its exact inverse,
  correctly rounded.
- **A product or sum** is also exact before its one rounding, so A·B's
  elements are each correct, however much they cancel.
- **The row norm** is exact in the real form. In the complex form it is a
  sum of square roots, each taken to K bits below and above and K doubled
  until the two sums round alike, to a cap of 4,096 bits more.
  **The Frobenius norm** is the square root of an exact sum in both forms,
  so it is decided exactly.
- **Bases.** The answer is in the base of the first element of `a`.


## Roots and integrals

The 15C's SOLVE and ∫ run a program that works out f(x). Here f is a
callback:

```cpp
typedef long (*LZNFunction)( void* context, CLZNumber* x, CLZNumber* fx );

long	lzn_solve			( LZNFunction f, void* context,
							  CLZNumber* guess1, CLZNumber* guess2,
							  CLZNumber* rootTarget,
							  CLZNumber* previousTarget = nullptr,	// the 15C's Y
							  CLZNumber* valueTarget = nullptr );	// f at the root, its Z

long	lzn_integrate		( LZNFunction f, void* context,
							  CLZNumber* lower, CLZNumber* upper, long places,
							  CLZNumber* integralTarget,
							  CLZNumber* errorTarget = nullptr );	// the 15C's uncertainty, in Y
```

- **The callback works to fx's precision.** `fx` comes with its precision
  and rounding mode set, and f works out f(x) to that precision. This lets
  the root finder and the integrator ask for more digits when they need
  them. A host that records keystrokes can play them back at any precision.
- **f returns the engine's codes.** In SOLVE the engine's own refusals --
  `kFailed`, `kDivideByZero`, `kUndefinedResult`, `kTooLarge` -- mean f has
  no value at x, and the search steps halfway back, as the 15C's turns
  away. Any other code stops the work and becomes the answer's, so a host
  stops a long search by returning one of its own, above a hundred, say.
  In the integral every code stops it.
- **Real only.** In complex mode the 15C solves and integrates the real
  part alone. A host can do the same.

### Solving

- **The search is after the 15C's:** secant steps from the two guesses,
  no further than a hundred times their spread at once, stepping on where
  f is level. Once the sign changes the stretch is narrowed by false
  position with the Illinois method's halving, a point past the root when
  one end has stuck, and bisection whenever three steps have not halved
  it, until both ends round to the same number at the working precision.
  f is worked twelve digits wider than that, more where the stretch
  outgrows the width.
- **The ends are checked at a wider width.** Once they round alike, f is
  worked out again at both ends with more digits. If the signs still
  differ, the root is that rounded number. If they don't, the search
  starts again from them at the wider width, up to eight times the guard.
- **What is promised.** If f's signs are right at the width finally used,
  the root is correctly rounded. f is the host's, so the engine can't
  promise more than that. For a function made of the engine's correctly
  rounded operations, the signs come out right unless f is close to
  nought for a long way on both sides of the root. A sign change across a
  pole, as 1/x has at nought, is narrowed like a root, as on the 15C; f's
  value there shows it for what it is.
- **A root where f is exactly nought** is exact: x itself is returned.
- **No sign change.** If the search finds none within a set number of
  steps, the answer is `kNoSolution`. A minimum, where f touches nought
  without crossing, is one such case. The targets still get the best x
  found, the one before it and f there, as the 15C shows them after its
  Error 8. This is the one exception to "the target zeroed on an error".

### Integrating

- **The method is tanh-sinh quadrature.** It converges quickly at high
  precision and copes with a singularity at an end, as 1/√x at nought,
  without f ever being taken at the end itself. The 15C likewise never
  takes f at the ends.
- **`places` sets the accuracy, as the 15C's display format does**: places
  after the point, like the engine's precision. Level by level the step
  halves; the estimate stops refining when two levels agree to within half
  a unit in the `places`-th place, after three levels at least and twelve
  at most. `errorTarget` gets their difference, rounded up: the 15C's
  uncertainty. f is worked ten digits past `places`, and at a node near an
  end with as many more as it takes for the node's distance from the end
  to keep them, out to within b^−2W of the end, so that a singularity
  there is integrated to the places asked.
- **What is promised.** An integral of a function the engine can't see
  inside can't be guaranteed to every digit, any more than the 15C's can.
  The estimate is the quadrature's, and the error is an estimate of how
  far it is from the truth. Both come back at the target's precision.
- **Lower greater than upper** gives the negative of the reversed
  integral. **Equal limits** give exactly nought, without calling f.
- **Infinite limits are out.** As on the 15C, the host substitutes a
  variable to make the interval finite.


## What stays out

- **A calculator's registers**: the Σ registers or list, the five matrix
  descriptors A–E, the result matrix and the programs. A host keeps them.
- **Recording f**: learn mode, labels and playback are the host's. The
  library only calls the callback.
- **The 15C's partitioned complex matrices** (its MATRIX 2, 3 and 4
  transforms). Complex matrices are native here.
- **The 15C's residual (MATRIX 6)**, which exists to refine an inexact
  solve. A solve here is exact.
- **Random numbers, hours-minutes-seconds, degrees and radians.** RAN# is
  the platform's random source. →H and →H.MS are exact arithmetic with one
  division by 60 or 3600. →DEG and →RAD are one multiplication by the
  engine's π. A host does each with what the engine already has.


## Sizes and time

Elimination is exact, so its integers grow: a 16 × 16 matrix of
1,000-digit elements reaches about 16,000 digits. Measured on a Mac:

| | 36 places, 10-digit elements | 1,000 places, 10-digit | 1,000 places, 1,000-digit |
|---|---|---|---|
| 16 × 16 determinant | 1.5 ms | 2 ms | 1.0 s |
| 16 × 16 inverse | 7 ms | 26 ms | 8.7 s |
| 8 × 8 inverse | | | 0.3 s |
| 16 × 16 product | 2 ms | 13 ms | 51 ms |

The last column is the widest case, every element with a thousand digits
of its own; its time goes to the exact divisions. Statistics cost a pass
over the list for the sums, one division and at most one square root.

At 36 places erf, erfc, Φ and φ take under half a millisecond and Φ⁻¹
about one; at 1,000 places a few milliseconds and 60 to 150. SOLVE on x² − 2
from 1 and 2 calls f 17 times; ∫ of 4/(1 + x²) over [0, 1] to 36 places
calls it 627 times, in 27 ms.


## Files and the release

- **The code lives in `LZMathStats.{h,cpp}`**, a fifth pair of files that
  only a host wanting the pack compiles, as with finance and the
  programmer functions.
- **The version is 1.3.0.** Only functions are added, so this is a minor
  release.


## How it is tested

The question is asked absolutely, as it is everywhere else: is each answer
the correctly rounded value?

- **`auditmathstats.py`**: random cases against references worked out
  independently in Python.
  - **Statistics:** with `fractions`, including data built to put an
    answer exactly on a rounding boundary.
  - **Matrices:** with `fractions` and Gaussian fractions, including
    matrices with determinant ±1 (exact inverses), nearly singular ones,
    singular ones, and every size from 1 to 16.
  - **erf, erfc, φ, Φ and its upper tail:** by the alternating Taylor
    series of erf -- not the positive one the C++ uses -- in Python's
    `decimal`, forty digits past the answer and as many more as the
    terms' growth costs; an answer is judged only where the reference's
    whole error interval rounds one way.
  - **Φ⁻¹:** by its definition: Φ over the answer's rounding interval must
    reach p.
  - **Coverage:** bases 2, 7, 10, 12 and 16, and the eight rounding modes
    a target holds; refusals with their codes. 6,000 cases by default, in
    about six seconds.
- **`AddapticMathStatsTests`**, 109 checks: known values at 36 places;
  exact answers and ties in each half mode and in base seven; every
  refusal; bases mixed; identities (det(AB) = det(A)·det(B), A·A⁻¹ = I
  exactly, solving against I as inverting, the inverse undoing Φ);
  complex matrices.
  - SOLVE on x² − 2, cos x − x, a root found exactly, no root, f with no
    value, and the host's own code.
  - ∫ of 4/(1 + x²) from 0 to 1 against π, of 1/√x and ln x from 0 to 1,
    reversed and equal limits, and the host's own code.
  - Eight threads at once.

  CTest runs it as `mathstats`, and `ci/checks.sh` runs it as `mathstats`
  and the audit as `mathstats-audit`, the audit's quick size under the
  sanitizers.
