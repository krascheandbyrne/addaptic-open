# Finance functions: a proposed API

*Agreed 2026-11-28; being implemented on the `finance` branch.*

Addaptic 1.1.0 would add the financial mathematics a business calculator
needs: the time value of money, net present value and internal rate of
return over grouped cash flows, bond price and yield, and amortisation.
Every answer is correctly rounded, as everything else in the engine is,
and every answer that is exact is written short.

They are the parts of a financial calculator that are arithmetic. What is
not arithmetic stays with the program that uses them: calendars and day
counts, the registers a calculator keeps, simple interest, depreciation,
percentages. Each of those is exact arithmetic finished by one division,
which a host can do with what the engine has now and lose nothing.


## Conventions

- **The prefix is `lzf_`**, as the complex functions' is `lzc_`.
- **Rates are percent**, per period, as a financial calculator shows them:
  5 is five percent. A function divides by a hundred inside, at its working
  width. A host that divided first would round once in any base but ten,
  where a hundredth does not terminate.
- **Signs follow the cash.** Money received is positive and money paid out
  negative, so a loan's present value and its payments have opposite signs.
  A problem whose signs cannot balance has no solution.
- **The target is required**, as for the means of a list: these functions
  have several operands and no left one to update. A null target is
  `kFailed`. Operands are never modified, so a target may be one of them.
- **An answer comes back in the base of the first operand**, any other
  brought into it, as in the rest of the engine. Finance is decimal by
  nature, and a host may well work in base ten alone.
- **Correctly rounded** means the value the exact mathematics gives, rounded
  once at the working precision in the target's rounding mode. Where that
  value is exact it is written short: a rate of nought gives a payment that
  is exactly a quotient.
- **Errors** are reported as elsewhere: the result zeroed, flagged, and a
  code returned. `kFailed` for an argument outside the domain (a rate at or
  below −100 percent, a negative count), `kTooLarge` for an answer past the
  answer limit, `kUndefinedResult` where the mathematics has no value, and
  one new code:

```cpp
const long	kNoSolution = 7;	// an equation with no root in its domain
```


## The time value of money

The five values of an annuity, any four of which give the fifth:

| | |
|---|---|
| `n` | the number of periods; need not be whole |
| `rate` | the interest rate per period, in percent, above −100 |
| `pv` | the present value |
| `pmt` | the payment each period |
| `fv` | the future value |

They are bound by one equation, with `i = rate/100` and `S` nought for
payments at the end of each period or one for payments at the start:

    pv (1 + i)^n  +  pmt (1 + i S) ((1 + i)^n − 1) / i  +  fv  =  0

and at a rate of nought, `pv + pmt n + fv = 0`.

```cpp
enum PaymentTiming : int
{
	PT_end = 0,		// payments at the end of each period: an ordinary annuity
	PT_begin		// at the start: an annuity due
};

long	lzf_tvm_n	( CLZNumber* rate, CLZNumber* pv, CLZNumber* pmt, CLZNumber* fv,
			  PaymentTiming timing, CLZNumber* targetNumber );
long	lzf_tvm_rate	( CLZNumber* n, CLZNumber* pv, CLZNumber* pmt, CLZNumber* fv,
			  PaymentTiming timing, CLZNumber* targetNumber, CLZNumber* guess = nullptr );
long	lzf_tvm_pv	( CLZNumber* n, CLZNumber* rate, CLZNumber* pmt, CLZNumber* fv,
			  PaymentTiming timing, CLZNumber* targetNumber );
long	lzf_tvm_pmt	( CLZNumber* n, CLZNumber* rate, CLZNumber* pv, CLZNumber* fv,
			  PaymentTiming timing, CLZNumber* targetNumber );
long	lzf_tvm_fv	( CLZNumber* n, CLZNumber* rate, CLZNumber* pv, CLZNumber* pmt,
			  PaymentTiming timing, CLZNumber* targetNumber );
```

- **`pv`, `pmt`, `fv`** have closed forms in `(1 + i)^n`, worked at guard
  digits and taken again wider near a rounding boundary, as the
  transcendental functions are.
- **`n`** is `ln((pmt (1 + i S) − fv i) / (pmt (1 + i S) + pv i)) / ln(1 + i)`,
  and `−(pv + fv) / pmt` at a rate of nought. It is the exact value,
  fractional or not. Rounding it up to whole periods, as a business
  calculator does, is the host's to choose. `kNoSolution` where the
  logarithm's argument is not positive: payments that never pay the loan.
- **`rate`** has no closed form. The function brackets the root, refines it,
  and certifies its rounding: the answer is the rounded value `x` for which
  the equation changes sign between `x` less half a unit in its last place
  and `x` plus half. When the cash flows (`pv`, then `pmt` n times, then `fv`)
  change sign once, the root above −100 percent is unique. When they change
  sign more than once there may be several, and the one nearest `guess` is
  returned, nought percent when no guess is given: found by stepping out
  from the guess either side, a percentage point and then doubling, each
  step sampled at eight points and the points of both sides tried nearest
  first. So "nearest" is nearest to within an eighth of the step, and two
  roots closer together than that look like none. `kNoSolution` when there
  is none. A rate is written to the width: one exact by coincidence
  (five percent exactly, say) is not known to be, so it is not written
  short.
- **A fractional `n`** is compounded throughout. A business calculator's
  option of simple interest over an odd first period is not part of this,
  and could come later as a further argument.


## Net present value and internal rate of return

A list of cash flows grouped as a calculator enters them: `flows[0]` at time
nought, then each later flow repeated `counts[j]` times in turn.

```cpp
long	lzf_npv		( CLZNumber* rate, CLZNumber** flows, long* counts, long groups,
			  CLZNumber* targetNumber );
long	lzf_irr		( CLZNumber** flows, long* counts, long groups,
			  CLZNumber* targetNumber, CLZNumber* guess = nullptr );
long	lzf_sign_changes( CLZNumber** flows, long* counts, long groups );
```

- **`counts`** may be null, every flow then counted once. `counts[0]` is
  not read: the flow at time nought happens once. A count below one is
  `kFailed`.
- **`lzf_npv`** is `Σ flow / (1 + rate/100)^t` over every period `t`,
  correctly rounded as one sum, not term by term.
- **`lzf_irr`** is the rate at which the net present value is nought,
  found and certified as `lzf_tvm_rate`'s is, nearest `guess` (nought when
  none is given) where there are several, and `kNoSolution` where there are
  none.
- **`lzf_sign_changes`** counts the changes of sign along the flows,
  noughts skipped. None means no rate of return exists; one means exactly
  one does; more means there may be several, and a host may want to say so.
  It returns the count, or −1 for flows it cannot read.


## Bonds

A bond's price for a yield, and its yield for a price, on a coupon
schedule. The dates are the host's: it counts the days by the bond's
convention (actual/actual, 30/360) and passes the counts as numbers.

```cpp
long	lzf_bond_price	( CLZNumber* yield, CLZNumber* coupon, CLZNumber* redemption,
			  long frequency, long periods,
			  CLZNumber* daysToNext, CLZNumber* daysInPeriod,
			  CLZNumber* priceTarget, CLZNumber* accruedTarget = nullptr );
long	lzf_bond_yield	( CLZNumber* price, CLZNumber* coupon, CLZNumber* redemption,
			  long frequency, long periods,
			  CLZNumber* daysToNext, CLZNumber* daysInPeriod,
			  CLZNumber* targetNumber );
```

| | |
|---|---|
| `yield`, `coupon` | annual, in percent |
| `redemption` | per hundred of face value; 100 for redemption at par |
| `frequency` | coupons a year: 1, 2, 4 or 12; anything else is `kFailed` |
| `periods` | whole coupon periods from settlement to redemption, at least one |
| `daysToNext` | days from settlement to the next coupon |
| `daysInPeriod` | days in the coupon period that holds settlement |

- **The price** is the clean price per hundred, by the standard formula: the
  redemption and each coupon discounted at `yield/frequency` over
  `k − 1 + daysToNext/daysInPeriod` periods, less the interest accrued.
  With one period left, simple interest over the fraction, as the standard
  has it. The accrued interest, `(coupon/frequency) (1 − daysToNext/daysInPeriod)`,
  goes to `accruedTarget` when one is given.
- **The yield** is the root of the price, certified as the rate of return
  is. The price falls as the yield rises, so the root is unique.


## Amortisation

What a run of payments does to a loan: the interest they pay, the principal
they repay, and the balance after them.

```cpp
long	lzf_amortize	( CLZNumber* rate, CLZNumber* balance, CLZNumber* pmt,
			  long first, long payments, PaymentTiming timing,
			  CLZNumber* quantum,
			  CLZNumber* interestTarget, CLZNumber* principalTarget,
			  CLZNumber* balanceTarget );
```

- **`first`** is the number of the first payment in the run, from one, and
  `payments` how many: a host amortising a year at a time calls it with
  1 and 12, then 13 and 12. With payments at the start of each period the
  first payment of the loan pays no interest, and `first` says which that is.
  The balance passed is the balance at the start of the run.
- **Each period's interest is rounded to `quantum`**, as money is: to the
  places `quantum` has, in `interestTarget`'s rounding mode. A quantum of
  0.01 rounds to cents; a calculator that rounds to its display passes a
  quantum of that many places. The interest is worked exactly (in base
  ten; sixty places past the money's in a base where a hundredth does not
  end) and rounded once. A null quantum rounds it at the working precision
  instead.
- **The results are exact** given that rounding: each is a sum of rounded
  interest and of payments, and nothing else is rounded. Signs follow the
  cash, as in the rest of the family. Any of the three targets may be null,
  but not all.


## What stays out

- **Calendars and day counts.** Adding days to a date, counting days
  between dates actual or 30/360, the day of the week. They are not
  arithmetic on numbers, and a host has a calendar of its own.
- **Simple interest, depreciation, percentages.** Each is exact arithmetic
  finished by one division, which a host does with `lz_multiply` and
  `lz_divide` and rounds once, so the engine adds nothing to them.
- **A calculator's registers and modes**: the five values, the cash-flow
  list, payment timing as a setting. The functions take values; keeping
  them is the host's.


## Files and the release

- **The code lives in `LZFinance.{h,cpp}`**, a third pair that only a host
  wanting finance compiles. The core stays "two source files, no
  dependencies", and the README can say "and one more for finance".
- **The version is 1.1.0.** Added functions and one added error code break
  no caller, so this is a minor release by the README's rule.


## Answers on a rounding boundary

An answer that lies exactly on a boundary — a half, for the half modes, or
a place, for the directed ones — and is reached through a division that
does not end is only ever approximated: −96.9895 is a quotient by 1.728,
and every width works it out a little to one side. Widening never settles
it. So at the cap the equation decides. Cleared of its divisions — the
annuity's times `100^n r`, the net present value times `(100 + r)^T` — it
is sums of products of numbers that end, which the engine works exactly,
and its sign at the boundary says which side the answer lies, or that it
lies on it, when it is rounded by the mode's rule for a tie. The rate of
return and the annuity's rate use the same signs to certify a root that
lies within the cap of a stretch's end.

That needs a whole number of periods, every operand in the one base, and a
term short enough to work exactly (about forty thousand digits). Past
those, the widest width's answer stands; that leaves a bond's price and
yield, whose fractional period makes the powers irrational, and the number
of periods, a logarithm.


## How it is tested

As the rest of the engine is, the question asked absolutely: is each answer
the correctly rounded value?

- **`auditfinance.py`**: random cases of every function across magnitudes
  and the edges — a rate of nought, rates near −100 percent, long and
  fractional terms, payments that never pay the loan — against references
  worked out independently in Python's `decimal`: its own root finding, a
  bond's price summed payment by payment, amortisation replayed exactly.
- **`auditfinance_edges.py`**: answers built to lie on a rounding boundary
  or within `b^-(places+k)` of one, for k from 3 to 60, in bases 2, 7, 10, 12
  and 16 and every mode a target can hold. The operand that puts the answer
  there is worked out exactly with Python's fractions, and the reference
  rounded exactly, ties included. Also cash flows with two and three rates
  of return, and a guess clearly nearer one.
- **`AddapticFinanceTests`**: known values, exact answers, ties in each half
  mode, bases and modes, every refusal, several rates of return, identities
  — solve for one value and back again, the net present value at the rate
  of return, a whole loan amortised — and eight threads at once, each
  answer the one a single thread gives. It needs no Python and runs in a
  fraction of a second; CTest runs it as `finance`, and `ci/checks.sh` runs
  it and both audits.
