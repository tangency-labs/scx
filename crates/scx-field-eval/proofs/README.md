# What the solver checks

Run outside the Rust dependency graph with Python 3 and the pinned solver.

```sh
python3 -m venv target/scx-proofs
target/scx-proofs/bin/python -m pip install z3-solver==4.15.4.0
target/scx-proofs/bin/python crates/scx-field-eval/proofs/check.py
```

Each check asks for a counterexample. Unsatisfiability discharges the
obligation under the given assumptions. The script fails on unknown,
timeout or a model. No finite test grid is used.

## Link to the interval evaluator

1. The two floating-point queries quantify by counterexample over **all**
   64-bit patterns for a finite value and a possible intermediate value.
   They check strict order and absence of a representable value between
   the input and the bit-level successor or predecessor. This includes both
   signed zeroes, subnormals and the transition to infinity.
2. The real arithmetic lemma assumes the rounded result is at least as
   close as either finite neighbour. An exact value outside the neighbours
   would be closer to one of them, a contradiction. This is why the
   one-step widening used by scx-num Ivl::outward_ulp suffices for
   correctly rounded operations in the finite case. Infinite or unordered
   endpoints cannot produce a finite certificate in the evaluator.
3. The real interval queries check inclusion in the exact endpoint hull
   for addition, subtraction, multiplication, non-singular division,
   Boolean min/max/difference, absolute value and shared squares. Monotonicity
   on nonnegative values justifies endpoint square roots. A rounded minimum
   moved down is no greater than the exact minimum, since all rounded
   endpoints cover their exact counterparts after widening and predecessor
   is monotone. The analogous statement holds for maxima.
4. By induction in topological order, a graph composed of these operations
   has enclosing ranges if its leaves do, arithmetic is correctly rounded,
   and every operation is defined over its entire input interval. A cell
   can be removed from zero isolation only if its interval strictly
   excludes zero. Zero equality alone does not imply a crossing.
5. Two separate real arithmetic checks bound the chord and the zero-twist
   wing section using the intended exact 12% thickness ratio. The literal
   0.12 in the file is binary64, so these are ideal design statements.

## Trust boundary

These are proofs of the mathematical obligations in the script. They rely
on Z3, the correspondence of its bit model with Rust next_up and next_down,
IEEE nearest rounding and gradual underflow. They do not verify Rust or
LLVM by translation, transcendental enclosures, the B-rep oracle, WGSL,
topological equivalence, aerodynamics or manufacturing suitability.
Intervals enclose mathematical values. A long chain of rounded point
evaluations can differ from the exact result. Use interval queries for
decisions requiring conservative evidence. Undefined domains, stale data
and exhausted budgets are never evidence of absence.

## Volume, interference and symbolic cuts

Additional obligations prove that a bisection covers the parent interval,
box volumes add across a split, and strict interval signs imply the two
decisive interference outcomes. At budget exhaustion the algorithms must
account for every unvisited region. Tests exercise that implementation
condition separately.

The last four implications support `Solid::clearance_lower_bound`.
For a point in a difference cut, max(stock, gap − distance) ≤ 0 implies
distance ≥ gap. Another subtraction preserves the guarantee, an
intersection can take the stronger guarantee and a union needs both
branches and takes the weaker guarantee. This is a conditional theorem
about the ideal definition. It cannot establish nonemptiness or that a
numerical provider computes exact signed distance. Frame changes invalidate
the inference. No result about a rendered triangle follows from this rule.

## Fixed-cost GPU admission

The three device checks model the reservation and group count in
`scx-field-gpu/src/queue.wgsl`. For a chunk of up to 65,536 points, a
positive per-point cost up to 2,048 and any unsigned 32-bit allowance,
the integer cutoff admits the longest affordable prefix. Its cost fits
in 32 bits. Groups of 64 cover the prefix with fewer than 64 extra lanes.
The shader must still guard those lanes. These checks assume the host
enforces the input caps. They establish arithmetic properties only.
Device scheduling, queue ordering, memory visibility and cancellation
require separate tests.

The two host checks model nonempty admission with a u64 saturating counter,
a positive u32 instruction cost and any u64 initial balance. They verify
that the unlimited sentinel admits every job, a finite limit admits exactly
the jobs that fit, and a refusal records through the first unaffordable
point. This includes already overdrawn budgets. Saturating the product
before adding it gives the same result as saturating the total because
both operands are nonnegative.
