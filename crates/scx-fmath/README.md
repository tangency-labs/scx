# scx-fmath

solidcorex's own elementary functions, correctly rounded, with the same bits on every platform. It
depends on nothing in the workspace and nothing outside the standard library, so it can be used on
its own.

## What it handles

- `fmath`: sine, cosine, tangent and their inverses (in radians, and `sind`, `cosd` and `sincosd`
  in degrees), the hyperbolic functions and their inverses, exponentials, logarithms, powers,
  `cbrt`, `hypot`, `erfc` and `ln_gamma`. Its page states the accuracy, how it was measured and
  where the proofs are.
- `eft`: the error-free transformations (`two_sum`, `fast_two_sum`, `two_prod`, `fma` and the like)
  that give a sum or product of two doubles with its exact rounding error.

## Main entry points

Each function of `fmath` is also at the crate's root:

```rust
let (s, c) = scx_fmath::sin_cos(0.5);
assert_eq!(s, scx_fmath::fmath::sin(0.5));
assert_eq!(c, scx_fmath::cos(0.5));
```

## How it fits

Below `scx-num`, beside `scx-base`. `scx-num` re-exports both modules for now, so
`scx_num::fmath` and `scx_num::eft` are the same functions.

## Tests

`tests/data/` holds CORE-MATH's worst cases and Berkeley TestFloat's fused multiply-add cases, with
their origins and licences in its [README](tests/data/README.md).

## More

- [Public items](../../docs/api/scx-fmath.md). This page is generated and may lag behind the source.
- [Design and proofs](../../docs/research/70-fmath-correct-rounding.md)
- [Licences and sources](../../docs/06-licence-and-source.md)
