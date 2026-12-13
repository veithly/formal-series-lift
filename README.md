# Formal Series Lift

Exact coefficient-by-coefficient calculations for formal power series
over the integers. The precision is an explicit number of coefficients;
there are no floating-point approximations or convergence assumptions.

```python
from formal_series_lift import lift_factors, multiply, solve_shifted_quadratic

g, h = lift_factors([6, 1, 0, 0], 2, 3)
assert multiply(g, h, 4) == (6, 1, 0, 0)

# w + 2 X w² = 1 modulo X³
assert solve_shifted_quadratic([1, 0, 0], 2) == (1, -2, 8)
```

`lift_factors` uses a Bézout identity for the input constant factors
to reduce the problem to a single shifted quadratic recurrence, then
verifies the resulting truncated product. The factors must be
coprime integers. `solve_shifted_quadratic` computes the unique
truncated solution to `w + c X w² = t` and verifies the identity.
Neither routine factors arbitrary series or decides irreducibility.

Python standard library only. Quadratic many coefficient-product
operations in the requested precision; integer bit lengths can grow.
Run `python3 -B -m unittest -v` for reference-convolution and roundtrip
tests, including negative and zero coefficients.
