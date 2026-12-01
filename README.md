# polynomial-tools

A small Rust library for polynomials with `f64` coefficients, supporting evaluation, addition, and multiplication.

## Usage

```rust
use polynomial_tools::Polynomial;

fn main() {
    // 1 + 2x + 3x^2
    let p = Polynomial::new(&[1.0, 2.0, 3.0]);
    assert!((p.eval(2.0) - 17.0).abs() < 1e-12);

    let q = Polynomial::new(&[1.0, 1.0]); // 1 + x
    let sum = p.add(&q);
    let product = p.mul(&q);

    println!("sum: {:?}", sum.coeffs());
    println!("product: {:?}", product.coeffs());
}
```

## Why this exists

The point of this library is to make the representation of a polynomial explicit and predictable. Coefficients are stored in ascending order of degree, and trailing zeros are trimmed after every operation. That means two polynomials that are mathematically equal always compare equal and always report the same degree. The trade-off is that `Polynomial::new` and every arithmetic operation do a small amount of bookkeeping to keep the invariant; in exchange, callers never have to wonder whether `[1.0, 2.0, 0.0]` and `[1.0, 2.0]` are the same polynomial.

## The awkward edge

The zero polynomial has degree `0` by convention, not `-1` and not `Option`. This keeps `degree()` total and avoids forcing callers to unwrap a value that is almost always used as an upper bound on the number of terms. If you need to distinguish the zero polynomial from a non-zero constant, check `coeffs().is_empty()`.

## API

- `Polynomial::new(&[f64]) -> Polynomial`
- `Polynomial::zero() -> Polynomial`
- `Polynomial::degree(&self) -> usize`
- `Polynomial::coeffs(&self) -> &[f64]`
- `Polynomial::eval(&self, x: f64) -> f64`
- `Polynomial::add(&self, other: &Polynomial) -> Polynomial`
- `Polynomial::mul(&self, other: &Polynomial) -> Polynomial`

## Testing

```
cargo test --verbose
```

Floating-point comparisons in the tests use a tolerance of `1e-12`; exact equality is only asserted for coefficients that are produced by exact operations.
