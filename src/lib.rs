//! A tiny polynomial library for `f64` coefficients.
//!
//! Polynomials are stored in ascending order of degree: `coeffs[0]` is the
//! constant term, `coeffs[1]` the linear coefficient, and so on. Trailing
//! zeros are trimmed after every operation so that two polynomials that are
//! mathematically equal always compare equal and have a stable degree.

/// A polynomial with `f64` coefficients.
///
/// The coefficients are kept in ascending order of degree and the highest
/// coefficient is never zero (except for the zero polynomial, which has an
/// empty coefficient vector).
#[derive(Debug, Clone, PartialEq)]
pub struct Polynomial {
    coeffs: Vec<f64>,
}

impl Polynomial {
    /// Builds a polynomial from coefficients in ascending order.
    ///
    /// Trailing zeros are removed so the stored degree is exact. An empty
    /// slice, or a slice whose entries are all zero, produces the zero
    /// polynomial.
    pub fn new(coeffs: &[f64]) -> Self {
        let mut p = Polynomial {
            coeffs: coeffs.to_vec(),
        };
        p.trim();
        p
    }

    /// Returns the zero polynomial.
    pub fn zero() -> Self {
        Polynomial { coeffs: Vec::new() }
    }

    /// Returns the degree of the polynomial.
    ///
    /// The zero polynomial has degree `0` by convention; this keeps `degree`
    /// total and avoids `Option` noise in callers that only need an upper
    /// bound on the number of terms.
    pub fn degree(&self) -> usize {
        if self.coeffs.is_empty() {
            0
        } else {
            self.coeffs.len() - 1
        }
    }

    /// Returns the coefficients in ascending order of degree.
    pub fn coeffs(&self) -> &[f64] {
        &self.coeffs
    }

    /// Evaluates the polynomial at `x` using Horner's method.
    ///
    /// Horner's method is used because it needs only `n` multiplications and
    /// `n` additions for a degree-`n` polynomial, and it avoids the overflow
    /// that naive power accumulation can cause for large degrees.
    pub fn eval(&self, x: f64) -> f64 {
        let mut acc = 0.0;
        for &c in self.coeffs.iter().rev() {
            acc = acc * x + c;
        }
        acc
    }

    /// Adds two polynomials.
    pub fn add(&self, other: &Polynomial) -> Polynomial {
        let len = self.coeffs.len().max(other.coeffs.len());
        let mut out = vec![0.0; len];
        for (i, out_i) in out.iter_mut().enumerate() {
            let a = self.coeffs.get(i).copied().unwrap_or(0.0);
            let b = other.coeffs.get(i).copied().unwrap_or(0.0);
            *out_i = a + b;
        }
        Polynomial::new(&out)
    }

    /// Multiplies two polynomials.
    pub fn mul(&self, other: &Polynomial) -> Polynomial {
        if self.coeffs.is_empty() || other.coeffs.is_empty() {
            return Polynomial::zero();
        }
        let mut out = vec![0.0; self.coeffs.len() + other.coeffs.len() - 1];
        for (i, &a) in self.coeffs.iter().enumerate() {
            if a == 0.0 {
                continue;
            }
            for (j, &b) in other.coeffs.iter().enumerate() {
                out[i + j] += a * b;
            }
        }
        Polynomial::new(&out)
    }

    /// Removes trailing zero coefficients.
    fn trim(&mut self) {
        while let Some(&last) = self.coeffs.last() {
            if last == 0.0 {
                self.coeffs.pop();
            } else {
                break;
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const EPS: f64 = 1e-12;

    fn approx_eq(a: f64, b: f64) -> bool {
        (a - b).abs() < EPS
    }

    #[test]
    fn new_trims_trailing_zeros() {
        let p = Polynomial::new(&[1.0, 2.0, 0.0, 0.0]);
        assert_eq!(p.coeffs(), &[1.0, 2.0]);
        assert_eq!(p.degree(), 1);
    }

    #[test]
    fn zero_polynomial_has_empty_coeffs_and_degree_zero() {
        let p = Polynomial::zero();
        assert!(p.coeffs().is_empty());
        assert_eq!(p.degree(), 0);
        assert!(approx_eq(p.eval(3.0), 0.0));
    }

    #[test]
    fn eval_constant_and_linear() {
        let p = Polynomial::new(&[3.0]);
        assert!(approx_eq(p.eval(100.0), 3.0));

        let q = Polynomial::new(&[1.0, 2.0]); // 1 + 2x
        assert!(approx_eq(q.eval(0.0), 1.0));
        assert!(approx_eq(q.eval(4.0), 9.0));
    }

    #[test]
    fn eval_quadratic_matches_direct_computation() {
        let p = Polynomial::new(&[1.0, -2.0, 3.0]); // 1 - 2x + 3x^2
        let x = 2.5;
        let direct = 1.0 - 2.0 * x + 3.0 * x * x;
        assert!(approx_eq(p.eval(x), direct));
    }

    #[test]
    fn add_aligns_degrees() {
        let a = Polynomial::new(&[1.0, 2.0]); // 1 + 2x
        let b = Polynomial::new(&[3.0]); // 3
        let sum = a.add(&b);
        assert_eq!(sum.coeffs(), &[4.0, 2.0]);
        assert!(approx_eq(sum.eval(1.0), 6.0));
    }

    #[test]
    fn add_cancels_to_zero_polynomial() {
        let a = Polynomial::new(&[1.0, 2.0]);
        let b = Polynomial::new(&[-1.0, -2.0]);
        let sum = a.add(&b);
        assert!(sum.coeffs().is_empty());
        assert_eq!(sum.degree(), 0);
    }

    #[test]
    fn add_zero_is_identity() {
        let a = Polynomial::new(&[5.0, -1.0, 0.5]);
        let sum = a.add(&Polynomial::zero());
        assert_eq!(sum, a);
    }

    #[test]
    fn mul_linear_by_linear() {
        let a = Polynomial::new(&[1.0, 1.0]); // 1 + x
        let b = Polynomial::new(&[1.0, -1.0]); // 1 - x
        let prod = a.mul(&b); // 1 - x^2
        assert_eq!(prod.coeffs(), &[1.0, 0.0, -1.0]);
        assert!(approx_eq(prod.eval(2.0), -3.0));
    }

    #[test]
    fn mul_by_zero_is_zero() {
        let a = Polynomial::new(&[1.0, 2.0, 3.0]);
        let prod = a.mul(&Polynomial::zero());
        assert!(prod.coeffs().is_empty());
    }

    #[test]
    fn mul_trims_trailing_zero_products() {
        // (x) * (x) = x^2, but the result vector would have length 3 if we
        // did not trim the leading zero constant.
        let x = Polynomial::new(&[0.0, 1.0]);
        let prod = x.mul(&x);
        assert_eq!(prod.coeffs(), &[0.0, 0.0, 1.0]);
        assert_eq!(prod.degree(), 2);
    }

    #[test]
    fn degree_of_constant_is_zero() {
        let p = Polynomial::new(&[7.0]);
        assert_eq!(p.degree(), 0);
    }

    #[test]
    fn coeffs_are_ascending() {
        let p = Polynomial::new(&[1.0, 2.0, 3.0]);
        assert_eq!(p.coeffs(), &[1.0, 2.0, 3.0]);
    }
}
