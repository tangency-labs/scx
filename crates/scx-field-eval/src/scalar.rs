// Written for solidcorex.
//! Scalar operations on local coordinates, spatial derivatives and enclosures.
use super::{Aabb, Error, GradientError, Id, Interval, Ivl, Node, Value, Vec3, at};
use scx_num::{fmath, trig::Trig};

#[derive(Clone, Copy)]
pub(super) enum Scalar {
    X,
    Y,
    Z,
    Constant(f64),
    Add,
    Sub,
    Mul,
    Div,
    Neg,
    Abs,
    Sqrt,
    Sin,
    Cos,
}

impl Scalar {
    pub(super) fn parse(node: Node) -> Result<(Self, Option<u32>, Option<u32>), Error> {
        Ok(match node {
            Node::X => (Self::X, None, None),
            Node::Y => (Self::Y, None, None),
            Node::Z => (Self::Z, None, None),
            Node::Constant(v) => (Self::Constant(v), None, None),
            Node::Add(a, b) => (Self::Add, Some(a), Some(b)),
            Node::Sub(a, b) => (Self::Sub, Some(a), Some(b)),
            Node::Mul(a, b) => (Self::Mul, Some(a), Some(b)),
            Node::Div(a, b) => (Self::Div, Some(a), Some(b)),
            Node::Neg(a) => (Self::Neg, Some(a), None),
            Node::Abs(a) => (Self::Abs, Some(a), None),
            Node::Sqrt(a) => (Self::Sqrt, Some(a), None),
            Node::Sin(a) => (Self::Sin, Some(a), None),
            Node::Cos(a) => (Self::Cos, Some(a), None),
            _ => return Err(Error::Unsupported),
        })
    }

    // Both callers check every result for finiteness before storing it.
    // Consequently division by zero and negative square roots abort even
    // when a later min/max would hide a nonfinite intermediate.
    #[inline]
    pub(super) fn values<const N: usize>(
        self,
        points: [Vec3; N],
        a: [f64; N],
        b: [f64; N],
    ) -> [f64; N] {
        match self {
            Self::X => points.map(|[x, _, _]| x),
            Self::Y => points.map(|[_, y, _]| y),
            Self::Z => points.map(|[_, _, z]| z),
            Self::Constant(c) => [c; N],
            Self::Add => combine(a, b, |x, y| x + y),
            Self::Sub => combine(a, b, |x, y| x - y),
            Self::Mul => combine(a, b, |x, y| x * y),
            Self::Div => combine(a, b, |x, y| x / y),
            Self::Neg => a.map(|x| -x),
            Self::Abs => a.map(f64::abs),
            Self::Sqrt => a.map(f64::sqrt),
            Self::Sin => trig_packet(a, fmath::sin),
            Self::Cos => trig_packet(a, fmath::cos),
        }
    }

    pub(super) fn eval(
        self,
        id: Id,
        p: Vec3,
        values: &[Value],
        i: Option<usize>,
        j: Option<usize>,
        gradients: bool,
    ) -> Result<Value, Error> {
        let zero = Value {
            v: 0.,
            grad: Ok([0.; 3]),
        };
        let a = i.map(|k| at(values, k)).transpose()?.unwrap_or(zero);
        let b = j.map(|k| at(values, k)).transpose()?.unwrap_or(zero);
        let (u, v) = (a.v, b.v);
        let [value] = self.values([p], [u], [v]);
        if !gradients {
            return Ok(Value {
                v: value,
                grad: Err(GradientError::unknown(id)),
            });
        }
        let pair = |f: fn(f64, f64, f64, f64) -> f64| -> Result<Vec3, GradientError> {
            let [l, m, n] = a.grad?;
            let [r, s, t] = b.grad?;
            Ok([f(l, r, u, v), f(m, s, u, v), f(n, t, u, v)])
        };
        let scale = |k: f64| a.grad.map(|g| g.map(|w| k * w));
        let grad = match self {
            Self::X => Ok([1., 0., 0.]),
            Self::Y => Ok([0., 1., 0.]),
            Self::Z => Ok([0., 0., 1.]),
            Self::Constant(_) => zero.grad,
            Self::Add => pair(|l, r, _, _| l + r),
            Self::Sub => pair(|l, r, _, _| l - r),
            Self::Mul => pair(|l, r, u, v| l * v + r * u),
            Self::Div => pair(|l, r, u, v| (l - r * (u / v)) / v),
            Self::Neg => scale(-1.),
            Self::Abs | Self::Sqrt if u == 0. => Err(GradientError::unknown(id)),
            Self::Abs => scale(u.signum()),
            Self::Sqrt => scale(0.5 / value),
            Self::Sin => scale(fmath::cos(u)),
            Self::Cos => scale(-fmath::sin(u)),
        };
        Ok(Value { v: value, grad })
    }

    pub(super) fn range(
        self,
        cell: Aabb,
        ranges: &[Interval],
        i: Option<usize>,
        j: Option<usize>,
    ) -> Result<Interval, Error> {
        let read = |k| -> Result<Ivl, Error> {
            let Interval { lo, hi } = at(ranges, k)?;
            Ok(Ivl::new(lo, hi))
        };
        let a = i.map(read).transpose()?.unwrap_or_else(|| Ivl::from(0.));
        let b = j.map(read).transpose()?.unwrap_or_else(|| Ivl::from(0.));
        let [x, y, z] = cell.min;
        let [u, v, w] = cell.max;
        let r = match self {
            Self::X => Ivl::new(x, u),
            Self::Y => Ivl::new(y, v),
            Self::Z => Ivl::new(z, w),
            Self::Constant(c) => Ivl::from(c),
            Self::Add if a.lo >= 0. && b.lo >= 0. => {
                // Preserve nonnegativity of sums of squares across zero.
                let sum = a.add_ulp(b);
                Ivl::new(sum.lo.max(0.), sum.hi)
            }
            Self::Add => a.add_ulp(b),
            Self::Sub => a.sub_ulp(b),
            Self::Mul if i == j => {
                let t = Ivl::new(a.mig(), a.mag());
                let square = t.mul_ulp(t);
                Ivl::new(square.lo.max(0.), square.hi)
            }
            Self::Mul => a.mul_ulp(b),
            Self::Div => a.div_ulp(b),
            Self::Neg => Ivl::new(-a.hi, -a.lo),
            Self::Abs => Ivl::new(a.mig(), a.mag()),
            Self::Sqrt if a.lo < 0. => return Err(Error::Unknown),
            Self::Sqrt => a.sqrt_ulp(),
            Self::Sin => a.sin_cos().0,
            Self::Cos => a.sin_cos().1,
        };
        Ok(Interval { lo: r.lo, hi: r.hi })
    }
}

#[inline]
fn combine<const N: usize>(mut a: [f64; N], b: [f64; N], f: impl Fn(f64, f64) -> f64) -> [f64; N] {
    for (x, y) in a.iter_mut().zip(b) {
        *x = f(*x, y);
    }
    a
}

// Adjacent points often share a section angle. Compare bits to preserve
// negative zero in sin, and never retain results across parameter edits.
#[inline]
fn trig_packet<const N: usize>(a: [f64; N], f: impl Fn(f64) -> f64) -> [f64; N] {
    if let Some(&x) = a.first()
        && a.iter().all(|y| y.to_bits() == x.to_bits())
    {
        return [f(x); N];
    }
    a.map(f)
}
