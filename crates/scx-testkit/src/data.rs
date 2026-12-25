// Written for solidcorex. Apache-2.0.
//! Plain B-spline and NURBS data: what the generators produce and a library under test
//! takes. [`CurveData::exact`] and [`SurfaceData::exact`] give the exact reference.

use crate::nurbs::{Curve, Error, Surface};

/// A B-spline or NURBS curve as plain doubles.
#[derive(Clone, Debug, PartialEq)]
pub struct CurveData<const D: usize> {
    /// The degree `p`.
    pub degree: usize,
    /// `n + p + 1` nondecreasing knots.
    pub knots: Vec<f64>,
    /// The `n` control points.
    pub points: Vec<[f64; D]>,
    /// The weights (`None`: all 1).
    pub weights: Option<Vec<f64>>,
}

impl<const D: usize> CurveData<D> {
    /// The exact curve these doubles describe.
    pub fn exact(&self) -> Result<Curve<D>, Error> {
        Curve::new(
            self.degree,
            &self.knots,
            &self.points,
            self.weights.as_deref(),
        )
    }
}

/// A cubic by linear net over `[-80, 80]` each way, `y` its `v`: its `x` runs as `u` within `even`
/// of the middle and a tenth as fast beyond, and its height is `z` of that `x`, both at the control
/// points; over a knot span each is in its control points' hull. What lies within a reach of the
/// middle runs on far past the parameters that the partials there ask for (row `PF7997`).
#[must_use]
pub fn slowed_net(even: f64, z: impl Fn(f64) -> f64) -> SurfaceData<3> {
    let mut knots_u = vec![-80.0; 3];
    knots_u.extend((-160..=160).map(|i| 0.5 * f64::from(i)));
    knots_u.extend([80.0; 3]);
    let inner = knots_u.get(1..knots_u.len() - 1).unwrap_or_default();
    let points = inner
        .windows(3)
        .flat_map(|w| {
            let u = w.iter().sum::<f64>() / 3.0;
            let near = u.clamp(-even, even);
            let x = near + (u - near) / 10.0;
            [-80.0, 80.0].map(|y| [x, y, z(x)])
        })
        .collect();
    SurfaceData {
        degrees: (3, 1),
        knots_u,
        knots_v: vec![-80.0, -80.0, 80.0, 80.0],
        points,
        weights: None,
    }
}

/// A B-spline or NURBS surface as plain doubles, control points row-major (`i * nv + j`).
#[derive(Clone, Debug, PartialEq)]
pub struct SurfaceData<const D: usize> {
    /// `(pu, pv)`.
    pub degrees: (usize, usize),
    /// The knots along `u`.
    pub knots_u: Vec<f64>,
    /// The knots along `v`.
    pub knots_v: Vec<f64>,
    /// The `nu * nv` control points.
    pub points: Vec<[f64; D]>,
    /// The weights (`None`: all 1).
    pub weights: Option<Vec<f64>>,
}

impl<const D: usize> SurfaceData<D> {
    /// The exact surface these doubles describe.
    pub fn exact(&self) -> Result<Surface<D>, Error> {
        Surface::new(
            self.degrees,
            &self.knots_u,
            &self.knots_v,
            &self.points,
            self.weights.as_deref(),
        )
    }
}
