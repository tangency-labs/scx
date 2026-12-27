// Written for solidcorex. Apache-2.0.
//! A surface as the [proof](super::cross) reads it: its partials enclosed over parts of the domain.

use scx_num::interval::Ivl;
use scx_num::vector3d::Vec3;

use super::{Cell, Halt, Range, Work};
use crate::{About, NurbsSurface, ParamAxis, Result};

/// A box in space or of vectors.
pub(super) type Box3 = [Ivl; 3];

/// `a . b`.
pub(super) fn dot(a: Vec3, b: Box3) -> Ivl {
    let [x, y, z] = b;
    x.times_point(a.x) + y.times_point(a.y) + z.times_point(a.z)
}

/// The interval `[-h, h]`.
pub(super) fn about(h: f64) -> Ivl {
    Ivl::new(-h, h)
}

/// The rows `r0`, `r1` in the plane of `a` and `b` with `r0.a = r1.b = 1`, `r0.b = r1.a = 0`, but
/// for rounding.
pub(super) fn dual(a: Vec3, b: Vec3) -> Option<[Vec3; 2]> {
    let (aa, ab, bb) = (a.dot(a), a.dot(b), b.dot(b));
    let det = aa * bb - ab * ab;
    if !(det.is_finite() && det > 1.0e-20 * aa * bb) {
        return None;
    }
    Some([
        (a * bb - b * ab) * (1.0 / det),
        (b * aa - a * ab) * (1.0 / det),
    ])
}

/// The surface.
pub(super) struct Sheet<'a> {
    pub(super) net: &'a NurbsSurface<3>,
    pub(super) zone: f64,
    /// The units a point or a piece is charged.
    pub(super) units: usize,
    pub(super) domain: Cell,
    /// The knot lines each way.
    pub(super) breaks: [Vec<f64>; 2],
    /// Those of them the surface may have a corner on.
    pub(super) corners: [Vec<f64>; 2],
    /// Whether it is of degree 1 each way.
    pub(super) straight: [bool; 2],
    /// Whether the surface closes each way.
    pub(super) closed: [bool; 2],
}

impl<'a> Sheet<'a> {
    /// `None` where a weight is not positive.
    pub(super) fn new(
        net: &'a NurbsSurface<3>,
        zone: f64,
        work: &mut Work<'_>,
    ) -> Result<Option<Self>> {
        // The weights and the end rows are walked.
        work.step(net.points().points().len())?;
        if net
            .weights()
            .is_some_and(|w| w.points().iter().any(|&w| w.is_nan() || w <= 0.0))
        {
            return Ok(None);
        }
        let dom = net.domain();
        let axes = [ParamAxis::U, ParamAxis::V];
        let [p, q] = axes.map(|axis| net.degree(axis) + 1);
        Ok(Some(Self {
            net,
            zone,
            units: (p * q).div_ceil(16),
            domain: [[dom.x_min(), dom.x_max()], [dom.y_min(), dom.y_max()]],
            breaks: axes.map(|axis| {
                net.knot_vector(axis)
                    .breakpoints()
                    .map(|(t, _)| t)
                    .collect()
            }),
            straight: axes.map(|axis| net.degree(axis) == 1),
            corners: axes.map(|axis| {
                let degree = net.degree(axis);
                net.knot_vector(axis)
                    .breakpoints()
                    .filter(|&(_, held)| held >= degree)
                    .map(|(t, _)| t)
                    .collect()
            }),
            closed: axes.map(|axis| net.closes(axis)),
        }))
    }

    /// Where the knot lines cut `range` of the parameter `axis`.
    fn cuts(&self, axis: usize, [lo, hi]: Range) -> Vec<Range> {
        let mut at = vec![lo];
        if let Some(breaks) = self.breaks.get(axis) {
            at.extend(breaks.iter().copied().filter(|&t| lo < t && t < hi));
        }
        at.push(hi);
        at.windows(2)
            .filter_map(|w| match w {
                &[a, b] => Some([a, b]),
                _ => None,
            })
            .collect()
    }

    /// `Su` and `Sv` over `cell`, part by part between its knot lines; unproved where they cannot
    /// be enclosed.
    pub(super) fn partials(
        &self,
        cell: Cell,
        work: &mut Work<'_>,
    ) -> core::result::Result<Vec<[Box3; 2]>, Halt> {
        let [us, vs] = [self.cuts(0, cell[0]), self.cuts(1, cell[1])];
        let over = |[lo, hi]: Range| Ivl::new(lo, hi);
        let one = |u: Range, v: Range| -> Option<[Box3; 2]> {
            let jet = self
                .net
                .partials_over::<1>([over(u), over(v)], 0, About::Middle)
                .ok()?;
            let along = [jet.get(1, 0)?, jet.get(0, 1)?];
            let finite = along.iter().flatten().all(|x| x.is_finite());
            finite.then_some(along)
        };
        let mut out = Vec::new();
        for &u in &us {
            for &v in &vs {
                work.piece(self.units)?;
                out.push(one(u, v).ok_or(Halt::Unproved)?);
            }
        }
        Ok(out)
    }

    /// How far apart `a` and `b` are along the parameter `axis`, round a closed side the short way.
    pub(super) fn between(&self, axis: usize, a: Range, b: Range) -> f64 {
        let straight = (b[0] - a[1]).max(a[0] - b[1]);
        match (self.closed.get(axis), self.domain.get(axis)) {
            (Some(true), Some([lo, hi])) => {
                let round = (hi - a[1].max(b[1])) + (a[0].min(b[0]) - lo);
                straight.min(round)
            }
            _ => straight,
        }
    }
}
