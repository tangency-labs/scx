// Written for solidcorex. Apache-2.0.
//! The box of parameters a search over a face starts from, cut where the surface's formula changes
//! with a step in its first derivatives.
//!
//! A NURBS image of a cylinder, a cone, a sphere or a torus is several rational pieces, and where
//! two of them meet the speed along the parameter steps while the tangent plane does not turn. A
//! least place on such a line is one of both pieces, so the search reads each alone. Where the
//! tangent plane turns there may be least places on the line that neither piece has, and there is
//! no box.

use scx_num::interval::Ivl;
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::Surface;

use super::cover::Trimmed;

/// How far, on the size of the control points, a row may stand off the plane of the two before it
/// and the pieces still share their tangent planes: roundings of the net.
const LEVEL: f64 = 1e-12;

/// The parameters of a search and where they are cut before it starts.
pub(super) struct Over {
    pub(super) whole: Vec<Ivl>,
    /// The cuts of each parameter.
    pub(super) cuts: Vec<Vec<f64>>,
}

impl Over {
    /// No parameters.
    pub(super) const fn point() -> Self {
        Self {
            whole: Vec::new(),
            cuts: Vec::new(),
        }
    }

    /// The stretch `from..to` of a curve.
    pub(super) fn along([from, to]: [f64; 2]) -> Self {
        Self {
            whole: vec![Ivl::new(from, to)],
            cuts: vec![Vec::new()],
        }
    }

    /// The box of a face, `None` where it is unbounded or the surface may bend sharply inside it.
    pub(super) fn face(f: &Trimmed<'_>) -> Option<Self> {
        let b = f.face.uv_cover().or_else(|| f.face.uv_box())?;
        let [u, v] = [[b.x_min(), b.x_max()], [b.y_min(), b.y_max()]];
        let cuts = match f.face.surface() {
            Surface::Nurbs(n) => vec![joints(n, ParamAxis::U, u)?, joints(n, ParamAxis::V, v)?],
            Surface::Procedural(p) if !p.kinks_inside(ParamAxis::U, u[0], u[1]).is_empty() => {
                return None;
            }
            _ => vec![Vec::new(), Vec::new()],
        };
        Some(Self {
            whole: [u, v].map(|[lo, hi]| Ivl::new(lo, hi)).to_vec(),
            cuts,
        })
    }

    /// The parameters of this one and then those of `other`.
    pub(super) fn with(mut self, other: Self) -> Self {
        self.whole.extend(other.whole);
        self.cuts.extend(other.cuts);
        self
    }
}

/// The lines across `axis` inside `lo..hi` at which two pieces of `s` meet with one tangent plane
/// and another speed. `None` where one of them is not proved to have one tangent plane.
fn joints(s: &NurbsSurface<3>, axis: ParamAxis, [lo, hi]: [f64; 2]) -> Option<Vec<f64>> {
    let degree = s.degree(axis);
    let knots = s.knots(axis);
    let (_, end) = s.knot_vector(axis).ends();
    let rows = match axis {
        ParamAxis::U => s.points().nrows(),
        ParamAxis::V => s.points().ncols(),
    };
    let mut out = Vec::new();
    for line in s.knot_lines(axis, lo, hi)? {
        // the end of one period and the start of the next is a line of the surface as any other,
        // whatever its knots
        let is_turn = line.own == end;
        if line.times < degree && !is_turn {
            continue;
        }
        // the row of points on the line, the one before it and the one after
        let on = if is_turn {
            rows.checked_sub(1)?
        } else if line.times == degree {
            let last = knots.iter().rposition(|&k| k == line.own)?;
            last.checked_sub(degree)?
        } else {
            return None;
        };
        let (again, after) = if is_turn { (0, 1) } else { (on, on + 1) };
        let [before, on, again, after] =
            [on.checked_sub(1)?, on, again, after].map(|i| row(s, axis, i));
        let (before, on, again, after) = (before?, on?, again?, after?);
        if !(is_same(&on, &again) && is_level(&before, &on, &after)) {
            return None;
        }
        out.push(line.at);
    }
    Some(out)
}

/// The row `i` of homogeneous points across `axis`.
fn row(s: &NurbsSurface<3>, axis: ParamAxis, i: usize) -> Option<Vec<f64>> {
    let across = match axis {
        ParamAxis::U => s.points().ncols(),
        ParamAxis::V => s.points().nrows(),
    };
    let mut out = Vec::new();
    for j in 0..across {
        let (r, c) = match axis {
            ParamAxis::U => (i, j),
            ParamAxis::V => (j, i),
        };
        let w = match s.weights() {
            Some(w) => *w.get(r, c)?,
            None => 1.0,
        };
        out.extend(s.points().get(r, c)?.map(|x| x * w));
        out.push(w);
    }
    Some(out)
}

fn size(a: &[f64]) -> f64 {
    a.iter().fold(0.0, |m, x| x.abs().max(m))
}

fn is_same(a: &[f64], b: &[f64]) -> bool {
    let off = a.iter().zip(b).map(|(x, y)| (x - y).abs());
    off.fold(0.0, f64::max) <= LEVEL * size(a)
}

/// Whether the row `after` is one combination of the other two all along it, past `on` as seen from
/// `before`: then the two pieces' derivatives across the line are parallel at each of its points,
/// as each is one of the points of these rows.
fn is_level(before: &[f64], on: &[f64], after: &[f64]) -> bool {
    let dot = |a: &[f64], b: &[f64]| -> f64 { a.iter().zip(b).map(|(x, y)| x * y).sum() };
    let (bb, bo, oo) = (dot(before, before), dot(before, on), dot(on, on));
    let (ba, oa) = (dot(before, after), dot(on, after));
    let det = bb * oo - bo * bo;
    if det.is_nan() || det <= LEVEL * bb * oo {
        return false;
    }
    let (x, y) = ((ba * oo - oa * bo) / det, (oa * bb - ba * bo) / det);
    let most = LEVEL * size(after).max(size(on)).max(size(before));
    x < 0.0
        && before
            .iter()
            .zip(on)
            .zip(after)
            .all(|((b, o), a)| (a - x * b - y * o).abs() <= most)
}
