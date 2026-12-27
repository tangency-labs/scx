// Written for solidcorex. Apache-2.0.
//! A curve entity as the bounded pieces it is: what a file draws by itself, not as an edge. An
//! edge is bounded by its vertices and [`super::curve`] leaves its curve's trims out; here a
//! `TRIMMED_CURVE` is its trimmed piece (ISO 10303-42, `trimmed_curve`), a circle its whole
//! turn, a B-spline or a polyline its domain. A line, a parabola or a hyperbola with no ends is
//! no curve a file can draw, and is refused.

use core::f64::consts::TAU;

use scx_curve::{Curve, CurveError};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::vector3d::Point3;
use scx_p21::part42::geom::{self, Trim, TrimPreference};
use scx_p21::product::Operator;

use super::swept::{vector_mm, wound};
use super::trims::runs_as_made;
use super::{NotMade, curve, curve_err, edge_curve, point, vec};
use crate::import::GeomCause;

/// A piece of a curve, run from the start of its range to the end.
#[derive(Clone, Debug, PartialEq)]
pub struct CurvePiece {
    /// The curve.
    pub curve: Curve,
    /// Its parameters.
    pub range: Extent1d,
}

/// A piece as it is made, and what of it the file writes. A caller is given the piece alone: where
/// its numbers are from is no part of it.
#[derive(Clone, Debug)]
pub(crate) struct Drawn {
    pub piece: CurvePiece,
    pub written: Written,
}

/// What of a piece is as the file writes it, and not computed.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub(crate) struct Written {
    /// The points the file gives for its first and last end (a trim, a vertex). The curve is there
    /// within the tolerance they were put on it with.
    pub ends: [Option<Point3>; 2],
    /// Whether the numbers of the curve are the file's own: not those of a replica, which are
    /// moved.
    pub curve: bool,
}

impl CurvePiece {
    /// Its first and last point.
    #[must_use]
    pub fn ends(&self) -> [Point3; 2] {
        [self.range.min(), self.range.max()].map(|t| self.curve.point(t))
    }
}

impl Drawn {
    /// The piece run the other way.
    pub(crate) fn turned(&self) -> Self {
        // `Curve::reversed` is `C(-t)` for every kind.
        Self {
            piece: CurvePiece {
                curve: self.piece.curve.reversed(),
                range: self.piece.range.negated(),
            },
            written: Written {
                ends: [self.written.ends[1], self.written.ends[0]],
                ..self.written
            },
        }
    }
}

type Made = Result<Vec<Drawn>, NotMade>;

/// What finding a point's parameter on a curve takes.
pub(crate) struct Feet<'a> {
    /// How far (mm) an end may be from the curve it is on.
    pub near: f64,
    pub budget: &'a mut Budget,
    pub stop: &'a Stop,
}

impl Feet<'_> {
    /// The parameter of `g` at `p`, a point of it.
    fn at(&mut self, g: &Curve, p: Point3) -> Result<f64, NotMade> {
        let found = g.invert_within(p, None, self.budget, self.stop);
        let foot = *found.map_err(curve_err)?.foot();
        // `NaN` is not near.
        if (g.point(foot.at) - p).length() <= self.near {
            Ok(foot.at)
        } else {
            Err(NotMade::Bad(GeomCause::OffCurve))
        }
    }
}

/// The pieces of `c`, in its own order and direction.
pub(crate) fn pieces(c: &geom::Curve, feet: &mut Feet<'_>) -> Made {
    match c {
        geom::Curve::SurfaceCurve { curve_3d, .. } => pieces(curve_3d, feet),
        geom::Curve::Trimmed {
            basis,
            trim_1,
            trim_2,
            sense,
            preference,
        } => {
            // Bounds that are both numbers keep how far they are apart, more than a turn too.
            let points = [trim_1, trim_2].map(|t| point_of(t).is_some());
            if let [Some(t1), Some(t2)] = [number_of(trim_1), number_of(trim_2)]
                && (points != [true; 2] || *preference == TrimPreference::Parameter)
            {
                let ends = [trim_1, trim_2].map(|t| point_of(t));
                return Base::of(basis, feet)?.pieces([t1, t2], ends, *sense, feet);
            }
            // The curve under every trim: an outer trim says the ends alone, the inner ones
            // which way it runs, those of a replica's parent too.
            let (mut under, same) = (basis, runs_as_made(basis));
            while let geom::Curve::SurfaceCurve { curve_3d: next, .. }
            | geom::Curve::Trimmed { basis: next, .. } = &**under
            {
                under = next;
            }
            let g = at_own_parameter(under)?;
            let mut end = |trims: &[Trim]| match (point_of(trims), number_of(trims)) {
                (Some(p), _) => feet.at(&g, p),
                (None, Some(t)) => {
                    let p = Base::of(basis, feet)?.point(t, feet)?;
                    feet.at(&g, p)
                }
                (None, None) => Err(NotMade::Bad(GeomCause::OffCurve)),
            };
            let ends = [end(trim_1)?, end(trim_2)?];
            let written = Written {
                ends: [trim_1, trim_2].map(|t| point_of(t)),
                curve: is_own(under),
            };
            between(g, ends, written, *sense == same, feet.near)
        }
        geom::Curve::Replica {
            parent,
            transformation,
        } => {
            let made = pieces(parent, feet)?;
            moved(made, transformation)
        }
        _ => {
            let (g, _) = edge_curve(c)?;
            let mut written = Written {
                curve: true,
                ..Written::default()
            };
            let (lo, hi) = match c {
                geom::Curve::Circle { .. } | geom::Curve::Ellipse { .. } => (0.0, TAU),
                geom::Curve::BSpline(_) | geom::Curve::Polyline(_) => {
                    // The line a two-point spline is read as runs over the spline's domain.
                    let Curve::Nurbs(n) = curve(c)? else {
                        return Err(NotMade::Bad(GeomCause::Unbounded));
                    };
                    if n.knot_vector().is_clamped() {
                        let of = |p: Option<&[f64; 3]>| p.map(|p| Point3::from_array(*p));
                        written.ends = [of(n.points().first()), of(n.points().last())];
                    }
                    (n.domain().min(), n.domain().max())
                }
                _ => return Err(NotMade::Bad(GeomCause::Unbounded)),
            };
            Ok(vec![piece(g, lo, hi, written)?])
        }
    }
}

fn number_of(trims: &[Trim]) -> Option<f64> {
    trims.iter().find_map(|t| match t {
        Trim::Parameter(t) => Some(*t),
        Trim::Point(_) => None,
    })
}

fn point_of(trims: &[Trim]) -> Option<Point3> {
    trims.iter().find_map(|t| match t {
        Trim::Point(p) => Some(point(*p)),
        Trim::Parameter(_) => None,
    })
}

/// Whether the numbers of the curve under every trim of `c` are the file's: not a replica's.
fn is_own(mut c: &geom::Curve) -> bool {
    loop {
        c = match c {
            geom::Curve::SurfaceCurve { curve_3d, .. } => curve_3d,
            geom::Curve::Trimmed { basis, .. } => basis,
            geom::Curve::Replica { .. } => return false,
            _ => return true,
        };
    }
}

/// The curve of `c` at the parameter the file counts it by.
fn at_own_parameter(c: &geom::Curve) -> Result<Curve, NotMade> {
    match edge_curve(c)? {
        (g, true) => Ok(g),
        (_, false) => curve(c),
    }
}

/// `pieces` moved by the operator of a replica, each run as it was.
fn moved(pieces: Vec<Drawn>, o: &Operator) -> Made {
    let map = crate::products::operator(o).ok_or(NotMade::Bad(GeomCause::Placement))?;
    let image = |Drawn { piece: p, .. }: Drawn| {
        let (curve, shift) = p.curve.transformed(&map).map_err(curve_err)?;
        let ends = [p.range.min(), p.range.max()].map(|t| shift.apply(t));
        // Every number of it is computed.
        let (lo, hi) = (ends[0].min(ends[1]), ends[0].max(ends[1]));
        let moved = piece(curve, lo, hi, Written::default())?;
        Ok(if shift.stretch() < 0.0 {
            moved.turned()
        } else {
            moved
        })
    };
    pieces.into_iter().map(image).collect()
}

/// The curve under every trim and replica of another, and how the other's parameter counts on it
/// (ISO 10303-42): a trimmed curve counts from its first trim on, the way it runs, and a replica
/// as its parent.
struct Base<'c> {
    curve: &'c geom::Curve,
    /// The operators of the replicas, the outermost first.
    replicas: Vec<&'c Operator>,
    /// The base's parameter where the other's is zero.
    start: f64,
    /// Whether the two run the same way.
    same: bool,
    /// Whether there is a trimmed curve between them, so that the count may pass the end of a
    /// closed base.
    trimmed: bool,
}

impl<'c> Base<'c> {
    fn of(c: &'c geom::Curve, feet: &mut Feet<'_>) -> Result<Self, NotMade> {
        let mut out = Self {
            curve: c,
            replicas: Vec::new(),
            start: 0.0,
            same: true,
            trimmed: false,
        };
        loop {
            out.curve = match out.curve {
                geom::Curve::SurfaceCurve { curve_3d, .. } => curve_3d,
                geom::Curve::Replica {
                    parent,
                    transformation,
                } => {
                    out.replicas.push(transformation);
                    parent
                }
                geom::Curve::Trimmed {
                    basis,
                    trim_1,
                    sense,
                    ..
                } => {
                    let first = match (number_of(trim_1), point_of(trim_1)) {
                        (Some(t), _) => t,
                        (None, Some(p)) => own_parameter(basis, p, feet)?,
                        (None, None) => return Err(NotMade::Bad(GeomCause::OffCurve)),
                    };
                    out.start = if *sense {
                        first + out.start
                    } else {
                        first - out.start
                    };
                    out.same ^= !sense;
                    out.trimmed = true;
                    basis
                }
                _ => return Ok(out),
            };
        }
    }

    /// The parameter of `g`, the base's curve, where the other's is `t`.
    fn at(&self, g: &Curve, t: f64, feet: &mut Feet<'_>) -> Result<f64, NotMade> {
        let mut at = if self.same {
            self.start + t
        } else {
            self.start - t
        };
        if self.trimmed
            && matches!(
                self.curve,
                geom::Curve::BSpline(_) | geom::Curve::Polyline(_)
            )
            && let Curve::Nurbs(n) = curve(self.curve)?
        {
            let (lo, hi) = (n.domain().min(), n.domain().max());
            let inside = at >= lo && at <= hi;
            if !inside && (g.point(lo) - g.point(hi)).length() <= feet.near {
                at = lo + (at - lo).rem_euclid(hi - lo);
            }
        }
        parameter(self.curve, g, at, feet)
    }

    /// The point of the other curve at its parameter `t`.
    fn point(&self, t: f64, feet: &mut Feet<'_>) -> Result<Point3, NotMade> {
        let g = at_own_parameter(self.curve)?;
        let mut p = g.point(self.at(&g, t, feet)?);
        for o in self.replicas.iter().rev() {
            let map = crate::products::operator(o).ok_or(NotMade::Bad(GeomCause::Placement))?;
            p = map.apply(p);
        }
        Ok(p)
    }

    /// The pieces of the other curve from its parameter `ts[0]` to `ts[1]`, run its way with
    /// `sense`, else against it; `written` the points the file gives beside the parameters.
    fn pieces(
        &self,
        ts: [f64; 2],
        written: [Option<Point3>; 2],
        sense: bool,
        feet: &mut Feet<'_>,
    ) -> Made {
        let g = at_own_parameter(self.curve)?;
        let ends = [self.at(&g, ts[0], feet)?, self.at(&g, ts[1], feet)?];
        let written = Written {
            ends: written,
            curve: true,
        };
        let mut made = between(g, ends, written, sense == self.same, feet.near)?;
        for o in self.replicas.iter().rev() {
            made = moved(made, o)?;
        }
        Ok(made)
    }
}

/// The parameter the file counts `c` by at `p`, a point of it. Not of a trimmed curve or a
/// replica, on which a point alone starts another trim: that is refused.
fn own_parameter(c: &geom::Curve, p: Point3, feet: &mut Feet<'_>) -> Result<f64, NotMade> {
    match c {
        geom::Curve::SurfaceCurve { curve_3d, .. } => own_parameter(curve_3d, p, feet),
        geom::Curve::Trimmed { .. } | geom::Curve::Replica { .. } => {
            Err(NotMade::Bad(GeomCause::OffCurve))
        }
        _ => {
            let t = feet.at(&curve(c)?, p)?;
            let geom::Curve::Line { origin, vector } = c else {
                return Ok(t);
            };
            let along = vector_mm(vector).ok_or(NotMade::Bad(GeomCause::Placement))?;
            Ok((p - point(*origin)).dot(along) / along.dot(along))
        }
    }
}

/// The parameter of `g`, read from `under`, where the file names its parameter `t` (ISO
/// 10303-42): along a line's written vector, a conic's or a spline's own.
fn parameter(under: &geom::Curve, g: &Curve, t: f64, feet: &mut Feet<'_>) -> Result<f64, NotMade> {
    let off = NotMade::Bad(GeomCause::OffCurve);
    match under {
        geom::Curve::Line { origin, vector } => {
            let along = vector_mm(vector).ok_or(NotMade::Bad(GeomCause::Placement))?;
            feet.at(g, point(*origin) + along * t)
        }
        geom::Curve::Circle { .. }
        | geom::Curve::Ellipse { .. }
        | geom::Curve::Parabola { .. }
        | geom::Curve::Hyperbola { .. } => Ok(t),
        geom::Curve::BSpline(_) | geom::Curve::Polyline(_) => {
            let Curve::Nurbs(n) = curve(under)? else {
                return Err(off);
            };
            let over = n.domain();
            // A last digit past the end is the end.
            let slack = 1e-9 * over.length();
            if t >= over.min() - slack && t <= over.max() + slack {
                Ok(over.clamp_value(t))
            } else {
                Err(off)
            }
        }
        _ => Err(off),
    }
}

/// The piece of `g` from the parameter `ends[0]` to `ends[1]`, run up the parameter with `up`,
/// else down. Round a closed curve it may pass the start, a spline's then in two pieces; along
/// an open one the ends alone say the way.
///
/// `written` is what of it the file writes, its ends in the order of `ends`.
pub(crate) fn between(g: Curve, ends: [f64; 2], written: Written, up: bool, near: f64) -> Made {
    let [t1, t2] = ends;
    if matches!(g, Curve::Circle(_) | Curve::Ellipse(_)) {
        let t2 = wound(t1, t2, up).ok_or(NotMade::Bad(GeomCause::Trim))?;
        return one_way(g, t1, t2, written);
    }
    if let Curve::Nurbs(n) = &g {
        let (lo, hi) = (n.domain().min(), n.domain().max());
        let closed = (g.point(lo) - g.point(hi)).length() <= near;
        if closed && (if up { t1 >= t2 } else { t1 <= t2 }) {
            let (first, last) = if up { (hi, lo) } else { (lo, hi) };
            let mut round = Vec::new();
            // Where the spline closes it has a point of its own.
            let [p1, p2] = written.ends;
            for (from, to, ends) in [(t1, first, [p1, None]), (last, t2, [None, p2])] {
                if from != to {
                    let written = Written { ends, ..written };
                    round.extend(one_way(g.clone(), from, to, written)?);
                }
            }
            if round.is_empty() {
                return one_way(g, last, first, written);
            }
            return Ok(round);
        }
    }
    one_way(g, t1, t2, written)
}

/// The piece from `from` to `to`, whichever is greater.
fn one_way(g: Curve, from: f64, to: f64, written: Written) -> Made {
    if from <= to {
        return Ok(vec![piece(g, from, to, written)?]);
    }
    let ends = [written.ends[1], written.ends[0]];
    let run = piece(g, to, from, Written { ends, ..written })?;
    Ok(vec![run.turned()])
}

fn piece(curve: Curve, lo: f64, hi: f64, written: Written) -> Result<Drawn, NotMade> {
    match Extent1d::new(lo, hi) {
        Some(range) if lo < hi => Ok(Drawn {
            piece: CurvePiece { curve, range },
            written,
        }),
        _ => Err(NotMade::Bad(GeomCause::Unbounded)),
    }
}

/// How much of the parameter of a `LINE` along `vector` one of that of the line made of it is.
pub(crate) fn along_line(vector: &geom::Vector) -> Option<f64> {
    Some(vec(vector.orientation).length() / vector_mm(vector)?.length())
}

/// The piece of the edge on `c` between the points of its vertices, `up` its `same_sense`,
/// which is said of `c` as written.
pub(crate) fn edge(c: &geom::Curve, ends: [Point3; 2], up: bool, feet: &mut Feet<'_>) -> Made {
    let (g, _) = edge_curve(c)?;
    let written = Written {
        ends: ends.map(Some),
        curve: is_own(c),
    };
    let ends = [feet.at(&g, ends[0])?, feet.at(&g, ends[1])?];
    between(g, ends, written, up == runs_as_made(c), feet.near)
}

/// How many control points the curve under every trim and replica of `c` has.
pub(crate) fn drawn_with(mut c: &geom::Curve) -> usize {
    loop {
        c = match c {
            geom::Curve::SurfaceCurve { curve_3d, .. } => curve_3d,
            geom::Curve::Trimmed { basis, .. } => basis,
            geom::Curve::Replica { parent, .. } => parent,
            geom::Curve::BSpline(b) => return b.points.len(),
            geom::Curve::Polyline(points) => return points.len(),
            _ => return 0,
        };
    }
}

/// How many control points a piece has.
pub(crate) fn made_of(p: &CurvePiece) -> usize {
    match &p.curve {
        Curve::Nurbs(n) => n.points().len(),
        _ => 0,
    }
}

/// Whether the search for a foot ended by the caller's stop.
pub(crate) fn stopped(e: &NotMade) -> bool {
    matches!(e, NotMade::Bad(GeomCause::Curve(CurveError::Stopped)))
}
