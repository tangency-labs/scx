// Written for solidcorex. Apache-2.0.
//! A turned end's leaving vectors at every point of the end (the pin turns them at the control
//! points only, so its walls keep the angle only where the net happens to).
//!
//! With `L(u)` the free loft's leaving vector at the section's point `C(u)`, `T(u)` the
//! section's unit tangent and `e` the section's sense about its plane's normal `n` (1
//! counter-clockwise, -1 otherwise), the wall leaves along
//!
//! `S(u) = λ(u) D(u) + μ(u) T(u)`, `D = cos a L + e sin a (T × L)`.
//!
//! `D`'s part square to `T` is `L`'s turned by `a` about `T`, at its length, so the wall's
//! tangent plane (through `T` and `S`) is the free wall's turned by `a` at every `u`, for any
//! `λ > 0` and any `μ`. `D`'s part along `T` is `cos a` times `L`'s: it does not move the
//! tangent plane, and keeping `L`'s own would square the tangent's denominator below.
//!
//! **Corners.** Where two sides meet, both walls hold one vector `G` (the [module](super)'s
//! `h n + q`). On each side `G = λ D + μ T` at the corner, `λ` the ratio of the heights above
//! the section's plane and `μ` what is left along the side. Along a side `λ` and `μ` run
//! linearly in `u` from one corner's values to the other's (1 and 0 at an open section's end):
//! the lowest degree that meets both, and `λ` stays between two positive numbers. A section
//! with no corner has `λ = 1`, `μ = 0`. (Two sides that turn straight back have no common `G`;
//! the side arriving carries what is left as a vector, run the same way.)
//!
//! **Exact storage.** In homogeneous coordinates, with `X = w C` the section, `(X', w')` the
//! free loft's homogeneous leaving vector and `ω = λ cos a w'`,
//!
//! `Y = S w + C ω = λ (cos a X' + e sin a (T × X' − (T × C) w')) + μ w T`.
//!
//! - On a line `T` and `T × C` are fixed: `Y` is a polynomial on the section's own span.
//! - On a circular arc of centre `c` and radius `ρ`, `w T = ± n × (X − c w) / ρ` and
//!   `w (T × C)` are polynomials (the circle's unit tangent is rational on its own weights;
//!   Farouki and Sakkalis 1990, Pottmann 1995: among the conics only the circle has it). So
//!   `w Y` is a polynomial, and every row of the skin is multiplied by the end section's weight
//!   function `w(u)`, a common factor that leaves the surface where it is.
//!
//! The skin is linear in its rows, so the rows and the two fields, raised to one degree span
//! by span, give the wall with `S` at every `u`. An end with a piece that is neither a line
//! nor a circular arc is not taken here (its unit tangent is not rational): `None`.

use scx_algo::bernstein::{Bernstein2, Poly3};
use scx_num::fmath;
use scx_num::vector3d::{UnitVec3, Vec3};
use scx_nurbs::bezier::bezier_spans;
use scx_nurbs::fit::End as Held;
use scx_nurbs::{CompatibleCurves, KnotVector, NurbsCurve};
use scx_nurbs_surface::fit::Edge;
use scx_surface::partials_flat;

use super::{AngleFrame, Field, FrameFailure, Homogeneous, PLANE_TOL, TURNED_BACK, smooth};
use crate::loft::error::{End, LoftDefect, LoftError, LoftRefusal};

/// A polynomial on one span of a section, in Bernstein form.
pub(super) type Form = Bernstein2;
/// A vector of them.
pub(super) type Form3 = Poly3<Bernstein2>;

/// An end's leaving field span by span: `(Y, ω)` into the loft, times the section's weight
/// function where `weighted`.
pub(super) struct Along {
    pub(super) spans: Vec<(Form3, Form)>,
    pub(super) weighted: bool,
}

impl Along {
    /// Every vector of the field times `by`.
    pub(super) fn scaled(self, by: f64) -> Self {
        Self {
            spans: self
                .spans
                .iter()
                .map(|(y, omega)| (y.scale(by), omega.scale(by)))
                .collect(),
            weighted: self.weighted,
        }
    }
}

/// One span of an end: the section's homogeneous points, the free field's, the Euclidean
/// control points and how long it is in `u`.
struct Span {
    x: Form3,
    w: Form,
    dx: Form3,
    dw: Form,
    points: Vec<Vec3>,
    long: f64,
}

/// A span whose unit tangent is rational.
#[derive(Clone, Copy)]
enum Piece {
    /// On the line through `through` along the unit `along`.
    Line { along: Vec3, through: Vec3 },
    /// On the circle about `centre`; `sense` 1 where it runs counter-clockwise about the
    /// plane's normal, -1 otherwise.
    Arc {
        centre: Vec3,
        radius: f64,
        sense: f64,
    },
}

/// How a side reaches a corner's common vector: `scale` its own turned vector plus `along`
/// its tangent plus `rest`.
#[derive(Clone, Copy)]
struct Reach {
    scale: f64,
    along: f64,
    rest: Vec3,
}

const OWN: Reach = Reach {
    scale: 1.0,
    along: 0.0,
    rest: Vec3::ZERO,
};

impl Reach {
    /// `self` at 0, `to` at 1.
    fn toward(self, to: Self, f: f64) -> Self {
        Self {
            scale: self.scale + (to.scale - self.scale) * f,
            along: self.along + (to.along - self.along) * f,
            rest: self.rest + (to.rest - self.rest) * f,
        }
    }
}

/// The polynomial of Bernstein coefficients `c`.
pub(super) fn form(c: Vec<f64>) -> Option<Form> {
    let degree = c.len().checked_sub(1)?;
    Bernstein2::new(degree, 0, c).ok()
}

/// The vector polynomial through `points`, coordinate by coordinate.
pub(super) fn form3(points: &[[f64; 3]]) -> Option<Form3> {
    let of = |k: usize| {
        form(
            points
                .iter()
                .map(|p| p.get(k).copied())
                .collect::<Option<_>>()?,
        )
    };
    Some(Poly3::new(of(0)?, of(1)?, of(2)?))
}

fn fixed(v: Vec3) -> Form3 {
    Poly3::new(
        Bernstein2::constant(v.x),
        Bernstein2::constant(v.y),
        Bernstein2::constant(v.z),
    )
}

/// The line from `a` to `b` over the span.
fn line3(a: Vec3, b: Vec3) -> Option<Form3> {
    form3(&[a.to_array(), b.to_array()])
}

/// The field `field`, one per control point on `knots`, span by span: `(X', w')`.
fn field_spans(knots: &KnotVector, field: &[Homogeneous]) -> Option<Vec<(Form3, Form)>> {
    let four = |d: &Homogeneous| {
        let [x, y, z] = d.xyz;
        [x, y, z, d.w]
    };
    let whole = NurbsCurve::new(knots.clone(), field.iter().map(four).collect(), None).ok()?;
    bezier_spans(&whole)?
        .iter()
        .map(|span| {
            let dx: Vec<[f64; 3]> = span.iter().map(|&([x, y, z, _], _)| [x, y, z]).collect();
            let dw = form(span.iter().map(|&([_, _, _, w], _)| w).collect())?;
            Some((form3(&dx)?, dw))
        })
        .collect()
}

/// The spans of `section` with the free field `field` on its knots.
fn spans_of(section: &NurbsCurve<3>, field: &[Homogeneous]) -> Option<Vec<Span>> {
    let ends: Vec<f64> = section
        .knot_vector()
        .breakpoints()
        .map(|(k, _)| k)
        .collect();
    let own = bezier_spans(section)?;
    let free = field_spans(section.knot_vector(), field)?;
    if own.len() != free.len() || own.len() + 1 != ends.len() {
        return None;
    }
    own.iter()
        .zip(free)
        .zip(ends.windows(2))
        .map(|((own, (dx, dw)), ends)| {
            let &[a, b] = ends else { return None };
            let weighted: Vec<[f64; 3]> = own.iter().map(|(p, _)| *p).collect();
            let points = own
                .iter()
                .map(|(p, w)| Vec3::from_array(*p) * (1.0 / w))
                .collect();
            Some(Span {
                x: form3(&weighted)?,
                w: form(own.iter().map(|(_, w)| *w).collect())?,
                dx,
                dw,
                points,
                long: b - a,
            })
        })
        .collect()
}

/// The line or circular arc `span` lies on, within the plane's own tolerance, running one
/// way; `None` for any other curve.
fn piece(span: &Span, n: Vec3) -> Option<Piece> {
    let (first, last) = (*span.points.first()?, *span.points.last()?);
    let in_plane = |t: Vec3| (t - n * t.dot(n)).normalized().map(UnitVec3::as_vec);
    let along = in_plane(last - first)?;
    let legs = || {
        span.points
            .windows(2)
            .filter_map(|p| Some(*p.get(1)? - *p.first()?))
    };
    let straight = span.points.iter().all(|p| {
        let d = *p - first;
        (d - along * d.dot(along)).length() <= PLANE_TOL
    });
    if straight {
        return legs()
            .all(|leg| leg.dot(along) >= 0.0)
            .then_some(Piece::Line {
                along,
                through: first,
            });
    }
    let weight = span.w.eval(0.5, 0.0);
    let middle = span.x.eval(0.5, 0.0) * (1.0 / weight);
    // The circle through the span's two ends and its middle.
    let (a, b) = (middle - first, last - first);
    let up = a.cross(b);
    let centre =
        first + (b.cross(up) * a.dot(a) - a.cross(up) * b.dot(b)) * (1.0 / (2.0 * up.dot(up)));
    let radius = (first - centre).length();
    if !(centre.is_finite() && radius > 0.0) {
        return None;
    }
    // |X − c w|² = ρ² w² over the whole span: |C − c|² is within 2 ρ times the tolerance of ρ².
    let out = span.x.sub(&fixed(centre).mul_each(&span.w).ok()?).ok()?;
    let square = span.w.mul(&span.w).ok()?;
    let gap = out
        .dot(&out)
        .ok()?
        .sub(&square.scale(radius * radius))
        .ok()?;
    let on_circle =
        gap.max_abs_coefficient() <= 2.0 * radius * PLANE_TOL * square.min_coefficient();
    if !on_circle {
        return None;
    }
    let sense = |at: Vec3, leg: Vec3| n.cross(at - centre).dot(leg);
    let start = sense(first, legs().find(|l| l.length() > 0.0)?);
    let end = sense(last, legs().rfind(|l| l.length() > 0.0)?);
    (start * end > 0.0).then_some(Piece::Arc {
        centre,
        radius,
        sense: start.signum(),
    })
}

impl Piece {
    /// The unit tangent at the span's point `at`.
    fn tangent(&self, at: Vec3, n: Vec3) -> Option<Vec3> {
        match *self {
            Self::Line { along, .. } => Some(along),
            Self::Arc { centre, sense, .. } => (n.cross(at - centre) * sense)
                .normalized()
                .map(UnitVec3::as_vec),
        }
    }
}

/// The leaving field `field` (one per control point of `section`, into the loft) turned by
/// `angle` at every point of the section ([module](self)), for the end `end`; `None` where a
/// span of the section is neither a line nor a circular arc.
///
/// # Errors
///
/// [`LoftRefusal::LeaveOffPlane`], [`LoftRefusal::LeaveTurnedFlat`] (a point of the end whose
/// turned vector is not shown to leave into the loft), [`LoftRefusal::LeaveAlongSide`].
pub(super) fn turned(
    section: &NurbsCurve<3>,
    field: &[Homogeneous],
    angle: f64,
    end: End,
) -> Result<Option<Along>, LoftError> {
    let flat = || LoftError::Refused(LoftRefusal::LeaveTurnedFlat { end });
    let defect = || LoftError::Defect(LoftDefect::Matching);
    let (frame, closed) = AngleFrame::of_end(section, field).map_err(|e| match e {
        FrameFailure::OffPlane => LoftError::Refused(LoftRefusal::LeaveOffPlane { end }),
        FrameFailure::Flat => flat(),
    })?;
    let n = frame.n;
    let spans = spans_of(section, field).ok_or_else(defect)?;
    let Some(pieces) = spans
        .iter()
        .map(|s| piece(s, n))
        .collect::<Option<Vec<_>>>()
    else {
        return Ok(None);
    };
    let (sin, cos) = fmath::sin_cos(angle);
    let way = if frame.counter { sin } else { -sin };
    let turn = |l: Vec3, t: Vec3| l * cos + t.cross(l) * way;
    let count = spans.len();
    // Each span's reach at its start and its end, and the joints that are corners.
    let mut reach = vec![[OWN; 2]; count];
    let mut corner = vec![false; count + 1];
    for j in 0..count {
        let before = match j.checked_sub(1) {
            Some(b) => b,
            None if closed => count.saturating_sub(1),
            None => continue,
        };
        let (Some(arrives), Some(leaves)) = (spans.get(before), spans.get(j)) else {
            return Err(defect());
        };
        let (Some(pa), Some(pl)) = (pieces.get(before), pieces.get(j)) else {
            return Err(defect());
        };
        let (Some(&at), Some(&from)) = (leaves.points.first(), arrives.points.last()) else {
            return Err(defect());
        };
        let (Some(a), Some(b)) = (pa.tangent(from, n), pl.tangent(at, n)) else {
            return Err(defect());
        };
        if smooth(a, b) {
            continue;
        }
        let weight = leaves.w.coefficients().first().copied().unwrap_or(f64::NAN);
        let dw = leaves
            .dw
            .coefficients()
            .first()
            .copied()
            .unwrap_or(f64::NAN);
        let ll = (leaves.dx.eval(0.0, 0.0) - at * dw) * (1.0 / weight);
        let (n1, n2) = (frame.outward(a), frame.outward(b));
        let m = n.cross(n1);
        let across = m.dot(n2);
        let shared = if across.abs() < TURNED_BACK {
            // Sides that turn back on each other: no plane meets both.
            turn(ll, b)
        } else {
            let h = ll.dot(n);
            let (a1, a2) = (ll.dot(n1), ll.dot(n2));
            let (h1, h2) = (h * cos - a1 * sin, h * cos - a2 * sin);
            let same_side = h1 * h2;
            if same_side.is_nan() || same_side <= 0.0 {
                return Err(flat());
            }
            let mean = 0.5 * (h1 + h2);
            let (r1, r2) = (
                mean * (a1 * cos + h * sin) / h1,
                mean * (a2 * cos + h * sin) / h2,
            );
            let beta = (r2 - r1 * n1.dot(n2)) / across;
            let shared = n * mean + n1 * r1 + m * beta;
            // Near a cusp the common vector closes onto the sides: within the surface check's
            // flat-corner angle of one the wall has no normal at the corner.
            if partials_flat(a, shared) || partials_flat(b, shared) {
                return Err(LoftError::Refused(LoftRefusal::LeaveAlongSide { end }));
            }
            shared
        };
        let reaches = |t: Vec3| -> Option<Reach> {
            let d = turn(ll, t);
            let (high, height) = (shared.dot(n), d.dot(n));
            if !(high > 0.0 && height > 0.0) {
                return None;
            }
            let scale = high / height;
            let left = shared - d * scale;
            let along = left.dot(t);
            Some(Reach {
                scale,
                along,
                rest: left - t * along,
            })
        };
        if let Some(c) = corner.get_mut(j) {
            *c = true;
        }
        if let Some(r) = reach.get_mut(before).and_then(|r| r.get_mut(1)) {
            *r = reaches(a).ok_or_else(flat)?;
        }
        if let Some(r) = reach.get_mut(j).and_then(|r| r.first_mut()) {
            *r = reaches(b).ok_or_else(flat)?;
        }
    }
    let seam = corner.first().copied();
    if closed && let (Some(first), Some(last)) = (seam, corner.last_mut()) {
        *last = first;
    }
    let cornered = corner.iter().any(|c| *c);
    let weighted = pieces.iter().any(|p| matches!(p, Piece::Arc { .. }));
    let height = spans
        .first()
        .and_then(|s| s.points.first())
        .ok_or_else(defect)?
        .dot(n);
    let mut out = Vec::new();
    for (i, (span, piece)) in spans.iter().zip(&pieces).enumerate() {
        let sides = if cornered {
            Some(run(&spans, &reach, &corner, closed, i).ok_or_else(defect)?)
        } else {
            None
        };
        let (y, omega) =
            span_field(span, *piece, n, [cos, way], weighted, sides).ok_or_else(defect)?;
        // The turned vector leaves into the loft all along the span: its height above the
        // section's plane, times positive weights, has every coefficient above 0.
        let rises = y
            .dot(&fixed(n))
            .and_then(|up| up.sub(&omega.scale(height)))
            .map_err(|_| defect())?;
        let least = rises.min_coefficient();
        if least.is_nan() || least <= 0.0 {
            return Err(flat());
        }
        out.push((y, omega));
    }
    Ok(Some(Along {
        spans: out,
        weighted,
    }))
}

/// How many parts of each span an end is looked at in for how far it is off its angle.
const LOOKS: u32 = 32;

/// How far (radians) the leaving field `set` of `section` is seen off `free`'s turned by `angle`,
/// both into the loft, one vector per control point, and where: the largest angle, at [`LOOKS`]
/// parts of each span, between the wall's tangent plane and the free wall's turned about the
/// section's tangent. The farthest seen, so a place between may be farther off. `None` where the
/// section has no plane to turn in or no place has both planes.
pub(super) fn drift(
    section: &NurbsCurve<3>,
    free: &[Homogeneous],
    set: &[Homogeneous],
    angle: f64,
) -> Option<(f64, Vec3)> {
    let (frame, _) = AngleFrame::of_end(section, free).ok()?;
    let (sin, cos) = fmath::sin_cos(angle);
    let way = if frame.counter { sin } else { -sin };
    let mut most: Option<(f64, Vec3)> = None;
    let spans = spans_of(section, free)?;
    for (own, set) in spans.iter().zip(field_spans(section.knot_vector(), set)?) {
        let (tx, tw) = (own.x.deriv_u(), own.w.deriv_u());
        for i in 0..=LOOKS {
            let s = f64::from(i) / f64::from(LOOKS);
            let w = own.w.eval(s, 0.0);
            let at = own.x.eval(s, 0.0) * (1.0 / w);
            let Some(t) = (tx.eval(s, 0.0) - at * tw.eval(s, 0.0)).normalized() else {
                continue;
            };
            let t = t.as_vec();
            let across = |dx: &Form3, dw: &Form| {
                let l = (dx.eval(s, 0.0) - at * dw.eval(s, 0.0)) * (1.0 / w);
                l - t * l.dot(t)
            };
            let l = across(&own.dx, &own.dw);
            let want = l * cos + t.cross(l) * way;
            let got = across(&set.0, &set.1);
            let by = fmath::atan2(want.cross(got).length(), want.dot(got));
            if by.is_finite() && most.is_none_or(|(m, _)| by > m) {
                most = Some((by, at));
            }
        }
    }
    most
}

/// The reach at the two ends of span `i`: its side's corners' ([`Reach`]; a side's end that
/// is no corner reaches as its own), run linearly in `u` along the side.
fn run(
    spans: &[Span],
    reach: &[[Reach; 2]],
    corner: &[bool],
    closed: bool,
    i: usize,
) -> Option<[Reach; 2]> {
    let count = spans.len();
    let ends_at = |joint: usize| -> Option<bool> {
        Some(*corner.get(joint)? || (!closed && (joint == 0 || joint == count)))
    };
    // Back to the side's first span and on to its last, each at most once round.
    let (mut first, mut before) = (i, 0.0);
    for _ in 0..count {
        if ends_at(first)? {
            break;
        }
        first = first
            .checked_sub(1)
            .unwrap_or_else(|| count.saturating_sub(1));
        before += spans.get(first)?.long;
    }
    let (mut last, mut after) = (i, 0.0);
    for _ in 0..count {
        if ends_at(last + 1)? {
            break;
        }
        last = if last + 1 == count { 0 } else { last + 1 };
        after += spans.get(last)?.long;
    }
    let long = spans.get(i)?.long;
    let whole = before + long + after;
    let (from, to) = (*reach.get(first)?.first()?, *reach.get(last)?.get(1)?);
    Some([
        from.toward(to, before / whole),
        from.toward(to, (before + long) / whole),
    ])
}

/// `(Y, ω)` over `span` ([module](self)), times the span's weight function where `weighted`;
/// `turn` is `(cos a, e sin a)` and `sides` the reach at the span's two ends, where the
/// section has a corner.
fn span_field(
    span: &Span,
    piece: Piece,
    n: Vec3,
    [cos, way]: [f64; 2],
    weighted: bool,
    sides: Option<[Reach; 2]>,
) -> Option<(Form3, Form)> {
    let unit = if weighted {
        span.w.clone()
    } else {
        Bernstein2::constant(1.0)
    };
    // `w T` and `w (T × C)`, each times `unit / w`.
    let (tangent, moment) = match piece {
        Piece::Line { along, through } => (
            fixed(along).mul_each(&unit).ok()?,
            fixed(along.cross(through)).mul_each(&unit).ok()?,
        ),
        Piece::Arc {
            centre,
            radius,
            sense,
        } => {
            let out = span
                .x
                .sub(&fixed(centre).mul_each(&span.w).ok()?)
                .ok()?
                .scale(1.0 / radius);
            let tangent = fixed(n * sense).cross(&out).ok()?;
            let about = tangent.cross(&fixed(centre)).ok()?;
            let level = fixed(n * (radius * sense)).mul_each(&span.w).ok()?;
            (tangent, about.sub(&level).ok()?)
        }
    };
    let swung = tangent
        .cross(&span.dx)
        .ok()?
        .sub(&moment.mul_each(&span.dw).ok()?)
        .ok()?;
    let y = span
        .dx
        .mul_each(&unit)
        .ok()?
        .scale(cos)
        .add(&swung.scale(way))
        .ok()?;
    let omega = span.dw.mul(&unit).ok()?.scale(cos);
    let Some([from, to]) = sides else {
        return Some((y, omega));
    };
    let scale = form(vec![from.scale, to.scale])?;
    let along = form(vec![from.along, to.along])?.mul(&span.w).ok()?;
    let rest = line3(from.rest, to.rest)?
        .mul_each(&span.w.mul(&unit).ok()?)
        .ok()?;
    let y = y
        .mul_each(&scale)
        .ok()?
        .add(&tangent.mul_each(&along).ok()?)
        .ok()?
        .add(&rest)
        .ok()?;
    Some((y, omega.mul(&scale).ok()?))
}

/// `f` times each of `by` that is there.
fn times(f: &Form, by: [Option<&Form>; 2]) -> Option<Form> {
    let mut out = f.clone();
    for g in by.into_iter().flatten() {
        out = out.mul(g).ok()?;
    }
    Some(out)
}

/// `(x, w)` with each coordinate times each of `by` that is there.
fn times4((x, w): &(Form3, Form), by: [Option<&Form>; 2]) -> Option<[Form; 4]> {
    Some([
        times(&x.x, by)?,
        times(&x.y, by)?,
        times(&x.z, by)?,
        times(w, by)?,
    ])
}

/// The rows of a skin and its two ends' fields, span by span, each line of them of one degree
/// or another ([`lines`]).
pub(super) struct Lines {
    /// The rows, then the first end's field and the last's.
    spans: Vec<Vec<[Form; 4]>>,
    /// The highest degree among them.
    pub(super) degree: usize,
}

/// The rows `wires` and the two ends' `fields` ([module](self)): every row times the weight
/// function of each end whose field is times its own.
pub(super) fn lines(wires: &CompatibleCurves<3>, fields: &[Field; 2]) -> Option<Lines> {
    let count = wires.count();
    let first = wires.curve(0)?;
    let knots = first.knot_vector();
    let rows = (0..count)
        .map(|k| {
            bezier_spans(&wires.curve(k)?)?
                .iter()
                .map(|span| {
                    let weighted: Vec<[f64; 3]> = span.iter().map(|(p, _)| *p).collect();
                    Some((
                        form3(&weighted)?,
                        form(span.iter().map(|(_, w)| *w).collect())?,
                    ))
                })
                .collect::<Option<Vec<_>>>()
        })
        .collect::<Option<Vec<_>>>()?;
    let [start, end] = fields;
    let ends = [(start, rows.first()?), (end, rows.last()?)];
    // Per end, its field span by span and whether it is times the end's weight function.
    let held = ends
        .iter()
        .map(|(field, _)| match field {
            Field::Net(net) => Some((field_spans(knots, net)?, false)),
            Field::Along(along) => Some((along.spans.clone(), along.weighted)),
        })
        .collect::<Option<Vec<_>>>()?;
    let spans = rows.first()?.len();
    // Each line of the result (the rows, then the two fields), span by span.
    let mut lines: Vec<Vec<[Form; 4]>> = vec![Vec::new(); count + 2];
    for i in 0..spans {
        let weight = |e: usize| -> Option<Option<&Form>> {
            let ((_, row), (_, weighted)) = (ends.get(e)?, held.get(e)?);
            Some(if *weighted {
                Some(&row.get(i)?.1)
            } else {
                None
            })
        };
        let by = [weight(0)?, weight(1)?];
        for (line, row) in lines.iter_mut().zip(&rows) {
            line.push(times4(row.get(i)?, by)?);
        }
        // A field that is times its own end's weight function takes the other's only.
        let others = [[None, by[1]], [by[0], None]];
        for ((line, (field, weighted)), other) in
            lines.iter_mut().skip(count).zip(&held).zip(others)
        {
            let by = if *weighted { other } else { by };
            line.push(times4(field.get(i)?, by)?);
        }
    }
    let degree = lines
        .iter()
        .flatten()
        .flatten()
        .map(|f| f.degrees().0)
        .max()?;
    Some(Lines {
        spans: lines,
        degree,
    })
}

/// `lines`, of the rows `wires`, on one knot vector that holds them all: each span raised to the
/// highest degree among them, which is one a net takes, the spans joined at the sections' knots.
/// With the skin's condition at each end.
pub(super) fn raised(
    wires: &CompatibleCurves<3>,
    lines: &Lines,
) -> Option<(CompatibleCurves<3>, [Edge<3>; 2])> {
    let Lines {
        spans: lines,
        degree,
    } = lines;
    let (degree, count) = (*degree, wires.count());
    let first = wires.curve(0)?;
    let knots = first.knot_vector();
    // One line's control points on the joined knots: a span's first is the last of the one
    // before.
    let joined = |line: &[[Form; 4]]| -> Option<Vec<[f64; 4]>> {
        let mut out = Vec::new();
        for (i, span) in line.iter().enumerate() {
            let [x, y, z, w] = span;
            let raise = |f: &Form| f.elevate(degree, 0).ok();
            let (x, y, z, w) = (raise(x)?, raise(y)?, raise(z)?, raise(w)?);
            let all = x
                .coefficients()
                .iter()
                .zip(y.coefficients())
                .zip(z.coefficients())
                .zip(w.coefficients())
                .map(|(((x, y), z), w)| [*x, *y, *z, *w]);
            out.extend(all.skip(usize::from(i > 0)));
        }
        Some(out)
    };
    let mut at = Vec::new();
    let breaks: Vec<f64> = knots.breakpoints().map(|(k, _)| k).collect();
    for (i, k) in breaks.iter().enumerate() {
        let inner = i > 0 && i + 1 < breaks.len();
        at.extend(core::iter::repeat_n(
            *k,
            if inner { degree } else { degree + 1 },
        ));
    }
    let knots = KnotVector::new(degree, at).ok()?;
    let rational = wires.is_rational();
    let (mut weighted, mut weights) = (Vec::new(), Vec::new());
    for line in lines.get(..count)? {
        for [x, y, z, w] in joined(line)? {
            weighted.push([x, y, z]);
            weights.push(w);
        }
    }
    let rows = if rational {
        CompatibleCurves::from_homogeneous(knots, count, weighted, weights)
    } else {
        CompatibleCurves::new(knots, count, weighted, None)
    }
    .ok()?;
    let edge = |line: &[[Form; 4]]| -> Option<Edge<3>> {
        let all = joined(line)?;
        Some(if rational {
            let (points, weights) = all
                .iter()
                .map(|&[x, y, z, w]| (Held::Tangent { d1: [x, y, z] }, Held::Tangent { d1: [w] }))
                .unzip();
            Edge::Homogeneous { points, weights }
        } else {
            Edge::Held(
                all.iter()
                    .map(|&[x, y, z, _]| Held::Tangent { d1: [x, y, z] })
                    .collect(),
            )
        })
    };
    Some((
        rows,
        [edge(lines.get(count)?)?, edge(lines.get(count + 1)?)?],
    ))
}
