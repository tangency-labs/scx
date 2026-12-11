// Written for solidcorex. Apache-2.0.
//! How far a toe may lie from the joint along a planar face before it leaves the face, in
//! closed form.
//!
//! In the face's plane, `s` runs along the joint from its start and `w` into the face. The
//! toe's strip, `0 <= s <= len` and `0 <= w <= leg`, lies on the face exactly when no trim
//! other than the joint crosses it. The room is the least `w` any trim reaches inside the
//! open slab `zone < s < len - zone` (the trims that meet the joint at its ends start on the
//! slab's sides and are left out by it), counting only trims that rise into the face
//! (`w > 0` somewhere); a trim that starts at or below the joint line gives 0. On a line `s`
//! and `w` are linear in the parameter, on a circle or an ellipse each is
//! `k + a cos θ + b sin θ`: the slab's sides cut the trim at closed-form roots and `w`'s least
//! value on a piece is at a piece's end or where `w' = 0`, so nothing is sampled. A free-form
//! trim (a NURBS curve that is no line) is halved until its control hulls place each piece,
//! its least `w` taken within the zone below (row PF2968), again with nothing sampled.

use core::f64::consts::{PI, TAU};

use scx_brep::{EdgeId, EdgeShape, Face, FaceId};
use scx_curve::{Curve, Line};
use scx_num::budget::Budget;
use scx_num::certified::gamma;
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::vector3d::{Point3, Vec3};

use crate::corner::WallCut;
use crate::error::{BeadError, BeadUnsupported};

/// The joint line in a face's plane: its start, its unit direction `s`, the unit direction
/// `w` into the face, its length and the resolution's zone.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Strip {
    pub start: Point3,
    pub along: Vec3,
    pub into: Vec3,
    pub len: f64,
    pub zone: f64,
    /// How far off a cut block's face a point still lies in it (the pin's `1e-9 (1 + leg)`).
    pub slack: f64,
    /// How far a NURBS trim's control points may stand from its line for it to be read as
    /// that line: the resolution's approximation tolerance.
    pub approx: f64,
}

/// A trim's `s` and `w` as functions of its parameter: `k + a t` for a line,
/// `k + a cos t + b sin t` for a conic.
#[derive(Debug, Clone, Copy)]
enum Wave {
    Linear { k: f64, a: f64 },
    Sinusoid { k: f64, a: f64, b: f64 },
}

impl Wave {
    fn at(self, t: f64) -> f64 {
        match self {
            Self::Linear { k, a } => k + a * t,
            Self::Sinusoid { k, a, b } => {
                let (sin, cos) = fmath::sin_cos(t);
                k + a * cos + b * sin
            }
        }
    }

    /// The parameters in `[lo, hi]` where the wave equals `v`.
    fn roots(self, v: f64, lo: f64, hi: f64, out: &mut Vec<f64>) {
        match self {
            Self::Linear { k, a } => {
                if a != 0.0 {
                    push_in((v - k) / a, lo, hi, out);
                }
            }
            Self::Sinusoid { k, a, b } => {
                // `ρ cos(t - φ) = v - k`.
                let rho = fmath::hypot(a, b);
                if rho == 0.0 {
                    return;
                }
                let c = (v - k) / rho;
                if !(-1.0..=1.0).contains(&c) {
                    return;
                }
                let phi = fmath::atan2(b, a);
                let half = fmath::acos(c);
                periodic(phi + half, lo, hi, out);
                periodic(phi - half, lo, hi, out);
            }
        }
    }

    /// The parameters in `[lo, hi]` where the wave's derivative is 0.
    fn turns(self, lo: f64, hi: f64, out: &mut Vec<f64>) {
        if let Self::Sinusoid { a, b, .. } = self {
            // `-a sin t + b cos t = 0`.
            if a != 0.0 || b != 0.0 {
                let t = fmath::atan2(b, a);
                periodic(t, lo, hi, out);
                periodic(t + PI, lo, hi, out);
            }
        }
    }
}

fn push_in(t: f64, lo: f64, hi: f64, out: &mut Vec<f64>) {
    if t.is_finite() && t > lo && t < hi {
        out.push(t);
    }
}

/// `t + 2πk` for each `k` that puts it in `(lo, hi)`. A conic's interval in a valid body is
/// at most one turn; a longer one is read over its first two turns from `lo`.
fn periodic(t: f64, lo: f64, hi: f64, out: &mut Vec<f64>) {
    let first = ((lo - t) / TAU).ceil();
    if !first.is_finite() {
        return;
    }
    for k in 0..3_u8 {
        push_in(t + (first + f64::from(k)) * TAU, lo, hi, out);
    }
}

/// The room on `faces` beside the joint `joint` (the module docs): the least `w` a trim
/// reaches in the slab, or infinity where none rises into the faces there. `faces` is the
/// joint's face, then the faces it continues into on its plane past a split
/// ([`crate::onward`], the pin's `continuing_faces`, #27211): an edge between two of them is
/// inside the strip's face, not its boundary, and is not read.
///
/// # Errors
///
/// [`BeadUnsupported::TrimKind`] for a free-form trim with no hull ([`free_room`]);
/// [`BeadError::Exhausted`], one unit per trim read.
pub(crate) fn room(
    faces: &[Face<'_>],
    joint: &[EdgeId],
    strip: &Strip,
    excused: &[WallCut],
    budget: &mut Budget,
) -> Result<f64, BeadError> {
    let mut room = f64::INFINITY;
    let mut cuts = Vec::new();
    let mut turns = Vec::new();
    let between = |e: EdgeId, of: FaceId| {
        faces
            .iter()
            .any(|g| g.id() != of && g.uses().any(|u| u.edge().id() == e))
    };
    for (face, u) in faces.iter().flat_map(|&f| f.uses().map(move |u| (f, u))) {
        let edge = u.edge();
        if joint.contains(&edge.id()) || (faces.len() > 1 && between(edge.id(), face.id())) {
            continue;
        }
        budget.charge(1)?;
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            continue;
        };
        let Some((line, s, w, lo, hi)) = waves(curve, *interval, strip) else {
            // a free-form trim (a NURBS curve that is no line): by its control hulls
            room = free_room(curve, *interval, strip, room, budget)?.ok_or_else(|| {
                BeadError::Unsupported(BeadUnsupported::TrimKind {
                    face: face.id(),
                    edge: edge.id(),
                })
            })?;
            continue;
        };
        cuts.clear();
        cuts.push(lo);
        s.roots(strip.zone, lo, hi, &mut cuts);
        s.roots(strip.len - strip.zone, lo, hi, &mut cuts);
        // a line's piece inside a wall's cut block is excused, as the cut removes the toes
        // there (the pin's excused toes): split it where it enters and leaves each block
        if let Some(l) = line {
            for c in excused {
                if let Some([a, b]) = c.span_of(l.origin(), l.direction(), strip.slack) {
                    push_in(a, lo, hi, &mut cuts);
                    push_in(b, lo, hi, &mut cuts);
                }
            }
        }
        cuts.push(hi);
        cuts.sort_by(f64::total_cmp);
        for pair in cuts.windows(2) {
            let &[a, b] = pair else { continue };
            if b <= a {
                continue;
            }
            let mid = s.at(0.5 * (a + b));
            if !(mid > strip.zone && mid < strip.len - strip.zone) {
                continue;
            }
            if let Some(l) = line {
                let m = l.point(0.5 * (a + b));
                if excused.iter().any(|c| c.holds(m, strip.slack)) {
                    continue;
                }
            } else if let Curve::Circle(c) = curve {
                // a circle's piece wholly inside a rod's cut (the rod's own foot) is excused
                let r = c.radius().mm();
                let held = |x: &WallCut| {
                    x.holds_arc(c.frame(), [r, r * c.sense().sign()], [a, b], strip.slack)
                };
                if excused.iter().any(held) {
                    continue;
                }
            }
            let mut least = w.at(a).min(w.at(b));
            let mut most = w.at(a).max(w.at(b));
            turns.clear();
            w.turns(a, b, &mut turns);
            for &t in &turns {
                let v = w.at(t);
                least = least.min(v);
                most = most.max(v);
            }
            if most > 0.0 {
                room = room.min(least.max(0.0));
            }
        }
    }
    Ok(room)
}

/// A trim's line where it is one, its `s` and `w` (the module docs) and its interval
/// `[lo, hi]` on them, or `None` for a trim that is not a line, a circle or an ellipse.
/// A NURBS trim proved a line ([`Curve::line_within`], within the approximation tolerance:
/// the strong convex hull property) is read as that line, by distance from its start (an
/// exporter writes a flat face's trims so, as the pin reads them).
fn waves(
    curve: &Curve,
    interval: Extent1d,
    strip: &Strip,
) -> Option<(Option<Line>, Wave, Wave, f64, f64)> {
    let rel = |p: Point3| p - strip.start;
    let (mut lo, mut hi) = (interval.min(), interval.max());
    let line = match curve {
        Curve::Line(l) => Some(*l),
        Curve::Nurbs(_) => curve
            .line_within(interval, strip.approx)
            .and_then(|(a, d)| {
                let len = (curve.point(hi) - a).length();
                (lo, hi) = (0.0, len);
                Line::new(a, d).ok()
            }),
        _ => None,
    };
    let (s, w) = match (line, curve) {
        (Some(l), _) => {
            let o = rel(l.origin());
            let d = l.direction();
            (
                Wave::Linear {
                    k: o.dot(strip.along),
                    a: d.dot(strip.along),
                },
                Wave::Linear {
                    k: o.dot(strip.into),
                    a: d.dot(strip.into),
                },
            )
        }
        (None, Curve::Circle(c)) => {
            let r = c.radius().mm();
            conic(c.frame(), r, r * c.sense().sign(), strip)
        }
        (None, Curve::Ellipse(e)) => conic(
            e.frame(),
            e.semi_x().mm(),
            e.semi_y().mm() * e.sense().sign(),
            strip,
        ),
        _ => return None,
    };
    Some((line, s, w, lo, hi))
}

/// Where the trims of `face` meet the joint line `strip.start + s strip.along` in the face's
/// plane, as values of `s`, in closed form (the pin's `stretches_on` reads 65 stations for
/// them, #27265): the roots of each trim's `w`, and each trim end within the zone of the
/// line (a vertex on it, or a trim along it); a free-form trim's by its hulls
/// ([`free_crossings`]). `None` where a free-form trim has no hull.
///
/// # Errors
///
/// [`BeadError::Exhausted`], one unit per trim read.
pub(crate) fn crossings(
    face: Face<'_>,
    strip: &Strip,
    budget: &mut Budget,
) -> Result<Option<Vec<f64>>, BeadError> {
    let mut out = Vec::new();
    let mut roots = Vec::new();
    for u in face.uses() {
        budget.charge(1)?;
        let EdgeShape::Curve { curve, interval } = u.edge().shape() else {
            continue;
        };
        let Some((_, s, w, lo, hi)) = waves(curve, *interval, strip) else {
            if !free_crossings(curve, *interval, strip, budget, &mut out)? {
                return Ok(None);
            }
            continue;
        };
        roots.clear();
        w.roots(0.0, lo, hi, &mut roots);
        for t in [lo, hi] {
            if w.at(t).abs() <= strip.zone {
                roots.push(t);
            }
        }
        out.extend(roots.iter().map(|&t| s.at(t)));
    }
    Ok(Some(out))
}

/// The box of `s` and `w` (the module docs) over the hull of `curve` over `[a, b]`
/// ([`Curve::hull_points`]), widened by the hull points' rounding and the products' own:
/// it holds the trim's `s` and `w` over `[a, b]`. `None` where the piece has no hull.
fn hull_box(curve: &Curve, a: f64, b: f64, strip: &Strip) -> Option<[[f64; 2]; 2]> {
    let (points, pad) = curve.hull_points(a, b)?;
    let mut s = [f64::INFINITY, f64::NEG_INFINITY];
    let mut w = s;
    let mut far = 0.0_f64;
    for &p in &points {
        let rel = p - strip.start;
        let (x, y) = (rel.dot(strip.along), rel.dot(strip.into));
        s = [s[0].min(x), s[1].max(x)];
        w = [w[0].min(y), w[1].max(y)];
        far = far.max(rel.length());
    }
    let l1 = |d: Vec3| d.x.abs() + d.y.abs() + d.z.abs();
    let rounding = gamma(8) * (far + strip.start.to_vec().length());
    let (ps, pw) = (
        pad * l1(strip.along) + rounding,
        pad * l1(strip.into) + rounding,
    );
    let out = [[s[0] - ps, s[1] + ps], [w[0] - pw, w[1] + pw]];
    out.iter().flatten().all(|v| v.is_finite()).then_some(out)
}

/// [`room`] of a free-form trim over `interval`, given the room `best` found so far: the
/// least of `best` and the least `w` the trim reaches inside the slab where it rises, within
/// the zone below it (never above). Nothing is sampled: the trim is halved until each piece's
/// hull ([`hull_box`]) lies past the slab, at or below the joint line, no lower than the room
/// already found, or inside the slab (or across its side within the zone) with its `w` within
/// the zone, whose least is then taken. A point of a piece inside the slab where the trim
/// rises bounds the room from above (its piece's least is no more), which prunes the rest.
/// The pin reads the toes at 33 stations against the face (`toes_on_faces`); this is the
/// closed-form reading's bound for a trim it has no formula for. `None` where a piece has
/// no hull (a weight at or below zero).
///
/// # Errors
///
/// [`BeadError::Exhausted`], one unit per piece read.
fn free_room(
    curve: &Curve,
    interval: Extent1d,
    strip: &Strip,
    mut best: f64,
    budget: &mut Budget,
) -> Result<Option<f64>, BeadError> {
    let (near, far) = (strip.zone, strip.len - strip.zone);
    let mut left = vec![(interval.min(), interval.max())];
    while let Some((a, b)) = left.pop() {
        budget.charge(1)?;
        let Some([s, w]) = hull_box(curve, a, b, strip) else {
            return Ok(None);
        };
        if s[1] <= near || s[0] >= far || w[1] <= 0.0 {
            continue;
        }
        let floor = w[0].max(0.0);
        if floor >= best {
            continue;
        }
        for t in [a, b] {
            let rel = curve.point(t) - strip.start;
            let (x, y) = (rel.dot(strip.along), rel.dot(strip.into));
            if x > near && x < far && y > 0.0 {
                best = best.min(y);
            }
        }
        let placed = (s[0] > near && s[1] < far) || s[1] - s[0] <= strip.zone;
        let mid = 0.5 * (a + b);
        if (placed && w[1] - w[0] <= strip.zone) || !(mid > a && mid < b) {
            best = best.min(floor);
            continue;
        }
        left.push((mid, b));
        left.push((a, mid));
    }
    Ok(Some(best))
}

/// [`crossings`] of a free-form trim over `interval`, pushed onto `out`: each end within the
/// zone of the joint line, and where a piece's hull ([`hull_box`]) holds `w = 0`, halved
/// until its `w` lies within the zone of the line, the ends of its `s` (a run along the line
/// gives its two ends, a crossing a cut within the zone of it). Returns `false` where a piece
/// has no hull.
///
/// # Errors
///
/// [`BeadError::Exhausted`], one unit per piece read.
fn free_crossings(
    curve: &Curve,
    interval: Extent1d,
    strip: &Strip,
    budget: &mut Budget,
    out: &mut Vec<f64>,
) -> Result<bool, BeadError> {
    for t in [interval.min(), interval.max()] {
        let rel = curve.point(t) - strip.start;
        if rel.dot(strip.into).abs() <= strip.zone {
            out.push(rel.dot(strip.along));
        }
    }
    let mut left = vec![(interval.min(), interval.max())];
    while let Some((a, b)) = left.pop() {
        budget.charge(1)?;
        let Some([s, w]) = hull_box(curve, a, b, strip) else {
            return Ok(false);
        };
        if w[0] > 0.0 || w[1] < 0.0 {
            continue;
        }
        let mid = 0.5 * (a + b);
        if (w[0] >= -strip.zone && w[1] <= strip.zone) || !(mid > a && mid < b) {
            out.extend(s);
            continue;
        }
        left.push((mid, b));
        left.push((a, mid));
    }
    Ok(true)
}

/// `s` and `w` of the conic `centre + rx cos t x + ry sin t y` over `frame`.
fn conic(frame: &Frame, rx: f64, ry: f64, strip: &Strip) -> (Wave, Wave) {
    let o = frame.origin() - strip.start;
    let x = frame.x().as_vec();
    let y = frame.y().as_vec();
    let wave = |axis: Vec3| Wave::Sinusoid {
        k: o.dot(axis),
        a: rx * x.dot(axis),
        b: ry * y.dot(axis),
    };
    (wave(strip.along), wave(strip.into))
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

    use scx_brep::Document;
    use scx_brep::op::PlainCx;
    use scx_make::{Span, extrude};
    use scx_num::frame::Sense;
    use scx_num::units::Length;
    use scx_num::vector2d::Point2;
    use scx_planar::{Region, Segment};

    use super::*;

    /// The cap of a profile whose top is an arc dipping toward its bottom edge: the room
    /// beside the bottom edge is the arc's lowest point, `9 - √50`, at a turn of `w` inside
    /// the trim (no end of any trim reaches it).
    #[test]
    fn room_reaches_a_dipping_arc_at_its_turn() {
        let doc = Document::default();
        let p = Point2::new;
        let outer = vec![
            Segment::Line {
                start: p(0.0, 0.0),
                end: p(10.0, 0.0),
            },
            Segment::Line {
                start: p(10.0, 0.0),
                end: p(10.0, 4.0),
            },
            Segment::Arc {
                centre: p(5.0, 9.0),
                start: p(10.0, 4.0),
                end: p(0.0, 4.0),
                sense: Sense::Reversed,
            },
            Segment::Line {
                start: p(0.0, 4.0),
                end: p(0.0, 0.0),
            },
        ];
        let region = Region::new(outer, Vec::new(), doc.resolution()).unwrap();
        let made = extrude(
            &region,
            &Frame::WORLD,
            Span::new(Length::ZERO, Length::from_mm(3.0)),
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap();
        let cap = made.body.face(made.faces.start).unwrap();
        let joint = cap
            .uses()
            .map(scx_brep::Use::edge)
            .find(|e| e.start().point().y.abs() < 1e-12 && e.end().point().y.abs() < 1e-12)
            .unwrap()
            .id();
        let strip = Strip {
            start: Point3::new(0.0, 0.0, 0.0),
            along: Vec3::new(1.0, 0.0, 0.0),
            into: Vec3::new(0.0, 1.0, 0.0),
            len: 10.0,
            zone: doc.resolution().zone().mm(),
            slack: 0.0,
            approx: doc.resolution().approx().mm(),
        };
        let mut budget = Budget::unlimited();
        let got = room(&[cap], &[joint], &strip, &[], &mut budget).unwrap();
        let want = 9.0 - 50.0_f64.sqrt();
        assert!((got - want).abs() < 1e-12, "{got} {want}");
        // One unit per trim read: the three trims besides the joint.
        assert_eq!(budget.used(), 3);
    }

    /// The Bezier `(0,-2) (1,2) (2,2) (3,-2)` against the line `y = 0`:
    /// `w(t) = -2 + 12 t - 12 t^2`, crossing 0 at `t = 1/2 -+ sqrt(1/12)`, where
    /// `s = x = 3t`; both crossings read by the hulls within the zone, the ends (at w = -2)
    /// not; and its room over the slab `0 < s < 3` is 0 (it rises from below the line).
    #[test]
    fn a_free_form_trim_crosses_and_rises_by_its_hulls() {
        let doc = Document::default();
        let zone = doc.resolution().zone().mm();
        let knots =
            scx_nurbs::KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
        let pts = vec![
            [0.0, -2.0, 0.0],
            [1.0, 2.0, 0.0],
            [2.0, 2.0, 0.0],
            [3.0, -2.0, 0.0],
        ];
        let curve = Curve::Nurbs(std::sync::Arc::new(
            scx_nurbs::NurbsCurve::new(knots, pts, None).unwrap(),
        ));
        let strip = Strip {
            start: Point3::new(0.0, 0.0, 0.0),
            along: Vec3::new(1.0, 0.0, 0.0),
            into: Vec3::new(0.0, 1.0, 0.0),
            len: 3.0,
            zone,
            slack: 0.0,
            approx: doc.resolution().approx().mm(),
        };
        let over = Extent1d::new(0.0, 1.0).unwrap();
        let mut budget = Budget::unlimited();
        let mut out = Vec::new();
        assert!(free_crossings(&curve, over, &strip, &mut budget, &mut out).unwrap());
        let h = (1.0_f64 / 12.0).sqrt();
        for want in [3.0 * (0.5 - h), 3.0 * (0.5 + h)] {
            assert!(
                out.iter().any(|s| (s - want).abs() <= zone),
                "{out:?} {want}"
            );
        }
        assert!(out.iter().all(|s| (s - 3.0 * (0.5 - h)).abs() <= zone
            || (s - 3.0 * (0.5 + h)).abs() <= zone), "{out:?}");
        let room = free_room(&curve, over, &strip, f64::INFINITY, &mut budget).unwrap();
        assert_eq!(room, Some(0.0));
    }
}
