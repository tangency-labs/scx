// Written for solidcorex. Apache-2.0.
//! An unchanged edge that is a line of its kept walls' nets, past the walls' old end (row
//! `PF8816`).
//!
//! The end of a coil moved outwards takes the walls with it: a wall on a net is continued
//! ([`Work::widen`]), and an edge that is a line of it runs on as the continued net's line. A round
//! wire's coil has one wall, closed round the wire, and its seam is the only edge at the corner of
//! its end; a conical spring of a square wire has four, a corner edge between each two. The edge's
//! own curve stops at the old end and meets the new one nowhere, and the section of two continued
//! walls that share the edge ends where both nets end, which its subdivision does not resolve. The
//! pin does the same: `extend_trim_edges` takes an edge that follows a line of its surface as that
//! line of the extended surface.
//!
//! Only an identified line is one: each use's pcurve holds one parameter exactly, at a row of
//! controls the net stores (review 1302J: an inserted row rounds), and runs evenly in the other, so each
//! wall gives its line and the affine map of the edge's parameter onto it. The
//! two lines are proved within the tolerance of each other at every parameter both walls reach, the
//! old edge and the continuations alike. They are compared on the first wall's own knots, and the
//! second's are moved there only where each lands exactly on a double: moved onto the edge's
//! parameter, which may lie anywhere, two walls' different knots can round to one (review 1299X). Any
//! other edge keeps its curve, or is met by the section.
//!
//! An edge between one such wall and a plane, the side of a turned part's opening, is the wall's line
//! too where that line lies in the plane, all of it (its controls do, within the tolerance). The section
//! of the two is the same curve traced, and more: a wall run on to its axis is met there by the plane
//! through the axis, where the trace does not resolve.
//! Only where the faces that move at its ends are put on planes: a moved round crosses the line twice, and
//! the section tells the side.

use std::sync::Arc;

use scx_brep::{Edge, EdgeId, EdgeShape, FaceId, UseGeom};
use scx_curve::{Curve, Curve2};
use scx_num::expansion::Expansion;
use scx_num::extent1d::Extent1d;
use scx_num::vector3d::Point3;
use scx_nurbs::{KnotVector, NurbsCurve, deviation};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::{Plane, Surface};

use super::{LocalError, Work, absent};

impl Work<'_, '_> {
    /// Unchanged edge `e` as a line of its walls' continued nets, run the edge's way on the first
    /// wall's parameter as far as both walls reach, with the edge's stretch of it. `None` where a face of the edge is not
    /// continued and no plane the line lies in, a use is no line of its net ([`line_of`]), or the lines are not proved one
    /// ([`one_line`]): the edge keeps its curve.
    ///
    /// perf: only at an edge whose faces are all on continued nets: two iso lines and one bound of
    /// their distance.
    pub(super) fn line_on(&self, e: EdgeId) -> Result<Option<(Curve, Extent1d)>, LocalError> {
        let around = self.around(e)?;
        let &[a, b] = around.as_slice() else {
            return Ok(None);
        };
        let wide = [a, b].map(|f| self.wide.contains_key(&f));
        // the wall whose line it is, and the plane beside it that has no line of its own
        let (walls, side) = match wide {
            [true, true] if a == b => (vec![a], None),
            [true, true] => (vec![a, b], None),
            [true, false] => (vec![a], Some(b)),
            [false, true] => (vec![b], Some(a)),
            [false, false] => return Ok(None),
        };
        let side = match side.map(|f| self.surface_of(f)).transpose()? {
            None => None,
            Some(Surface::Plane(p)) => Some(*p),
            Some(_) => return Ok(None),
        };
        let edge = self.body.edge(e).ok_or_else(|| absent(e.into()))?;
        if side.is_some() && self.bent_at_an_end(edge) {
            return Ok(None);
        }
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            return Ok(None);
        };
        let mut lines = Vec::with_capacity(2);
        for f in walls {
            let Surface::Nurbs(n) = self.surface_of(f)? else {
                return Ok(None);
            };
            let face = self.body.face(f).ok_or_else(|| absent(f.into()))?;
            for used in face.uses().filter(|u| u.record().edge == e) {
                let UseGeom::Pcurve { curve, .. } = used.geom() else {
                    return Ok(None);
                };
                let line = match side {
                    // the plane is not compared by its own line, so the wall's may lie between knots
                    Some(_) => line_in(n, curve, Some(self.tol)),
                    None => line_of(n, curve),
                };
                let Some(line) = line else {
                    return Ok(None);
                };
                lines.push(line);
            }
        }
        let (a, b) = match (lines.as_slice(), &side) {
            ([a, b], None) => (a, b),
            ([a], Some(p)) if in_plane(&a.curve, p, self.tol) => (a, a),
            _ => {
                return Ok(None);
            }
        };
        let Some((line, run)) = one_line(a, b, *interval, self.tol) else {
            return Ok(None);
        };
        let line = Curve::Nurbs(Arc::new(line));
        let on = [(interval.min(), run.min()), (interval.max(), run.max())]
            .iter()
            .all(|&(t, at)| curve.point(t).distance(line.point(at)) <= self.tol);
        Ok(on.then_some((line, run)))
    }

    /// Whether a face that comes to an end of `edge` is put on anything but a plane. Such a face can cross
    /// the edge's line twice, and which of the two is the corner is read from the section (row `PF9483`).
    fn bent_at_an_end(&self, edge: Edge<'_>) -> bool {
        let bent = |f: &FaceId| {
            let to = self.new.get(f);
            to.is_some_and(|s| !matches!(s, Surface::Plane(_)))
        };
        [edge.start(), edge.end()]
            .iter()
            .any(|v| v.edges().any(|e| e.fins().any(|x| bent(&x.face))))
    }
}

/// Whether curve `c` lies within `tol` of plane `p`: its controls do, and no weight is negative.
fn in_plane(c: &NurbsCurve<3>, p: &Plane, tol: f64) -> bool {
    let (o, n) = (p.frame().origin(), p.frame().z().as_vec());
    let near = |q: &[f64; 3]| (Point3::new(q[0], q[1], q[2]) - o).dot(n).abs() <= tol;
    c.points().iter().all(near) && c.weights().is_none_or(|w| w.iter().all(|w| *w > 0.0))
}

/// A line of a net, run the way of the edge on it, and where the edge's parameter `t` lies on it:
/// at `(at + rate t) / per`, exactly, with `rate` and `per` positive.
struct Line {
    curve: NurbsCurve<3>,
    at: Expansion,
    rate: Expansion,
    per: Expansion,
}

impl Line {
    /// `(at + rate t) - per u`: its sign tells where the edge's `t` lies against the line's `u`.
    fn beyond(&self, t: f64, u: f64) -> i32 {
        let there = self.at.add(&self.rate.mul(&Expansion::of(t)));
        there.sub(&self.per.mul(&Expansion::of(u))).sign()
    }

    /// This line on `other`'s parameter, the same curve exactly. `None` where a knot does not land on
    /// a double, or a rational curve would have to be built again from its quotients.
    fn onto(&self, other: &Self) -> Option<NurbsCurve<3>> {
        // u = (at + rate t) / per here and w = (at' + rate' t) / per' there, so
        // w = (rate' (per u - at) + rate at') / (rate per').
        let den = self.rate.mul(&other.per);
        let moved = |u: f64| {
            let t = self.per.mul(&Expansion::of(u)).sub(&self.at);
            let num = other.rate.mul(&t).add(&self.rate.mul(&other.at));
            let w = num.quotient(&den);
            let exact = w.is_finite() && num.sub(&den.mul(&Expansion::of(w))).sign() == 0;
            exact.then_some(w)
        };
        let old = self.curve.knots();
        let knots = old.iter().map(|&u| moved(u)).collect::<Option<Vec<_>>>()?;
        if knots == old {
            return Some(self.curve.clone());
        }
        if self.curve.is_rational() {
            return None;
        }
        let knots = KnotVector::new(self.curve.degree(), knots).ok()?;
        NurbsCurve::new(knots, self.curve.points().to_vec(), None).ok()
    }
}

/// The line of net `n` that pcurve `p` is, over all of the net: `p` holds one parameter of the net
/// exactly and the other runs evenly, and the row it holds is one of the net's own control rows, copied:
/// at a clamped end or a knot of full multiplicity. `None` for any other pcurve.
fn line_of(n: &NurbsSurface<3>, p: &Curve2) -> Option<Line> {
    line_in(n, p, None)
}

/// [`line_of`]; with `between`, a tolerance, the row may lie between the net's own too, where the
/// rounding of its insertion stays under that ([`settled`]).
fn line_in(n: &NurbsSurface<3>, p: &Curve2, between: Option<f64>) -> Option<Line> {
    let of = Expansion::of;
    // per coordinate where it is at 0 and its rate, both times `per`
    let (uv, [u, v], per) = match p {
        Curve2::Line(l) => {
            let (o, d) = (l.origin().to_array(), l.direction().to_array());
            let [u, v] = [(o[0], d[0]), (o[1], d[1])].map(|(o, d)| (of(o), of(d)));
            (o, [u, v], of(1.0))
        }
        Curve2::Nurbs(c) => {
            let (&[a @ [au, av], [bu, bv]], None, 1) = (c.points(), c.weights(), c.degree()) else {
                return None;
            };
            let (from, to) = (c.domain().min(), c.domain().max());
            let run = [(au, bu), (av, bv)].map(|(a, b)| {
                let at = of(a).mul(&of(to)).sub(&of(b).mul(&of(from)));
                (at, Expansion::difference(b, a))
            });
            (a, run, Expansion::difference(to, from))
        }
        _ => return None,
    };
    let [held_u, held_v] = uv;
    let (axis, held, (at, rate)) = match (u.1.sign(), v.1.sign()) {
        (0, 1 | -1) => (ParamAxis::U, held_u, v),
        (1 | -1, 0) => (ParamAxis::V, held_v, u),
        _ => return None,
    };
    // Between knots the row is inserted, and its rounding may move it, by weights far apart as far as a
    // wall, before anything is compared. Only a row the net stores is the net's.
    let across = n.knot_vector(axis);
    let (first, last) = across.ends();
    // Beside a plane the net's end to rounding is its end: the whole line is compared with the plane after this.
    // Between two walls it is not: a row a hair off a weighted net's end may lie far from it.
    let near = |end: f64| {
        between.is_some() && (held - end).abs() <= 4.0 * f64::EPSILON * end.abs().max(1.0)
    };
    let held = [first, last].into_iter().find(|&e| near(e)).unwrap_or(held);
    if held != first
        && held != last
        && across.multiplicity(held) < across.degree()
        && !between.is_some_and(|tol| settled(n, tol))
    {
        return None;
    }
    let curve = n.iso(axis, held).ok()?;
    // `reversed` runs over the negated domain.
    let (curve, at, rate) = if rate.sign() < 0 {
        (curve.reversed(), at.neg(), rate.neg())
    } else {
        (curve, at, rate)
    };
    Some(Line {
        curve,
        at,
        rate,
        per,
    })
}

/// Whether a row inserted into `n` is within `tol` of its place: every new control is a mean of old ones,
/// rounded by a part of the largest over the smallest weight.
fn settled(n: &NurbsSurface<3>, tol: f64) -> bool {
    let spread = n.weights().map_or(1.0, |w| {
        let all = w.points().iter();
        let (lo, hi) = all.fold((f64::INFINITY, 0.0_f64), |(lo, hi), &w| {
            (lo.min(w), hi.max(w))
        });
        // (a weight of 0 or below bounds nothing)
        if lo > 0.0 { hi / lo } else { f64::INFINITY }
    });
    let far = n.points().points().iter().flatten();
    let far = far.fold(0.0_f64, |m, x| m.max(x.abs()));
    64.0 * f64::EPSILON * spread * far <= tol
}

/// `a` as far as `b` reaches too, with the stretch of it the edge's interval `old` is, where the two
/// are within `tol` of each other at every parameter they share: a bound over the whole of it, not
/// a reading at stations. `None` where they part anywhere on it, `b` has no exact place on `a`'s
/// parameter ([`Line::onto`]), or they do not both hold all of `old`.
fn one_line(a: &Line, b: &Line, old: Extent1d, tol: f64) -> Option<(NurbsCurve<3>, Extent1d)> {
    let on = b.onto(a)?;
    let (da, db) = (a.curve.domain(), on.domain());
    let (from, to) = (da.min().max(db.min()), da.max().min(db.max()));
    if a.beyond(old.min(), from) < 0 || a.beyond(old.max(), to) > 0 {
        return None;
    }
    let gap = deviation::distance_within(&a.curve, &on, [from, to]).ok()?;
    if gap > tol {
        return None;
    }
    // Where `old` lies, to rounding, and no farther than the line.
    let [start, end] = [old.min(), old.max()].map(|t| {
        let there = a.at.add(&a.rate.mul(&Expansion::of(t)));
        there.quotient(&a.per).clamp(from, to)
    });
    let line = a.curve.trimmed(Extent1d::new(from, to)?).ok()?;
    Some((line, Extent1d::new(start, end)?))
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_num::fmath;
    use scx_nurbs_surface::Net;

    const TOL: f64 = 1.0e-6;

    /// A net of straight rules over `u` in `[-1, 2]` and `v` in `[0, 1]`: from `(u, bow g(u), 0)`,
    /// where `g = 16 s^2 (1 - s)^2`, `s = 2 (u - at)` over `[at, at + 1/2]` and 0 elsewhere, along
    /// `rule`.
    fn net(at: f64, bow: f64, rule: [f64; 3]) -> NurbsSurface<3> {
        let mut knots = vec![-1.0; 5];
        let mut row = vec![];
        // one quartic Bezier piece a stretch: g's own controls are 0, 0, 16/6, 0, 0
        let ends = [-1.0, at, at + 0.5, 2.0];
        for (i, w) in ends.windows(2).enumerate() {
            let (a, b) = (w[0], w[1]);
            for k in usize::from(i > 0)..5 {
                let y = if i == 1 && k == 2 {
                    bow * 16.0 / 6.0
                } else {
                    0.0
                };
                row.push([a + (b - a) * k as f64 / 4.0, y, 0.0]);
            }
            knots.extend([b; 4]);
        }
        knots.push(2.0);
        let count = row.len();
        let points = row
            .into_iter()
            .flat_map(|p| [p, core::array::from_fn(|i| p[i] + rule[i])])
            .collect();
        NurbsSurface::new(
            KnotVector::new(4, knots).unwrap(),
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            Net::new(count, 2, points).unwrap(),
            None,
        )
        .unwrap()
    }

    fn line(from: [f64; 2], to: [f64; 2]) -> Curve2 {
        let knots = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        Curve2::Nurbs(Arc::new(
            NurbsCurve::new(knots, vec![from, to], None).unwrap(),
        ))
    }

    fn old() -> Extent1d {
        Extent1d::new(0.0, 1.0).unwrap()
    }

    const FLAT: [f64; 3] = [0.0, 1.0, 0.0];
    const UP: [f64; 3] = [0.0, 0.0, 1.0];

    /// The plane `z = 0` and a wall standing on `y = g(u)`, the edge between them. Read at the
    /// start, the middle and the end, the edge is a line of both; it bows 1 mm off the plane's line
    /// at a quarter. Whichever wall comes first it is no one line, by its pcurve on the plane or,
    /// were that taken straight, by the lines.
    #[test]
    fn an_edge_that_bows_between_its_ends_is_no_line_of_both_walls() {
        let (plane, wall) = (net(0.0, 0.0, FLAT), net(0.0, 1.0, UP));
        let q = [
            [0.0, 0.0],
            [0.25, 0.0],
            [0.5, 8.0 / 3.0],
            [0.75, 0.0],
            [1.0, 0.0],
        ];
        let knots = [[0.0; 5], [1.0; 5]].concat();
        let bowed = NurbsCurve::new(KnotVector::new(4, knots).unwrap(), q.to_vec(), None).unwrap();
        assert!(line_of(&plane, &Curve2::Nurbs(Arc::new(bowed))).is_none());
        let straight = line([0.0, 0.0], [1.0, 0.0]);
        let [a, b] = [&plane, &wall].map(|n| line_of(n, &straight).unwrap());
        let at = |l: &Line| l.curve.point(0.25, scx_nurbs::Approach::Above).unwrap()[1];
        assert!((at(&b) - at(&a) - 1.0).abs() < 1e-12);
        assert!(one_line(&a, &b, old(), TOL).is_none());
        assert!(one_line(&b, &a, old(), TOL).is_none());
    }

    /// The same two walls, the bow only past the old end: the old edge is a line of both, the
    /// continuations part and meet again.
    #[test]
    fn walls_that_part_past_the_old_end_have_no_one_line() {
        let straight = line([0.0, 0.0], [1.0, 0.0]);
        for at in [1.25, -0.75] {
            let [a, b] =
                [net(at, 0.0, FLAT), net(at, 1.0, UP)].map(|n| line_of(&n, &straight).unwrap());
            assert!(deviation::distance_within(&a.curve, &b.curve, [0.0, 1.0]).unwrap() < 1e-12);
            assert!(one_line(&a, &b, old(), TOL).is_none());
            assert!(one_line(&b, &a, old(), TOL).is_none());
        }
    }

    /// Two walls that stay together have their line, run the edge's way, whichever way that is on
    /// them and wherever it starts, as far as the shorter one reaches.
    #[test]
    fn walls_that_stay_together_run_on_as_far_as_both_reach() {
        let (plane, wall) = (net(0.0, 0.0, FLAT), net(0.25, 0.0, UP));
        let cut = |n: NurbsSurface<3>, at| n.split(ParamAxis::U, at).unwrap();
        let short = cut(cut(net(0.0, 0.0, UP), 1.5).0, -0.5).1;
        for (from, to) in [(0.0, 1.0), (1.0, 0.0), (0.25, 0.75)] {
            let p = line([from, 0.0], [to, 0.0]);
            for (other, reach) in [(&wall, [-1.0, 2.0]), (&short, [-0.5, 1.5])] {
                let [a, b] = [&plane, other].map(|n| line_of(n, &p).unwrap());
                let (c, run) = one_line(&a, &b, old(), TOL).unwrap();
                let x = |t: f64| c.point(t, scx_nurbs::Approach::Above).unwrap()[0];
                assert!((x(run.min()) - from).abs() + (x(run.max()) - to).abs() < 1e-12);
                let mut ends = [c.domain().min(), c.domain().max()].map(x);
                ends.sort_by(f64::total_cmp);
                assert!((ends[0] - reach[0]).abs() + (ends[1] - reach[1]).abs() < 1e-12);
            }
        }
    }

    /// A second wall on another parameter is moved onto the first's only where that is exact: halved
    /// it is, by thirds it is not, and then nothing is claimed.
    #[test]
    fn a_wall_on_another_parameter_is_moved_exactly_or_not_at_all() {
        let plane = net(0.3, 0.0, FLAT);
        for (by, one) in [(2.0, true), (3.0, false)] {
            let n = net(0.3, 0.0, UP);
            let knots = n.knots(ParamAxis::U).iter().map(|k| k / by).collect();
            let wall = NurbsSurface::new(
                KnotVector::new(4, knots).unwrap(),
                n.knot_vector(ParamAxis::V).clone(),
                n.points().clone(),
                None,
            )
            .unwrap();
            let a = line_of(&plane, &line([0.0, 0.0], [1.0, 0.0])).unwrap();
            let b = line_of(&wall, &line([0.0, 0.0], [1.0 / by, 0.0])).unwrap();
            assert_eq!(one_line(&a, &b, old(), TOL).is_some(), one);
        }
    }

    /// Two walls one over the old stretch whose continuations have a knot at 0.5 and at 0.5 + 2^-19,
    /// 7.6e-5 mm apart for it. On the edge's parameter from 2^35 both knots round to one, and the walls
    /// read as one line (review 1299X). In either order and from either origin they are not.
    #[test]
    fn a_far_parameter_does_not_make_two_walls_one() {
        let wall = |k: f64, rule: [f64; 3]| {
            let row = [
                [0.0, 0.0],
                [0.5, 0.0],
                [1.0, 0.0],
                [11.0, 0.0],
                [11.0, 10.0],
                [21.0, 10.0],
            ];
            let points = row
                .into_iter()
                .map(|[x, y]| [x, y, 0.0])
                .flat_map(|p| [p, core::array::from_fn(|i| p[i] + rule[i])])
                .collect();
            NurbsSurface::new(
                KnotVector::new(2, vec![0.0, 0.0, 0.0, 0.25, 0.25, k, 1.0, 1.0, 1.0]).unwrap(),
                KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
                Net::new(6, 2, points).unwrap(),
                None,
            )
            .unwrap()
        };
        for h in [0.0, fmath::powi(2.0, 35)] {
            let old = Extent1d::new(h, h + 0.25).unwrap();
            let p = Curve2::Nurbs(Arc::new(
                NurbsCurve::new(
                    KnotVector::new(1, vec![h, h, h + 0.25, h + 0.25]).unwrap(),
                    vec![[0.0, 0.0], [0.25, 0.0]],
                    None,
                )
                .unwrap(),
            ));
            let of = |k, rule| line_of(&wall(k, rule), &p).unwrap();
            let (a, b) = (of(0.5, FLAT), of(0.5 + fmath::powi(2.0, -19), UP));
            assert!(one_line(&a, &b, old, TOL).is_none(), "{h}");
            assert!(one_line(&b, &a, old, TOL).is_none(), "{h}");
            // the same knot in both: one line, its old stretch where the net has it
            let (_, run) = one_line(&a, &of(0.5, UP), old, TOL).unwrap();
            assert_eq!(run, Extent1d::new(0.0, 0.25).unwrap());
            // an edge that starts before the walls do is not held, however little and far off
            let early = Extent1d::new(h - fmath::powi(2.0, -17), h + 0.25).unwrap();
            assert!(one_line(&a, &of(0.5, UP), early, TOL).is_none(), "{h}");
        }
    }

    /// A net of degree one both ways over `u` in `[0, 2]`, knots at 0, 1 and 2, and `v` in `[lo, hi]`:
    /// its controls by `u`, then `v`.
    fn flat_net([lo, hi]: [f64; 2], points: Vec<[f64; 3]>, w: Option<Vec<f64>>) -> NurbsSurface<3> {
        NurbsSurface::new(
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 2.0]).unwrap(),
            KnotVector::new(1, vec![lo, lo, hi, hi]).unwrap(),
            Net::new(3, 2, points).unwrap(),
            w.map(|w| Net::new(3, 2, w).unwrap()),
        )
        .unwrap()
    }

    /// Whether `a` held at `va` and `b` at `vb` are taken as one line over the old edge, `u` in
    /// `[0, 1]`, whichever comes first.
    fn taken((a, va): (&NurbsSurface<3>, f64), (b, vb): (&NurbsSurface<3>, f64)) -> [bool; 2] {
        [(a, va, b, vb), (b, vb, a, va)].map(|(a, va, b, vb)| {
            let [a, b] = [(a, va), (b, vb)].map(|(n, v)| line_of(n, &line([0.0, v], [1.0, v])));
            a.zip(b)
                .is_some_and(|(a, b)| one_line(&a, &b, old(), TOL).is_some())
        })
    }

    /// A row held a hair inside the net, its last control's weight so large that the wall there lies
    /// 6.1e-5 or 0.5 mm off the other, on the continuation alone. Inserted, the row rounds onto the
    /// net's end, and the two read as one line (review 1302J).
    #[test]
    fn a_row_between_a_weighted_nets_knots_is_no_line() {
        let hair = fmath::powi(2.0, -54);
        for weight in [fmath::powi(2.0, 40), fmath::powi(2.0, 54)] {
            let rows = |f: &dyn Fn(f64) -> [[f64; 3]; 2]| {
                [0.0, 1.0, 2.0].into_iter().flat_map(f).collect()
            };
            let a = flat_net(
                [-1.0, 1.0],
                rows(&|u| [[u, -1.0, 0.0], [u, 0.0, 0.0]]),
                Some(vec![1.0, 1.0, 1.0, 1.0, weight, 1.0]),
            );
            let b = flat_net(
                [-1.0, 1.0],
                rows(&|u| [[u, -hair, 0.0], [u, -hair, 1.0]]),
                None,
            );
            let v = 1.0 - 2.0 * hair;
            let side = [scx_nurbs::Approach::Below; 2];
            let off = a.point([2.0, v], side).unwrap()[1];
            assert!(off < -6.0e-5, "{off}");
            assert_eq!(taken((&a, v), (&b, -1.0)), [false; 2], "{weight}");
        }
    }

    /// The same without weights: controls of 1e12 either side of a row a hair off the middle, the
    /// other wall where the inserted row is and not where the net is.
    #[test]
    fn a_row_between_far_controls_is_no_line() {
        let far = 1.0e12;
        let a = flat_net(
            [0.0, 1.0],
            vec![
                [0.0, 0.0, 0.0],
                [0.0, 0.0, 0.0],
                [1.0, 0.0, 0.0],
                [1.0, 0.0, 0.0],
                [2.0, -far, 0.0],
                [2.0, far, 0.0],
            ],
            None,
        );
        let v = 0.5 + fmath::powi(2.0, -53);
        let beside = |y: f64| {
            let rows = [(0.0, 0.0), (1.0, 0.0), (2.0, y)];
            let points = rows
                .into_iter()
                .flat_map(|(u, y)| [[u, y, 0.0], [u, y, 1.0]])
                .collect();
            flat_net([0.0, 1.0], points, None)
        };
        let inserted = a.iso(ParamAxis::V, v).unwrap().points()[2][1];
        assert!((inserted - 2.0 * far * fmath::powi(2.0, -53)).abs() > 2.0e-5);
        assert_eq!(taken((&a, v), (&beside(inserted), 0.0)), [false; 2]);
        // a knot between the ends that holds a row of controls is as good as an end
        let mid = |rule: [f64; 3]| {
            let points = [0.0, 1.0, 2.0]
                .into_iter()
                .flat_map(|u| [-1.0, 0.0, 1.0].map(|k| [u, k * rule[1], k * rule[2]]))
                .collect();
            NurbsSurface::new(
                KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 2.0]).unwrap(),
                KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 2.0]).unwrap(),
                Net::new(3, 3, points).unwrap(),
                None,
            )
            .unwrap()
        };
        assert_eq!(taken((&mid(FLAT), 1.0), (&mid(UP), 1.0)), [true; 2]);
    }
}
