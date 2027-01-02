// Written for solidcorex. Apache-2.0.
//! Two contacts that are one touch of the same two edges (PF8742).
//!
//! **The case.** Two edges that touch are met from both sides: each edge's tangent hit on a face
//! beside the other gives a contact. Where along the edges a touch stands is badly conditioned:
//! two edges a gap `e` apart whose curvatures differ by `k` stand within `e` of their nearest over
//! `sqrt(2 e / k)` either way. A bore's rim on a round, traced and fitted, came 3.3e-7 mm from the
//! arc of the prism it touches; the two hits stood 1.5e-5 mm apart, past the merge's reach, and made
//! two points with an edge between them. The next Boolean then read a wall 1.6e-11 mm thick along
//! that edge and refused the body.
//!
//! **The rule.** The two contacts give way to one, at a representative: the middle of the two places on
//! each curve. It stands for both only where all of this is shown, of every pair of a place `s` on the
//! one's stretch between its two hits and a place `t` on the other's, and what is not shown stays two.
//! With `D = A(s) - B(t)`, enclosed from the difference at the middles and the curves' own derivatives, so
//! that where the edges stand in space costs the difference's rounding alone:
//!
//! - **A bounded move.** Each contact's point on each curve is within the contacts' reach of the
//!   representative's: the derivative over the stretch times the change of the parameter. The merge would
//!   join either contact with it. However alike a longer stretch is, its two ends are two.
//! - **They are near all the way.** From the middles to either contact, both run at once, `|D|` is at most
//!   its size at the middles and what the two runs differ by, and that is within the reach.
//! - **Nothing meets between them.** `D` has a positive part along one fixed direction, at every pair. Two
//!   edges that cross at a hit have no gap there: two crossings stay two, however shallow the dip between
//!   them (two circles that overlap by a zone cross 0.015 mm apart, and the build needs both). Nor is
//!   there a crossing recorded between them.
//! - **No second nearest place.** Run each curve by its length: `a`, `b` are the unit tangents and `P`, `Q`
//!   the curvature vectors, square to them. Half the squared distance has the Hessian
//!   `[[1 + D.P, -a.b], [-a.b, 1 - D.Q]]`, whose determinant is at least `D.P - D.Q - (D.P)(D.Q)`. Where
//!   that and `1 + D.P` are positive at every pair the distance is strictly convex: one nearest pair. As
//!   both run at once the second derivative is `|a - b|^2 + D.P - D.Q`. Where it is negative at every pair
//!   no pair of the two stretches, their ends included, is a nearest one, and none is lost: the edges
//!   overlap, bending toward each other, and both contacts are of the overlap's one deep stretch. The
//!   bore's rims are this case. That says something of a stretch's own ends only where the curve goes on
//!   smoothly past them: a net can have a corner at a knot, and be nearest there. So this second reading is
//!   not taken where a hit is at a knot of either curve. Where neither is shown, two nearest places can stand there, and stay two.
//!
//! Two edges running along each other meet or bend alike, and keep both ends.
//!
//! **What it is a proof of.** The curves as they are held. An edge with a recorded accuracy stands for
//! a true curve within it, and that bounds no curvature: how often the true curves touch is not proved.
//! So a fitted edge is read as it is held only in the sampled arm of [`DecisionSite::OneTouchHeld`], whose mark
//! goes on the result; the operation that ran this one inside it takes the mark over even where the edge
//! is cut away. In the other modes the two contacts of a fitted edge stay two.

use scx_brep::{Edge, EdgeId};
use scx_curve::Curve;
use scx_num::cert::DecisionSite;
use scx_num::interval::Ivl;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;

use crate::contact::{Contact, Member, On, Refusal, Sampling};
use crate::error::BooleanError;
use crate::geom::{Operands, Side, recorded};
use crate::one_crossing::curve_of;
use crate::points::as_vertex;
use crate::sampled;

/// A tangent contact of two edges away from their ends: the edges and its parameters on them.
fn touch(ops: Operands<'_>, c: &Contact) -> Option<([EdgeId; 2], [f64; 2])> {
    let [On::Edge { edge: a, t: ta }, On::Edge { edge: b, t: tb }] = c.members.map(|m| m.on) else {
        return None;
    };
    let inside = c.tangent
        && !c.off_end.contains(&true)
        && Side::BOTH
            .into_iter()
            .all(|s| as_vertex(ops, s, c).is_none());
    inside.then_some(([a, b], [ta, tb]))
}

/// `contacts` with two places of one touch of two edges made one contact at their
/// representative (see the module), owing what either did. A contact stands for two at most.
pub(crate) fn without_twin_touches(
    ops: Operands<'_>,
    mut contacts: Vec<Contact>,
    sampling: &mut Sampling,
) -> Result<Vec<Contact>, BooleanError> {
    // perf: one pass over the contacts; the pairs are of tangent contacts of two edges only, and
    // the edges' curvatures are enclosed only where two of one pair of edges stand past the
    // merge's reach and within twice it.
    let touches: Vec<_> = contacts
        .iter()
        .enumerate()
        .filter_map(|(i, c)| touch(ops, c).map(|(edges, at)| (i, edges, at)))
        .collect();
    if touches.len() < 2 {
        return Ok(contacts);
    }
    // Whether either edge is held as a fitted curve.
    let fitted = |edges: &[EdgeId; 2]| {
        Side::BOTH.into_iter().zip(edges).any(|(s, &e)| {
            ops.of(s)
                .edge(e)
                .and_then(|x| recorded(x.accuracy()))
                .is_some_and(|a| a.length().mm() > 0.0)
        })
    };
    // The faces about both edges, which a later proof of the touch asks again.
    let faces = |edges: &[EdgeId; 2]| {
        let of = |(s, &e): (Side, &EdgeId)| {
            let fins = ops.of(s).edge(e).into_iter().flat_map(Edge::fins);
            fins.map(move |fin| (s, fin.face)).collect::<Vec<_>>()
        };
        Side::BOTH.into_iter().zip(edges).flat_map(of).collect()
    };
    // Whether a contact of the two edges that is no touch stands between two places on either.
    let between = |edges: [EdgeId; 2], [p, q]: [[f64; 2]; 2]| {
        contacts.iter().any(|c| {
            let [On::Edge { edge: a, t: ta }, On::Edge { edge: b, t: tb }] =
                c.members.map(|m| m.on)
            else {
                return false;
            };
            let in_it = |t: f64, s: f64, e: f64| s.min(e) < t && t < s.max(e);
            [a, b] == edges
                && touch(ops, c).is_none()
                && (in_it(ta, p[0], q[0]) || in_it(tb, p[1], q[1]))
        })
    };
    let mut done = vec![false; touches.len()];
    let mut joined: Vec<(usize, usize, Contact)> = Vec::new();
    for (n, &(j, edges, at)) in touches.iter().enumerate() {
        for (m, &(i, theirs, near)) in touches.iter().enumerate().take(n) {
            let free = |k: usize| done.get(k) == Some(&false);
            let (Some(c), Some(d)) = (contacts.get(j), contacts.get(i)) else {
                continue;
            };
            let reach = c.reach.min(d.reach);
            if theirs != edges || !free(m) || !free(n) || c.mid().distance(d.mid()) <= reach {
                continue;
            }
            let Some(members) = one_touch(ops, edges, [near, at], reach) else {
                continue;
            };
            if between(edges, [near, at]) {
                continue;
            }
            // Of exact edges proved, in every mode. Of a fitted one the Prove arm answers no, and the
            // two contacts stay two; the sampled arm takes the curve as held.
            let held = fitted(&edges);
            let one = sampling.proofs().fork_decision_when(
                DecisionSite::OneTouchHeld,
                &mut (),
                (),
                |(), ()| Ok(held),
                |(), ()| Ok::<_, Refusal>(!held),
                |(), l, ()| sampled::touch_as_held(l),
            );
            if !sampling.keep(one, || faces(&edges))? {
                continue;
            }
            for k in [m, n] {
                if let Some(x) = done.get_mut(k) {
                    *x = true;
                }
            }
            let ([a, b], [x, y]) = (c.sampled, d.sampled);
            let one = Contact {
                members,
                reach,
                sampled: [a.or(x), b.or(y)],
                ..*d
            };
            joined.push((i, j, one));
        }
    }
    if joined.is_empty() {
        return Ok(contacts);
    }
    let mut gone = vec![false; contacts.len()];
    for (i, j, one) in joined {
        if let Some(c) = contacts.get_mut(i) {
            *c = one;
        }
        if let Some(g) = gone.get_mut(j) {
            *g = true;
        }
    }
    let mut gone = gone.into_iter();
    contacts.retain(|_| !gone.next().unwrap_or(false));
    Ok(contacts)
}

/// The representative of two contacts of edge `a` of `ops.a` and `b` of `ops.b`, at the parameter
/// pairs `at`, where they are proved one touch (see the module).
fn one_touch(
    ops: Operands<'_>,
    [a, b]: [EdgeId; 2],
    [p, q]: [[f64; 2]; 2],
    reach: f64,
) -> Option<[Member; 2]> {
    let (ca, cb) = (curve_of(ops.a, a)?, curve_of(ops.b, b)?);
    let [s, t] = one_place(ca, [p[0], q[0]], cb, [p[1], q[1]], reach)?;
    let on = |edge: EdgeId, c: &Curve, t: f64| Member {
        on: On::Edge { edge, t },
        point: c.point(t),
    };
    Some([on(a, ca, s), on(b, cb, t)])
}

/// [`one_touch`] on the curves, `ta` and `tb` the two places' parameters on each: the
/// representative's.
fn one_place(a: &Curve, ta: [f64; 2], b: &Curve, tb: [f64; 2], reach: f64) -> Option<[f64; 2]> {
    let (a, b) = (Run::of(a, ta, reach)?, Run::of(b, tb, reach)?);
    let b = if a.way.dot(b.way) < 0.0 { b.back() } else { b };
    // how far a contact moves along its curve
    let moved = |r: &Run| r.to.iter().all(|&h| length(r.first * h).hi <= reach);
    let apart = a.mid - b.mid;
    let near = [0, 1].iter().all(|&i| match (a.to.get(i), b.to.get(i)) {
        (Some(&h), Some(&k)) => (length(apart) + length(a.first * h - b.first * k)).hi <= reach,
        _ => false,
    });
    // One direction across both at the middles; any would do, this one makes the test succeed.
    let gap = Vec3::new(apart.x.mid(), apart.y.mid(), apart.z.mid());
    let along = a.way + b.way;
    let across = gap - along * (gap.dot(along) / along.dot(along));
    let n = exact(across);
    let clear = apart.dot(n) + a.first.dot(n) * a.half - b.first.dot(n) * b.half;
    let clear = clear.lo > 0.0;
    if !(moved(&a) && moved(&b) && near && clear) {
        return None;
    }
    // `D.P` and `D.Q` at every pair. Each curve's own tangent is square to its curvature at the same
    // place, so it is taken off the runs' directions, which leaves what little they turn.
    let pull = |r: &Run| {
        let turned = |x: &Run| (x.first - r.first).dot(r.bend) * x.half;
        apart.dot(r.bend) + turned(&a) - turned(&b)
    };
    let (p, q) = (pull(&a), pull(&b));
    let one_nearest = (Ivl::from(1.0) + p).lo > 0.0 && (p - q - p * q).lo > 0.0;
    let tilt = a.first - b.first;
    let bent = tilt.x.square() + tilt.y.square() + tilt.z.square() + p - q;
    let none_nearest = a.goes_on && b.goes_on && bent.hi < 0.0;
    (one_nearest || none_nearest).then_some([a.at, b.at])
}

/// `v` as intervals of no width.
fn exact(v: Vec3) -> Vec3<Ivl> {
    Vec3::new(Ivl::from(v.x), Ivl::from(v.y), Ivl::from(v.z))
}

/// The length of `v`.
fn length(v: Vec3<Ivl>) -> Ivl {
    (v.x.square() + v.y.square() + v.z.square()).sqrt()
}

/// A curve's stretch between two places, run by its length from its middle.
struct Run {
    /// The middle's parameter, its point enclosed and its direction to rounding.
    at: f64,
    mid: Point3<Ivl>,
    way: Vec3,
    /// The unit tangent over the stretch, and the curvature vector.
    first: Vec3<Ivl>,
    bend: Vec3<Ivl>,
    /// The two places' lengths from the middle, and every place's between them.
    to: [Ivl; 2],
    half: Ivl,
    /// Whether the curve is smooth through both places: neither is a knot of a net.
    goes_on: bool,
}

impl Run {
    /// `c` between the parameters `ends`; `None` where it has no one smooth run there.
    /// Nor of a stretch plainly longer than two moves within `reach`.
    fn of(c: &Curve, ends: [f64; 2], reach: f64) -> Option<Self> {
        let [s, t] = ends;
        let (lo, hi, at) = (s.min(t), s.max(t), 0.5 * (s + t));
        // on one span of a net: a knot may break the slope, and past the last there is no curve
        let one_span = match c {
            Curve::Nurbs(n) => {
                let k = n.knots();
                !k.iter().any(|&k| lo < k && k < hi)
                    && k.iter().any(|&k| k <= lo)
                    && k.iter().any(|&k| k >= hi)
            }
            _ => true,
        };
        let d = c.jet::<2>(at, Approach::Above).d;
        let speed = d[0].length();
        if !(one_span && lo < hi && speed > 0.0 && speed.is_finite()) {
            return None;
        }
        // perf: nothing is enclosed for two places far apart, which the move would refuse.
        if speed * (hi - lo) > 4.0 * reach {
            return None;
        }
        let over = c.enclose_derivs_over::<2>(Ivl::new(lo, hi)).d;
        let speeds = length(over[0]);
        if !(speeds.lo > 0.0 && speeds.is_finite()) {
            return None;
        }
        let first = over[0] / speeds;
        let to = ends.map(|t| (Ivl::from(t) - Ivl::from(at)) * speeds);
        Some(Self {
            at,
            mid: c.point_over(Ivl::from(at)),
            way: d[0] / speed,
            first,
            bend: (over[1] - first * over[1].dot(first)) / speeds.square(),
            to,
            half: to[0].hull(to[1]),
            goes_on: match c {
                Curve::Nurbs(n) => !n.knots().iter().any(|k| ends.contains(k)),
                _ => true,
            },
        })
    }

    /// The same stretch run the other way.
    fn back(self) -> Self {
        let [s, t] = self.to;
        Self {
            way: -self.way,
            first: -self.first,
            to: [-s, -t],
            half: -self.half,
            ..self
        }
    }
}

#[cfg(test)]
mod tests {
    use std::sync::Arc;

    use scx_curve::{Circle, Curve, Line};
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_nurbs::{KnotVector, NurbsCurve};

    use super::one_place;

    /// One reach, in mm.
    const REACH: f64 = 1e-5;

    /// The circle of radius `r` in the plane `x = 0`, its angle 0 at height `gap` over the origin,
    /// its centre above that or below.
    fn circle(r: f64, above: bool, gap: f64) -> Curve {
        let way = if above { 1.0 } else { -1.0 };
        let frame = Frame::new(
            Point3::new(0.0, 0.0, gap + way * r),
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, -way),
        )
        .unwrap();
        Curve::Circle(Circle::new(frame, Length::from_mm(r), Sense::Forward).unwrap())
    }

    /// Whether the two places are one, asked in both orders of the curves and of the places; the
    /// four agree.
    fn joined(a: &Curve, ta: [f64; 2], b: &Curve, tb: [f64; 2]) -> bool {
        let back = |[s, t]: [f64; 2]| [t, s];
        let all = [
            one_place(a, ta, b, tb, REACH).is_some(),
            one_place(b, tb, a, ta, REACH).is_some(),
            one_place(a, back(ta), b, back(tb), REACH).is_some(),
            one_place(b, back(tb), a, back(ta), REACH).is_some(),
        ];
        assert_eq!(all, [all[0]; 4], "{ta:?} {tb:?}");
        all[0]
    }

    /// The line `x`, `z` along y.
    fn along_y(x: f64, z: f64) -> Curve {
        let from = Point3::new(x, 0.0, z);
        Curve::Line(Line::new(from, Vec3::new(0.0, 1.0, 0.0)).unwrap())
    }

    /// The unit circle `(b sin t, c sin t, h - cos t)`, `c^2 = 1 - b^2`, and its y at `t`.
    fn leaning(b: f64, h: f64) -> (Curve, f64) {
        let c = (1.0 - b * b).sqrt();
        let z = Vec3::new(0.0, 0.0, -1.0);
        let frame = Frame::new(Point3::new(0.0, 0.0, h), z.cross(Vec3::new(b, c, 0.0)), z).unwrap();
        let round = Circle::new(frame, Length::from_mm(1.0), Sense::Forward).unwrap();
        (Curve::Circle(round), c)
    }

    /// t2's control in 1288W: a circle leaning `b` off the plane over a line, nearest it at two
    /// places, `t = +-acos((1 - a) / c^2)`, and farthest between them. The common normals are true
    /// ones, so the two places are two whatever their distance: 3.5e-3 mm apart, and 1.4e-5, where
    /// the move alone would let them be one.
    #[test]
    fn two_nearest_places_stay_two_however_close() {
        let a: f64 = 6e-6;
        // t^2 is 2 (a - b^2) to first order
        for b2 in [0.75 * a, a - 0.5 * (7e-6 * 7e-6)] {
            let (round, c) = leaning(b2.sqrt(), 1.0 - a);
            let t = scx_num::fmath::acos((1.0 - a) / (c * c));
            assert!(t > 6e-6, "{t}");
            let (on, y) = ([-t, t], c * scx_num::fmath::sin(t));
            let line = along_y(0.0, 0.0);
            // nearer than the reach at both, and no farther than between them, to rounding
            let off = |t: f64, y: f64| round.point(t).distance(line.point(y));
            assert!(off(t, y) < 1e-5 && off(t, y) <= off(0.0, 0.0) + 1e-15);
            assert!(!joined(&round, on, &line, [-y, y]), "{b2}");
        }
    }

    /// t2's control in 1291D: a line and a unit circle 3.3e-7 off it, both `far` along y, contacts
    /// `s` either way of the middle. Far out the points round to 1.9e-6 (or 9e-13) mm and a move past
    /// the reach read as one within it. Within the reach it is one touch at 6144 as at 0; where the
    /// points' rounding could hide a move or a meeting, two.
    #[test]
    fn a_move_past_the_reach_is_none_wherever_the_edges_stand() {
        for (far, s, one) in [
            (0.0, 1.04e-5, false),
            (12_884_901_888.0, 1.04e-5, false),
            (6144.0, 1.000_000_01e-5, false),
            (0.0, 9.9e-6, true),
            (6144.0, 9.9e-6, true),
        ] {
            let from = Point3::new(0.0, far, 0.0);
            let line = Curve::Line(Line::new(from, Vec3::new(0.0, 1.0, 0.0)).unwrap());
            let frame = Frame::new(
                Point3::new(0.0, far, 1.0 + 3.3e-7),
                Vec3::new(1.0, 0.0, 0.0),
                Vec3::new(0.0, 0.0, -1.0),
            )
            .unwrap();
            let round = Circle::new(frame, Length::from_mm(1.0), Sense::Forward).unwrap();
            let round = Curve::Circle(round);
            let way = (round.point(1e-3).y - far).signum();
            let on = [-s, s].map(|y| way * scx_num::fmath::asin(y));
            assert_eq!(joined(&round, on, &line, [-s, s]), one, "{far} {s}");
        }
    }

    /// t2's control in 1293M: a quadratic net over a line, 3.3e-7 off it, with a corner at double
    /// knots `s` either way of the middle. It rises away from both, outward as well as inward, so
    /// they are two nearest places 1.5e-5 apart, though between them it bends as an overlap does.
    /// Two hits inside the knots are of that overlap, and one.
    #[test]
    fn two_corners_of_a_net_are_two_nearest_places() {
        let (s, g) = (7.5e-6, 3.3e-7);
        let left = [
            [0.0, -1.0, g + 2.0 * s * (1.0 - s)],
            [0.0, -0.5 * (1.0 + s), g + s * (1.0 - s)],
            [0.0, -s, g],
        ];
        let mut points = left.to_vec();
        points.push([0.0, 0.0, g + 2.0 * s * s]);
        points.extend(left.iter().rev().map(|&[x, y, z]| [x, -y, z]));
        let knots = vec![-1.0, -1.0, -1.0, -s, -s, s, s, 1.0, 1.0, 1.0];
        let knots = KnotVector::new(2, knots).unwrap();
        let net = Curve::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap()));
        let line = along_y(0.0, 0.0);
        let off = |y: f64| net.point(y).distance(line.point(y));
        for y in [-1.1 * s, -0.9 * s, 0.0, 0.9 * s, 1.1 * s] {
            assert!(off(y) > off(s) && off(y) > off(-s), "{y}");
        }
        assert!(!joined(&net, [-s, s], &line, [-s, s]));
        let inside = [-0.9 * s, 0.9 * s];
        assert!(joined(&net, inside, &line, inside));
    }

    /// Two stretches that stick out past each other, asked in both orders. 5e-6 mm along, over an
    /// overlap 3.3e-7 deep, they are one. A crossing on the part that sticks out alone (at 1.233e-5,
    /// the line's stretch ending at 1.1e-5 and the round's at 1.3e-5) keeps two.
    #[test]
    fn what_sticks_out_past_the_other_stretch_is_read_too() {
        let line = along_y(0.0, 0.0);
        let asked = |deep: f64, on_line: [f64; 2], by: f64| {
            let round = circle(1.0, true, -deep);
            let way = round.point(1e-3).y.signum();
            let on = on_line.map(|y| way * scx_num::fmath::asin(y + by));
            joined(&round, on, &line, on_line)
        };
        for by in [5e-6, -5e-6] {
            assert!(asked(3.3e-7, [0.0, 1.5e-5], by));
        }
        assert!(asked(3.3e-7, [0.0, 1.1e-5], 2e-6));
        assert!(!asked(7.6e-11, [0.0, 1.1e-5], 2e-6));
    }

    /// t2's second control in 1288W: two radial feet of one circle and a line, taken with the
    /// circle first and refused with the line first, by the first rule. They pass at a tenth of a
    /// radian, bending toward each other: neither kind of touch, so two in either order.
    #[test]
    fn the_order_of_the_operands_does_not_matter() {
        let h = 0.99_f64.sqrt() - 10.03e-6;
        let (round, _) = leaning(0.0, h);
        let ys = [0.1, 0.100_015];
        let on = ys.map(|y: f64| scx_num::fmath::atan2(y, h));
        let line = along_y(0.0, 0.0);
        for (t, y) in on.into_iter().zip(ys) {
            assert!(round.point(t).distance(line.point(y)) < REACH);
        }
        assert!(!joined(&round, on, &line, ys));
    }

    /// An arc below its chord line, 9e-6 from it at 0.003 mm either way and 1.35e-5 in the middle,
    /// past the reach of 1e-5: the two are near twice, not once (t2's control on PF8742). So are
    /// two that bend apart and pass the reach at the hits, and two that stand apart sideways,
    /// square to the way they bend, though their gap in that way is small. A small gap sideways
    /// beside it is one touch still.
    #[test]
    fn two_curves_near_twice_or_apart_sideways_are_no_one_touch() {
        let once = |round: &Curve, x: f64, ends: [f64; 2]| {
            let way = round.point(1e-3).y.signum();
            let on = ends.map(|y| way * scx_num::fmath::asin(y));
            joined(round, on, &along_y(x, 0.0), ends)
        };
        let wide = [-0.003, 0.003];
        for ends in [wide, [0.003, -0.003]] {
            assert!(!once(&circle(1.0, true, -1.35e-5), 0.0, ends));
            assert!(!once(&circle(1.0, false, 1.35e-5), 0.0, ends));
            assert!(!once(&circle(1.0, true, 9e-6), 0.0, ends));
            // near all the way, and still 600 reaches apart
            assert!(!once(&circle(1.0, true, -9.5e-6), 0.0, ends));
        }
        assert!(once(&circle(1.0, true, -9.5e-6), 0.0, [-7e-6, 7e-6]));
        // each contact moves by half the stretch, no farther than the reach
        assert!(once(&circle(1.0, true, 3.3e-7), 0.0, [-9.9e-6, 9.9e-6]));
        assert!(!once(&circle(1.0, true, 3.3e-7), 0.0, [-1.01e-5, 1.01e-5]));
        let short = [0.0, 1.5e-5];
        for x in [1.2e-5, -1.2e-5] {
            assert!(!once(&circle(1.0, true, 3.3e-7), x, short));
        }
        assert!(once(&circle(1.0, true, 3.3e-7), 5e-7, short));
    }

    /// A round 3.3e-7 mm off a line, two places on them 1.5e-5 apart as PF8742's rim had: one
    /// touch, whichever way either runs, whether they stand clear or overlap by as much, and with
    /// the hits of one place a little apart along the line.
    /// Two crossings are two, though the dip between them is a hundredth of a zone; so are a
    /// crossing and the deepest place beside it, as two circles overlapping by a zone gave
    /// (PF8742's first rule joined those). A circle run along itself has no one touch.
    #[test]
    fn two_places_of_one_touch_are_told_from_a_run_and_from_two_crossings() {
        let line =
            Curve::Line(Line::new(Point3::new(0.0, 0.0, 0.0), Vec3::new(0.0, 1.0, 0.0)).unwrap());
        let (s, gap) = (1.5e-5, 3.3e-7);
        for (r, above) in [(0.6, true), (0.6, false), (4.0, true), (4.0, false)] {
            let up = if above { 1.0 } else { -1.0 };
            let way = circle(r, above, 0.0).point(1e-3).y.signum();
            let at = |y: f64| way * scx_num::fmath::asin(y / r);
            for off in [gap, -gap] {
                let round = circle(r, above, up * off);
                for ends in [[0.0, s], [s, 0.0], [-0.5 * s, 0.5 * s]] {
                    let on = ends.map(at);
                    assert!(joined(&round, on, &line, ends), "{r} {off}");
                    let beside = ends.map(|y| y + 1e-7);
                    assert!(joined(&round, on, &line, beside), "{r} {off}");
                }
            }
            for deep in [1e-11, 1e-7, 1e-5] {
                let round = circle(r, above, -up * deep);
                let cross = (2.0 * r * deep).sqrt();
                for ends in [[-cross, cross], [0.0, cross], [cross, 0.0]] {
                    let on = ends.map(at);
                    assert!(!joined(&round, on, &line, ends), "{r} {deep}");
                }
            }
            let round = circle(r, above, 0.0);
            let on = [0.0, at(s)];
            assert!(!joined(&round, on, &round, on), "{r}");
        }
    }
}
