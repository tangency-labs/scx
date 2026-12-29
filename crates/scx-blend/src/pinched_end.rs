// Written for solidcorex. Apache-2.0.
//! A blend whose end is cut by several faces, two of the cuts meeting on its other end (row
//! `PF10625`).
//!
//! Over two feet the lower edges of a wide blend rise to where they meet, and the wider it is the
//! higher. Where that point comes to stand on the blend's other end, the face is pinched there: its
//! boundary meets itself in the middle of an edge, though the volume is right and no two faces
//! cross. So each such point is held against the other end as it is made: each of its edges'
//! curves over the edge's own span, a cap's plane, or the one point a blend closes to where its
//! size runs to zero, which has no edge and no cap (row `PF11608`). The blend goes on only where
//! the point is shown farther off than the reach that makes two points one, every distance enclosed
//! and its lower end taken. Within the reach, on either side, it is refused, and so it is where
//! nothing is shown: an end of some width with no edges yet and no one plane cap, or a place so far
//! from the origin that rounding there is as wide as the reach.

use std::collections::BTreeMap;

use scx_brep::{EdgeId, VertexId};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::interval::Ivl;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use crate::corner::Cap;
use crate::geom::GeomError;
use crate::insert::InsertError;
use crate::{BlendFace, FaceEnd, Rib};

/// The one item of a list that stands for each vertex and edge, `None` where several do.
type ByEnd = BTreeMap<(VertexId, EdgeId), Option<usize>>;

/// Refuses a face two of whose cuts at one end meet within `reach` of its other end.
///
/// # Errors
///
/// [`GeomError::Crossing`] of such a face, naming the edge whose cuts meet, or of one not shown to
/// be none; a spent budget or a stop.
// perf: PF10625: a unit for each face, and where an end is cut by several each cap once, each point
// where two cuts meet, and each piece of the other end's edges looked at, with the knots in it
pub(crate) fn none_pinched(
    all: &[Vec<BlendFace>],
    caps: &[Cap],
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), InsertError> {
    let mut capped: Option<ByEnd> = None;
    for (chain, faces) in all.iter().enumerate() {
        for face in faces {
            stop.check()?;
            budget.charge(1)?;
            let [a, b] = face.ends();
            for (near, (far, at)) in [(a, (b, 1)), (b, (a, 0))] {
                let FaceEnd::Cuts { edges, cuts, .. } = near else {
                    continue;
                };
                if capped.is_none() && matches!(far, FaceEnd::Corner { .. }) {
                    let ends = caps.iter().map(|c| (c.vertex, c.edge));
                    capped = Some(by_end(ends, budget, stop)?);
                }
                let cap = match (far, &capped) {
                    (FaceEnd::Corner { vertex }, Some(capped)) => {
                        one_of(capped, *vertex, face.edges().iter(), budget, stop)?
                            .and_then(|k| caps.get(k))
                    }
                    _ => None,
                };
                for (pair, &other) in cuts.windows(2).zip(edges.iter()) {
                    let [(_, before), (_, after)] = pair else {
                        continue;
                    };
                    stop.check()?;
                    budget.charge(1)?;
                    let p = met(before, after);
                    let clear = match (cap, far) {
                        (Some(cap), _) => off_plane(&p, &cap.plane, reach),
                        (None, FaceEnd::Corner { .. }) => {
                            let ends = face.rails().each_ref().map(|r| {
                                let over = r.over();
                                (r.curve(), if at == 0 { over.min() } else { over.max() })
                            });
                            off_point(&p, ends, reach)
                        }
                        (None, _) => off_ribs(&p, far, reach, budget, stop)?,
                    };
                    if !clear {
                        return Err(InsertError::Geom {
                            chain,
                            cause: GeomError::Crossing {
                                edge: face.edges().lead(),
                                other,
                            },
                        });
                    }
                }
            }
        }
    }
    Ok(())
}

/// The items by the vertex and edge each stands at, one look at each.
fn by_end(
    ends: impl Iterator<Item = (VertexId, EdgeId)>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<ByEnd, InsertError> {
    let mut by = ByEnd::new();
    for (k, end) in ends.enumerate() {
        stop.check()?;
        budget.charge(1)?;
        by.entry(end)
            .and_modify(|one| *one = None)
            .or_insert(Some(k));
    }
    Ok(by)
}

/// The one item at `v` on any of `edges`, `None` where there is none or more than one.
fn one_of(
    by: &ByEnd,
    v: VertexId,
    edges: impl Iterator<Item = EdgeId>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<usize>, InsertError> {
    let mut one = None;
    for e in edges {
        stop.check()?;
        budget.charge(1)?;
        match (by.get(&(v, e)), one) {
            (None, _) => {}
            (Some(Some(k)), None) => one = Some(*k),
            // the edge named twice, by a closed run
            (Some(Some(k)), Some(had)) if *k == had => {}
            (Some(_), _) => return Ok(None),
        }
    }
    Ok(one)
}

/// Where two cuts meet: the point read there, and what the curve's true one lies off it.
struct Met {
    at: Point3,
    off: Vec3<Ivl>,
}

/// Where two cuts that follow each other meet: the end of one nearest an end of the other.
fn met(before: &Rib, after: &Rib) -> Met {
    let ends = |r: &Rib| [r.over().min(), r.over().max()].map(|t| (t, r.curve().point(t)));
    let ([p, q], next) = (ends(before), ends(after));
    let off = |p: Point3| {
        let [a, b] = next.map(|(_, x)| (x - p).length());
        a.min(b)
    };
    let (t, at) = if off(p.1) <= off(q.1) { p } else { q };
    Met {
        at,
        off: before.curve().point_about(Ivl::from(t), at),
    }
}

/// Whether `p` is shown farther than `reach` from the plane that holds the whole of a capped end.
fn off_plane(p: &Met, cap: &Surface, reach: f64) -> bool {
    let Surface::Plane(cap) = cap else {
        return false;
    };
    let (o, n) = (cap.frame().origin(), cap.frame().z().as_vec());
    let n = Vec3::new(Ivl::from(n.x), Ivl::from(n.y), Ivl::from(n.z));
    // the difference first: far from the origin the two products alone round by more than the reach
    let from = Vec3::new(
        Ivl::difference(p.at.x, o.x),
        Ivl::difference(p.at.y, o.y),
        Ivl::difference(p.at.z, o.z),
    );
    ((from + p.off).dot(n) / n.norm()).mig() > reach
}

/// Whether `p` is shown farther than `reach` from the point `rails` run together to at the
/// parameters given, the whole of the blend's end where its size is zero (row `PF11608`). Not where the two are
/// not shown to end within `reach` of each other, one point of the body: the end then has a width,
/// and what closes it is not known here. A section between two ends so close spans less than half a
/// turn and lies no farther from either than the other does: that much is taken off too.
fn off_point(p: &Met, [(c0, t0), (c1, t1)]: [(&Curve, f64); 2], reach: f64) -> bool {
    let at = c0.point(t0);
    let end = Met {
        at,
        off: c0.point_about(Ivl::from(t0), at),
    };
    let gap = apart(&end, c1, t1, t1).hi;
    gap <= reach && (apart(p, c0, t0, t0) - Ivl::from(gap)).lo > reach
}

/// Whether `p` is shown farther than `reach` from every edge of the end `far`; not where it has none.
fn off_ribs(
    p: &Met,
    far: &FaceEnd,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, InsertError> {
    let mut k = 0;
    while let Some(rib) = rib_at(far, k) {
        if !off_curve(p, rib.curve(), &rib.over(), reach, budget, stop)? {
            return Ok(false);
        }
        k += 1;
    }
    Ok(k > 0)
}

/// The knots of a net read between two looks at the budget and the stop.
const BLOCK: usize = 32;

/// The pieces of one edge looked at before its distance is given up as not shown. A piece as long as
/// it is far off is clear, so a point just past the reach takes a few for each halving.
const PIECES: u32 = 4096;

/// Whether `p` is shown farther than `reach` from `curve` over `over`: the span is halved until the
/// box of every piece, enclosed, is that far off. Not where a place is met that is within the reach,
/// nor where the pieces run out first.
fn off_curve(
    p: &Met,
    curve: &Curve,
    over: &Extent1d,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, InsertError> {
    let knots: &[f64] = match curve {
        Curve::Nurbs(net) => net.knots(),
        _ => &[],
    };
    let (mut from, last) = (over.min(), over.max());
    let mut left = PIECES;
    let mut pieces = Vec::new();
    // a net a block of knots at a time, the rest in one
    while from < last {
        let next = knots.partition_point(|k| *k <= from).saturating_add(BLOCK);
        let to = knots.get(next).map_or(last, |k| k.min(last));
        pieces.push((from, to));
        while let Some((a, b)) = pieces.pop() {
            stop.check()?;
            let inside = knots.partition_point(|k| *k < b) - knots.partition_point(|k| *k <= a);
            budget.charge(1 + inside as u64)?;
            if apart(p, curve, a, b).lo > reach {
                continue;
            }
            let middle = 0.5 * (a + b);
            left = left.saturating_sub(1);
            if left == 0
                || middle <= a
                || middle >= b
                || apart(p, curve, middle, middle).hi <= reach
            {
                return Ok(false);
            }
            pieces.extend([(middle, b), (a, middle)]);
        }
        from = to;
    }
    Ok(over.min() < last)
}

/// The distances from `p` to the places of `curve` over `[a, b]`, enclosed.
fn apart(p: &Met, curve: &Curve, a: f64, b: f64) -> Ivl {
    let to = match curve {
        Curve::Nurbs(_) if a < b => {
            let at = Point3::new(Ivl::from(p.at.x), Ivl::from(p.at.y), Ivl::from(p.at.z));
            curve.enclose_over(a, b) - at
        }
        _ => curve.point_about(Ivl::new(a, b), p.at),
    };
    (to - p.off).norm()
}

/// The `k`th edge the end `end` is closed by, as made; none at a corner.
fn rib_at(end: &FaceEnd, k: usize) -> Option<&Rib> {
    match end {
        FaceEnd::Join { rib, .. }
        | FaceEnd::Cut { rib, .. }
        | FaceEnd::Capped { rib, .. }
        | FaceEnd::Open { rib, .. }
        | FaceEnd::Seam { rib, .. }
        | FaceEnd::Rounded { rib, .. }
        | FaceEnd::Valley { rib, .. } => (k == 0).then_some(rib),
        FaceEnd::Cuts { cuts, .. } => cuts.get(k).map(|(_, rib)| rib),
        FaceEnd::Crest { ribs, .. } | FaceEnd::SideCut { ribs, .. } => ribs.get(k),
        FaceEnd::SideCuts { ribs, .. } => ribs.get(k),
        FaceEnd::Lens { ribs, lens, .. } => ribs
            .get(k)
            .or_else(|| (k == ribs.len()).then_some(&lens.cut)),
        FaceEnd::Mitred { ribs, .. } => ribs.get(k).map(|(_, rib)| rib),
        FaceEnd::Corner { .. } => None,
    }
}

#[cfg(test)]
mod tests {
    use scx_curve::{Circle, Line, Parabola};
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_nurbs::{KnotVector, NurbsCurve};
    use scx_surface::Plane;

    use super::*;

    const REACH: f64 = 1e-5;

    fn at(x: f64, y: f64, z: f64) -> Met {
        let zero = Ivl::from(0.0);
        Met {
            at: Point3::new(x, y, z),
            off: Vec3::new(zero, zero, zero),
        }
    }

    fn asked(p: &Met, curve: &Curve, over: [f64; 2], limit: u64) -> Result<bool, InsertError> {
        let over = Extent1d::new(over[0], over[1]).unwrap();
        off_curve(
            p,
            curve,
            &over,
            REACH,
            &mut Budget::new(limit),
            &Stop::new(),
        )
    }

    fn parabola() -> Curve {
        let focal = Length::from_mm(1e-10);
        Curve::Parabola(Parabola::new(Frame::WORLD, focal, Sense::Forward).unwrap())
    }

    /// The nearest place of the whole parabola lies outside the span, whose nearer end is 0.0075
    /// off, and its middle is within the reach.
    #[test]
    fn an_open_conic_is_read_over_its_span() {
        let (c, over) = (parabola(), [5000.0, 15000.0]);
        assert_eq!(asked(&at(0.01, -1e-8, 0.0), &c, over, 10_000), Ok(false));
        assert_eq!(asked(&at(0.01, -1e-8, 1.0), &c, over, 10_000), Ok(true));
        assert_eq!(asked(&at(0.01, -1e-8, 1.2e-5), &c, over, 10_000), Ok(true));
    }

    /// `p` on a line, on a circle and within the reach of a plane, each so far out that a rounded
    /// distance is past the reach; the same near the origin, and points truly past it.
    #[test]
    fn rounding_far_out_shows_no_distance() {
        let x = |s: f64| Vec3::new(s, 0.0, 0.0);
        for (b, near) in [(2.0, true), (scx_num::fmath::powi(2.0, 38), false)] {
            let line = Curve::Line(Line::new(Point3::new(b, 0.0, 0.0), x(-1.0)).unwrap());
            let span = [b - 1.0, b + 1.0];
            assert_eq!(asked(&at(1.2e-5, 0.0, 0.0), &line, span, 999), Ok(false));
            assert_eq!(asked(&at(0.0, 0.0, 1.2e-5), &line, span, 999), Ok(true));

            let frame = Frame::new(
                Point3::new(b, 0.0, 0.0),
                Vec3::new(0.0, 0.0, 1.0),
                Vec3::new(1.0, 0.0, 0.0),
            );
            let circle = Circle::new(frame.unwrap(), Length::from_mm(b), Sense::Forward);
            let (circle, span) = (Curve::Circle(circle.unwrap()), [3.0, 3.2]);
            assert_eq!(asked(&at(0.0, 0.0, 0.0), &circle, span, 9999), Ok(false));
            assert_eq!(asked(&at(-1.2e-5, 0.0, 0.0), &circle, span, 9999), Ok(near));
            assert_eq!(asked(&at(-1.0, 0.0, 0.0), &circle, span, 9999), Ok(true));
        }
        for (d, near) in [(1.0, true), (scx_num::fmath::powi(2.0, 36), false)] {
            let frame = Frame::new(
                Point3::new(d, -d, 0.0),
                Vec3::new(1.0, 1.0, 0.0),
                Vec3::new(0.0, 0.0, 1.0),
            );
            let cap = Surface::Plane(Plane::new(frame.unwrap()));
            assert!(!off_plane(&at(-5e-5, 6e-5, 0.0), &cap, REACH));
            assert_eq!(off_plane(&at(0.0, 2e-5, 0.0), &cap, REACH), near);
            assert!(off_plane(&at(0.0, 1.0, 0.0), &cap, REACH));
        }
    }

    /// A blend that closes to a point (row `PF11608`) is held against that point; two rails that end
    /// apart are no point, however far off they are.
    #[test]
    fn a_zero_end_is_one_point() {
        let line = |y: f64, toward: f64| {
            let from = Point3::new(0.0, y, 0.0);
            Curve::Line(Line::new(from, Vec3::new(1.0, toward, 0.0)).unwrap())
        };
        let (a, b) = (line(0.0, 0.5), line(0.0, -0.5));
        let zero = [(&a, 0.0), (&b, 0.0)];
        assert!(off_point(&at(1.0, 0.0, 0.0), zero, REACH));
        assert!(off_point(&at(1.2e-5, 0.0, 0.0), zero, REACH));
        assert!(!off_point(&at(0.8e-5, 0.0, 0.0), zero, REACH));
        assert!(!off_point(&at(0.0, 0.0, 0.0), zero, REACH));
        // a gap within the reach is one point too, and is taken off the distance
        let near = line(0.5e-5, -0.5);
        let close = [(&a, 0.0), (&near, 0.0)];
        assert!(off_point(&at(1.6e-5, 0.0, 0.0), close, REACH));
        assert!(!off_point(&at(1.4e-5, 0.0, 0.0), close, REACH));
        assert!(!off_point(
            &at(9.0, 0.0, 0.0),
            [(&a, 1.0), (&b, 1.0)],
            REACH
        ));
    }

    /// What the point itself is rounded by counts too.
    #[test]
    fn the_meeting_point_s_own_rounding_is_taken_off() {
        let mut p = at(0.0, 0.0, 1.2e-5);
        let origin = Point3::new(0.0, 0.0, 0.0);
        let line = Curve::Line(Line::new(origin, Vec3::new(1.0, 0.0, 0.0)).unwrap());
        assert_eq!(asked(&p, &line, [-1.0, 1.0], 999), Ok(true));
        p.off.z = Ivl::new(-3e-6, 3e-6);
        assert_eq!(asked(&p, &line, [-1.0, 1.0], 999), Ok(false));
    }

    /// A net of many spans in a line, `degree` 1 or 3.
    fn dense(degree: usize, spans: u32) -> Curve {
        let mut knots = vec![0.0; degree];
        knots.extend((0..=spans).map(f64::from));
        knots.extend(vec![f64::from(spans); degree]);
        let points: Vec<[f64; 3]> = (0..spans + degree as u32)
            .map(|k| [f64::from(k), 0.0, 0.0])
            .collect();
        let knots = KnotVector::new(degree, knots).unwrap();
        Curve::Nurbs(std::sync::Arc::new(
            NurbsCurve::new(knots, points, None).unwrap(),
        ))
    }

    /// Every knot of a net is paid for as it is read, a grant or a stop ends the scan in it, and
    /// nothing is read on none.
    #[test]
    fn a_dense_net_is_read_in_paid_blocks() {
        for degree in [1, 3] {
            let net = dense(degree, 1000);
            let over = Extent1d::new(0.0, 1000.0).unwrap();
            let (far, go) = (at(500.0, 0.0, 9e3), Stop::new());
            let mut paid = Budget::new(5000);
            let all = off_curve(&far, &net, &over, REACH, &mut paid, &go);
            assert_eq!(all, Ok(true));
            assert!((990..1100).contains(&paid.used()), "{}", paid.used());
            for limit in [0, 1, 500, paid.used() - 1] {
                let mut short = Budget::new(limit);
                let got = off_curve(&far, &net, &over, REACH, &mut short, &go);
                assert!(matches!(got, Err(InsertError::Exhausted(x)) if x.limit == limit));
                assert!(short.used() <= limit + BLOCK as u64 + 1);
            }
            assert_eq!(
                asked(&at(500.5, 0.0, 1.2e-5), &net, [0.0, 1000.0], 5000),
                Ok(true)
            );
            assert_eq!(
                asked(&at(500.5, 0.0, 0.8e-5), &net, [0.0, 1000.0], 5000),
                Ok(false)
            );
        }
    }

    #[test]
    fn a_stop_set_in_the_scan_of_a_dense_net_ends_it() {
        let net = dense(3, 200_000);
        let over = Extent1d::new(0.0, 200_000.0).unwrap();
        let (stop, mut whole) = (Stop::new(), Budget::unlimited());
        let far = at(0.0, 0.0, 9e6);
        off_curve(&far, &net, &over, REACH, &mut whole, &stop).unwrap();
        std::thread::scope(|s| {
            let (net, over, stop) = (&net, &over, &stop);
            let scan = s.spawn(move || {
                // the scan again and again, so that the stop comes in one
                loop {
                    let mut budget = Budget::unlimited();
                    let far = at(0.0, 0.0, 9e6);
                    let got = off_curve(&far, net, over, REACH, &mut budget, stop);
                    if got != Ok(true) {
                        return (got, budget.used());
                    }
                }
            });
            std::thread::sleep(std::time::Duration::from_millis(20));
            stop.set();
            let (got, used) = scan.join().unwrap();
            assert_eq!(got, Err(InsertError::Stopped));
            assert!(used < whole.used(), "{used}");
        });
    }

    /// The caps are looked through once, whichever is the one asked for, the last included.
    #[test]
    fn a_late_cap_is_found_in_one_pass() {
        let (v, e) = (VertexId::from_raw, EdgeId::from_raw);
        let ends = || {
            (0..50)
                .map(|k| (v(k), e(k)))
                .chain([(v(7), e(7)), (v(49), e(60))])
        };
        let go = Stop::new();
        let mut paid = Budget::new(52);
        let by = by_end(ends(), &mut paid, &go).unwrap();
        assert_eq!(paid.used(), 52);
        for (at, edges, is) in [
            (49, vec![49], Some(49)),
            (49, vec![3, 60], Some(51)),
            (49, vec![49, 60], None),
            (7, vec![7], None),
            (8, vec![9], None),
        ] {
            let mut budget = Budget::new(2);
            let one = one_of(&by, v(at), edges.iter().map(|&k| e(k)), &mut budget, &go);
            assert_eq!(one.unwrap(), is, "{at} {edges:?}");
        }
        for limit in [0, 1, 51] {
            let short = by_end(ends(), &mut Budget::new(limit), &go);
            assert!(matches!(short, Err(InsertError::Exhausted(x)) if x.limit == limit));
        }
        let short = one_of(
            &by,
            v(49),
            [e(3), e(60)].into_iter(),
            &mut Budget::new(1),
            &go,
        );
        assert!(matches!(short, Err(InsertError::Exhausted(_))));
        // the stop comes with the last cap
        let stop = Stop::new();
        let late = ends().enumerate().map(|(k, end)| {
            if k == 51 {
                stop.set();
            }
            end
        });
        let stopped = by_end(late, &mut Budget::new(99), &stop);
        assert!(matches!(stopped, Err(InsertError::Stopped)));
    }
}
