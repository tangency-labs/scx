// Written for solidcorex. Apache-2.0.
//! The flat ends of a blend that lie in one plane (#4903): two neighbours on one plane that are not one
//! face cut in two.
//!
//! A chamfer along part of a curved sharp edge, half of a mitre between two tubes or of the rim of a tube cut
//! off at a slant, ends in a flat square to the edge at either tip. Both flats can lie in one plane. Then
//! [`fuse_pair`](super::fuse_pair) has all it asks for: a pair on one surface, and a new edge on each of the
//! blend's two sides from flat to flat. Joined, the flats take off all that stands over their plane, parts of
//! both sides with the blend.
//!
//! A bar across a flat face, its ends flush with the sides, looks the same from the gap: there the join is
//! right, and takes the bar's ends off the sides. What tells the two apart is that the sides of a blend meet
//! over the gap, in the sharp edge the blend took. [`are_ends`] asks for all of this:
//!
//! - **The flats come to a point** between the two sides: each has a corner that is on both their surfaces
//!   ([`tip`]).
//! - **The sides lose ground.** Where a side's run ends its corner is a reentrant one, so its new edge
//!   runs on over the side ([`loses`]). At a slot or a recess it runs on through the gap, and at a bar
//!   whose feet are rounded into the flat the corner is level.
//! - **The sides cross over the gap**: between the two flats and on the blend's side of their plane
//!   ([`cross_over`]). The sides of a plate pointed at both ends cross at the points alone.
//! - **A blend was there.** Beside the flats at least one deleted face is neither a plane nor a cylinder.
//!   Plane walls and a round bead are a bar's, and its flat is joined also where the sides do cross over
//!   it. A bar with other walls is not told from a blend there, and the gap is refused.
//!
//! A pair that is not shown to be such ends is joined as it was. So is one whose flat lost its point to
//! another cut, unless the cut's own corners stand on both sides, as they do between two tubes: these meet
//! all along the flat's rim.

use std::collections::BTreeSet;

use scx_brep::{EdgeId, FaceId, VertexId};
use scx_num::cert::Recorded;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::Surface;

use super::{Run, bound_use, gap_face, out_reversed, pay, way_out};
use crate::error::LocalError;
use crate::replace::{Work, absent};

/// Most steps [`cross_over`] takes to a point on both sides. Each step about squares the error.
const MEET_STEPS: usize = 30;

/// The least sine of the angle the sides cross at. Below it they are one surface to what is read here; a
/// mitre is told from one far under the 2 degrees [`tips`](super::tips) closes at.
const CROSSING_SINE: f64 = 1e-4;

/// The least sine of a corner that is reentrant and not level (2 degrees).
const LEVEL_SINE: f64 = 0.034_899_496_702_500_97;

/// Halvings of an edge that bring [`half_way`] near enough to start from.
const HALVINGS: usize = 12;

/// Whether the two `flats` are the ends of a deleted blend between the two `sides` (module docs). Each
/// side comes with its spoke at the end of its run.
///
/// # Errors
///
/// A spent budget, the stop flag set, or an entity the body does not hold.
pub(super) fn are_ends(
    work: &mut Work<'_, '_>,
    gone: &BTreeSet<FaceId>,
    flats: [&Run; 2],
    sides: [(&Run, EdgeId); 2],
) -> Result<bool, LocalError> {
    let [(s0, e0), (s1, e1)] = sides;
    let [f0, f1] = flats;
    if s0.face == s1.face || !blended(work, gone, flats)? {
        return Ok(false);
    }
    let Surface::Plane(plane) = work.surface_of(f0.face)? else {
        return Ok(false);
    };
    let plane = (plane.frame().origin(), plane.frame().z().as_vec());
    let between = [s0.face, s1.face];
    let (Some(t0), Some(t1)) = (tip(work, f0, between)?, tip(work, f1, between)?) else {
        return Ok(false);
    };
    if !(loses(work, s0, e0)? && loses(work, s1, e1)?) {
        return Ok(false);
    }
    // how far along from tip to tip the flats reach
    let way = t1 - t0;
    let mut room = [0.0_f64, 1.0];
    for (r, side) in [(f0, 0), (f1, 1)] {
        for b in &r.bounds {
            pay(work, 1)?;
            for v in [b.from, b.to] {
                let at = (place(work, v)? - t0).dot(way) / way.dot(way);
                room = if side == 0 {
                    [room[0].max(at), room[1]]
                } else {
                    [room[0], room[1].min(at)]
                };
            }
        }
    }
    let along = |p: Point3| (p - t0).dot(way) / way.dot(way);
    let from = half_way(work, s0, &along)?.zip(half_way(work, s1, &along)?);
    let Some(from) = from.map(|(a, b)| a + (b - a) * 0.5) else {
        return Ok(false);
    };
    let Some(p) = cross_over(work, between, from)? else {
        return Ok(false);
    };
    let at = along(p);
    let above = |p: Point3| (p - plane.0).dot(plane.1);
    Ok(room[0] < at && at < room[1] && above(p) * above(from) > 0.0)
}

/// Whether a deleted face beside the `flats` is neither a plane nor a cylinder.
fn blended(
    work: &mut Work<'_, '_>,
    gone: &BTreeSet<FaceId>,
    flats: [&Run; 2],
) -> Result<bool, LocalError> {
    for b in flats.iter().flat_map(|r| &r.bounds) {
        pay(work, 1)?;
        let by = gap_face(work.body, gone, *b)?;
        if !matches!(
            work.surface_of(by)?,
            Surface::Plane(_) | Surface::Cylinder(_)
        ) {
            return Ok(true);
        }
    }
    Ok(false)
}

fn place(work: &Work<'_, '_>, v: VertexId) -> Result<Point3, LocalError> {
    Ok(work.body.vertex(v).ok_or_else(|| absent(v.into()))?.point())
}

/// A corner of the flat of run `r`, none of the gap's, that is on the surfaces of both faces `between`, to
/// the tolerance or to what the corner states of itself.
fn tip(
    work: &mut Work<'_, '_>,
    r: &Run,
    between: [FaceId; 2],
) -> Result<Option<Point3>, LocalError> {
    let face = (work.body.face(r.face)).ok_or_else(|| absent(r.face.into()))?;
    let mut seen = BTreeSet::new();
    for b in &r.bounds {
        pay(work, 1)?;
        seen.extend([b.from, b.to]);
    }
    for u in face.uses() {
        pay(work, 1)?;
        for v in u.edge().ends() {
            if !seen.insert(v) {
                continue;
            }
            let corner = work.body.vertex(v).ok_or_else(|| absent(v.into()))?;
            let p = corner.point();
            let own = corner.accuracy().and_then(Recorded::stated);
            let within = own.map_or(work.tol, |a| a.length().mm().max(work.tol));
            let mut on = true;
            for side in between {
                on = on && side_at(work, side, p)?.is_some_and(|(off, _)| off.abs() <= within);
            }
            if on {
                return Ok(Some(p));
            }
        }
    }
    Ok(None)
}

/// Whether the face of run `r` loses ground where its `spoke` runs straight on over the gap: at the end of
/// the run its loop turns away from the face, which lies to the left of its bounds about the way out.
fn loses(work: &mut Work<'_, '_>, r: &Run, spoke: EdgeId) -> Result<bool, LocalError> {
    pay(work, 2)?;
    let Some(last) = r.bounds.last() else {
        return Ok(false);
    };
    let edge = bound_use(work.body, last)?.edge;
    let (Some(back), Some(on)) = (
        way_out(work.body, edge, r.junction),
        way_out(work.body, spoke, r.junction),
    ) else {
        return Ok(false);
    };
    let at = place(work, r.junction)?;
    let Some((_, n)) = side_at(work, r.face, at)? else {
        return Ok(false);
    };
    let n = if out_reversed(work.body, r.face)? {
        -n
    } else {
        n
    };
    Ok(back.cross(on).dot(n) > LEVEL_SINE * back.length() * on.length())
}

/// How far `p` is from the surface of `side` along its normal, and that normal at the foot; `None` where the
/// foot or the normal is not read.
fn side_at(
    work: &mut Work<'_, '_>,
    side: FaceId,
    p: Point3,
) -> Result<Option<(f64, Vec3)>, LocalError> {
    pay(work, 1)?;
    let surface = work.surface_of(side)?.clone();
    let uv = match work.foot(&surface, p) {
        Ok((uv, _)) => uv,
        Err(e) if e.refused() => return Ok(None),
        Err(e) => return Err(e),
    };
    let n = surface.normal(uv, [Approach::Above, Approach::Above]);
    Ok(n.map(|n| {
        let n = n.as_vec();
        ((p - surface.point(uv)).dot(n), n)
    }))
}

/// The place on run `r` half way from tip to tip, as `along` measures it: on the first of its edges whose
/// ends are on either side of it. `None` where none has.
fn half_way(
    work: &mut Work<'_, '_>,
    r: &Run,
    along: &impl Fn(Point3) -> f64,
) -> Result<Option<Point3>, LocalError> {
    for b in &r.bounds {
        pay(work, 1)?;
        let e = bound_use(work.body, b)?.edge;
        let edge = work.body.edge(e).ok_or_else(|| absent(e.into()))?;
        let scx_brep::EdgeShape::Curve { curve, interval } = edge.shape() else {
            continue;
        };
        let (mut lo, mut hi) = (interval.min(), interval.max());
        let first = along(curve.point(lo)) < 0.5;
        if first == (along(curve.point(hi)) < 0.5) {
            continue;
        }
        pay(work, HALVINGS)?;
        for _ in 0..HALVINGS {
            let mid = 0.5 * (lo + hi);
            if first == (along(curve.point(mid)) < 0.5) {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        return Ok(Some(curve.point(0.5 * (lo + hi))));
    }
    Ok(None)
}

/// A point near `p` where the surfaces of the two `sides` cross: from `p` by the shortest step onto both
/// tangent planes, again until it stays put. `None` where the sides run level there or no such point is come
/// to.
///
/// [`tips::close`](super::tips::close) finds its point by moving onto one side and the other in turn, for
/// planes and cylinders; that is slow where the two cross at a small angle.
fn cross_over(
    work: &mut Work<'_, '_>,
    sides: [FaceId; 2],
    mut p: Point3,
) -> Result<Option<Point3>, LocalError> {
    for _ in 0..MEET_STEPS {
        let (Some((h0, n0)), Some((h1, n1))) =
            (side_at(work, sides[0], p)?, side_at(work, sides[1], p)?)
        else {
            return Ok(None);
        };
        let g = n0.dot(n1);
        let sine = n0.cross(n1).length();
        if sine <= CROSSING_SINE {
            return Ok(None);
        }
        if h0.abs().max(h1.abs()) <= work.tol {
            return Ok(Some(p));
        }
        let d = sine * sine;
        p = p - n0 * ((h0 - g * h1) / d) - n1 * ((h1 - g * h0) / d);
    }
    Ok(None)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

    use scx_boolean::{BooleanOp, boolean};
    use scx_brep::op::PlainCx;
    use scx_brep::{Brep, Document};
    use scx_num::budget::{Budget, Stop};
    use scx_num::extent2d::Extent2d;
    use scx_num::frame::Frame;
    use scx_num::units::Length;

    use super::super::tests::ran_out;
    use super::super::{Distances, bounds, cycles, planning, runs_of};
    use super::*;

    fn op(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
        let doc = Document::default();
        boolean(a, b, op, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body
    }

    /// A block standing on `z` of its foot's middle `o`.
    fn block(o: [f64; 3], z: Vec3, size: [f64; 3]) -> Brep {
        let y = Vec3::new(0.0, 1.0, 0.0);
        let f = Frame::new(Point3::new(o[0], o[1], o[2]), z, y).unwrap();
        let corner = f.to_world(Point3::new(-0.5 * size[0], -0.5 * size[1], 0.0));
        let f = Frame::new(corner, z, y).unwrap();
        let doc = Document::default();
        scx_make::block(&f, size.map(Length::from_mm), &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body
    }

    fn tube(o: [f64; 3], z: Vec3, [r, h]: [f64; 2]) -> Brep {
        let y = Vec3::new(0.0, 1.0, 0.0);
        let f = Frame::new(Point3::new(o[0], o[1], o[2]), z, y).unwrap();
        let (r, h) = (Length::from_mm(r), Length::from_mm(h));
        let doc = Document::default();
        scx_make::cylinder(&f, r, h, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body
    }

    const X: Vec3 = Vec3::new(1.0, 0.0, 0.0);
    const Z: Vec3 = Vec3::new(0.0, 0.0, 1.0);

    /// A body, what is deleted from it and the way up from its flat.
    type Case = (Brep, BTreeSet<FaceId>, Vec3);

    /// The faces of `body` that stand on the flat through zero square to `up` or lie more than `off` from it,
    /// planes alone: those of a bar or a slot across it.
    fn across(body: Brep, up: Vec3, off: [f64; 2]) -> Case {
        let gone = (body.faces())
            .filter(|f| {
                let Surface::Plane(p) = f.surface() else {
                    return false;
                };
                let (n, o) = (p.frame().z().as_vec(), p.frame().origin());
                let level = (o - Point3::ORIGIN).dot(up);
                (n.y.abs() > 0.9 && o.y.abs() < 15.0)
                    || (n.dot(up).abs() > 0.9 && off[0] < level && level < off[1])
            })
            .map(scx_brep::Face::id)
            .collect();
        (body, gone, up)
    }

    /// Two tubes of radius 10 mitred on `x + z = 0`, and the same cut off flat on `z = x`, where they meet
    /// again.
    fn elbow() -> (Brep, Brep) {
        let big = [200.0, 200.0, 100.0];
        let up = tube([0.0, 0.0, -30.0], Z, [10.0, 60.0]);
        let along = tube([-30.0, 0.0, 0.0], X, [10.0, 60.0]);
        let elbow = op(
            &op(&up, &block([0.0; 3], X + Z, big), BooleanOp::Subtract),
            &op(&along, &block([0.0; 3], -(X + Z), big), BooleanOp::Subtract),
            BooleanOp::Union,
        );
        let flat = op(&elbow, &block([0.0; 3], Z - X, big), BooleanOp::Subtract);
        (elbow, flat)
    }

    /// The cut elbow with a bar 4 wide and 3 high across its flat, flush with the tubes, or a slot 3 deep.
    fn cut_elbow(bar: bool) -> Case {
        let (elbow, flat) = elbow();
        let up = (Z - X) * 0.5_f64.sqrt();
        let o = Point3::ORIGIN - up * if bar { 1.0 } else { 3.0 };
        let tool = block([o.x, o.y, o.z], up, [4.0, 200.0, 4.0]);
        let body = if bar {
            let on = op(&elbow, &tool, BooleanOp::Intersect);
            op(&flat, &on, BooleanOp::Union)
        } else {
            op(&flat, &tool, BooleanOp::Subtract)
        };
        across(body, up, if bar { [1.0, 9.0] } else { [-9.0, -1.0] })
    }

    /// A bar from `y` 3 to 7 and 2 high across the top of `of`, flush with its sides, and `holes` in the top
    /// beside it. The top is at `z` 0.
    fn barred(of: impl Fn(f64) -> Brep, holes: u32) -> Case {
        let bar = block([0.0, 5.0, -5.0], Z, [4.0, 200.0, 7.0]);
        let on = op(&of(12.0), &bar, BooleanOp::Intersect);
        let mut body = op(&of(10.0), &on, BooleanOp::Union);
        for i in 0..holes {
            let hole = tube([2.0 * f64::from(i) - 10.0, -5.0, -4.0], Z, [0.5, 8.0]);
            body = op(&body, &hole, BooleanOp::Subtract);
        }
        across(body, Z, [1.0, 9.0])
    }

    fn slab(h: f64) -> Brep {
        block([0.0, 0.0, -10.0], Z, [60.0, 40.0, h])
    }

    /// What [`are_ends`] says of the two flats, the deleted faces nets where `nets`, and the work done.
    fn read(
        (body, gone, up): &Case,
        nets: bool,
        limit: u64,
        stop: &Stop,
    ) -> (Result<bool, LocalError>, u64) {
        let of = (body.resolution(), body.resolution().xsect().mm());
        let (mut all, go) = (Budget::unlimited(), Stop::new());
        let plan = planning(body, of, &mut all, &go, Distances::Automatic);
        let runs = runs_of(&cycles(&bounds(&plan, gone).unwrap().0).unwrap()[0]).unwrap();
        assert_eq!(runs.len(), 4);
        let flat = |r: &Run| match body.face(r.face).unwrap().surface() {
            Surface::Plane(p) => p.frame().z().as_vec().dot(*up).abs() > 0.9,
            _ => false,
        };
        let t = usize::from(!flat(&runs[0]));
        let run = |i: usize| &runs[(t + i) % 4];
        // the edge off the gap at the end of a run
        let spoke = |r: &Run| {
            let at = body.vertex(r.junction).unwrap();
            let off = |e: &scx_brep::Edge<'_>| e.fins().all(|f| !gone.contains(&f.face));
            at.edges().find(off).unwrap().id()
        };
        let mut budget = Budget::new(limit);
        let mut work = planning(body, of, &mut budget, stop, Distances::Automatic);
        if nets {
            let over = Extent2d::from_bounds(-1.0, -1.0, 1.0, 1.0).unwrap();
            for &f in gone {
                let net = body.face(f).unwrap().surface().to_nurbs(&over).unwrap();
                work.new.insert(f, Surface::Nurbs(net.into()));
            }
        }
        let sides = [1, 3].map(|i| (run(i), spoke(run(i))));
        let out = are_ends(&mut work, gone, [run(0), run(2)], sides);
        (out, budget.used())
    }

    /// Under faces of no plain kind, as a blend's are, the two flats are its ends where the sides cross over
    /// them and run on over the gap.
    #[test]
    fn ends_are_told_from_the_pieces_of_a_face() {
        let says = |case: &Case, nets| read(case, nets, u64::MAX, &Stop::new()).0.unwrap();
        let bar = cut_elbow(true);
        assert_eq!(bar.1.len(), 3);
        assert!(says(&bar, true));
        // a bar's own plane faces
        assert!(!says(&bar, false));
        // a slot: the sides end at the gap
        let slot = cut_elbow(false);
        assert_eq!(slot.1.len(), 3);
        assert!(!says(&slot, true));
        // a slab's sides are parallel
        let on_block = barred(slab, 0);
        assert_eq!(on_block.1.len(), 3);
        assert!(!says(&on_block, true));
        // two ends leaning in by 1 in 4 cross 120 up, and the top has no corner on both
        let leaning = barred(
            |h| {
                let off =
                    |x: f64| block([x, 0.0, 0.0], Vec3::new(x.signum(), 0.0, 0.25), [200.0; 3]);
                let cut = op(&slab(h), &off(25.0), BooleanOp::Subtract);
                op(&cut, &off(-25.0), BooleanOp::Subtract)
            },
            0,
        );
        assert_eq!(leaning.1.len(), 3);
        assert!(!says(&leaning, true));
        // a plate pointed at y = -20 and 20: its sides cross there alone
        let plate = barred(
            |h| {
                let side = |x: f64| tube([x, 0.0, -10.0], Z, [25.0, h]);
                op(&side(-15.0), &side(15.0), BooleanOp::Intersect)
            },
            0,
        );
        assert_eq!(plate.1.len(), 3);
        assert!(!says(&plate, true));
        // a disc: one side round the whole of it
        let disc = barred(|h| tube([0.0, 0.0, -10.0], Z, [20.0, h]), 0);
        assert!(!says(&disc, true));
    }

    /// Every grant short of the whole cost is spent and no answer, a stop is heard before anything is read,
    /// and a flat with more corners costs more.
    #[test]
    fn the_look_is_paid_for_and_hears_a_stop() {
        let plain = cut_elbow(true);
        let (out, cost) = read(&plain, true, u64::MAX, &Stop::new());
        assert!(out.unwrap());
        for limit in 0..cost {
            let (out, _) = read(&plain, true, limit, &Stop::new());
            assert!(ran_out(&out, limit), "{limit} of {cost}: {out:?}");
        }
        let stop = Stop::new();
        stop.set();
        let (out, used) = read(&plain, true, u64::MAX, &stop);
        assert!(
            matches!(out, Err(LocalError::Stopped)) && used == 0,
            "{out:?}"
        );
        // no corner of a slab's top is on both sides: every one of them is read
        let whole = |holes| {
            let (out, cost) = read(&barred(slab, holes), true, u64::MAX, &Stop::new());
            assert!(!out.unwrap());
            cost
        };
        let (few, many) = (whole(1), whole(10));
        assert!(many >= few + 9, "{many} against {few}");
    }
}
