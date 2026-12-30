// Written for solidcorex. Apache-2.0.
//! A flat that ends exactly at the tip of a patch.
//!
//! In the frame of the whole gap the rim of such a flat can appear to run through the patch.
//! Here the same overlap is asked across a straight rail of the flat at that tip: along the
//! normal to the rail in the flat's plane. The deleted faces together with the pieces added
//! enclose the entire change, including the space between them, so where all of them lie to one
//! side the flat is clear.
//!
//! Every coordinate is taken from a point of the rail and rounded outward, from the stored
//! points themselves: no frame is turned into. A part far out loses this clearance only where
//! its own numbers no longer tell the two sides apart.

use super::{Work, absent, exact, ruled};
use crate::error::LocalError;
use scx_brep::{Brep, EdgeShape, Face, FaceId, Use, Vertex};
use scx_curve::{Curve, CurveError};
use scx_num::cert::Recorded;
use scx_num::extent3d::Extent3d;
use scx_num::interval::Ivl;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_surface::{Definition, Surface};
use std::collections::BTreeSet;

/// Polls the stop, then charges `units`: before what they pay for is read.
fn pay(work: &mut Work<'_, '_>, units: usize) -> Result<(), LocalError> {
    work.stop.check().map_err(|_| LocalError::Stopped)?;
    let units = u64::try_from(units).unwrap_or(u64::MAX);
    Ok(work.budget.charge(units).map_err(CurveError::Exhausted)?)
}

/// The coordinate along `x`, from `o`.
#[derive(Clone, Copy)]
struct Across {
    x: Vec3<Ivl>,
    o: Point3,
}

impl Across {
    /// Where `p` is, as `by` more or less in each coordinate leaves it.
    fn at(&self, p: Point3, by: f64) -> Ivl {
        let by = Ivl::new(-by, by);
        let from = |a, b| Ivl::difference(a, b) + by;
        let off = Vec3::new(
            from(p.x, self.o.x),
            from(p.y, self.o.y),
            from(p.z, self.o.z),
        );
        off.dot(self.x)
    }

    /// The range that holds a face, grown by its accuracy, its edges' and a zone. `None` where
    /// none is shown.
    fn face(&self, work: &mut Work<'_, '_>, read: &Read<'_>) -> Result<Option<Ivl>, LocalError> {
        pay(work, 1)?;
        let zone = Ivl::from(read.zone);
        let (cover, grow) = match read.held {
            HeldBy::Rim => (self.rim(work, read.face)?, Ivl::from(read.at.rim)),
            // The stored box as `Face::bounding_box` grows it: in each coordinate, by the largest
            // record of the rim and a zone.
            HeldBy::Box(b) => {
                let by = (Ivl::from(read.at.rim.max(read.at.ends)) + zone).hi;
                let corners = b.corners();
                let at = corners.into_iter().map(|p| self.at(p, by));
                (at.reduce(Ivl::hull), Ivl::from(0.0))
            }
        };
        let Some(cover) = cover else {
            return Ok(None);
        };
        let grow = grow + Ivl::from(read.at.own) + zone;
        let cover = cover + Ivl::new(-grow.hi, grow.hi);
        Ok(cover.is_finite().then_some(cover))
    }

    /// The range that holds the edges of `face`, as their curves lie.
    fn rim(&self, work: &mut Work<'_, '_>, face: Face<'_>) -> Result<Option<Ivl>, LocalError> {
        let mut cover = None::<Ivl>;
        for u in face.uses() {
            pay(work, 1)?;
            let e = u.edge();
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                let at = self.at(e.start().point(), 0.0);
                cover = Some(cover.map_or(at, |c| c.hull(at)));
                continue;
            };
            let (a, b) = (interval.min(), interval.max());
            let walked = curve.walk_hull(a, b, work.budget, work.stop, |points, by| {
                for &p in points {
                    let at = self.at(p, by);
                    cover = Some(cover.map_or(at, |c| c.hull(at)));
                }
                true
            });
            match walked {
                Ok(Some(true)) => {}
                Ok(_) => return Ok(None),
                Err(CurveError::Stopped) => return Err(LocalError::Stopped),
                Err(e) => return Err(e.into()),
            }
        }
        Ok(cover)
    }
}

/// What a face's records come to, in mm.
#[derive(Clone, Copy, Default)]
struct Records {
    /// The face's own accuracy, as [`Face::accuracy`] reads it.
    own: f64,
    /// The most an edge of the rim or its image may stand off its curve.
    rim: f64,
    /// The most an end of an edge may stand off its place.
    ends: f64,
}

impl Records {
    /// Those of a face of these `uses`, in one walk: a use is paid for before its records are
    /// read. ([`Face::accuracy`] and [`Face::rim_accuracy`] walk them three times, unpaid.)
    fn of<'a>(
        work: &mut Work<'_, '_>,
        uses: impl Iterator<Item = Use<'a>>,
    ) -> Result<Self, LocalError> {
        let mm = |r: Option<&Recorded>| r.map_or(0.0, |r| r.acc.length().mm());
        let mut all = Self::default();
        for u in uses {
            pay(work, 1)?;
            let e = u.edge();
            let (edge, image) = (e.accuracy(), u.bound());
            // an image that its edge's record holds is not the face's
            if !matches!((edge, image), (Some(e), Some(i)) if e.acc >= i.acc) {
                all.own = all.own.max(mm(image));
            }
            all.rim = all.rim.max(mm(edge)).max(mm(image));
            for v in [e.start(), e.end()] {
                all.ends = all.ends.max(mm(v.accuracy()));
            }
        }
        Ok(all)
    }
}

/// What holds a face along any direction.
#[derive(Clone, Copy)]
enum HeldBy {
    /// Its edges ([`held_by_rim`]).
    Rim,
    /// The box of its surface over its uv region, not grown.
    Box(Extent3d),
}

/// A face as every rail asks for it, read once.
struct Read<'a> {
    face: Face<'a>,
    held: HeldBy,
    at: Records,
    /// The zone of the face's body, in mm.
    zone: f64,
}

impl<'a> Read<'a> {
    /// `boxed` is the stored box of `face`, one of `body`. `None` where nothing is shown to hold
    /// the face.
    fn of(
        work: &mut Work<'_, '_>,
        body: &Brep,
        face: Face<'a>,
        boxed: Option<Extent3d>,
    ) -> Result<Option<Self>, LocalError> {
        let held = match (held_by_rim(work, face.surface())?, boxed) {
            (Some(true), _) => HeldBy::Rim,
            (Some(false), Some(b)) => HeldBy::Box(b),
            _ => return Ok(None),
        };
        let at = Records::of(work, face.uses())?;
        let zone = body.resolution().zone().mm();
        Ok(Some(Self {
            face,
            held,
            at,
            zone,
        }))
    }
}

/// How many weights are read between two polls.
const BLOCK: usize = 256;

/// Whether a net is straight along `axis`, one segment of degree one: told from the length of
/// its knots alone (two at either end and none between), whatever their number.
fn straight(n: &NurbsSurface<3>, axis: ParamAxis) -> bool {
    n.degree(axis) == 1 && n.knot_vector(axis).knots().len() == 4
}

/// Whether every one of the weights in `blocks` is positive, each block paid for before it is
/// read.
fn positive<'a>(
    work: &mut Work<'_, '_>,
    blocks: impl Iterator<Item = &'a [f64]>,
) -> Result<bool, LocalError> {
    for block in blocks {
        pay(work, block.len())?;
        if !block.iter().all(|&w| w > 0.0) {
            return Ok(false);
        }
    }
    Ok(true)
}

/// Whether `n` has only positive weights.
fn weighed(work: &mut Work<'_, '_>, n: &NurbsSurface<3>) -> Result<bool, LocalError> {
    let w = n.weights().map_or(&[][..], |w| w.points());
    positive(work, w.chunks(BLOCK))
}

/// Whether the net of a blend is linear across the section, one segment of positive weights from
/// rail to rail.
fn across_section(work: &mut Work<'_, '_>, n: &NurbsSurface<3>) -> Result<bool, LocalError> {
    Ok(straight(n, ParamAxis::V) && weighed(work, n)?)
}

/// Whether a face on `s` lies between points of its rim along any direction ([`ruled`]): so too a
/// stored blend whose actual net is linear across the section ([`across_section`]). The section
/// named in the blend's record alone would not prove this, and any other blend is not read: `None`.
fn held_by_rim(work: &mut Work<'_, '_>, s: &Surface) -> Result<Option<bool>, LocalError> {
    Ok(match s {
        Surface::Nurbs(n) => {
            let line = straight(n, ParamAxis::U) || straight(n, ParamAxis::V);
            Some(line && weighed(work, n)?)
        }
        Surface::Procedural(p) => match p.definition() {
            Definition::Blend(b) => across_section(work, b.net())?.then_some(true),
            _ => Some(false),
        },
        _ => Some(ruled(s)),
    })
}

/// Whether a face of `deleted` is at `v`: a unit an edge there and one a fin, up to the first.
fn at_tip(
    work: &mut Work<'_, '_>,
    v: Vertex<'_>,
    deleted: &BTreeSet<FaceId>,
) -> Result<bool, LocalError> {
    for e in v.edges() {
        pay(work, 1)?;
        for fin in e.fins() {
            pay(work, 1)?;
            if deleted.contains(&fin.face) {
                return Ok(true);
            }
        }
    }
    Ok(false)
}

/// `flat` and every face of the change, the `pieces` added and the faces `gone`, as each rail asks
/// for them. `None` where one is not shown to be held.
#[allow(clippy::type_complexity)]
fn change<'a>(
    work: &mut Work<'_, '_>,
    (body, flat): (&'a Brep, Face<'a>),
    pieces: &'a [(Brep, Vec<FaceId>)],
    gone: &[FaceId],
) -> Result<Option<(Read<'a>, Vec<Read<'a>>)>, LocalError> {
    pay(work, 1)?;
    let Some(flat) = Read::of(work, body, flat, None)? else {
        return Ok(None);
    };
    let all = pieces
        .iter()
        .flat_map(|(b, ids)| ids.iter().map(move |&id| (b, id)))
        .chain(gone.iter().map(|&id| (body, id)));
    let mut changed = Vec::new();
    for (b, id) in all {
        pay(work, 1)?;
        let face = b.face(id).ok_or_else(|| absent(id.into()))?;
        let Some(boxed) = face.surface_box() else {
            return Ok(None);
        };
        let Some(read) = Read::of(work, b, face, Some(boxed))? else {
            return Ok(None);
        };
        changed.push(read);
    }
    Ok(Some((flat, changed)))
}

/// Whether flat `f` is clear of the change, the faces `gone` and the `pieces` added, across one
/// of its straight rails at a tip of it (module docs). Only the wide overlap is in question
/// here: the checks on near faces, including crossings of the carriers, have already run. As
/// there, boxes that overlap by less than `-touch` only touch.
//
// The faces of the change are asked for their stored boxes in the order `flat_apart` has just
// asked them in, and like there the first without one ends the question: so each box read here
// was filled there, and none is made for a unit.
// perf: a unit a loop, an edge and a deleted face, and at a straight edge one for each edge and
// fin at its ends. At the first rail at a tip, once for the flat and each face of the change, a
// unit an edge for its records and one a weight of a net that is straight one way. At each rail
// there, a unit a face, and for one held by its rim one an edge and those of its curve's hull
// (`Curve::walk_hull`). Asked only of a flat every other test has left named.
pub(super) fn beside(
    work: &mut Work<'_, '_>,
    f: FaceId,
    pieces: &[(Brep, Vec<FaceId>)],
    gone: &[FaceId],
    touch: f64,
) -> Result<bool, LocalError> {
    if pieces.is_empty() {
        return Ok(false);
    }
    let body = work.body;
    let flat = body.face(f).ok_or_else(|| absent(f.into()))?;
    let Surface::Plane(plane) = flat.surface() else {
        return Ok(false);
    };
    // The boundary is read whole, at its first reading here.
    pay(work, flat.loops().len())?;
    for l in flat.loops() {
        pay(work, l.uses().len())?;
    }
    if flat.record().is_bounded_region() != Some(true) {
        return Ok(false);
    }
    pay(work, gone.len())?;
    let deleted: BTreeSet<FaceId> = gone.iter().copied().collect();
    let z = plane.frame().z().as_vec();
    let mut read = None;
    for u in flat.uses() {
        pay(work, 1)?;
        let EdgeShape::Curve {
            curve: Curve::Line(line),
            ..
        } = u.edge().shape()
        else {
            continue;
        };
        let tip = at_tip(work, u.start(), &deleted)? || at_tip(work, u.end(), &deleted)?;
        let Some(x) = line.direction().cross(z).normalized().filter(|_| tip) else {
            continue;
        };
        let across = Across {
            x: exact(*x),
            o: u.start().point(),
        };
        if read.is_none() {
            read = change(work, (body, flat), pieces, gone)?;
        }
        let Some((flat, changed)) = &read else {
            return Ok(false);
        };
        let Some(own) = across.face(work, flat)? else {
            return Ok(false);
        };
        let mut reach = None::<Ivl>;
        for item in changed {
            let Some(item) = across.face(work, item)? else {
                return Ok(false);
            };
            reach = Some(reach.map_or(item, |r| r.hull(item)));
        }
        let past = |a: f64, b: f64| (Ivl::difference(a, b) - Ivl::from(touch)).lo > 0.0;
        if reach.is_some_and(|r| past(own.lo, r.hi) || past(r.lo, own.hi)) {
            return Ok(true);
        }
    }
    Ok(false)
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    use super::super::{Distances, planning};
    use super::*;
    use crate::error::LocalDefect;
    use core::f64::consts::TAU;
    use scx_brep::Document;
    use scx_brep::op::PlainCx;
    use scx_make::Span;
    use scx_make::loft::{LoftEnd, Section, loft_to_point};
    use scx_num::budget::{Budget, Stop};
    use scx_num::fmath;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector2d::Point2;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::Net;
    use scx_planar::{Region, Segment};

    const ZONE: f64 = 1e-5;

    fn on<T>(
        body: &Brep,
        limit: u64,
        halted: bool,
        f: impl FnOnce(&mut Work<'_, '_>) -> T,
    ) -> (T, u64) {
        let res = body.resolution();
        let (mut budget, stop) = (Budget::new(limit), Stop::new());
        if halted {
            stop.set();
        }
        let limits = (res, res.xsect().mm());
        let mut work = planning(body, limits, &mut budget, &stop, Distances::Automatic);
        let out = f(&mut work);
        (out, budget.used())
    }

    fn exhausted<T>(out: &Result<T, LocalError>) -> bool {
        matches!(
            out,
            Err(LocalError::Defect(LocalDefect::Curve(
                CurveError::Exhausted(_)
            )))
        )
    }

    /// `ask` answers `want` at a charge of at least `least`, is exhausted on every grant short of
    /// that charge, and stops.
    fn metered(
        least: usize,
        want: bool,
        ask: impl Fn(u64, bool) -> (Result<bool, LocalError>, u64),
    ) {
        let (out, used) = ask(u64::MAX, false);
        assert_eq!(out.unwrap(), want);
        assert!(used >= least as u64, "{used} < {least}");
        assert_eq!(ask(used, false).0.unwrap(), want);
        for limit in (0..used).step_by(1 + used as usize / 200).chain([used - 1]) {
            let (out, spent) = ask(limit, false);
            assert!(exhausted(&out), "{limit} of {used}: {out:?}");
            assert!(spent <= limit + least as u64);
        }
        let (out, spent) = ask(u64::MAX, true);
        assert!(matches!(out, Err(LocalError::Stopped)), "{out:?}");
        assert_eq!(spent, 0);
    }

    fn block(at: &Frame, size: [f64; 3]) -> Brep {
        let doc = Document::default();
        scx_make::block(at, size.map(Length::from_mm), &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body
    }

    fn extruded(outline: Vec<Segment>, holes: Vec<Vec<Segment>>) -> Brep {
        let doc = Document::default();
        let region = Region::new(outline, holes, doc.resolution()).unwrap();
        let span = Span::new(Length::from_mm(0.0), Length::from_mm(1.0));
        scx_make::extrude(&region, &Frame::WORLD, span, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body
    }

    /// The straight outline of `n` corners, radius 5.
    fn polygon(n: u32) -> Vec<Segment> {
        let at = |k: u32| {
            let (s, c) = fmath::sin_cos(TAU * f64::from(k % n) / f64::from(n));
            Point2::new(5.0 * c, 5.0 * s)
        };
        (0..n).map(|k| Segment::line(at(k), at(k + 1))).collect()
    }

    fn all(b: Brep) -> Vec<(Brep, Vec<FaceId>)> {
        let faces = b.faces().map(Face::id).collect();
        vec![(b, faces)]
    }

    /// The plane face of `b` whose points all lie at `h` along `n` from `o`.
    fn at(b: &Brep, o: Point3, n: Vec3, h: f64) -> FaceId {
        let on = |p: Point3| ((p - o).dot(n) - h).abs() < 1e-3;
        b.faces()
            .find(|f| f.uses().all(|u| on(u.start().point())))
            .unwrap()
            .id()
    }

    /// The top of a cube against a patch that takes the place of the front, at the origin, moved
    /// and turned: clear where the patch ends at their shared edge, and while it runs on over the
    /// top by no more than the gate's allowance: boxes grown by a zone each may overlap by four,
    /// so two are left. Met past that, and met without a patch.
    #[test]
    fn a_patch_is_beside_a_rail_only_where_all_of_it_ends_there() {
        let far = f64::from(1_u32 << 20);
        for o in [[0.0; 3], [1e5, -2e5, 5e4], [0.0, far, -far]] {
            for (z, x) in [
                (Vec3::Z, Vec3::X),
                (Vec3::new(0.3, -0.5, 0.8), Vec3::new(0.2, 1.0, 0.1)),
            ] {
                let o = Point3::new(o[0], o[1], o[2]);
                let frame = Frame::new(o, z, x).unwrap();
                let [y, z] = [frame.y().as_vec(), frame.z().as_vec()];
                let moved = |by: f64| Frame::new(o + y * by, z, frame.x().as_vec()).unwrap();
                let body = block(&moved(0.0), [1.0, 1.0, 2.0]);
                let (top, front) = (at(&body, o, z, 2.0), at(&body, o, y, 0.0));
                let ask = |past: f64| {
                    let patch = all(block(&moved(-1.0), [1.0, 1.0 + past, 2.0]));
                    on(&body, 10_000, false, |w| {
                        beside(w, top, &patch, &[front], -4.0 * ZONE)
                    })
                    .0
                };
                for (past, clear) in [
                    (-0.1, true),
                    (0.0, true),
                    (1.9 * ZONE, true),
                    (2.1 * ZONE, false),
                    (5.0 * ZONE, false),
                    (0.5, false),
                ] {
                    assert_eq!(ask(past).unwrap(), clear, "{o:?} {z:?} {past}");
                }
                let none = on(&body, 10_000, false, |w| {
                    beside(w, top, &[], &[front], -4.0 * ZONE)
                });
                assert!(!none.0.unwrap());
            }
        }
    }

    /// Products of numbers this large, rounded and then added, are off by more than the whole
    /// allowance (t2 1356Z). Taken from a near point and outward the coordinate is right, and
    /// from a far one its range still holds it.
    #[test]
    fn a_coordinate_far_out_is_enclosed() {
        let m = fmath::powi(2.0, 40);
        let x = exact(Vec3::new(0.6, 0.8, 0.0));
        let o = Point3::new(0.8 * m, -0.6 * m, 0.0);
        let p = Point3::new((0.8 * m).next_up(), -0.6 * m, 0.0);
        let near = Across { x, o }.at(p, 0.0);
        // 0.6 of the one step between them
        let step = 0.6 * (p.x - o.x);
        assert!(near.lo <= step && step <= near.hi && near.hi - near.lo < 1e-15);
        let wide = Across {
            x,
            o: Point3::ORIGIN,
        }
        .at(p, 0.0);
        let exact = 0.000_073_242_187_5;
        assert!(wide.lo <= exact && exact <= wide.hi, "{wide:?}");
        assert!(wide.hi - wide.lo > 4.0 * ZONE);
    }

    /// The top of a plate with many holes, none of its straight edges at the change: every loop
    /// and edge is paid for before the boundary is read.
    #[test]
    fn a_miss_over_many_loops_is_metered() {
        let p = Point2::new;
        let c = [p(0.0, 0.0), p(80.0, 0.0), p(80.0, 4.0), p(0.0, 4.0)];
        let outline = (0..4)
            .map(|i| Segment::line(c[i], c[(i + 1) % 4]))
            .collect();
        let hole = |i: u32| {
            let x = 2.0 * f64::from(i) + 1.0;
            let (a, b) = (p(x - 0.5, 2.0), p(x + 0.5, 2.0));
            let arc = |a, b| Segment::arc(p(x, 2.0), a, b, Sense::Reversed);
            vec![arc(a, b), arc(b, a)]
        };
        let body = extruded(outline, (0..40).map(hole).collect());
        let top = at(&body, Point3::ORIGIN, Vec3::Z, 1.0);
        let round = |f: &Face<'_>| matches!(f.surface(), Surface::Cylinder(_));
        let wall = body.faces().find(round).unwrap().id();
        let patch = all(block(&Frame::WORLD, [1.0; 3]));
        metered(41 + 84 + 1, false, |limit, halted| {
            on(&body, limit, halted, |w| {
                beside(w, top, &patch, &[wall], -4.0 * ZONE)
            })
        });
    }

    /// A deleted face met last of the many at a vertex.
    #[test]
    fn a_late_hit_at_a_vertex_of_many_faces_is_metered() {
        let doc = Document::default();
        let n = 48;
        let section = [Section::new(Frame::WORLD, polygon(n))];
        let apex = Point3::new(0.0, 0.0, 5.0);
        let body = loft_to_point(&section, apex, LoftEnd::Free, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body;
        let tip = |v: &Vertex<'_>| (v.point() - apex).length() < 1e-9;
        let v = body.vertices().find(tip).unwrap();
        // the face whose first edge there comes last
        let mut seen = Vec::new();
        for f in v.edges().flat_map(scx_brep::Edge::fins).map(|f| f.face) {
            if !seen.contains(&f) {
                seen.push(f);
            }
        }
        assert_eq!(seen.len(), n as usize);
        let last = BTreeSet::from([seen[seen.len() - 1]]);
        metered(2 * n as usize, true, |limit, halted| {
            on(&body, limit, halted, |w| {
                let v = w.body.vertices().find(tip).unwrap();
                at_tip(w, v, &last)
            })
        });
    }

    /// A deleted face and a patch of many edges: each is paid for as its box is made, and at
    /// each side of the flat that ends at the change.
    #[test]
    fn a_changed_face_of_many_edges_is_metered() {
        let n = 96;
        let body = extruded(polygon(n), vec![]);
        let cap = at(&body, Point3::ORIGIN, Vec3::Z, 1.0);
        let side = body.faces().find(|f| f.uses().count() == 4).unwrap().id();
        let patch = all(extruded(polygon(n), vec![]));
        // the walls of the patch are beside the flat itself, so nothing clears it
        metered(4 * n as usize, false, |limit, halted| {
            on(&body, limit, halted, |w| {
                beside(w, side, &patch, &[cap], -4.0 * ZONE)
            })
        });
        // each side of the flat walks the edges of both again, but reads their records once
        let (read, spent) = on(&body, u64::MAX, false, |w| {
            Read::of(w, &body, body.face(cap).unwrap(), None)
        });
        assert_eq!(spent, u64::from(n));
        let read = read.unwrap().unwrap();
        assert!(matches!(read.held, HeldBy::Rim));
        let across = Across {
            x: exact(Vec3::X),
            o: Point3::ORIGIN,
        };
        let (out, spent) = on(&body, u64::MAX, true, |w| across.face(w, &read));
        assert!(matches!(out, Err(LocalError::Stopped)) && spent == 0);
    }

    /// A ball of radius 10 less `tool`, and its round face.
    fn ball_less(tool: &Brep) -> (Brep, FaceId) {
        let doc = Document::default();
        let mut cx = PlainCx::new();
        let ball = scx_make::sphere(&Frame::WORLD, Length::from_mm(10.0), &mut cx.cx(&doc))
            .unwrap()
            .body;
        let body = scx_boolean::boolean(
            &ball,
            tool,
            scx_boolean::BooleanOp::Subtract,
            &mut cx.cx(&doc),
        )
        .unwrap()
        .body;
        let round = |f: &Face<'_>| matches!(f.surface(), Surface::Sphere(_));
        let id = body.faces().find(round).unwrap().id();
        (body, id)
    }

    /// A post along the axis of `n` straight sides, radius 5, through all of that ball.
    fn post(n: u32) -> Brep {
        let doc = Document::default();
        let region = Region::new(polygon(n), vec![], doc.resolution()).unwrap();
        let [lo, hi] = [-20.0, 20.0].map(Length::from_mm);
        let mut cx = PlainCx::new();
        scx_make::extrude(&region, &Frame::WORLD, Span::new(lo, hi), &mut cx.cx(&doc))
            .unwrap()
            .body
    }

    /// A face its rim does not hold, a ball with many edges: its records are read in one walk
    /// that is paid for, once for all rails, whether its box was made before or not (t2 1359T).
    #[test]
    fn a_changed_ball_of_many_edges_is_read_once() {
        let n = 48;
        let (body, id) = ball_less(&post(n));
        let ball = body.face(id).unwrap();
        // both rims, and its seam
        let uses = ball.uses().count() as u64;
        assert_eq!(uses, u64::from(2 * n + 2));
        let side = body
            .faces()
            .find(|f| matches!(f.surface(), Surface::Plane(_)))
            .unwrap()
            .id();
        let patch = all(block(&Frame::WORLD, [1.0; 3]));
        let mut spent = Vec::new();
        for warm in [false, true] {
            if warm {
                assert!(ball.bounding_box().is_some());
            }
            let ask = |limit, halted| {
                on(&body, limit, halted, |w| {
                    beside(w, side, &patch, &[id], -4.0 * ZONE)
                })
            };
            spent.push(ask(u64::MAX, false).1);
            metered(2 * n as usize, false, ask);
            let (read, paid) = on(&body, u64::MAX, false, |w| {
                Read::of(w, &body, ball, ball.surface_box())
            });
            assert_eq!(paid, uses);
            let read = read.unwrap().unwrap();
            assert!(matches!(read.held, HeldBy::Box(_)));
            for x in [Vec3::X, Vec3::Y] {
                let across = Across {
                    x: exact(x),
                    o: Point3::ORIGIN,
                };
                let (got, paid) = on(&body, u64::MAX, false, |w| across.face(w, &read));
                assert_eq!(paid, 1);
                // no less than the box the queries give, and what the face's accuracy adds
                let got = got.unwrap().unwrap();
                let b = ball.bounding_box().unwrap();
                let own = ball.accuracy().map_or(0.0, |a| a.length().mm()) + ZONE;
                let (lo, hi) = (
                    (b.min() - Point3::ORIGIN).dot(x),
                    (b.max() - Point3::ORIGIN).dot(x),
                );
                assert!(got.lo <= lo - own + 1e-14 && got.hi >= hi + own - 1e-14);
                assert!(got.lo > lo - own - 1e-12 && got.hi < hi + own + 1e-12);
            }
        }
        assert_eq!(spent[0], spent[1]);
    }

    /// A stop that comes while the uses are walked, at the tenth of 98, ends the walk there, and so
    /// does one that comes at a block of weights.
    #[test]
    fn a_stop_inside_a_walk_ends_it() {
        let (body, id) = ball_less(&post(48));
        let ball = body.face(id).unwrap();
        let (out, spent) = on(&body, u64::MAX, false, |w| {
            let stop = w.stop;
            let uses = ball.uses().enumerate().map(|(i, u)| {
                if i == 9 {
                    stop.set();
                }
                u
            });
            Records::of(w, uses)
        });
        assert!(matches!(out, Err(LocalError::Stopped)));
        assert_eq!(spent, 9);
        let weights = vec![1.0; 5 * BLOCK];
        let (out, spent) = on(&body, u64::MAX, false, |w| {
            let stop = w.stop;
            let blocks = weights.chunks(BLOCK).enumerate().map(|(i, b)| {
                if i == 3 {
                    stop.set();
                }
                b
            });
            positive(w, blocks)
        });
        assert!(matches!(out, Err(LocalError::Stopped)));
        assert_eq!(spent, 3 * BLOCK as u64);
    }

    /// The one walk reads what [`Face::accuracy`] and [`Face::rim_accuracy`] do, on a body whose
    /// edges carry records.
    #[test]
    fn records_are_those_the_queries_read() {
        let doc = Document::default();
        let at = Frame::new(Point3::new(3.0, 1.0, -20.0), Vec3::Z, Vec3::X).unwrap();
        let [r, h] = [4.0, 40.0].map(Length::from_mm);
        let tool = scx_make::cylinder(&at, r, h, &mut PlainCx::new().cx(&doc)).unwrap();
        let (body, _) = ball_less(&tool.body);
        let mut most = 0.0_f64;
        for face in body.faces() {
            let got = on(&body, u64::MAX, false, |w| Records::of(w, face.uses())).0;
            let got = got.unwrap();
            let mm = |a: Option<scx_num::units::Accuracy>| a.map_or(0.0, |a| a.length().mm());
            assert_eq!(got.own.to_bits(), mm(face.accuracy()).to_bits());
            let rim = mm(face.rim_accuracy());
            assert_eq!(got.rim.max(got.ends).to_bits(), rim.to_bits());
            most = most.max(rim);
        }
        assert!(most > 0.0);
    }

    /// A net of degree one and many spans across the section is turned away unread and free; one
    /// span is held by its rim, at a unit a weight, unless a weight is not positive.
    #[test]
    fn a_net_of_many_spans_across_is_turned_away_unread() {
        let body = block(&Frame::WORLD, [1.0; 3]);
        let net = |across: u32, last: Option<f64>| {
            let line = |n: u32| {
                let inner = (0..=n).map(f64::from);
                let knots = [vec![0.0], inner.collect(), vec![f64::from(n)]].concat();
                KnotVector::new(1, knots).unwrap()
            };
            let along = 600;
            let at = |i, j| [f64::from(i), f64::from(j), 0.0];
            let points: Vec<_> = (0..=along)
                .flat_map(|i| (0..=across).map(move |j| at(i, j)))
                .collect();
            let (rows, cols) = (along as usize + 1, across as usize + 1);
            let weights = last.map(|last| {
                let mut w = vec![1.0; rows * cols];
                w[rows * cols - 1] = last;
                Net::new(rows, cols, w).unwrap()
            });
            let points = Net::new(rows, cols, points).unwrap();
            NurbsSurface::new(line(along), line(across), points, weights).unwrap()
        };
        let ask = |n: &NurbsSurface<3>, limit| on(&body, limit, false, |w| across_section(w, n));
        let (out, spent) = ask(&net(500, Some(3.0)), 0);
        assert!(!out.unwrap() && spent == 0);
        let one = net(1, Some(3.0));
        let (out, spent) = ask(&one, u64::MAX);
        assert!(out.unwrap());
        assert_eq!(spent, 2 * 601);
        assert!(exhausted(&ask(&one, 2 * 601 - 1).0));
        assert!(ask(&net(1, None), 0).0.unwrap());
    }
}
