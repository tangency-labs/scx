// Written for solidcorex. Apache-2.0.
//! A face's loops read back as plane segments, so a stage can check that they still bound a
//! region (no two of their segments cross or touch): a plane face's in the plane's own
//! coordinates ([`plane_loops`]), a curved face's in its uv ([`uv_loops`]). Shared by
//! [`extend`](crate::extend) and [`replace`](crate::replace).

use core::cell::OnceCell;
use core::convert::Infallible;
use core::f64::consts::{FRAC_PI_2, PI, TAU};
use core::ops::RangeInclusive;
use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use scx_brep::{Drafting, EdgeId, EdgeShape, Face, FaceSide, Loop, Stage, Use, UseGeom, VertexId};
use scx_curve::{Curve, Curve2};
use scx_num::budget::{Stop, Stopped};
use scx_num::eft::two_prod;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::interval::Ivl;
use scx_num::units::Resolution;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, NurbsCurve};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_planar::{InnerLine, MAX_BEZIER_DEGREE, PlanarError, Region, STRAIGHT_ULPS, Segment};
use scx_ssi::general::Implicit;
use scx_surface::Surface;

/// Asked before each step of a reading, with the step's units: the caller's budget and stop.
pub(crate) type Toll<'t, E> = &'t mut dyn FnMut(usize) -> Result<(), E>;

/// The most points a reading walks on one [`Toll`].
const AT_ONCE: usize = 64;

/// `toll` asked for `units`, [`AT_ONCE`] at a time.
fn in_blocks<E>(units: usize, toll: Toll<'_, E>) -> Result<(), E> {
    for from in (0..units).step_by(AT_ONCE) {
        toll(AT_ONCE.min(units - from))?;
    }
    Ok(())
}

/// `toll` asked for one walk over what `n` stores, its points and knots.
fn stored<const D: usize, E>(n: &NurbsCurve<D>, toll: Toll<'_, E>) -> Result<(), E> {
    in_blocks(n.points().len() + n.knots().len(), toll)
}

/// `read` with nothing asked before its steps.
fn free<T>(read: impl FnOnce(Toll<'_, Infallible>) -> Result<T, Infallible>) -> T {
    match read(&mut |_| Ok(())) {
        Ok(x) => x,
        Err(e) => match e {},
    }
}

/// Face `face`'s loops as plane segments, outer first, one segment a use: `None` when the face
/// is not on a plane, or an edge is other than a line, a circle, an ellipse arc or a parabola's
/// or hyperbola's arc ([`use_segment`]).
pub(crate) fn plane_loops(face: Face<'_>) -> Option<Vec<Vec<Segment>>> {
    one_segment_a_use(plane_use_pieces(face, None)?)
}

/// [`plane_loops`] of a face of a draft: `None` also where a use's end is not in it.
pub(crate) fn draft_plane_loops(face: Face<'_, Drafting<'_>>) -> Option<Vec<Vec<Segment>>> {
    one_segment_a_use(draft_pieces(face)?)
}

/// [`plane_use_pieces`] of a draft's plane face, its use ends read exactly.
fn draft_pieces(face: Face<'_, Drafting<'_>>) -> Option<Vec<Vec<Vec<Segment>>>> {
    let frame = plane_frame(face)?;
    free(|toll| pieces_with(face, frame, Reading::PLAIN, draft_ends, toll))
}

/// What a use's piece is read from: its edge's shape, its end points, whether it is closed and how
/// far a spline's spans may end from each end point.
type Ends<'a> = (&'a EdgeShape, [Point3; 2], bool, [f64; 2]);

/// The ends of a use in a draft, exact.
fn draft_ends<'a>(u: Use<'a, Drafting<'_>>) -> Option<Ends<'a>> {
    let (a, b) = (u.start()?, u.end()?);
    Some((
        u.edge()?.shape()?,
        [a.point(), b.point()],
        a.id() == b.id(),
        [0.0; 2],
    ))
}

/// A draft's plane face's loops as plane segments, outer first, a polynomial NURBS edge as
/// its several Bezier spans, for a region check only.
pub(crate) fn draft_region_loops(face: Face<'_, Drafting<'_>>) -> Option<Vec<Vec<Segment>>> {
    Some(flat(draft_pieces(face)?))
}

/// [`draft_region_loops`] of a finished body's face.
pub(crate) fn plane_region_spans(face: Face<'_>) -> Option<Vec<Vec<Segment>>> {
    Some(flat(plane_use_pieces(face, None)?))
}

/// Each loop's uses' pieces in one list.
fn flat(pieces: Vec<Vec<Vec<Segment>>>) -> Vec<Vec<Segment>> {
    pieces
        .into_iter()
        .map(|lp| lp.into_iter().flatten().collect())
        .collect()
}

/// Each use's pieces as its one segment: `None` where a use has several.
fn one_segment_a_use(pieces: Vec<Vec<Vec<Segment>>>) -> Option<Vec<Vec<Segment>>> {
    pieces
        .into_iter()
        .map(|lp| {
            lp.into_iter()
                .map(|mut p| (p.len() == 1).then(|| p.remove(0)))
                .collect()
        })
        .collect()
}

/// Face `face`'s loops as plane segments, outer first, for a region check only: as
/// [`plane_loops`], but a NURBS edge shown straight ([`straight`]) is read as that line, and a
/// polynomial one of degree at most [`MAX_BEZIER_DEGREE`] or a rational quadratic as its Bezier
/// spans, several segments for the one use, its first and last span ending at the use's
/// vertices where the curve ends within the edge's or that vertex's recorded accuracy of them
/// (a fitted edge the body holds to its accuracy, as a line or an arc is read between its
/// vertices).
///
/// A flat net's face ([`flat_net`]) is read so too, its edges seen along the net's plane's
/// normal: loops that keep apart there keep apart on the net.
pub(crate) fn plane_region_loops(face: Face<'_>, tol: f64) -> Option<Vec<Vec<Segment>>> {
    free(|toll| paid_region_loops(face, tol, toll))
}

/// [`plane_region_loops`], `toll` asked before each loop, each use and each block of a spline's
/// points and spans.
pub(crate) fn paid_region_loops<E>(
    face: Face<'_>,
    tol: f64,
    toll: Toll<'_, E>,
) -> Result<Option<Vec<Vec<Segment>>>, E> {
    let frame = match face.surface() {
        Surface::Plane(pl) => *pl.frame(),
        s => {
            if let Surface::Nurbs(net) = s {
                for block in net.points().points().chunks(AT_ONCE) {
                    toll(block.len())?;
                }
            }
            match flat_net(s, tol) {
                Some(f) => f,
                None => return Ok(None),
            }
        }
    };
    let read = Reading {
        arcs: Some(tol),
        every: true,
    };
    Ok(held_pieces(face, &frame, read, true, toll)?.map(flat))
}

/// Which NURBS edges a reading takes past the polynomial ones of degree at most 3.
#[derive(Clone, Copy)]
struct Reading {
    /// A rational quadratic proved within this of a circle's arc, as that arc.
    arcs: Option<f64>,
    /// Every one a plane segment holds: straight, a polynomial of degree at most
    /// [`MAX_BEZIER_DEGREE`], a conic's spans.
    every: bool,
}

impl Reading {
    /// None past those.
    const PLAIN: Self = Self {
        arcs: None,
        every: false,
    };
}

/// Each use of each loop of plane face `face` as its plane segments: one for a line, a circle
/// or an ellipse arc ([`use_segment`]), two for a whole ellipse, a polynomial NURBS edge's
/// Bezier spans over the edge's interval; with `arcs`, a rational quadratic NURBS edge proved within `arcs` of a circle's
/// arc ([`Curve::as_arc`]) as that arc. `None` when the face is not on a plane or an edge is
/// of another kind.
pub(crate) fn plane_use_pieces(
    face: Face<'_>,
    arcs: Option<f64>,
) -> Option<Vec<Vec<Vec<Segment>>>> {
    let frame = plane_frame(face)?;
    let read = Reading { arcs, every: false };
    free(|toll| held_pieces(face, frame, read, arcs.is_some(), toll))
}

/// The region that `outer` and `holes` bound in the plane of `frame`, whose coordinates they are in, for loops read off
/// a body: a gap of the resolution stays by the rounding of their places in space ([`Region::stands_in`]), wherever the
/// plane's origin lies.
///
/// # Errors
///
/// [`Region::new`]'s.
pub(crate) fn face_region(
    frame: &Frame,
    outer: Vec<Segment>,
    holes: Vec<Vec<Segment>>,
    res: Resolution,
) -> Result<Region, PlanarError> {
    let region = Region::new(outer, holes, res)?;
    region.stands_in(core::slice::from_ref(frame), 0.0)?;
    Ok(region)
}

/// The frame of `face`'s plane, `None` when the face is not on one.
pub(crate) fn plane_frame<S: Stage>(face: Face<'_, S>) -> Option<&Frame> {
    match face.surface() {
        Surface::Plane(pl) => Some(pl.frame()),
        _ => None,
    }
}

/// A frame of the plane a net lies within `tol` of over its whole domain, by its control
/// points ([`Implicit::planar`], weights above zero): its `z` the plane's normal, either way.
/// `None` for any other surface. For checks that a net's loops keep apart, never to put a
/// plane in the net's place.
pub(crate) fn flat_net(s: &Surface, tol: f64) -> Option<Frame> {
    let Surface::Nurbs(net) = s else {
        return None;
    };
    let (origin, z, within) = Implicit::planar(s, &net.domain())?.plane()?;
    (within <= tol).then(|| Frame::toward_first(origin, z, &[Vec3::X, Vec3::Y]))?
}

/// A point of the plane that `f` lies on, or that its net lies within `tol` of, and the plane's
/// unit normal away from the material; `None` for any other face, and for one with material on
/// both sides or none. For reading how a move goes, never to put a plane in the net's place.
///
/// A net's plane is the one square to its normal in the middle of the face, held to every control
/// point ([`net_height`]) of the net over the whole trim. [`flat_net`]'s bound is on the
/// rounding of a net made flat, which one offset far from the origin and run on may pass.
#[must_use]
pub fn flat_face(f: Face<'_>, tol: f64) -> Option<(Point3, Vec3)> {
    let Ok(flat) = flat_face_by(f, tol, |_| Ok::<(), Infallible>(()));
    flat
}

/// [`flat_face`], with `charge` told before each part of the read how much it is: nothing for a plane; for
/// a net 1 for each use of the face and the stored points of its pcurve, what [`Face::uv_box_by`] tells, the
/// net's points once more where the trim runs on past it, and every point that is held to the plane, a few
/// at a time.
///
/// # Errors
///
/// The one `charge` gives, which ends the read: it says nothing of whether the face is flat.
pub(crate) fn flat_face_by<E>(
    f: Face<'_>,
    tol: f64,
    mut charge: impl FnMut(u64) -> Result<(), E>,
) -> Result<Option<(Point3, Vec3)>, E> {
    let solid = |side| f.shell(side).region().is_solid();
    let sign = match (solid(FaceSide::Front), solid(FaceSide::Back)) {
        (false, true) => 1.0,
        (true, false) => -1.0,
        _ => return Ok(None),
    };
    let net = match f.surface() {
        Surface::Plane(p) => {
            return Ok(Some((p.frame().origin(), p.frame().z().as_vec() * sign)));
        }
        Surface::Nurbs(net) => net,
        _ => return Ok(None),
    };
    for u in f.uses() {
        charge(1 + u.geom().stored_points())?;
    }
    let Some(trim) = f.uv_box_by(&mut charge)? else {
        return Ok(None);
    };
    let mid = Point2::new(trim.x_interval().mid(), trim.y_interval().mid());
    let normal = f.surface().normal(mid, [Approach::Above; 2]);
    let Some((n, &[x, y, z])) = normal.zip(net.points().points().first()) else {
        return Ok(None);
    };
    let (o, n) = (Point3::new(x, y, z), n.as_vec());
    let height = net_height(net, trim, o, n, &mut charge)?;
    Ok(height.is_some_and(|h| h <= tol).then_some((o, n * sign)))
}

/// A bound on how far `net` stands from the plane through `o` square to the unit vector `n`, over
/// all of `trim`; `None` where it has none.
///
/// Inside its domain a net lies between its control points, the weights being above zero. A
/// trim that runs past an end is on the end piece continued, which those points do not hold (a
/// level parabola of height 0, 0.9, 0 is 1.35 under its ends half as far again on), so it is read
/// off the points of the net continued over the trim, with the bound on their rounding. Along a
/// period nothing is continued. The points are the homogeneous ones of a rational net, by
/// which it is evaluated.
///
/// `charge` is told of the points before they are read, [`READ_AT_ONCE`] of them at a time, and of the
/// net's own once before it is continued; its error ends the read.
fn net_height<E>(
    net: &NurbsSurface<3>,
    trim: Extent2d,
    o: Point3,
    n: Vec3,
    charge: &mut impl FnMut(u64) -> Result<(), E>,
) -> Result<Option<f64>, E> {
    let own = net.domain();
    let along = |axis, own: Extent1d, trim: Extent1d| match net.period(axis) {
        Some(_) => own,
        None => own.union(trim),
    };
    let over = Extent2d::from_intervals(
        along(ParamAxis::U, own.x_interval(), trim.x_interval()),
        along(ParamAxis::V, own.y_interval(), trim.y_interval()),
    );
    let (longer, off) = if over == own {
        (None, 0.0)
    } else {
        charge(net.points().points().len() as u64)?;
        let Ok((longer, off)) = net.extended_bounded(over) else {
            return Ok(None);
        };
        (Some(longer), off)
    };
    let net = longer.as_ref().unwrap_or(net);
    let points = net.weighted_points().unwrap_or_else(|| net.points());
    let weights = net.weights().map(|w| w.points().iter().copied());
    let mut weights = weights.into_iter().flatten();
    let point = Ivl::from;
    let along = |v: [Ivl; 3]| v[0] * point(n.x) + v[1] * point(n.y) + v[2] * point(n.z);
    // What `off` in each homogeneous coordinate moves a height by, before the weight is divided out.
    let foot = along([o.x, o.y, o.z].map(point)).mag();
    let lengths = point(n.x.abs()) + point(n.y.abs()) + point(n.z.abs());
    let off_height = point(off) * (lengths + point(foot));
    let mut most = 0.0_f64;
    for (i, &[x, y, z]) in points.points().iter().enumerate() {
        if i % READ_AT_ONCE == 0 {
            charge(READ_AT_ONCE.min(points.points().len() - i) as u64)?;
        }
        let w = if net.is_rational() {
            let Some(w) = weights.next() else {
                return Ok(None);
            };
            w
        } else {
            1.0
        };
        // The point over its weight less `o`, times the weight. The product is taken exactly: far
        // from the origin its rounding alone is over the zone.
        let from = |stored: f64, o: f64| {
            let (product, rest) = two_prod(o, w);
            Ivl::difference(stored, product) - point(rest)
        };
        let least = Ivl::difference(w, off);
        if !least.is_positive() {
            return Ok(None);
        }
        let height = along([from(x, o.x), from(y, o.y), from(z, o.z)]).mag();
        let h = ((point(height) + off_height) / least).mag();
        if !h.is_finite() {
            return Ok(None);
        }
        most = most.max(h);
    }
    Ok(Some(most))
}

/// How many of a net's points are read between two charges ([`flat_face_by`]).
const READ_AT_ONCE: usize = 256;

/// [`plane_loops`] for a region check ([`crate::replace::judge_loops`]): each use's ends read
/// to their records as [`plane_region_loops`] reads them, so an arc whose end vertex stands
/// off its circle within that vertex's (or the edge's) record is read on one circle through
/// both its ends ([`Segment::held_on_circle`]; ruling A, 12-12), not by the region's fixed comparison of the
/// two radii, which rounds either way where the end stands just the zone off (a closed
/// crevice's mouth foot, 100 from the origin).
pub(crate) fn plane_held_loops(face: Face<'_>) -> Option<Vec<Vec<Segment>>> {
    let frame = plane_frame(face)?;
    one_segment_a_use(free(|toll| {
        held_pieces(face, frame, Reading::PLAIN, true, toll)
    })?)
}

/// [`plane_use_pieces`], each use's ends read to their records (`held`) or exactly.
fn held_pieces<E>(
    face: Face<'_>,
    fr: &Frame,
    read: Reading,
    held: bool,
    toll: Toll<'_, E>,
) -> Result<Option<Vec<Vec<Vec<Segment>>>>, E> {
    pieces_with(face, fr, read, |u| Some(held_ends(u, held)), toll)
}

/// The ends of a use in a body, read to their records' accuracy (`held`) or exactly.
fn held_ends(u: Use<'_>, held: bool) -> Ends<'_> {
    let (a, b) = (u.start(), u.end());
    let acc = |r: Option<&scx_num::Recorded>| r.map_or(0.0_f64, |r| r.acc.length().mm());
    // Only a region check reads an edge's ends to their accuracy.
    let held = |v: f64| if held { v } else { 0.0 };
    let edge = acc(u.edge().accuracy());
    (
        u.edge().shape(),
        [a.point(), b.point()],
        a.id() == b.id(),
        [
            held(edge.max(acc(a.accuracy()))),
            held(edge.max(acc(b.accuracy()))),
        ],
    )
}

/// [`plane_use_pieces`] at any stage, each use's edge shape, end points, whether it is closed
/// and how far a NURBS edge's spans may end from each end point (moved onto it) read by
/// `ends`; `toll` asked before each loop, use and block of a spline.
fn pieces_with<'a, S: Stage, E>(
    face: Face<'a, S>,
    fr: &Frame,
    read: Reading,
    ends: impl Fn(Use<'a, S>) -> Option<Ends<'a>>,
    toll: Toll<'_, E>,
) -> Result<Option<Vec<Vec<Vec<Segment>>>>, E> {
    let mut loops = Vec::new();
    for lp in face.loops() {
        let Some(uses) = loop_pieces_with(lp, fr, read, &ends, toll)? else {
            return Ok(None);
        };
        loops.push(uses);
    }
    Ok(Some(loops))
}

/// One loop's part of [`plane_use_pieces`], in the plane frame `fr`, `toll` asked before the loop, each
/// use and each block of a spline: for a caller that needs a few of a face's loops.
pub(crate) fn paid_loop_pieces<E>(
    lp: Loop<'_>,
    fr: &Frame,
    toll: Toll<'_, E>,
) -> Result<Option<Vec<Vec<Segment>>>, E> {
    loop_pieces_with(lp, fr, Reading::PLAIN, &|u| Some(held_ends(u, false)), toll)
}

/// [`pieces_with`] of one loop.
fn loop_pieces_with<'a, S: Stage, E>(
    lp: Loop<'a, S>,
    fr: &Frame,
    Reading { arcs, every }: Reading,
    ends: &impl Fn(Use<'a, S>) -> Option<Ends<'a>>,
    toll: Toll<'_, E>,
) -> Result<Option<Vec<Vec<Segment>>>, E> {
    toll(1)?;
    let mut uses = Vec::new();
    for u in lp.uses() {
        toll(1)?;
        let Some((shape, points, closed, allow)) = ends(u) else {
            return Ok(None);
        };
        let EdgeShape::Curve { curve, interval } = shape else {
            return Ok(None);
        };
        let read = match curve {
            Curve::Nurbs(n) => {
                let mut read = None;
                if let Some(tol) = arcs
                    && n.is_rational()
                {
                    stored(n, toll)?;
                    read = curve.as_arc(*interval, tol).and_then(|(circle, _)| {
                        let arc = Curve::Circle(circle);
                        let seg = use_segment(&arc, u.sense(), points, closed, fr)?;
                        Some(vec![seg.held_on_circle(allow[0].max(allow[1]))])
                    });
                }
                if read.is_none() {
                    // (a line, before spans: at a high degree the one reading there is)
                    let line = match arcs {
                        Some(tol) if every && (n.is_rational() || n.degree() > 3) => {
                            straight(n, *interval, fr, tol, toll)?
                        }
                        _ => None,
                    };
                    let spans = match line {
                        Some(line) if u.sense() == Sense::Reversed => Some(vec![line.reversed()]),
                        Some(line) => Some(vec![line]),
                        None => paid_spans(n, *interval, u.sense(), fr, every, toll)?,
                    };
                    read = spans.map(|s| ended(s, points.map(|p| plane_point(fr, p)), allow));
                }
                read
            }
            // A whole ellipse is two arcs (`Segment::Ellipse`): from the use's vertex to
            // the point half its parameter round, and back.
            Curve::Ellipse(_) if closed => {
                let half = curve.point(interval.mid());
                let [s, e] = points;
                let arc = |ends| use_segment(curve, u.sense(), ends, false, fr);
                arc([s, half]).zip(arc([half, e])).map(|(a, b)| vec![a, b])
            }
            // An arc read through its ends where they carry a record (ruling A).
            _ => use_segment(curve, u.sense(), points, closed, fr)
                .map(|seg| vec![seg.held_on_circle(allow[0].max(allow[1]))]),
        };
        let Some(piece) = read else {
            return Ok(None);
        };
        uses.push(piece);
    }
    Ok(Some(uses))
}

/// A spline's `spans`, the first's start and the last's end moved onto the use's ends `[a, b]`
/// within `allow` ([`onto`]).
fn ended(mut spans: Vec<Segment>, [a, b]: [Point2; 2], allow: [f64; 2]) -> Vec<Segment> {
    if let Some(first) = spans.first_mut() {
        onto(first, true, a, allow[0]);
    }
    if let Some(last) = spans.last_mut() {
        onto(last, false, b, allow[1]);
    }
    spans
}

/// `seg`'s start (or end) moved onto `p` where it lies no farther than `allow` from it: a line's
/// or a Bezier span's end point (the span's control polygon's end, so the rest of the span moves
/// by less). Any other kind is left as it is.
fn onto(seg: &mut Segment, at_start: bool, p: Point2, allow: f64) {
    if !matches!(
        seg,
        Segment::Line { .. } | Segment::Cubic { .. } | Segment::Conic { .. } | Segment::Bezier(_)
    ) {
        return;
    }
    let (a, b) = (seg.start(), seg.end());
    let (end, ends) = if at_start { (a, [p, b]) } else { (b, [a, p]) };
    if end.distance(p) <= allow {
        *seg = seg.with_ends(ends);
    }
}

/// A polynomial NURBS edge over `interval` in the plane frame `fr`'s coordinates (an affine
/// image, exact on its control points), read as its Bezier spans in the use's `sense`. `None`
/// for a rational curve or one of degree above 3.
pub fn nurbs_spans(
    n: &NurbsCurve<3>,
    interval: Extent1d,
    sense: Sense,
    fr: &Frame,
) -> Option<Vec<Segment>> {
    free(|toll| paid_spans(n, interval, sense, fr, false, toll))
}

/// NURBS edge `n` over `interval` as the plane line between its ends, `None` where it is not shown
/// to be one: every weight positive and every pole on its chord to rounding ([`STRAIGHT_ULPS`] of
/// its largest coordinate, never more than a thousandth of the body's resolution, the bound a
/// profile's straight spline is read by), running one way ([`Curve::line_within`]). So it holds at
/// any degree. `toll` is asked before each pole.
fn straight<E>(
    n: &Arc<NurbsCurve<3>>,
    interval: Extent1d,
    fr: &Frame,
    tol: f64,
    toll: Toll<'_, E>,
) -> Result<Option<Segment>, E> {
    let mut size = 1.0_f64;
    for block in n.points().chunks(AT_ONCE) {
        toll(block.len())?;
        size = block.iter().flatten().fold(size, |m, x| m.max(x.abs()));
    }
    let bound = (STRAIGHT_ULPS * f64::EPSILON * size).min(tol * 1e-3);
    let curve = Curve::Nurbs(Arc::clone(n));
    let line = curve.line_within_paid(interval, bound, || toll(1))?;
    let at = |t: f64| plane_point(fr, curve.point(t));
    Ok(line.map(|_| Segment::line(at(interval.min()), at(interval.max()))))
}

/// [`nurbs_spans`], with `every` ([`Reading`]) also of a degree up to [`MAX_BEZIER_DEGREE`] and of
/// a rational quadratic, `toll` asked before each block of its points and before each span.
fn paid_spans<E>(
    n: &NurbsCurve<3>,
    interval: Extent1d,
    sense: Sense,
    fr: &Frame,
    every: bool,
    toll: Toll<'_, E>,
) -> Result<Option<Vec<Segment>>, E> {
    if n.is_rational() && !(every && n.degree() == 2) {
        return Ok(None);
    }
    let mut flat: Vec<[f64; 2]> = Vec::with_capacity(n.points().len());
    for block in n.points().chunks(AT_ONCE) {
        toll(block.len())?;
        flat.extend(block.iter().map(|p| {
            let q = plane_point(fr, Point3::new(p[0], p[1], p[2]));
            [q.x, q.y]
        }));
    }
    in_blocks(n.knots().len(), toll)?;
    let weights = n.weights().map(<[f64]>::to_vec);
    let Ok(flat) = NurbsCurve::new(n.knot_vector().clone(), flat, weights) else {
        return Ok(None);
    };
    let Some(mut piece) = cubic_spans(&flat, interval.min(), interval.max(), every, toll)? else {
        return Ok(None);
    };
    if sense == Sense::Reversed {
        piece.reverse();
        for p in &mut piece {
            *p = p.reversed();
        }
    }
    Ok(Some(piece))
}

/// One use of an edge lying in a plane as a plane segment, in the coordinates
/// `((p - o).x, (p - o).y)` of the plane's frame `fr` (origin `o`, axes `x`, `y`): the line,
/// the circle's arc from `ends[0]` to `ends[1]` (the whole circle where the use is `closed`),
/// or the ellipse's arc between them, turning about the frame's `z` by the use's `sense`, or
/// a parabola's or hyperbola's arc between them as its exact conic ([`open_conic_arc`]).
/// `None` for another curve, or a whole ellipse.
pub(crate) fn use_segment(
    curve: &Curve,
    sense: Sense,
    [s, e]: [Point3; 2],
    closed: bool,
    fr: &Frame,
) -> Option<Segment> {
    let at = |p: Point3| plane_point(fr, p);
    let turning = |z: Vec3, own: Sense| {
        if z.dot(fr.z().as_vec()) * own.sign() * sense.sign() > 0.0 {
            Sense::Forward
        } else {
            Sense::Reversed
        }
    };
    match curve {
        Curve::Line(_) => Some(Segment::line(at(s), at(e))),
        Curve::Circle(c) => {
            let sense = turning(c.frame().z().as_vec(), c.sense());
            let centre = at(c.frame().origin());
            // a closed edge's circle starts at its vertex (PF1373)
            if closed {
                Segment::circle_seamed_at(centre, c.radius().mm(), at(s), sense)
            } else {
                Some(Segment::arc(centre, at(s), at(e), sense))
            }
        }
        Curve::Ellipse(c) if !closed => {
            let sense = turning(c.frame().z().as_vec(), c.sense());
            let a = c.semi_x().mm();
            let major = c.frame().x().as_vec() * a;
            let major = Vec2::new(major.dot(fr.x().as_vec()), major.dot(fr.y().as_vec()));
            let centre = at(c.frame().origin());
            Some(Segment::ellipse(
                centre,
                major,
                c.semi_y().mm() / a,
                [at(s), at(e)],
                sense,
            ))
        }
        // A parabola's or a hyperbola's arc as its exact conic segment (PF1918: a flat
        // parallel to a cone's axis meets it in a hyperbola).
        Curve::Parabola(_) | Curve::Hyperbola(_) if !closed => open_conic_arc(curve, [s, e], fr),
        _ => None,
    }
}

/// The arc of parabola or hyperbola `curve` from `s` to `e` (on it, in the use's direction)
/// as the plane's exact conic segment in the frame `fr`: its ends, the point where the end
/// tangents meet, and the middle weight, 1 for a parabola and `cosh` of half the parameter
/// span for a hyperbola (its NURBS form's, `scx_curve::Curve::nurbs_form`). The weight is
/// read from the ends' own `cosh` and `sinh` (`x / a`, `y / b` in the curve's frame) by
/// `cosh(h) = sqrt((1 + cosh(t1 - t0)) / 2)`, so no parameter is solved for. `None` for
/// another kind, ends whose tangents are parallel in the plane, or a weight the segment
/// refuses.
fn open_conic_arc(curve: &Curve, [s, e]: [Point3; 2], fr: &Frame) -> Option<Segment> {
    let local = |f: &Frame, p: Point3| {
        let d = p - f.origin();
        (d.dot(f.x().as_vec()), d.dot(f.y().as_vec()))
    };
    // Each end's tangent (any length, either way) in space, and the middle weight.
    let (ts, te, w) = match curve {
        Curve::Parabola(c) => {
            let (f, sg) = (c.frame(), c.sense().sign());
            // vertex + F t^2 x + 2 F t sg y: the tangent along (t, sg), t = y / (2 F sg)
            let two_f = 2.0 * c.focal().mm();
            let tan = |p: Point3| {
                let (_, y) = local(f, p);
                f.x().as_vec() * (y / (two_f * sg)) + f.y().as_vec() * sg
            };
            (tan(s), tan(e), 1.0)
        }
        Curve::Hyperbola(c) => {
            let (f, sg) = (c.frame(), c.sense().sign());
            let (a, b) = (c.semi_x().mm(), c.semi_y().mm());
            // centre + a cosh t x + b sinh t sg y: the tangent a sinh t x + b cosh t sg y
            let hyp = |p: Point3| {
                let (x, y) = local(f, p);
                (x / a, y / (b * sg))
            };
            let ((c0, s0), (c1, s1)) = (hyp(s), hyp(e));
            let tan = |ch: f64, sh: f64| f.x().as_vec() * (a * sh) + f.y().as_vec() * (b * ch * sg);
            let span = c0 * c1 - s0 * s1;
            (
                tan(c0, s0),
                tan(c1, s1),
                (0.5 * (1.0 + span)).max(1.0).sqrt(),
            )
        }
        _ => return None,
    };
    let flat = |v: Vec3| Vec2::new(v.dot(fr.x().as_vec()), v.dot(fr.y().as_vec()));
    let (p, q) = (plane_point(fr, s), plane_point(fr, e));
    let (u, v) = (flat(ts), flat(te));
    // p + l u = q + m v
    let det = u.x * v.y - u.y * v.x;
    if det.is_nan() || det.abs() <= f64::EPSILON * u.length() * v.length() {
        return None;
    }
    let d = q - p;
    let l = (d.x * v.y - d.y * v.x) / det;
    Segment::conic(p, p + u * l, q, w)
}

/// `p` in the coordinates `((p - o).x, (p - o).y)` of the plane frame `fr`.
pub(crate) fn plane_point(fr: &Frame, p: Point3) -> Point2 {
    let d = p - fr.origin();
    Point2::new(d.dot(fr.x().as_vec()), d.dot(fr.y().as_vec()))
}

/// A plane face's loops where they pass a vertex more than once, as where two walls standing
/// on the face touch along an edge (the pin's #25285): split there into the simple loops they
/// are made of.
#[allow(clippy::struct_field_names)] // `lobes` are the lobes themselves, the struct's own name
pub(crate) struct Lobes {
    /// Each lobe's segments, with whether it starts at such a vertex, the outer loop's first.
    lobes: Vec<Vec<(Segment, Option<VertexId>)>>,
    /// The loop each lobe comes from.
    pub(crate) from: Vec<usize>,
    /// The legs at each such vertex, two a pass, read from the edges' own curves.
    legs: BTreeMap<VertexId, Vec<Leg>>,
    /// The recorded accuracy of each such vertex that has one, in mm.
    accuracy: BTreeMap<VertexId, f64>,
    /// The face's plane.
    pub(crate) frame: Frame,
}

/// An edge as it leaves a vertex where a loop passes more than once, from the edge's own
/// curve: not from its [`use_segment`], whose arc takes its radius from the vertex and so
/// hides how far a moved edge stands off a kept vertex (PF781).
#[derive(Clone, Copy, Debug)]
struct Leg {
    /// The curve's end there.
    at: Point2,
    /// The unit tangent there, into the edge.
    dir: Vec2,
    /// The curvature there, positive turning left of `dir`.
    k: f64,
    /// The edge's length (a line's or a circle's; another curve's chord).
    len: f64,
    /// Whether the leg is its edge's curve (a line's or a circle's), not the circle of the
    /// curve's end jet (an ellipse's or a NURBS curve's), which holds only near the vertex.
    exact: bool,
    /// The face's loop it comes from.
    lp: usize,
}

impl Leg {
    /// The leg of the use of `curve` over `interval` with `sense`, at the use's start or
    /// end: the curve's point, tangent and curvature there (its exact jet; a line's and a
    /// circle's in closed form, an ellipse's and a NURBS curve's at its end from the end's
    /// side), in the coordinates of the plane frame `fr`, of the face's loop `lp`. `None`
    /// where the curve stops there.
    fn of(
        curve: &Curve,
        interval: Extent1d,
        sense: Sense,
        start: bool,
        fr: &Frame,
        lp: usize,
    ) -> Option<Self> {
        let low = start == (sense == Sense::Forward);
        let (t, far, side, out) = if low {
            (interval.min(), interval.max(), Approach::Above, 1.0)
        } else {
            (interval.max(), interval.min(), Approach::Below, -1.0)
        };
        let j = curve.jet::<2>(t, side);
        let flat = |v: Vec3| Vec2::new(v.dot(fr.x().as_vec()), v.dot(fr.y().as_vec()));
        let (d1, d2) = (flat(j.d[0]) * out, flat(j.d[1]));
        let speed = d1.length();
        if !(speed > 0.0 && speed.is_finite()) {
            return None;
        }
        let at = plane_point(fr, j.point);
        let exact = matches!(curve, Curve::Line(_) | Curve::Circle(_));
        let len = if exact {
            // Of constant speed.
            speed * interval.length()
        } else {
            at.distance(plane_point(fr, curve.point(far)))
        };
        Some(Self {
            at,
            dir: d1 * (1.0 / speed),
            k: (d1.x * d2.y - d1.y * d2.x) / (speed * speed * speed),
            len,
            exact,
            lp,
        })
    }

    /// Where the leg's circle (or line) lies: its centre and radius, `None` for a line. A
    /// circle whose centre's rounding reaches `zone` is taken for its line, which stays
    /// within that rounding of it along any leg the centre's coordinates can hold.
    fn circle(&self, zone: f64) -> Option<(Point2, f64)> {
        let r = 1.0 / self.k.abs();
        (r.is_finite() && r * f64::EPSILON < zone).then(|| {
            let left = Vec2::new(-self.dir.y, self.dir.x);
            (self.at + left * (self.k.signum() * r), r)
        })
    }

    /// How far along the leg `q` (a point of its circle or line) lies, going into the edge.
    fn along(&self, q: Point2, zone: f64) -> f64 {
        match self.circle(zone) {
            None => (q - self.at).dot(self.dir),
            Some((c, r)) => {
                let (p0, q0) = (self.at - c, q - c);
                let turn = fmath::atan2(p0.x * q0.y - p0.y * q0.x, p0.dot(q0));
                (turn * self.k.signum()).rem_euclid(TAU) * r
            }
        }
    }

    /// Whether `q` lies on the leg: within its edge, or within the zone of its vertex (a
    /// crossing at the vertex, which a move may have taken the vertex to).
    fn holds(&self, q: Point2, zone: f64) -> bool {
        let s = self.along(q, zone);
        let round = self.circle(zone).map_or(f64::INFINITY, |(_, r)| TAU * r);
        q.distance(self.at) <= zone || (s > 0.0 && s <= self.len) || s >= round - zone
    }
}

/// Where the circles (or lines) of legs `a` and `b` cross twice, with the depth of the thinner
/// lens between them: `None` where they cross at most once (two lines, or circles apart or
/// one inside the other). A circle and a line `d` from its centre make a lens `r - d` deep;
/// two circles `D` apart one `min(r1 + r2 - D, D - |r1 - r2|)` deep. Each square root is
/// taken of a product of those depths, with no cancellation.
fn lens(a: &Leg, b: &Leg, zone: f64) -> Option<(f64, [Point2; 2])> {
    match (a.circle(zone), b.circle(zone)) {
        (None, None) => None,
        (Some(c), None) => line_lens(c, b),
        (None, Some(c)) => line_lens(c, a),
        (Some((c1, r1)), Some((c2, r2))) => {
            let d = c2 - c1;
            let dd = d.length();
            let (outer, inner) = (r1 + r2 - dd, dd - (r1 - r2).abs());
            if !(outer > 0.0 && inner > 0.0 && dd > 0.0) {
                return None;
            }
            let u = d * (1.0 / dd);
            // `a` along `u` from `c1` to the chord: `r1 - a` and `r1 + a` as products.
            let below = outer * (r2 - r1 + dd) / (2.0 * dd);
            let above = (r1 - r2 + dd) * (dd + r1 + r2) / (2.0 * dd);
            let h = (below * above).sqrt();
            let m = c1 + u * (r1 - below);
            let n = Vec2::new(-u.y, u.x) * h;
            Some((outer.min(inner), [m + n, m - n]))
        }
    }
}

/// [`lens`] of a circle and a leg's line.
fn line_lens((c, r): (Point2, f64), l: &Leg) -> Option<(f64, [Point2; 2])> {
    let off = c - l.at;
    let along = off.dot(l.dir);
    let d = (off.x * l.dir.y - off.y * l.dir.x).abs();
    let depth = r - d;
    if depth.is_nan() || depth <= 0.0 {
        return None;
    }
    let h = (depth * (r + d)).sqrt();
    let foot = l.at + l.dir * along;
    Some((depth, [foot + l.dir * h, foot - l.dir * h]))
}

impl Lobes {
    /// The lobes of `face`, whose loops `loops` are [`plane_loops`]'s (one segment a use):
    /// `None` when its loops pass every vertex once.
    pub(crate) fn of(face: Face<'_>, loops: &[Vec<Segment>]) -> Option<Self> {
        let starts: Vec<Vec<VertexId>> = face
            .loops()
            .map(|lp| lp.uses().map(|u| u.start().id()).collect())
            .collect();
        let edges: Vec<Vec<EdgeId>> = face
            .loops()
            .map(|lp| lp.uses().map(|u| u.edge().id()).collect())
            .collect();
        let mut seen = BTreeSet::new();
        let shared: BTreeSet<VertexId> = starts
            .iter()
            .flatten()
            .copied()
            .filter(|&v| !seen.insert(v))
            .collect();
        if shared.is_empty() {
            return None;
        }
        let Surface::Plane(pl) = face.surface() else {
            return None;
        };
        let place: BTreeMap<VertexId, Point3> = face
            .uses()
            .map(|u| (u.start().id(), u.start().point()))
            .collect();
        let accuracy: BTreeMap<VertexId, f64> = face
            .uses()
            .filter(|u| shared.contains(&u.start().id()))
            .filter_map(|u| Some((u.start().id(), u.start().accuracy()?.acc.length().mm())))
            .collect();
        let fr = pl.frame();
        let mut legs: BTreeMap<VertexId, Vec<Leg>> = BTreeMap::new();
        for (k, lp) in face.loops().enumerate() {
            let uses: Vec<_> = lp.uses().collect();
            let leg = |u: &Use<'_>, start: bool| match u.edge().shape() {
                EdgeShape::Curve { curve, interval } => {
                    Leg::of(curve, *interval, u.sense(), start, fr, k)
                }
                EdgeShape::Collapsed => None,
            };
            for (i, u) in uses.iter().enumerate() {
                let v = u.start().id();
                let before = uses.get((i + uses.len() - 1) % uses.len());
                if shared.contains(&v)
                    && let Some(back) = before.and_then(|b| leg(b, false))
                    && let Some(on) = leg(u, true)
                {
                    legs.entry(v).or_default().extend([back, on]);
                }
            }
        }
        // A whole circle through a shared vertex is the arc from there round to there.
        let opened = |s: Segment, v: VertexId| match (s, place.get(&v)) {
            (Segment::Circle { centre, sense, .. }, Some(&p)) if shared.contains(&v) => {
                let d = p - fr.origin();
                let at = Point2::new(d.dot(fr.x().as_vec()), d.dot(fr.y().as_vec()));
                Segment::arc(centre, at, at, sense)
            }
            _ => s,
        };
        let mut lobes = Vec::new();
        let mut from = Vec::new();
        for (i, ((segs, vs), es)) in loops.iter().zip(&starts).zip(&edges).enumerate() {
            // The walk so far; a vertex met again closes the lobe walked since.
            let mut walk: Vec<(Segment, VertexId, EdgeId)> = Vec::new();
            let mut close = |lobe: Vec<(Segment, VertexId, EdgeId)>| {
                // A lobe that runs along each of its edges both ways is a slit into the face
                // (a wall touching it along a line its loop runs down and back, PF3021): it
                // bounds nothing, so the face's region is that of its other lobes.
                let slit = lobe
                    .iter()
                    .all(|&(_, _, e)| lobe.iter().filter(|&&(_, _, d)| d == e).count() == 2);
                if !lobe.is_empty() && !slit {
                    let at = |v: VertexId| shared.contains(&v).then_some(v);
                    lobes.push(lobe.into_iter().map(|(s, v, _)| (s, at(v))).collect());
                    from.push(i);
                }
            };
            for ((&s, &v), &e) in segs.iter().zip(vs).zip(es) {
                if let Some(k) = walk.iter().position(|&(_, w, _)| w == v) {
                    close(walk.split_off(k));
                }
                walk.push((opened(s, v), v, e));
            }
            close(walk);
        }
        // The outer loop's widest lobe is the face's outer one.
        let width = |l: &Vec<(Segment, Option<VertexId>)>| {
            let b = l.iter().map(|(s, _)| seg_box(s, 0.0));
            let b = b.reduce(|a, q| {
                [
                    a[0].min(q[0]),
                    a[1].max(q[1]),
                    a[2].min(q[2]),
                    a[3].max(q[3]),
                ]
            });
            b.map_or(0.0, |b| (b[1] - b[0]).max(b[3] - b[2]))
        };
        let outer = (0..lobes.len())
            .filter(|&k| from.get(k) == Some(&0))
            .max_by(|&a, &b| {
                let w = |k: usize| lobes.get(k).map_or(0.0, width);
                w(a).total_cmp(&w(b)).then(b.cmp(&a))
            })?;
        lobes.swap(0, outer);
        from.swap(0, outer);
        Some(Self {
            lobes,
            from,
            legs,
            accuracy,
            frame: *fr,
        })
    }

    /// Where the edges at a shared vertex cross there: two of the legs there ([`Leg`], each
    /// pass's two edges' own curves) cross at points more than the zone apart (one of them
    /// may be the vertex), each on both legs, in a lens deeper than the `zone`. A lens that
    /// thin is one the cut ([`Self::cut`]) cannot tell from a touch: its sides stay within a
    /// few zones of each other, so the cut grows past its far end. A lens within the zone
    /// is a double root within the rounding, a touch, and is left to the cut; so is one within
    /// the vertex's recorded accuracy, where the walls are held to touch only within it (a
    /// boolean's touch of walls a hair into each other, the pin's #24992). A leg read
    /// from an end jet holds only near the vertex: its lens counts up to `spread` deep, the
    /// cut's reach. `Some(true)` where every leg that crosses comes from one loop (a loop
    /// crossing itself), `Some(false)` where they come from two, `None` where none cross.
    pub(crate) fn legs_cross(&self, zone: f64, spread: f64) -> Option<bool> {
        self.legs.iter().find_map(|(v, legs)| {
            let within = self.accuracy.get(v).map_or(zone, |&a| a.max(zone));
            // The crossings found, each once (the vertex is on every pair of legs), with the
            // loops of their legs.
            let mut crossings: Vec<(Point2, [usize; 2])> = Vec::new();
            for (i, la) in legs.iter().enumerate() {
                for lb in legs.iter().skip(i + 1) {
                    let Some((depth, qs)) = lens(la, lb, zone) else {
                        continue;
                    };
                    if depth <= within || (!(la.exact && lb.exact) && depth > spread) {
                        continue;
                    }
                    for q in qs {
                        if la.holds(q, zone)
                            && lb.holds(q, zone)
                            && crossings.iter().all(|(p, _)| p.distance(q) > zone)
                        {
                            crossings.push((q, [la.lp, lb.lp]));
                        }
                    }
                }
            }
            let first = crossings.first().map(|c| c.1[0]);
            (crossings.len() >= 2).then(|| {
                crossings
                    .iter()
                    .all(|c| c.1.iter().all(|&l| Some(l) == first))
            })
        })
    }

    /// The lobes with each corner at a shared vertex cut off by the chord between the points
    /// `s` along its two segments, and the most, over those vertices, that the nearest cut
    /// ends of two corners there stand apart. `None` where a segment is not longer than four
    /// such cuts.
    pub(crate) fn cut(&self, s: f64) -> Option<(Vec<Vec<Segment>>, f64)> {
        let mut ends: BTreeMap<VertexId, Vec<[Point2; 2]>> = BTreeMap::new();
        let mut out = Vec::new();
        for lobe in &self.lobes {
            let lobe = whole_arcs(lobe);
            let n = lobe.len();
            let mut segs = Vec::new();
            for (i, &(seg, at)) in lobe.iter().enumerate() {
                let next = lobe.get((i + 1) % n).and_then(|l| l.1);
                segs.push(shortened(&seg, at.is_some(), next.is_some(), s)?);
            }
            let mut closed = Vec::new();
            for (i, &(_, at)) in lobe.iter().enumerate() {
                let (before, seg) = (segs.get((i + n - 1) % n)?, *segs.get(i)?);
                if let Some(v) = at {
                    let chord = [before.end(), seg.start()];
                    closed.push(Segment::line(chord[0], chord[1]));
                    ends.entry(v).or_default().push(chord);
                }
                closed.push(seg);
            }
            out.push(closed);
        }
        let nearest = |corners: &Vec<[Point2; 2]>| {
            let mut near = f64::INFINITY;
            for (i, a) in corners.iter().enumerate() {
                for b in corners.iter().skip(i + 1) {
                    for (p, q) in a.iter().flat_map(|p| b.iter().map(move |q| (p, q))) {
                        near = near.min(p.distance(*q));
                    }
                }
            }
            near
        };
        let apart = ends.values().map(nearest).fold(0.0, f64::max);
        Some((out, apart))
    }
}

/// `lobe` with the arcs of one circle or one ellipse that run on through a vertex no other
/// corner shares read as one: a hole's seam just beside the shared vertex leaves a piece shorter
/// than the cut. An ellipse once round, which one segment does not hold, is two halves.
fn whole_arcs(lobe: &[(Segment, Option<VertexId>)]) -> Vec<(Segment, Option<VertexId>)> {
    let mut out: Vec<(Segment, Option<VertexId>)> = Vec::with_capacity(lobe.len());
    let first = lobe.iter().position(|l| l.1.is_some()).unwrap_or(0);
    let (before, from) = lobe.split_at(first);
    for &(seg, at) in from.iter().chain(before) {
        if at.is_none()
            && let Some((last, _)) = out.last_mut()
            && let Some(one) = run_on(last, &seg)
        {
            *last = one;
        } else {
            out.push((seg, at));
        }
    }
    let halves = |(seg, at): (Segment, Option<VertexId>)| match seg {
        Segment::Ellipse {
            centre,
            major,
            ratio,
            start,
            end,
            sense,
        } if start == end => {
            let far = centre + (centre - start);
            let half = |a, b| Segment::ellipse(centre, major, ratio, [a, b], sense);
            vec![(half(start, far), at), (half(far, end), None)]
        }
        _ => vec![(seg, at)],
    };
    out.into_iter().flat_map(halves).collect()
}

/// `a` and `b` as one segment, where they are arcs of one circle or one ellipse run the same way.
fn run_on(a: &Segment, b: &Segment) -> Option<Segment> {
    match (*a, *b) {
        (
            Segment::Arc {
                centre,
                start,
                sense,
                ..
            },
            Segment::Arc {
                centre: c,
                end,
                sense: s,
                ..
            },
        ) if c == centre && s == sense => Some(Segment::arc(centre, start, end, sense)),
        (
            Segment::Ellipse {
                centre,
                major,
                ratio,
                start,
                sense,
                ..
            },
            Segment::Ellipse {
                centre: c,
                major: m,
                ratio: r,
                end,
                sense: s,
                ..
            },
        ) if c == centre && m == major && r.to_bits() == ratio.to_bits() && s == sense => {
            Some(Segment::ellipse(centre, major, ratio, [start, end], sense))
        }
        _ => None,
    }
}

/// How far a place in the coordinates of `fr` may stand off along a direction there by rounding.
///
/// A place is stored in space to half an ulp of each coordinate, and its plane coordinates are
/// sums of three products of the difference from the frame's origin, each step rounded once more:
/// under four `EPSILON` of what each space coordinate is summed from. Only the coordinates the
/// direction runs along count, by how much it runs along them.
pub(crate) fn place_error(fr: &Frame) -> impl Fn(Point2, Vec2) -> f64 {
    let (o, x, y) = (fr.origin(), fr.x().as_vec(), fr.y().as_vec());
    move |p, n| {
        let across = x * n.x + y * n.y;
        let size = |o: f64, x: f64, y: f64| o.abs() + (x * p.x).abs() + (y * p.y).abs();
        4.0 * f64::EPSILON
            * (across.x.abs() * size(o.x, x.x, y.x)
                + across.y.abs() * size(o.y, x.y, y.y)
                + across.z.abs() * size(o.z, x.z, y.z))
    }
}

/// `seg` less the length `s` at its start and its end, where asked: `None` where it is not
/// longer than four such lengths, or is neither a line nor of a circle or an ellipse. An arc
/// with equal ends is a whole circle started there; an ellipse arc is cut by its parameter.
fn shortened(seg: &Segment, start: bool, end: bool, s: f64) -> Option<Segment> {
    if !(start || end) {
        return Some(*seg);
    }
    let turn = |c: Point2, p: Point2, a: f64| {
        let (sin, cos) = fmath::sin_cos(a);
        let d = p - c;
        c + Vec2::new(cos * d.x - sin * d.y, sin * d.x + cos * d.y)
    };
    match *seg {
        Segment::Line { start: a, end: b } => {
            let l = a.distance(b);
            let step = (b - a) * (s / l);
            (l > 4.0 * s).then(|| {
                Segment::line(
                    if start { a + step } else { a },
                    if end { b - step } else { b },
                )
            })
        }
        Segment::Arc {
            centre,
            start: a,
            end: b,
            sense,
        } => {
            let r = centre.distance(a);
            let (da, db) = (a - centre, b - centre);
            let sweep =
                sense.sign() * fmath::atan2(da.x * db.y - da.y * db.x, da.x * db.x + da.y * db.y);
            // A whole turn where the ends are one point (a circle started at its vertex).
            let sweep = if a == b { TAU } else { sweep.rem_euclid(TAU) };
            let by = sense.sign() * s / r;
            (sweep * r > 4.0 * s).then(|| {
                Segment::arc(
                    centre,
                    if start { turn(centre, a, by) } else { a },
                    if end { turn(centre, b, -by) } else { b },
                    sense,
                )
            })
        }
        Segment::Ellipse {
            centre,
            major,
            ratio,
            sense,
            ..
        } => {
            // Cut by the parameter: `s` over the speed `|d/dφ|` at each end, a step along the
            // ellipse within a small fraction of `s` of the length `s` while `s` is small
            // against its curvature radius; the cut ends lie on the ellipse.
            let (p0, sweep) = seg.ellipse_angles()?;
            let minor = Vec2::new(-major.y, major.x) * ratio;
            let at = |phi: f64| {
                let (sin, cos) = fmath::sin_cos(phi);
                (
                    centre + major * cos + minor * sin,
                    (minor * cos - major * sin).length(),
                )
            };
            let p1 = p0 + sweep;
            let shortest = major.length().min(minor.length());
            let dir = sweep.signum();
            let (_, v0) = at(p0);
            let (_, v1) = at(p1);
            let a = if start { p0 + dir * s / v0 } else { p0 };
            let b = if end { p1 - dir * s / v1 } else { p1 };
            (sweep.abs() * shortest > 4.0 * s && v0 > 0.0 && v1 > 0.0).then(|| Segment::Ellipse {
                centre,
                major,
                ratio,
                start: at(a).0,
                end: at(b).0,
                sense,
            })
        }
        _ => None,
    }
}

/// A curved face's loops in its uv, outer first, when every pcurve is straight there or a
/// traced (polynomial NURBS) curve of degree at most 3, and each loop closes in uv within
/// `tol` (it crosses no seam). A traced pcurve is read as its Bezier spans, each a cubic,
/// over the use's interval. A pole's point use adds nothing. `None` for any other face: it
/// is not checked (research 78 `LO8n`; task `CO29b`).
///
/// A line of four fins the body touches itself along, which a loop runs down and straight
/// back up (a hole's wall pinched to a line on the face, row PF8251), bounds nothing, as a
/// lobe of such edges on a plane face ([`Lobes::of`]) does not: it is taken out of its loop
/// ([`fold_lines`]) and given beside the loops, to be held against them whole
/// ([`scx_planar::Region::holds_lines`]).
pub(crate) fn uv_loops(face: Face<'_>, tol: f64) -> Option<UvLoops> {
    let mut walks = Vec::new();
    for (lp, pieces) in face.loops().zip(free(|toll| uv_use_pieces(face, toll))?) {
        walks.push(
            lp.uses()
                .zip(pieces)
                .map(|(u, piece)| {
                    let e = u.edge();
                    Walked {
                        edge: e.id(),
                        shared: e.uses().any(|w| w.face().id() != face.id()),
                        ends: [u.start().id(), u.end().id()],
                        piece,
                    }
                })
                .collect(),
        );
    }
    let far = face
        .uses()
        .map(|u| u.start().point().to_array())
        .fold(TAU, |far, [x, y, z]| {
            far.max(fmath::hypot(fmath::hypot(x, y), z))
        });
    Some(UvLoops {
        far,
        ..fold_lines(walks, tol)?
    })
}

/// A curved face's loops in its uv, and the lines they ran down and back ([`uv_loops`]).
#[derive(Debug)]
pub(crate) struct UvLoops {
    pub(crate) loops: Vec<Vec<Segment>>,
    pub(crate) lines: Vec<InnerLine>,
    /// Whether a loop keeps a line it runs down and back, as it does not close without it: no
    /// region.
    pub(crate) kept: bool,
    /// How far out the face stands, and no less than a turn: the uv is no more rounded than that, wherever its own
    /// origin lies.
    pub(crate) far: f64,
}

impl UvLoops {
    /// The region the loops bound in the uv, the first of them the outer; the lines are not looked at. `None` where
    /// there is no loop.
    pub(crate) fn region(
        loops: Vec<Vec<Segment>>,
        far: f64,
        res: Resolution,
    ) -> Option<Result<Region, PlanarError>> {
        let mut loops = loops.into_iter();
        let region = Region::new(loops.next()?, loops.collect(), res);
        Some(region.and_then(|region| {
            region.stands_within(far)?;
            Ok(region)
        }))
    }
}

/// One use of a loop as [`fold_lines`] walks it: its edge, whether another face uses that
/// edge too, its first and last vertex and its uv segments.
#[derive(Debug, Clone)]
struct Walked {
    edge: EdgeId,
    shared: bool,
    ends: [VertexId; 2],
    piece: Vec<Segment>,
}

/// The loops `walks` without the lines run down and straight back up in one place of the uv,
/// wherever a loop starts, and those lines. Only a line of an edge another face uses too is
/// taken out: one the face alone uses is a cut into it. A loop that would not close without
/// its lines, or be no loop, keeps them ([`UvLoops::kept`]), for the caller to refuse. `None` where a loop
/// as given does not close ([`uv_loops`]).
fn fold_lines(walks: Vec<Vec<Walked>>, tol: f64) -> Option<UvLoops> {
    let mut found: Vec<([VertexId; 2], [Point2; 2], f64)> = Vec::new();
    let mut on_loop = BTreeSet::new();
    let mut loops = Vec::new();
    let mut kept = false;
    let line = |down: &Walked, up: &Walked| {
        (down.shared && down.edge == up.edge)
            .then(|| there_and_back(&down.piece, &up.piece, tol))
            .flatten()
            .map(|(at, spread)| (down.ends, at, spread))
    };
    let closed = |segs: &[Segment]| segs.len() >= 2 && closes(segs, tol);
    for uses in walks {
        let whole: Vec<Segment> = uses.iter().flat_map(|w| w.piece.iter().copied()).collect();
        if !closed(&whole) {
            return None;
        }
        let joints: Vec<VertexId> = uses.iter().flat_map(|w| w.ends).collect();
        let before = found.len();
        let mut walk: Vec<Walked> = Vec::new();
        for u in uses {
            if let Some(l) = walk.last().and_then(|down| line(down, &u)) {
                walk.pop();
                found.push(l);
            } else {
                walk.push(u);
            }
        }
        // The loop may start at the line's far end.
        while let [up, .., down] = walk.as_slice()
            && let Some(l) = line(down, up)
        {
            found.push(l);
            walk.pop();
            walk.remove(0);
        }
        let left: Vec<VertexId> = walk.iter().flat_map(|w| w.ends).collect();
        let segs: Vec<Segment> = walk.into_iter().flat_map(|w| w.piece).collect();
        if closed(&segs) {
            on_loop.extend(left);
            loops.push(segs);
        } else {
            kept = true;
            found.truncate(before);
            on_loop.extend(joints);
            loops.push(whole);
        }
    }
    let lines = found
        .into_iter()
        .map(|(names, ends, spread)| InnerLine {
            ends,
            names: names.map(VertexId::raw),
            on_loop: names.map(|v| on_loop.contains(&v)),
            spread,
        })
        .collect();
    Some(UvLoops {
        loops,
        lines,
        kept,
        far: f64::INFINITY,
    })
}

/// The ends of a line run `down` and back `up`, as `down` has them, the one it leaves its loop
/// at first, and how far `up`'s lie from them ([`InnerLine::spread`]). `None` where the two are
/// not one straight line each or are apart (a seam's two sides, a period from each other).
fn there_and_back(down: &[Segment], up: &[Segment], tol: f64) -> Option<([Point2; 2], f64)> {
    let (&[Segment::Line { start, end }], &[Segment::Line { start: b, end: a }]) = (down, up)
    else {
        return None;
    };
    let spread = start.distance(a).max(end.distance(b));
    (spread <= tol).then_some(([start, end], spread))
}

/// Whether each segment of `segs` ends within `tol` of where the next (the first, after the
/// last) starts.
fn closes(segs: &[Segment], tol: f64) -> bool {
    let next = segs.iter().cycle().skip(1);
    segs.iter()
        .zip(next)
        .all(|(a, b)| a.end().distance(b.start()) <= tol)
}

/// Each use of each loop of curved face `face` as its uv segments, in the use's direction
/// ([`uv_loops`]' reading: a straight pcurve as a line, a traced one as its Bezier spans); a
/// pole's point use as none. `None` where a pcurve is of another kind. `toll` is
/// asked before each loop and use, and for a spline as in [`cubic_spans`].
fn uv_use_pieces<E>(
    face: Face<'_>,
    toll: Toll<'_, E>,
) -> Result<Option<Vec<Vec<Vec<Segment>>>>, E> {
    let mut loops = Vec::new();
    for lp in face.loops() {
        toll(1)?;
        let mut uses = Vec::new();
        for u in lp.uses() {
            toll(1)?;
            let mut piece: Vec<Segment> = match u.geom() {
                UseGeom::Pcurve {
                    curve: c @ (Curve2::Line(_) | Curve2::AngleLine(_)),
                    interval,
                } => vec![Segment::line(
                    c.point(interval.min()),
                    c.point(interval.max()),
                )],
                UseGeom::Pcurve {
                    curve: Curve2::Nurbs(n),
                    interval,
                } => match cubic_spans(n, interval.min(), interval.max(), false, toll)? {
                    Some(spans) => spans,
                    None => return Ok(None),
                },
                UseGeom::Point(_) => Vec::new(),
                UseGeom::Pcurve { .. } => return Ok(None),
            };
            if u.sense() == Sense::Reversed {
                piece.reverse();
                for s in &mut piece {
                    *s = s.reversed();
                }
            }
            uses.push(piece);
        }
        loops.push(uses);
    }
    Ok(Some(loops))
}

/// Each use of each loop of `face` as segments in the face's own plane: its plane's frame
/// for a face on a plane ([`plane_region_loops`]' reading, fitted edges to `tol`), its uv
/// otherwise ([`uv_loops`]' reading). Loops and uses in the record's order. `None` where a
/// use is not read so. `toll` is asked before each loop and use, and for a spline's points, knots
/// and spans.
pub(crate) fn use_pieces<E>(
    face: Face<'_>,
    tol: f64,
    toll: Toll<'_, E>,
) -> Result<Option<Vec<Vec<Vec<Segment>>>>, E> {
    let read = Reading {
        arcs: Some(tol),
        every: false,
    };
    match face.surface() {
        Surface::Plane(pl) => held_pieces(face, pl.frame(), read, true, toll),
        _ => uv_use_pieces(face, toll),
    }
}

/// How a closed chain turns in its face's plane or uv ([`chain_turning`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Turning {
    /// Counter-clockwise: its signed area proved positive.
    Left,
    /// Clockwise: proved negative.
    Right,
    /// Read, but the bound on its signed area does not decide it.
    Undecided,
}

/// The turning of the closed chain `pieces` (uses' segments in order) in its face's plane or
/// uv ([`use_pieces`]), from its signed area with its bound
/// ([`scx_planar::loop_orientation`]); `None` where it does not close within `tol` (not
/// read). `toll` is asked for the segments before they are read, however many one use has.
pub(crate) fn chain_turning<E>(
    pieces: &[&Vec<Segment>],
    tol: f64,
    toll: Toll<'_, E>,
) -> Result<Option<Turning>, E> {
    let mut segs: Vec<Segment> = Vec::new();
    for piece in pieces {
        for block in piece.chunks(AT_ONCE) {
            toll(block.len())?;
            segs.extend_from_slice(block);
        }
    }
    if segs.is_empty() || !closes(&segs, tol) {
        return Ok(None);
    }
    Ok(Some(match scx_planar::loop_orientation(&segs) {
        Some(true) => Turning::Left,
        Some(false) => Turning::Right,
        None => Turning::Undecided,
    }))
}

/// The Bezier spans of the polynomial curve `n` of degree 1 to 3 over `[a, b]`, each a cubic
/// (a line for degree 1): `None` for a rational, unclamped or higher-degree curve. With `every`
/// ([`Reading`]) also one of degree up to [`MAX_BEZIER_DEGREE`], each span a [`Segment::Bezier`],
/// and a rational quadratic, each a conic's arc. `toll` is asked for the points and knots stored
/// before each walk over them (a cut to `[a, b]`, the raising), before each inner knot raised for the
/// points about it, and before each span.
fn cubic_spans<E>(
    n: &NurbsCurve<2>,
    a: f64,
    b: f64,
    every: bool,
    toll: Toll<'_, E>,
) -> Result<Option<Vec<Segment>>, E> {
    let p = n.degree();
    let most = if every { MAX_BEZIER_DEGREE } else { 3 };
    if !(1..=most).contains(&p) || n.is_rational() && !(every && p == 2) {
        return Ok(None);
    }
    let clamped = |k: &[f64]| {
        let (Some(&lo), Some(&hi)) = (k.first(), k.last()) else {
            return false;
        };
        k.len() > 2 * p + 1
            && k.iter().take(p + 1).all(|&t| t == lo)
            && k.iter().rev().take(p + 1).all(|&t| t == hi)
    };
    if !clamped(n.knots()) {
        return Ok(None);
    }
    let d = n.domain();
    let eps = 1e-12 * (d.max() - d.min()).abs().max(1.0);
    let mut c = std::borrow::Cow::Borrowed(n);
    if a > d.min() + eps {
        stored(&c, toll)?;
        match c.split(a) {
            Ok((_, right)) => c = std::borrow::Cow::Owned(right),
            Err(_) => return Ok(None),
        }
    }
    if b < c.domain().max() - eps {
        stored(&c, toll)?;
        match c.split(b) {
            Ok((left, _)) => c = std::borrow::Cow::Owned(left),
            Err(_) => return Ok(None),
        }
    }
    // Every inner knot raised to the degree, in one pass: the points then fall into spans of p + 1.
    let raising = &mut |units| in_blocks(units, toll);
    let Some(runs) = scx_nurbs::bezier::bezier_spans_paid(&c, raising)? else {
        return Ok(None);
    };
    // With no knot raised the points are the curve's own; else each is made from its weighted one.
    let own = (runs.len() * p + 1 == c.points().len()).then(|| c.points());
    let mut out = Vec::with_capacity(runs.len());
    for (i, run) in runs.iter().enumerate() {
        toll(1)?;
        let at = |j: usize| -> Option<Point2> {
            let &(q, w) = run.get(j)?;
            let [x, y] = match own {
                Some(own) => *own.get(i * p + j)?,
                None => q.map(|x| x / w),
            };
            Some(Point2::new(x, y))
        };
        let Some(points) = (0..=p).map(at).collect::<Option<Vec<Point2>>>() else {
            return Ok(None);
        };
        let span = match (points.as_slice(), run.as_slice()) {
            (&[s, m, e], &[(_, w0), (_, w1), (_, w2)]) if n.is_rational() => {
                Segment::conic(s, m, e, w1 / (w0 * w2).sqrt())
            }
            (&[s, e], _) => Some(Segment::line(s, e)),
            (&[s, m, e], _) => {
                let (c1, c2) = (s + (m - s) * (2.0 / 3.0), e + (m - e) * (2.0 / 3.0));
                Some(Segment::cubic(s, c1, c2, e))
            }
            (&[s, c1, c2, e], _) => Some(Segment::cubic(s, c1, c2, e)),
            (all, _) => Segment::bezier(all),
        };
        let Some(span) = span else {
            return Ok(None);
        };
        out.push(span);
    }
    Ok(Some(out))
}

/// Points whose hull holds segment `seg`, in its order from start to end: a line's, a
/// cubic's, a hyperbola arc's and a Bézier's control points; an arc's ends with, for each piece of at most a quarter turn, the
/// meeting of its end tangents and its end (each piece lies in that triangle). `None` for
/// any other kind.
fn hull(seg: &Segment) -> Option<Vec<Point2>> {
    match *seg {
        Segment::Line { start, end } => Some(vec![start, end]),
        Segment::Cubic { start, c1, c2, end } => Some(vec![start, c1, c2, end]),
        // a hyperbola arc's weight is positive, so it lies in its control triangle
        Segment::Conic {
            start, apex, end, ..
        } => Some(vec![start, apex, end]),
        Segment::Bezier(b) => Some(b.controls().to_vec()),
        Segment::Arc {
            centre,
            start,
            end,
            sense,
        } => {
            let r = start.distance(centre);
            let a0 = fmath::atan2(start.y - centre.y, start.x - centre.x);
            let a1 = fmath::atan2(end.y - centre.y, end.x - centre.x);
            let sign = sense.sign();
            let sweep = (sign * (a1 - a0)).rem_euclid(TAU);
            if !r.is_finite() || sweep <= 0.0 {
                return None;
            }
            let pieces: u32 = if sweep <= FRAC_PI_2 {
                1
            } else if sweep <= PI {
                2
            } else if sweep <= 3.0 * FRAC_PI_2 {
                3
            } else {
                4
            };
            let step = sweep / f64::from(pieces);
            let reach = r / fmath::cos(0.5 * step);
            let on = |rad: f64, ang: f64| {
                Point2::new(
                    centre.x + rad * fmath::cos(ang),
                    centre.y + rad * fmath::sin(ang),
                )
            };
            let mut pts = vec![start];
            for k in 0..pieces {
                let a = a0 + sign * step * f64::from(k);
                pts.push(on(reach, a + sign * 0.5 * step));
                pts.push(if k + 1 == pieces {
                    end
                } else {
                    on(r, a + sign * step)
                });
            }
            Some(pts)
        }
        _ => None,
    }
}

/// Whether two segments with hulls `ha` and `hb` (hull points from start to end), the first
/// ending at `p` where the second starts, are shown to meet only there: a line through the
/// joint, square to the mean of their directions at it, has every other hull point of the
/// first strictly on one side and of the second strictly on the other.
fn joint_clear(ha: &[Point2], hb: &[Point2], p: Point2) -> bool {
    let ha = ha.split_last().map_or(ha, |(_, rest)| rest);
    let before = ha.iter().rev().find(|q| q.distance(p) > 0.0);
    let after = hb.iter().skip(1).find(|q| q.distance(p) > 0.0);
    let (Some(&qa), Some(&qb)) = (before, after) else {
        return false;
    };
    let (da, db) = (p - qa, qb - p);
    let t = da * (1.0 / da.length()) + db * (1.0 / db.length());
    if t.length().is_nan() || t.length() <= 1e-9 {
        return false;
    }
    ha.iter().all(|q| (*q - p).dot(t) < 0.0) && hb.iter().skip(1).all(|q| (*q - p).dot(t) > 0.0)
}

/// Whether loop `lp` is shown by boxes and joints not to cross or touch itself: no two
/// segments apart in the loop have boxes (grown by `pad`) that meet, or where two do, a line
/// separates their hulls by `pad` ([`hulls_apart`]); and at each joint the two segments meet
/// only there ([`joint_clear`]). A loop of one segment (a whole circle) is
/// clear; one of two is left to the exact check. `false` says nothing either way. `toll` is asked for
/// each segment, and for the boxes still open beside each, [`AT_ONCE`] of them a unit.
fn loop_clear<E>(lp: &[Segment], pad: f64, toll: Toll<'_, E>) -> Result<bool, E> {
    let n = lp.len();
    if n < 2 {
        return Ok(true);
    }
    if n == 2 {
        return Ok(false);
    }
    for block in lp.chunks(AT_ONCE) {
        toll(block.len())?;
    }
    let Some(hulls) = lp.iter().map(hull).collect::<Option<Vec<Vec<Point2>>>>() else {
        return Ok(false);
    };
    if !hulls
        .iter()
        .zip(hulls.iter().cycle().skip(1))
        .zip(lp.iter().cycle().skip(1))
        .all(|((a, b), s)| joint_clear(a, b, s.start()))
    {
        return Ok(false);
    }
    // Sweep the hulls' boxes along x: each meets only those still open when it starts.
    let apart = |i: usize, j: usize| match (hulls.get(i), hulls.get(j)) {
        (Some(a), Some(b)) => hulls_apart(a, b, pad),
        _ => false,
    };
    let mut boxes: Vec<(usize, [f64; 4])> = hulls
        .iter()
        .map(|h| points_box(h, pad))
        .enumerate()
        .collect();
    boxes.sort_by(|(i, a), (j, b)| a[0].total_cmp(&b[0]).then(i.cmp(j)));
    let mut open: Vec<(usize, [f64; 4])> = Vec::new();
    for (i, bi) in boxes {
        if open.len() >= AT_ONCE {
            toll(open.len() / AT_ONCE)?;
        }
        open.retain(|(_, bj)| bj[1] >= bi[0]);
        for (j, bj) in &open {
            let apart_in_loop = (i + 1) % n != *j && (j + 1) % n != i;
            if apart_in_loop && meet(&bi, bj) && !apart(i, *j) {
                return Ok(false);
            }
        }
        open.push((i, bi));
    }
    Ok(true)
}

/// The box `[x_lo, x_hi, y_lo, y_hi]` of points `h`, grown by `pad`.
fn points_box(h: &[Point2], pad: f64) -> [f64; 4] {
    let b = h.iter().fold(
        [
            f64::INFINITY,
            f64::NEG_INFINITY,
            f64::INFINITY,
            f64::NEG_INFINITY,
        ],
        |b, q| [b[0].min(q.x), b[1].max(q.x), b[2].min(q.y), b[3].max(q.y)],
    );
    [b[0] - pad, b[1] + pad, b[2] - pad, b[3] + pad]
}

/// Whether a line separates point sets `a` and `b` (each a hull's points) by more than
/// `pad`, tried square to each side of either polygon as listed. A pair of convex hulls
/// that are apart is not always shown so when its points are not in hull order: `false`
/// says nothing either way.
fn hulls_apart(a: &[Point2], b: &[Point2], pad: f64) -> bool {
    let sides = |h: &[Point2]| {
        h.iter()
            .zip(h.iter().cycle().skip(1))
            .map(|(p, q)| *q - *p)
            .collect::<Vec<_>>()
    };
    let span = |h: &[Point2], n: Vec2| {
        h.iter()
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), q| {
                let d = Vec2::new(q.x, q.y).dot(n);
                (lo.min(d), hi.max(d))
            })
    };
    sides(a).into_iter().chain(sides(b)).any(|d| {
        let len = d.length();
        if len.is_nan() || len <= 0.0 {
            return false;
        }
        let n = Vec2::new(-d.y / len, d.x / len);
        let ((alo, ahi), (blo, bhi)) = (span(a, n), span(b, n));
        ahi + pad < blo || bhi + pad < alo
    })
}

/// A box `[x_lo, x_hi, y_lo, y_hi]` holding segment `seg`, grown by `pad`: a line's ends,
/// an arc's [`hull`] (its whole circle if it has none), a circle's circle, an ellipse's
/// circle on its longer semi-axis, a cubic's control points.
pub(crate) fn seg_box(seg: &Segment, pad: f64) -> [f64; 4] {
    let round = |c: Point2, r: f64| [c.x - r, c.x + r, c.y - r, c.y + r];
    let pts = |p: &[Point2]| {
        p.iter().fold(
            [
                f64::INFINITY,
                f64::NEG_INFINITY,
                f64::INFINITY,
                f64::NEG_INFINITY,
            ],
            |b, q| [b[0].min(q.x), b[1].max(q.x), b[2].min(q.y), b[3].max(q.y)],
        )
    };
    let b = match *seg {
        Segment::Line { start, end } => pts(&[start, end]),
        Segment::Arc { centre, start, .. } => {
            hull(seg).map_or_else(|| round(centre, start.distance(centre)), |h| pts(&h))
        }
        Segment::Circle { centre, radius, .. } => round(centre, radius),
        Segment::Ellipse {
            centre,
            major,
            ratio,
            ..
        } => round(centre, major.length() * ratio.max(1.0)),
        Segment::Cubic { start, c1, c2, end } => pts(&[start, c1, c2, end]),
        Segment::Conic {
            start, apex, end, ..
        } => pts(&[start, apex, end]),
        Segment::Bezier(b) => pts(b.controls()),
        // A kind this box does not know: the whole plane, so nothing is cleared by it.
        _ => [
            f64::NEG_INFINITY,
            f64::INFINITY,
            f64::NEG_INFINITY,
            f64::INFINITY,
        ],
    };
    [b[0] - pad, b[1] + pad, b[2] - pad, b[3] + pad]
}

/// Whether boxes `a` and `b` share a point.
fn meet(a: &[f64; 4], b: &[f64; 4]) -> bool {
    a[0] <= b[1] && b[0] <= a[1] && a[2] <= b[3] && b[2] <= a[3]
}

/// Whether a face's loops (`loops`, outer first) are shown apart by boxes alone, so that
/// the exact planar check could find no segment crossing or touching another, in its own
/// loop or another, and no hole outside the outer loop or inside another hole: each loop is
/// clear of itself ([`loop_clear`], task `CO32d`), the holes' boxes, grown by `pad`, meet no
/// other hole's box and no box of an outer segment, and each hole lies inside the outer
/// loop by a ray cast against it. Only an outer loop of lines is cast against. `false`
/// says nothing either way: the exact check decides.
pub(crate) fn loops_apart(loops: &[Vec<Segment>], pad: f64) -> bool {
    free(|toll| loops_apart_paid(loops, pad, toll))
}

/// [`loops_apart`], `toll` asked before each loop is read against itself ([`loop_clear`]), and before each
/// hole's segments are and its box is held against the outer segments' and the earlier holes', [`AT_ONCE`]
/// of them a unit: the misses are paid for too.
pub(crate) fn loops_apart_paid<E>(
    loops: &[Vec<Segment>],
    pad: f64,
    toll: Toll<'_, E>,
) -> Result<bool, E> {
    for lp in loops {
        if !loop_clear(lp, pad, toll)? {
            return Ok(false);
        }
    }
    let Some((outer, holes)) = loops.split_first() else {
        return Ok(true);
    };
    if holes.is_empty() {
        return Ok(true);
    }
    let outer_boxes: Vec<[f64; 4]> = outer.iter().map(|s| seg_box(s, pad)).collect();
    let mut hole_boxes: Vec<[f64; 4]> = Vec::with_capacity(holes.len());
    for hole in holes {
        let Some(first) = hole.first() else {
            return Ok(false);
        };
        let beside = outer_boxes.len() + hole_boxes.len();
        toll(hole.len().div_ceil(AT_ONCE) + beside.div_ceil(AT_ONCE))?;
        let b = hole.iter().map(|s| seg_box(s, pad)).fold(
            [
                f64::INFINITY,
                f64::NEG_INFINITY,
                f64::INFINITY,
                f64::NEG_INFINITY,
            ],
            |b, q| {
                [
                    b[0].min(q[0]),
                    b[1].max(q[1]),
                    b[2].min(q[2]),
                    b[3].max(q[3]),
                ]
            },
        );
        if outer_boxes.iter().any(|o| meet(o, &b)) || hole_boxes.iter().any(|h| meet(h, &b)) {
            return Ok(false);
        }
        // The hole meets no outer segment's box, so it lies wholly on one side of the outer
        // loop: one point of it decides which, by the parity of a ray cast along +x. No
        // outer box holds that point, so a segment whose box lies past it in x crosses the
        // ray as often, mod 2, as its ends lie on two sides of it, and any other segment
        // misses the ray.
        let p = first.start();
        let mut inside = false;
        for (seg, o) in outer.iter().zip(&outer_boxes) {
            if o[0] > p.x && (seg.start().y > p.y) != (seg.end().y > p.y) {
                inside = !inside;
            }
        }
        if !inside {
            return Ok(false);
        }
        hole_boxes.push(b);
    }
    Ok(true)
}

/// What [`uv_boxes_apart`] finds of a face's loops.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum BoxVerdict {
    /// Every two loops' enclosures stand more than the zone apart, across the seam too, and
    /// no loop comes back near itself.
    Apart,
    /// Two loops come within the zone of each other: enclosures of both no wider than the
    /// zone still overlap.
    Near,
    /// One loop comes back within the zone of itself away from its own joints.
    NearItself,
    /// Neither within the piece budget, a use has no pcurve to enclose, or two pieces
    /// that meet at a joint (or are one edge seen a period apart) cannot be shown to meet
    /// only there.
    Unchecked,
}

/// A piece's box in uv: `x0..x1` by `y0..y1`.
#[derive(Clone, Copy, Debug)]
struct Bx {
    x0: f64,
    x1: f64,
    y0: f64,
    y1: f64,
}

/// Pieces [`uv_boxes_apart`] may hold before it gives up.
const MAX_BOX_PIECES: usize = 1 << 15;

/// The first half of sixteen directions round the circle, exact in binary.
/// Bit `k + 8` is the direction opposite bit `k`. Two tangents less than
/// about 153 degrees apart both advance along one of them.
const RUN_DIRS: [(f64, f64); 8] = [
    (1.0, 0.0),
    (2.0, 1.0),
    (1.0, 1.0),
    (1.0, 2.0),
    (0.0, 1.0),
    (-1.0, 2.0),
    (-1.0, 1.0),
    (-2.0, 1.0),
];

/// The directions every tangent in `d` advances along, as bits.
fn advance_mask(d: Vec2<Ivl>) -> u16 {
    let mut m = 0u16;
    for (k, &(c, s)) in RUN_DIRS.iter().enumerate() {
        let dot = Ivl::from(c) * d.x + Ivl::from(s) * d.y;
        if dot.lo > 0.0 {
            m |= 1 << k;
        }
        // Outward rounding is symmetric: the opposite dot has lower bound -dot.hi.
        if dot.hi < 0.0 {
            m |= 1 << (k + 8);
        }
    }
    m
}

/// One piece of a loop's use: its pcurve over `a..b`, read against the use's sense when
/// `rev`, lifted by `off` so the loop runs on unbroken across a seam.
struct Piece<'c> {
    edge: EdgeId,
    curve: &'c Curve2,
    a: f64,
    b: f64,
    rev: bool,
    off: Vec2,
    bx: Bx,
    /// The [`RUN_DIRS`] the piece advances along in the loop's sense.
    mask: u16,
    /// The enclosure of the pcurve's tangent over `a..b`, along the pcurve (not the use).
    tan: Option<Vec2<Ivl>>,
}

/// The piece of `curve` over `ab`, its box lifted by `off`, scaled by `sc` ([`uv_scale`])
/// and grown by `pad`.
fn piece(
    edge: EdgeId,
    curve: &Curve2,
    ab: [f64; 2],
    rev: bool,
    off: Vec2,
    sc: [f64; 2],
    pad: f64,
) -> Piece<'_> {
    let [a, b] = ab;
    let (su, sv) = (Ivl::from(sc[0]), Ivl::from(sc[1]));
    let j = Curve2::enclose_jet_over(curve, a, b);
    let p = Vec2::new(
        j.point.x.add_ulp(Ivl::from(off.x)).mul_ulp(su),
        j.point.y.add_ulp(Ivl::from(off.y)).mul_ulp(sv),
    );
    let tan = j.d.first().copied();
    let mut mask = j.d.first().map_or(0, |&d| {
        advance_mask(Vec2::new(d.x.mul_ulp(su), d.y.mul_ulp(sv)))
    });
    if rev {
        mask = mask.rotate_left(8);
    }
    Piece {
        edge,
        curve,
        a,
        b,
        rev,
        off,
        bx: Bx {
            x0: p.x.lo - pad,
            x1: p.x.hi + pad,
            y0: p.y.lo - pad,
            y1: p.y.hi + pad,
        },
        mask,
        tan,
    }
}

/// A loop as [`uv_boxes_apart`] holds it: its pieces in order round the loop, which
/// joints between consecutive pieces are unbroken in the lifted uv (`joined[k]`, between
/// `k` and the next), and the whole periods its lift advances once round (`turn`).
struct Ring<'c> {
    pieces: Vec<Piece<'c>>,
    joined: Vec<bool>,
    turn: [i64; 2],
}

/// Indices reachable from one piece along a single advancing run. Each
/// direction's interval contains the piece's own index, so their union is
/// exactly the interval from the earliest start to the latest end. Count
/// past either end of the ring for runs across the seam.
type Runs = Option<(i64, i64)>;

fn runs(ring: &Ring<'_>) -> Vec<Runs> {
    let n = ring.pieces.len();
    let mut out: Vec<Runs> = vec![None; n];
    for bit in 0..16 {
        let has = |k: usize| {
            ring.pieces
                .get(k % n)
                .is_some_and(|p| p.mask & (1 << bit) != 0)
        };
        let link =
            |k: usize| has(k) && has(k + 1) && ring.joined.get(k % n).copied().unwrap_or(false);
        // A cut: a joint the run does not pass.
        let Some(cut) = (0..n).find(|&k| !link(k)) else {
            // One direction advances all the way round with every joint intact.
            out.fill(Some((i64::MIN, i64::MAX)));
            return out;
        };
        let mut start: Option<usize> = None;
        for step in 1..=n {
            let k = cut + step;
            if has(k) && start.is_none() {
                start = Some(k);
            }
            if let Some(s) = start
                && !link(k)
            {
                // The run s..=k (absolute), recorded for each of its pieces in its own
                // ring index.
                for at in s..=k {
                    let base = i64::try_from(at - at % n).unwrap_or(0);
                    let (s, e) = (
                        i64::try_from(s).unwrap_or(0) - base,
                        i64::try_from(k).unwrap_or(0) - base,
                    );
                    if let Some(slot) = out.get_mut(at % n) {
                        let (lo, hi) = slot.get_or_insert((s, e));
                        *lo = (*lo).min(s);
                        *hi = (*hi).max(e);
                    }
                }
                start = None;
            }
        }
    }
    out
}

/// How two pieces of one loop, the second seen `shift` whole periods on, stand along the
/// loop.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Along {
    /// One run advances through both: they meet nowhere but at a joint they share.
    OneRun,
    /// Neighbours, or one edge seen a period apart, that no run shows apart.
    Joint,
    /// Apart along the loop.
    Far,
}

/// How many times round the loop a piece seen `shift` whole periods on may be counted, for a
/// loop whose lift advances `turn` once round.
fn laps(turn: [i64; 2], shift: [i64; 2]) -> Option<RangeInclusive<i64>> {
    if turn == [0, 0] {
        return (shift == [0, 0]).then_some(-1..=1);
    }
    let lap = if turn[0] != 0 {
        shift[0] / turn[0]
    } else {
        shift[1] / turn[1]
    };
    ([lap * turn[0], lap * turn[1]] == shift).then_some(lap..=lap)
}

fn along(
    ring: &Ring<'_>,
    runs: &[Runs],
    tangents: &OnceCell<Tangents>,
    [i, j]: [usize; 2],
    shift: [i64; 2],
) -> Along {
    let n = ring.pieces.len();
    let ni = i64::try_from(n).unwrap_or(i64::MAX);
    let (Ok(ii), Ok(ji)) = (i64::try_from(i), i64::try_from(j)) else {
        return Along::Far;
    };
    let mut joint = false;
    for lap in laps(ring.turn, shift).into_iter().flatten() {
        let jj = ji + lap * ni;
        if let Some(&Some((lo, hi))) = runs.get(i)
            && lo <= jj
            && jj <= hi
        {
            return Along::OneRun;
        }
        joint |= (jj - ii).abs() == 1;
    }
    let same_edge =
        shift != [0, 0] && ring.pieces.get(i).map(|p| p.edge) == ring.pieces.get(j).map(|p| p.edge);
    let either_way = || {
        let t = tangents.get_or_init(|| Tangents::new(ring));
        one_way(ring, t, i, j) || one_way(ring, t, j, i)
    };
    if shift == [0, 0] && either_way() {
        Along::OneRun
    } else if joint || same_edge {
        Along::Joint
    } else {
        Along::Far
    }
}

/// Whether the pieces of `ring` from `from` on round to `to`, every joint between them
/// unbroken, all advance along one direction: the sum of the first's and the last's unit
/// middle tangents, each piece's tangent enclosure strictly on its positive side. The loop
/// then runs strictly forward along it from the one to the other, so the two meet nowhere:
/// a sharp corner between two runs, which turns by more than the [`RUN_DIRS`] cover (about
/// 153 degrees), read as one run (PF1998: a wall cut where the foot crosses its top rim, at
/// a corner of 14 degrees).
// perf: only for two pieces of one loop whose boxes meet and that no run along RUN_DIRS
// covers. Read off a tree over the pieces ([`Tangents`]), not piece by piece: beside a
// sphere's pole thousands of such pairs stand thousands of pieces apart (PF8318).
fn one_way(ring: &Ring<'_>, tangents: &Tangents, from: usize, to: usize) -> bool {
    let n = ring.pieces.len();
    if from >= n || to >= n {
        return false;
    }
    let unit_mid = |k: usize| {
        let d = tangents.of(k)?;
        let v = Vec2::new(0.5 * (d.x.lo + d.x.hi), 0.5 * (d.y.lo + d.y.hi));
        let l = v.length();
        (l > 0.0 && l.is_finite()).then(|| v * (1.0 / l))
    };
    let (Some(a), Some(b)) = (unit_mid(from), unit_mid(to)) else {
        return false;
    };
    let w = a + b;
    if from <= to {
        tangents.unbroken(from, to) && tangents.advance(from, to, w)
    } else {
        // on past the ring's last piece, whose joint is to its first
        tangents.unbroken(from, n)
            && tangents.unbroken(0, to)
            && tangents.advance(from, n - 1, w)
            && tangents.advance(0, to, w)
    }
}

/// A ring's tangent enclosures in the loop's sense, as a binary tree over its pieces: each
/// node holds the hull of those under it, so one product clears a whole stretch.
///
/// The answers are those of a walk over the pieces, bit for bit. `Ivl`'s product by a point
/// and its sum are inclusion monotone as computed (each rounds, then moves outward by an
/// amount that grows with the value, and both steps keep order), so a hull that advances
/// strictly along `w` holds only pieces that do. A hull that does not says nothing, and is
/// opened down to its pieces.
struct Tangents {
    /// Node 1 is the root, `2 k` and `2 k + 1` are under node `k`, and piece `i` is node
    /// `leaves + i`. `None` where a tangent under it has no bounded enclosure (a piece's own
    /// node holds what its enclosure is).
    nodes: Vec<Option<Vec2<Ivl>>>,
    leaves: usize,
    /// How many of the joints after pieces `0..k` are broken.
    broken: Vec<usize>,
}

impl Tangents {
    fn new(ring: &Ring<'_>) -> Self {
        let leaves = ring.pieces.len().next_power_of_two();
        let mut nodes = vec![None; 2 * leaves];
        for (slot, p) in nodes.iter_mut().skip(leaves).zip(&ring.pieces) {
            let back = |x: Ivl| Ivl::new(-x.hi, -x.lo);
            *slot = p.tan.map(|d| {
                if p.rev {
                    Vec2::new(back(d.x), back(d.y))
                } else {
                    d
                }
            });
        }
        let bounded = |d: &Vec2<Ivl>| d.x.is_finite() && d.y.is_finite();
        for k in (1..leaves).rev() {
            let under = |k: usize| nodes.get(k).copied().flatten().filter(bounded);
            let hull = under(2 * k)
                .zip(under(2 * k + 1))
                .map(|(a, b)| Vec2::new(a.x.hull(b.x), a.y.hull(b.y)));
            if let Some(slot) = nodes.get_mut(k) {
                *slot = hull;
            }
        }
        let mut sum = 0;
        let broken = core::iter::once(0)
            .chain((0..ring.pieces.len()).map(|k| {
                sum += usize::from(!ring.joined.get(k).copied().unwrap_or(false));
                sum
            }))
            .collect();
        Self {
            nodes,
            leaves,
            broken,
        }
    }

    /// The tangent enclosure of piece `k`, in the loop's sense.
    fn of(&self, k: usize) -> Option<Vec2<Ivl>> {
        self.nodes.get(self.leaves + k).copied().flatten()
    }

    /// Whether every joint after the pieces `from..to` holds.
    fn unbroken(&self, from: usize, to: usize) -> bool {
        matches!((self.broken.get(from), self.broken.get(to)), (Some(a), Some(b)) if a == b)
    }

    /// Whether each of the pieces `from..=to` advances strictly along `w`.
    fn advance(&self, from: usize, to: usize, w: Vec2) -> bool {
        // the fewest nodes that hold just those pieces
        let (mut a, mut b) = (self.leaves + from, self.leaves + to + 1);
        while a < b {
            if a % 2 == 1 {
                if !self.under(a, w) {
                    return false;
                }
                a += 1;
            }
            if b % 2 == 1 {
                b -= 1;
                if !self.under(b, w) {
                    return false;
                }
            }
            a /= 2;
            b /= 2;
        }
        true
    }

    /// Whether every piece under node `k` advances strictly along `w`.
    fn under(&self, k: usize, w: Vec2) -> bool {
        let clear = (self.nodes.get(k).copied().flatten())
            .is_some_and(|d| (Ivl::from(w.x) * d.x + Ivl::from(w.y) * d.y).lo > 0.0);
        clear || (k < self.leaves && self.under(2 * k, w) && self.under(2 * k + 1, w))
    }
}

/// A ring's boxes and runs as a binary tree over its pieces, laid out as [`Tangents`]: each
/// node holds the hull of the boxes under it and the [`Runs`] every piece under it has in
/// common.
///
/// It gives every two pieces whose boxes meet, but for stretches it shows to be of one run
/// ([`Along::OneRun`], which settles nothing): the hull is the least and the greatest of the
/// ends themselves, so boxes that meet have hulls that meet.
struct Boxes {
    nodes: Vec<(Bx, i64, i64)>,
    leaves: usize,
    pieces: usize,
}

/// Two nodes of [`Boxes`] whose pieces are to be met, the second's seen `by` on (in the scaled
/// uv), each its tree and its index; `laps` as [`laps`] gives them, where both are one loop's.
struct Sides<'a> {
    trees: [&'a Boxes; 2],
    by: Vec2,
    laps: Option<RangeInclusive<i64>>,
    /// Whether both are one tree seen in one place: each two pieces are then met once.
    same: bool,
}

impl Boxes {
    fn new(ring: &Ring<'_>, runs: &[Runs]) -> Self {
        let leaves = ring.pieces.len().next_power_of_two();
        // no box, no piece
        let none = Bx {
            x0: f64::INFINITY,
            x1: f64::NEG_INFINITY,
            y0: f64::INFINITY,
            y1: f64::NEG_INFINITY,
        };
        let mut nodes = vec![(none, i64::MIN, i64::MAX); 2 * leaves];
        for ((slot, p), run) in nodes.iter_mut().skip(leaves).zip(&ring.pieces).zip(runs) {
            let (lo, hi) = run.unwrap_or((i64::MAX, i64::MIN));
            *slot = (p.bx, lo, hi);
        }
        for k in (1..leaves).rev() {
            if let (Some(&a), Some(&b)) = (nodes.get(2 * k), nodes.get(2 * k + 1))
                && let Some(slot) = nodes.get_mut(k)
            {
                let hull = Bx {
                    x0: a.0.x0.min(b.0.x0),
                    x1: a.0.x1.max(b.0.x1),
                    y0: a.0.y0.min(b.0.y0),
                    y1: a.0.y1.max(b.0.y1),
                };
                *slot = (hull, a.1.max(b.1), a.2.min(b.2));
            }
        }
        Self {
            nodes,
            leaves,
            pieces: ring.pieces.len(),
        }
    }

    /// The pieces under node `k`, the first and the last; `None` where it has none.
    fn under(&self, k: usize) -> Option<(usize, usize)> {
        let down = self.leaves.ilog2() - k.checked_ilog2()?;
        let first = (k << down) - self.leaves;
        let last = (first + (1 << down)).min(self.pieces);
        (first < last).then(|| (first, last - 1))
    }
}

impl Sides<'_> {
    /// Calls `met` with each two pieces under the nodes `a` and `b` whose boxes meet, but for
    /// some of one run. A piece is not met with itself where both trees are one in one place.
    fn meet(
        &self,
        [a, b]: [usize; 2],
        stop: &Stop,
        met: &mut impl FnMut(usize, usize) -> Result<(), Stopped>,
    ) -> Result<(), Stopped> {
        let [t, u] = self.trees;
        let (Some(&(p, lo, hi)), Some(&(q, ..))) = (t.nodes.get(a), u.nodes.get(b)) else {
            return Ok(());
        };
        let apart = p.x0 > q.x1 + self.by.x
            || q.x0 + self.by.x > p.x1
            || p.y0 > q.y1 + self.by.y
            || q.y0 + self.by.y > p.y1;
        if apart {
            return Ok(());
        }
        let (Some((i, _)), Some((j, end))) = (t.under(a), u.under(b)) else {
            return Ok(());
        };
        let at = |k: usize| i64::try_from(k).unwrap_or(i64::MAX);
        let mut laps = self.laps.clone().into_iter().flatten();
        if laps.any(|l| lo <= at(j) + l * at(u.pieces) && at(end) + l * at(u.pieces) <= hi) {
            return Ok(());
        }
        let own = self.same && a == b;
        match (a < t.leaves, b < u.leaves) {
            (false, false) if own => Ok(()),
            (false, false) => met(i, j),
            (true, true) if own => {
                stop.check()?;
                self.meet([2 * a, 2 * a], stop, met)?;
                self.meet([2 * a, 2 * a + 1], stop, met)?;
                self.meet([2 * a + 1, 2 * a + 1], stop, met)
            }
            // the one of more pieces is opened, so that both come to single pieces together
            (true, open) if !open || t.leaves >> a.ilog2() >= u.leaves >> b.ilog2() => {
                stop.check()?;
                self.meet([2 * a, b], stop, met)?;
                self.meet([2 * a + 1, b], stop, met)
            }
            _ => {
                stop.check()?;
                self.meet([a, 2 * b], stop, met)?;
                self.meet([a, 2 * b + 1], stop, met)
            }
        }
    }
}

/// The largest speed of a rational quadratic quarter arc of a unit circle over a unit
/// parameter span, `4 (sqrt 2 - 1)` at its middle, rounded up.
const QUARTER_SPEED: f64 = 1.656_854_249_492_381;

/// Bounds on `|S_u|` and `|S_v|` over the face: the
/// scale [`uv_boxes_apart`] reads uv in, so that its zone and its run directions mean
/// about what they mean in the model (a cone's or a sphere's `u` counts turns). Each is an
/// upper bound, at least the least speed within a factor of about 1.2 (the quarter arcs'
/// spread) where the surface does not pinch. The scale is linear, so no verdict's
/// certificate depends on it: boxes apart stay apart, and a tangent strictly advancing
/// along a direction keeps advancing along its image. NURBS and procedural surfaces keep
/// raw uv (scale 1), as before.
fn uv_scale(face: Face<'_>) -> [f64; 2] {
    // One turn is four quarter arcs, each a quarter of the period.
    let turn = 4.0 * QUARTER_SPEED;
    let up = |x: f64| x * (1.0 + 1e-12);
    let s = match face.surface() {
        // `u` over `[0, 2 pi r]`: four arcs, each `pi r / 2` of the parameter and of length.
        Surface::Cylinder(_) => [up(QUARTER_SPEED / FRAC_PI_2), 1.0],
        Surface::Cone(c) => {
            // Only a cone needs the raw v range of its pcurves.
            let vs = face
                .uses()
                .filter_map(|u| {
                    let UseGeom::Pcurve { curve, interval } = u.geom() else {
                        return None;
                    };
                    Some(Curve2::enclose_over(curve, interval.min(), interval.max()).y)
                })
                .reduce(Ivl::hull)
                .unwrap_or_else(|| Ivl::from(0.0));
            let k = c.slope();
            let r = c.radius().mm();
            let rho = (r + k * vs.lo).abs().max((r + k * vs.hi).abs());
            [up(turn * rho), up((k * k + 1.0).sqrt())]
        }
        Surface::Sphere(sp) => {
            let r = sp.radius().mm();
            // `v` over `[0, 1]`: two quarter arcs of latitude, each half the range.
            [up(turn * r), up(2.0 * QUARTER_SPEED * r)]
        }
        Surface::Torus(t) => {
            let (big, small) = (t.major().mm(), t.minor().mm());
            [up(turn * (big.abs() + small.abs())), up(turn * small.abs())]
        }
        _ => [1.0, 1.0],
    };
    s.map(|x| if x.is_finite() && x > 0.0 { x } else { 1.0 })
}

/// A returning cut may leave the level rim at a shallow angle, even
/// tangentially. Exclude any second hit beyond the joint's u zone.
/// As in `one_way`, a single advancing run need not clear its own joint:
/// while still within the rim's height zone, prove the cut moves
/// strictly away. The whole remaining span must clear the padded rim.
fn cut_ends_at(curve: &Curve2, joint: f64, far: f64, rim: Point2, scale: f64, zone: f64) -> bool {
    // A small angular span can still leave the joint in height
    // and return across the rim. Cover the first probe by the same
    // two-coordinate enclosure as any subsequent advance.
    let inside = |next: f64| {
        let part = curve.enclose_over(joint.min(next), joint.max(next));
        let u = (part.x - Ivl::from(rim.x)) * Ivl::from(scale);
        let v = part.y - Ivl::from(rim.y);
        u.lo >= -zone && u.hi <= zone && v.lo >= -zone && v.hi <= zone
    };
    let mut t = far;
    for _ in 0..52 {
        let outside = t;
        t = f64::midpoint(t, joint);
        if (curve.point(t).x - rim.x).abs() * scale > zone || !inside(t) {
            continue;
        }
        let height = |a: f64| curve.enclose_over(a.min(far), a.max(far)).y - Ivl::from(rim.y);
        let mut gap = height(t);
        // The first halving inside the joint can still precede the
        // crossing. Search up to the same zone boundary. Only advance
        // over a prefix enclosed in the joint in both coordinates.
        let first = t;
        let mut limit = outside;
        for _ in 0..52 {
            if gap.lo > 0. || gap.hi < 0. {
                break;
            }
            let next = f64::midpoint(t, limit);
            if next == t || next == limit {
                return false;
            }
            if !inside(next) {
                limit = next;
                continue;
            }
            t = next;
            gap = height(t);
        }
        if gap.lo <= 0. && gap.hi >= 0. {
            return false;
        }
        let mut end = far;
        for _ in 0..52 {
            let start = f64::midpoint(t, end);
            let tail = height(start);
            if tail.lo <= zone && tail.hi >= -zone {
                break;
            }
            end = start;
        }
        let tail = height(end);
        if tail.lo <= zone && tail.hi >= -zone {
            return false;
        }
        let jet = Curve2::enclose_jet_over(curve, first.min(end), first.max(end));
        return jet.d.first().is_some_and(|d| {
            let slope = d.y * Ivl::from((far - joint).signum());
            (gap.lo > 0. && slope.lo > 0.) || (gap.hi < 0. && slope.hi < 0.)
        });
    }
    false
}

/// Whether a side that advances in `u` from its end at `joint` to `far` meets the ruling `u = at`
/// at their joint only. The joint is as wide as the zone, so the side may start past the ruling
/// and cross it: once, for its `u` is strictly monotone, but on a steep side far from the joint
/// in height. All of it up to where it is proved past the ruling stays within the zone of its end.
fn leaves_ruling(curve: &Curve2, joint: f64, far: f64, at: f64, zone: f64) -> bool {
    let up = curve.point(far).x > at;
    let past = |t: f64| {
        let u = curve.enclose_over(t, t).x;
        if up { u.lo > at } else { u.hi < at }
    };
    if past(joint) {
        return true;
    }
    if !past(far) {
        return false;
    }
    // The crossing lies between the two; 64 halvings leave nothing of a turn.
    let (mut near, mut t) = (joint, far);
    for _ in 0..64 {
        let m = f64::midpoint(near, t);
        if past(m) {
            t = m;
        } else {
            near = m;
        }
    }
    let height = curve.enclose_over(joint.min(t), joint.max(t)).y - Ivl::from(curve.point(joint).y);
    height.lo >= -zone && height.hi <= zone
}

/// Two cuts advancing in the same direction can overlap by the
/// joint's u tolerance. Even that short overlap can cross far from
/// the joint in height. Confine any such crossing to the joint.
fn advancing_joint(
    a: &scx_curve::AngleWave2,
    end: f64,
    b: &scx_curve::AngleWave2,
    ts: [f64; 2],
    zone: f64,
) -> bool {
    if a.arcs() != b.arcs() {
        return false;
    }
    // Map the incoming end onto the outgoing section. Both advance
    // in u, so any common angle lies between this end and ts[0].
    let angle = Ivl::from(a.start()) + Ivl::from(a.sense().sign()) * Ivl::from(end);
    let t = (angle - Ivl::from(b.start())) * Ivl::from(b.sense().sign());
    if (ts[1] > ts[0] && t.hi <= ts[0]) || (ts[1] < ts[0] && t.lo >= ts[0]) {
        return true;
    }
    let height = b.point_over(t.hull(Ivl::from(ts[0]))).y - Ivl::from(b.point(ts[0]).y);
    height.lo >= -zone && height.hi <= zone
}

/// A cylinder cut at its seam, often the wall between two tilted caps.
/// Try one box per use before subdividing. With the loop closed in this
/// chart and the seam present there are no shifted copies to meet. Each
/// neighbouring pair must advance along a common direction, and the two
/// pairs of opposite sides must have disjoint padded boxes.
///
/// A partial turn with a level rim is read too. One held by four oblique cuts is left to the
/// general check, which reads it for less (row `PF9519`).
fn band_apart(face: Face<'_>, sc: [f64; 2], period: f64, zone: f64) -> bool {
    struct Side<'a> {
        curve: &'a Curve2,
        ts: [f64; 2],
        edge: EdgeId,
        at_min: f64,
        start: Point2,
        end: Point2,
        bx: Bx,
        mask: u16,
    }
    let mut loops = face.loops();
    let (Some(lp), None) = (loops.next(), loops.next()) else {
        return false;
    };
    let mut uses = lp.uses();
    if uses.len() != 4 {
        return false;
    }
    let sides = core::array::from_fn(|_| {
        let u = uses.next()?;
        let UseGeom::Pcurve { curve, interval } = u.geom() else {
            return None;
        };
        let ab = [interval.min(), interval.max()];
        let rev = u.sense() == Sense::Reversed;
        let edge = u.record().edge;
        let p = piece(edge, curve, ab, rev, Vec2::new(0.0, 0.0), sc, 0.5 * zone);
        let b = p.bx;
        if ![b.x0, b.x1, b.y0, b.y1].into_iter().all(f64::is_finite) {
            return None;
        }
        let [lo, hi] = ab.map(|t| curve.point(t));
        let (start, end) = if rev { (hi, lo) } else { (lo, hi) };
        Some(Side {
            curve,
            ts: if rev { [ab[1], ab[0]] } else { ab },
            edge,
            at_min: lo.x,
            start,
            end,
            bx: b,
            mask: p.mask,
        })
    });
    let [Some(a), Some(b), Some(c), Some(d)] = &sides else {
        return false;
    };
    let seam = |p: &Side<'_>, q: &Side<'_>| {
        p.edge == q.edge && ((p.at_min - q.at_min).abs() - period).abs() * sc[0] <= zone
    };
    let apart = |p: Bx, q: Bx| p.x1 < q.x0 || q.x1 < p.x0 || p.y1 < q.y0 || q.y1 < p.y0;
    let pairs = [(a, b), (b, c), (c, d), (d, a)];
    if !pairs.iter().all(|(p, q)| {
        let gap = p.end - q.start;
        gap.x.abs() * sc[0] <= zone && gap.y.abs() * sc[1] <= zone
    }) {
        return false;
    }
    if seam(a, c) || seam(b, d) {
        return apart(a.bx, c.bx)
            && apart(b.bx, d.bx)
            && pairs.iter().all(|(p, q)| p.mask & q.mask != 0);
    }
    // A partial turn cut by four planes, one along the axis in a ruling. Exclude periodic copies,
    // opposite sides and neighbours away from their common end.
    let lo = |p: &Side<'_>| p.start.x.min(p.end.x);
    let hi = |p: &Side<'_>| p.start.x.max(p.end.x);
    let apart_u = |p: &Side<'_>, q: &Side<'_>| (lo(p) - hi(q)).max(lo(q) - hi(p)) * sc[0] > zone;
    let level = |p: &Side<'_>| {
        matches!(p.curve, Curve2::AngleLine(l)
        if l.axis() == scx_curve::AngleAxis::U && l.rate() == 0.0)
    };
    let wave = |p: &Side<'_>| matches!(p.curve, Curve2::AngleWave(_));
    let ruling = |p: &Side<'_>| matches!(p.curve, Curve2::Line(l) if l.direction().x == 0.0);
    let flank = |p: &Side<'_>| wave(p) || ruling(p);
    let min = lo(a).min(lo(b)).min(lo(c)).min(lo(d));
    let max = hi(a).max(hi(b)).max(hi(c)).max(hi(d));
    if (period - (max - min)) * sc[0] <= zone {
        return false;
    }
    let [r, s, u, v] = if level(a) {
        [a, c, b, d]
    } else if level(b) {
        [b, d, a, c]
    } else if level(c) {
        [c, a, b, d]
    } else {
        [d, b, a, c]
    };
    if !(level(r) && flank(u) && flank(v) && apart_u(u, v)) {
        return false;
    }
    if level(s) {
        if (r.start.y - s.start.y).abs() <= zone {
            return false;
        }
    } else if !wave(s) || !apart(r.bx, s.bx) {
        return false;
    }
    pairs.iter().all(|(p, q)| {
        if ruling(p) {
            leaves_ruling(q.curve, q.ts[0], q.ts[1], p.end.x, zone)
        } else if ruling(q) {
            leaves_ruling(p.curve, p.ts[1], p.ts[0], q.start.x, zone)
        } else if level(p) {
            cut_ends_at(q.curve, q.ts[0], q.ts[1], p.end, sc[0], zone)
        } else if level(q) {
            cut_ends_at(p.curve, p.ts[1], p.ts[0], q.start, sc[0], zone)
        } else {
            // Two cuts that turn back at their joint go to the general check.
            let (Curve2::AngleWave(x), Curve2::AngleWave(y)) = (p.curve, q.curve) else {
                return false;
            };
            (p.end.x - p.start.x) * (q.end.x - q.start.x) > 0.0
                && advancing_joint(x, p.ts[1], y, q.ts, zone)
        }
    })
}

/// A cylinder section returning along its neighbour at a tangency.
/// The two heights are graphs over the same angle. Away from the joint
/// find a slope m between their slope enclosures, so v - m * angle
/// increases along one arm and decreases along the other. If already
/// ordered at the two cuts, the arms can only meet inside the joint.
/// Unlike a test of the height difference at equal angles this gives
/// one advancing coordinate along the two arms. Only these prefixes
/// are covered. The rest, including later returns, still meet the boxes.
fn parting(
    a: &scx_curve::AngleWave2,
    [x, end]: [f64; 2],
    b: &scx_curve::AngleWave2,
    [y, far]: [f64; 2],
    scale: f64,
    zone: f64,
) -> bool {
    // Use one physical angle for both cuts. Enclose its inverse
    // on each arm so there is no gap between the two proofs.
    let away = (end - x).signum() * a.sense().sign();
    let mut span = (end - x).abs().min((far - y).abs());
    for _ in 0..f64::MANTISSA_DIGITS {
        span *= 0.5;
        let cut = Ivl::from(a.angle(x) + span * away);
        let at =
            |c: &scx_curve::AngleWave2| (cut - Ivl::from(c.start())) * Ivl::from(c.sense().sign());
        let (t, u) = (at(a), at(b));
        let inside =
            |i: Ivl, start: f64, stop: f64| i.lo > start.min(stop) && i.hi < start.max(stop);
        if !inside(t, x, end) || !inside(u, y, far) {
            return false;
        }
        let p = a.point_over(Ivl::from(x).hull(t));
        let q = b.point_over(Ivl::from(y).hull(u));
        let w = p.x.hull(q.x);
        let h = p.y.hull(q.y);
        if !w.is_finite()
            || !h.is_finite()
            || ((w - Ivl::from(w.lo)) * Ivl::from(scale)).hi > zone
            || (h - Ivl::from(h.lo)).hi > zone
        {
            continue;
        }
        let slope = |c: &scx_curve::AngleWave2, v: Ivl, z: f64| {
            let [d] = c.jet_over::<Ivl, 1>(v.hull(z.into()), Approach::Above).d;
            d.y * Ivl::from(c.sense().sign() * away)
        };
        let gap = a.point_over(t).y - b.point_over(u).y;
        let sa = slope(a, t, end);
        let sb = slope(b, u, far);
        return gap.is_finite()
            && sa.is_finite()
            && sb.is_finite()
            && ((gap.lo > 0. && sa.lo > sb.hi) || (gap.hi < 0. && sa.hi < sb.lo));
    }
    false
}

#[derive(Clone, Copy)]
struct Arm<'a> {
    curve: &'a Curve2,
    joint: f64,
    end: f64,
}

impl Arm<'_> {
    fn holds(&self, piece: &Piece<'_>) -> bool {
        core::ptr::eq(self.curve, piece.curve)
            && piece.a >= self.joint.min(self.end)
            && piece.b <= self.joint.max(self.end)
    }
}

/// The proven arms of each two neighbouring uses, by their edges in the loop's order.
type Partings<'a> = BTreeMap<(EdgeId, EdgeId), [Arm<'a>; 2]>;

/// A circular rim is the constant-height case of a cylinder section.
/// Keep the original angular parameter so a certified prefix still names
/// the same part of the edge. A helix or a single-arc chart is not one.
fn section_wave(curve: &Curve2) -> Option<scx_curve::AngleWave2> {
    match curve {
        Curve2::AngleWave(w) => Some(*w),
        Curve2::AngleLine(l) if l.axis() == scx_curve::AngleAxis::U && l.rate() == 0.0 => {
            scx_curve::AngleWave2::new(l.arcs(), l.start(), l.sense(), l.other(), 0.0, 0.0).ok()
        }
        _ => None,
    }
}

/// At least one section must have varying height to prove strict separation.
fn section_pair(p: &Curve2, q: &Curve2) -> bool {
    matches!(
        (p, q),
        (
            Curve2::AngleWave(_),
            Curve2::AngleWave(_) | Curve2::AngleLine(_)
        ) | (Curve2::AngleLine(_), Curve2::AngleWave(_))
    )
}

/// Computed at most once per face. Never join across a chart shift
/// or apply a proof to a different use of the same edge.
///
/// # Errors
///
/// [`Stopped`] once `stop` is set, polled before each prefix is tried.
fn partings<'a>(
    face: Face<'a>,
    scale: f64,
    zone: f64,
    stop: &Stop,
) -> Result<Partings<'a>, Stopped> {
    let mut out = BTreeMap::new();
    if !matches!(face.surface(), Surface::Cylinder(_)) {
        return Ok(out);
    }
    for lp in face.loops() {
        for (u, v) in lp.uses().zip(lp.uses().cycle().skip(1)) {
            let from = u.edge().id();
            let to = v.edge().id();
            if from == to {
                continue;
            }
            let [
                UseGeom::Pcurve {
                    curve: p,
                    interval: i,
                },
                UseGeom::Pcurve {
                    curve: q,
                    interval: j,
                },
            ] = [u.geom(), v.geom()]
            else {
                continue;
            };
            if !section_pair(p, q) {
                continue;
            }
            let (Some(a), Some(b)) = (section_wave(p), section_wave(q)) else {
                continue;
            };
            let ends = |i: &Extent1d, rev: bool| {
                if rev {
                    [i.max(), i.min()]
                } else {
                    [i.min(), i.max()]
                }
            };
            let mut first = ends(i, u.sense() == Sense::Forward);
            let mut second = ends(j, v.sense() == Sense::Reversed);
            if a.arcs() != b.arcs()
                || (first[1] - first[0])
                    * a.sense().sign()
                    * (second[1] - second[0])
                    * b.sense().sign()
                    <= 0.
            {
                continue;
            }
            let mut span = (first[1] - first[0])
                .abs()
                .min((second[1] - second[0]).abs());
            for _ in 0..f64::MANTISSA_DIGITS {
                stop.check()?;
                span *= 0.5;
                first[1] = first[0] + span.copysign(first[1] - first[0]);
                second[1] = second[0] + span.copysign(second[1] - second[0]);
                if (a.point(first[1]).x - a.point(first[0]).x).abs() * scale <= zone
                    || (b.point(second[1]).x - b.point(second[0]).x).abs() * scale <= zone
                {
                    break;
                }
                if parting(&a, first, &b, second, scale, zone) {
                    out.insert(
                        (from, to),
                        [
                            Arm {
                                curve: p,
                                joint: first[0],
                                end: first[1],
                            },
                            Arm {
                                curve: q,
                                joint: second[0],
                                end: second[1],
                            },
                        ],
                    );
                    break;
                }
            }
        }
    }
    Ok(out)
}

/// Whether face `face`'s loops stand apart in its uv, and each clear of itself, read
/// through enclosures of their own pcurves rather than segments ([`Curve2::enclose_over`]),
/// for a face [`uv_loops`] does not read (tasks `CO29d`, `CO29e`): a pcurve read exactly
/// through a chart, or a dense traced curve.
///
/// Each use's interval is cut in pieces, boxed and grown by half the zone `zone`. A loop
/// is lifted across the seam (each use moved by the whole periods that join it to the one
/// before), and where the face has no seam edge along a periodic direction, or a loop
/// turns round it, the boxes are also met with each other's moved by whole periods. A
/// piece is kept while its box meets no box it must stand apart from; pieces that do are
/// halved. Two pieces of one loop need not stand apart where one run advances through both
/// along one of [`RUN_DIRS`] (their tangents' enclosures say so): such a stretch is one to
/// one. A piece that advances along none of them is halved until it does or is no wider
/// than the zone.
///
/// `Apart` once nothing meets; `Near` once two pieces of different loops that meet are both
/// no wider than the zone; `NearItself` the same for two pieces of one loop apart along
/// it; `Unchecked` for neighbours (or one edge's two uses a period apart) no run shows
/// apart at that size, past [`MAX_BOX_PIECES`], or for a box still unbounded after subdivision.
///
/// # Errors
///
/// [`Stopped`] once `stop` is set, polled each round and as two boxes are met.
pub(crate) fn uv_boxes_apart(
    face: Face<'_>,
    zone: f64,
    stop: &Stop,
) -> Result<BoxVerdict, Stopped> {
    uv_boxes(face, zone, None, stop)
}

/// Whether two places of the uv `gap` apart are within `zone` in space, by the scales `sc`.
fn one_place(gap: Vec2, sc: [f64; 2], zone: f64) -> bool {
    gap.x.abs() * sc[0] <= zone && gap.y.abs() * sc[1] <= zone
}

/// Where a use of a loop starts: its vertex, its place in the lifted uv, and its first piece.
type Lobe = (VertexId, Point2, usize);

/// `ring` as the loops it is made of where it comes back to a vertex at the same place, each a ring that
/// closes there: a hole joined to the seam where it touches it, and the loop it was joined to. `starts`
/// are its uses' in order. Each use is taken up and put off once.
fn lobes<'c>(ring: Ring<'c>, starts: &[Lobe], sc: [f64; 2], zone: f64) -> Vec<Ring<'c>> {
    let mut open: Vec<usize> = Vec::new();
    let mut at: BTreeMap<VertexId, Vec<usize>> = BTreeMap::new();
    let mut closed: Vec<Vec<usize>> = Vec::new();
    for (k, &(v, p, _)) in starts.iter().enumerate() {
        let again = at.get(&v).and_then(|on| {
            let same = |j: &&usize| {
                starts
                    .get(**j)
                    .is_some_and(|s| one_place(p - s.1, sc, zone))
            };
            on.iter().rev().find(same).copied()
        });
        if let Some(j) = again {
            let from = open.partition_point(|&i| i < j);
            let lobe = open.split_off(from);
            for i in &lobe {
                if let Some(on) = starts.get(*i).and_then(|s| at.get_mut(&s.0)) {
                    on.pop();
                }
            }
            closed.push(lobe);
        }
        open.push(k);
        at.entry(v).or_default().push(k);
    }
    if closed.is_empty() {
        return vec![ring];
    }
    let mut pieces: Vec<Option<(Piece<'c>, bool)>> =
        (ring.pieces.into_iter().zip(ring.joined).map(Some)).collect();
    let end = pieces.len();
    let turns = core::iter::repeat_n([0, 0], closed.len()).chain([ring.turn]);
    closed.push(open);
    (closed.iter().zip(turns))
        .map(|(uses, turn)| {
            let mut out = Ring {
                pieces: Vec::new(),
                joined: Vec::new(),
                turn,
            };
            for &k in uses {
                let from = starts.get(k).map_or(end, |s| s.2);
                let to = starts.get(k + 1).map_or(end, |s| s.2);
                let own = pieces.get_mut(from..to).unwrap_or_default();
                for (p, j) in own.iter_mut().filter_map(Option::take) {
                    out.pieces.push(p);
                    out.joined.push(j);
                }
            }
            out
        })
        .collect()
}

/// [`uv_boxes_apart`]; with `seam`, the pieces of the face's seam, decided to be crossed by none of its
/// other edges ([`crate::replace::SeamsCut`]). Those are then not read against the other edges here, which
/// may touch them, and a loop that comes back to a vertex is read as the loops it is made of ([`lobes`]).
pub(crate) fn uv_boxes(
    face: Face<'_>,
    zone: f64,
    seam: Option<&BTreeSet<EdgeId>>,
    stop: &Stop,
) -> Result<BoxVerdict, Stopped> {
    let pad = 0.5 * zone;
    let domain = face.surface().domain();
    let periods = [domain.u.period(), domain.v.period()];
    let sc = uv_scale(face);
    // perf: disjoint rim boxes on a closed cylinder band avoid subdividing the wall.
    if matches!(face.surface(), Surface::Cylinder(_))
        && let Some(period) = periods[0]
        // A joint within the zone cannot require a period shift.
        && zone < 0.5 * period * sc[0]
        && band_apart(face, sc, period, zone)
    {
        stop.check()?;
        return Ok(BoxVerdict::Apart);
    }
    let boxed = |edge, curve, a, b, rev, off| piece(edge, curve, [a, b], rev, off, sc, pad);
    // The whole periods that bring `gap` within the zone of nought, if any.
    let whole = |gap: Vec2| -> Option<[i64; 2]> {
        let mut m = [0i64; 2];
        for (d, g) in [gap.x, gap.y].into_iter().enumerate() {
            let k = match periods.get(d).copied().flatten() {
                Some(p) if p > 0.0 => (g / p).round(),
                _ => 0.0,
            };
            if !k.is_finite() || k.abs() > 1e6 {
                return None;
            }
            #[allow(clippy::cast_possible_truncation)]
            let ki = k as i64;
            let r = g - k * periods.get(d).copied().flatten().unwrap_or(0.0);
            if r.abs() * sc.get(d).copied().unwrap_or(1.0) > zone {
                return None;
            }
            if let Some(slot) = m.get_mut(d) {
                *slot = ki;
            }
        }
        Some(m)
    };
    let by = |m: [i64; 2]| -> Vec2 {
        #[allow(clippy::cast_precision_loss)]
        Vec2::new(
            m[0] as f64 * periods[0].unwrap_or(0.0),
            m[1] as f64 * periods[1].unwrap_or(0.0),
        )
    };
    let cusps: OnceCell<Partings<'_>> = OnceCell::new();
    let parted = || match cusps.get() {
        Some(map) => Ok(map),
        None => partings(face, sc[0], zone, stop).map(|map| cusps.get_or_init(|| map)),
    };
    let mut rings: Vec<Ring<'_>> = Vec::new();
    // A periodic direction the face's seam edge cuts: an edge it uses twice, a period apart.
    let mut seamed = [false; 2];
    let mut seen: Vec<(EdgeId, Point2)> = Vec::new();
    for l in face.loops() {
        let mut pieces: Vec<Piece<'_>> = Vec::new();
        let mut joined: Vec<bool> = Vec::new();
        let mut off = Vec2::new(0.0, 0.0);
        let mut last_end: Option<Point2> = None;
        let mut first_start: Option<Point2> = None;
        let mut starts: Vec<Lobe> = Vec::new();
        for u in l.uses() {
            let UseGeom::Pcurve { curve, interval } = u.geom() else {
                continue;
            };
            let edge = u.record().edge;
            let (a, b) = (interval.min(), interval.max());
            let rev = u.sense() == Sense::Reversed;
            let at_min = curve.point(a);
            if let Some(&(_, q)) = seen.iter().find(|(e, _)| *e == edge) {
                for (d, g) in [at_min.x - q.x, at_min.y - q.y].into_iter().enumerate() {
                    if let (Some(p), Some(s)) =
                        (periods.get(d).copied().flatten(), seamed.get_mut(d))
                        && (g.abs() - p).abs() * sc.get(d).copied().unwrap_or(1.0) <= zone
                    {
                        *s = true;
                    }
                }
            } else {
                seen.push((edge, at_min));
            }
            let at_max = curve.point(b);
            let (ps, pe) = if rev {
                (at_max, at_min)
            } else {
                (at_min, at_max)
            };
            match last_end {
                Some(end) => {
                    // `end` is the use before's end, lifted: this use is lifted by the
                    // whole periods that bring its start there.
                    let m = whole(end - ps);
                    if let Some(m) = m {
                        off = by(m);
                    }
                    if let Some(j) = joined.last_mut() {
                        *j = m.is_some();
                    }
                }
                None => first_start = Some(ps),
            }
            starts.push((u.start().id(), ps + off, pieces.len()));
            let n = 8;
            pieces.extend((0..n).map(|k| {
                let i = if rev { n - 1 - k } else { k };
                let s = a + (b - a) * f64::from(i) / f64::from(n);
                let e = if i + 1 == n {
                    b
                } else {
                    a + (b - a) * f64::from(i + 1) / f64::from(n)
                };
                boxed(edge, curve, s, e, rev, off)
            }));
            joined.resize(pieces.len(), true);
            last_end = Some(pe + off);
        }
        let mut turn = [0, 0];
        if let (Some(end), Some(start), Some(j)) = (last_end, first_start, joined.last_mut()) {
            match whole(end - start) {
                Some(m) => turn = m,
                None => *j = false,
            }
        }
        if !pieces.is_empty() {
            let ring = Ring {
                pieces,
                joined,
                turn,
            };
            match seam {
                Some(_) => rings.extend(lobes(ring, &starts, sc, zone)),
                None => rings.push(ring),
            }
        }
    }
    let wraps = |d: usize| rings.iter().any(|r| r.turn.get(d).is_some_and(|&t| t != 0));
    let shifted: [bool; 2] = [0, 1].map(|d| {
        periods.get(d).copied().flatten().is_some()
            && (!seamed.get(d).copied().unwrap_or(false) || wraps(d))
    });
    let unbounded = |p: &Piece<'_>| {
        ![p.bx.x0, p.bx.x1, p.bx.y0, p.bx.y1]
            .iter()
            .all(|v| v.is_finite())
    };
    // A chart projection can lose its bound over a wide interval even when the whole trim is
    // regular: the box of a torus trim's points holds the tube's centre until the piece is
    // about as short as the tube is thick, so a slender ring takes more halvings than a stout
    // one. Only those pieces are halved. One on a true singularity (a pole) stays unbounded
    // at any length: after as many halvings as a double has bits it is as short as its own
    // rounding, and there is no proof.
    // perf: a trim through a pole is refused after 53 rounds, each making two boxes a pole.
    let mut halvings = f64::MANTISSA_DIGITS;
    loop {
        stop.check()?;
        let total: usize = rings.iter().map(|r| r.pieces.len()).sum();
        if total > MAX_BOX_PIECES {
            return Ok(BoxVerdict::Unchecked);
        }
        if rings.iter().flat_map(|r| &r.pieces).any(unbounded) {
            if halvings == 0 {
                return Ok(BoxVerdict::Unchecked);
            }
            halvings -= 1;
            let marked = rings
                .iter()
                .map(|r| r.pieces.iter().map(unbounded).collect())
                .collect();
            if !bisect(&mut rings, marked, sc, pad) {
                return Ok(BoxVerdict::Unchecked);
            }
            continue;
        }
        let small =
            |r: &Piece<'_>| r.bx.x1 - r.bx.x0 <= 2.0 * zone && r.bx.y1 - r.bx.y0 <= 2.0 * zone;
        let run_sets: Vec<Vec<Runs>> = rings.iter().map(runs).collect();
        // Each ring's tree, made when two of its pieces first need it.
        let trees: Vec<OnceCell<Tangents>> = rings.iter().map(|_| OnceCell::new()).collect();
        // Every piece, then its copies moved by whole periods where they may meet another.
        let mut all = Bx {
            x0: f64::INFINITY,
            x1: f64::NEG_INFINITY,
            y0: f64::INFINITY,
            y1: f64::NEG_INFINITY,
        };
        for p in rings.iter().flat_map(|r| &r.pieces) {
            all.x0 = all.x0.min(p.bx.x0);
            all.x1 = all.x1.max(p.bx.x1);
            all.y0 = all.y0.min(p.bx.y0);
            all.y1 = all.y1.max(p.bx.y1);
        }
        let reach = |d: usize, w: f64| -> i64 {
            match (shifted.get(d), periods.get(d).copied().flatten()) {
                (Some(true), Some(p)) if p > 0.0 => {
                    let p = p * sc.get(d).copied().unwrap_or(1.0);
                    #[allow(clippy::cast_possible_truncation)]
                    let k = (w / p).floor().min(4.0) as i64;
                    k.max(0)
                }
                _ => 0,
            }
        };
        let (ku, kv) = (reach(0, all.x1 - all.x0), reach(1, all.y1 - all.y0));
        let mut suspect: Vec<Vec<bool>> =
            rings.iter().map(|r| vec![false; r.pieces.len()]).collect();
        let (mut near, mut near_self, mut stuck) = (false, false, false);
        // perf: beside a pole one run can hold tens of thousands of pieces whose boxes all meet
        // (a line along `v`): read off a tree, not two by two (PF8318).
        let boxes: Vec<Boxes> = (rings.iter().zip(&run_sets))
            .map(|(r, runs)| Boxes::new(r, runs))
            .collect();
        let shifts = (-ku..=ku).flat_map(|su| (-kv..=kv).map(move |sv| [su, sv]));
        for shift in shifts {
            let d = by(shift);
            let still = shift == [0, 0];
            // each two loops once where neither is moved, and else each loop with each moved one
            for (li, ring) in rings.iter().enumerate() {
                for (lj, other) in rings.iter().enumerate().skip(if still { li } else { 0 }) {
                    let (Some(a), Some(b), Some(rs), Some(tree)) = (
                        boxes.get(li),
                        boxes.get(lj),
                        run_sets.get(li),
                        trees.get(li),
                    ) else {
                        continue;
                    };
                    let sides = Sides {
                        trees: [a, b],
                        by: Vec2::new(d.x * sc[0], d.y * sc[1]),
                        laps: (li == lj).then(|| laps(ring.turn, shift)).flatten(),
                        same: li == lj && still,
                    };
                    sides.meet([1, 1], stop, &mut |i, j| {
                        stop.check()?;
                        if (li, i) == (lj, j) {
                            return Ok(());
                        }
                        let (Some(p), Some(q)) = (ring.pieces.get(i), other.pieces.get(j)) else {
                            return Ok(());
                        };
                        if seam.is_some_and(|s| s.contains(&p.edge) != s.contains(&q.edge)) {
                            return Ok(());
                        }
                        let both_small = small(p) && small(q);
                        if li == lj {
                            match along(ring, rs, tree, [i, j], shift) {
                                Along::OneRun => return Ok(()),
                                other => {
                                    if still
                                        && p.off == q.off
                                        && p.edge != q.edge
                                        && section_pair(p.curve, q.curve)
                                    {
                                        let map = parted()?;
                                        let holds = |x: &Piece<'_>, y: &Piece<'_>| {
                                            map.get(&(x.edge, y.edge))
                                                .is_some_and(|[a, b]| a.holds(x) && b.holds(y))
                                        };
                                        if holds(p, q) || holds(q, p) {
                                            return Ok(());
                                        }
                                    }
                                    if matches!(other, Along::Joint) {
                                        stuck |= both_small;
                                    } else {
                                        near_self |= both_small;
                                    }
                                }
                            }
                        } else {
                            near |= both_small;
                        }
                        for (l, i) in [(li, i), (lj, j)] {
                            if let Some(sm) = suspect.get_mut(l).and_then(|v| v.get_mut(i)) {
                                *sm = true;
                            }
                        }
                        Ok(())
                    })?;
                }
            }
        }
        // A piece no direction runs along may turn back on itself: halved until it does,
        // or is no wider than the zone.
        for (r, sv) in rings.iter().zip(&mut suspect) {
            for (p, s) in r.pieces.iter().zip(sv.iter_mut()) {
                if p.mask == 0 && !small(p) {
                    *s = true;
                }
            }
        }
        if near {
            return Ok(BoxVerdict::Near);
        }
        if near_self {
            return Ok(BoxVerdict::NearItself);
        }
        if stuck {
            return Ok(BoxVerdict::Unchecked);
        }
        if !suspect.iter().flatten().any(|&s| s) {
            return Ok(BoxVerdict::Apart);
        }
        if !bisect(&mut rings, suspect, sc, pad) {
            return Ok(BoxVerdict::Unchecked);
        }
    }
}

/// Split marked pieces in use order, keeping the joint at the far end.
fn bisect(rings: &mut [Ring<'_>], suspect: Vec<Vec<bool>>, sc: [f64; 2], pad: f64) -> bool {
    for (r, sv) in rings.iter_mut().zip(suspect) {
        let old = core::mem::take(&mut r.pieces);
        let old_joined = core::mem::take(&mut r.joined);
        for ((p, s), j) in old.into_iter().zip(sv).zip(old_joined) {
            if !s {
                r.pieces.push(p);
                r.joined.push(j);
                continue;
            }
            let m = 0.5 * (p.a + p.b);
            if !(p.a < m && m < p.b) {
                return false;
            }
            let lo = piece(p.edge, p.curve, [p.a, m], p.rev, p.off, sc, pad);
            let hi = piece(p.edge, p.curve, [m, p.b], p.rev, p.off, sc, pad);
            let (first, second) = if p.rev { (hi, lo) } else { (lo, hi) };
            r.pieces.push(first);
            r.joined.push(true);
            r.pieces.push(second);
            r.joined.push(j);
        }
    }
    true
}

#[cfg(test)]
pub(crate) mod tests {
    use scx_brep::{Brep, Document, Draft, EdgeGeom, EdgeUse, FaceRecord, LoopRecord, ShellRecord};
    use scx_brep::{FaceId, RegionId, VertexRecord};
    use scx_curve::{Curve, Line, Line2};
    use scx_num::budget::Budget;
    use scx_num::extent1d::Extent1d;
    use scx_num::frame::Frame;
    use scx_num::units::Resolution;
    use scx_num::vector3d::Vec3;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::Net;
    use scx_surface::Plane;

    use super::*;
    use crate::error::LocalError;
    use crate::extend::ExtendRefusal;
    use crate::replace::{ReplaceRefusal, Verdict};
    use crate::runs_on::Meter;

    #[test]
    fn advancing_cuts_can_cross_below_their_joint() {
        use scx_curve::{AngleWave2, arcs::Arcs};

        let arcs = Arcs::turn(TAU);
        let zone = Resolution::DEFAULT.zone().mm();
        for sense in [Sense::Forward, Sense::Reversed] {
            for sign in [-1., 1.] {
                let ts = [0., sign * sense.sign()];
                let joins = |overlap: f64, slope: f64| {
                    let a =
                        AngleWave2::new(arcs, sign * overlap, Sense::Forward, 0., 0., sign * slope)
                            .unwrap();
                    let b = AngleWave2::new(arcs, 0., sense, 0., 0., -ts[1] * slope).unwrap();
                    advancing_joint(&a, 0., &b, ts, zone)
                };
                // The two sines meet halfway through the overlap,
                // about 20 zones below their equal endpoint heights.
                assert!(!joins(0.4 * zone, 100.));
                assert!(joins(0.4 * zone, 1.));
                assert!(joins(0., 100.));
                assert!(joins(-0.4 * zone, 100.));
            }
        }
    }

    /// The loop on the cylinder of radius `r` whose side `i` runs from corner `i` to the next: at
    /// the height `mean + x cos a + y sin a`, the angle `a` from `ends[i][0]` to `ends[i][1]`, or
    /// up the ruling where there is no wave. None where the face's own checks refuse it.
    pub(crate) fn round_loop(r: f64, sides: &[(Option<[f64; 3]>, [f64; 2])]) -> Option<Brep> {
        use scx_curve::{AngleAxis, AngleLine2, AngleWave2, Ellipse, arcs::Arcs};
        use scx_num::units::Length;

        let high = |w: [f64; 3], a: f64| w[0] + w[1] * fmath::cos(a) + w[2] * fmath::sin(a);
        let n = sides.len();
        let corners: Vec<(f64, f64)> = (0..n)
            .map(|i| match sides[i] {
                (Some(w), [a, _]) => (a, high(w, a)),
                (None, [a, _]) => {
                    let (w, ends) = sides[(i + n - 1) % n];
                    (a, high(w.unwrap(), ends[1]))
                }
            })
            .collect();
        let mut d = Draft::new();
        let shell = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
        let on = |(a, z): (f64, f64)| Point3::new(r * fmath::cos(a), r * fmath::sin(a), z);
        let vs: Vec<_> = corners
            .iter()
            .map(|&c| d.add_vertex(VertexRecord::new(on(c))).unwrap())
            .collect();
        let arcs = Arcs::turn(TAU * r);
        // The chart's `u` at an angle, which is not `r a` between its quarter turns.
        let level = AngleWave2::new(arcs, 0., Sense::Forward, 0., 0., 0.).unwrap();
        let mut uses = Vec::new();
        for (i, &(w, [from, to])) in sides.iter().enumerate() {
            let j = (i + 1) % n;
            let (curve, pcurve, interval, up) = if let Some([mean, x, y]) = w {
                // The edge is the section's own ellipse, its long way at the angle `top`.
                let (amp, top) = (fmath::hypot(x, y), fmath::atan2(y, x));
                let (s, c) = fmath::sin_cos(top);
                let long = Vec3::new(r * c, r * s, amp);
                let normal = long.cross(Vec3::new(-s, c, 0.));
                let frame = Frame::new(Point3::new(0., 0., mean), normal, long).unwrap();
                let radii = [fmath::hypot(r, amp), r].map(Length::from_mm);
                let ellipse = Ellipse::new(frame, radii[0], radii[1], Sense::Forward).unwrap();
                // A level section is a rim, its pcurve as the kernel writes one.
                let pcurve = if amp == 0. {
                    let rim = AngleLine2::new(arcs, AngleAxis::U, top, Sense::Forward, mean, 0.);
                    Curve2::AngleLine(rim.unwrap())
                } else {
                    let wave = AngleWave2::new(arcs, top, Sense::Forward, mean, amp, 0.);
                    Curve2::AngleWave(wave.unwrap())
                };
                let (a, b) = (from.min(to) - top, from.max(to) - top);
                let interval = Extent1d::new(a, b).unwrap();
                (Curve::Ellipse(ellipse), pcurve, interval, from < to)
            } else {
                let (z, rise) = (corners[i].1, corners[j].1 - corners[i].1);
                let line = Line::new(on(corners[i]), Vec3::Z * rise).unwrap();
                let flat =
                    Line2::new(Point2::new(level.point(from).x, z), Vec2::new(0., rise)).unwrap();
                let unit = Extent1d::new(0., 1.).unwrap();
                (Curve::Line(line), Curve2::Line(flat), unit, true)
            };
            let shape = EdgeShape::Curve { curve, interval };
            let (ends, sense) = if up {
                ([vs[i], vs[j]], Sense::Forward)
            } else {
                ([vs[j], vs[i]], Sense::Reversed)
            };
            let e = d.add_edge(EdgeGeom::new(shape, ends)).unwrap();
            let curve = pcurve;
            uses.push(EdgeUse::new(e, sense, UseGeom::Pcurve { curve, interval }));
        }
        let wall = scx_surface::Cylinder::new(Frame::WORLD, Length::from_mm(r), Sense::Forward);
        d.add_face(FaceRecord::new(
            Surface::Cylinder(wall.unwrap()),
            [shell, shell],
            vec![LoopRecord::new(uses)],
        ))
        .unwrap();
        d.finish_unoriented(&Document::default()).ok().map(|b| b.0)
    }

    fn round_verdict(body: &Brep) -> BoxVerdict {
        let face = body.faces().next().unwrap();
        uv_boxes_apart(face, body.resolution().zone().mm(), &Stop::new()).unwrap()
    }

    /// Whether the general check passes two waves `out` and `back` that part at the angle `joint`
    /// and are closed by a ruling at the angle `far`. A ruling shorter than the zone makes no face.
    fn returns(r: f64, [out, back]: [[f64; 3]; 2], joint: f64, far: f64) -> bool {
        let sides = [
            (Some(out), [joint, far]),
            (None, [far, far]),
            (Some(back), [far, joint]),
        ];
        round_loop(r, &sides).is_some_and(|b| round_verdict(&b) == BoxVerdict::Apart)
    }

    #[test]
    fn tangent_sections_can_part_but_must_not_cross_again() {
        for sign in [-1., 1.] {
            assert!(returns(1., [[0., 1., 0.], [2., -1., 0.]], 0., sign));
            for e in [0.1, 0.001, 0.0001] {
                // Reflected across the height cos(e), they cross at -e and +e.
                assert!(!returns(
                    1.,
                    [[0., 1., 0.], [2. * fmath::cos(e), -1., 0.]],
                    sign * e,
                    -sign
                ));
            }
        }
    }

    /// A cut and a level rim that share a corner, closed by a ruling 1 radian on: the cut lies
    /// along the rim there, or meets it again behind the corner, or `2 e` ahead of it.
    #[test]
    fn a_cut_leaves_a_level_rim_once() {
        for r in [0.1, 1., 10.] {
            for (joint, way) in [(0., 1.), (0., -1.), (1.2, 1.), (4., -1.)] {
                for up in [-1., 1.] {
                    let goes = |e: f64| {
                        let (s, c) = fmath::sin_cos(joint + way * e);
                        let cut = [up * r * fmath::cos(e), -up * r * c, -up * r * s];
                        returns(r, [[0.; 3], cut], joint, joint + way)
                            && returns(r, [cut, [0.; 3]], joint, joint + way)
                    };
                    let what = format!("{r} {joint} {way} {up}");
                    assert!(goes(0.), "{what}: along it");
                    assert!(goes(-0.1), "{what}: behind");
                    for e in [0.4, 0.1, 0.01] {
                        assert!(!goes(e), "{what}: again {e}");
                    }
                }
            }
        }
    }

    /// From PR #584, which asked it of a shortcut for such cuts, gone since (row PF9519).
    #[test]
    fn returning_oblique_cuts_must_separate_away_from_the_joint() {
        // Their separation is 0.001 sin t. It increases from the
        // joint, then comes back within a zone just before pi.
        for sign in [-1., 1.] {
            let goes = |t: f64| returns(1., [[0., 0., 0.002], [0., 0., 0.001]], 0., sign * t);
            assert!(goes(1.));
            assert!(goes(PI - 0.025));
            assert!(!goes(PI - 0.001));
            assert!(!goes(0.001));
            assert!(goes(0.011));
        }
    }

    /// Two cuts that part at their joint and come back almost a whole turn on, on cylinders from
    /// 0.01 to 1000 in radius: apart until their heights are a zone from each other again.
    #[test]
    fn two_oblique_cuts_stay_apart_for_most_of_a_turn() {
        let zone = Resolution::DEFAULT.zone().mm();
        for r in [0.01, 1., 1000.] {
            for way in [-1., 1.] {
                // The gap is `r (cos 0.3 - cos(t + 0.3))`: none at 0, and none again 0.6 short of
                // the whole turn, where it closes at `r sin 0.3` a radian.
                let (s, c) = fmath::sin_cos(0.3);
                let cuts = [[0., 2. * r, 0.], [r * c, (2. - c) * r, way * r * s]];
                let goes = |t: f64| returns(r, cuts, 0., way * t);
                let back = TAU - 0.6;
                let near = zone / (r * s);
                assert!(goes(1.) && goes(4.), "{r} {way}");
                assert!(goes(back - 1.1 * near), "{r} {way}");
                assert!(!goes(back - 0.9 * near), "{r} {way}: within the zone");
                assert!(!goes(back + 0.1), "{r} {way}: across");
            }
        }
    }

    #[test]
    fn two_oblique_cuts_must_not_cross_again_after_the_joint() {
        let zone = Resolution::DEFAULT.zone().mm();
        // The heights are 2 cos t and cos t + cos e. The crossings are at -e and +e.
        for e in [0.1_f64, 0.01, 1e-4, zone / 4.] {
            for sign in [-1., 1.] {
                let goes =
                    |far: f64| returns(1., [[0., 2., 0.], [fmath::cos(e), 1., 0.]], e * sign, far);
                assert!(!goes(-sign), "{e} {sign}: across");
                // Cuts that part more flatly than this stay beside each other too long for it.
                assert!(e < 0.01 || goes(sign), "{e} {sign}");
            }
        }
    }

    /// Four cuts with opposite sides' boxes apart and every joint's two cuts parting strictly until
    /// they are zones apart in height. The first two come back all the same: at the angles 0.8 and
    /// 1.3955 both are 0.001383 high, 9.15e-6 from each other, on a cylinder 1.56e-5 in radius.
    #[test]
    fn cuts_far_apart_in_height_can_stand_within_the_zone() {
        let high = |w: [f64; 3], a: f64| w[0] + w[1] * fmath::cos(a) + w[2] * fmath::sin(a);
        let (p, q, t) = (2.42_f64, 3.11_f64, 3.4_f64);
        let first = [0.01, -0.01, -0.0023];
        let second = [0.0074, -0.0074, -0.0048];
        let top = high(first, p);
        let rise = (top - high(second, q)) / (fmath::sin(t) - fmath::sin(q));
        let sides = [
            (Some(first), [p, 0.]),
            (Some(second), [0., q]),
            (Some([top - rise * fmath::sin(t), 0., rise]), [q, t]),
            (Some([top, 0., 0.]), [t, p]),
        ];
        let body = round_loop(1.56e-5, &sides).unwrap();
        assert_eq!(round_verdict(&body), BoxVerdict::NearItself);
    }

    /// The side starts 0.4 of the zone past the ruling and crosses it there: 40 zones lower on a
    /// slope of 100, within the zone on a slope of 1. One that starts at the ruling or short of it
    /// has nothing to cross.
    #[test]
    fn a_steep_side_past_a_ruling_does_not_end_at_their_joint() {
        use scx_curve::{AngleWave2, arcs::Arcs};

        let zone = Resolution::DEFAULT.zone().mm();
        for sense in [Sense::Forward, Sense::Reversed] {
            for far in [-1., 1.] {
                let goes = |over: f64, slope: f64| {
                    let wave = Curve2::AngleWave(
                        AngleWave2::new(Arcs::turn(TAU), 0., sense, 0., 0., slope).unwrap(),
                    );
                    let at = over * zone * far * sense.sign();
                    leaves_ruling(&wave, 0., far, at, zone)
                };
                assert!(!goes(0.4, 100.) && !goes(0.4, -100.));
                assert!(goes(0.4, 1.) && goes(0.4, -1.));
                assert!(goes(-0.4, 100.) && goes(0., 100.));
            }
        }
    }

    /// Both hits lie within the zone of the joint, 6e-6 apart. Between them the cut rises
    /// `amp e^2 / 2` over the rim: one joint while that is within the zone, a lens past it.
    #[test]
    fn a_cut_that_turns_beside_its_joint_stays_within_the_zone_of_the_rim() {
        use scx_curve::{AngleWave2, arcs::Arcs};

        let zone = Resolution::DEFAULT.zone().mm();
        let e = 0.3 * zone;
        for (amp, one) in [(1e3, true), (1e5, true), (3e6, false), (1e9, false)] {
            for sign in [-1., 1.] {
                let wave = Curve2::AngleWave(
                    AngleWave2::new(Arcs::turn(TAU), 0., Sense::Forward, 0., sign * amp, 0.)
                        .unwrap(),
                );
                for far in [-1., 1.] {
                    let joint = -e * far;
                    let read = cut_ends_at(&wave, joint, far, wave.point(joint), 1.1, zone);
                    assert_eq!(read, one, "amp {amp}, sign {sign}, far {far}");
                }
            }
        }
    }

    #[test]
    fn a_short_excursion_past_the_rim_is_not_part_of_the_joint() {
        use scx_curve::{AngleWave2, arcs::Arcs};

        let zone = Resolution::DEFAULT.zone().mm();
        let scale = 0.001;
        let e = 0.2 * zone / scale;
        let wave = Curve2::AngleWave(
            AngleWave2::new(Arcs::turn(TAU), 0., Sense::Forward, 0., 10., 0.).unwrap(),
        );
        for t in [-e, e] {
            let rim = wave.point(t);
            // Equal heights at +/-e, less than a zone apart in u.
            // At zero the cut rises nearly two zones above the rim.
            assert!((wave.point(-t).x - rim.x).abs() * scale < zone);
            assert!(wave.point(0.).y - rim.y > zone);
            assert!(!cut_ends_at(&wave, t, -511. * t, rim, scale, zone));
            assert!(cut_ends_at(&wave, t, 513. * t, rim, scale, zone));
        }
    }

    /// The cut crosses the rim at the joint, turns, and crosses it again `apart` zones on: one
    /// joint while the second hit is inside the zone, wherever the halving first lands.
    #[test]
    fn a_second_hit_past_the_zone_of_the_joint_is_not_one_with_it() {
        use scx_curve::{AngleWave2, arcs::Arcs};

        let zone = Resolution::DEFAULT.zone().mm();
        for apart in [
            0.2, 0.49, 0.51, 0.7, 0.9, 0.95, 1.05, 1.1, 1.5, 1.99, 2.01, 10.,
        ] {
            for scale in [0.05, 0.3, 1.1] {
                let half = 0.5 * apart * zone / scale;
                for (amp, sense) in [(1., Sense::Forward), (-3., Sense::Reversed)] {
                    let wave = Curve2::AngleWave(
                        AngleWave2::new(Arcs::turn(TAU), 0., sense, 0., amp, 0.).unwrap(),
                    );
                    for far in [-1., 1.] {
                        let joint = -half * far;
                        let read = cut_ends_at(&wave, joint, far, wave.point(joint), scale, zone);
                        // The zone is measured along `u`, whose arcs stretch the angle a little.
                        let on = (wave.point(-joint).x - wave.point(joint).x).abs() * scale / zone;
                        assert_eq!(read, on < 1., "{on} zones, scale {scale}, {amp}, {far}");
                    }
                }
            }
        }
    }

    #[test]
    fn level_and_oblique_sections_must_part_on_the_certified_span() {
        use scx_curve::{AngleAxis, AngleLine2, AngleWave2, arcs::Arcs};
        let arcs = Arcs::turn(TAU);
        let rim = |rate| {
            Curve2::AngleLine(
                AngleLine2::new(arcs, AngleAxis::U, 0., Sense::Reversed, 2., rate).unwrap(),
            )
        };
        assert!(section_wave(&rim(0.01)).is_none());
        let level = section_wave(&rim(0.)).unwrap();
        let wave = |s| AngleWave2::new(arcs, 0., Sense::Forward, 3., -1., s).unwrap();
        let zone = Resolution::DEFAULT.zone().mm();
        // 1 - cos(t) leaves zero tangentially. Subtracting 0.1 sin(t)
        // makes it cross again at 2 atan(0.1), away from the joint.
        for (s, expected) in [(0., true), (-0.1, false)] {
            assert_eq!(
                parting(&level, [0., -0.4], &wave(s), [0., 0.4], 1., zone),
                expected
            );
        }
    }

    #[test]
    fn a_level_rim_can_touch_the_cut_but_not_meet_it_again() {
        use scx_curve::{AngleWave2, arcs::Arcs};

        let wave = Curve2::AngleWave(
            AngleWave2::new(Arcs::turn(TAU), 0., Sense::Forward, 0., 1., 0.).unwrap(),
        );
        let zone = Resolution::DEFAULT.zone().mm();
        for far in [-1., 1.] {
            assert!(cut_ends_at(&wave, 0., far, wave.point(0.), 1.1, zone));
            // The first probe below the limit lands 0.84 zones from
            // the end. A crossing at 0.9 zones belongs to the joint, one
            // at 1.1 does not. Neither decision depends on that probe.
            for (distance, holds) in [(0.9, true), (1.1, false)] {
                let mut at = wave.point(0.);
                at.y = fmath::cos(distance * zone / 1.1);
                assert_eq!(cut_ends_at(&wave, 0., far, at, 1.1, zone), holds);
            }
            // A shallow departure is one advancing run. Returning
            // within the zone at the other end is not, even without a hit.
            let shallow = Curve2::AngleWave(
                AngleWave2::new(Arcs::turn(TAU), 0., Sense::Forward, 0., 0., 0.001).unwrap(),
            );
            let rim = shallow.point(0.);
            assert!(cut_ends_at(&shallow, 0., far, rim, 1.1, zone));
            let almost = far * (PI - zone / 0.002);
            assert!(!cut_ends_at(&shallow, 0., almost, rim, 1.1, zone));
            assert!(!cut_ends_at(
                &shallow,
                0.,
                far * zone * 100.,
                rim,
                1.1,
                zone
            ));
            // cos(t) reaches this rim again at -t, well past the joint.
            let t = -far * 0.001;
            assert!(!cut_ends_at(&wave, t, far, wave.point(t), 1.1, zone));
        }
    }

    /// A sheet face of the plane `z = 0` (its uv the xy) bounded by one loop of straight
    /// edges through `corners` in order, each edge's pcurve its exact line.
    fn polygon(corners: &[(f64, f64)]) -> Brep {
        let unit = || Extent1d::new(0.0, 1.0).unwrap();
        let mut d = Draft::new();
        let shell = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
        let vs: Vec<_> = corners
            .iter()
            .map(|&(x, y)| {
                d.add_vertex(VertexRecord::new(Point3::new(x, y, 0.0)))
                    .unwrap()
            })
            .collect();
        let mut uses = Vec::new();
        for (i, &(x, y)) in corners.iter().enumerate() {
            let j = (i + 1) % corners.len();
            let (qx, qy) = corners[j];
            let line = Line::new(Point3::new(x, y, 0.0), Vec3::new(qx - x, qy - y, 0.0)).unwrap();
            let shape = EdgeShape::Curve {
                curve: Curve::Line(line),
                interval: unit(),
            };
            let e = d.add_edge(EdgeGeom::new(shape, [vs[i], vs[j]])).unwrap();
            let pc = Line2::new(Point2::new(x, y), Vec2::new(qx - x, qy - y)).unwrap();
            let geom = UseGeom::Pcurve {
                curve: Curve2::Line(pc),
                interval: unit(),
            };
            uses.push(EdgeUse::new(e, Sense::Forward, geom));
        }
        let frame = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
        let plane = Surface::Plane(Plane::new(frame));
        d.add_face(FaceRecord::new(
            plane,
            [shell, shell],
            vec![LoopRecord::new(uses)],
        ))
        .unwrap();
        d.finish_unoriented(&Document::default()).unwrap().0
    }

    /// [`polygon`] of a square, its first side a spline of `n` spans along it.
    fn square_with_a_spline(n: usize) -> Brep {
        let square = polygon(&[(0., 0.), (9., 0.), (9., 9.), (0., 9.)]);
        let along = |x: f64| x == 0.0;
        let e = square
            .edges()
            .find(|e| {
                e.ends()
                    .iter()
                    .all(|&v| along(square.vertex(v).unwrap().point().y))
            })
            .unwrap()
            .id();
        let inner = (1..n).map(|i| i as f64 / n as f64);
        let knots: Vec<f64> = [0.0; 4].into_iter().chain(inner).chain([1.0; 4]).collect();
        let points = knots
            .windows(5)
            .map(|k| [3.0 * (k[1] + k[2] + k[3]), 0.0, 0.0])
            .collect();
        let curve = NurbsCurve::new(KnotVector::new(3, knots).unwrap(), points, None).unwrap();
        square_with(&square, e, curve)
    }

    /// `square` with its edge `e` on `curve`.
    fn square_with(square: &Brep, e: EdgeId, curve: NurbsCurve<3>) -> Brep {
        let mut d = square.edit();
        let interval = curve.domain();
        d.edge_mut(e).unwrap().shape = EdgeShape::Curve {
            curve: Curve::Nurbs(curve.into()),
            interval,
        };
        let f = square.faces().next().unwrap().id();
        d.write_pcurves(f, &Document::default()).unwrap();
        d.finish_unoriented(&Document::default()).unwrap().0
    }

    /// A flat face's loops are read no farther than the last step paid for: never more than a block
    /// at once however many spans one edge has, every span asked for, and a halt at any step the
    /// answer.
    #[test]
    fn a_flat_face_s_spans_are_each_asked_for_and_a_halt_ends_them() {
        let read = |b: &Brep, most: usize| {
            let (mut asked, mut units, mut late) = (0, 0, 0);
            let face = b.faces().next().unwrap();
            let out = paid_region_loops(face, 1e-5, &mut |k| {
                assert!((1..=AT_ONCE).contains(&k), "{k}");
                late += usize::from(asked >= most);
                asked += 1;
                units += k;
                if asked > most { Err(()) } else { Ok(()) }
            });
            assert!(late <= 1, "asked again after a halt");
            (out, asked, units)
        };
        let mut before = 0;
        for n in [150, 300] {
            let b = square_with_a_spline(n);
            let (out, asked, units) = read(&b, usize::MAX);
            assert_eq!(out.unwrap().unwrap()[0].len(), n + 3);
            // One for each point, each inner knot and each span at least.
            assert!(units >= 3 * n, "{n}: {units}");
            // twice the spans, twice the units but for 21 that no span adds: the loop, the uses, the ends' knots
            assert!(units + 21 >= 2 * before, "{n}: {units} {before}");
            before = units;
            for most in 0..asked {
                assert!(read(&b, most).0.is_err(), "{most} of {asked}");
            }
        }
    }

    /// A side that is one Bezier of any degree along it, weighted or not, is read as the line it is;
    /// one that bows is read where a segment holds it: a polynomial up to degree 9, a conic.
    #[test]
    fn a_side_of_a_high_degree_is_read_where_it_is_a_line_or_a_segment_holds_it() {
        let square = polygon(&[(0., 0.), (9., 0.), (9., 9.), (0., 9.)]);
        let e = square
            .edges()
            .find(|e| {
                e.ends()
                    .iter()
                    .all(|&v| square.vertex(v).unwrap().point().y == 0.0)
            })
            .unwrap();
        let from = square.vertex(e.ends()[0]).unwrap().point().x;
        for p in [1, 2, 3, 4, 7, 9, 10, 14] {
            for weighted in [false, true] {
                for bow in [0.0, -2.0] {
                    let knots = [vec![0.0; p + 1], vec![1.0; p + 1]].concat();
                    let points = (0..=p)
                        .map(|i| {
                            let t = i as f64 / p as f64;
                            [(from - 9.0 * t).abs(), bow * 4.0 * t * (1.0 - t), 0.0]
                        })
                        .collect();
                    let weights = weighted.then(|| (0..=p).map(|i| 1.0 + (i % 2) as f64).collect());
                    let knots = KnotVector::new(p, knots).unwrap();
                    let curve = NurbsCurve::new(knots, points, weights).unwrap();
                    let b = square_with(&square, e.id(), curve);
                    let read = plane_region_loops(b.faces().next().unwrap(), 1e-6);
                    let lines = |l: &[Vec<Segment>]| {
                        l[0].iter()
                            .filter(|s| matches!(s, Segment::Line { .. }))
                            .count()
                    };
                    let said = read.map(|l| (l[0].len(), lines(&l)));
                    let want = match (bow == 0.0 || p == 1, weighted, p) {
                        // (a line of degree 2 or 3 stays the span it was, the region's to read)
                        (true, false, 2 | 3) | (false, false, ..=9) | (false, true, 2) => {
                            Some((4, 3))
                        }
                        (true, ..) => Some((4, 4)),
                        _ => None,
                    };
                    assert_eq!(said, want, "{p} {weighted} {bow}");
                }
            }
        }
    }

    /// A line of four fins run down and back is held whole against every other edge of the
    /// face, wherever its loop starts (row PF8251). Lengths are in resolutions: the outer loop's
    /// bottom is at 0, the line runs from (0, 0) to (0, 100). A hole across it from (-10, 1.3) to
    /// (10, 2.7) at its foot, a hole 2 wide about it, one it ends in and one it touches are found;
    /// holes clear of it are not. A line the face alone uses stays in its loop.
    #[test]
    fn a_line_run_down_and_back_is_held_whole_wherever_its_loop_starts() {
        let res = Document::default().resolution();
        let tol = res.zone().mm();
        let at = |x: f64, y: f64| Point2::new(x * tol, y * tol);
        let corners = [
            at(0.0, 0.0),
            at(200.0, 0.0),
            at(200.0, 300.0),
            at(-200.0, 300.0),
            at(-200.0, 0.0),
        ];
        let tip = at(0.0, 100.0);
        // the loop's five sides from the line's foot round to it, then the line up and back
        let walk = |shared: bool, start: usize| {
            let use_of = |edge, shared, ends: [u32; 2], a, b| Walked {
                edge: EdgeId::from_raw(edge),
                shared,
                ends: ends.map(VertexId::from_raw),
                piece: vec![Segment::line(a, b)],
            };
            let mut uses: Vec<Walked> = (0..5_u32)
                .map(|i| {
                    let (a, b) = (i as usize, (i as usize + 1) % 5);
                    use_of(i, true, [i, (i + 1) % 5], corners[a], corners[b])
                })
                .collect();
            uses.push(use_of(9, shared, [0, 7], corners[0], tip));
            uses.push(use_of(9, shared, [7, 0], tip, corners[0]));
            uses.rotate_left(start);
            uses
        };
        let holds = |start: usize, holes: &[[f64; 4]]| {
            let UvLoops {
                mut loops, lines, ..
            } = fold_lines(vec![walk(true, start)], tol).unwrap();
            assert_eq!((loops.len(), loops[0].len(), lines.len()), (1, 5, 1));
            let holes = holes
                .iter()
                .map(|&[x0, y0, x1, y1]| {
                    let c = [at(x0, y0), at(x1, y0), at(x1, y1), at(x0, y1)];
                    (0..4)
                        .map(|i| Segment::line(c[i], c[(i + 1) % 4]))
                        .collect()
                })
                .collect();
            Region::new(loops.remove(0), holes, res)
                .unwrap()
                .holds_lines(&lines)
        };
        // 6 starts the loop at the line's far end
        for start in 0..7 {
            assert!(holds(start, &[]), "{start}");
            assert!(holds(start, &[[-30.0, 20.0, -5.0, 60.0]]), "{start}");
            assert!(holds(start, &[[-30.0, 105.0, 30.0, 120.0]]), "{start}");
            for hole in [
                [-10.0, 1.3, 10.0, 2.7],
                [-1.0, 40.0, 1.0, 60.0],
                [-10.0, 40.0, 10.0, 60.0],
                [-10.0, 90.0, 10.0, 110.0],
                [0.5, 40.0, 10.0, 60.0],
            ] {
                assert!(!holds(start, &[hole]), "{start}: {hole:?}");
                let clear = [-30.0, 20.0, -15.0, 60.0];
                assert!(!holds(start, &[clear, hole]), "{start}: {hole:?}");
            }
            let own = fold_lines(vec![walk(false, start)], tol).unwrap();
            assert_eq!((own.loops[0].len(), own.lines.len()), (7, 0), "{start}");
        }
    }

    /// Two lines run down and back whose traces back start up to 0.9 resolutions from where the
    /// ones down end: the two ways down stay 1.5 apart, the two ways back cross. Neither is left
    /// out of the check; with the tips 10 apart both hold. Lengths as in the test above.
    #[test]
    fn two_lines_whose_ways_back_cross_do_not_hold() {
        let res = Document::default().resolution();
        let tol = res.zone().mm();
        let use_of = |edge, ends: [u32; 2], a: [f64; 2], b: [f64; 2]| Walked {
            edge: EdgeId::from_raw(edge),
            shared: true,
            ends: ends.map(VertexId::from_raw),
            piece: vec![Segment::line(
                Point2::new(a[0] * tol, a[1] * tol),
                Point2::new(b[0] * tol, b[1] * tol),
            )],
        };
        // the tips of the ways down at -x and x, those of the ways back `off` further in
        let holds = |x: f64, off: f64, start: usize| {
            let (l, r) = ([-10.0, 0.0], [10.0, 0.0]);
            let corners = [[200.0, 0.0], [200.0, 300.0], [-200.0, 300.0], [-200.0, 0.0]];
            let mut uses = vec![
                use_of(0, [3, 4], corners[3], l),
                use_of(1, [4, 5], l, [-x, 100.0]),
                use_of(1, [5, 4], [off - x, 100.0], l),
                use_of(2, [4, 6], l, r),
                use_of(3, [6, 7], r, [x, 100.0]),
                use_of(3, [7, 6], [x - off, 100.0], r),
                use_of(4, [6, 0], r, corners[0]),
                use_of(5, [0, 1], corners[0], corners[1]),
                use_of(6, [1, 2], corners[1], corners[2]),
                use_of(7, [2, 3], corners[2], corners[3]),
            ];
            uses.rotate_left(start);
            let UvLoops {
                mut loops, lines, ..
            } = fold_lines(vec![uses], tol).unwrap();
            assert_eq!((loops[0].len(), lines.len()), (6, 2));
            Region::new(loops.remove(0), Vec::new(), res)
                .unwrap()
                .holds_lines(&lines)
        };
        for start in 0..10 {
            assert!(!holds(0.75, 0.9, start), "{start}");
            assert!(holds(0.75, 0.0, start), "{start}");
            assert!(holds(5.0, 0.9, start), "{start}");
        }
    }

    /// A loop that is nothing but a line run down and back, or that closes only with its line,
    /// keeps it, and both callers refuse it by name: it is not left unchecked.
    #[test]
    fn a_loop_that_needs_its_line_keeps_it_and_is_refused() {
        let res = Document::default().resolution();
        let tol = res.zone().mm();
        let use_of = |edge, ends: [u32; 2], a: [f64; 2], b: [f64; 2]| Walked {
            edge: EdgeId::from_raw(edge),
            shared: true,
            ends: ends.map(VertexId::from_raw),
            piece: vec![Segment::line(
                Point2::new(a[0] * tol, a[1] * tol),
                Point2::new(b[0] * tol, b[1] * tol),
            )],
        };
        let tip = [0.0, 100.0];
        let line = || {
            vec![
                use_of(0, [0, 1], [0.0, 0.0], tip),
                use_of(0, [1, 0], tip, [0.0, 0.0]),
            ]
        };
        let mut gap = line();
        gap.extend([
            use_of(1, [0, 2], [0.9, 0.0], [200.0, 0.0]),
            use_of(2, [2, 3], [200.0, 0.0], [0.0, 300.0]),
            use_of(3, [3, 0], [0.0, 300.0], [-0.9, 0.0]),
        ]);
        for (uses, n) in [(line(), 2), (gap, 5)] {
            let read = || fold_lines(vec![uses.clone()], tol).unwrap();
            assert_eq!((read().loops[0].len(), read().lines.len()), (n, 0));
            assert_refused(&read, res);
        }
    }

    /// Both callers of [`uv_loops`] refuse the face `read` gives, by name.
    fn assert_refused(read: &dyn Fn() -> UvLoops, res: Resolution) {
        let f = FaceId::from_raw(3);
        assert_eq!(
            crate::replace::uv_verdict(f, read(), res),
            Verdict::Refused(ReplaceRefusal::LoopCrossesItself { face: f })
        );
        let err = crate::extend::uv_holds(f, read(), res).unwrap_err();
        assert_eq!(err, ExtendRefusal::Crosses(f).into());
    }

    /// A way back that ends across the side its line leaves, 0.9 resolutions past the foot,
    /// crosses that side 12.4 along it, past what the joint forgives, though the line itself
    /// only shares the foot with it: both callers refuse it, wherever the loop starts. Back on
    /// the way down exactly, and square to the side as far off, it holds.
    #[test]
    fn a_way_back_across_the_side_its_line_leaves_is_refused() {
        let res = Document::default().resolution();
        let tol = res.zone().mm();
        let at = |p: [f64; 2]| Point2::new(p[0] * tol, p[1] * tol);
        let foot = [0.0, 0.0];
        let read = |tip: [f64; 2], back: [f64; 2], start: usize| {
            let corners = [
                foot,
                [200.0, 0.0],
                [200.0, 300.0],
                [-200.0, 300.0],
                [-200.0, 0.0],
            ];
            let use_of = |edge, ends: [u32; 2], a, b| Walked {
                edge: EdgeId::from_raw(edge),
                shared: true,
                ends: ends.map(VertexId::from_raw),
                piece: vec![Segment::line(at(a), at(b))],
            };
            let mut uses: Vec<Walked> = (0..5_u32)
                .map(|i| {
                    let (a, b) = (i as usize, (i as usize + 1) % 5);
                    use_of(i, [i, (i + 1) % 5], corners[a], corners[b])
                })
                .collect();
            uses.push(use_of(9, [0, 7], foot, tip));
            uses.push(use_of(9, [7, 0], tip, back));
            uses.rotate_left(start);
            let read = fold_lines(vec![uses], tol).unwrap();
            assert_eq!((read.loops[0].len(), read.lines.len()), (5, 1), "{start}");
            read
        };
        let f = FaceId::from_raw(3);
        for start in 0..7 {
            assert_refused(&|| read([150.0, 10.0], [0.0, -0.9], start), res);
            for (tip, back) in [([150.0, 10.0], foot), ([0.0, 100.0], [0.0, -0.9])] {
                let held = crate::replace::uv_verdict(f, read(tip, back, start), res);
                assert_eq!(held, Verdict::Holds, "{start}: {tip:?}");
                crate::extend::uv_holds(f, read(tip, back, start), res).unwrap();
            }
        }
    }

    fn verdict(corners: &[(f64, f64)]) -> BoxVerdict {
        let body = polygon(corners);
        let face = body.faces().next().unwrap();
        uv_boxes_apart(face, body.resolution().zone().mm(), &Stop::new()).unwrap()
    }

    #[test]
    fn tilted_rims_clear_as_a_band_only_with_room_between_their_boxes() {
        use scx_brep::op::PlainCx;
        use scx_num::units::Length;

        let doc = Document::default();
        let zone = doc.resolution().zone().mm();
        let mut plain = PlainCx::new();
        // Both caps turn in one move. On the short cylinder the rims
        // still stand apart but their height ranges overlap.
        for (height, clear) in [(10.0, true), (1.0, false)] {
            let bar = scx_make::cylinder(
                &Frame::WORLD,
                Length::from_mm(5.0),
                Length::from_mm(height),
                &mut plain.cx(&doc),
            )
            .unwrap();
            let turn = crate::Motion::Rotate {
                point: Point3::new(0.0, 0.0, 0.5 * height),
                axis: Vec3::X.normalized().unwrap(),
                angle: PI / 12.0,
            };
            let done = crate::move_faces(
                &bar.body,
                &[bar.faces.top, bar.faces.bottom],
                turn,
                &mut plain.cx(&doc),
            )
            .unwrap();
            let wall = done.body.face(bar.faces.wall).unwrap();
            let period = wall.surface().domain().u.period().unwrap();
            assert_eq!(band_apart(wall, uv_scale(wall), period, zone), clear);
            assert_eq!(
                uv_boxes_apart(wall, zone, &Stop::new()),
                Ok(BoxVerdict::Apart)
            );
            let stop = Stop::new();
            stop.set();
            assert_eq!(uv_boxes_apart(wall, zone, &stop), Err(Stopped));
        }
    }

    #[test]
    fn only_strictly_advancing_directions_count() {
        // With y in [-1, 1] and x in [1, 2], only (1, 0), (2, 1) and
        // (2, -1) always advance. The diagonals can reach zero.
        let y = Ivl::new(-1.0, 1.0);
        let forward = advance_mask(Vec2::new(Ivl::new(1.0, 2.0), y));
        let back = advance_mask(Vec2::new(Ivl::new(-2.0, -1.0), y));
        assert_eq!(forward, 1 | (1 << 1) | (1 << 15));
        assert_eq!(back, forward.rotate_left(8));
        assert_eq!(advance_mask(Vec2::new(y, y)), 0);
    }

    /// Halves run in the loop's order whichever way the edge is used, keep the whole periods
    /// their piece was lifted by, and join each other; the joint after a piece stays its own.
    #[test]
    fn a_halved_piece_keeps_its_order_its_lift_and_its_joint() {
        let line = Line2::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap();
        let curve = Curve2::Line(line);
        let ring = |b: f64| Ring {
            pieces: [(false, 0.0), (true, 2.0 * PI), (false, -2.0 * PI)]
                .into_iter()
                .map(|(rev, by)| {
                    let (e, off) = (EdgeId::from_raw(0), Vec2::new(by, 0.0));
                    piece(e, &curve, [1.0, b], rev, off, [1.0; 2], 0.0)
                })
                .collect(),
            joined: vec![false, true, false],
            turn: [0; 2],
        };
        let mut rings = [ring(2.0)];
        assert!(bisect(
            &mut rings,
            vec![vec![true, true, false]],
            [1.0; 2],
            0.0
        ));
        let got: Vec<_> = rings[0]
            .pieces
            .iter()
            .map(|p| (p.a, p.b, p.rev, p.off.x))
            .collect();
        let want = [
            (1.0, 1.5, false, 0.0),
            (1.5, 2.0, false, 0.0),
            (1.5, 2.0, true, 2.0 * PI),
            (1.0, 1.5, true, 2.0 * PI),
            (1.0, 2.0, false, -2.0 * PI),
        ];
        assert_eq!(got, want);
        assert_eq!(rings[0].joined, [true, false, true, true, false]);
        for p in &rings[0].pieces {
            assert!(p.bx.x0 <= p.a + p.off.x && p.b + p.off.x <= p.bx.x1);
        }
        // No number lies between the ends: no halves, and so no proof.
        let mut thin = [ring(1.0_f64.next_up())];
        assert!(!bisect(
            &mut thin,
            vec![vec![true, false, false]],
            [1.0; 2],
            0.0
        ));
    }

    #[test]
    fn runs_through_the_seam_keep_both_directions() {
        let line = Line2::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap();
        let curve = Curve2::Line(line);
        let mut ring = Ring {
            pieces: [3, 1, 0, 2]
                .into_iter()
                .map(|mask| {
                    let mut p = piece(
                        EdgeId::from_raw(0),
                        &curve,
                        [0.0, 1.0],
                        false,
                        Vec2::new(0.0, 0.0),
                        [1.0; 2],
                        0.0,
                    );
                    p.mask = mask;
                    p
                })
                .collect(),
            joined: vec![true; 4],
            turn: [1, 0],
        };
        // One run from 3 to 0 and another from 0 to 1. Neither reaches
        // all the way from 3 to 1.
        assert_eq!(
            runs(&ring),
            [Some((-1, 1)), Some((0, 1)), None, Some((3, 4))]
        );
        for p in &mut ring.pieces {
            p.mask |= 4;
        }
        assert_eq!(runs(&ring), [Some((i64::MIN, i64::MAX)); 4]);
    }

    /// [`one_way`] as a walk over every piece from `from` on round to `to`.
    fn walked(ring: &Ring<'_>, from: usize, to: usize) -> bool {
        let n = ring.pieces.len();
        let tangent = |k: usize| {
            let p = &ring.pieces[k % n];
            Some((p.tan?, if p.rev { -1.0 } else { 1.0 }))
        };
        let unit_mid = |(d, s): (Vec2<Ivl>, f64)| {
            let v = Vec2::new(s * 0.5 * (d.x.lo + d.x.hi), s * 0.5 * (d.y.lo + d.y.hi));
            let l = v.length();
            (l > 0.0 && l.is_finite()).then(|| v * (1.0 / l))
        };
        let (Some(a), Some(b)) = (
            tangent(from).and_then(unit_mid),
            tangent(to).and_then(unit_mid),
        ) else {
            return false;
        };
        let w = a + b;
        let span = (to + n - from) % n;
        (0..=span).all(|step| {
            let k = from + step;
            (step == span || ring.joined[k % n])
                && tangent(k).is_some_and(|(d, s)| {
                    (Ivl::from(s * w.x) * d.x + Ivl::from(s * w.y) * d.y).lo > 0.0
                })
        })
    }

    /// The tree answers as the walk does for every two pieces: rings of every size to 40, turning
    /// a little or a lot, used either way, some with a broken joint, some with a tangent of no
    /// bound or none at all.
    #[test]
    fn a_stretch_is_one_way_by_the_tree_where_it_is_piece_by_piece() {
        let line = Line2::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap();
        let curve = Curve2::Line(line);
        let mut seed = 8318_u64;
        // a number in 0..1, the same ones each run
        let mut any = || {
            seed = seed.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1);
            f64::from(u32::try_from(seed >> 32).unwrap()) / f64::from(u32::MAX)
        };
        let mut seen = [0; 2];
        for round in 0..240 {
            let n = 1 + round % 40;
            let turn = [0.02, 0.2, 1.0][round % 3];
            let width = [0.0, 1e-3, 0.3][round / 3 % 3];
            let mut angle = 6.0 * any();
            let mut ring = Ring {
                pieces: Vec::new(),
                joined: Vec::new(),
                turn: [0; 2],
            };
            for _ in 0..n {
                angle += turn * (any() - 0.3);
                let rev = any() < 0.5;
                let long = if rev { -1.0 } else { 1.0 } * fmath::powf(10.0, 6.0 * any() - 3.0);
                let mut p = piece(
                    EdgeId::from_raw(0),
                    &curve,
                    [0.0, 1.0],
                    rev,
                    Vec2::new(0.0, 0.0),
                    [1.0; 2],
                    0.0,
                );
                let about = |x: f64| Ivl::new(x - width * long.abs(), x + width * long.abs());
                p.tan = Some(Vec2::new(
                    about(long * fmath::cos(angle)),
                    about(long * fmath::sin(angle)),
                ));
                if round % 5 == 4 && any() < 0.05 {
                    let end = [f64::INFINITY, f64::NAN][usize::from(any() < 0.5)];
                    p.tan = (any() < 0.5).then(|| Vec2::new(Ivl::new(1.0, end), Ivl::from(0.5)));
                }
                ring.pieces.push(p);
                ring.joined.push(round % 4 != 3 || any() < 0.9);
            }
            let tree = Tangents::new(&ring);
            for from in 0..n {
                for to in 0..n {
                    let want = walked(&ring, from, to);
                    let got = one_way(&ring, &tree, from, to);
                    assert_eq!(got, want, "ring {round}, {from} to {to} of {n}");
                    seen[usize::from(want)] += 1;
                }
            }
        }
        assert!(seen.iter().all(|&k| k > 10_000), "{seen:?}");
    }

    /// The tree gives every two pieces whose boxes meet once, and leaves out only some of one run:
    /// crowded rings of every size to 40, open and turning round, seen in place, moved, and
    /// against another ring.
    #[test]
    fn the_boxes_that_meet_are_the_same_by_the_tree() {
        let line = Line2::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap();
        let curve = Curve2::Line(line);
        let mut seed = 1_u64;
        let mut any = |n: u64| -> usize {
            seed = seed.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1);
            usize::try_from((seed >> 32) % n).unwrap()
        };
        let whole = |k: usize| f64::from(u32::try_from(k).unwrap());
        let mut ring = |n: usize, turn: i64| {
            let pieces = (0..n).map(|k| {
                let off = Vec2::new(0.0, 0.0);
                let mut p = piece(
                    EdgeId::from_raw(0),
                    &curve,
                    [0.0, 1.0],
                    false,
                    off,
                    [1.0; 2],
                    0.0,
                );
                let (x0, y0) = (whole(any(12)), whole(any(6)));
                p.bx = Bx {
                    x0,
                    x1: x0 + whole(any(3)),
                    y0,
                    y1: y0 + whole(any(3)),
                };
                // runs of some length, now and then a piece on none
                p.mask = [1, 3, 2][k / 9 % 3] * u16::from(any(12) != 0);
                p.tan = None;
                p
            });
            Ring {
                pieces: pieces.collect(),
                joined: (0..n).map(|k| k % 23 != 22).collect(),
                turn: [turn, 0],
            }
        };
        let (mut left, mut kept) = (0, 0);
        for n in 1..=40 {
            let rings = [ring(n, 0), ring(n, 1), ring(41 - n, 0)];
            for (x, y, s) in [
                (0, 0, 0),
                (1, 1, 0),
                (1, 1, 1),
                (1, 1, -1),
                (0, 0, 1),
                (0, 2, 0),
            ] {
                let (a, b) = (&rings[x], &rings[y]);
                let (ra, rb) = (runs(a), runs(b));
                let by = 5.0 * f64::from(i32::try_from(s).unwrap());
                let (ta, tb) = (Boxes::new(a, &ra), Boxes::new(b, &rb));
                let sides = Sides {
                    trees: [&ta, &tb],
                    by: Vec2::new(by, 0.0),
                    laps: (x == y).then(|| laps(a.turn, [s, 0])).flatten(),
                    same: x == y && s == 0,
                };
                let mut got = BTreeSet::new();
                let met = &mut |i: usize, j: usize| {
                    assert!(got.insert((i, j)), "{i} and {j} twice");
                    Ok(())
                };
                sides.meet([1, 1], &Stop::new(), met).unwrap();
                for (i, p) in a.pieces.iter().enumerate() {
                    let from = if sides.same { i + 1 } else { 0 };
                    for (j, q) in b.pieces.iter().enumerate().skip(from) {
                        let (p, q) = (p.bx, q.bx);
                        let meet =
                            p.x0 <= q.x1 + by && q.x0 + by <= p.x1 && p.y0 <= q.y1 && q.y0 <= p.y1;
                        let found = got.remove(&(i, j));
                        assert!(meet || !found, "{i} and {j} of {n} do not meet");
                        kept += u32::from(found);
                        if meet && !found {
                            let cell = OnceCell::new();
                            assert!(
                                x == y && along(a, &ra, &cell, [i, j], [s, 0]) == Along::OneRun
                            );
                            left += 1;
                        }
                    }
                }
                assert!(got.is_empty(), "{got:?} of {n}");
            }
        }
        assert!(left > 500 && kept > 500, "{left} left out, {kept} kept");
    }

    /// A set stop ends the reading, whatever the loop would be found to be.
    #[test]
    fn a_set_stop_ends_the_reading_of_a_loop() {
        let body = polygon(&[(0.0, 0.0), (20.0, 0.0), (20.0, 20.0)]);
        let face = body.faces().next().unwrap();
        let stop = Stop::new();
        assert_eq!(uv_boxes_apart(face, 1e-5, &stop), Ok(BoxVerdict::Apart));
        stop.set();
        assert_eq!(uv_boxes_apart(face, 1e-5, &stop), Err(Stopped));
    }

    #[test]
    fn a_loop_that_comes_back_across_itself_is_found() {
        // An L of six edges: simple, its pieces apart along it, though no one direction
        // runs round it all.
        let l = [
            (0.0, 0.0),
            (20.0, 0.0),
            (20.0, 20.0),
            (10.0, 20.0),
            (10.0, 10.0),
            (0.0, 10.0),
        ];
        assert_eq!(verdict(&l), BoxVerdict::Apart);
        // The same with its inner corner pulled down through the bottom edge: the edge down
        // at x = 10 crosses the bottom edge at (10, 0), a loop coming back across itself.
        let crossed = [
            (0.0, 0.0),
            (20.0, 0.0),
            (20.0, 20.0),
            (10.0, 20.0),
            (10.0, -10.0),
            (0.0, -10.0),
        ];
        assert_eq!(verdict(&crossed), BoxVerdict::NearItself);
        // A sharp spike (a wedge of about 11 degrees at (20, 10)) is never read as the loop
        // crossing itself: its sides meet only at their corner (at worst it is unchecked,
        // a wedge under the runs' reach).
        let spike = [
            (0.0, 0.0),
            (10.0, 0.0),
            (10.0, 9.0),
            (20.0, 10.0),
            (10.0, 11.0),
            (10.0, 20.0),
            (0.0, 20.0),
        ];
        assert_ne!(verdict(&spike), BoxVerdict::NearItself);
    }

    /// A square's loop and a hole of two circles of radius 0.07 through the vertex at the
    /// origin, the second's centre turned `a` from opposite the first's.
    fn two_circles(a: f64) -> Lobes {
        let side = [(-1.0, -1.0), (1.0, -1.0), (1.0, 1.0), (-1.0, 1.0)];
        let at = |i: usize| Point2::new(side[i % 4].0, side[i % 4].1);
        let square = (0..4).map(|i| (Segment::line(at(i), at(i + 1)), None));
        let o = Point2::new(0.0, 0.0);
        let (s, c) = fmath::sin_cos(a);
        let v = Some(VertexId::from_raw(0));
        let round = |x: f64, y: f64| {
            let centre = Point2::new(0.07 * x, 0.07 * y);
            vec![(Segment::arc(centre, o, o, Sense::Reversed), v)]
        };
        Lobes {
            lobes: vec![square.collect(), round(-1.0, 0.0), round(c, s)],
            from: vec![0, 1, 1],
            legs: BTreeMap::new(),
            accuracy: BTreeMap::new(),
            frame: Frame::WORLD,
        }
    }

    #[test]
    fn lobes_touching_at_a_vertex_hold_and_crossing_ones_are_refused() {
        use crate::error::{LocalError, LocalRefusal};
        use crate::replace::{ReplaceRefusal, touches_hold};
        let res = Document::default().resolution();
        let f = FaceId::from_raw(0);
        // Tangent there, and within the zone of it: the circles cross at the vertex and again
        // `2 r sin(a / 2)` on, `r (1 - cos(a / 2))` deep.
        for a in [0.0, 1e-3, -1e-3] {
            assert!(touches_hold(f, &two_circles(a), res).is_ok(), "turned {a}");
        }
        // 1e-4 deep and more.
        for a in [0.11, -0.11, 0.5, 2.0] {
            let got = touches_hold(f, &two_circles(a), res);
            assert!(
                matches!(
                    got,
                    Err(LocalError::Refused(LocalRefusal::Replace(
                        ReplaceRefusal::LoopCrossesItself { .. }
                    )))
                ),
                "turned {a}: {got:?}"
            );
        }
    }

    /// [`two_circles`] tangent at the vertex, with the corners of the passes read from their
    /// circles: the first of radius `0.07 + d` about `(0, -0.07)`, which stands `d` off the
    /// vertex, the second of radius 0.07 about `(0, 0.07)`, through it.
    fn two_circles_off(d: f64) -> Lobes {
        let leg = |at: Point2, dir: f64, k: f64, r: f64, lp: usize| Leg {
            at,
            dir: Vec2::new(dir, 0.0),
            k,
            len: TAU * r,
            exact: true,
            lp,
        };
        let (ra, rb) = (0.07 + d, 0.07);
        let (pa, pb) = (Point2::new(0.0, d), Point2::new(0.0, 0.0));
        // Along the top of the lower circle the leg going `+x` turns right; along the bottom
        // of the upper one, left.
        let a = [
            leg(pa, -1.0, 1.0 / ra, ra, 1),
            leg(pa, 1.0, -1.0 / ra, ra, 1),
        ];
        let b = [
            leg(pb, -1.0, -1.0 / rb, rb, 2),
            leg(pb, 1.0, 1.0 / rb, rb, 2),
        ];
        let mut lobes = two_circles(0.0);
        lobes.legs.insert(VertexId::from_raw(0), [a, b].concat());
        lobes
    }

    #[test]
    fn corners_whose_curves_cross_past_the_zone_are_refused() {
        use crate::replace::ReplaceRefusal as R;
        let zone = Document::default().resolution().zone().mm();
        // A lens past the zone, which the cut misses up to about four zones (PF781).
        for d in [1.01, 2.0, 3.0, 4.5, 10.0].map(|x| x * zone) {
            assert!(
                matches!(refused(&two_circles_off(d)), Some(R::LoopsCross { .. })),
                "d {d}"
            );
        }
        // Within the zone, the two crossings are a double root within the rounding, a
        // touch: left to the cut, which holds it. Apart, they do not cross.
        for d in [0.0, f64::EPSILON, 0.5 * zone, -zone, -0.01] {
            assert_eq!(refused(&two_circles_off(d)), None, "d {d}");
        }
        // Legs read from end jets count only within the cut's reach.
        let jets = |d: f64| {
            let mut l = two_circles_off(d);
            for leg in l.legs.values_mut().flatten() {
                leg.exact = false;
            }
            l.legs_cross(zone, 4.0 * zone)
        };
        assert_eq!(jets(3.0 * zone), Some(false));
        assert_eq!(jets(5.0 * zone), None);
    }

    /// A lens past the zone but within the vertex's recorded accuracy is a touch, as the
    /// walls are held to touch only within it (#24992: a boolean's touch of two pins a hair
    /// into each other); past the accuracy it crosses as before.
    #[test]
    fn a_lens_within_the_vertexs_accuracy_is_a_touch() {
        use crate::replace::ReplaceRefusal as R;
        let zone = Document::default().resolution().zone().mm();
        let held = |d: f64, acc: f64| {
            let mut l = two_circles_off(d);
            l.accuracy.insert(VertexId::from_raw(0), acc);
            refused(&l)
        };
        assert_eq!(held(1.5 * zone, 2.0 * zone), None);
        assert_eq!(held(1.9 * zone, 2.0 * zone), None);
        assert!(matches!(
            held(3.0 * zone, 2.0 * zone),
            Some(R::LoopsCross { .. })
        ));
        // An accuracy under the zone reads as the zone.
        assert!(matches!(
            held(1.5 * zone, 0.5 * zone),
            Some(R::LoopsCross { .. })
        ));
    }

    /// The rims of two bosses `d` into each other, the vertex taken to one of the two points
    /// where they cross (as a move takes it): circles of radius `0.07 + d` about `(0, -0.07)`
    /// and 0.07 about `(0, 0.07)`, each pass coming in by one and leaving by the other.
    fn rims_crossing_at_the_vertex(d: f64) -> Lobes {
        let (ca, ra) = (Point2::new(0.0, -0.07), 0.07 + d);
        let (cb, rb) = (Point2::new(0.0, 0.07), 0.07);
        let y = (ra * ra - rb * rb) / 0.28;
        let at = Point2::new((rb * rb - (y - 0.07) * (y - 0.07)).sqrt(), y);
        // Both ways round each circle from the vertex.
        let legs = |c: Point2, r: f64| {
            let t = (at - c) * (1.0 / r);
            [1.0, -1.0].map(|turn| Leg {
                at,
                dir: Vec2::new(-t.y, t.x) * turn,
                k: turn / r,
                len: TAU * r,
                exact: true,
                lp: 1,
            })
        };
        let mut lobes = two_circles(0.0);
        lobes
            .legs
            .insert(VertexId::from_raw(0), [legs(ca, ra), legs(cb, rb)].concat());
        lobes
    }

    #[test]
    fn rims_crossing_at_the_vertex_and_again_are_refused() {
        let zone = Document::default().resolution().zone().mm();
        for d in [1.01, 2.0, 4.0].map(|x| x * zone) {
            assert_eq!(
                rims_crossing_at_the_vertex(d).legs_cross(zone, 4.0 * zone),
                Some(true),
                "d {d}"
            );
        }
        // The double root within the zone is a touch, left to the cut.
        for d in [0.5 * zone, 0.99 * zone] {
            assert_eq!(
                rims_crossing_at_the_vertex(d).legs_cross(zone, 4.0 * zone),
                None,
                "d {d}"
            );
        }
    }

    #[test]
    fn a_leg_reads_its_circle_and_where_it_crosses_another() {
        let zone = 1e-5;
        let r = 0.07;
        let up = Leg {
            at: Point2::new(0.0, 0.0),
            dir: Vec2::new(1.0, 0.0),
            k: 1.0 / r,
            len: 0.5 * TAU * r,
            exact: true,
            lp: 0,
        };
        let (c, got) = up.circle(zone).unwrap();
        assert!(c.distance(Point2::new(0.0, r)) < 1e-15 && (got - r).abs() < 1e-15);
        // A quarter turn on; the half turn's end; a point behind the vertex, past the leg.
        assert!((up.along(Point2::new(r, r), zone) - 0.25 * TAU * r).abs() < 1e-15);
        assert!(up.holds(Point2::new(0.0, 2.0 * r), zone));
        assert!(!up.holds(Point2::new(-r, r), zone));
        // A line a depth `h` into the circle crosses it at `+-sqrt(h (2 r - h))` about the foot.
        let h = 3e-5;
        let line = Leg {
            at: Point2::new(-1.0, h),
            dir: Vec2::new(1.0, 0.0),
            k: 0.0,
            len: 2.0,
            exact: true,
            lp: 0,
        };
        let (depth, qs) = lens(&up, &line, zone).unwrap();
        let x = (h * (2.0 * r - h)).sqrt();
        assert!((depth - h).abs() < 1e-17);
        assert!(
            qs.iter()
                .all(|q| (q.x.abs() - x).abs() < 1e-15 && (q.y - h).abs() < 1e-17)
        );
        // Two lines never make a lens; a radius whose centre rounds past the zone is a line.
        assert!(lens(&line, &line, zone).is_none());
        let flat = Leg { k: 1e-14, ..up };
        assert!(flat.circle(zone).is_none());
    }

    /// What `touches_hold` says of `lobes`, `None` where they hold.
    fn refused(lobes: &Lobes) -> Option<ReplaceRefusal> {
        use crate::error::{LocalError, LocalRefusal};
        let f = FaceId::from_raw(0);
        match crate::replace::touches_hold(f, lobes, Document::default().resolution()) {
            Ok(()) => None,
            Err(LocalError::Refused(LocalRefusal::Replace(r))) => Some(r),
            Err(e) => panic!("{e:?}"),
        }
    }

    #[test]
    fn wrong_loops_on_a_face_whose_loops_touch_are_refused() {
        use crate::replace::ReplaceRefusal as R;
        let circle = |x: f64, y: f64, radius: f64| {
            let centre = Point2::new(x, y);
            let sense = Sense::Reversed;
            vec![(Segment::circle(centre, radius, sense), None)]
        };
        // The touching circles, and one more hole: `(where, whether it is refused)`.
        for (what, hole, crosses) in [
            ("clear of both", circle(0.5, 0.5, 0.07), false),
            ("across a lobe", circle(0.1, 0.07, 0.05), true),
            ("in a lobe", circle(0.07, 0.0, 0.02), true),
            ("round both lobes", circle(0.0, 0.0, 0.5), true),
            ("outside the outer loop", circle(3.0, 0.0, 0.07), true),
            ("across the outer loop", circle(1.0, 0.0, 0.07), true),
            (
                "a hair inside a lobe",
                circle(0.14 + 0.0699, 0.0, 0.07),
                true,
            ),
        ] {
            let mut lobes = two_circles(0.0);
            lobes.lobes.push(hole);
            lobes.from.push(2);
            let got = refused(&lobes);
            let ok = match got {
                None => !crosses,
                Some(R::LoopsCross { .. }) => crosses,
                Some(_) => false,
            };
            assert!(ok, "{what}: {got:?}");
        }
        // Two loops, not one, that cross at their shared vertex.
        let mut two = two_circles(0.5);
        two.from = vec![0, 1, 2];
        assert!(matches!(refused(&two), Some(R::LoopsCross { .. })));
        // A lobe beyond the outer loop, and one the size of the cut: nothing to judge it by.
        let mut out = two_circles(0.0);
        out.lobes[0] = out.lobes[0]
            .iter()
            .map(|&(s, v)| match s {
                Segment::Line { start, end } => {
                    let by = Vec2::new(3.0, 0.0);
                    (Segment::line(start + by, end + by), v)
                }
                _ => (s, v),
            })
            .collect();
        assert!(matches!(refused(&out), Some(R::LoopsCross { .. })));
        let mut tiny = two_circles(0.0);
        let (o, v) = (Point2::new(0.0, 0.0), tiny.lobes[2][0].1);
        let centre = Point2::new(2e-5, 0.0);
        tiny.lobes[2] = vec![(Segment::arc(centre, o, o, Sense::Reversed), v)];
        assert!(matches!(refused(&tiny), Some(R::LoopsUnchecked { .. })));
    }

    /// A straight line over `[0, 1]` as a clamped spline of `spans` equal spans, its points where its
    /// knots' means are.
    fn long_line(degree: usize, spans: usize) -> NurbsCurve<2> {
        let inner = (1..spans).map(|i| i as f64 / spans as f64);
        let knots: Vec<f64> = core::iter::repeat_n(0.0, degree + 1)
            .chain(inner)
            .chain(core::iter::repeat_n(1.0, degree + 1))
            .collect();
        let mean = |i: usize| knots[i + 1..=i + degree].iter().sum::<f64>() / degree as f64;
        let points = (0..spans + degree).map(|i| [40.0 * mean(i), 3.0 * mean(i)]);
        let points = points.collect();
        NurbsCurve::new(KnotVector::new(degree, knots).unwrap(), points, None).unwrap()
    }

    /// The spans read of a long spline are paid as they are made: four times the spans, four times the
    /// units, no payment for more than a block, and a payment refused at any place ends the reading as that.
    #[test]
    fn a_long_spline_is_paid_as_it_is_read() {
        for (degree, sizes) in [
            (3, [64, 256, 1024]),
            (2, [64, 256, 1024]),
            (1, [2048, 8192, 32_768]),
        ] {
            for [a, b] in [[0.0, 1.0], [0.1003, 0.9007]] {
                let took = sizes.map(|spans| {
                    let n = long_line(degree, spans);
                    let (mut used, mut asked) = (0, 0);
                    let read = cubic_spans(&n, a, b, false, &mut |units| {
                        assert!((1..=AT_ONCE).contains(&units), "{units}");
                        used += units;
                        asked += 1;
                        Ok::<_, Infallible>(())
                    });
                    let read = read.unwrap().unwrap();
                    if a == 0.0 {
                        assert_eq!(read.len(), spans);
                    }
                    assert!(used >= spans, "{used} for {spans}");
                    for halt in (0..asked).step_by(1 + asked / 16) {
                        // the stop set once the reading is under way
                        let stop = Stop::new();
                        let budget = &mut Budget::unlimited();
                        let mut at = 0;
                        let read = cubic_spans(&n, a, b, false, &mut |units| {
                            if at == halt {
                                stop.set();
                            }
                            at += 1;
                            Meter::new(budget, &stop).spend(units)
                        });
                        assert!(matches!(read, Err(LocalError::Stopped)));
                        assert_eq!(at, halt + 1);
                    }
                    used
                });
                for w in took.windows(2) {
                    assert!(3 * w[0] <= w[1] && w[1] <= 5 * w[0], "{degree}: {took:?}");
                }
            }
        }
    }

    /// The spans are, to the bit, those of the knots inserted one after another, each on a curve of its
    /// own: of every degree read, and of a rational quadratic; with a knot raised or none.
    #[test]
    fn the_spans_are_those_of_one_knot_after_another() {
        for (degree, weighted) in (1..=MAX_BEZIER_DEGREE)
            .map(|p| (p, false))
            .chain([(2, true)])
        {
            for knots in [
                vec![],
                vec![0.2, 0.45, 0.7],
                vec![0.3, 0.3, 0.8],
                vec![1.0 / 3.0; degree],
            ] {
                if degree == 1 && knots.windows(2).any(|w| w[0] == w[1]) {
                    continue;
                }
                let mut all = vec![0.0; degree + 1];
                all.extend(&knots);
                all.extend(vec![1.0; degree + 1]);
                let count = all.len() - degree - 1;
                let points: Vec<[f64; 2]> = (0..count)
                    .map(|i| [i as f64 * 1.7, (i * i % 5) as f64 / 3.0])
                    .collect();
                let weights =
                    weighted.then(|| (0..count).map(|i| 1.0 + (i * 3 % 4) as f64 / 7.0).collect());
                let kv = KnotVector::new(degree, all).unwrap();
                let n = NurbsCurve::new(kv, points, weights).unwrap();
                let mut one = n.clone();
                for &t in &knots {
                    let have = one.knots().iter().filter(|&&k| k == t).count();
                    one = one.insert_knot(t, degree - have).unwrap();
                }
                let free = &mut |_| Ok::<_, Infallible>(());
                let read = cubic_spans(&n, 0.0, 1.0, true, free).unwrap().unwrap();
                let at = |i: usize| Point2::new(one.points()[i][0], one.points()[i][1]);
                assert_eq!(read.len() * degree + 1, one.points().len());
                for (k, seg) in read.iter().enumerate() {
                    let all: Vec<Point2> = (k * degree..=(k + 1) * degree).map(at).collect();
                    let want = match (all.as_slice(), one.weights()) {
                        (&[s, m, e], Some(w)) => {
                            let w = &w[k * degree..];
                            Segment::conic(s, m, e, w[1] / (w[0] * w[2]).sqrt()).unwrap()
                        }
                        (&[s, e], _) => Segment::line(s, e),
                        (&[s, m, e], _) => {
                            let third = |a: Point2| a + (m - a) * (2.0 / 3.0);
                            Segment::cubic(s, third(s), third(e), e)
                        }
                        (&[s, c1, c2, e], _) => Segment::cubic(s, c1, c2, e),
                        (all, _) => Segment::bezier(all).unwrap(),
                    };
                    assert_eq!(
                        *seg, want,
                        "degree {degree}, weighted {weighted}, {knots:?}"
                    );
                }
            }
        }
    }

    /// A Bezier span or a line whose end lies within the allowance of the use's vertex ends
    /// there (the region check reads a fitted edge to its recorded accuracy); one farther off,
    /// or a span of another kind, is left as it is.
    #[test]
    fn a_span_end_moves_onto_its_vertex_only_within_the_allowance() {
        let (a, b) = (Point2::new(0.0, 0.0), Point2::new(3.0, 0.0));
        let off = Point2::new(3.0, 1.5e-4);
        let mut cubic = Segment::Cubic {
            start: a,
            c1: Point2::new(1.0, 1.0),
            c2: Point2::new(2.0, 1.0),
            end: off,
        };
        onto(&mut cubic, false, b, 1e-4);
        assert_eq!(cubic.end(), off);
        onto(&mut cubic, false, b, 2e-4);
        assert_eq!(cubic.end(), b);
        assert_eq!(cubic.start(), a);
        let mut line = Segment::Line {
            start: Point2::new(-1e-4, 0.0),
            end: b,
        };
        onto(&mut line, true, a, 2e-4);
        assert_eq!(line.start(), a);
        let o = Point2::new(1.0, 0.0);
        let mut arc = Segment::arc(a, o, Point2::new(0.0, 1.0), Sense::Forward);
        onto(&mut arc, true, Point2::new(1.0, 1e-5), 1.0);
        assert_eq!(arc.start(), o);
    }

    /// PF1918: a hyperbola's arc and a parabola's, in a frame turned in the plane, either way
    /// round, are the plane's conic segment through their own points: the ends, the middle
    /// parameter's point at the segment's middle, and every point on the curve's equation.
    #[test]
    fn an_open_conic_s_arc_is_its_exact_conic_segment() {
        use scx_curve::{Hyperbola, Parabola};
        use scx_num::frame::Sense;
        use scx_num::units::Length;
        let fr = Frame::new(Point3::new(1.0, 2.0, 0.0), Vec3::Z, Vec3::X).unwrap();
        let own = Frame::new(
            Point3::new(-1.0, 0.5, 0.0),
            Vec3::Z,
            Vec3::new(0.6, 0.8, 0.0),
        )
        .unwrap();
        let local = |p: Point2| {
            let d = Point3::new(p.x, p.y, 0.0) + (fr.origin() - Point3::ORIGIN) - own.origin();
            (d.dot(own.x().as_vec()), d.dot(own.y().as_vec()))
        };
        let (t0, t1) = (-0.3, 1.1);
        for sense in [Sense::Forward, Sense::Reversed] {
            let h = Hyperbola::new(own, Length::from_mm(2.0), Length::from_mm(3.0), sense).unwrap();
            let p = Parabola::new(own, Length::from_mm(1.5), sense).unwrap();
            for (curve, on) in [
                (
                    Curve::Hyperbola(h),
                    &(|(x, y): (f64, f64)| x * x / 4.0 - y * y / 9.0 - 1.0)
                        as &dyn Fn((f64, f64)) -> f64,
                ),
                (Curve::Parabola(p), &|(x, y): (f64, f64)| y * y - 6.0 * x),
            ] {
                for (a, b) in [(t0, t1), (t1, t0)] {
                    let seg =
                        open_conic_arc(&curve, [curve.point(a), curve.point(b)], &fr).unwrap();
                    let at = |t: f64| plane_point(&fr, curve.point(t));
                    assert!(seg.start().distance(at(a)) < 1e-12);
                    assert!(seg.end().distance(at(b)) < 1e-12);
                    assert!(
                        seg.point_at(0.5).distance(at(0.5 * (a + b))) < 1e-12,
                        "{curve:?}"
                    );
                    for k in 0..=8 {
                        let q = seg.point_at(f64::from(k) / 8.0);
                        assert!(on(local(q)).abs() < 1e-11, "{curve:?} {k}");
                    }
                }
            }
        }
    }

    /// [`net_height`] along z, with nothing charged.
    fn unpaid(net: &NurbsSurface<3>, trim: Extent2d, o: Point3) -> Option<f64> {
        let mut free = |_| Ok::<(), Infallible>(());
        let Ok(height) = net_height(net, trim, o, Vec3::Z, &mut free);
        height
    }

    /// The parabola of heights 0, 0.9, 0 over u from 0 to 1, in units of the tolerance, is flat to it
    /// there with a level middle. Half as far again on it stands at -1.35, which its own points do
    /// not say; so a trim that runs there is not flat. Weights that are one number change
    /// nothing, and weights that come to nothing on the way leave no bound.
    #[test]
    fn a_net_is_held_flat_over_all_of_its_trim() {
        const T: f64 = 1e-6;
        let net = |weights: Option<[f64; 3]>| {
            let u = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
            let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
            let rows = [(0.0, 0.0), (0.5, 0.9 * T), (1.0, 0.0)];
            let points = rows.iter().flat_map(|&(x, z)| [[x, 0.0, z], [x, 1.0, z]]);
            let points = Net::new(3, 2, points.collect()).unwrap();
            let weights =
                weights.map(|w| Net::new(3, 2, w.iter().flat_map(|&w| [w, w]).collect()).unwrap());
            NurbsSurface::new(u, v, points, weights).unwrap()
        };
        let height = |net: &NurbsSurface<3>, u: f64| {
            let trim = Extent2d::from_bounds(0.0, 0.0, u, 1.0).unwrap();
            unpaid(net, trim, Point3::ORIGIN)
        };
        // The figures' own roundings, the enclosure's among them: under ten operations, each two
        // roundings wide at most.
        let near = 20.0 * f64::EPSILON;
        for (net, w) in [(net(None), 1.0), (net(Some([2.0; 3])), 2.0)] {
            assert!((height(&net, 1.0).unwrap() - 0.9 * T).abs() <= 0.9 * T * near);
            // Each point run on is within `off` of the exact one, which the height counts in: once
            // for the point and once more for the reading, over a weight that may be less by it.
            let trim = Extent2d::from_bounds(0.0, 0.0, 1.5, 1.0).unwrap();
            let (_, off) = net.extended_bounded(trim).unwrap();
            let most = (w * 1.35 * T + 2.0 * off) / (w - off);
            let run_on = height(&net, 1.5).unwrap();
            assert!(run_on >= 1.35 * T * (1.0 - near), "{run_on:e}");
            assert!(run_on <= most * (1.0 + near), "{run_on:e} {off:e}");
        }
        assert!(height(&net(Some([1.0, 1.0, 0.1])), 1.0).is_some());
        assert_eq!(height(&net(Some([1.0, 1.0, 0.1])), 1.5), None);
    }

    /// Far from the origin a weighted point's own rounding is over the zone: the points of a net all
    /// at one height, times their weights, are stored off it, and the height says by how much.
    #[test]
    fn a_far_net_is_no_flatter_than_its_stored_points() {
        let far = f64::from(1_u32 << 19) * f64::from(1_u32 << 19) + 1.0;
        let u = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let points = [0.0, 0.5, 1.0].iter();
        let points = points.flat_map(|&x| [[x, 0.0, far], [x, 1.0, far]]);
        let points = Net::new(3, 2, points.collect()).unwrap();
        let weights = Net::new(3, 2, vec![1.1, 1.1, 1.4, 1.4, 1.1, 1.1]).unwrap();
        let net = NurbsSurface::new(u, v, points, Some(weights)).unwrap();
        let trim = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
        let height = unpaid(&net, trim, Point3::new(0.0, 0.0, far)).unwrap();
        // The stored numerator at u = 0 less the exact 1.1 far, over 1.1, in whole numbers.
        let want = 2.219_460_227_280_801_6e-5;
        assert!(
            (want..=want * (1.0 + 1e-12)).contains(&height),
            "{height:e}"
        );
    }
}
