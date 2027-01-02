// Written for solidcorex. Apache-2.0.
//! The blended revolve: a planar region turned about an axis in its plane while it changes
//! into a second region, the section at the start the first region and at the end the
//! second (the pin's `sweep::blended_revolve`, new at 303f928276). A revolve whose section
//! grows or shrinks round its turn: a weld bead wrapping an outside corner from one bead's
//! section to another's, a rim that thickens round a bend.
//!
//! Both regions are given in the meridian half-plane, as a [`revolve`](crate::revolve)'s
//! is: in the frame's `x, y` plane, a point `(x, y)` at radius `x` from the axis (the frame's
//! y axis through its origin) and height `y` along it. The first is placed at angle zero, the
//! second at `angle` (right-handed about the axis, as [`turned_about_y`] turns the frame).
//! The pin takes the two profiles as curves in space and reads them back into their
//! half-planes within a tolerance; here they are given in the half-plane, so nothing is read
//! back and there is no tolerance to give.
//!
//! **The definition** (the pin's). Segment `i` of each loop of the first region pairs with
//! segment `i` of the same loop of the second: each segment's exact NURBS form (a line's
//! degree 1 form, an arc's or a circle's rational quadratic pieces of at most a quarter turn,
//! the others' forms as [`extrude`](crate::extrude) makes them), the lower degree raised,
//! the knots read on each curve's own interval scaled to `[0, 1]`. Each control point is read
//! as its radius `r`, its height `h` and its weight `w` over its curve's first weight (a
//! rational curve's weights scaled alike are the same curve). The wall of a pair is the
//! tensor product of the curve (`u`, across) and a turn of rational quadratic arcs (`v`,
//! along), each arc at most a quarter turn within its rounding (`n` spans of half angle `a`): its control column
//! `j` (of `2 n + 1`) is at the turn `j a`, its `r`, `h` and `w` the first region's moved
//! `j / 2n` of the way to the second's, the middle column of each span `r / cos(a)` out with
//! its weight times `cos(a)`, and each joint of two spans the homogeneous midpoint of its two
//! middle neighbours (weighted by their weights), so the wall stays tangent-continuous there
//! where the weights change round the turn. The first and last columns are the two regions'
//! own control points, so the walls end exactly on the caps. Where the two regions are the
//! same the wall is the revolve of the segment exactly; otherwise it is this surface, a
//! definition, not an approximation of another.
//!
//! Two walls meet along the turn of the vertex their segments share. Each curve's first
//! weight is 1 once divided out, so the turn of a segment's start is the same whatever the
//! segment; that of its end is the same where its last weight over its first is the same in
//! both regions, which is asked of every pair (a pair whose end weights keep different
//! ratios would sweep its end on another turn than the segment after it, and the walls would
//! part along the seam).
//!
//! **On the axis.** A control point within the resolution of the axis is on it (its radius
//! 0), and one whose radius is 0 at both ends and whose heights are within the resolution
//! of each other stays at the first's height: a vertex on the axis is a pole of the walls
//! beside it. A pair whose control points are all on the axis sweeps a stretch of the axis
//! and makes no wall (the pin's, and its screw sweep's, #23809): the stitch joins the walls
//! and caps beside it along the axis, cutting their edges there at each other's vertices.
//!
//! **Built as the pin builds it**: every wall is a face of its own ([`nurbs_sheet`]), each cap
//! the region placed at its end of the turn ([`sheet`]), and the faces are stitched into one
//! solid ([`scx_stitch::stitch`]), which orients them by the certified volume's sign.
//!
//! **Refused**: an angle not within `(0, 2 pi)` ([`Refusal::Turn`]); regions of different
//! loops or segment counts, or whose loops the region turned one way in one and not in the
//! other ([`BlendedFault::Loops`]); a pair that does not pair up, another knot layout or end
//! weights in another ratio ([`BlendedFault::Pair`]); a region reaching more than the
//! resolution behind the axis ([`Refusal::CrossesAxis`]); regions wholly on the axis
//! ([`BlendedFault::OnAxis`]). Walls that do not stitch into a solid are
//! [`Unsupported::BlendedJoin`].

use core::f64::consts::{FRAC_PI_2, TAU};
use core::fmt;

use scx_brep::op::Cx;
use scx_brep::{Brep, FaceId};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_planar::{Region, Segment, SegmentRef};
use scx_stitch::{StitchError, Want, stitch};
use scx_surface::SurfaceError;

use crate::Made;
use crate::error::{Defect, MakeError, Refusal, Unsupported};
use crate::extrude::{loops_of, segment_nurbs};
use crate::face_nurbs::nurbs_sheet;
use crate::screw::arc_nurbs;
use crate::sheet::sheet;
use crate::sheet_side::turned_about_y;
use crate::sweep::stitched_face;

/// Two knots of a pair are one where they are within this of each other on `[0, 1]`, and two
/// end-weight ratios are one within this of the larger: the pin's own `1e-12` (a layout or a
/// ratio is equal or not; this absorbs only the rounding of scaling the knots).
const SAME: f64 = 1e-12;

/// A turn within this many quarter turns past a whole number of them takes that number of
/// arcs. A bound for the rounding of the angle, not a tolerance for shapes. The number is
/// part of the surface's definition where the two regions differ, and an angle read off a
/// part that lies askew comes out at 90 degrees or a rounding past it.
const WHOLE: f64 = 1e-9;

/// Why a [`blended_revolve`]'s two regions do not pair up.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum BlendedFault {
    /// The regions have different numbers of loops, a loop of one has another number of
    /// segments than the same loop of the other, the region turned a loop of one to run its
    /// way and not the same loop of the other, or a segment given is held as several pieces
    /// ([`scx_planar::SourceMap`]) in one and not as many in the other.
    Loops,
    /// The pair at `at` (its segment as given to both regions) has no common layout: other knots once
    /// raised to one degree, or end weights in another ratio.
    Pair {
        /// The pair.
        at: SegmentRef,
    },
    /// Every control point of both regions is on the axis: they sweep no solid.
    OnAxis,
}

impl fmt::Display for BlendedFault {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Loops => write!(
                f,
                "the two regions' loops and segments do not pair up one for one"
            ),
            Self::Pair { at } => write!(
                f,
                "{at} has other knots or end weights in another ratio in the two regions"
            ),
            Self::OnAxis => write!(f, "the regions lie on the axis"),
        }
    }
}

/// The faces of a [`blended_revolve`], by role.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct BlendedRevolveFaces {
    /// The cap at the turn's start: the first region.
    pub start: FaceId,
    /// The cap at the turn's end: the second region.
    pub end: FaceId,
    /// The wall of each pair, `[loop][segment]` in the regions' own order (loop 0 the outer
    /// loop, `1 + k` hole `k`, every piece the regions hold); `None` for a pair on the axis.
    pub walls: Vec<Vec<Option<FaceId>>>,
}

/// A segment's NURBS form in the half-plane on `[0, 1]`, its weights over the first.
struct Form {
    knots: Vec<f64>,
    degree: usize,
    /// Radius and height.
    points: Vec<[f64; 2]>,
    weights: Vec<f64>,
}

impl Form {
    fn end_ratio(&self) -> f64 {
        self.weights.last().copied().unwrap_or(1.0)
    }
}

/// The NURBS form of `s` in the half-plane, raised to `degree` when below it, its knots
/// scaled to `[0, 1]` and its weights divided by the first.
fn form(s: &Segment, degree: Option<usize>, at: SegmentRef) -> Result<Form, MakeError> {
    let curve = native(s, at)?;
    let curve = match degree {
        Some(d) if d > curve.degree() => curve
            .elevate(d - curve.degree())
            .map_err(|e| MakeError::Defect(Defect::Curve(scx_curve::CurveError::Nurbs(e))))?,
        _ => curve,
    };
    let knots = curve.knots();
    let (Some(&t0), Some(&t1)) = (knots.first(), knots.last()) else {
        return Err(MakeError::Defect(Defect::Interval));
    };
    if t1 <= t0 {
        return Err(MakeError::Defect(Defect::Interval));
    }
    let knots = knots.iter().map(|t| (t - t0) / (t1 - t0)).collect();
    let points = curve.points().to_vec();
    let raw = |i: usize| {
        curve
            .weights()
            .and_then(|w| w.get(i).copied())
            .unwrap_or(1.0)
    };
    let first = raw(0);
    let weights = (0..points.len()).map(|i| raw(i) / first).collect();
    Ok(Form {
        knots,
        degree: curve.degree(),
        points,
        weights,
    })
}

/// `s`'s exact NURBS form in the plane, in its own parameter.
fn native(s: &Segment, at: SegmentRef) -> Result<NurbsCurve<2>, MakeError> {
    let flat = |p: Point3| [p.x, p.y];
    let lift = |p: Point2| Point3::new(p.x, p.y, 0.0);
    let to_2d = |c: NurbsCurve<3>| -> Result<NurbsCurve<2>, MakeError> {
        let points = c.points().iter().map(|p| [p[0], p[1]]).collect();
        NurbsCurve::new(
            c.knot_vector().clone(),
            points,
            c.weights().map(<[f64]>::to_vec),
        )
        .map_err(|e| MakeError::Defect(Defect::Curve(scx_curve::CurveError::Nurbs(e))))
    };
    let nurbs = |e| MakeError::Defect(Defect::Curve(scx_curve::CurveError::Nurbs(e)));
    match *s {
        Segment::Line { start, end } => {
            let k = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).map_err(nurbs)?;
            NurbsCurve::new(k, vec![[start.x, start.y], [end.x, end.y]], None).map_err(nurbs)
        }
        Segment::Arc {
            centre,
            start,
            end,
            sense,
        } => to_2d(arc_nurbs(centre, start, end, sense, &lift)?),
        Segment::Circle {
            centre,
            radius,
            seam,
            sense,
        } => {
            let p = Point2::new(centre.x + radius * seam.x, centre.y + radius * seam.y);
            to_2d(arc_nurbs(centre, p, p, sense, &lift)?)
        }
        _ => {
            let c = segment_nurbs(s, &|p: Point2| flat(lift(p)), at)?;
            Ok(c)
        }
    }
}

/// The two forms of a pair on one layout: the same degree and knots, and end weights in one
/// ratio.
fn pair(a: &Segment, b: &Segment, at: SegmentRef) -> Result<(Form, Form), MakeError> {
    let degree = native(a, at)?.degree().max(native(b, at)?.degree());
    let (fa, fb) = (form(a, Some(degree), at)?, form(b, Some(degree), at)?);
    let same = fa.points.len() == fb.points.len()
        && fa.knots.len() == fb.knots.len()
        && fa
            .knots
            .iter()
            .zip(&fb.knots)
            .all(|(s, t)| (s - t).abs() <= SAME);
    let (ra, rb) = (fa.end_ratio(), fb.end_ratio());
    if !same || (ra - rb).abs() > SAME * ra.max(rb) {
        return Err(MakeError::Refused(Refusal::Blended(BlendedFault::Pair {
            at,
        })));
    }
    Ok((fa, fb))
}

/// Where a revolve about `frame`'s y axis carries the half-plane point at radius `r` and
/// height `h` at the turn `(sin, cos)`.
fn placed(frame: &Frame, r: f64, h: f64, (sin, cos): (f64, f64)) -> Point3 {
    let (x, y, z) = (frame.x().as_vec(), frame.y().as_vec(), frame.z().as_vec());
    frame.origin() + y * h + (x * cos - z * sin) * r
}

/// The wall of the pair `(a, b)` turned `angle` about `frame`'s y axis (see the module).
fn wall(frame: &Frame, a: &Form, b: &Form, angle: f64) -> Result<NurbsSurface<3>, MakeError> {
    let spans = (angle / FRAC_PI_2 - WHOLE).ceil().max(1.0);
    let half = 0.5 * angle / spans;
    let spans = spans as usize;
    let columns = 2 * spans + 1;
    let last = (columns - 1) as f64;
    let ch = fmath::cos(half);
    let mut net = Vec::with_capacity(a.points.len() * columns);
    let mut weights = Vec::with_capacity(a.points.len() * columns);
    for (i, (p, q)) in a.points.iter().zip(&b.points).enumerate() {
        let ([ra, ha], [rb, hb]) = (*p, *q);
        let wa = a.weights.get(i).copied().unwrap_or(1.0);
        let wb = b.weights.get(i).copied().unwrap_or(1.0);
        let weight = |j: usize| wa + (wb - wa) * (j as f64 / last);
        let odd = |j: usize| {
            let s = j as f64 / last;
            let (r, h) = (ra + (rb - ra) * s, ha + (hb - ha) * s);
            placed(frame, r / ch, h, fmath::sin_cos(j as f64 * half))
        };
        for j in 0..columns {
            let w = weight(j);
            let point = if j == 0 {
                placed(frame, ra, ha, (0.0, 1.0))
            } else if j + 1 == columns {
                placed(frame, rb, hb, fmath::sin_cos(angle))
            } else if j % 2 == 1 {
                odd(j)
            } else {
                // the joint of two spans: the homogeneous midpoint of its middle neighbours,
                // so every row's three points are one ratio of their homogeneous sum and the
                // wall stays tangent-continuous across the double knot (the pin's #26921)
                let (before, after) = (odd(j - 1), odd(j + 1));
                let (w0, w1) = (weight(j - 1), weight(j + 1));
                before + (after - before) * (w1 / (w0 + w1))
            };
            net.push(point.to_array());
            weights.push(if j % 2 == 1 && j + 1 != columns {
                w * ch
            } else {
                w
            });
        }
    }
    let rows = a.points.len();
    let surface = |e| MakeError::Defect(Defect::Surface(SurfaceError::Nurbs(e)));
    let curve = |e| MakeError::Defect(Defect::Curve(scx_curve::CurveError::Nurbs(e)));
    let u = KnotVector::new(a.degree, a.knots.clone()).map_err(curve)?;
    let mut vk = vec![0.0; 3];
    for i in 1..spans {
        let t = i as f64 / spans as f64;
        vk.extend([t, t]);
    }
    vk.extend([1.0; 3]);
    let v = KnotVector::new(2, vk).map_err(curve)?;
    let net = Net::new(rows, columns, net).map_err(surface)?;
    let weights = Net::new(rows, columns, weights).map_err(surface)?;
    NurbsSurface::new(u, v, net, Some(weights)).map_err(surface)
}

/// The solid swept by `from`, placed in `frame`'s `x, y` plane, turned `angle` (radians, in
/// `(0, 2 pi)`, right-handed) about `frame`'s y axis while it changes into `to`, given in the
/// same half-plane coordinates and placed at the end of the turn (see the module): `from` the
/// start cap, `to` the end cap, segment `i` of each loop of `from` blending into segment `i`
/// of the same loop of `to`.
///
/// Where the two regions differ the number of arcs of the turn is part of the shape: one for
/// each quarter turn begun. An angle up to 1e-9 quarter turns (about 9e-8 degrees) past a whole
/// number of them counts as that number, whether it is a rounding or meant; past that it takes
/// one arc more, and the body steps to another one there (the triangle of legs 5 blended into
/// that of legs 4 over 90 degrees: 23.883018 mm³ with one arc, 24.012104 with two).
///
/// # Errors
///
/// - [`Refusal::Resolution`] when a region was built at a resolution other than `doc`'s.
/// - [`Refusal::Turn`] for an angle not within `(0, 2 pi)`.
/// - [`Refusal::Blended`] for regions that do not pair up ([`BlendedFault`]).
/// - [`Refusal::CrossesAxis`] at the first pair that reaches more than the resolution
///   behind the axis.
/// - [`Unsupported::Segment`] for a segment kind with no NURBS form here, and those of the
///   walls' faces ([`nurbs_sheet`]) and the caps ([`sheet`]).
/// - [`Unsupported::BlendedJoin`] when the faces do not stitch into one solid;
///   [`MakeError::Stopped`] when `cx.stop` is set.
pub fn blended_revolve(
    from: &Region,
    to: &Region,
    frame: &Frame,
    angle: f64,
    cx: &mut Cx<'_>,
) -> Result<Made<BlendedRevolveFaces>, MakeError> {
    cx.stop.check()?;
    from.stands_unrounded()?;
    to.stands_unrounded()?;
    if !(angle > 0.0 && angle < TAU) {
        return Err(MakeError::Refused(Refusal::Turn {
            from: 0.0,
            to: angle,
        }));
    }
    let zone = cx.doc.resolution().zone().mm();
    let end = turned_about_y(frame, angle).ok_or(MakeError::Refused(Refusal::Turn {
        from: 0.0,
        to: angle,
    }))?;
    let loops_a: Vec<_> = loops_of(from).collect();
    let loops_b: Vec<_> = loops_of(to).collect();
    let paired = loops_a.len() == loops_b.len()
        && loops_a
            .iter()
            .zip(&loops_b)
            .all(|((la, ta, _), (lb, tb, _))| {
                let same = |k| la.sources().given_index(k) == lb.sources().given_index(k);
                let n = la.segments().len();
                ta == tb && n == lb.segments().len() && (0..n).all(same)
            });
    if !paired {
        return Err(MakeError::Refused(Refusal::Blended(BlendedFault::Loops)));
    }
    // every pair's forms, read on the half-plane, those on the axis kept apart
    let mut pairs: Vec<Vec<Option<(Form, Form)>>> = Vec::with_capacity(loops_a.len());
    let mut off_axis = false;
    for ((la, _, id), (lb, _, _)) in loops_a.iter().zip(&loops_b) {
        let mut row = Vec::with_capacity(la.segments().len());
        for (i, (sa, sb)) in la.segments().iter().zip(lb.segments()).enumerate() {
            cx.stop.check()?;
            let at = SegmentRef {
                in_loop: *id,
                segment: i,
            };
            // a refusal names the segment given, the same in both regions (`paired`)
            let at = from.given(at).unwrap_or(at);
            let (mut fa, mut fb) = pair(sa, sb, at)?;
            for f in [&mut fa, &mut fb] {
                for p in &mut f.points {
                    if p[0] < -zone {
                        return Err(MakeError::Refused(Refusal::CrossesAxis { at }));
                    }
                    if p[0] <= zone {
                        p[0] = 0.0;
                    }
                }
            }
            for (p, q) in fa.points.iter().zip(fb.points.iter_mut()) {
                if p[0] == 0.0 && q[0] == 0.0 && (p[1] - q[1]).abs() <= zone {
                    q[1] = p[1];
                }
            }
            let on_axis = fa.points.iter().chain(&fb.points).all(|p| p[0] == 0.0);
            off_axis |= !on_axis;
            row.push((!on_axis).then_some((fa, fb)));
        }
        pairs.push(row);
    }
    if !off_axis {
        return Err(MakeError::Refused(Refusal::Blended(BlendedFault::OnAxis)));
    }
    let start = sheet(core::slice::from_ref(from), frame, cx)?;
    let finish = sheet(core::slice::from_ref(to), &end, cx)?;
    let (Some(&start_face), Some(&end_face)) =
        (start.faces.faces.first(), finish.faces.faces.first())
    else {
        return Err(MakeError::Defect(Defect::NoSolid));
    };
    let mut sheets: Vec<Brep> = vec![start.body, finish.body];
    let mut walls: Vec<Vec<Option<(usize, FaceId)>>> = Vec::with_capacity(pairs.len());
    for row in &pairs {
        let mut out = Vec::with_capacity(row.len());
        for p in row {
            let Some((fa, fb)) = p else {
                out.push(None);
                continue;
            };
            cx.stop.check()?;
            let made = nurbs_sheet(wall(frame, fa, fb, angle)?, None, cx)?;
            out.push(Some((sheets.len(), made.faces)));
            sheets.push(made.body);
        }
        walls.push(out);
    }
    let refs: Vec<&Brep> = sheets.iter().collect();
    let done = stitch(&refs, Want::Solid, cx).map_err(|e| match e {
        StitchError::Cancelled => MakeError::Stopped(scx_num::budget::Stopped),
        e => MakeError::Unsupported(Unsupported::BlendedJoin {
            kind: e.kind(),
            name: e.name(),
        }),
    })?;
    let changes = &done.done.changes;
    let lost = || MakeError::Defect(Defect::NoSolid);
    let end_face = stitched_face(changes, 1, end_face).ok_or_else(lost)?;
    let walls = walls
        .into_iter()
        .map(|row| {
            row.into_iter()
                .map(|w| {
                    w.map(|(k, f)| stitched_face(changes, k, f).ok_or_else(lost))
                        .transpose()
                })
                .collect::<Result<Vec<_>, _>>()
        })
        .collect::<Result<Vec<_>, _>>()?;
    Ok(Made {
        body: done.done.body,
        faces: BlendedRevolveFaces {
            start: start_face,
            end: end_face,
            walls,
        },
    })
}
