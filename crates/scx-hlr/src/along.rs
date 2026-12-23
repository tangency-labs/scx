// Written for solidcorex. Apache-2.0.
//! Projection along a direction (research 74 §5.3, task HL5; as built in §47): a curve's
//! exact image on a plane, where two curves cross as seen along a direction, and what a
//! whole-body sweep along a direction needs of its tool.
//!
//! - [`plane_projection`]: the parallel projection along `d` onto a plane is an affine map,
//!   `P(p) = p - ((p - q) · n / (d · n)) d`, so a curve's image is
//!   [`Curve::transformed`]'s exact image: a line a line, a circle or ellipse an ellipse, a
//!   parabola a parabola, a hyperbola a hyperbola, a NURBS curve its mapped control points
//!   with their weights (the pin's `plane_projection`). A line along `d` is a point, and a
//!   conic whose plane holds `d` lies on a line: both are named, not degenerate curves.
//! - [`crossings_along`]: the pin's `curve_crossings` with a direction. Each curve's exact
//!   screen image ([`crate::project`]'s pieces) is crossed by [`scx_planar::crossings`],
//!   certified and complete, and each meet is mapped back to both curves' parameters. A
//!   line seen end on is a point: where the other curve passes through it is found by
//!   cutting that curve with two planes through the line.
//! - [`sweep_rim`]: the tool's silhouettes and outline along the sweep's direction (HL1 and
//!   HL3, one budget), and which way each face leans against the motion: what make's
//!   solid sweep (75 MK8) splits, sweeps and caps.

use scx_brep::op::{Cx, Event};
use scx_brep::{Brep, FaceId};
use scx_curve::{Curve, Line, ParamShift};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Resolution;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_planar::{Which, crossings};
use scx_surface::{Contact, CurveSurfaceHit, Plane, Surface, intersect_curve};

use crate::error::{BadView, HlrError};
use crate::outline::{self, FaceState, Faces, Outline, Outward, RimLean, rim_lean};
use crate::project::{Lens, NoImage, Piece, meet, pieces};
use crate::silhouette::{self, OnFace, Silhouettes, Undecided, Why};
use crate::tolerance::{PARALLEL, ROUNDING};
use crate::view::View;

/// A curve's image under a parallel projection onto a plane.
#[derive(Debug, Clone, PartialEq)]
pub enum Projected {
    /// The image curve, of the same kind (a circle may become an ellipse), and the shift
    /// of its parameter: the image of the point at `t` is `curve.point(shift.apply(t))`.
    Curve {
        /// The image.
        curve: Curve,
        /// From the curve's parameter to the image's.
        shift: ParamShift,
    },
    /// A line along the direction: every point goes to this one.
    Point(Point3),
    /// A conic whose plane holds the direction: its image runs along this line (and back),
    /// the parameter not kept.
    Flat(Line),
}

/// The image of `curve` projected along `along` onto the plane `onto`, exactly.
///
/// # Errors
///
/// [`HlrError::BadView`] with [`BadView::InPlane`] when `along` lies in the plane (within
/// [`PARALLEL`]); [`HlrError::Projected`] when the image overflows or a NURBS curve's
/// mapped points are refused.
pub fn plane_projection(
    curve: &Curve,
    along: UnitVec3,
    onto: &Plane,
) -> Result<Projected, HlrError> {
    let f = onto.frame();
    let (n, d) = (*f.z(), *along);
    let dn = d.dot(n);
    if dn.abs() <= PARALLEL {
        return Err(HlrError::BadView(BadView::InPlane));
    }
    let col = |e: Vec3| e - d * (e.dot(n) / dn);
    let shift = d * (f.origin().to_vec().dot(n) / dn);
    let map = Affine::from_axes(col(Vec3::X), col(Vec3::Y), col(Vec3::Z), shift.to_point());
    if let Curve::Line(l) = curve {
        let dir = l.direction();
        if (dir - d * dir.dot(d)).length() <= PARALLEL * dir.length() {
            return Ok(Projected::Point(map.apply(l.origin())));
        }
    }
    if let Some(cf) = conic_frame(curve)
        && cf.z().dot(d).abs() <= PARALLEL
    {
        let (ix, iy) = (map.apply_vec(*cf.x()), map.apply_vec(*cf.y()));
        let dir = if ix.length() >= iy.length() { ix } else { iy };
        return Line::new(map.apply(cf.origin()), dir)
            .map(Projected::Flat)
            .map_err(HlrError::Projected);
    }
    let (curve, shift) = curve.transformed(&map).map_err(HlrError::Projected)?;
    Ok(Projected::Curve { curve, shift })
}

/// A conic's frame: its plane is the frame's x and y.
const fn conic_frame(curve: &Curve) -> Option<&Frame> {
    match curve {
        Curve::Circle(c) => Some(c.frame()),
        Curve::Ellipse(c) => Some(c.frame()),
        Curve::Parabola(c) => Some(c.frame()),
        Curve::Hyperbola(c) => Some(c.frame()),
        _ => None,
    }
}

/// Where two curves cross as seen along a direction.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct AlongCrossings {
    /// The meets, in the order of the first curve's parameter.
    pub meets: Vec<AlongMeet>,
    /// The stretches whose images coincide.
    pub overlaps: Vec<AlongOverlap>,
}

/// One place where two curves' images meet: one crossing, or a cluster closer than the
/// resolution.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct AlongMeet {
    /// The first curve's parameters that hold the meet, low to high; the whole range for a
    /// line seen end on.
    pub a: [f64; 2],
    /// The second curve's parameters that hold it, low to high.
    pub b: [f64; 2],
    /// The first curve's point at the middle of `a` (for a line seen end on, its point
    /// nearest `on_b`).
    pub on_a: Point3,
    /// The second curve's point at the middle of `b`.
    pub on_b: Point3,
    /// How many crossings the meet holds, counted with multiplicity
    /// ([`scx_planar::Meet::multiplicity`]).
    pub multiplicity: u32,
    /// Whether `multiplicity` is the exact count.
    pub exact: bool,
}

/// A stretch the two curves' images share.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct AlongOverlap {
    /// The first curve's parameters at the stretch's ends, low to high.
    pub a: [f64; 2],
    /// The second curve's parameters at the same ends.
    pub b: [f64; 2],
}

/// Where `a` over `over_a` and `b` over `over_b` cross as seen along `along` (every pair of
/// points with one image under the parallel projection along it), to the resolution `res`.
///
/// Certified and complete for lines, circles, ellipses, parabolas and hyperbolas (seen at a
/// slant); a meet is one crossing or a cluster of them closer than `res`. A meet found
/// twice (at the joint of two image pieces, or at a closed curve's seam) is given once.
/// Charges the context's budget one unit per image range examined and polls its stop.
///
/// # Errors
///
/// [`HlrError::BadView`] for an `along` that is not finite; [`HlrError::ImagePending`] for
/// a curve with no exact image yet (a NURBS curve, or a parabola or hyperbola seen
/// edge-on); [`HlrError::Crossing`] where the planar crossings are refused or not settled;
/// [`HlrError::Exhausted`], [`HlrError::Stopped`]; [`HlrError::EndOn`] where the other
/// curve's crossing with a plane through a line seen end on is refused.
pub fn crossings_along(
    a: &Curve,
    over_a: Extent1d,
    b: &Curve,
    over_b: Extent1d,
    along: UnitVec3,
    res: Resolution,
    cx: &mut Cx<'_>,
) -> Result<AlongCrossings, HlrError> {
    let view = View::along(*along)?;
    let lens = Lens::new(&view, Frame::WORLD, a.point(over_a.min())).ok_or(HlrError::Defect {
        reason: "the world frame does not carry a view",
    })?;
    let mut budget = cx.budget();
    let pa = pieces(a, over_a.min(), over_a.max(), &lens);
    let pb = pieces(b, over_b.min(), over_b.max(), &lens);
    let mut run = Pair {
        lens: &lens,
        res,
        budget: &mut budget,
        stop: cx.stop,
    };
    match (pa, pb) {
        (Err(NoImage::Pending), _) => Err(HlrError::ImagePending { curve: Which::A }),
        (_, Err(NoImage::Pending)) => Err(HlrError::ImagePending { curve: Which::B }),
        (Ok(pa), Ok(pb)) => run.images(a, &pa, b, &pb),
        (Err(NoImage::Point), Ok(_)) => run.end_on(a, over_a, b, over_b),
        (Ok(_), Err(NoImage::Point)) => Ok(swapped(run.end_on(b, over_b, a, over_a)?)),
        (Err(NoImage::Point), Err(NoImage::Point)) => {
            // Two lines seen end on: one point each, the same or not.
            let (p, _) = lens.image(a.point(over_a.min()));
            let (q, _) = lens.image(b.point(over_b.min()));
            let mut out = AlongCrossings::default();
            if (p - q).length() <= res.zone().mm() {
                out.overlaps.push(AlongOverlap {
                    a: [over_a.min(), over_a.max()],
                    b: [over_b.min(), over_b.max()],
                });
            }
            Ok(out)
        }
    }
}

/// The crossings of `b` and `a`, written as those of `a` and `b`.
fn swapped(c: AlongCrossings) -> AlongCrossings {
    let mut meets: Vec<AlongMeet> = c
        .meets
        .into_iter()
        .map(|m| AlongMeet {
            a: m.b,
            b: m.a,
            on_a: m.on_b,
            on_b: m.on_a,
            ..m
        })
        .collect();
    meets.sort_by(|x, y| x.a[0].total_cmp(&y.a[0]));
    let mut overlaps: Vec<AlongOverlap> = c
        .overlaps
        .into_iter()
        .map(|o| {
            let (lo, hi) = if o.b[0] <= o.b[1] { (0, 1) } else { (1, 0) };
            AlongOverlap {
                a: [pick(o.b, lo), pick(o.b, hi)],
                b: [pick(o.a, lo), pick(o.a, hi)],
            }
        })
        .collect();
    overlaps.sort_by(|x, y| x.a[0].total_cmp(&y.a[0]));
    AlongCrossings { meets, overlaps }
}

const fn pick(v: [f64; 2], i: usize) -> f64 {
    if i == 0 { v[0] } else { v[1] }
}

/// One call's working state.
struct Pair<'l, 'b> {
    lens: &'l Lens,
    res: Resolution,
    budget: &'b mut Budget,
    stop: &'b Stop,
}

impl Pair<'_, '_> {
    /// The crossings of two curves' image pieces.
    fn images(
        &mut self,
        a: &Curve,
        pa: &[Piece],
        b: &Curve,
        pb: &[Piece],
    ) -> Result<AlongCrossings, HlrError> {
        let zone = self.res.zone().mm();
        let mut out = AlongCrossings::default();
        for x in pa {
            for y in pb {
                self.stop.check()?;
                if !meet(&x.bounds, &y.bounds, zone) {
                    continue;
                }
                let found = crossings(&x.image, &y.image, self.res, self.budget, self.stop)?;
                for m in &found.meets {
                    let ta = sorted(x.map.t(m.a[0]), x.map.t(m.a[1]));
                    let tb = sorted(y.map.t(m.b[0]), y.map.t(m.b[1]));
                    out.meets.push(AlongMeet {
                        a: ta,
                        b: tb,
                        on_a: a.point(0.5 * (ta[0] + ta[1])),
                        on_b: b.point(0.5 * (tb[0] + tb[1])),
                        multiplicity: m.multiplicity,
                        exact: m.exact,
                    });
                }
                for o in &found.overlaps {
                    let (a0, a1) = (x.map.t(o.a[0]), x.map.t(o.a[1]));
                    let (b0, b1) = (y.map.t(o.b[0]), y.map.t(o.b[1]));
                    out.overlaps.push(if a0 <= a1 {
                        AlongOverlap {
                            a: [a0, a1],
                            b: [b0, b1],
                        }
                    } else {
                        AlongOverlap {
                            a: [a1, a0],
                            b: [b1, b0],
                        }
                    });
                }
            }
        }
        Ok(tidy(out, zone, a, b))
    }

    /// The crossings of the line `a`, seen end on, with `b`: where `b` passes through the
    /// line's image point. `b` is cut by the plane through the line holding the screen's x
    /// (its image points level with the point) and, where it lies in that plane, by the
    /// plane through the line holding the screen's y.
    fn end_on(
        &mut self,
        a: &Curve,
        over_a: Extent1d,
        b: &Curve,
        over_b: Extent1d,
    ) -> Result<AlongCrossings, HlrError> {
        let zone = self.res.zone().mm();
        let local = self.lens.local;
        let base = a.point(over_a.min());
        let (p, _) = self.lens.image(base);
        let mut out = AlongCrossings::default();
        let level = self.cut(b, over_b, base, *local.y(), *local.x())?;
        for hit in level {
            match hit {
                CurveSurfaceHit::Point {
                    t, point, contact, ..
                } => {
                    let (q, _) = self.lens.image(point);
                    if (q.x - p.x).abs() <= zone {
                        out.meets.push(end_meet(a, over_a, t, point, contact));
                    }
                }
                CurveSurfaceHit::Overlap { t } => {
                    for h in self.cut(b, t, base, *local.x(), *local.y())? {
                        match h {
                            CurveSurfaceHit::Point {
                                t, point, contact, ..
                            } => {
                                out.meets.push(end_meet(a, over_a, t, point, contact));
                            }
                            CurveSurfaceHit::Overlap { t } => out.overlaps.push(AlongOverlap {
                                a: [over_a.min(), over_a.max()],
                                b: [t.min(), t.max()],
                            }),
                        }
                    }
                }
            }
        }
        out.meets.sort_by(|x, y| x.b[0].total_cmp(&y.b[0]));
        Ok(tidy(out, zone, a, b))
    }

    /// `b` over `over` cut by the plane through `base` of normal `normal` (holding `along`,
    /// a screen axis, as its x).
    fn cut(
        &mut self,
        b: &Curve,
        over: Extent1d,
        base: Point3,
        normal: Vec3,
        along: Vec3,
    ) -> Result<Vec<CurveSurfaceHit>, HlrError> {
        let frame = Frame::new(base, normal, along).ok_or(HlrError::Defect {
            reason: "a view's screen axes give no frame",
        })?;
        // Wide enough for every point of `b` over `over`: its pieces' control points
        // (which hold it) lie within their screen boxes and depths, measured from the
        // lens's origin.
        let (o, od) = self.lens.image(base);
        let mut reach = 0.0_f64;
        let ps = pieces(b, over.min(), over.max(), self.lens).map_err(|_| HlrError::Defect {
            reason: "a curve with an image has none over part of its range",
        })?;
        for piece in ps {
            let [x0, y0, x1, y1] = piece.bounds;
            let far = x0.abs().max(x1.abs()).max(y0.abs()).max(y1.abs());
            reach = reach.max(far + piece.depth[0].abs().max(piece.depth[1].abs()));
        }
        reach += o.x.abs() + o.y.abs() + od.abs();
        let half = 2.0 * reach + 1.0 + self.res.zone().mm();
        let se = Extent2d::from_bounds(-half, -half, half, half).ok_or(HlrError::Defect {
            reason: "a curve's reach is not finite",
        })?;
        let plane = Surface::Plane(Plane::new(frame));
        intersect_curve(b, &over, &plane, &se, self.res, self.budget, self.stop)
            .map_err(HlrError::end_on)
    }
}

/// A meet of a line seen end on with `b` at `b`'s parameter `t`.
fn end_meet(a: &Curve, over_a: Extent1d, t: f64, on_b: Point3, contact: Contact) -> AlongMeet {
    let near = match a {
        Curve::Line(l) => {
            let dir = l.direction();
            ((on_b - l.origin()).dot(dir) / dir.length_squared()).clamp(over_a.min(), over_a.max())
        }
        _ => over_a.min(),
    };
    AlongMeet {
        a: [over_a.min(), over_a.max()],
        b: [t, t],
        on_a: a.point(near),
        on_b,
        multiplicity: match contact {
            Contact::Crossing => 1,
            Contact::Tangent => 2,
        },
        exact: matches!(contact, Contact::Crossing),
    }
}

fn sorted(x: f64, y: f64) -> [f64; 2] {
    if x <= y { [x, y] } else { [y, x] }
}

/// `c` with each meet found twice given once (two meets whose points on both curves lie
/// within `zone`: the joint of two pieces, a closed curve's seam), meets inside an overlap
/// dropped, and overlaps that join run together; in the first curve's order.
fn tidy(mut c: AlongCrossings, zone: f64, a: &Curve, b: &Curve) -> AlongCrossings {
    c.overlaps.sort_by(|x, y| x.a[0].total_cmp(&y.a[0]));
    let mut overlaps: Vec<AlongOverlap> = Vec::with_capacity(c.overlaps.len());
    for o in c.overlaps {
        match overlaps.last_mut() {
            Some(last)
                if a.point(last.a[1]).distance(a.point(o.a[0])) <= zone
                    && b.point(last.b[1]).distance(b.point(o.b[0])) <= zone =>
            {
                last.a[1] = o.a[1];
                last.b[1] = o.b[1];
            }
            _ => overlaps.push(o),
        }
    }
    c.meets.sort_by(|x, y| x.a[0].total_cmp(&y.a[0]));
    let eps = |v: f64| ROUNDING * v.abs().max(1.0);
    let mut meets: Vec<AlongMeet> = Vec::with_capacity(c.meets.len());
    for m in c.meets {
        let inside = overlaps.iter().any(|o| {
            let mid = 0.5 * (m.a[0] + m.a[1]);
            o.a[0] - eps(o.a[0]) <= mid && mid <= o.a[1] + eps(o.a[1])
        });
        if inside {
            continue;
        }
        if let Some(same) = meets
            .iter_mut()
            .find(|k| k.on_a.distance(m.on_a) <= zone && k.on_b.distance(m.on_b) <= zone)
        {
            same.multiplicity = same.multiplicity.max(m.multiplicity);
            same.exact &= m.exact;
            continue;
        }
        meets.push(m);
    }
    AlongCrossings { meets, overlaps }
}

/// Which way a face leans against a sweep's motion.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum Lean {
    /// Its normal out of the material has a positive component along the motion
    /// everywhere on it: the front, which the sweep's far end carries.
    Leading,
    /// A negative one everywhere: the back, which the start keeps.
    Trailing,
    /// None anywhere (within [`crate::EDGE_ON`]): a plane holding the direction, a cylinder
    /// along it; the motion slides it along itself.
    Along,
    /// A silhouette runs through it: part leads and part trails.
    Split,
    /// A sheet's face, seen from either side: it has no material side to lean with.
    Sheet,
    /// A face between two solid regions.
    Inside,
    /// Its silhouette is not computed ([`crate::Silhouettes::unsupported`]).
    Unsupported(Why),
    /// Not found.
    Unknown(LeanUnknown),
}

/// Why a face's lean is not found.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum LeanUnknown {
    /// Where its silhouette lies on it is undecided.
    Silhouette(Undecided),
    /// It has no boundary edge to stand on (a whole closed face with no silhouette on it).
    NoEdge,
    /// The point it is judged at could not be placed on it.
    Unplaced,
}

/// One face's lean.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct FaceLean {
    /// The face.
    pub face: FaceId,
    /// How it leans.
    pub lean: Lean,
}

/// What a whole-body sweep along a direction needs of its tool, in the tool's coordinates:
/// the curves that split its faces into leading and trailing parts, the edges where the
/// tool's outline runs, and each face's lean.
#[derive(Debug, Clone, PartialEq)]
pub struct SweepRim {
    /// The faces' silhouettes along the direction ([`crate::silhouettes`]).
    pub silhouettes: Silhouettes,
    /// The edges' stretches between a leading face and a trailing one
    /// ([`crate::outline`]).
    pub outline: Outline,
    /// Every face's lean, in id order.
    pub faces: Vec<FaceLean>,
}

/// The rim of `tool` moved along `along`: its silhouettes and outline along the direction
/// (they do not depend on the screen's turn about it, so no up is asked) and each face's
/// lean against the motion.
///
/// This is the rim of a translation. A turn or a screw moves each point its own way (the
/// velocity `w × (p - o) + h w`), so its rim is where `n · v(p) = 0`, which no one direction
/// gives (research 74 §47).
///
/// Emits the phases `"hlr.silhouettes"`, `"hlr.outline"` and `"hlr.lean"`. Charges one
/// budget across all three: as [`crate::silhouettes`] and [`crate::outline`], and one unit
/// per face for the leans.
///
/// # Errors
///
/// As [`crate::silhouettes`] and [`crate::outline`].
pub fn sweep_rim(tool: &Brep, along: UnitVec3, cx: &mut Cx<'_>) -> Result<SweepRim, HlrError> {
    let view = View::along(*along)?;
    let mut budget = cx.budget();
    // One set of closed forms per face, read by all three passes.
    let mut states = Faces::new(tool, cx.settings.proofs);
    let silhouettes = silhouette::of_body(&mut states, &view, &mut budget, cx.stop, cx.trace)?;
    let mut outline = outline::of_body(&mut states, &view, &mut budget, cx.stop, cx.trace)?;
    for &o in &outline.owed {
        cx.scratch.owe(o, None);
    }
    outline.owed.extend(outline::net_owed(tool, cx));
    cx.trace.event(Event::Phase("hlr.lean"));
    let mut faces = Vec::with_capacity(tool.faces().len());
    for face in tool.faces() {
        cx.stop.check()?;
        budget.charge(1)?;
        let id = face.id();
        let lean = match states.state(face, &mut budget, cx.stop)? {
            Err(why) => Lean::Unsupported(*why),
            Ok(state) => lean_of(state, &silhouettes, &view, &mut budget, cx.stop)?,
        };
        faces.push(FaceLean { face: id, lean });
    }
    Ok(SweepRim {
        silhouettes,
        outline,
        faces,
    })
}

/// How one face leans: split where a silhouette passes inside it or the lean takes both
/// signs along its rim, otherwise the sign of `n · d` along the rim (constant on the face,
/// which no silhouette crosses); along only where it is within [`crate::FACING`] of zero
/// along the whole rim.
fn lean_of(
    state: &FaceState<'_>,
    silhouettes: &Silhouettes,
    view: &View,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Lean, HlrError> {
    match state.outward {
        Outward::Sheet => return Ok(Lean::Sheet),
        Outward::Inside => return Ok(Lean::Inside),
        Outward::Sign(_) => {}
    }
    let id = state.face.id();
    let v = -*view.d();
    for s in silhouettes.curves.iter().filter(|s| s.face == id) {
        match &s.on_face {
            OnFace::Undecided { why, .. } => {
                return Ok(Lean::Unknown(LeanUnknown::Silhouette(*why)));
            }
            OnFace::Proved(pieces) => {
                for e in pieces {
                    if e.max() <= e.min() {
                        continue;
                    }
                    // A silhouette that runs inside the face, not along its boundary.
                    let p = s.curve.point(0.5 * (e.min() + e.max()));
                    if let Some(at) = state.lean(p, v, budget, stop)?
                        && state.holds(&at)
                    {
                        return Ok(Lean::Split);
                    }
                }
            }
        }
    }
    if state.rims.is_empty() {
        return Ok(Lean::Unknown(LeanUnknown::NoEdge));
    }
    // The whole rim, not one point of it: a silhouette that crosses the face meets its rim
    // where the lean changes sign, wherever its middle lies (BO-tilt, 81 §34).
    let rim = match rim_lean(state, view, budget, stop)? {
        Ok(r) => r,
        Err(why) => return Ok(Lean::Unknown(LeanUnknown::Silhouette(why))),
    };
    // Toward the viewer is against the motion.
    Ok(match rim {
        RimLean {
            away: true,
            toward: true,
            ..
        } => Lean::Split,
        RimLean { unplaced: true, .. } => Lean::Unknown(LeanUnknown::Unplaced),
        RimLean { toward: true, .. } => Lean::Trailing,
        RimLean { away: true, .. } => Lean::Leading,
        RimLean { .. } => Lean::Along,
    })
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]
    use super::*;

    #[test]
    fn swapping_twice_is_the_identity() {
        let c = AlongCrossings {
            meets: vec![AlongMeet {
                a: [0.0, 0.1],
                b: [2.0, 2.0],
                on_a: Point3::new(1.0, 0.0, 0.0),
                on_b: Point3::new(1.0, 0.0, 3.0),
                multiplicity: 1,
                exact: true,
            }],
            overlaps: vec![AlongOverlap {
                a: [0.0, 1.0],
                b: [5.0, 4.0],
            }],
        };
        assert_eq!(swapped(swapped(c.clone())), c);
        assert_eq!(swapped(c).overlaps[0].a, [4.0, 5.0]);
    }
}
