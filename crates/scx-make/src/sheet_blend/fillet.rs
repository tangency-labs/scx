// Written for solidcorex. Apache-2.0.
//! [`fillet_sheets`]: the round between two sheets along the edge they share, built exactly.
//!
//! In the plane across the edge the two sheets leave it along their interior directions
//! `i_a` and `i_b` (each `n x T` of the face's use, the side the face lies on), at the angle
//! `theta` between them. The circle of radius `r` touching both lines has its centre on the
//! bisector at `r / sin(theta/2)` from the edge, touches each at the setback
//! `r / tan(theta/2)`, spans `pi - theta`, and has the chord `2 r cos(theta/2)` between its
//! contacts. Swept along a line (two planes meeting on a line) it is a cylinder; a plane or
//! cylinder beside a cylinder along its ruling is a cylinder too, the ball placed by the
//! blend's exact round ([`Blend::exact`]) rather than by the two lines; turned round
//! an axis (two surfaces of revolution about the axis of the circle they share) a torus, or a
//! sphere when the centre is on the axis. Every piece is that closed form: the round's
//! surface, its uv box and the contact curves on the sheets, so nothing is sampled or fitted.

use std::sync::Arc;

use scx_boolean::{Cut, imprint_curves};
use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeId, EdgeShape, FaceId, UseGeom};
use scx_curve::{Circle, Circle2, Curve, Curve2, Line, Line2};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Frame2, Sense};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::blend::{Blend, ExactRound, NetFit, Section, Side, Size, SmoothOrder, Support};
use scx_surface::{
    BlendSurface, Cylinder, Definition, NetProof, Procedural, Sphere, Surface, SurfaceError, Torus,
};

use super::error::{
    SheetBlendError, SheetBlendRefusal, SheetBlendUnsupported, refused, unsupported,
};
use super::trim::keep_faces;
use crate::Made;
use crate::face::{Bound, face};

/// The surface a round is.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
#[non_exhaustive]
pub enum Round {
    /// Two planes meeting on a line: a cylinder about the line through the centres.
    Cylinder,
    /// Two surfaces of revolution about the axis of the circle they share: a torus round
    /// that axis.
    Torus,
    /// As [`Round::Torus`] with the centre on the axis.
    Sphere,
    /// A rolling ball that is none of those (a smooth section, or a circular one the exact
    /// classes do not hold): the face carries the blend as its definition
    /// ([`Definition::Blend`]).
    Rolling,
}

/// Where a round touches a sheet: a curve over an interval of its parameter, the sheet's
/// edge's own (the contact is the edge moved by the setback, on the same parameter).
#[derive(Debug, Clone, PartialEq)]
pub struct Contact {
    /// The curve.
    pub curve: Curve,
    /// Its part that touches.
    pub interval: Extent1d,
}

/// A round between two sheets, as a one-face sheet of its own.
#[derive(Debug, Clone)]
pub struct Fillet {
    /// The round's sheet and its face.
    pub made: Made<FaceId>,
    /// Its surface's kind.
    pub round: Round,
    /// The ball's radius.
    pub radius: Length,
    /// The order of contact with each sheet: 2 for a circular section (tangent), `n + 1` for
    /// a Gⁿ one.
    pub order: usize,
    /// How far the face is from the surface it stands for: certified `0` for an exact round,
    /// the net's own for a rolling one (infinite where a span is unproven).
    pub proof: NetProof,
    /// How far the contact with the first and the second sheet is from the shared edge: along
    /// a plane sheet, its distance in the plane; on a cylinder, the chord to it.
    pub setbacks: [Length; 2],
    /// Where it touches the first and the second sheet.
    pub contacts: [Contact; 2],
}

/// The round and the two sheets cut back to it.
#[derive(Debug, Clone)]
pub struct FilletSheets {
    /// The round.
    pub fillet: Fillet,
    /// The first and second sheet, each with the strip between the shared edge and the
    /// contact removed: the contact is their new boundary edge.
    pub sheets: [Brep; 2],
}

/// The shared edge and what the section is built from.
struct Across {
    /// The face of each sheet along the shared edge.
    faces: [FaceId; 2],
    /// The edge's curve and interval (the first sheet's).
    curve: Curve,
    interval: Extent1d,
    /// The point at the middle of the interval, and the interior directions there.
    p: Point3,
    inward: [Vec3; 2],
}

/// The section's circle in the plane across the edge at `p`: the ball.
struct Ball {
    radius: f64,
    setbacks: [f64; 2],
    centre: Point3,
    contacts: [Point3; 2],
}

const SIDES: [Approach; 2] = [Approach::Above; 2];

impl Fillet {
    /// The round of `size` and `section` between sheets `a` and `b` along the edge they
    /// share, without cutting the sheets.
    ///
    /// A circular section whose round is one of the exact classes (`Blend::exact`: a
    /// cylinder, torus or sphere) is built in closed form. Every other round, a smooth
    /// section among them, is the rolling-ball blend of the two sheets over the edge's
    /// interval, carried as the face's definition.
    ///
    /// # Errors
    ///
    /// - [`SheetBlendRefusal::NotSheet`], [`SheetBlendRefusal::OtherDocument`];
    /// - [`SheetBlendRefusal::NoSharedEdge`] when no boundary edge of one coincides with one
    ///   of the other (ends and middle within the resolution, both lines or both circles; a
    ///   degree-1 NURBS edge of two points is its line, [`Curve::as_line`]),
    ///   [`SheetBlendRefusal::SharedEdges`] when more than one does;
    /// - [`SheetBlendRefusal::Angle`] for sheets folded onto each other or continuing flat
    ///   (the angle below the resolution at the round's radius), [`SheetBlendRefusal::Size`];
    /// - [`SheetBlendUnsupported::Section`] for a chord or conic section or another size law,
    ///   [`SheetBlendUnsupported::NurbsSheet`], [`SheetBlendUnsupported::RollingBall`] for
    ///   sheets that are neither planes or cylinders along a line nor surfaces of revolution
    ///   about the circle's axis, and for a smooth section or a chord width beside a
    ///   cylinder, [`SheetBlendUnsupported::SpindleTorus`];
    /// - [`SheetBlendError::Net`] where the rolling blend's net does not build;
    /// - [`SheetBlendError::Make`] when the round's face does not build (a rolling round
    ///   along a whole circle is [`crate::Unsupported::NurbsFace`]: its net meets its seam).
    pub fn between(
        a: &Brep,
        b: &Brep,
        size: Size,
        section: Section,
        cx: &mut Cx<'_>,
    ) -> Result<Self, SheetBlendError> {
        let doc = cx.doc;
        let res = doc.resolution().zone().mm();
        for (operand, s) in [a, b].into_iter().enumerate() {
            if s.resolution() != doc.resolution() {
                return Err(refused(SheetBlendRefusal::OtherDocument { operand }));
            }
            if s.regions().any(scx_brep::Region::is_solid) {
                return Err(refused(SheetBlendRefusal::NotSheet { operand }));
            }
        }
        let across = shared(a, b, res)?;
        let surfaces = [
            a.face(across.faces[0]).map(sheet_surface),
            b.face(across.faces[1]).map(sheet_surface),
        ];
        let [Some(sa), Some(sb)] = surfaces else {
            return Err(SheetBlendError::Defect {
                why: "the faces along the shared edge",
            });
        };
        let (sa, sb) = (sa?, sb?);
        let sec = circle_across(&across, &size, res)?;
        let (smooth, order) = match section {
            Section::Circle => (false, 2),
            Section::Smooth { order, .. } => (true, smooth_order(order)),
            _ => return Err(unsupported(SheetBlendUnsupported::Section)),
        };
        let edge = match &across.curve {
            Curve::Line(line) if along(&sa) && along(&sb) => Edge::Straight(line),
            Curve::Circle(circle) if about(&sa, circle, res) && about(&sb, circle, res) => {
                Edge::Turned(circle)
            }
            _ => return Err(unsupported(SheetBlendUnsupported::RollingBall)),
        };
        // A cylinder beside the edge (the line class's other members, 80 §16): the section is
        // no longer two lines, so the circle across the edge only seeds the blend, whose
        // exact round places the ball; only a constant circular round is read that way.
        let curved = !(is_plane(&sa) && is_plane(&sb));
        if curved
            && matches!(edge, Edge::Straight(_))
            && (smooth || !matches!(size, Size::Constant(_)))
        {
            return Err(unsupported(SheetBlendUnsupported::RollingBall));
        }
        let mut sec = sec;
        let mut contacts = contacts(&across, edge, &sec)?;
        let ring = match edge {
            Edge::Straight(_) => None,
            Edge::Turned(circle) => Some(ring_of(&across, circle, &sec)?),
        };
        if let Some(r) = &ring
            && r.major > res
            && (r.outside < 0.0 || r.major <= sec.radius + res)
        {
            return Err(unsupported(SheetBlendUnsupported::SpindleTorus));
        }
        // A centre on the axis is a ball that does not move: no spine to roll along.
        let still = ring.as_ref().is_some_and(|r| r.major <= res);
        if still && smooth {
            return Err(unsupported(SheetBlendUnsupported::RollingBall));
        }
        let ends = Ends {
            across: &across,
            edge,
            sec: &sec,
            contacts: &contacts,
            ring: ring.as_ref(),
        };
        let blend = if still {
            None
        } else {
            Some(rolling_blend(&ends, [&sa, &sb], size, section, cx)?)
        };
        // The exact classes first (80 §16): where the round is one, it is the closed form.
        let exact = match (&blend, smooth) {
            (Some(b), false) => exact_round(b, &ends, [&sa, &sb], b.size(), section, cx)?,
            _ => None,
        };
        if let Edge::Straight(_) = edge
            && curved
        {
            let Some(ExactRound::Cylinder(round)) = &exact else {
                return Err(unsupported(SheetBlendUnsupported::RollingBall));
            };
            sec = line_ball(&across, round, [&sa, &sb], cx)?;
            contacts = self::contacts(&across, edge, &sec)?;
        }
        let closed = match (edge, &exact) {
            (Edge::Straight(line), Some(ExactRound::Cylinder(_))) => {
                Some(cylinder_round(&across, line, &sec, cx)?)
            }
            (Edge::Turned(circle), Some(ExactRound::Torus(_))) => {
                Some(revolved_round(&across, circle, &sec, res, cx)?)
            }
            (Edge::Turned(circle), None) if still => {
                Some(revolved_round(&across, circle, &sec, res, cx)?)
            }
            _ => None,
        };
        if let Some((made, round)) = closed {
            return Ok(Self {
                made,
                round,
                radius: Length::from_mm(sec.radius),
                order,
                proof: NetProof::Certified { bound: 0.0 },
                setbacks: sec.setbacks.map(Length::from_mm),
                contacts,
            });
        }
        let Some(blend) = blend else {
            return Err(SheetBlendError::Defect {
                why: "a rolling round without its blend",
            });
        };
        let (made, proof) = rolling_face(&blend, &across, res, cx)?;
        Ok(Self {
            made,
            round: Round::Rolling,
            radius: Length::from_mm(sec.radius),
            order,
            proof,
            setbacks: sec.setbacks.map(Length::from_mm),
            contacts,
        })
    }
}

/// The round of `size` and `section` between sheets `a` and `b` along the edge they share
/// ([`Fillet::between`]), and the sheets cut back to its contacts.
///
/// # Errors
///
/// As [`Fillet::between`]; [`SheetBlendUnsupported::CurvedImprint`] when a sheet's face along
/// the edge is not a plane, or a cylinder cut on a ruling; [`SheetBlendRefusal::Setback`] when the contact leaves no strip
/// to remove or nothing to keep (a setback past the face); [`SheetBlendError::Boolean`] for
/// the imprint's own refusals; [`SheetBlendError::Make`] when a cut sheet does not finish.
pub fn fillet_sheets(
    a: &Brep,
    b: &Brep,
    size: Size,
    section: Section,
    cx: &mut Cx<'_>,
) -> Result<FilletSheets, SheetBlendError> {
    let fillet = Fillet::between(a, b, size, section, cx)?;
    let res = cx.doc.resolution().zone().mm();
    let across = shared(a, b, res)?;
    let t = 0.5 * (across.interval.min() + across.interval.max());
    let mut cut = |f: FaceId, inward: Vec3, setback: f64, contact: &Contact, body: &Brep| {
        let face = body.face(f);
        let nurbs = face.is_some_and(|f| matches!(f.surface(), Surface::Nurbs(_)));
        let surface = face.map(sheet_surface).transpose()?;
        // A plane (a planar NURBS face among them), or a cylinder cut on a ruling (a plane
        // beside it along a line).
        let cylinder = match (&surface, &contact.curve) {
            (Some(Surface::Plane(_)), _) => None,
            (Some(Surface::Cylinder(c)), Curve::Line(_)) => Some(*c),
            _ => return Err(unsupported(SheetBlendUnsupported::CurvedImprint)),
        };
        // A line on a plane is cut whole (past the face); on a cylinder over the edge's
        // interval, the ruling across the face; on a NURBS face between its corners (a
        // curved or NURBS face reads no whole line).
        let c = match &contact.curve {
            Curve::Line(line) if nurbs => {
                let corners = super::crossing::corners(face.map(|f| (f.surface(), f.uv_box())));
                let span = super::crossing::span(line, &corners)
                    .ok_or_else(|| refused(SheetBlendRefusal::Setback { setback }))?;
                Cut::over(contact.curve.clone(), span)
            }
            Curve::Line(_) if cylinder.is_none() => Cut::whole(contact.curve.clone()),
            Curve::Line(_) => Cut::over(contact.curve.clone(), contact.interval),
            _ if contact.interval.length() >= core::f64::consts::TAU - res => {
                Cut::whole(contact.curve.clone())
            }
            _ => Cut::over(contact.curve.clone(), contact.interval),
        };
        let done = imprint_curves(body, f, &[c], cx)?;
        let reach = contact.curve.point(t);
        let strip = |q: Point3| in_strip(&across, cylinder.as_ref(), inward, reach, q);
        let gone: Vec<FaceId> = done
            .regions
            .iter()
            .filter(|r| strip(r.inside))
            .map(|r| r.face)
            .collect();
        if gone.is_empty() || gone.len() == done.regions.len() {
            return Err(refused(SheetBlendRefusal::Setback { setback }));
        }
        keep_faces(&done.done.body, &gone, *cx.doc)
    };
    let ([fa, fb], [ia, ib]) = (across.faces, across.inward);
    let [ca, cb] = &fillet.contacts;
    let [sa, sb] = fillet.setbacks.map(Length::mm);
    let sheets = [cut(fa, ia, sa, ca, a)?, cut(fb, ib, sb, cb, b)?];
    Ok(FilletSheets { fillet, sheets })
}

/// Whether `q` (a point of the sheet whose interior lies along `i` from the edge) lies
/// between the shared edge and the contact, whose point across the edge's middle is `reach`;
/// `cylinder` is the sheet's surface where it is one (cut on a ruling).
fn in_strip(
    across: &Across,
    cylinder: Option<&Cylinder>,
    i: Vec3,
    reach: Point3,
    q: Point3,
) -> bool {
    if let Curve::Circle(c) = &across.curve {
        // The radial distance from the axis, against the edge's and the contact's.
        let o = c.frame().origin();
        let z = Vec3::from(c.frame().z());
        let radial = |p: Point3| {
            let d = p - o;
            (d - z * d.dot(z)).length()
        };
        // A plane across the axis (the only sheet cut here): the strip is the annulus
        // between the edge's circle and the contact's.
        let edge = c.radius().mm();
        let (reach, r) = (radial(reach), radial(q));
        r > edge.min(reach) && r < edge.max(reach)
    } else if let Some(cyl) = cylinder {
        // The turn about the axis from the edge's ruling, the way the sheet leaves it
        // (`i`, square to the axis there): the strip is the turns short of the contact's.
        let o = cyl.frame().origin();
        let z = Vec3::from(cyl.frame().z());
        let radial = |p: Point3| {
            let d = p - o;
            d - z * d.dot(z)
        };
        let e = radial(across.p);
        let turn = |p: Point3| {
            let w = radial(p);
            fmath::atan2(w.dot(i), w.dot(e)).rem_euclid(core::f64::consts::TAU)
        };
        let at = turn(q);
        at > 0.0 && at < turn(reach)
    } else {
        let s = (q - across.p).dot(i);
        s > 0.0 && s < (reach - across.p).dot(i)
    }
}

/// The surface of a sheet's face as the round reads it: a NURBS face whose net is proved
/// planar over its uv box is its plane ([`super::crossing::planar`]), as
/// [`crate::nurbs_sheet_on_plane`] writes such a face.
///
/// # Errors
///
/// [`SheetBlendUnsupported::NurbsSheet`] for another NURBS face.
fn sheet_surface(f: scx_brep::Face<'_>) -> Result<Surface, SheetBlendError> {
    // perf: a NURBS face pays the planarity proof (its whole net, ~17-30k instructions on a
    // bilinear sheet) before a non-planar one is refused (PF2967 slow-down, declared).
    match f.surface() {
        Surface::Nurbs(n) => f
            .uv_box()
            .and_then(|b| super::crossing::planar(n, b))
            .map(Surface::Plane)
            .ok_or(unsupported(SheetBlendUnsupported::NurbsSheet)),
        s => Ok(s.clone()),
    }
}

fn is_plane(s: &Surface) -> bool {
    matches!(s, Surface::Plane(_))
}

/// Whether `s` is the same in every section square to a line it holds (the exact line
/// class, 80 §16): a plane, or a cylinder, whose only lines are rulings along its axis.
fn along(s: &Surface) -> bool {
    matches!(s, Surface::Plane(_) | Surface::Cylinder(_))
}

/// The ball of the exact cylindrical `round` across the edge at its middle: the centre on
/// the round's axis there, each contact the foot of the centre on its sheet, each setback
/// that contact's distance from the edge.
fn line_ball(
    across: &Across,
    round: &Cylinder,
    sheets: [&Surface; 2],
    cx: &Cx<'_>,
) -> Result<Ball, SheetBlendError> {
    let f = round.frame();
    let (o, z) = (f.origin(), Vec3::from(f.z()));
    let centre = o + z * (across.p - o).dot(z);
    let mut budget = cx.budget();
    let mut foot = |s: &Surface| uv_of(s, centre, &mut budget, cx.stop).map(|uv| s.point(uv));
    let contacts = [foot(sheets[0])?, foot(sheets[1])?];
    Ok(Ball {
        radius: round.radius().mm(),
        setbacks: contacts.map(|c| c.distance(across.p)),
        centre,
        contacts,
    })
}

/// Whether `s` is a surface of revolution about `circle`'s axis (within `res`): a plane
/// across it, or a cylinder, cone, sphere or torus round it.
fn about(s: &Surface, circle: &Circle, res: f64) -> bool {
    let o = circle.frame().origin();
    let z = Vec3::from(circle.frame().z());
    let on_axis = |p: Point3| {
        let d = p - o;
        (d - z * d.dot(z)).length() <= res
    };
    let parallel = |w: Vec3| w.cross(z).length() <= res / circle.radius().mm().max(res);
    let frame_about = |f: &Frame| parallel(Vec3::from(f.z())) && on_axis(f.origin());
    match s {
        Surface::Plane(p) => parallel(Vec3::from(p.frame().z())),
        Surface::Cylinder(c) => frame_about(c.frame()),
        Surface::Cone(c) => frame_about(c.frame()),
        Surface::Torus(t) => frame_about(t.frame()),
        Surface::Sphere(sp) => on_axis(sp.frame().origin()),
        _ => false,
    }
}

/// The boundary edge `a` and `b` share, with the interior directions of their faces at its
/// middle.
fn shared(a: &Brep, b: &Brep, res: f64) -> Result<Across, SheetBlendError> {
    let boundary = |s: &Brep| -> Vec<EdgeId> {
        s.edges()
            .filter(|e| e.fins().len() == 1)
            .filter(|e| match e.shape() {
                // a degree-1 NURBS edge of two points (a NURBS sheet's side) is its line
                EdgeShape::Curve { curve, .. } => {
                    matches!(curve, Curve::Circle(_)) || curve.as_line().is_some()
                }
                EdgeShape::Collapsed => false,
            })
            .map(scx_brep::Edge::id)
            .collect()
    };
    let points = |s: &Brep, e: EdgeId| -> Option<[Point3; 3]> {
        let edge = s.edge(e)?;
        let EdgeShape::Curve { curve, interval } = edge.shape() else {
            return None;
        };
        let [v0, v1] = edge.ends();
        let mid = curve.point(0.5 * (interval.min() + interval.max()));
        Some([s.vertex(v0)?.point(), s.vertex(v1)?.point(), mid])
    };
    let mut found = Vec::new();
    for ea in boundary(a) {
        let Some([a0, a1, am]) = points(a, ea) else {
            continue;
        };
        for eb in boundary(b) {
            let Some([b0, b1, bm]) = points(b, eb) else {
                continue;
            };
            let ends = (a0.distance(b0) <= res && a1.distance(b1) <= res)
                || (a0.distance(b1) <= res && a1.distance(b0) <= res);
            let kind = |s: &Brep, e| {
                s.edge(e).map(|e| match e.shape() {
                    EdgeShape::Curve { curve, .. } => curve.as_line().is_some(),
                    EdgeShape::Collapsed => false,
                })
            };
            if ends && am.distance(bm) <= res && kind(a, ea) == kind(b, eb) {
                found.push([ea, eb]);
            }
        }
    }
    let [edges] = found[..] else {
        return Err(refused(if found.is_empty() {
            SheetBlendRefusal::NoSharedEdge
        } else {
            SheetBlendRefusal::SharedEdges { count: found.len() }
        }));
    };
    let edge = a
        .edge(edges[0])
        .ok_or_else(|| refused(SheetBlendRefusal::NotEdge(edges[0])))?;
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return Err(refused(SheetBlendRefusal::NotEdge(edges[0])));
    };
    let t = 0.5 * (interval.min() + interval.max());
    let p = curve.point(t);
    let (fa, ia) = interior(a, edges[0], p, res)?;
    let (fb, ib) = interior(b, edges[1], p, res)?;
    Ok(Across {
        faces: [fa, fb],
        // the line a straight NURBS edge is, on its parameter
        curve: curve.as_line().map_or_else(|| curve.clone(), Curve::Line),
        interval: *interval,
        p,
        inward: [ia, ib],
    })
}

/// The face of `body` along boundary edge `e`, and its interior direction at `p` on the
/// edge: `n x T` of the face's use of it, the side the face lies on.
fn interior(
    body: &Brep,
    e: EdgeId,
    p: Point3,
    res: f64,
) -> Result<(FaceId, Vec3), SheetBlendError> {
    let defect = |why| SheetBlendError::Defect { why };
    let edge = body
        .edge(e)
        .ok_or_else(|| refused(SheetBlendRefusal::NotEdge(e)))?;
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return Err(refused(SheetBlendRefusal::NotEdge(e)));
    };
    // The edge's parameter at `p`: its own middle, or the other sheet's (within `res`).
    let t = 0.5 * (interval.min() + interval.max());
    if curve.point(t).distance(p) > res {
        return Err(refused(SheetBlendRefusal::NoSharedEdge));
    }
    let fin = edge
        .fins()
        .next()
        .ok_or_else(|| defect("a boundary edge's fin"))?;
    let f = body
        .face(fin.face)
        .ok_or_else(|| defect("the fin's face"))?;
    let u = f
        .uses()
        .find(|u| u.record().edge == e)
        .ok_or_else(|| defect("the face's use of the edge"))?;
    let UseGeom::Pcurve { curve: pc, .. } = u.geom() else {
        return Err(defect("a pcurve of the edge"));
    };
    let uv: Point2 = pc.point(t);
    let jet = curve.jet::<1>(t, Approach::Above);
    let tangent = match u.sense() {
        Sense::Forward => jet.d[0],
        Sense::Reversed => -jet.d[0],
    };
    let n = f
        .surface()
        .normal(uv, SIDES)
        .ok_or_else(|| defect("the face's normal at the edge"))?;
    let i = Vec3::from(n)
        .cross(tangent)
        .normalized()
        .ok_or_else(|| refused(SheetBlendRefusal::NotFinite))?;
    Ok((f.id(), Vec3::from(i)))
}

/// The section's circle across the edge at its middle.
fn circle_across(across: &Across, size: &Size, res: f64) -> Result<Ball, SheetBlendError> {
    let [ia, ib] = across.inward;
    let cos = ia.dot(ib).clamp(-1.0, 1.0);
    let theta = fmath::acos(cos);
    let half = 0.5 * theta;
    let radius = match *size {
        Size::Constant(r) => r.mm(),
        Size::ChordWidth(c) => {
            let c = c.mm();
            if !(c.is_finite() && c > res) {
                return Err(refused(SheetBlendRefusal::Size { value: c }));
            }
            c / (2.0 * fmath::cos(half))
        }
        _ => return Err(unsupported(SheetBlendUnsupported::Section)),
    };
    if !(radius.is_finite() && radius > res) {
        return Err(refused(SheetBlendRefusal::Size { value: radius }));
    }
    // Folded (no room between the sheets) or flat (nothing to round), as seen at the
    // round's own size.
    if radius * theta <= res || radius * (core::f64::consts::PI - theta) <= res {
        return Err(refused(SheetBlendRefusal::Angle { angle: theta }));
    }
    let (s, c) = fmath::sin_cos(half);
    let setback = radius * c / s;
    let bisector = (ia + ib)
        .normalized()
        .ok_or_else(|| refused(SheetBlendRefusal::Angle { angle: theta }))?;
    let centre = across.p + Vec3::from(bisector) * (radius / s);
    Ok(Ball {
        radius,
        setbacks: [setback; 2],
        centre,
        contacts: [across.p + ia * setback, across.p + ib * setback],
    })
}

fn make(e: impl Into<crate::MakeError>) -> SheetBlendError {
    SheetBlendError::Make(e.into())
}

fn interval(lo: f64, hi: f64) -> Result<Extent1d, SheetBlendError> {
    Extent1d::new(lo.min(hi), lo.max(hi)).ok_or(SheetBlendError::Defect {
        why: "an interval of the round",
    })
}

/// Two planes along a line: the cylinder about the line through the centre.
fn cylinder_round(
    across: &Across,
    line: &Line,
    sec: &Ball,
    cx: &mut Cx<'_>,
) -> Result<(Made<FaceId>, Round), SheetBlendError> {
    let defect = |why| SheetBlendError::Defect { why };
    let d = line.direction();
    let axis = Vec3::from(d.normalized().ok_or_else(|| defect("the round's axis"))?);
    let shift = sec.centre - across.p;
    let x = (sec.contacts[0] - sec.centre)
        .normalized()
        .ok_or_else(|| defect("the round's first contact"))?;
    let to_b = sec.contacts[1] - sec.centre;
    // The round turns from the first contact to the second about `z`, the short way.
    let turn = |z: Vec3| {
        let y = z.cross(Vec3::from(x));
        fmath::atan2(to_b.dot(y), to_b.dot(Vec3::from(x)))
    };
    // `axis` is a unit vector: a scaled one would scale the sine against the cosine.
    let z = if turn(axis) >= 0.0 { axis } else { -axis };
    let span = turn(z);
    let origin = line.origin() + shift;
    let frame = Frame::new(origin, z, Vec3::from(x)).ok_or_else(|| defect("the round's frame"))?;
    let cyl = Cylinder::new(frame, Length::from_mm(sec.radius), Sense::Forward)?;
    let zu = Vec3::from(frame.z());
    let height = |t: f64| (line.point(t) - line.origin()).dot(zu);
    let (h0, h1) = (height(across.interval.min()), height(across.interval.max()));
    let lo = cyl.from_step(Point2::new(0.0, h0.min(h1)));
    let hi = cyl.from_step(Point2::new(span, h0.max(h1)));
    let bx = Extent2d::from_intervals(interval(lo.x, hi.x)?, interval(lo.y, hi.y)?);
    let made = face(&Surface::Cylinder(cyl), &Bound::Box(bx), cx).map_err(make)?;
    Ok((made, Round::Cylinder))
}

/// Two surfaces of revolution along a circle of their axis: the torus (or sphere) the
/// section's circle turns into round the axis.
fn revolved_round(
    across: &Across,
    circle: &Circle,
    sec: &Ball,
    res: f64,
    cx: &mut Cx<'_>,
) -> Result<(Made<FaceId>, Round), SheetBlendError> {
    let defect = |why| SheetBlendError::Defect { why };
    let o = circle.frame().origin();
    let k = Vec3::from(circle.frame().z());
    let foot = |p: Point3| o + k * (p - o).dot(k);
    let centre_foot = foot(sec.centre);
    let major = (sec.centre - centre_foot).length();
    // The meridian frame at the edge's middle: `x` away from the axis, `z` along it in the
    // sense the edge turns.
    let x = (across.p - foot(across.p))
        .normalized()
        .ok_or_else(|| defect("the edge's radial direction"))?;
    let t_mid = 0.5 * (across.interval.min() + across.interval.max());
    let tangent = circle.jet::<1>(t_mid, Approach::Above).d[0];
    let z = if tangent.dot(k.cross(Vec3::from(x))) >= 0.0 {
        k
    } else {
        -k
    };
    let xv = Vec3::from(x);
    let half_span = 0.5 * across.interval.length();
    let meridian = |p: Point3, c: Point3| {
        let w = p - c;
        fmath::atan2(w.dot(z), w.dot(xv))
    };
    let radius = Length::from_mm(sec.radius);
    let (surface, round, v) = if major <= res {
        let frame = Frame::new(centre_foot, z, xv).ok_or_else(|| defect("the round's frame"))?;
        let sphere = Sphere::new(frame, radius, Sense::Forward)?;
        let lat = sec.contacts.map(|p| meridian(p, sec.centre));
        if lat.iter().any(|l| l.abs() > core::f64::consts::FRAC_PI_2) {
            return Err(unsupported(SheetBlendUnsupported::SpindleTorus));
        }
        let lo = sphere.from_step(Point2::new(-half_span, lat[0].min(lat[1])));
        let hi = sphere.from_step(Point2::new(half_span, lat[0].max(lat[1])));
        (Surface::Sphere(sphere), Round::Sphere, [lo, hi])
    } else {
        let frame = Frame::new(centre_foot, z, xv).ok_or_else(|| defect("the round's frame"))?;
        let torus = Torus::new(frame, Length::from_mm(major), radius, Sense::Forward)?;
        // The tube's angle about the centre's circle, in the meridian at `u = 0`.
        let ring = centre_foot + xv * major;
        let va = meridian(sec.contacts[0], ring);
        let mut vb = meridian(sec.contacts[1], ring);
        // The short way round from the first contact to the second.
        while vb - va > core::f64::consts::PI {
            vb -= core::f64::consts::TAU;
        }
        while va - vb > core::f64::consts::PI {
            vb += core::f64::consts::TAU;
        }
        let lo = torus.from_step(Point2::new(-half_span, va.min(vb)));
        let hi = torus.from_step(Point2::new(half_span, va.max(vb)));
        (Surface::Torus(torus), Round::Torus, [lo, hi])
    };
    let bx = Extent2d::from_intervals(interval(v[0].x, v[1].x)?, interval(v[0].y, v[1].y)?);
    let made = face(&surface, &Bound::Box(bx), cx).map_err(make)?;
    Ok((made, round))
}

/// The edge the round runs along, and what the sheets are about it.
#[derive(Clone, Copy)]
enum Edge<'a> {
    /// Two planes meeting on a line.
    Straight(&'a Line),
    /// Two surfaces of revolution about the axis of this circle.
    Turned(&'a Circle),
}

/// The centre's circle round the axis of a turned edge.
struct Ring {
    /// The axis point at the centre's height.
    foot: Point3,
    /// The centre's distance from the axis.
    major: f64,
    /// The centre's side of the axis along the edge's radial direction (positive: the
    /// same side as the edge).
    outside: f64,
}

fn ring_of(across: &Across, circle: &Circle, sec: &Ball) -> Result<Ring, SheetBlendError> {
    let o = circle.frame().origin();
    let k = Vec3::from(circle.frame().z());
    let foot = |p: Point3| o + k * (p - o).dot(k);
    let radial = (across.p - foot(across.p))
        .normalized()
        .ok_or(SheetBlendError::Defect {
            why: "the edge's radial direction",
        })?;
    let foot_c = foot(sec.centre);
    Ok(Ring {
        foot: foot_c,
        major: (sec.centre - foot_c).length(),
        outside: (sec.centre - foot_c).dot(Vec3::from(radial)),
    })
}

/// Where the round touches each sheet: the edge moved by the setback along each sheet's
/// interior, on the edge's own parameter.
fn contacts(across: &Across, edge: Edge<'_>, sec: &Ball) -> Result<[Contact; 2], SheetBlendError> {
    let defect = |why| SheetBlendError::Defect { why };
    let one = |p: Point3| -> Result<Contact, SheetBlendError> {
        let curve = match edge {
            Edge::Straight(line) => Curve::Line(
                Line::new(line.origin() + (p - across.p), line.direction())
                    .map_err(|_| defect("a contact line"))?,
            ),
            Edge::Turned(circle) => {
                let o = circle.frame().origin();
                let k = Vec3::from(circle.frame().z());
                let at = o + k * (p - o).dot(k);
                let f = circle.frame();
                let frame = Frame::new(at, Vec3::from(f.z()), Vec3::from(f.x()))
                    .ok_or_else(|| defect("a contact circle's frame"))?;
                let curve = Circle::new(frame, Length::from_mm((p - at).length()), circle.sense())
                    .map_err(|_| unsupported(SheetBlendUnsupported::SpindleTorus))?;
                Curve::Circle(curve)
            }
        };
        Ok(Contact {
            curve,
            interval: across.interval,
        })
    };
    let [pa, pb] = sec.contacts;
    Ok([one(pa)?, one(pb)?])
}

const fn smooth_order(o: SmoothOrder) -> usize {
    // Contact of order `n + 1` for a Gⁿ section (research 80 §15).
    match o {
        SmoothOrder::G2 => 3,
        SmoothOrder::G3 => 4,
        SmoothOrder::G4 => 5,
    }
}

/// What the rolling blend is built from.
struct Ends<'a> {
    across: &'a Across,
    edge: Edge<'a>,
    sec: &'a Ball,
    contacts: &'a [Contact; 2],
    ring: Option<&'a Ring>,
}

/// The uv of `p` on `s`: the foot of its nearest point.
///
/// # Errors
///
/// [`SheetBlendError::Surface`] with the inversion's own cause (a spent budget, a set stop
/// (PF1489) or the search's defect); [`SheetBlendRefusal::NotFinite`] where the foot is not
/// finite (a point that is not finite has none). No NaN foot is returned (PF1497).
fn uv_of(
    s: &Surface,
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Point2, SheetBlendError> {
    let at = s
        .invert(p, None, None, budget, stop)
        .map_err(SheetBlendError::Surface)?
        .foot()
        .at;
    if at.x.is_finite() && at.y.is_finite() {
        Ok(at)
    } else {
        Err(refused(SheetBlendRefusal::NotFinite))
    }
}

/// The rail of `contact` on `s`: the uv of the contact's point at every parameter. A seed
/// only (the station is solved from it), so a line through two nearby points serves where the
/// uv is linear in the parameter (a cylinder, cone, sphere or torus about the axis, a plane
/// along a line); a plane across the axis gets its circle.
fn rail_of(
    s: &Surface,
    contact: &Curve,
    t: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Curve2, SheetBlendError> {
    let defect = |why| SheetBlendError::Defect { why };
    let mut at = |t: f64| uv_of(s, contact.point(t), &mut *budget, stop);
    let dt = 1e-3;
    let (p, fwd, back) = (at(t)?, at(t + dt)?, at(t - dt)?);
    // Whichever side does not cross the seam of a periodic uv.
    let step = |q: Point2| Vec2::new((q.x - p.x) / dt, (q.y - p.y) / dt);
    let d = [step(fwd), Vec2::new(-step(back).x, -step(back).y)]
        .into_iter()
        .min_by(|a, b| a.length().total_cmp(&b.length()))
        .ok_or_else(|| defect("a rail direction"))?;
    if !(d.x.is_finite() && d.y.is_finite()) {
        return Err(defect("a rail's uv"));
    }
    if let (Surface::Plane(_), Curve::Circle(c)) = (s, contact) {
        // The circle in the plane's uv: centre at the axis, `x` to the point at `t = 0`.
        let start = at(0.0)?;
        let centre = uv_of(s, c.frame().origin(), budget, stop)?;
        let frame = Frame2::new(centre, Vec2::new(start.x - centre.x, start.y - centre.y))
            .ok_or_else(|| defect("a rail circle's frame"))?;
        let (rx, ry) = (p.x - centre.x, p.y - centre.y);
        let sense = if rx * d.y - ry * d.x >= 0.0 {
            Sense::Forward
        } else {
            Sense::Reversed
        };
        let circle = Circle2::new(frame, c.radius(), sense).map_err(|_| defect("a rail circle"))?;
        return Ok(Curve2::Circle(circle));
    }
    let origin = Point2::new(p.x - t * d.x, p.y - t * d.y);
    Line2::new(origin, d)
        .map(Curve2::Line)
        .map_err(|_| defect("a rail line"))
}

/// The blend of the two sheets over the edge: the centre's curve (the edge's line or circle
/// moved to the centre) on the edge's own parameter, each support's side from the ball's
/// place, each rail the contact's uv.
fn rolling_blend(
    e: &Ends<'_>,
    sheets: [&Surface; 2],
    size: Size,
    section: Section,
    cx: &Cx<'_>,
) -> Result<Blend, SheetBlendError> {
    let defect = |why| SheetBlendError::Defect { why };
    let spine = match (e.edge, e.ring) {
        (Edge::Straight(line), _) => Curve::Line(
            Line::new(
                line.origin() + (e.sec.centre - e.across.p),
                line.direction(),
            )
            .map_err(|_| defect("the spine line"))?,
        ),
        (Edge::Turned(circle), Some(r)) => {
            let f = circle.frame();
            let frame = Frame::new(r.foot, Vec3::from(f.z()), Vec3::from(f.x()))
                .ok_or_else(|| defect("the spine's frame"))?;
            Curve::Circle(
                Circle::new(frame, Length::from_mm(r.major), circle.sense())
                    .map_err(|_| defect("the spine circle"))?,
            )
        }
        (Edge::Turned(_), None) => return Err(defect("a turned edge without its ring")),
    };
    let t = 0.5 * (e.across.interval.min() + e.across.interval.max());
    let mut budget = cx.budget();
    let mut support = |i: usize| -> Result<Support, SheetBlendError> {
        let (Some(&s), Some(contact)) = (sheets.get(i), e.contacts.get(i)) else {
            return Err(defect("a support's sheet"));
        };
        let foot = contact.curve.point(t);
        let n = s
            .normal(uv_of(s, foot, &mut budget, cx.stop)?, [Approach::Above; 2])
            .ok_or_else(|| defect("a sheet's normal at its contact"))?;
        let side = if (e.sec.centre - foot).dot(Vec3::from(n)) >= 0.0 {
            Side::Front
        } else {
            Side::Back
        };
        Ok(Support::new(
            Arc::new(s.clone()),
            side,
            rail_of(s, &contact.curve, t, &mut budget, cx.stop)?,
        ))
    };
    Blend::new([support(0)?, support(1)?], spine, size, section).map_err(|_| {
        refused(SheetBlendRefusal::Size {
            value: e.sec.radius,
        })
    })
}

/// The exact round of the blend, if it is one: with the size as asked, else (a chord width
/// that the exact classes read only along lines) with the radius the sheets' angle gives at
/// the edge, which by their symmetry about the edge is the radius everywhere.
fn exact_round(
    blend: &Blend,
    e: &Ends<'_>,
    sheets: [&Surface; 2],
    size: &Size,
    section: Section,
    cx: &Cx<'_>,
) -> Result<Option<ExactRound>, SheetBlendError> {
    if let Some(x) = blend.exact() {
        return Ok(Some(x));
    }
    if matches!(size, Size::Constant(_)) {
        return Ok(None);
    }
    let fixed = Size::Constant(Length::from_mm(e.sec.radius));
    Ok(rolling_blend(e, sheets, fixed, section, cx)?.exact())
}

/// The rolling blend's face over the edge's interval and the section's `[0, 1]`: the net
/// built and certified by the blend, the surface carrying the blend as its definition, the
/// face's front the side support 0's normal is on.
fn rolling_face(
    blend: &Blend,
    across: &Across,
    res: f64,
    cx: &mut Cx<'_>,
) -> Result<(Made<FaceId>, NetProof), SheetBlendError> {
    let defect = |why| SheetBlendError::Defect { why };
    // A whole turn's net meets its own seam, which the face refuses (MK15b): say so before
    // certifying a turn of spans for it.
    if matches!(across.curve, Curve::Circle(_))
        && across.interval.length() >= core::f64::consts::TAU - res
    {
        return Err(SheetBlendError::Make(crate::MakeError::Unsupported(
            crate::Unsupported::NurbsFace,
        )));
    }
    let net = blend
        .to_nurbs(
            across.interval,
            res,
            NetFit::Exact,
            &mut cx.budget(),
            cx.stop,
        )
        .map_err(SheetBlendError::Net)?;
    let mut surface = BlendSurface::from(net.clone());
    let mid = {
        let d = surface.net().domain();
        Point2::new(
            0.5 * (d.x_interval().min() + d.x_interval().max()),
            d.y_interval().min(),
        )
    };
    let probe = Surface::Procedural(Arc::new(
        Procedural::new(Definition::Blend(surface.clone()))
            .map_err(|e| SheetBlendError::Surface(SurfaceError::Procedural(e)))?,
    ));
    let toward = probe
        .normal(mid, [Approach::Above; 2])
        .ok_or_else(|| defect("the rolling face's normal"))?;
    let [first, _] = blend.supports();
    // the spine parameter at the net's `u` (a revolution net's is the arcs map's)
    let t = net.leader().t(mid.x);
    let want = first
        .surface()
        .normal(first.rail().point(t), [Approach::Above; 2])
        .ok_or_else(|| defect("the first sheet's normal"))?;
    if Vec3::from(toward).dot(Vec3::from(want)) < 0.0 {
        surface = BlendSurface::placed(net, &scx_num::math::Affine::IDENTITY, [false, true])?;
    }
    let procedural = Procedural::new(Definition::Blend(surface))
        .map_err(|e| SheetBlendError::Surface(SurfaceError::Procedural(e)))?;
    let proof = procedural.proof();
    let domain = procedural.net().domain();
    let bound = Bound::Box(Extent2d::from_intervals(
        domain.x_interval(),
        domain.y_interval(),
    ));
    let nurbs = procedural.net().clone();
    let surface = Surface::Procedural(Arc::new(procedural));
    let made = crate::face_nurbs::nurbs_face(&surface, &nurbs, &bound, &mut cx.budget(), *cx.doc)?;
    Ok((made, proof))
}

#[cfg(test)]
mod tests {
    use scx_num::budget::{Budget, Stop};
    use scx_num::frame::Frame;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_surface::{Plane, Surface};

    use super::uv_of;
    use crate::sheet_blend::error::{SheetBlendError, SheetBlendRefusal};

    fn plane() -> Surface {
        let frame = Frame::new(Point3::ORIGIN, Vec3::Z, Vec3::X).expect("frame");
        Surface::Plane(Plane::new(frame))
    }

    // PF1497: a point with no foot is a typed refusal, never a NaN uv handed on to the rail.
    #[test]
    fn a_point_with_no_foot_is_refused_not_a_nan_uv() {
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let nan = Point3::new(f64::NAN, 1.0, 2.0);
        assert_eq!(
            uv_of(&plane(), nan, &mut budget, &stop),
            Err(SheetBlendError::Refused(SheetBlendRefusal::NotFinite))
        );
        let uv = uv_of(&plane(), Point3::new(3.0, -4.0, 5.0), &mut budget, &stop).expect("a foot");
        assert_eq!((uv.x, uv.y), (3.0, -4.0));
    }
}
