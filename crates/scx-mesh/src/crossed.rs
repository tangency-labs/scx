// Written for solidcorex. Apache-2.0.
//! A solid cut through along several axes, such as a block bored on two: the intersection of its
//! straight extrusions, one along each axis whose two end caps match (#23546; the pin's
//! `mesh_reconstruction::crossed`).
//!
//! The extrusion of a solid's end caps holds the solid when every point of it projects into the
//! caps' section, and the intersection of such extrusions is the solid's visual hull from those
//! directions (A. Laurentini, "The visual hull concept for silhouette-based image
//! understanding", IEEE PAMI 16(2), 1994). The solid built is the first extrusion less the holes
//! of the others' sections, which holds their intersection. It is taken only when
//!
//! - every hole of every section is one circle and the first section is one region with a
//!   convex outline;
//! - every source vertex lies inside every extrusion, within the fit;
//! - every source triangle is a cap triangle of the first extrusion or lies whole within the fit
//!   of one of its walls or of a hole's wall of a later one (the chord certificate), and keeps
//!   out of every hole but for the fit along its wall, which a triangle on one wall can cross
//!   with all its corners outside: so the source lies on the built solid's boundary.
//!
//! Then the volumes must agree within the fit times the source's area, plus the rounding of the
//! caps' section: where the built boundary follows the source within the fit, the solids differ
//! by at most a band that wide along the source's surface. A larger difference is boundary the
//! source does not have, such as a part of the first extrusion that no source triangle lies on.
//! The distance proof ([`prove_fit`]) is not used: the body's edges (the curves where bores
//! meet) have no closed form for it ([`crate::MeshCause::EdgeKind`]), so the form is decided up
//! front by the pin's own acceptance, and its proof is [`Short::Certified`].
//!
//! | solidcore at the pin | here |
//! |---|---|
//! | `crossed::reconstruct`, `refusal` | [`crossed_on`] (`refusal`'s `Failed` split is not needed: a Boolean that refuses or fails declines as [`NotCrossed::Join`], a stop or the budget ends the operation as an error) |
//! | `crossed::candidate` | [`crossed_on`]; the cap-matching prism reader is `extrusion::cap_prism` (`prism(.., Sides::Any)`) |
//! | `inside`, `circle`, `convex`, `clear_of_holes`, `bounds` | private, same rules |
//! | `distance_to_triangle` | [`scx_num::line::triangle_point_distance_2d`] |
//! | the volume check | [`crossed_on`] (whole; `scx_mass::volume` for the pin's `native::volume`) |
//! | `MAX_WALL_WORK`, `MAX_FACES` caps | none: the work is charged to the budget |
//!
//! Deviations: the pin's tool seam turned a quarter turn (a way round its Boolean's seam
//! failure) is kept: the tool's frame has its x axis along the section's y axis.
//! Units of work charged: those of the prism readers, one per vertex and per triangle tested,
//! the Booleans' and the volume's.

use core::f64::consts::{PI, TAU};

use scx_boolean::{BooleanError, BooleanOp, boolean};
use scx_brep::Brep;
use scx_brep::op::Cx;
use scx_make::{MakeError, Span, Unsupported, prism};
use scx_mass::{MassError, RelAccuracy, volume};
use scx_num::budget::{Budget, Exhausted};
use scx_num::fmath::{atan2, cos, sin};
use scx_num::frame::{Frame, Sense};
use scx_num::line::triangle_point_distance_2d;
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::Point3;
use scx_planar::{Place, Region, Segment};

use crate::distance::{Fit, Proof, Short};
use crate::error::{MeshError, MeshRefusal};
use crate::extrusion::{Recognised, Swept, axis_normals, cap_prism, segment_distance};
use crate::mesh::TriMesh;

/// A mesh recognised as an intersection of extrusions.
#[derive(Debug, Clone)]
pub struct Crossed {
    /// The first extrusion less the holes of the others' sections.
    pub body: Brep,
    /// How many extrusions were intersected (two or more).
    pub axes: usize,
    /// [`Proof::Unproven`] with [`Short::Certified`]: accepted by its certificates and volume.
    pub proof: Proof,
    /// The volume of [`Crossed::body`] less the mesh's, which is within the fit times the
    /// mesh's area.
    pub volume_gap: f64,
}

/// Why a mesh is not an intersection of extrusions: the first reason met (R14).
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum NotCrossed {
    /// Fewer than two axes have matching end caps.
    TooFewAxes,
    /// The first section is not one region with a convex outline, or a hole of a section is
    /// not one circle.
    Sections,
    /// A vertex outside an extrusion by more than the fit.
    Outside {
        /// The vertex.
        vertex: u32,
    },
    /// A triangle that is not a cap of the first extrusion nor on a wall of it or of a later
    /// one's hole.
    OffBoundary {
        /// The triangle.
        triangle: u32,
    },
    /// A triangle that crosses a hole of a section: the solid built has no material there.
    InHole {
        /// The triangle.
        triangle: u32,
    },
    /// A tool of a hole was not built (its circle is not a region at this resolution, or MK14
    /// refused it).
    Tool,
    /// A Boolean cutting a hole refused or failed.
    Join(BooleanError),
    /// The built solid's volume differs from the mesh's by more than the fit allows, or is
    /// not measured to a usable accuracy.
    Volume,
}

/// One extrusion of the mesh's end caps along an axis.
struct Axis {
    swept: Swept,
    /// The sine of the angle the mesh's rounding may have turned its normal by (0 exact).
    turn: f64,
}

impl Axis {
    fn frame(&self) -> &Frame {
        &self.swept.frame
    }

    fn lo(&self) -> f64 {
        self.swept.span.start.mm()
    }

    fn hi(&self) -> f64 {
        self.swept.span.end.mm()
    }

    /// The point's height along the axis and its coordinates in the section's plane.
    fn at(&self, p: Point3) -> (f64, Point2) {
        let f = self.frame();
        let d = p - f.origin();
        (
            d.dot(f.z().as_vec()),
            Point2::new(d.dot(f.x().as_vec()), d.dot(f.y().as_vec())),
        )
    }

    fn holes(&self) -> impl Iterator<Item = &[Segment]> {
        self.swept
            .regions
            .iter()
            .flat_map(|r| r.holes().iter().map(scx_planar::Loop::segments))
    }
}

/// The mesh as the intersection of the extrusions of its matching end caps, accepted by the
/// two-sided proof (see the module).
///
/// # Errors
///
/// - [`MeshRefusal::DeviationBelowResolution`] for a deviation below the resolution or not
///   finite; [`MeshRefusal::OpenEdge`] for a mesh that is not closed.
/// - [`MeshError::Exhausted`], [`MeshError::Stopped`], and the errors of the prisms' and the
///   proof's construction.
pub fn crossed(
    mesh: &TriMesh,
    fit: Fit,
    cx: &mut Cx<'_>,
) -> Result<Recognised<Crossed, NotCrossed>, MeshError> {
    let zone = cx.doc.resolution().zone().mm();
    let deviation = fit.deviation.mm();
    if !(deviation.is_finite() && deviation >= zone) {
        return Err(MeshError::Refused(MeshRefusal::DeviationBelowResolution));
    }
    mesh.check_closed()?;
    let mut budget = cx.budget();
    crossed_on(mesh, fit, cx, &mut budget)
}

/// [`crossed`] of a closed mesh and a checked fit, charged to `budget`.
pub(crate) fn crossed_on(
    mesh: &TriMesh,
    fit: Fit,
    cx: &mut Cx<'_>,
    budget: &mut Budget,
) -> Result<Recognised<Crossed, NotCrossed>, MeshError> {
    let not = |why| Ok(Recognised::NotRecognised { why });
    let zone = cx.doc.resolution().zone().mm();
    let tolerance = fit.deviation.mm();
    let size = size(mesh);
    let mut axes: Vec<Axis> = Vec::new();
    for normal in axis_normals(mesh, budget, cx.stop)? {
        // a normal within the source's rounding of an axis already taken is that axis (each
        // turned by the mesh's own rounding at most `turn`)
        if axes.iter().any(|a| {
            size * a.frame().z().as_vec().cross(normal.normal).length()
                <= zone * 3.0 + size * (a.turn + normal.turn)
        }) {
            continue;
        }
        if let Recognised::Found(swept) = cap_prism(mesh, normal, fit, cx, budget)? {
            axes.push(Axis {
                swept,
                turn: normal.turn,
            });
        }
    }
    if axes.len() < 2 {
        return not(NotCrossed::TooFewAxes);
    }
    // The tests below hold a triangle in the built solid for these sections only: a convex
    // first outline holds every triangle whose corners it holds, and a circle's inside less the
    // tolerance is a disk a triangle can be measured against.
    let straight = zone / size.max(1.0);
    let convex_first = axes.first().is_some_and(|first| {
        matches!(first.swept.regions.as_slice(), [region] if convex(region.outer().segments(), straight))
    });
    if !(convex_first
        && axes
            .iter()
            .flat_map(Axis::holes)
            .all(|h| circle(h).is_some()))
    {
        return not(NotCrossed::Sections);
    }
    for (i, &p) in mesh.positions().iter().enumerate() {
        budget
            .charge(axes.len() as u64)
            .map_err(MeshError::Exhausted)?;
        if !axes.iter().all(|a| inside(a, p, tolerance)) {
            return not(NotCrossed::Outside { vertex: i as u32 });
        }
    }
    let mut area = 0.0;
    for (i, t) in mesh.triangles().iter().enumerate() {
        budget
            .charge(axes.len() as u64)
            .map_err(MeshError::Exhausted)?;
        let p = mesh.positions();
        let (Some(&a), Some(&b), Some(&c)) = (
            p.get(t[0].index()),
            p.get(t[1].index()),
            p.get(t[2].index()),
        ) else {
            continue;
        };
        area += (b - a).cross(c - a).length() * 0.5;
        let corners = [a, b, c];
        // A face of the solid built below lies on the first extrusion or on a later one's
        // hole: a triangle on a later extrusion's outline or cap would be material it keeps.
        let on_first = axes
            .first()
            .is_some_and(|first| bounds(first, corners, tolerance, Bound::Whole));
        if !on_first
            && !axes
                .iter()
                .skip(1)
                .any(|a| bounds(a, corners, tolerance, Bound::Holes))
        {
            return not(NotCrossed::OffBoundary { triangle: i as u32 });
        }
        // A wall triangle runs along its own axis and can cross another extrusion's hole with
        // its corners outside it: the solid built below has no material there.
        if !axes.iter().all(|a| clear_of_holes(a, corners, tolerance)) {
            return not(NotCrossed::InHole { triangle: i as u32 });
        }
    }
    // The first extrusion less each hole of the others' sections, swept past the solid at both
    // ends: no face of a tool lies on a face of the first, as the faces of two extrusions of one
    // block would.
    let mut rest = axes.into_iter();
    let Some(first) = rest.next() else {
        return not(NotCrossed::TooFewAxes);
    };
    let mut body = first.swept.made.body;
    let count = rest.len() + 1;
    for axis in rest {
        let length = axis.hi() - axis.lo() + 2.0 * size;
        // The tool's frame: its origin `size` below the lower cap, its x axis along the
        // section's y axis (a fitted circle's seam starts on x: the seams of two bores at one
        // height then do not lie in one plane, which the Boolean cannot take; the pin's quarter
        // turn of the seam).
        let f = axis.frame();
        let origin = f.origin() + f.z().as_vec() * (axis.lo() - size);
        let Some(tool_frame) = Frame::new(origin, f.z().as_vec(), f.y().as_vec()) else {
            return not(NotCrossed::Tool);
        };
        let holes: Vec<(Point2, f64)> = axis.holes().filter_map(circle).collect();
        for (centre, radius) in holes {
            poll(cx)?;
            // the hole's centre in the tool's frame: x' = y, y' = -x
            let local = Point2::new(centre.y, -centre.x);
            let outer = vec![Segment::circle(local, radius, Sense::Forward)];
            let Ok(region) = Region::new(outer, Vec::new(), cx.doc.resolution()) else {
                return not(NotCrossed::Tool);
            };
            let span = Span::new(Length::from_mm(0.0), Length::from_mm(length));
            let tool = match prism(&[region], &tool_frame, span, cx) {
                Ok(m) => m,
                Err(MakeError::Unsupported(Unsupported::Profile(_))) => {
                    return not(NotCrossed::Tool);
                }
                Err(e) => return Err(MeshError::Make(Box::new(e))),
            };
            match crate::parts::join_on(cx, budget, |step| {
                boolean(&body, &tool.body, BooleanOp::Subtract, step)
            })? {
                Ok(d) => body = d.body,
                Err(e) => return not(NotCrossed::Join(e)),
            }
        }
    }
    // Where the built boundary follows the source within the fit, the two solids differ by at
    // most a band that wide along the source's surface (its area times the fit) and the cap
    // triangles' rounding across a section (the zone times the size squared).
    let original = mesh_volume(mesh);
    let allowed = area * tolerance + zone * size * size;
    if !(original.is_finite() && original > 0.0) {
        return not(NotCrossed::Volume);
    }
    // measured to half the allowance, so that a body within it is not refused by the measure
    let accuracy = RelAccuracy::new((0.5 * allowed / original).min(1.0));
    let (Ok(accuracy), true) = (accuracy, allowed > 0.0) else {
        return not(NotCrossed::Volume);
    };
    let measured = match volume(&body, accuracy, cx.scratch, budget, cx.stop) {
        Ok(measured) => measured,
        // A run cut short says nothing of the mesh.
        Err(MassError::Cancelled) => return Err(MeshError::Stopped),
        Err(MassError::Exhausted { limit }) => {
            return Err(MeshError::Exhausted(Exhausted { limit }));
        }
        Err(_) => return not(NotCrossed::Volume),
    };
    if let Some(owed) = measured.owed {
        // scx's own integration retry made part of the measure (PF1222).
        cx.scratch.owe(owed, None);
    }
    let gap = measured.value - original;
    if gap.abs() > allowed {
        return not(NotCrossed::Volume);
    }
    Ok(Recognised::Found(Crossed {
        body,
        axes: count,
        proof: Proof::Unproven {
            why: Short::Certified,
        },
        volume_gap: gap,
    }))
}

/// The signed volume the mesh encloses, from its first corner.
fn mesh_volume(mesh: &TriMesh) -> f64 {
    let p = mesh.positions();
    let at = |v: crate::VertexId| p.get(v.index()).copied().unwrap_or(Point3::ORIGIN);
    let Some(base) = mesh.triangles().first().map(|t| at(t[0])) else {
        return 0.0;
    };
    mesh.triangles()
        .iter()
        .map(|t| {
            let [a, b, c] = t.map(|v| at(v) - base);
            a.dot(b.cross(c))
        })
        .sum::<f64>()
        / 6.0
}

fn poll(cx: &Cx<'_>) -> Result<(), MeshError> {
    cx.stop.check().map_err(|_| MeshError::Stopped)
}

/// The mesh's largest extent along an axis of the world.
fn size(mesh: &TriMesh) -> f64 {
    let span = |f: fn(&Point3) -> f64| {
        let (lo, hi) = mesh
            .positions()
            .iter()
            .map(f)
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), v| {
                (lo.min(v), hi.max(v))
            });
        hi - lo
    };
    span(|p| p.x).max(span(|p| p.y)).max(span(|p| p.z))
}

/// Whether the point is inside the extrusion or within `tolerance` of its boundary.
fn inside(axis: &Axis, p: Point3, tolerance: f64) -> bool {
    let (h, q) = axis.at(p);
    if !(axis.lo() - tolerance..=axis.hi() + tolerance).contains(&h) {
        return false;
    }
    for region in &axis.swept.regions {
        let near = std::iter::once(region.outer())
            .chain(region.holes())
            .flat_map(scx_planar::Loop::segments)
            .any(|s| segment_distance(s, q) <= tolerance);
        if near {
            return true;
        }
        if region.classify(q) == Ok(Place::Inside) {
            return true;
        }
    }
    false
}

/// The centre and radius of a hole that is one full circle.
fn circle(hole: &[Segment]) -> Option<(Point2, f64)> {
    match hole {
        [Segment::Circle { centre, radius, .. }] => Some((*centre, *radius)),
        _ => None,
    }
}

/// Whether the loop turns one way only, once round, a corner by less than `straight` (its
/// angle) not counting: the outline of a convex section, which holds the segment between any
/// two points it holds. A turn back on itself (half a turn at a corner) or a second time round
/// is not.
fn convex(outline: &[Segment], straight: f64) -> bool {
    // a segment's direction where it starts and ends, and which way it turns between
    let tangent = |angle: f64, turn: f64| Vec2::new(-sin(angle), cos(angle)) * turn.signum();
    let mut ends = Vec::new();
    for seg in outline {
        match *seg {
            Segment::Line { start, end } => {
                let Some(along) = (end - start).normalized() else {
                    return false;
                };
                let along = along.as_vec();
                ends.push((along, along, 0.0));
            }
            Segment::Arc {
                centre,
                start,
                end,
                sense,
            } => {
                let (a, b) = (start - centre, end - centre);
                let (a0, a1) = (atan2(a.y, a.x), atan2(b.y, b.x));
                let sweep = match sense {
                    Sense::Forward => (a1 - a0).rem_euclid(TAU),
                    Sense::Reversed => -(a0 - a1).rem_euclid(TAU),
                };
                ends.push((tangent(a0, sweep), tangent(a1, sweep), sweep));
            }
            Segment::Circle { sense, .. } => {
                let t = tangent(0.0, sense.sign());
                ends.push((t, t, TAU * sense.sign()));
            }
            _ => return false,
        }
    }
    let mut turns = ends.iter().map(|end| end.2).collect::<Vec<_>>();
    for (before, after) in ends.iter().zip(ends.iter().cycle().skip(1)) {
        let turn = atan2(
            before.1.x * after.0.y - before.1.y * after.0.x,
            before.1.dot(after.0),
        );
        if turn.abs() >= PI - straight {
            return false;
        }
        if turn.abs() > straight {
            turns.push(turn);
        }
    }
    let total: f64 = turns.iter().sum();
    let one_way = turns.iter().all(|&t| t >= 0.0) || turns.iter().all(|&t| t <= 0.0);
    // The corners left out turn by at most `straight` each.
    one_way && (total.abs() - TAU).abs() <= straight * (turns.len() + ends.len()) as f64
}

/// Whether the triangle, seen along the extrusion's axis, keeps out of each of its section's
/// holes (one circle each) but for `tolerance` inside the circle.
fn clear_of_holes(axis: &Axis, corners: [Point3; 3], tolerance: f64) -> bool {
    let projected = corners.map(|p| axis.at(p).1);
    axis.holes().all(|hole| {
        circle(hole).is_some_and(|(centre, radius)| {
            triangle_point_distance_2d(centre, projected) >= radius - tolerance
        })
    })
}

/// Which part of an extrusion's boundary a triangle may lie on.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Bound {
    /// Its caps and all its walls: the extrusion the solid is cut from.
    Whole,
    /// The walls of its sections' holes only: the tools cut from it.
    Holes,
}

/// Whether the triangle is one of the extrusion's cap triangles (within the zone its caps
/// were read in of a cap's plane: the resolution's, widened by the mesh's rounding) or lies
/// whole within `tolerance` of one of its walls, for the part of the boundary `bound` allows.
fn bounds(axis: &Axis, corners: [Point3; 3], tolerance: f64, bound: Bound) -> bool {
    let at = corners.map(|p| axis.at(p));
    let zone = axis.swept.zone;
    if bound == Bound::Whole
        && [axis.lo(), axis.hi()]
            .iter()
            .any(|level| at.iter().all(|(h, _)| (h - level).abs() <= zone))
    {
        return true;
    }
    if !at
        .iter()
        .all(|(h, _)| (axis.lo() - tolerance..=axis.hi() + tolerance).contains(h))
    {
        return false;
    }
    let projected = at.map(|(_, q)| q);
    match bound {
        Bound::Whole => axis.swept.regions.iter().any(|region| {
            std::iter::once(region.outer())
                .chain(region.holes())
                .any(|l| certified(&projected, l.segments(), tolerance))
        }),
        Bound::Holes => axis.holes().any(|h| certified(&projected, h, tolerance)),
    }
}

/// Whether the projected triangle lies whole within `tolerance` of one of the loop's walls,
/// line or circular, by chord and angular bounds (the pin's `curves::certified`).
fn certified(points: &[Point2; 3], curves: &[Segment], tolerance: f64) -> bool {
    curves.iter().any(|curve| match *curve {
        Segment::Line { .. } => points
            .iter()
            .all(|&p| segment_distance(curve, p) <= tolerance),
        Segment::Arc {
            centre,
            start,
            end,
            sense,
        } => {
            let radius = centre.distance(start);
            arc_certified(
                points,
                curve,
                (centre, radius),
                (start, end, sense),
                curves,
                tolerance,
            )
        }
        Segment::Circle { centre, radius, .. } => {
            circle_certified(points, centre, radius, tolerance)
        }
        _ => false,
    })
}

/// A triangle against a circle: every corner within `radius + tolerance` of the centre, and the
/// triangle no nearer the centre than `radius - tolerance` (so it lies in the band, not across
/// the disc).
fn circle_certified(points: &[Point2; 3], centre: Point2, radius: f64, tolerance: f64) -> bool {
    if points
        .iter()
        .any(|p| p.distance(centre) > radius + tolerance)
    {
        return false;
    }
    triangle_point_distance_2d(centre, *points) >= radius - tolerance
}

/// An arc's start angle and signed sweep.
fn arc_angles(centre: Point2, start: Point2, end: Point2, sense: Sense) -> (f64, f64) {
    let (a, b) = (start - centre, end - centre);
    let (a0, a1) = (atan2(a.y, a.x), atan2(b.y, b.x));
    let sweep = match sense {
        Sense::Forward => (a1 - a0).rem_euclid(TAU),
        Sense::Reversed => -(a0 - a1).rem_euclid(TAU),
    };
    (a0, sweep)
}

fn arc_certified(
    points: &[Point2; 3],
    curve: &Segment,
    (centre, radius): (Point2, f64),
    (start, end, sense): (Point2, Point2, Sense),
    curves: &[Segment],
    tolerance: f64,
) -> bool {
    if !circle_certified(points, centre, radius, tolerance) {
        return false;
    }
    // arcs of the loop round the same circle that together turn all the way: the band holds
    let full: f64 = curves
        .iter()
        .filter_map(|c| match *c {
            Segment::Arc {
                centre: k,
                start: s,
                end: e,
                sense: n,
            } if k.distance(centre) < 1e-8 && (k.distance(s) - radius).abs() < 1e-8 => {
                Some(arc_angles(k, s, e, n).1.abs())
            }
            _ => None,
        })
        .sum();
    if full >= TAU - 1e-8 {
        return true;
    }
    if points
        .iter()
        .any(|&p| segment_distance(curve, p) > tolerance)
    {
        return false;
    }
    let angular = tolerance / radius.max(tolerance);
    let (a0, sweep) = arc_angles(centre, start, end, sense);
    let mut angles = Vec::with_capacity(3);
    for p in points {
        let d = *p - centre;
        let mut angle = ((atan2(d.y, d.x) - a0) * sweep.signum()).rem_euclid(TAU);
        if angle > TAU - angular {
            angle -= TAU;
        }
        if angle < -angular || angle > sweep.abs() + angular {
            return false;
        }
        angles.push(angle);
    }
    let hi = angles.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let lo = angles.iter().copied().fold(f64::INFINITY, f64::min);
    hi - lo <= PI / 6.0 + angular
}

#[cfg(test)]
mod tests {
    use super::*;

    const STRAIGHT: f64 = 1e-6;

    fn p(x: f64, y: f64) -> Point2 {
        Point2::new(x, y)
    }

    fn ring(points: &[(f64, f64)]) -> Vec<Segment> {
        (points.iter().zip(points.iter().cycle().skip(1)))
            .map(|(a, b)| Segment::line(p(a.0, a.1), p(b.0, b.1)))
            .collect()
    }

    /// The outline taken the other way round.
    fn back(outline: &[Segment]) -> Vec<Segment> {
        let turned = |s: Sense| match s {
            Sense::Forward => Sense::Reversed,
            Sense::Reversed => Sense::Forward,
        };
        (outline.iter().rev())
            .map(|seg| match *seg {
                Segment::Line { start, end } => Segment::line(end, start),
                Segment::Arc {
                    centre,
                    start,
                    end,
                    sense,
                } => Segment::arc(centre, end, start, turned(sense)),
                Segment::Circle {
                    centre,
                    radius,
                    sense,
                    ..
                } => Segment::circle(centre, radius, turned(sense)),
                _ => *seg,
            })
            .collect()
    }

    /// The square of side 10 with its last corner cut by an arc of radius 3, bulging out or in.
    fn cut_corner(out: bool) -> Vec<Segment> {
        let mut segments = ring(&[
            (0.0, 0.0),
            (10.0, 0.0),
            (10.0, 10.0),
            (3.0, 10.0),
            (0.0, 7.0),
        ]);
        segments[3] = if out {
            Segment::arc(p(3.0, 7.0), p(3.0, 10.0), p(0.0, 7.0), Sense::Forward)
        } else {
            Segment::arc(p(0.0, 10.0), p(3.0, 10.0), p(0.0, 7.0), Sense::Reversed)
        };
        segments
    }

    /// Outlines that turn one way only, once round, taken either way round.
    #[test]
    fn an_outline_that_turns_one_way_once_round_is_convex() {
        let half = [
            Segment::line(p(-5.0, 0.0), p(5.0, 0.0)),
            Segment::arc(p(0.0, 0.0), p(5.0, 0.0), p(-5.0, 0.0), Sense::Forward),
        ];
        let slot = [
            Segment::line(p(0.0, -5.0), p(10.0, -5.0)),
            Segment::arc(p(10.0, 0.0), p(10.0, -5.0), p(10.0, 5.0), Sense::Forward),
            Segment::line(p(10.0, 5.0), p(0.0, 5.0)),
            Segment::arc(p(0.0, 0.0), p(0.0, 5.0), p(0.0, -5.0), Sense::Forward),
        ];
        for outline in [
            ring(&[(0.0, 0.0), (6.0, 0.0), (6.0, 4.0), (0.0, 4.0)]),
            // a side in two pieces, and one bent in by less than counts
            ring(&[(0.0, 0.0), (3.0, 0.0), (6.0, 0.0), (6.0, 4.0), (0.0, 4.0)]),
            ring(&[(0.0, 0.0), (3.0, 1e-7), (6.0, 0.0), (6.0, 4.0), (0.0, 4.0)]),
            // thin, but with an inside
            ring(&[(0.0, 0.0), (6.0, 0.0), (3.0, 1e-4)]),
            cut_corner(true),
            half.to_vec(),
            // a slot, one of whose ends goes through half a turn from x
            slot.to_vec(),
            vec![Segment::circle(p(1.0, 2.0), 3.0, Sense::Forward)],
        ] {
            assert!(convex(&outline, STRAIGHT), "{outline:?}");
            assert!(convex(&back(&outline), STRAIGHT), "back: {outline:?}");
        }
    }

    /// One that turns in somewhere, goes round twice or turns back on itself is not.
    #[test]
    fn an_outline_that_turns_in_or_round_again_is_not_convex() {
        let square = [(0.0, 0.0), (6.0, 0.0), (6.0, 6.0), (0.0, 6.0)];
        let twice: Vec<_> = square.iter().chain(&square).copied().collect();
        let circle = Segment::circle(p(1.0, 2.0), 3.0, Sense::Forward);
        for outline in [
            ring(&[
                (0.0, 0.0),
                (6.0, 0.0),
                (6.0, 3.0),
                (3.0, 3.0),
                (3.0, 6.0),
                (0.0, 6.0),
            ]),
            // bent in by more than counts
            ring(&[(0.0, 0.0), (3.0, 1e-4), (6.0, 0.0), (6.0, 4.0), (0.0, 4.0)]),
            cut_corner(false),
            ring(&twice),
            vec![circle, circle],
            // out along a line and back
            ring(&[(0.0, 0.0), (6.0, 0.0), (6.0, 4.0), (6.0, 0.0)]),
            ring(&[(0.0, 0.0), (6.0, 0.0)]),
            // and a sliver
            ring(&[(0.0, 0.0), (6.0, 0.0), (3.0, 1e-6)]),
        ] {
            assert!(!convex(&outline, STRAIGHT), "{outline:?}");
            assert!(!convex(&back(&outline), STRAIGHT), "back: {outline:?}");
        }
    }
}
