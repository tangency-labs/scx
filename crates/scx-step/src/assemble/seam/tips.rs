// Written for solidcorex. Apache-2.0.
//! What a face has at a point of its surface: holes with a corner at the pole the face's seam
//! runs to (row PF8939), and points where something touches the inside of the face (row PF8777).

use core::cmp::Ordering;
use std::collections::BTreeSet;

use scx_brep::{EdgeId, EdgeUse, LoopRecord, UseGeom, UvSide, VertexId};
use scx_curve::{AngleAxis, Curve2};
use scx_num::budget::{Budget, Stop};
use scx_num::eft::two_sum;
use scx_num::extent2d::Extent2d;
use scx_num::frame::Sense;
use scx_num::invert::Inversion;
use scx_num::math::Affine;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::{Pole, Surface, pcurve_of, point_patch_reach};

use super::{FLAT, Lifted, Seam};
use crate::assemble::{Assembler, EdgeIn, Result, reversed};
use crate::import::{BuildError, Note, Waits};

/// The most of the allowance that the rounding of a point's and its face's coordinates may add to
/// it ([`within`]).
const ROUNDING_SHARE: f64 = 1e-3;

/// A stretch of a hole's loop from the pole back to the pole.
struct Stretch {
    uses: Vec<(EdgeId, Sense)>,
    /// How far round the pole from the seam it leaves the pole and comes back to it, the way the
    /// seam's loop runs there: each in `[0, period)`.
    from: f64,
    to: f64,
}

impl Assembler<'_> {
    /// The vertices at one of the poles `ps` that the loops but loop `but` go through.
    pub(super) fn vertices_at(
        &self,
        loops: &[Vec<(EdgeId, Sense)>],
        but: usize,
        ps: &[Pole],
    ) -> Vec<VertexId> {
        let mut out = Vec::new();
        for (_, l) in loops.iter().enumerate().filter(|&(i, _)| i != but) {
            for v in l.iter().filter_map(|&u| self.start_of(u)) {
                if !out.contains(&v) && self.at_poles(&[v], ps) {
                    out.push(v);
                }
            }
        }
        out
    }

    /// The loops `loops`, lifted as `lifted`, less the edges of all but loop `but` that run along a
    /// meridian to one of the vertices `tips` at a pole; and the vertices at those edges' other
    /// ends. Such an edge is at one angle, its far end's, where the hull of its points, one of them
    /// at the pole, is at none ([`Self::hull`]). Only an edge whose pcurve is a line of one `u` by
    /// its form is one ([`one_angle`]); any other stays, and blocks every angle.
    pub(super) fn less_meridians(
        &self,
        loops: &[Vec<(EdgeId, Sense)>],
        lifted: &[Lifted],
        but: usize,
        tips: &[VertexId],
    ) -> (Vec<Vec<(EdgeId, Sense)>>, Vec<VertexId>) {
        let mut far = Vec::new();
        let mut left_out = Vec::new();
        for (_, l) in lifted.iter().enumerate().filter(|&(i, _)| i != but) {
            for u in l.uses.iter().filter(|u| u.exact && one_angle(&u.pc)) {
                let Some(ends) = self.edge_in(u.edge).map(|e| e.ends) else {
                    continue;
                };
                let end = match ends.map(|v| tips.contains(&v)) {
                    [true, false] => ends[1],
                    [false, true] => ends[0],
                    _ => continue,
                };
                left_out.push(u.edge);
                far.push(end);
            }
        }
        let rest = loops
            .iter()
            .map(|l| {
                let kept = l.iter().filter(|(e, _)| !left_out.contains(e));
                kept.copied().collect()
            })
            .collect();
        (rest, far)
    }

    /// `seam`, from the one loop of face `fi` that winds round its axis to a pole, with every
    /// loop through the seam's end there made one loop for it to be joined to.
    ///
    /// The seam's loop runs down the seam, once round the pole and back up. About the natural
    /// normal the face is on its left, so it goes round the pole against the way the winding loop
    /// goes, and meets each hole at the pole where the hole's loop leaves it. In that order the
    /// stretches of those loops between their passes of the pole follow each other; the writer
    /// gives each joint between them its share of the pole's turn.
    ///
    /// Between one stretch and the next there must be face: where the sides they meet at are one
    /// edge, or no farther apart than the allowance ([`Self::apart`]), the holes are not two, and
    /// nothing says which of the sides the face has: `None`.
    ///
    /// A hole whose stretches do not follow each other runs the wrong way round. As for any other
    /// inner bound, it is turned where the file marks the outer one ([`Note::InnerLoopTurned`]);
    /// else the two contradict each other: `None`, as where the angles are not known in closed
    /// form.
    pub(super) fn through_pole(
        &mut self,
        fi: usize,
        surface: &Surface,
        lifted: &[Lifted],
        seam: Seam,
        pers: [Option<f64>; 2],
    ) -> Option<Seam> {
        let (Some(a), Some(turn), Some(f)) = (seam.a, pers[0], self.faces.get(fi)) else {
            return None;
        };
        let (entity, marked, natural) = (f.entity, f.marked, f.natural);
        let rim = lifted.get(a)?;
        let res = self.doc.resolution();
        let Ok(at) = pcurve_of(&seam.curve, surface, seam.interval, res)
            .map(|c| c.point(seam.interval.min()))
        else {
            return None;
        };
        let way = -(rim.turns[0].signum() as f64);
        let mut stretches: Vec<Stretch> = Vec::new();
        let mut gone = Vec::new();
        let mut turned = false;
        for (i, l) in lifted.iter().enumerate().filter(|&(i, _)| i != a) {
            if !l.uses.iter().any(|u| u.start == seam.vb) {
                continue;
            }
            let uses = self
                .faces
                .get(fi)
                .and_then(|f| f.loops.get(i))
                .map(|l| if natural { l.clone() } else { reversed(l) })?;
            let mut found =
                stretches_of(l, &uses, seam.vb, |u| ((u - at.x) * way).rem_euclid(turn))?;
            if found.iter().all(|s| s.from > s.to) && marked {
                for s in &mut found {
                    s.uses = reversed(&s.uses);
                    core::mem::swap(&mut s.from, &mut s.to);
                }
                turned = true;
            }
            stretches.extend(found);
            gone.push(i);
        }
        stretches.sort_by(|s, t| s.from.total_cmp(&t.from));
        let follow = stretches
            .iter()
            .all(|s| s.from.partial_cmp(&s.to) == Some(Ordering::Less))
            && stretches
                .iter()
                .zip(stretches.iter().skip(1))
                .all(|(s, t)| s.to < t.from);
        let round = stretches.iter().cycle().skip(1);
        if stretches.len() > 1
            && !stretches
                .iter()
                .zip(round)
                .all(|(s, t)| match (s.uses.last(), t.uses.first()) {
                    (Some(&(e, _)), Some(&(g, _))) => self.apart(e, g, seam.vb),
                    _ => false,
                })
        {
            return None;
        }
        let into = *gone.first().filter(|_| follow)?;
        let one: Vec<(EdgeId, Sense)> = stretches.into_iter().flat_map(|s| s.uses).collect();
        let f = self.faces.get_mut(fi)?;
        if let Some(l) = f.loops.get_mut(into) {
            *l = if natural { one } else { reversed(&one) };
        }
        let rest = gone.get(1..).unwrap_or_default();
        for &i in rest.iter().rev() {
            f.loops.remove(i);
        }
        if turned {
            self.notes.push(Note::InnerLoopTurned { face: entity });
        }
        let now = |i: usize| i - rest.iter().filter(|&&g| g < i).count();
        Some(Seam {
            a: Some(now(a)),
            b: Some(now(into)),
            ..seam
        })
    }

    /// Whether edges `e` and `g`, which both end at vertex `tip`, certainly run apart from there: the
    /// one that ends nearer `tip` is, at its middle or its other end, farther from the other than the
    /// allowance.
    fn apart(&self, e: EdgeId, g: EdgeId, tip: VertexId) -> bool {
        let (Some(a), Some(b), Some(p)) = (self.edge_in(e), self.edge_in(g), self.point_of(tip))
        else {
            return false;
        };
        let far = |x: &EdgeIn| {
            let [s, t] = [x.interval.min(), x.interval.max()].map(|t| x.curve.point(t));
            if (s - p).length() > (t - p).length() {
                s
            } else {
                t
            }
        };
        let (short, long) = if (far(a) - p).length() <= (far(b) - p).length() {
            (a, b)
        } else {
            (b, a)
        };
        let middle = short
            .curve
            .point(0.5 * (short.interval.min() + short.interval.max()));
        e != g
            && [middle, far(short)].into_iter().any(|q| {
                let away = match long.curve.invert(q, Some(&long.interval)) {
                    Ok(Inversion::Inside(foot)) => foot.distance,
                    // The nearest point of the edge is then one of its ends.
                    Ok(Inversion::Outside(_)) => (far(long) - q).length().min((p - q).length()),
                    Err(_) => return false,
                };
                away > self.allowance()
            })
    }

    /// Gives face `fi`, written, a loop for each `VERTEX_LOOP` of the file that is on none of its
    /// edges: one collapsed edge at the vertex, as a union leaves where two of its faces touch at
    /// a point inside both.
    ///
    /// The point must be certainly inside the face, and no farther from it than the file's
    /// allowance or the vertex's own reach ([`within`]); one past that reach is recorded on the
    /// edge. Else the face waits ([`Waits::VertexLoop`]).
    pub(in crate::assemble) fn point_loops(
        &mut self,
        fi: usize,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<()> {
        let Some(f) = self.faces.get(fi) else {
            return Ok(());
        };
        let Some(id) = f.id.filter(|_| !f.points.is_empty()) else {
            return Ok(());
        };
        let waits = BuildError::Pending {
            entity: f.entity,
            waits: Waits::VertexLoop,
        };
        // A face with no edge to end it is no face of this file, whatever touches it.
        if f.loops.iter().all(Vec::is_empty) {
            return Err(waits);
        }
        // A set of what is met: a face may have tens of thousands of points.
        let mut met: BTreeSet<VertexId> = f
            .loops
            .iter()
            .flatten()
            .filter_map(|&(e, _)| self.draft.edge(e))
            .flat_map(scx_brep::Edge::ends)
            .collect();
        let mut points: Vec<VertexId> = Vec::new();
        for &v in &f.points {
            if met.insert(v) {
                points.push(v);
            }
        }
        if points.is_empty() {
            return Ok(());
        }
        let (zone, allowance) = (self.doc.resolution().zone().mm(), self.allowance());
        let mut loops = Vec::with_capacity(points.len());
        for v in points {
            let (Some(face), Some(vertex)) = (self.draft.face(id), self.draft.vertex(v)) else {
                return Err(waits);
            };
            let p = vertex.point();
            let own = zone + vertex.accuracy().map_or(0.0, |r| r.acc.length().mm());
            let surface = face.surface();
            let Ok(found) = surface.invert(p, None, face.uv_box().as_ref(), budget, stop) else {
                stop.check().map_err(|_| BuildError::Cancelled)?;
                return Err(waits);
            };
            let uv: Point2 = found.foot().at;
            if face.contains_uv(uv) != Some(UvSide::Inside) {
                return Err(waits);
            }
            let far = Extent2d::from_bounds(uv.x, uv.y, uv.x, uv.y)
                .and_then(|b| point_patch_reach(surface, b, p).ok())
                .filter(|_| within(surface, uv, p, allowance.max(own)));
            let Some(far) = far else {
                return Err(waits);
            };
            let edge = Self::collapsed_at(v, Some(far).filter(|&far| far > own));
            loops.push((edge, uv));
        }
        let mut records = Vec::with_capacity(loops.len());
        for (edge, uv) in loops {
            let e = self.draft.add_edge(edge)?;
            let point = EdgeUse::new(e, Sense::Forward, UseGeom::Point(uv));
            records.push(LoopRecord::new(vec![point]));
        }
        // perf: all in one edit, as each copies and compares every loop of the face.
        self.draft
            .edit_face(id, |r| r.loops.extend(records))
            .ok_or(waits)?;
        Ok(())
    }
}

/// Whether pcurve `pc` is a line of one `u` by its form: a cone's ruling or a sphere's meridian.
fn one_angle(pc: &Curve2) -> bool {
    match pc {
        Curve2::Line(l) => l.direction().x == 0.0,
        Curve2::AngleLine(l) => l.axis() == AngleAxis::V && l.rate() == 0.0,
        _ => false,
    }
}

/// Whether point `p` is certainly no farther than `reach` from the point of `surface` at `uv`,
/// but for the last digits of the coordinates the distance is the difference of.
///
/// The distance is measured from the surface's own origin ([`standoff`]), so the rounding of
/// coordinates along the surface, however far out it lies, is no part of it. Those across it are:
/// two bodies that touch across the resolution stand off by it to their last digit. That is taken
/// as [`FLAT`] of the coordinates in the share the normal has of each, and never more than
/// [`ROUNDING_SHARE`] of `reach`.
fn within(surface: &Surface, uv: Point2, p: Point3, reach: f64) -> bool {
    let Some((far, o)) = standoff(surface, uv, p) else {
        return false;
    };
    let across = surface.normal(uv, [Approach::Above; 2]).map_or(0.0, |n| {
        let n = n.as_vec();
        n.x.abs() * (p.x.abs() + o.x.abs())
            + n.y.abs() * (p.y.abs() + o.y.abs())
            + n.z.abs() * (p.z.abs() + o.z.abs())
    });
    far <= reach + (FLAT * across).min(ROUNDING_SHARE * reach)
}

/// A certified bound of the distance from `p` to the point of `surface` at `uv`, and the point it
/// was measured from: the origin of the surface's frame, or the document's for a surface that has
/// none.
fn standoff(surface: &Surface, uv: Point2, p: Point3) -> Option<(f64, Point3)> {
    let reach = |s: &Surface, uv: Point2, p: Point3| {
        let at = Extent2d::from_bounds(uv.x, uv.y, uv.x, uv.y)?;
        point_patch_reach(s, at, p).ok()
    };
    let o = match surface {
        Surface::Plane(s) => s.frame().origin(),
        Surface::Cylinder(s) => s.frame().origin(),
        Surface::Cone(s) => s.frame().origin(),
        Surface::Sphere(s) => s.frame().origin(),
        Surface::Torus(s) => s.frame().origin(),
        _ => return Some((reach(surface, uv, p)?, Point3::default())),
    };
    // Moved to the document's origin exactly; the point with it, but for what its differences lose.
    let (near, map) = surface
        .transformed(&Affine::translation(-o.to_vec()))
        .ok()?;
    let [(x, dx), (y, dy), (z, dz)] =
        [(p.x, o.x), (p.y, o.y), (p.z, o.z)].map(|(a, b)| two_sum(a, -b));
    let lost = Vec3::new(dx, dy, dz).length() * (1.0 + FLAT);
    Some((reach(&near, map.apply(uv), Point3::new(x, y, z))? + lost, o))
}

/// Loop `l`, its uses `uses`, cut where it passes vertex `tip`, a pole's; `round` gives how far
/// round the pole a value of `u` is. `None` where the angle a stretch leaves or comes back at is
/// read from samples.
fn stretches_of(
    l: &Lifted,
    uses: &[(EdgeId, Sense)],
    tip: VertexId,
    round: impl Fn(f64) -> f64,
) -> Option<Vec<Stretch>> {
    let n = l.uses.len();
    let first = l.uses.iter().position(|u| u.start == tip)?;
    let mut out: Vec<Stretch> = Vec::new();
    for k in 0..n {
        let i = (first + k) % n;
        let u = l.uses.get(i)?;
        let next = l.uses.get((i + 1) % n)?;
        if u.start == tip {
            out.push(Stretch {
                uses: Vec::new(),
                from: round(u.first().filter(|_| u.exact)?.x),
                to: 0.0,
            });
        }
        let s = out.last_mut()?;
        s.uses.push(*uses.get(i)?);
        if next.start == tip {
            s.to = round(u.pts.last().filter(|_| u.exact)?.x);
        }
    }
    Some(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    use scx_num::fmath;
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_surface::{Cone, Cylinder, Plane, Sphere, Torus};

    /// A flat at `z = 30` whose frame stands at `x`, a point over it 5 along each axis from there.
    fn over(x: f64, z: f64) -> (Surface, Point2, Point3) {
        let frame = Frame::new(Point3::new(x, 0.0, 30.0), Vec3::Z, Vec3::X).unwrap();
        let uv = Point2 { x: 5.0, y: 5.0 };
        (Plane::new(frame).into(), uv, Point3::new(x + 5.0, 5.0, z))
    }

    /// How far a point stands off a flat does not change as both move along it: at the resolution,
    /// or a last digit of the height past it, the point is on the flat, and eight times the
    /// resolution off it is not, here and 2^35 mm out, where a rounding of `x` is 7.6e-6.
    #[test]
    fn a_point_stands_as_far_off_a_flat_wherever_along_it_the_two_lie() {
        let reach = 1e-5;
        for x in [0.0, 1e6, 34_359_738_368.0, -34_359_738_368.0] {
            for (z, on) in [
                (30.0, true),
                (30.0 + 1e-5, true),
                (30.0 - 1e-5, true),
                (30.0 + 1.01e-5, false),
                (30.00008, false),
                (29.99992, false),
            ] {
                let (flat, uv, p) = over(x, z);
                assert_eq!(within(&flat, uv, p, reach), on, "x {x}, z {z}");
            }
        }
    }

    /// Far out across the flat the height itself is known only to its last digit: that never adds
    /// more than a thousandth of the reach.
    #[test]
    fn the_last_digits_of_a_height_add_a_thousandth_of_the_reach_at_most() {
        let z = 8_589_934_592.0;
        let frame = Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap();
        let flat: Surface = Plane::new(frame).into();
        let uv = Point2 { x: 5.0, y: 5.0 };
        let ulp = 1.0 / 524_288.0;
        for (steps, on) in [(5.0, true), (6.0, false)] {
            let p = Point3::new(5.0, 5.0, z + steps * ulp);
            assert_eq!(within(&flat, uv, p, 1e-5), on, "{steps} steps of {ulp}");
        }
    }

    /// Points `gap` off each closed form, less the form's origin. Each `x` is whole, so no moving
    /// along x rounds it; `(r, sqrt(gap (2 r + gap)))` is `r + gap` from the axis.
    fn beside(gap: f64, frame: Frame) -> [(&'static str, Surface, Vec3); 5] {
        let beyond = |r: f64, gap: f64| (gap * (2.0 * r + gap)).sqrt();
        let [r3, r5, r20] = [3.0, 5.0, 20.0].map(Length::from_mm);
        // Across the way it is moved: 3 along x is 0.6 of the normal's.
        let slant = Frame::new(frame.origin(), Vec3::new(0.6, 0.8, 0.0), Vec3::Z).unwrap();
        // Widens by 1 in 2 from radius 3: radius 5 at height 4.
        let cone = Cone::new(frame, r3, fmath::atan(0.5), Sense::Forward).unwrap();
        let ring = Torus::new(frame, r20, r5, Sense::Forward).unwrap();
        [
            (
                "plane",
                Plane::new(slant).into(),
                Vec3::new(4.0, gap / 0.8 - 3.0, 0.0),
            ),
            (
                "cylinder",
                Cylinder::new(frame, r5, Sense::Forward).unwrap().into(),
                Vec3::new(5.0, beyond(5.0, gap), 2.0),
            ),
            (
                "cone",
                cone.into(),
                Vec3::new(5.0, beyond(5.0, gap * 1.25_f64.sqrt()), 4.0),
            ),
            (
                "sphere",
                Sphere::new(frame, r5, Sense::Forward).unwrap().into(),
                Vec3::new(5.0, beyond(5.0, gap), 0.0),
            ),
            (
                "torus",
                ring.into(),
                Vec3::new(25.0, beyond(25.0, gap), 0.0),
            ),
        ]
    }

    /// The same on every closed form, moved across itself: a ten thousandth within the reach is on
    /// it, and two thousandths past it, twice what the last digits may add, is not.
    #[test]
    fn a_point_stands_as_far_off_any_closed_form_wherever_the_two_lie() {
        let reach = 1e-5;
        for x in [0.0, 33_554_432.0] {
            let frame = Frame::new(Point3::new(x, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
            for (share, on) in [(0.9999, true), (1.002, false)] {
                for (name, surface, d) in beside(share * reach, frame) {
                    let p = frame.origin() + d;
                    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
                    let found = surface.invert(p, None, None, &mut budget, &stop).unwrap();
                    let is = within(&surface, found.foot().at, p, reach);
                    assert_eq!(is, on, "{name} at {x}, {share} of the reach");
                }
            }
        }
    }
}
