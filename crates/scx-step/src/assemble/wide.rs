// Written for solidcorex. Apache-2.0.
//! Edges a solid keeps though they lie farther off their faces than a thousandth of its size.
//!
//! Some programs write a closed solid whose faces do not quite reach the edges between them. Such
//! a part comes in as a solid ([`Assembler::gaps`]): the gap is the accuracy of the edge it was
//! measured on, a [`Raise`](crate::Raise) and a [`Note::WideGap`](crate::Note::WideGap) name it, and
//! no surface is moved. The volume is then known to about the gap times the area of the faces that
//! lie off.
//!
//! What it may not do is hide a face or join two that do not belong together, so an edge is kept
//! only where
//!
//! - its gap is at most the body's size over [`WIDEST`];
//! - it and every other edge of its faces are longer than the gap (each one's box is, so a small
//!   closed circle is as short as it is wide);
//! - its faces' surfaces come together there. At five points along it their angle and their bends
//!   let them ([`come_together`]), as those of the floor of a pocket and the face above it do not,
//!   and beside each a point is found that lies within the document's zone of both surfaces as they
//!   are, a spline patch only as far as it goes ([`Beside::meet`]). Two that stay farther apart than
//!   twice the zone have no such point. One pair needs none: a round beside the plane it runs into
//!   ([`runs_into_a_plane`]). No surface lies farther off the edge than its own tightest radius. Each
//!   pair is read by itself, and nothing says that the surfaces of a spline meet between the five
//!   points: this chooses which edges are kept. What is certified over the whole edge is its gap to
//!   each surface, another length than the way to their joint;
//! - the import's check of the whole body is then clean (`blocked` in `build.rs`): the edge, that
//!   wide, runs into nothing else.
//!
//! Any other such edge refuses the body as [`BuildError::GapPastBody`](crate::BuildError::GapPastBody).

use std::collections::BTreeMap;

use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::invert::Foot;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::Approach;
use scx_surface::Surface;

use super::{Assembler, Result, SolidOrSheet, edge_in_box};
use crate::import::{BuildError, GeomCause};

/// The body's size over the widest gap an edge of a solid is kept with.
pub(super) const WIDEST: f64 = 50.0;

/// The most faces round an edge that is kept: two, or four where two lumps touch along it.
const MOST_FACES: usize = 4;

/// Where along an edge its faces' angle and bends are read, as shares of its range: its ends and
/// between them, not evenly, so that no quarter turn of a circle repeats another.
const READ_AT: [f64; 5] = [0.0, 0.23, 0.48, 0.71, 1.0];

/// The most steps towards a point of both surfaces from one start ([`Beside::meet_from`]): a joint at an
/// angle takes two or three, one where they touch halves its distance at each.
const MOST_STEPS: usize = 16;

/// The square of the least sine between two normals whose tangent planes are met with each other;
/// below it the step is to midway between them.
const LEAST_SINE_SQUARED: f64 = 1e-12;

impl Assembler<'_> {
    /// Whether the edge `curve` over `over` between the faces `faces` is kept though `gap`, the widest
    /// of its gaps from them, is past a thousandth of the body's `size`. `shortest` keeps each face's
    /// [`Self::shortest_side`], read once however many edges ask. Every edge measured and every face
    /// read at a point is paid for first, and the stop asked.
    pub(super) fn keeps_wide(
        &self,
        faces: &[(usize, Option<f64>)],
        (curve, over): (&Curve, Extent1d),
        [gap, size]: [f64; 2],
        shortest: &mut BTreeMap<usize, f64>,
        (budget, stop): (&mut Budget, &Stop),
    ) -> Result<bool> {
        let widest = size / WIDEST;
        let zone = self.doc.resolution().zone().mm();
        if self.kind != SolidOrSheet::Solid
            || !(2..=MOST_FACES).contains(&faces.len())
            || gap > widest
        {
            return Ok(false);
        }
        let mut surfaces = Vec::with_capacity(faces.len());
        for &(fi, _) in faces {
            let Some(f) = self.faces.get(fi) else {
                return Ok(false);
            };
            let short = if let Some(&short) = shortest.get(&fi) {
                short
            } else {
                let short = self.shortest_side(fi, budget, stop)?;
                shortest.insert(fi, short);
                short
            };
            if short <= gap {
                return Ok(false);
            }
            surfaces.push((f.entity, &f.surface));
        }
        for share in READ_AT {
            let t = over.min() + share * (over.max() - over.min());
            let side = if share < 1.0 {
                Approach::Above
            } else {
                Approach::Below
            };
            let Some(along) = curve.tangent_dir(t, side) else {
                return Ok(false);
            };
            let at = curve.point(t);
            let mut stands: Vec<Stand> = Vec::with_capacity(surfaces.len());
            let beside = Beside {
                at,
                along: along.as_vec(),
                widest,
                zone,
            };
            for &(face, s) in &surfaces {
                let Some(b) = beside.stand(face, s, (&mut *budget, stop))? else {
                    return Ok(false);
                };
                for a in &stands {
                    if !come_together(a, &b, widest)
                        || !(runs_into_a_plane(a, &b, widest)
                            || beside.meet(a, &b, (&mut *budget, stop))?)
                    {
                        return Ok(false);
                    }
                }
                stands.push(b);
            }
        }
        Ok(true)
    }

    /// The longest side of the box of the face's shortest edge, by that side; 0 where an edge has no
    /// box, or there is no such face.
    fn shortest_side(&self, face: usize, budget: &mut Budget, stop: &Stop) -> Result<f64> {
        let Some(face) = self.faces.get(face) else {
            return Ok(0.0);
        };
        let mut least = f64::INFINITY;
        for &(e, _) in face.loops.iter().flatten() {
            stop.check().map_err(|_| BuildError::Cancelled)?;
            let edge = self.edges.by_id(e);
            let poles = match edge.map(|e| &e.curve) {
                Some(Curve::Nurbs(n)) => n.points().len(),
                _ => 0,
            };
            budget
                .charge(1 + poles as u64 / 16)
                .map_err(BuildError::Exhausted)?;
            let side = edge.and_then(edge_in_box).map(|b| {
                let s = b.size();
                s.x.max(s.y).max(s.z)
            });
            least = least.min(side.unwrap_or(0.0));
        }
        Ok(least)
    }
}

/// How a surface stands beside a point of an edge: the point of it nearest that one, its normal
/// there, how it bends across the edge about that normal, and whether it is flat: a plane, or, however
/// written, no farther from its tangent plane there than the zone within the widest gap.
struct Stand<'s> {
    face: u64,
    surface: &'s Surface,
    foot: Point3,
    normal: Vec3,
    bend: f64,
    /// How it bends along the edge.
    lengthwise: f64,
    flat: bool,
}

/// A point `at` of an edge that runs `along`, the widest gap an edge of the body is kept with, and the
/// document's zone.
#[derive(Clone, Copy)]
struct Beside {
    at: Point3,
    along: Vec3,
    widest: f64,
    zone: f64,
}

impl Beside {
    /// How `surface` of `face` stands here. `None` where it has no normal or bend there, the edge runs
    /// along its normal, or it lies farther off the surface than the radius of the surface's tightest
    /// bend: a wall of 0.2 round a rod whose rims are 1 is not that rod's.
    ///
    /// # Errors
    ///
    /// The budget, the stop, or a search that fails inside.
    fn stand<'s>(
        &self,
        face: u64,
        surface: &'s Surface,
        (budget, stop): (&mut Budget, &Stop),
    ) -> Result<Option<Stand<'s>>> {
        let foot = nearest((face, surface), self.at, (budget, stop))?;
        let side = [Approach::Above; 2];
        let Some(normal) = surface.normal(foot.at, side).map(UnitVec3::as_vec) else {
            return Ok(None);
        };
        let across = self.along.cross(normal);
        let bend = |way| surface.normal_curvature(foot.at, side, way);
        let bends = bend(across)
            .filter(|b| b.largest * foot.distance <= 1.0)
            .zip(bend(normal.cross(across)));
        Ok(bends.map(|(b, lengthwise)| Stand {
            face,
            surface,
            foot: surface.point(foot.at),
            normal,
            bend: b.along,
            lengthwise: lengthwise.along,
            flat: 0.5 * b.largest * self.widest * self.widest <= self.zone,
        }))
    }

    /// Whether a point of both `a` and `b` is found across the edge from here, within the document's
    /// zone of each. It may lie as far off as the line where two square walls meet that are each off by
    /// the widest gap, `sqrt(2)` times that, and no farther than the radius of the tighter bend.
    ///
    /// The search starts here, and where the two run beside each other (a plane that cuts a round just
    /// under its top) also where their bends would have them meet, on either side. It can miss a joint,
    /// and the edge is then not kept; it can't find one for surfaces that stay more than twice the zone
    /// apart. A spline patch that ends before the joint has none.
    ///
    /// # Errors
    ///
    /// As [`Self::stand`].
    fn meet(
        &self,
        a: &Stand<'_>,
        b: &Stand<'_>,
        (budget, stop): (&mut Budget, &Stop),
    ) -> Result<bool> {
        let (apart, _, bends) = between(a, b);
        let reach = no_farther_than_the_bend(a, b, core::f64::consts::SQRT_2 * self.widest);
        if self.meet_from(self.at, (a, b), reach, (&mut *budget, stop))? {
            return Ok(true);
        }
        let aside = (2.0 * apart / bends).sqrt().min(reach);
        if !aside.is_finite() {
            return Ok(false);
        }
        let across = self.along.cross(a.normal) * aside;
        for start in [self.at + across, self.at - across] {
            if self.meet_from(start, (a, b), reach, (&mut *budget, stop))? {
                return Ok(true);
            }
        }
        Ok(false)
    }

    /// [`Self::meet`] from `x`: again and again to the nearest point, in the plane across the edge, of both
    /// surfaces' tangent planes, never farther than `reach` from the edge. The tangent planes only say
    /// where to look: the point found is measured to the surfaces themselves.
    fn meet_from(
        &self,
        mut x: Point3,
        (a, b): (&Stand<'_>, &Stand<'_>),
        reach: f64,
        (budget, stop): (&mut Budget, &Stop),
    ) -> Result<bool> {
        for _ in 0..MOST_STEPS {
            // Each surface's normal there and how far along it the surface is; and the distance to
            // the farther of the two, which past a patch's end is more than what lies along the normal.
            let mut off = [(Vec3::ZERO, 0.0); 2];
            let mut farther = 0.0_f64;
            for (off, s) in off.iter_mut().zip([a, b]) {
                let foot = nearest((s.face, s.surface), x, (&mut *budget, stop))?;
                let normal = s.surface.normal(foot.at, [Approach::Above; 2]);
                let Some(normal) = normal.map(UnitVec3::as_vec) else {
                    return Ok(false);
                };
                farther = farther.max(foot.distance);
                *off = (normal, (s.surface.point(foot.at) - x).dot(normal));
            }
            let [(m, p), (n, q)] = off;
            if farther <= self.zone {
                return Ok(true);
            }
            let flat = |n: Vec3| n - self.along * n.dot(self.along);
            let (m, n) = (flat(m), flat(n));
            let (mm, mn, nn) = (m.dot(m), m.dot(n), n.dot(n));
            let det = mm * nn - mn * mn;
            let step = if det > LEAST_SINE_SQUARED {
                m * ((p * nn - q * mn) / det) + n * ((q * mm - p * mn) / det)
            } else {
                (m * (p / mm) + n * (q / nn)) * 0.5
            };
            let out = x + step - self.at;
            let far = out.length();
            if !far.is_finite() {
                return Ok(false);
            }
            x = self.at
                + if far > reach {
                    out * (reach / far)
                } else {
                    out
                };
        }
        Ok(false)
    }
}

/// The point of `surface`, of `face`, nearest `at`, paid for and the stop asked before it is read.
fn nearest(
    (face, surface): (u64, &Surface),
    at: Point3,
    (budget, stop): (&mut Budget, &Stop),
) -> Result<Foot<Point2>> {
    stop.check().map_err(|_| BuildError::Cancelled)?;
    budget.charge(1).map_err(BuildError::Exhausted)?;
    let found = surface.invert(at, None, None, budget, stop);
    let found = found.map_err(|e| BuildError::Geometry {
        entity: face,
        cause: GeomCause::Surface(e),
    })?;
    Ok(found.into_foot())
}

/// How far apart `a` and `b` stand along their normals, the sine of the angle between those, and
/// the difference of their bends.
fn between(a: &Stand<'_>, b: &Stand<'_>) -> (f64, f64, f64) {
    let feet = a.foot - b.foot;
    let apart = feet.dot(a.normal).abs().max(feet.dot(b.normal).abs());
    let turned = if a.normal.dot(b.normal) < 0.0 {
        -1.0
    } else {
        1.0
    };
    let bends = (a.bend - turned * b.bend).abs();
    (apart, a.normal.cross(b.normal).length(), bends)
}

/// `step`, or the radius of the tighter bend of `a` and `b` across the edge where that is less.
fn no_farther_than_the_bend(a: &Stand<'_>, b: &Stand<'_>, step: f64) -> f64 {
    let tightest = a.bend.abs().max(b.bend.abs());
    if tightest * step > 1.0 {
        1.0 / tightest
    } else {
        step
    }
}

/// Whether `a` and `b` may meet within `widest` of the edge they are read beside. A step `t` across the
/// edge brings two surfaces nearer by their angle's sine times `t` and by half the difference of
/// their bends times `t` squared, so that must make up for how far apart they stand. `t` is `widest`,
/// or the radius of the tighter bend where that is less: a surface has no more of its bend to give
/// than that. It's an estimate, read before the joint is looked for: it lets through pairs that never
/// meet, such as two pipes one inside the other about axes apart.
fn come_together(a: &Stand<'_>, b: &Stand<'_>, widest: f64) -> bool {
    let (apart, sine, bends) = between(a, b);
    let step = no_farther_than_the_bend(a, b, widest);
    apart <= step * sine + 0.5 * bends * step * step
}

/// Whether one of `a` and `b` is flat and the other a round that runs into it smoothly at the
/// edge: such a round is off the plane by its gap whether it cuts it or not. The line of the round
/// nearest the plane lies no farther from the edge than the two are apart, and they're no farther apart
/// than the round falls away from the plane within `widest`, or half its radius where that is less. A
/// ball has no such line, only a point: a round bends along the edge less than half as much as across.
fn runs_into_a_plane(a: &Stand<'_>, b: &Stand<'_>, widest: f64) -> bool {
    let round = match (a.flat, b.flat) {
        (true, false) => b,
        (false, true) => a,
        _ => return false,
    };
    let (apart, sine, _) = between(a, b);
    let bend = round.bend.abs();
    let step = no_farther_than_the_bend(a, b, widest);
    round.lengthwise.abs() < 0.5 * bend && sine <= apart * bend && apart <= 0.5 * bend * step * step
}
