// Written for solidcorex. Apache-2.0.
//! The faces that stand clear of a plane face whatever their rims record (PF8400).
//!
//! A record says how far an edge or a vertex may stand from where it is stored, so stage 2 asks
//! for contacts within it. That is an allowance, not a contact. The edge also lies in its faces,
//! and they are no less exact for a loose rim: a post standing 8e-5 off a plate, its corners
//! recorded to 1e-4, stands 8e-5 off it. Taken for a contact, the post's bottom rim was imprinted
//! on the plate while stage 4 read the two planes apart ([`crate::planes::parted`]), and the two
//! sheets inside the rim, 8e-5 apart, were one place to neither: which of them the build kept went
//! by the order of the operands, and one order was refused.
//!
//! So it is decided once, before any contact is made, for each pair of faces of which one has such
//! a record. A face `f` is clear of a plane face `g` where
//! - all of `f`, and all of every face that meets `f` at its rim, is proved farther from `g`'s
//!   plane than the faces' own accuracies reach, on one side of it; and
//! - one of those faces lies wholly within the reach of the records: the sheet beside `g`.
//!
//! Then nothing of the body near `f` comes to `g`: no vertex or edge of `f` meets one of `g`, and
//! stage 4 reads the pair at the faces' own accuracies. The pin comes to the same by drawing in
//! the records of both operands before the Boolean
//! (`operand_tolerances::distinct_parallel_planes`).
//!
//! Why the faces round it: a post sunk 8e-5 into the plate has its bottom as far from the plate's
//! top, but its sides pass through that top, within the record of the rim, and the two do meet
//! there. That pair is read as before, and so is one where nothing is proved. Both faces
//! are held to it alike: each is enclosed along the plane's normal over what it covers in uv, every
//! rounding counted ([`Heights`]), never sampled and never taken to lie on the plane it was drawn
//! or read as. So a plane whose frame starts far off, where its own points round by more than the
//! gap, is told from nothing, and a net is read past its knots as it goes on there.
//!
//! Why a sheet within the records' reach: a block turned against `g` that only comes near it at a
//! loose corner has none, and whether that corner is `g`'s is for the merge to say (#24029): it
//! is read as before. The sheet may be a neighbour of `f`: the sides of the post are clear of the
//! plate too, or its top would be cut along their loose lower edges.
//!
//! The rule names neither operand: a pair is clear if either face is clear of the other.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::{Face, FaceId, UseGeom};
use scx_curve::Curve2;
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::interval::Ivl;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Vec3;
use scx_nurbs_surface::ParamAxis;
use scx_surface::Surface;

use crate::contact::{Parts, Touched, walls_at};
use crate::error::BooleanError;
use crate::geom::{Operands, Side};
use crate::reading::Readings;

/// The pairs of faces proved clear of each other (module docs), `a`'s face first.
#[derive(Debug, Clone, Default, PartialEq)]
pub(crate) struct Clear(BTreeSet<(FaceId, FaceId)>);

impl Clear {
    /// Reads the pairs of `pairs` of which a face has a vertex or an edge recorded past the face's
    /// own accuracy; at any other a contact is within that already.
    ///
    /// perf: a look at each pair's parts; for a pair with such a record and a plane face, one
    /// enclosure of each face round the other along its normal, kept for the operation.
    ///
    /// # Errors
    ///
    /// [`Readings::of`]'s, and [`BooleanError::Cancelled`].
    pub(crate) fn of(
        ops: Operands<'_>,
        touched: &Touched,
        pairs: &[(FaceId, FaceId)],
        readings: &mut Readings,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Self, BooleanError> {
        let mut out = BTreeSet::new();
        let mut round: BTreeMap<(Side, FaceId), Vec<FaceId>> = BTreeMap::new();
        let mut normals: BTreeMap<(Side, FaceId), Option<Vec3>> = BTreeMap::new();
        let mut heights = Heights::new(ops);
        for &(fa, fb) in pairs {
            let (Some(pa), Some(pb)) = (touched.parts(Side::A, fa), touched.parts(Side::B, fb))
            else {
                continue;
            };
            if !pa.has_wide() && !pb.has_wide() {
                continue;
            }
            stop.check()?;
            // every record of the two, as stage 2 asks for their contacts
            let widest = |parts: &Parts| parts.accuracy_by(|_, _| Ok(true));
            let reach = ops.coincidence(widest(pa)?, widest(pb)?);
            for (side, f, parts, g) in [(Side::A, fa, pa, fb), (Side::B, fb, pb, fa)] {
                let on = (side.other(), g);
                let n = if let Some(&n) = normals.get(&on) {
                    n
                } else {
                    let n = normal(ops, on, readings, budget, stop)?;
                    *normals.entry(on).or_insert(n)
                };
                let Some(n) = n else {
                    continue;
                };
                let star = round
                    .entry((side, f))
                    .or_insert_with(|| star(ops, side, f, parts));
                if heights.clear(side, star, on, n, reach) {
                    out.insert((fa, fb));
                    break;
                }
            }
        }
        Ok(Self(out))
    }

    /// Whether the faces `fa` of `a` and `fb` of `b` are clear of each other.
    pub(crate) fn faces(&self, fa: FaceId, fb: FaceId) -> bool {
        self.0.contains(&(fa, fb))
    }

    /// Whether two entities, `side`'s in the faces `mine` and the other's in `theirs`, are proved
    /// apart: each lies in all its own faces, and one of the one's is clear of one of the other's.
    pub(crate) fn part(&self, side: Side, mine: &[FaceId], theirs: &[FaceId]) -> bool {
        mine.iter().any(|&f| {
            theirs.iter().any(|&g| match side {
                Side::A => self.faces(f, g),
                Side::B => self.faces(g, f),
            })
        })
    }

    /// Whether nothing is proved, so that a caller need not look up an entity's faces.
    pub(crate) fn is_empty(&self) -> bool {
        self.0.is_empty()
    }
}

/// The normal of the plane the face `on` lies in, or is read as; only a direction to measure
/// along: nothing is taken from the plane itself.
pub(crate) fn normal(
    ops: Operands<'_>,
    on: (Side, FaceId),
    readings: &mut Readings,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec3>, BooleanError> {
    let Some(face) = ops.of(on.0).face(on.1) else {
        return Ok(None);
    };
    if let Surface::Plane(p) = face.surface() {
        return Ok(Some(p.frame().z().as_vec()));
    }
    let read = readings.of(ops, on.0, face, budget, stop)?;
    Ok(read.and_then(|r| match r.surface() {
        Surface::Plane(p) => Some(p.frame().z().as_vec()),
        _ => None,
    }))
}

/// The face `f` of `side` and every face at a vertex of its rim.
fn star(ops: Operands<'_>, side: Side, f: FaceId, parts: &Parts) -> Vec<FaceId> {
    let mut faces = vec![f];
    let at = parts.vertices.iter();
    faces.extend(at.flat_map(|&v| walls_at(ops.of(side), v)));
    faces.sort_unstable();
    faces.dedup();
    faces
}

/// The faces' heights along the normals of the planes they are held against, each read once.
struct Heights<'a> {
    ops: Operands<'a>,
    /// A face's height ([`height`]) along the normal of the plane face named second.
    read: BTreeMap<[(Side, FaceId); 2], Option<Ivl>>,
}

impl<'a> Heights<'a> {
    const fn new(ops: Operands<'a>) -> Self {
        let read = BTreeMap::new();
        Self { ops, read }
    }

    fn of(&mut self, face: (Side, FaceId), on: (Side, FaceId), n: Vec3) -> Option<Ivl> {
        let ops = self.ops;
        *self
            .read
            .entry([face, on])
            .or_insert_with(|| height(ops.of(face.0).face(face.1)?, n))
    }

    /// Whether each of `side`'s faces `star` is proved farther from the face `on`, whose plane has
    /// the normal `n`, than their own accuracies reach, all on one side of it, one of them wholly
    /// within `reach` of it.
    fn clear(
        &mut self,
        side: Side,
        star: &[FaceId],
        on: (Side, FaceId),
        n: Vec3,
        reach: f64,
    ) -> bool {
        // the unit normal's own rounding: what is apart by `d` along it is `d` over its length
        const UNIT: f64 = 1.0 - 8.0 * f64::EPSILON;
        let (Some(theirs), Some(level)) = (self.ops.of(on.0).face(on.1), self.of(on, on, n)) else {
            return false;
        };
        let (mut above, mut below, mut sheet) = (true, true, false);
        for &f in star {
            let (Some(face), Some(h)) = (self.ops.of(side).face(f), self.of((side, f), on, n))
            else {
                return false;
            };
            let off = h - level;
            let band = self.ops.coincidence(face.accuracy(), theirs.accuracy());
            above &= off.lo * UNIT > band;
            below &= -off.hi * UNIT > band;
            if !above && !below {
                return false;
            }
            sheet |= off.mag() <= reach;
        }
        sheet && (above || below)
    }
}

/// An enclosure of `n . p` over the points `p` of `face`, rounded outward:
/// - on a plane, where it is affine in uv, the hull of its loops' ([`rim_height`]);
/// - on a net over its knots, that of the control points of the pieces the face meets, with their
///   rounding ([`scx_nurbs_surface::NurbsSurface::visit_hulls_over`]);
/// - on any other surface, and on a net the face passes the knots of, the surface's own range over
///   the face's uv box, what it goes on as past them included ([`Surface::range_along`]).
///
/// `None` where the face has no uv box or the surface no enclosure over it.
pub(crate) fn height(face: Face<'_>, n: Vec3) -> Option<Ivl> {
    let over = face.uv_cover()?;
    let read = match face.surface() {
        Surface::Plane(_) => rim_height(face, n)?,
        surface => height_over(surface, &over, n)?,
    };
    read.is_finite().then_some(read)
}

/// [`height`] of the part of `surface` over `over`.
fn height_over(surface: &Surface, over: &Extent2d, n: Vec3) -> Option<Ivl> {
    if let Surface::Nurbs(net) = surface {
        let d = net.domain();
        // a net repeats its pieces along a direction it has a period in
        let u = net.period(ParamAxis::U).is_some()
            || d.x_min() <= over.x_min() && over.x_max() <= d.x_max();
        let v = net.period(ParamAxis::V).is_some()
            || d.y_min() <= over.y_min() && over.y_max() <= d.y_max();
        let mut held: Option<Ivl> = None;
        let whole = (u && v).then(|| {
            net.visit_hulls_over(over, |hull| {
                let h = hull.range_along(n);
                held = Some(held.map_or(h, |x| x.hull(h)));
                Some(())
            })
        });
        if whole.flatten().is_some() && held.is_some() {
            return held;
        }
    }
    surface.range_along(n, *over)
}

/// [`height`] of a plane face from its loops: a straight pcurve's at its ends, any other's over
/// the box of its enclosure.
fn rim_height(face: Face<'_>, n: Vec3) -> Option<Ivl> {
    let at = |p: Point2<Ivl>| {
        let over = Extent2d::from_bounds(p.x.lo, p.y.lo, p.x.hi, p.y.hi)?;
        face.surface().range_along(n, over)
    };
    let mut held: Option<Ivl> = None;
    for u in face.uses() {
        let h = match u.geom() {
            UseGeom::Point(p) => at(Point2::new(Ivl::from(p.x), Ivl::from(p.y)))?,
            UseGeom::Pcurve { curve, interval } => {
                let (s, e) = (interval.min(), interval.max());
                if matches!(curve, Curve2::Line(_)) {
                    let end = |t: f64| at(curve.point_over(Ivl::from(t)));
                    end(s)?.hull(end(e)?)
                } else {
                    at(curve.enclose_over(s, e))?
                }
            }
        };
        held = Some(held.map_or(h, |x| x.hull(h)));
    }
    held
}

#[cfg(test)]
mod tests;
