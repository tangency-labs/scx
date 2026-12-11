// Written for solidcorex. Apache-2.0.
//! The plane, cylinder or torus a NURBS face is, where a certificate proves it (`PF907`), and the
//! closed forms' answer to a pair read so.
//!
//! A sweep or a loft writes a flat or round wall as a net. The general intersector has no
//! tangency to solve two such walls by: two equal tubes crossing, or a wall flush with a
//! plane, stop it. The pin reads a net as the plane or the surface of revolution it is when
//! the net is made, and its closed forms then answer; here the face keeps its net (its trims
//! are in the net's uv) and stage 4 alone reads it.
//!
//! **What is proved.** [`scx_bodyq::FaceSurface::recognized`] bounds the distance from every
//! point of the net, over the face's uv box, to the surface read, and it is taken only within
//! [`Resolution::approx`]: a looser net goes to the general intersector as before. The pair's
//! accuracy then holds the bound, as a procedural face's net's does, and so does what is
//! recorded of each curve: the curve lies on both surfaces read, so within the larger bound
//! of both faces ([`CurveBound::ToSurfaces`]). The nearest-point map from the net to the
//! surface read moves no point by more than the bound, so it covers all of that surface but a
//! strip that wide along the net's rim, and each point it covers has the net within the
//! bound.

use core::f64::consts::TAU;
use std::collections::BTreeMap;
use std::collections::btree_map::Entry;

use scx_bodyq::{BodyqError, face_surface};
use scx_brep::{EdgeId, Entity, Face, FaceId, UvSide};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::domain::ParamDomain;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_ssi::analytic::{Intersection, Overlap};
use scx_ssi::general::{CurveBound, SharedRegion};
use scx_surface::{Closed, Cylinder, Plane, RecognizeKinds, Surface, SurfaceKind};

use crate::error::{BooleanError, BooleanUnsupported, NurbsSite};
use crate::faceface::{SAME_SPHERE_LATTICE, in_both, widened};
use crate::geom::{Operands, Side, surface_foot};

/// The plane, cylinder or torus a NURBS face is.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Reading {
    /// The surface, its normal the net's.
    surface: Surface,
    /// A box in its uv holding the face's image on it.
    over: Extent2d,
    /// Whether the image is less than half a turn (always of a plane): one polygon on the
    /// surface read is then one in the net's uv.
    open: bool,
    /// The proved bound of the net's distance from it over the face's uv box, in mm.
    pub(crate) gap: f64,
}

/// A side of a pair as the closed forms are asked of it.
struct Sided<'r> {
    surface: &'r Surface,
    over: &'r Extent2d,
    /// Whether a polygon on it is one in the face's own uv ([`Reading::open`]).
    open: bool,
    /// Whether it is a reading: its uv is then not the face's.
    read: bool,
}

/// The readings of an operation's faces: each NURBS face is read once.
#[derive(Debug, Default, Clone, PartialEq)]
pub(crate) struct Readings(BTreeMap<(Side, FaceId), Option<Reading>>);

/// The closed forms' answer to a pair of faces, at least one of them read.
pub(crate) struct Answer {
    /// The answer, its overlaps in the faces' own uv.
    pub(crate) met: Intersection,
    /// Where the pair is coincident but a net read has no polygon in its own uv (a twisted
    /// net, [`walkable`]): the region, as points inside both faces; `met` is then
    /// [`Intersection::Empty`] (PF2538).
    pub(crate) in_both: Option<SharedRegion>,
    /// Where the pair is coincident but the faces share no region, only edges (PF2984,
    /// [`Touching`]): `met` is then [`Intersection::Empty`], and stage 4 still owes the proof
    /// that no edge of either face runs inside the other.
    pub(crate) touch: Option<Touching>,
    /// Each side's bound, in mm: 0 for a face that is its own surface.
    pub(crate) gaps: [f64; 2],
}

impl Answer {
    /// What is proved of its curves; `None` where the surfaces read are the faces' own.
    pub(crate) fn bound(&self) -> Option<CurveBound> {
        let [a, b] = self.gaps;
        let d = a.max(b);
        (d > 0.0).then(|| CurveBound::ToSurfaces(Length::from_mm(d)))
    }
}

impl Reading {
    /// The plane, cylinder or torus read.
    pub(crate) const fn surface(&self) -> &Surface {
        &self.surface
    }

    /// A box in the surface's uv holding the face's image on it.
    pub(crate) const fn over(&self) -> &Extent2d {
        &self.over
    }
}

impl Readings {
    /// The reading of NURBS face `face` of `side`, read once (PF2242: stage 2's edge-face
    /// test asks it too). `None` for a face that is no NURBS face or reads as neither.
    ///
    /// # Errors
    ///
    /// [`BooleanError::Exhausted`] and [`BooleanError::Cancelled`].
    pub(crate) fn of(
        &mut self,
        ops: Operands<'_>,
        side: Side,
        face: Face<'_>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<&Reading>, BooleanError> {
        if !matches!(face.surface(), Surface::Nurbs(_)) {
            return Ok(None);
        }
        Ok(match self.0.entry((side, face.id())) {
            Entry::Occupied(e) => e.into_mut(),
            Entry::Vacant(e) => e.insert(read(ops, side, face, budget, stop)?),
        }
        .as_ref())
    }

    /// Reads each NURBS face of the pair not read yet, the second only where the first
    /// leaves a closed form to ask.
    fn fill(
        &mut self,
        ops: Operands<'_>,
        faces: [Face<'_>; 2],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<(), BooleanError> {
        for (side, face) in [Side::A, Side::B].into_iter().zip(faces) {
            match face.surface() {
                Surface::Nurbs(_) => {}
                Surface::Procedural(_) => return Ok(()),
                _ => continue,
            }
            let key = (side, face.id());
            let r = match self.0.entry(key) {
                Entry::Occupied(e) => e.into_mut(),
                Entry::Vacant(e) => e.insert(read(ops, side, face, budget, stop)?),
            };
            if r.is_none() {
                return Ok(());
            }
        }
        Ok(())
    }

    /// `face` as the closed forms are asked of it: the surface read where it is a NURBS
    /// face, its own (over `uv`) otherwise. `None` for a face with neither.
    fn sided<'r>(
        &'r self,
        side: Side,
        face: Face<'r>,
        uv: &'r Extent2d,
    ) -> Option<(Sided<'r>, f64)> {
        match face.surface() {
            Surface::Nurbs(_) => self.0.get(&(side, face.id()))?.as_ref().map(|r| {
                (
                    Sided {
                        surface: &r.surface,
                        over: &r.over,
                        open: r.open,
                        read: true,
                    },
                    r.gap,
                )
            }),
            Surface::Procedural(_) => None,
            s => Some((
                Sided {
                    surface: s,
                    over: uv,
                    open: true,
                    read: false,
                },
                0.0,
            )),
        }
    }

    /// Where the faces meet, in closed form, a NURBS face read as the plane or cylinder it
    /// is. `None` where neither is a NURBS face, one is neither, the pair has no closed form,
    /// or the overlap of the surfaces read has no polygon in a net's uv (see [`own_uv`]): the
    /// general intersector is then asked.
    ///
    /// # Errors
    ///
    /// [`BooleanError::Exhausted`] and [`BooleanError::Cancelled`].
    pub(crate) fn intersect(
        &mut self,
        ops: Operands<'_>,
        faces: [Face<'_>; 2],
        [ua, ub]: [&Extent2d; 2],
        acc: [Option<Accuracy>; 2],
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<Answer>, BooleanError> {
        let [fa, fb] = faces;
        if !faces
            .iter()
            .any(|f| SurfaceKind::of(f.surface()) == SurfaceKind::Nurbs)
        {
            return Ok(None);
        }
        self.fill(ops, faces, budget, stop)?;
        let (Some((a, ga)), Some((b, gb))) =
            (self.sided(Side::A, fa, ua), self.sided(Side::B, fb, ub))
        else {
            return Ok(None);
        };
        let gaps = [ga, gb];
        let [acc_a, acc_b] = acc;
        let wide = [
            widened(acc_a, ga)?.unwrap_or(Accuracy::ZERO),
            widened(acc_b, gb)?.unwrap_or(Accuracy::ZERO),
        ];
        let Closed::Solved(met) = ops.closed_form(
            [a.surface, b.surface],
            [a.over, b.over],
            Some(wide[0]),
            Some(wide[1]),
        )?
        else {
            return Ok(None);
        };
        let (mut shared, mut touch) = (None, None);
        let met = match met {
            // A nodal pair's lobes are fitted curves, a little off both surfaces.
            Intersection::Pieces { ref curves, .. }
                if curves.iter().any(|c| matches!(c.curve, Curve::Nurbs(_))) =>
            {
                return Ok(None);
            }
            Intersection::Coincident(pieces) => {
                let reach = ops.coincidence(Some(wide[0]), Some(wide[1]));
                match own_uv(faces, [&a, &b], [ua, ub], &pieces, reach, budget, stop)? {
                    Some(Own::Pieces(pieces)) => Intersection::Coincident(pieces),
                    Some(Own::InBoth(region)) => {
                        shared = Some(region);
                        Intersection::Empty
                    }
                    Some(Own::Touch(read)) => {
                        touch = Some(read);
                        Intersection::Empty
                    }
                    None => return Ok(None),
                }
            }
            // The coincident pieces of a partly coincident pair, as above; its curves are
            // the generator's crossings swept, read as the closed forms give them.
            Intersection::Mixed { ref curves, .. }
                if curves.iter().any(|c| matches!(c.curve, Curve::Nurbs(_))) =>
            {
                return Ok(None);
            }
            Intersection::Mixed {
                overlaps,
                curves,
                points,
            } => {
                let reach = ops.coincidence(Some(wide[0]), Some(wide[1]));
                // A partly coincident pair's points inside both faces are not all in its
                // coincident part: a twisted net there stays the general intersector's.
                let overlaps =
                    match own_uv(faces, [&a, &b], [ua, ub], &overlaps, reach, budget, stop)? {
                        Some(Own::Pieces(overlaps)) => overlaps,
                        // No region placed, as before PF2984: refused by name.
                        Some(Own::Touch(read)) => return Err(read.refused()),
                        Some(Own::InBoth(_)) | None => return Ok(None),
                    };
                Intersection::Mixed {
                    overlaps,
                    curves,
                    points,
                }
            }
            other => other,
        };
        Ok(Some(Answer {
            met,
            in_both: shared,
            touch,
            gaps,
        }))
    }
}

/// The overlap of two surfaces that are one in the faces' own uv, vertex for vertex. A
/// corner of a flat net's box that the net does not reach (its image need not fill the box)
/// moves to the net's nearest point, so every vertex lies on both faces' surfaces, over their
/// uv boxes. Where one side is a net that goes half way round a cylinder or more, its polygon
/// is walked into the net's uv by [`round_pieces`], and a piece across the net's seam is cut
/// there; where the net cannot be walked, the region is points inside both faces. `None`
/// where both sides are such nets, or where a vertex is not on both.
fn own_uv(
    faces: [Face<'_>; 2],
    [a, b]: [&Sided<'_>; 2],
    own: [&Extent2d; 2],
    pieces: &[Overlap],
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Own>, BooleanError> {
    if !(a.open && b.open) {
        return round_pieces(faces, [a, b], own, pieces, reach, budget, stop);
    }
    // A twisted skin read as a cylinder (decided from its net, up front): its box's corners
    // are not its own, so its region is points inside both faces (PF2538).
    if !(a.read && b.read)
        && let Some(read) = [a, b]
            .iter()
            .zip(faces)
            .position(|(s, f)| s.read && !iso_net(f, s.surface, reach))
    {
        return points_in_both(faces, own, read, reach, budget, stop).map(Some);
    }
    let flat = matches!(
        (a.surface, b.surface),
        (Surface::Plane(_), Surface::Plane(_))
    );
    let moves = if flat { 2 } else { 0 };
    let mut out = Vec::with_capacity(pieces.len());
    for piece in pieces {
        let mut own = Overlap {
            on_a: Vec::with_capacity(piece.on_a.len()),
            on_b: Vec::with_capacity(piece.on_b.len()),
        };
        for (&qa, &qb) in piece.on_a.iter().zip(&piece.on_b) {
            let p = a.surface.point(qa);
            let Some([ua, ub]) = on_both(faces, p, moves, reach, budget, stop)? else {
                return Ok(None);
            };
            // A face that is its own surface keeps the uv it was given: across a seam the
            // foot's may be a period away.
            own.on_a.push(if a.read || flat { ua } else { qa });
            own.on_b.push(if b.read || flat { ub } else { qb });
        }
        out.push(own);
    }
    Ok(Some(Own::Pieces(out)))
}

/// A coincident answer in the faces' own uv ([`own_uv`]).
#[derive(Debug)]
enum Own {
    /// The pieces, each a polygon in both faces' uv.
    Pieces(Vec<Overlap>),
    /// The region as points inside both faces: a net read round a cylinder that cannot be
    /// walked ([`walkable`]), PF2538.
    InBoth(SharedRegion),
    /// No region: the faces touch along edges only ([`Touching`], PF2984).
    Touch(Touching),
}

/// A coincident pair that [`points_in_both`] found sharing no region, half proved: no
/// lattice point is inside both faces, and one point inside a face is proved outside the
/// other, so the faces are not one region. Stage 4 finishes the proof once its lying pieces
/// are known ([`Touching::shares`]): where no edge of either face runs inside the other
/// (each lying piece runs along a boundary edge), the boundary of neither enters the other's
/// interior, and two connected interiors of which neither's boundary enters the other are
/// one or disjoint (each interior is the disjoint union of its open parts inside and outside
/// the other face): not one, so disjoint. The faces then only touch along their edges, and
/// stage 2's spans and contacts already hold where (the pin's `face_face_coincidence` finds
/// no pair of split faces with one edge set, and keeps both faces).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct Touching {
    /// `a`'s face, then `b`'s.
    pub(crate) faces: [FaceId; 2],
    /// The side read round the cylinder, named by the refusal.
    read: Side,
}

impl Touching {
    /// Whether the pair shares a region after all: a lying piece (`side`'s edge `edge`
    /// on the other side's face `face`, `along` the face's boundary edge it runs along)
    /// runs inside a face of the pair, not along its boundary.
    pub(crate) fn shares(
        &self,
        side: Side,
        edge: EdgeId,
        face: FaceId,
        along: Option<EdgeId>,
        ops: Operands<'_>,
    ) -> bool {
        let [fa, fb] = self.faces;
        let (mine, theirs) = match side {
            Side::A => (fa, fb),
            Side::B => (fb, fa),
        };
        along.is_none()
            && face == theirs
            && ops.of(side).face(mine).is_some_and(|f| {
                f.loops()
                    .flat_map(scx_brep::Loop::uses)
                    .any(|u| u.edge().id() == edge)
            })
    }

    /// The refusal where the region is not placed: [`NurbsSite::RoundOverlap`] at the read
    /// face, as before PF2984.
    pub(crate) fn refused(&self) -> BooleanError {
        let [fa, fb] = self.faces;
        BooleanError::Unsupported(BooleanUnsupported::Nurbs {
            operand: self.read.operand(),
            at: Entity::Face(match self.read {
                Side::A => fa,
                Side::B => fb,
            }),
            site: NurbsSite::RoundOverlap,
        })
    }
}

/// [`own_uv`] where a side is a net read as a cylinder over half a turn or more: each side
/// that is its own surface keeps its polygon, each read side takes [`round_uv`]'s.
///
/// **A net that cannot be walked** (PF2538: a twisted skin, its iso lines not the
/// cylinder's, or one that winds round the axis with no periodic direction) has no polygon
/// in its uv with straight sides. The pair is decided up front from the net's shape
/// ([`walkable`]), not after a walk fails: the region is then given as points inside both
/// faces ([`in_both`]), each the middle of a lattice cell over one face's uv box proved inside
/// it and its foot on the other face, within `reach`, proved inside that one. The closed form
/// has proved the two surfaces one within the coincidence, so every such point is in the
/// region they share; the region's outline is the faces' own edges, each lying on the other
/// surface (stage 2's spans, as for every coincident pair); the points place it for the
/// readers that ask at points (the faces' sense, the guard), as [`in_both`]'s other caller
/// (two faces on one sphere) and the general intersector's `InBothFaces` answer do. This is
/// the pin's own shape for such a pair: its walls that turn `MOST_TURN` (a turn less 0.2 rad) or more stay
/// B-splines, the surface pair is found coincident, the faces are split along the edges
/// imprinted on each other, and a split face is matched to the other side's by its edge set
/// and one interior point dropped within tolerance (`face_face_coincidence`).
fn round_pieces(
    faces: [Face<'_>; 2],
    sides: [&Sided<'_>; 2],
    own: [&Extent2d; 2],
    pieces: &[Overlap],
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Own>, BooleanError> {
    let [a, b] = sides;
    // Two nets read round their seams are the general intersector's, as before.
    if a.read && b.read {
        return Ok(None);
    }
    let read = usize::from(!a.read);
    let (Some(&face), Some(s)) = (faces.get(read), sides.get(read)) else {
        return Ok(None);
    };
    if !walkable(face, s.surface, reach) {
        return points_in_both(faces, own, read, reach, budget, stop).map(Some);
    }
    let mut out = Vec::with_capacity(pieces.len());
    for piece in pieces {
        // A sliver where the two seams fall a rounding apart is no region of either face.
        if sides
            .iter()
            .zip([&piece.on_a, &piece.on_b])
            .any(|(s, poly)| s.read && sliver(poly, reach))
        {
            continue;
        }
        let mut own = [piece.on_a.clone(), piece.on_b.clone()];
        for (k, (side, face)) in [Side::A, Side::B].into_iter().zip(faces).enumerate() {
            let (Some(s), Some(poly)) = (sides.get(k), own.get_mut(k)) else {
                return Ok(None);
            };
            if !s.read {
                continue;
            }
            match round_uv(face, side, s.surface, poly, reach, budget, stop)? {
                Some(walked) => *poly = walked,
                None => return Ok(None),
            }
        }
        // A piece that runs over the read face's seam is cut there, on both faces.
        match across_seam(faces, read, own, budget, stop)? {
            Some(cut) => out.extend(cut),
            None => return Ok(None),
        }
    }
    Ok(Some(Own::Pieces(out)))
}

/// The walked piece `own` (each side's polygon in its face's uv, `read` the side walked), as
/// pieces each inside both faces' uv boxes: itself where the read side's polygon lies in its
/// box along its periodic `u`; otherwise, for a rectangle in both uvs with two sides along
/// `v` (a band of a revolution, the coincident pieces a coaxial pair gives), the two pieces it
/// is cut into on the line where the read face's box ends, the far one moved back a period,
/// each line's ends placed on the other face by their feet. `None` for any other shape.
fn across_seam(
    faces: [Face<'_>; 2],
    read: usize,
    own: [Vec<Point2>; 2],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<Overlap>>, BooleanError> {
    let pack = |own: [Vec<Point2>; 2]| {
        let [on_a, on_b] = own;
        Overlap { on_a, on_b }
    };
    let other = 1 - read;
    let (Some(&face), Some(&far)) = (faces.get(read), faces.get(other)) else {
        return Ok(None);
    };
    let (Some(uv_box), Some(w)) = (face.uv_box(), own.get(read)) else {
        return Ok(None);
    };
    let ParamDomain::Periodic { period, .. } = face.surface().domain().u else {
        return Ok(Some(vec![pack(own)]));
    };
    let (lo, hi) = (uv_box.evaluate(0.0, 0.0).x, uv_box.evaluate(1.0, 1.0).x);
    let tol = 1e-9 * period;
    let Some(hull) = Extent2d::hull(w.iter().copied()) else {
        return Ok(None);
    };
    let (h0, h1) = (hull.evaluate(0.0, 0.0).x, hull.evaluate(1.0, 1.0).x);
    if h0 >= lo - tol && h1 <= hi + tol {
        return Ok(Some(vec![pack(own)]));
    }
    // The seam the polygon runs over, and the period its far part moves back by.
    let (seam, back) = if h1 > hi + tol {
        (hi, -period)
    } else {
        (lo, period)
    };
    let (&[w0, w1, w2, w3], Some(o)) = (w.as_slice(), own.get(other)) else {
        return Ok(None);
    };
    let &[o0, o1, o2, o3] = o.as_slice() else {
        return Ok(None);
    };
    let flat = |a: f64, b: f64| (a - b).abs() <= tol;
    if !(flat(w0.x, w3.x) && flat(w1.x, w2.x) && flat(w0.y, w1.y) && flat(w2.y, w3.y))
        || (seam - w0.x) * (seam - w1.x) >= 0.0
    {
        return Ok(None);
    }
    let side = if other == 0 { Side::A } else { Side::B };
    let mut on_far = |v: f64| -> Result<Point2, BooleanError> {
        let p = face.surface().point(Point2::new(seam, v));
        Ok(surface_foot(far, side, p, budget, stop)?.0)
    };
    let (ob, ot) = (on_far(w0.y)?, on_far(w3.y)?);
    let (sb, st) = (Point2::new(seam, w0.y), Point2::new(seam, w3.y));
    let shift = |p: Point2| Point2::new(p.x + back, p.y);
    // which corners are past the seam: 1 and 2, or 0 and 3
    let past_one = (w1.x - seam) * back < 0.0;
    let (near, past) = if past_one {
        (
            [vec![o0, ob, ot, o3], vec![w0, sb, st, w3]],
            [
                vec![ob, o1, o2, ot],
                vec![shift(sb), shift(w1), shift(w2), shift(st)],
            ],
        )
    } else {
        (
            [vec![ob, o1, o2, ot], vec![sb, w1, w2, st]],
            [
                vec![o0, ob, ot, o3],
                vec![shift(w0), shift(sb), shift(st), shift(w3)],
            ],
        )
    };
    let order = |[o, w]: [Vec<Point2>; 2]| {
        if read == 1 {
            pack([o, w])
        } else {
            pack([w, o])
        }
    };
    Ok(Some(vec![order(near), order(past)]))
}

/// Whether `poly`, in the uv of a surface read (whose uv is length along it: a plane's or a
/// cylinder's), is narrower than `reach` across: its area under `reach` times half its
/// perimeter.
fn sliver(poly: &[Point2], reach: f64) -> bool {
    let n = poly.len();
    let (mut twice, mut round) = (0.0, 0.0);
    for (i, &p) in poly.iter().enumerate() {
        let q = poly.get((i + 1) % n.max(1)).copied().unwrap_or(p);
        twice += p.x * q.y - q.x * p.y;
        round += (q - p).length();
    }
    0.5 * twice.abs() < reach * 0.5 * round
}

/// The steps each side of a polygon is walked in by [`round_uv`]. A side's run round the
/// surface read is at most a whole turn (a piece is one span of the cylinder's box), so a step
/// is at most a sixteenth of one. Taking the copy nearest the last is right while a step moves
/// the net's periodic coordinate by less than half its period `P`: while the angle turns
/// faster than `(2 pi / 16) / (P / 2)` per unit of the net's parameter everywhere, an eighth
/// of its mean rate `2 pi / P`. [`walk_told`] proves that bound from the weights before the
/// walk; a net past it goes to the general intersector. (The pin's quarter-arc nets turn at
/// least 0.9 of their mean rate, `2 sin(pi/4)` over a span's mean `pi/2`.)
const WALK_STEPS: u32 = 16;

/// `poly`, a polygon in the uv of `read` (the surface `face`'s net is read as), in the net's
/// own uv: each vertex's foot on the face, the copy of each periodic coordinate taken from
/// the feet of points walked along the sides before it (each step the copy nearest the last),
/// and the polygon then moved by whole periods so its centre lies in the face's uv box. A
/// band all the way round comes out as one period's rectangle in the net's uv, its two ends on
/// one seam line. `None` where the net's iso lines are not the cylinder's ([`turned_net`]),
/// the walk's steps cannot tell the periodic copies apart ([`walk_told`]), a point walked is farther than `reach` from the face, or the walk does not come back to
/// its start (the polygon winds round the seam).
///
/// **Why the sides stay straight.** Only the vertices are mapped, and the map from the
/// cylinder's uv to the net's is not affine (a rational quadratic net's parameter is a
/// rational function of the angle, and so is the cylinder's own D13 `u`). A side is still
/// carried exactly where it is an iso line of the cylinder and the net's iso lines are the
/// cylinder's: then each side's image is an iso line of the net, straight in its uv. Both
/// hold here. Every polygon comes from the coaxial closed form's `rectangles`, the only
/// coincident answer a cylinder read and a face that is its own surface have: its corners
/// are the cylinder's `from_step` at `(u0, v0), (u1, v0), (u1, v1), (u0, v1)`, so each side
/// keeps one of the cylinder's coordinates exactly. That is asserted, refused
/// [`NurbsSite::RoundOverlap`] otherwise; [`turned_net`] proves the second up front.
///
/// # Errors
///
/// [`NurbsSite::RoundOverlap`] for a side that is no iso line of `read`; the feet's errors.
fn round_uv(
    face: Face<'_>,
    side: Side,
    read: &Surface,
    poly: &[Point2],
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Vec<Point2>>, BooleanError> {
    let dom = face.surface().domain();
    let period = |d: ParamDomain| match d {
        ParamDomain::Periodic { period, .. } => Some(period),
        _ => None,
    };
    let (pu, pv) = (period(dom.u), period(dom.v));
    if !iso_sides(poly) {
        return Err(BooleanError::Unsupported(BooleanUnsupported::Nurbs {
            operand: side.operand(),
            at: Entity::Face(face.id()),
            site: NurbsSite::RoundOverlap,
        }));
    }
    if !walkable(face, read, reach) {
        return Ok(None);
    }
    let near = |x: f64, last: f64, p: Option<f64>| match p {
        Some(p) => x + ((last - x) / p).round() * p,
        None => x,
    };
    let Some(&first) = poly.first() else {
        return Ok(None);
    };
    let mut foot = |q: Point2| -> Result<Option<Point2>, BooleanError> {
        let (uv, _, d) = surface_foot(face, side, read.point(q), budget, stop)?;
        Ok((d <= reach).then_some(uv))
    };
    let Some(mut last) = foot(first)? else {
        return Ok(None);
    };
    let start = last;
    let mut out = Vec::with_capacity(poly.len());
    for (i, &q0) in poly.iter().enumerate() {
        out.push(last);
        let q1 = poly.get(i + 1).copied().unwrap_or(first);
        for k in 1..=WALK_STEPS {
            let t = f64::from(k) / f64::from(WALK_STEPS);
            let Some(uv) = foot(q0 + (q1 - q0) * t)? else {
                return Ok(None);
            };
            last = Point2::new(near(uv.x, last.x, pu), near(uv.y, last.y, pv));
        }
    }
    // Back at the start: a walk that came back a period away wound round the seam.
    let back = |a: f64, b: f64, p: Option<f64>| p.is_none_or(|p| (a - b).abs() < 0.5 * p);
    if !(back(last.x, start.x, pu) && back(last.y, start.y, pv)) {
        return Ok(None);
    }
    let Some(uv_box) = face.uv_box() else {
        return Ok(None);
    };
    let Some(hull) = Extent2d::hull(out.iter().copied()) else {
        return Ok(None);
    };
    let (c, h) = (uv_box.mid(), hull.mid());
    let shift =
        |want: f64, at: f64, p: Option<f64>| p.map_or(0.0, |p| ((want - at) / p).round() * p);
    let d = Point2::new(shift(c.x, h.x, pu), shift(c.y, h.y, pv));
    let moved: Vec<Point2> = out
        .into_iter()
        .map(|p| Point2::new(p.x + d.x, p.y + d.y))
        .collect();
    Ok(Some(moved))
}

/// The region a coincident pair shares as points inside both faces ([`in_both`]), side
/// `read` a net read round a cylinder that has no polygon in its own uv ([`round_pieces`]).
/// Where no lattice point lies inside both faces but one inside a face is proved outside the
/// other ([`one_outside`]), the faces are taken to touch along edges only, [`Own::Touch`],
/// which stage 4 proves or refuses ([`Touching`], PF2984).
///
/// # Errors
///
/// [`NurbsSite::RoundOverlap`] where no lattice point lies inside both faces and none is
/// proved inside one and outside the other: the region is not placed, and is not handed on
/// to the general intersector either (a route after a failure); the feet's errors.
fn points_in_both(
    faces: [Face<'_>; 2],
    own: [&Extent2d; 2],
    read: usize,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Own, BooleanError> {
    let [fa, fb] = faces;
    let mut to_other = |budget: &mut Budget, turned: bool, uv: Point2| {
        let (from, to, side) = if turned {
            (fb, fa, Side::A)
        } else {
            (fa, fb, Side::B)
        };
        let (foot, _, d) = surface_foot(to, side, from.surface().point(uv), budget, stop)?;
        Ok((d <= reach).then_some(foot))
    };
    let region = in_both(faces, own, budget, &mut to_other)?;
    let touching = Touching {
        faces: [fa.id(), fb.id()],
        read: if read == 0 { Side::A } else { Side::B },
    };
    match region {
        Some(region) => Ok(Own::InBoth(region)),
        None if one_outside(faces, own, budget, &mut to_other)? => Ok(Own::Touch(touching)),
        None => Err(touching.refused()),
    }
}

/// Whether a point of [`in_both`]'s lattice over either face's uv box is proved inside that
/// face and not in the other: its image on the other face's surface (`to_other`, as
/// [`in_both`] asks it) is within the coincidence and proved outside that face. The two faces
/// are then not one region ([`Touching`]). A point whose image is farther than the
/// coincidence proves nothing here: the foot search is not a certified least distance.
///
/// # Errors
///
/// [`BooleanError::Exhausted`]: one unit per lattice point tried; `to_other`'s.
fn one_outside(
    [fa, fb]: [Face<'_>; 2],
    [ua, ub]: [&Extent2d; 2],
    budget: &mut Budget,
    to_other: &mut impl FnMut(&mut Budget, bool, Point2) -> Result<Option<Point2>, BooleanError>,
) -> Result<bool, BooleanError> {
    let n = SAME_SPHERE_LATTICE;
    for (from, bf, to, turned) in [(fa, ua, fb, false), (fb, ub, fa, true)] {
        let (lo, hi) = (bf.min(), bf.max());
        for i in 0..n * n {
            budget.charge(1)?;
            let (s, t) = (
                (f64::from(i % n) + 0.5) / f64::from(n),
                (f64::from(i / n) + 0.5) / f64::from(n),
            );
            let uv = Point2::new(lo.x + s * (hi.x - lo.x), lo.y + t * (hi.y - lo.y));
            if from.contains_uv(uv) != Some(UvSide::Inside) {
                continue;
            }
            if let Some(foot) = to_other(budget, turned, uv)?
                && to.contains_uv(foot) == Some(UvSide::Outside)
            {
                return Ok(true);
            }
        }
    }
    Ok(false)
}

/// Whether a net read as a cylinder over less than half a turn has the cylinder's iso lines
/// one way or the other ([`turned_net`]): the box of the reading is then the face's image,
/// and its corners are the net's. A twisted skin's is not (PF2538: its image is a slanted
/// strip of the box), so its region is points inside both faces.
fn iso_net(face: Face<'_>, read: &Surface, reach: f64) -> bool {
    match (face.surface(), read) {
        (Surface::Nurbs(net), Surface::Cylinder(cyl)) => iso_net_of(net, cyl, reach),
        _ => true,
    }
}

/// [`iso_net`] of the net itself.
fn iso_net_of(net: &NurbsSurface<3>, cyl: &Cylinder, reach: f64) -> bool {
    turned_net(net, cyl, ParamAxis::U, reach) || turned_net(net, cyl, ParamAxis::V, reach)
}

/// Whether [`round_uv`] can walk a polygon on `read` into the uv of `face`'s net: the net
/// goes round the cylinder read in one periodic direction, its iso lines are the cylinder's
/// ([`turned_net`]) and the walk's steps tell its periodic copies apart ([`walk_told`]). A net
/// that closes round the cylinder without a periodic direction (a clamped net whose ends meet,
/// or a twisted skin winding round past a turn) gives a seam corner two feet; one whose iso
/// lines are not the cylinder's has no straight side in its uv that is the piece's side.
fn walkable(face: Face<'_>, read: &Surface, reach: f64) -> bool {
    let dom = face.surface().domain();
    let periodic = |d: ParamDomain| matches!(d, ParamDomain::Periodic { .. });
    let around = match (periodic(dom.u), periodic(dom.v)) {
        (true, false) => ParamAxis::U,
        (false, true) => ParamAxis::V,
        _ => return false,
    };
    let (Surface::Nurbs(net), Surface::Cylinder(cyl)) = (face.surface(), read) else {
        return false;
    };
    turned_net(net, cyl, around, reach) && walk_told(net, around, cyl.radius().mm(), reach)
}

/// Whether each side of `poly` keeps one coordinate exactly: an iso line of its surface.
fn iso_sides(poly: &[Point2]) -> bool {
    let n = poly.len();
    poly.iter().enumerate().all(|(i, p)| {
        let q = poly.get((i + 1) % n).unwrap_or(p);
        p.x == q.x || p.y == q.y
    })
}

/// Whether [`WALK_STEPS`] tells the periodic copies of the turned net's `around`
/// coordinate apart: the angle turns faster than an eighth of its mean rate everywhere.
///
/// Proved per knot span, in closed form, for a degree-2 direction whose every span is one
/// rational quadratic arc (end knots of multiplicity 3, interior ones of 2, as the pin
/// writes a turn). With the span's weights `w0, w1, w2` (its row's factors: the weights are
/// a product, [`turned_net`]), `cos phi = w1 / sqrt(w0 w2)` gives its half angle `phi`, and
/// `k = sqrt(w2 / w0)`. The arc is the standard one `(1, cos phi, 1)` with `u = x / (1 - x)`
/// scaled by `k`, so `dtheta/dx = 4 t k / D(x)`, `t = tan(phi / 2)`, where
/// `D(x) = (1 - x + k x)^2 + t^2 (k x - 1 + x)^2` is convex: largest at an end, `1 + t^2` or
/// `k^2 (1 + t^2)`. The least rate over the span is then `2 sin(phi) min(k, 1/k)` per unit
/// of `x`, divided by the span's length in the parameter. The arcs' angles must add to a
/// turn within `reach` along the circle, so the weights are those of the net's own arcs.
/// Any other direction is not proved: `false`.
fn walk_told(net: &NurbsSurface<3>, around: ParamAxis, radius: f64, reach: f64) -> bool {
    if net.degree(around) != 2 {
        return false;
    }
    let knots = net.knots(around);
    let (Some(&lo), Some(&hi)) = (knots.first(), knots.last()) else {
        return false;
    };
    // The breaks and their multiplicities.
    let mut breaks: Vec<(f64, usize)> = Vec::new();
    for &k in knots {
        match breaks.last_mut() {
            Some((at, m)) if *at == k => *m += 1,
            _ => breaks.push((k, 1)),
        }
    }
    let n = breaks.len();
    let shaped = n >= 2
        && breaks
            .iter()
            .enumerate()
            .all(|(i, &(_, m))| m == if i == 0 || i + 1 == n { 3 } else { 2 });
    let pts = net.points();
    let count = match around {
        ParamAxis::U => pts.nrows(),
        ParamAxis::V => pts.ncols(),
    };
    if !shaped || count != 2 * (n - 1) + 1 {
        return false;
    }
    let weight = |a: usize| {
        let (i, j) = match around {
            ParamAxis::U => (a, 0),
            ParamAxis::V => (0, a),
        };
        net.weights().map_or(Some(1.0), |w| w.get(i, j).copied())
    };
    let period = hi - lo;
    let (mut turn, mut least) = (0.0, f64::INFINITY);
    for k in 0..n - 1 {
        let (Some(w0), Some(w1), Some(w2), Some(&(t0, _)), Some(&(t1, _))) = (
            weight(2 * k),
            weight(2 * k + 1),
            weight(2 * k + 2),
            breaks.get(k),
            breaks.get(k + 1),
        ) else {
            return false;
        };
        let c = w1 / (w0 * w2).sqrt();
        if !(c > 0.0 && c < 1.0) {
            return false;
        }
        let phi = fmath::acos(c);
        let k = (w2 / w0).sqrt();
        turn += 2.0 * phi;
        least = least.min(2.0 * fmath::sin(phi) * k.min(1.0 / k) / (t1 - t0));
    }
    (turn - TAU).abs() * radius <= reach && 8.0 * least * period > TAU
}

/// Whether the net's iso lines are those of the cylinder `cyl` it is read as, `around`
/// its direction round the axis: each control point is, within `reach`, the point with the
/// angle part (the part square to the axis) of its row's first point along `around` and the
/// height of its first point the other way, and the weights are a product of one factor per
/// direction (to the rounding of the products compared). The net's point is then the
/// weighted mean of the control points with weights `f(s) g(t)`, so it lies within `reach`
/// of the point whose angle part depends on `s` alone and whose height on `t` alone: a
/// line of fixed `t` keeps its height (a circle of the cylinder) and one of fixed `s` its
/// angle (a ruling). A net swept round the axis or along it is such a net; a twisted one
/// (a loft between turned circles, say) is not.
fn turned_net(net: &NurbsSurface<3>, cyl: &Cylinder, around: ParamAxis, reach: f64) -> bool {
    let f = cyl.frame();
    let (x, y, z) = (f.x().as_vec(), f.y().as_vec(), f.z().as_vec());
    let local = |p: &[f64; 3]| {
        let d = Point3::new(p[0], p[1], p[2]) - f.origin();
        (d.dot(x), d.dot(y), d.dot(z))
    };
    let pts = net.points();
    let (na, nb) = match around {
        ParamAxis::U => (pts.nrows(), pts.ncols()),
        ParamAxis::V => (pts.ncols(), pts.nrows()),
    };
    let at = |a: usize, b: usize| match around {
        ParamAxis::U => (a, b),
        ParamAxis::V => (b, a),
    };
    let point = |a: usize, b: usize| {
        let (i, j) = at(a, b);
        pts.get(i, j).map(local)
    };
    let weight = |a: usize, b: usize| {
        let (i, j) = at(a, b);
        net.weights().map_or(Some(1.0), |w| w.get(i, j).copied())
    };
    let (Some(w00), Some(_)) = (weight(0, 0), point(0, 0)) else {
        return false;
    };
    (0..na).all(|a| {
        (0..nb).all(|b| {
            let (Some(p), Some(row), Some(col)) = (point(a, b), point(a, 0), point(0, b)) else {
                return false;
            };
            let (Some(w), Some(wa), Some(wb)) = (weight(a, b), weight(a, 0), weight(0, b)) else {
                return false;
            };
            let off = Vec3::new(p.0 - row.0, p.1 - row.1, p.2 - col.2).length();
            // Weights written as products of factors are each rounded once (half an ulp,
            // relative), and so is each product here: six roundings, at most three ulps
            // between two products equal in exact arithmetic.
            let (lhs, rhs) = (w * w00, wa * wb);
            off <= reach && (lhs - rhs).abs() <= 3.0 * f64::EPSILON * lhs.abs().max(rhs.abs())
        })
    })
}

/// The uv on each face's surface, over its uv box, of a point within `reach` of both: `p`, or
/// where it comes to, moved up to `moves` times to the nearest point of the face it is
/// farther from.
fn on_both(
    [fa, fb]: [Face<'_>; 2],
    mut p: Point3,
    moves: usize,
    reach: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<[Point2; 2]>, BooleanError> {
    for _ in 0..=moves {
        let (ua, pa, da) = surface_foot(fa, Side::A, p, budget, stop)?;
        let (ub, pb, db) = surface_foot(fb, Side::B, p, budget, stop)?;
        if da.max(db) <= reach {
            return Ok(Some([ua, ub]));
        }
        p = if da > db { pa } else { pb };
    }
    Ok(None)
}

/// The plane, cylinder or torus `face`, a NURBS face, is within [`Resolution::approx`] over its uv
/// box; `None` where none is proved.
fn read(
    ops: Operands<'_>,
    side: Side,
    face: Face<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Reading>, BooleanError> {
    let body = ops.of(side);
    let res: Resolution = ops.a.resolution();
    let (Some(acc), Ok(view)) = (Accuracy::new(res.approx()), face_surface(body, face.id())) else {
        return Ok(None);
    };
    // A plane, a cylinder or a torus is read ([`placed`]); a cone is not, so the recognizer
    // never pays a cone's certificate (SD13: a whole NURBS torus cut by a plane is the closed
    // form's section, not a general march).
    let found = match view.recognized_kinds(acc, RecognizeKinds::AllButCone, budget, stop) {
        Ok(Some(r)) if r.deviation <= acc.length() => r,
        Err(BodyqError::Exhausted { limit }) => return Err(BooleanError::Exhausted { limit }),
        Err(BodyqError::Cancelled) => return Err(BooleanError::Cancelled),
        Ok(_) | Err(_) => return Ok(None),
    };
    let gap = found.deviation.mm();
    Ok(
        placed(face.surface(), view.domain(), &found.surface).map(|(surface, over, open)| {
            Reading {
                surface,
                over,
                open,
                gap,
            }
        }),
    )
}

/// The plane or cylinder `on`, a box in its uv holding the image of the net `s` over `uv`,
/// and whether that is less than half a turn of it: the box of the net's points, which holds
/// the image as their weights are positive. A plane is turned in itself so that its x runs
/// along the net's first side, and the box of a flat rectangular wall is then the wall. A
/// cylinder's box goes from the first of the points' angles to the last where they stand on
/// one side of a plane through the axis, and all the way round where they don't.
fn placed(s: &Surface, uv: Extent2d, on: &Surface) -> Option<(Surface, Extent2d, bool)> {
    let Surface::Nurbs(net) = s.restrict(scx_surface::one_period(s, uv)).ok()? else {
        return None;
    };
    let point = |p: &[f64; 3]| Point3::new(p[0], p[1], p[2]);
    let points = || net.points().points().iter().map(point);
    match on {
        Surface::Plane(p) => {
            let f = p.frame();
            let mut rim = net.points().column(0)?.map(point);
            let first = rim.next()?;
            let hint = rim
                .map(|q| q - first)
                .find(|d| d.length() > 0.0)
                .unwrap_or_else(|| f.x().as_vec());
            let p = Plane::new(Frame::new(f.origin(), f.z().as_vec(), hint)?);
            let over = Extent2d::hull(points().map(|q| {
                let d = q - p.frame().origin();
                Point2::new(d.dot(p.frame().x().as_vec()), d.dot(p.frame().y().as_vec()))
            }))?;
            Some((Surface::Plane(p), over, true))
        }
        Surface::Cylinder(c) => {
            let f = c.frame();
            let (x, y) = (f.x().as_vec(), f.y().as_vec());
            let z = f.z().as_vec() * c.sense().sign();
            let local = || {
                points().map(|q| {
                    let d = q - f.origin();
                    (d.dot(x), d.dot(y), d.dot(z))
                })
            };
            // The angles are taken from the points' mean direction, so a net across the
            // frame's x has one range of them.
            let (mx, my) = local().fold((0.0, 0.0), |(a, b), (x, y, _)| (a + x, b + y));
            let open = local().all(|(x, y, _)| x * mx + y * my > 0.0);
            let mid = fmath::atan2(my, mx);
            let over = Extent2d::hull(local().flat_map(|(x, y, v)| {
                let u = if open {
                    let a = mid + fmath::atan2(mx * y - my * x, mx * x + my * y);
                    [a, a]
                } else {
                    [0.0, TAU]
                };
                u.map(|u| c.from_step(Point2::new(u, v)))
            }))?;
            Some((on.clone(), over, open))
        }
        // The whole of its uv, one turn each way: it holds any net's image. Never open: a
        // coincident piece on it goes to the general intersector ([`round_uv`] walks only a
        // cylinder's).
        Surface::Torus(_) => Some((
            on.clone(),
            Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0)?,
            false,
        )),
        _ => None,
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use scx_brep::UvSide;
    use scx_num::frame::Sense;
    use scx_num::vector3d::Vec3;
    use scx_surface::Cylinder;

    use super::*;

    /// The box of a cylinder read holds the net on it, whichever way its axis runs and
    /// however the net stands along it.
    #[test]
    fn a_cylinders_box_holds_its_net() {
        let frame = Frame::new(
            Point3::new(3.0, -2.0, 7.0),
            Vec3::new(1.0, 2.0, 2.0),
            Vec3::new(0.0, 1.0, -1.0),
        )
        .unwrap();
        for sense in [Sense::Forward, Sense::Reversed] {
            let on = Cylinder::new(frame, Length::from_mm(10.0), sense).unwrap();
            let end = on.from_step(Point2::new(TAU, 0.0)).x;
            let uv = Extent2d::from_bounds(0.0, -20.0, end, 50.0).unwrap();
            let net = Surface::Nurbs(std::sync::Arc::new(on.to_nurbs(&uv).unwrap()));
            let (surface, over, open) = placed(&net, uv, &Surface::Cylinder(on)).unwrap();
            assert!(!open);
            for i in 0..=8 {
                for j in 0..=4 {
                    let q = Point2::new(end * f64::from(i) / 8.0, -20.0 + 17.5 * f64::from(j));
                    assert!(surface.point(q).distance(net.point(q)) < 1e-12);
                    assert!(over.contains_point(q, 1e-12), "{sense:?} {q:?} {over:?}");
                }
            }
        }
    }

    /// A whole torus's net read as the torus is given all of its uv, never open, and the
    /// torus there is the net (SD13).
    #[test]
    fn a_whole_torus_net_is_given_its_whole_uv() {
        let frame = Frame::new(
            Point3::new(1.0, -2.0, 0.5),
            Vec3::new(0.3, 0.4, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        for sense in [Sense::Forward, Sense::Reversed] {
            let on =
                scx_surface::Torus::new(frame, Length::from_mm(6.0), Length::from_mm(2.0), sense)
                    .unwrap();
            let uv = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
            let net = Surface::Nurbs(std::sync::Arc::new(on.to_nurbs(&uv).unwrap()));
            let (surface, over, open) = placed(&net, uv, &Surface::Torus(on)).unwrap();
            assert!(!open);
            for i in 0..=8 {
                for j in 0..=8 {
                    let q = Point2::new(f64::from(i) / 8.0, f64::from(j) / 8.0);
                    assert!(
                        surface.point(q).distance(net.point(q)) < 1e-12,
                        "{sense:?} {q:?}"
                    );
                    assert!(over.contains_point(q, 0.0), "{sense:?} {q:?} {over:?}");
                }
            }
        }
    }

    /// A net over a quarter of a cylinder is given that quarter, wherever it starts.
    #[test]
    fn a_quarter_of_a_cylinder_is_given_its_quarter() {
        let frame = Frame::new(
            Point3::ORIGIN,
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        )
        .unwrap();
        for sense in [Sense::Forward, Sense::Reversed] {
            let on = Cylinder::new(frame, Length::from_mm(5.0), sense).unwrap();
            let turn = on.from_step(Point2::new(TAU, 0.0)).x;
            for from in [0.0, 0.1, 0.45, 0.7] {
                let uv =
                    Extent2d::from_bounds(from * turn, 1.0, (from + 0.25) * turn, 4.0).unwrap();
                let net = Surface::Nurbs(std::sync::Arc::new(on.to_nurbs(&uv).unwrap()));
                let (_, over, open) = placed(&net, uv, &Surface::Cylinder(on)).unwrap();
                assert!(open);
                // Whole turns apart at most.
                let off = (over.x_interval().min() - uv.x_interval().min()) / turn;
                assert!(
                    (off - off.round()).abs() < 1e-12,
                    "{sense:?} {from}: {over:?}"
                );
                assert!((over.x_interval().length() - 0.25 * turn).abs() < 1e-12);
                assert!((over.y_interval().min() - 1.0).abs() < 1e-12);
                assert!((over.y_interval().max() - 4.0).abs() < 1e-12);
            }
        }
    }

    /// The drum case's bore: the radius-5 cylinder from z = 2 to 8 as a rational quadratic
    /// net, nine points round (`u`) by two along the axis, with `twist` turning the top
    /// row's points about the axis and `skew` scaling one top weight.
    fn bore(twist: f64, skew: f64) -> NurbsSurface<3> {
        use core::f64::consts::FRAC_1_SQRT_2;
        let c = [
            [0.0, 5.0],
            [-5.0, 5.0],
            [-5.0, 0.0],
            [-5.0, -5.0],
            [0.0, -5.0],
            [5.0, -5.0],
            [5.0, 0.0],
            [5.0, 5.0],
            [0.0, 5.0],
        ];
        let (s, k) = (fmath::sin(twist), fmath::cos(twist));
        let pts: Vec<[f64; 3]> = c
            .iter()
            .flat_map(|p| {
                [
                    [p[0], p[1], 2.0],
                    [k * p[0] - s * p[1], s * p[0] + k * p[1], 8.0],
                ]
            })
            .collect();
        let wt = |i: usize| if i % 2 == 1 { FRAC_1_SQRT_2 } else { 1.0 };
        let w: Vec<f64> = (0..9)
            .flat_map(|i| [wt(i), if i == 3 { wt(i) * skew } else { wt(i) }])
            .collect();
        let knots = [
            0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0,
        ];
        NurbsSurface::new(
            scx_nurbs::KnotVector::new(2, knots.to_vec()).unwrap(),
            scx_nurbs::KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            scx_nurbs_surface::Net::new(9, 2, pts).unwrap(),
            Some(scx_nurbs_surface::Net::new(9, 2, w).unwrap()),
        )
        .unwrap()
    }

    fn upright() -> Cylinder {
        let frame = Frame::new(
            Point3::ORIGIN,
            Vec3::new(0.0, 0.0, 1.0),
            Vec3::new(1.0, 0.0, 0.0),
        );
        Cylinder::new(frame.unwrap(), Length::from_mm(5.0), Sense::Forward).unwrap()
    }

    /// A net swept round the axis has the cylinder's iso lines, its points' and weights'
    /// rows and columns read either way round; a twisted one, or one whose weights are no
    /// product, does not, and its pieces are left to the general intersector.
    #[test]
    fn a_net_swept_round_the_axis_has_the_cylinders_iso_lines() {
        let reach = 1e-5;
        assert!(turned_net(&bore(0.0, 1.0), &upright(), ParamAxis::U, reach));
        // Read the other way round, the rows are the heights.
        assert!(!turned_net(
            &bore(0.0, 1.0),
            &upright(),
            ParamAxis::V,
            reach
        ));
        // A turn of the top row by 1e-3 rad moves its points 5e-3 off their columns.
        assert!(!turned_net(
            &bore(1e-3, 1.0),
            &upright(),
            ParamAxis::U,
            reach
        ));
        // One weight off the product by a part in 1e9.
        assert!(!turned_net(
            &bore(0.0, 1.0 + 1e-9),
            &upright(),
            ParamAxis::U,
            reach
        ));
    }

    /// A band of the cylinder read whose sides are not iso lines (a slanted band: its image
    /// in the net's uv is curved) is refused, typed, never joined straight in the net's uv.
    #[test]
    fn a_slanted_band_on_a_net_read_round_a_cylinder_is_refused() {
        use scx_brep::Document;
        let doc = Document::default();
        let made = scx_testkit::bodies::made::cylinder(
            upright().frame(),
            Length::from_mm(5.0),
            Length::from_mm(10.0),
            &doc,
        )
        .unwrap();
        let wall = made.body.face(made.faces.wall).unwrap();
        let read = Surface::Cylinder(upright());
        let turn = upright().from_step(Point2::new(TAU, 0.0)).x;
        // Its sides along the axis lean: each runs a quarter turn while it climbs.
        let slanted = [
            Point2::new(0.0, 2.0),
            Point2::new(0.25 * turn, 2.0),
            Point2::new(0.5 * turn, 8.0),
            Point2::new(0.25 * turn, 8.0),
        ];
        let got = round_uv(
            wall,
            Side::A,
            &read,
            &slanted,
            1e-5,
            &mut Budget::unlimited(),
            &Stop::new(),
        );
        assert!(
            matches!(
                got,
                Err(BooleanError::Unsupported(BooleanUnsupported::Nurbs {
                    site: NurbsSite::RoundOverlap,
                    ..
                }))
            ),
            "{got:?}"
        );
        assert!(iso_sides(&[
            Point2::new(0.0, 2.0),
            Point2::new(0.25 * turn, 2.0),
            Point2::new(0.25 * turn, 8.0),
            Point2::new(0.0, 8.0),
        ]));
    }

    /// The bore's net with its first arc reparametrised by `lambda` (weights `1, lambda c,
    /// lambda^2`, the rest of the turn scaled by `lambda^2`): the same circle, its angle
    /// turning `lambda` times slower at the arc's start.
    fn skewed(lambda: f64) -> NurbsSurface<3> {
        let b = bore(0.0, 1.0);
        let w: Vec<f64> = (0..9)
            .flat_map(|i| {
                let f = match i {
                    0 => 1.0,
                    1 => lambda,
                    _ => lambda * lambda,
                };
                let w = b.weights().unwrap().get(i, 0).copied().unwrap() * f;
                [w, w]
            })
            .collect();
        NurbsSurface::new(
            b.knot_vector(ParamAxis::U).clone(),
            b.knot_vector(ParamAxis::V).clone(),
            b.points().clone(),
            Some(scx_nurbs_surface::Net::new(9, 2, w).unwrap()),
        )
        .unwrap()
    }

    /// The walk's copies are told apart on the pin's quarter arcs and on a mildly skewed
    /// turn, not on one whose first arc starts twenty times slower than its middle (an
    /// extreme weight): that net is still turned, but goes to the general intersector.
    #[test]
    fn an_extreme_weight_turn_is_not_walked() {
        let reach = 1e-5;
        assert!(walk_told(&bore(0.0, 1.0), ParamAxis::U, 5.0, reach));
        assert!(walk_told(&skewed(2.0), ParamAxis::U, 5.0, reach));
        let far = skewed(20.0);
        assert!(turned_net(&far, &upright(), ParamAxis::U, reach));
        assert!(!walk_told(&far, ParamAxis::U, 5.0, reach));
        // The skewed net is the same circle.
        let far = Surface::Nurbs(std::sync::Arc::new(far));
        for x in [0.01, 0.1, 0.2, 0.3, 0.6, 0.9] {
            let p = far.point(Point2::new(x, 0.5));
            let r = (p.x * p.x + p.y * p.y).sqrt();
            assert!((r - 5.0).abs() < 1e-12, "{x}: {r}");
        }
    }

    /// The clamped bore net goes round with no periodic direction, so it is not walked; its
    /// pairs are placed by points inside both faces (PF2538). A twisted one has no iso lines
    /// of the cylinder either way.
    #[test]
    fn a_clamped_turn_is_not_walked_and_a_twisted_net_is_no_iso_net() {
        let read = Surface::Cylinder(upright());
        let reach = 1e-5;
        assert!(iso_net_of(&bore(0.0, 1.0), &upright(), reach));
        assert!(!iso_net_of(&bore(0.3, 1.0), &upright(), reach));
        let doc = scx_brep::Document::default();
        let made = scx_testkit::bodies::made::cylinder(
            upright().frame(),
            Length::from_mm(5.0),
            Length::from_mm(10.0),
            &doc,
        )
        .unwrap();
        // An analytic face is never walked as a net.
        assert!(!walkable(
            made.body.face(made.faces.wall).unwrap(),
            &read,
            reach
        ));
    }

    /// Two walls on one cylinder, the second over z 4..14 of the first's 0..10, share a band:
    /// the region is points inside both faces, each pair one place in space (same sense, so
    /// the faces agree there). Walls over z 0..10 and 10..20 (touching along a circle) or
    /// 12..22 share none: a point of the first is proved outside the second, and the pair is
    /// read as touching along edges only, for stage 4 to finish (PF2984; before, refused
    /// `RoundOverlap`).
    #[test]
    fn walls_on_one_cylinder_share_points_inside_both_or_touch() {
        let doc = scx_brep::Document::default();
        let wall_at = |z: f64| {
            let f = Frame::new(
                Point3::new(0.0, 0.0, z),
                Vec3::new(0.0, 0.0, 1.0),
                Vec3::new(1.0, 0.0, 0.0),
            )
            .unwrap();
            scx_testkit::bodies::made::cylinder(
                &f,
                Length::from_mm(5.0),
                Length::from_mm(10.0),
                &doc,
            )
            .unwrap()
        };
        let a = wall_at(0.0);
        let fa = a.body.face(a.faces.wall).unwrap();
        let ua = fa.uv_box().unwrap();
        for (z, shared) in [(4.0, true), (10.0, false), (12.0, false)] {
            let b = wall_at(z);
            let fb = b.body.face(b.faces.wall).unwrap();
            let ub = fb.uv_box().unwrap();
            let got = points_in_both(
                [fa, fb],
                [&ua, &ub],
                0,
                1e-6,
                &mut Budget::unlimited(),
                &Stop::new(),
            );
            match got {
                Ok(Own::InBoth(SharedRegion::InBothFaces(at))) if shared => {
                    assert!(!at.is_empty() && at.len() <= 4);
                    for [pa, pb] in at {
                        assert_eq!(fa.contains_uv(pa), Some(UvSide::Inside));
                        assert_eq!(fb.contains_uv(pb), Some(UvSide::Inside));
                        let (qa, qb) = (fa.surface().point(pa), fb.surface().point(pb));
                        assert!(qa.distance(qb) <= 1e-9, "{qa:?} {qb:?}");
                        assert!(qa.z > 4.0 && qa.z < 10.0, "{qa:?}");
                    }
                }
                Ok(Own::Touch(t)) if !shared => assert_eq!(t.faces, [fa.id(), fb.id()]),
                other => panic!("{z}: {other:?}"),
            }
        }
    }
}
