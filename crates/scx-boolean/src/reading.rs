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
//! bound. Past the rim there is no net: a section that ends at a merged point there is farther
//! off it, which stage 5 records on the edge (`Build::past_rims`, row PF8605).

use core::f64::consts::TAU;
use std::collections::BTreeMap;
use std::collections::btree_map::Entry;

use scx_bodyq::{BodyqError, face_surface};
use scx_brep::{EdgeId, Entity, Face, FaceId, UvSide};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::domain::ParamDomain;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs_surface::{NurbsSurface, ParamAxis};
use scx_ssi::analytic::{Intersection, Overlap, Places};
use scx_ssi::general::{CurveBound, SharedRegion};
use scx_surface::{
    Closed, Cylinder, Plane, RecognizeKinds, Sphere, Surface, SurfaceError, SurfaceKind,
    recognize_kinds,
};

use crate::error::{BooleanError, BooleanUnsupported, NurbsSite};
use crate::faceface::{IN_BOTH_LATTICE, in_both, widened};
use crate::geom::{Operands, Side, surface_foot};
use crate::net_contact::Placed;
use crate::tangent_along::strayed;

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
pub(crate) struct Readings(
    BTreeMap<(Side, FaceId), Read>,
    Balls,
    BTreeMap<(Side, FaceId), Option<(Surface, f64)>>,
);

/// Whether two faces are asked for one ball ([`Readings::one_ball`]): only where the operation
/// promotes geometry (row `PF6194`).
#[derive(Debug, Default, Clone, Copy, PartialEq, Eq)]
enum Balls {
    #[default]
    Unread,
    Read,
}

/// What a NURBS face is proved to be.
#[derive(Debug, Clone, PartialEq)]
enum Read {
    /// A plane, a cylinder or a torus, as the closed forms are asked of it.
    As(Reading),
    /// A ball within the bound (in mm): read only for whether another face lies on that ball
    /// too ([`Readings::one_ball`]); its sections are its net's.
    Ball(Sphere, f64),
    Neither,
}

impl Read {
    const fn reading(&self) -> Option<&Reading> {
        match self {
            Self::As(r) => Some(r),
            Self::Ball(..) | Self::Neither => None,
        }
    }
}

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
    /// The surfaces the closed forms were asked of: each side's reading, or its own surface.
    pub(crate) surfaces: [Surface; 2],
    /// Whether a thin lens between a ring torus and a cylinder was read as one touch by five places
    /// of it (PF5039).
    pub(crate) sampled: bool,
    /// Whether a touch of two nets read as a ring torus and a rod is taken where those have it, by the slope of
    /// the nets' gap at two places ([`crate::net_contact`], PF5039).
    pub(crate) net_placed: bool,
}

impl Answer {
    /// What is proved of its curves, their distance from each face up to its net's rim; `None`
    /// where the surfaces read are the faces' own. How far one runs past a rim stage 5 adds
    /// (`Build::past_rims`, row PF8605). How far a crossing of two faces read as planes is, which is more,
    /// stage 5 writes on the edge (`Build::read_shift`, row PF8316).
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
    /// No face read yet; `promotes` is the caller's `Cx::promotes`.
    pub(crate) fn promoting(promotes: bool) -> Self {
        let balls = if promotes { Balls::Read } else { Balls::Unread };
        Self(BTreeMap::new(), balls, BTreeMap::new())
    }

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
        .reading())
    }

    /// The ball or the torus `face`, a NURBS face, is, and how far off it the net may be, in mm.
    /// `None` for any other face, and where the operation promotes no geometry (row `PF6194`).
    ///
    /// # Errors
    ///
    /// [`read`]'s.
    pub(crate) fn turned(
        &mut self,
        ops: Operands<'_>,
        side: Side,
        face: Face<'_>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<(Surface, f64)>, BooleanError> {
        if let Some((k, gap)) = self.ball(ops, side, face, budget, stop)? {
            return Ok(Some((Surface::Sphere(k), gap)));
        }
        if self.1 == Balls::Unread {
            return Ok(None);
        }
        Ok(self
            .of(ops, side, face, budget, stop)?
            .filter(|r| matches!(r.surface, Surface::Torus(_)))
            .map(|r| (r.surface.clone(), r.gap)))
    }

    /// The ball `face`, a NURBS face, is, and how far off it the net may be, in mm. `None` for any
    /// other face, and where the operation promotes no geometry (row `PF6194`).
    ///
    /// # Errors
    ///
    /// [`read`]'s.
    pub(crate) fn ball(
        &mut self,
        ops: Operands<'_>,
        side: Side,
        face: Face<'_>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<(Sphere, f64)>, BooleanError> {
        if self.1 == Balls::Unread {
            return Ok(None);
        }
        self.of(ops, side, face, budget, stop)?;
        Ok(match self.0.get(&(side, face.id())) {
            Some(Read::Ball(s, gap)) => Some((*s, *gap)),
            _ => None,
        })
    }

    /// The cylinder or cone that NURBS face `face` of `side` is proved to keep to, and how far in mm a
    /// point of the face may be from it, what its loops run past the net's ends with it (row PF8611).
    /// It is for a proof about the face, whether or not the operation promotes geometry: no part of
    /// the result is written on it, so its side is not asked for, and a cone is read here where the
    /// closed forms are asked of none ([`read`]). `None` for a face that is no net, or keeps to neither.
    ///
    /// # Errors
    ///
    /// [`BooleanError::Exhausted`] and [`BooleanError::Cancelled`].
    // perf: a second recognition for a net that is no plane, cylinder or torus, once for a face, and
    // only where the pair would be traced next.
    pub(crate) fn wall(
        &mut self,
        ops: Operands<'_>,
        side: Side,
        face: Face<'_>,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<(&Surface, f64)>, BooleanError> {
        let Surface::Nurbs(_) = face.surface() else {
            return Ok(None);
        };
        let slot = match self.2.entry((side, face.id())) {
            Entry::Occupied(e) => e.into_mut(),
            Entry::Vacant(e) => e.insert(keeps_to(ops, face, budget, stop)?),
        };
        Ok(slot.as_ref().map(|(s, off)| (s, *off)))
    }

    /// Two faces on one ball, at least one of them a net proved to be it (a net whose whole ball
    /// holds a round's narrow ring: PF6508, PF6451): the region they share, by
    /// [`in_both`] (two analytic ones are `crate::one_sphere`'s). The centres `d` apart, the
    /// radii differing by `dr` and the nets' bounds `g`, the faces are one surface within the
    /// coincidence where `d + dr + g <= reach`. `None` for any other pair, where no lattice point
    /// is in both, and where the operation promotes no geometry (row `PF6194`): the general
    /// intersection answers then.
    ///
    /// # Errors
    ///
    /// [`read`]'s; the feet's.
    // perf: the nets' readings are those the closed forms were asked by, read once; the lattice
    // only for two faces on one ball.
    pub(crate) fn one_ball(
        &mut self,
        ops: Operands<'_>,
        faces: [Face<'_>; 2],
        own: [&Extent2d; 2],
        reach: f64,
        budget: &mut Budget,
        stop: &Stop,
    ) -> Result<Option<SharedRegion>, BooleanError> {
        let nets = faces
            .iter()
            .any(|f| matches!(f.surface(), Surface::Nurbs(_)));
        if self.1 == Balls::Unread || !nets {
            return Ok(None);
        }
        let mut balls = Vec::with_capacity(2);
        // the analytic side first: a net beside anything but a ball is not read for this
        let mut sides = [(Side::A, faces[0]), (Side::B, faces[1])];
        sides.sort_by_key(|(_, f)| matches!(f.surface(), Surface::Nurbs(_)));
        for (side, face) in sides {
            let ball = match face.surface() {
                Surface::Sphere(s) => Some((*s, 0.0)),
                Surface::Nurbs(_) => self.ball(ops, side, face, budget, stop)?,
                _ => None,
            };
            let Some(ball) = ball else {
                return Ok(None);
            };
            balls.push(ball);
        }
        let [(p, g), (q, h)] = balls[..] else {
            return Ok(None);
        };
        let apart = (p.frame().origin() - q.frame().origin()).length()
            + (p.radius().mm() - q.radius().mm()).abs();
        // a sum that is no number is no proof
        let one = apart + g + h <= reach;
        if !one {
            return Ok(None);
        }
        in_both(faces, own, budget, |budget, turned, uv| {
            on_other(faces, reach, turned, uv, budget, stop)
        })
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
            if r.reading().is_none() {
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
            Surface::Nurbs(_) => self.0.get(&(side, face.id()))?.reading().map(|r| {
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
    /// general intersector is then asked. `beyond` as the closed form takes it, and `lens`
    /// and how their places are read for a ring torus against a cylinder (PF5039): a union
    /// keeps a thin lens between them as their crossing, on nets as on exact faces. Two
    /// cylinders read off nets take it as one touch, where the numbers put them. `None` also where the
    /// nets' own slopes do not show a union's contact of a ring and a rod where the surfaces read have it
    /// ([`crate::net_contact`]).
    ///
    /// # Errors
    ///
    /// [`BooleanError::Exhausted`] and [`BooleanError::Cancelled`].
    pub(crate) fn intersect(
        &mut self,
        ops: Operands<'_>,
        (faces, beyond, how): (
            [Face<'_>; 2],
            scx_ssi::analytic::Beyond<'_>,
            (scx_ssi::analytic::ThinLens, Places),
        ),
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
        let ring = [a.surface, b.surface]
            .iter()
            .any(|s| matches!(s, Surface::Torus(_)));
        let (lens, places) = match how {
            _ if !ring => Default::default(),
            // The numbers read are no caller's: they stand off the nets' own by the two gaps.
            (lens, Places::Rounded { capture }) => {
                let off = Length::from_mm(ga + gb);
                (lens, Places::Read { capture, off })
            }
            how => how,
        };
        let Closed::Solved(met) = ops.closed_form_lens(
            [a.surface, b.surface],
            [a.over, b.over],
            Some(wide[0]),
            Some(wide[1]),
            // A read surface (a net read as a plane) has no rim of its own here. Nor is it said that two
            // read walls face each other: one wall of both has often no polygon in the nets' uv, and the
            // general intersector finds no end to walls that run along each other.
            scx_ssi::analytic::Rims::default(),
            (lens, places),
            beyond,
        )?
        else {
            return Ok(None);
        };
        // PF5039: a union shares the touch as a vertex, so the nets must hold it where it is told. The
        // other operations leave the touch out, wherever along the rod it is.
        let mut net_placed = false;
        if ring
            && lens == scx_ssi::analytic::ThinLens::Cross
            && let Intersection::Pieces { points, .. } = &met
        {
            let within = ops.a.resolution().zone().mm();
            for q in points {
                let read = [a.surface, b.surface];
                match crate::net_contact::placed(faces, read, q.point, within, budget, stop)? {
                    Placed::NotAsked => {}
                    Placed::Sampled => net_placed = true,
                    Placed::Refused => return Ok(None),
                }
            }
        }
        let sampled = ops.ring_rod_sampled(
            [a.surface, b.surface],
            [a.over, b.over],
            wide.map(Some),
            (lens, places),
        )?;
        let (mut shared, mut touch) = (None, None);
        let met = match met {
            // An exact nodal pair's lobes are fitted curves, a little off both surfaces, and do
            // not say how far. A curve that does (two crossing cylinders', PF7179; a torus's by a plane
            // off its inner equator by a rounding, PF7509) is taken at that
            // and the faces' gaps (`Found::read`).
            Intersection::Pieces { ref curves, .. }
                if curves
                    .iter()
                    .any(|c| matches!(c.curve, Curve::Nurbs(_)) && c.near == Length::ZERO) =>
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
            surfaces: [a.surface.clone(), b.surface.clone()],
            met,
            in_both: shared,
            touch,
            gaps,
            sampled,
            net_placed,
        }))
    }
}

/// The overlap of two surfaces that are one in the faces' own uv, vertex for vertex. A
/// corner of a flat net's box that the net does not reach (its image need not fill the box)
/// moves to the net's nearest point, so every vertex lies on both faces' surfaces, over their
/// uv boxes, each on the copy of a closed net's uv the face lies on ([`in_cover`]); where a
/// vertex has no place there the answer is `None`, and the pair the general intersector's. Where one side is a net that goes half way round a cylinder or more, its polygon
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
    // A face that is its own surface keeps the uv it was given: across a seam the foot's may
    // be a period away.
    let place = [a.read || flat, b.read || flat];
    let mut out = Vec::with_capacity(pieces.len());
    for piece in pieces {
        let mut own = Overlap {
            on_a: Vec::with_capacity(piece.on_a.len()),
            on_b: Vec::with_capacity(piece.on_b.len()),
        };
        for (&qa, &qb) in piece.on_a.iter().zip(&piece.on_b) {
            let p = a.surface.point(qa);
            let Some([ua, ub]) = on_both(faces, place, p, moves, reach, budget, stop)? else {
                return Ok(None);
            };
            own.on_a.push(if place[0] { ua } else { qa });
            own.on_b.push(if place[1] { ub } else { qb });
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

/// The uv on one of `faces` of the other's point at `uv` (the second's where `turned`), where it is
/// within `reach` of it.
fn on_other(
    [fa, fb]: [Face<'_>; 2],
    reach: f64,
    turned: bool,
    uv: Point2,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Point2>, BooleanError> {
    let (from, to, side) = if turned {
        (fb, fa, Side::A)
    } else {
        (fa, fb, Side::B)
    };
    let (foot, _, d) = surface_foot(to, side, from.surface().point(uv), budget, stop)?;
    Ok((d <= reach).then_some(foot))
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
        on_other(faces, reach, turned, uv, budget, stop)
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
    let n = IN_BOTH_LATTICE;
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
/// farther from. The uv on a face of `place` is the one on the face's own copy of a closed
/// net ([`in_cover`]), held to the same point within the same `reach`; `None` too where it
/// has none.
fn on_both(
    [fa, fb]: [Face<'_>; 2],
    place: [bool; 2],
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
            let own = |face, uv, place| {
                if place {
                    in_cover(face, uv, p, reach)
                } else {
                    Some(uv)
                }
            };
            return Ok(own(fa, ua, place[0])
                .zip(own(fb, ub, place[1]))
                .map(|(a, b)| [a, b]));
        }
        p = if da > db { pa } else { pb };
    }
    Ok(None)
}

/// `uv`, the foot on `face`'s surface of a point `p` within `reach` of it, on the copy of the
/// surface's uv the face lies on (row `PF8354`). A closed net's foot is given on the net's own
/// knots, so a corner on the cut may be written at either end of them, and one past the cut a
/// whole period from the face: a polygon with corners on both copies has its middle on the part
/// of the net that runs round behind the face. The copy is the one nearest the face's own trims
/// ([`Face::uv_cover`], which runs on past the cut where the face does), so the corners of a
/// region that crosses the cut run on across it.
///
/// A net that closes without a recorded period has no copies, only two ends on one line: a foot
/// nearer the trims round the cut is taken to the end on their side.
///
/// `None` where the uv so written is not a place of `p`'s: a period added may round away more
/// of a short knot span than `reach` is long, and a foot short of the cut is not at its end.
fn in_cover(face: Face<'_>, uv: Point2, p: Point3, reach: f64) -> Option<Point2> {
    match (face.surface(), face.uv_cover()) {
        (s @ Surface::Nurbs(net), Some(cover)) => copy_near(s, net, cover, uv, p, reach),
        _ => Some(uv),
    }
}

/// [`in_cover`] over the trims' box `cover`, on the surface `s`, which is `net`.
fn copy_near(
    s: &Surface,
    net: &NurbsSurface<3>,
    cover: Extent2d,
    uv: Point2,
    p: Point3,
    reach: f64,
) -> Option<Point2> {
    let dom = s.domain();
    // The copy of `x` nearest `e`; `x` itself, to the bit, where that is no turn away.
    let nearest = |x: f64, e: Extent1d, period: f64| {
        if e.min() <= x && x <= e.max() {
            return x;
        }
        let turns = ((e.min() - x) / period).ceil();
        let on = |k: f64| if k == 0.0 { x } else { x + k * period };
        let (above, below) = (on(turns), on(turns - 1.0));
        if e.min() - below < above - e.max() {
            below
        } else {
            above
        }
    };
    let along = |axis: ParamAxis, d: ParamDomain, x: f64, e: Extent1d| {
        if let Some(period) = d.period() {
            return nearest(x, e, period);
        }
        // perf: a net's closure is asked only for a foot off the face's trims.
        if (e.min() <= x && x <= e.max()) || !net.closes(axis) {
            return x;
        }
        let (a, b) = net.knot_vector(axis).ends();
        nearest(x, e, b - a).clamp(a, b)
    };
    let at = Point2::new(
        along(ParamAxis::U, dom.u, uv.x, cover.x_interval()),
        along(ParamAxis::V, dom.v, uv.y, cover.y_interval()),
    );
    if at == uv {
        return Some(uv);
    }
    // Both parameters as they are written, against the point the foot was accepted for: the
    // foot's own distance and the two moves share the one reach.
    (at.x.is_finite() && at.y.is_finite() && s.point(at).distance(p) <= reach).then_some(at)
}

/// The plane, cylinder, torus or ball `face`, a NURBS face, is within [`Resolution::approx`] over
/// its uv box.
fn read(
    ops: Operands<'_>,
    side: Side,
    face: Face<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Read, BooleanError> {
    let body = ops.of(side);
    let res: Resolution = ops.a.resolution();
    let (Some(acc), Ok(view)) = (Accuracy::new(res.approx()), face_surface(body, face.id())) else {
        return Ok(Read::Neither);
    };
    // A plane, a cylinder or a torus is read ([`placed`]); a cone is not, so the recognizer
    // never pays a cone's certificate (SD13: a whole NURBS torus cut by a plane is the closed
    // form's section, not a general march).
    let own = match face.surface() {
        Surface::Nurbs(n) => n.domain(),
        _ => view.domain(),
    };
    // The bound and the side are of all that is read: also of what a cut at the end of a net's period
    // took off, over which the box of the face alone says nothing.
    let uv = to_last_knot(face, view.domain());
    let kinds = RecognizeKinds::AllButCone;
    let found = if uv == view.domain() {
        view.recognized_kinds(acc, kinds, budget, stop)
    } else {
        recognize_kinds(face.surface(), &uv, acc, kinds, budget, stop)
            .map_err(|e| BodyqError::of_surface(e, face.id()))
    };
    let found = match found {
        // the surface takes the net's side ([`Reading`]): one whose side is
        // missing on the face is not read. A ball's side is not taken (PF8328): two faces are one
        // ball by their distance alone, proved up to the poles, and the senses are their own
        // normals', so a pole row spread by its rounding hides no ball.
        Ok(Some(r))
            if r.deviation <= acc.length()
                && (matches!(r.surface, Surface::Sphere(_))
                    || r.side_holds(own, || face.uv_enclosure())) =>
        {
            r
        }
        Err(BodyqError::Exhausted { limit }) => return Err(BooleanError::Exhausted { limit }),
        Err(BodyqError::Cancelled) => return Err(BooleanError::Cancelled),
        Ok(_) | Err(_) => return Ok(Read::Neither),
    };
    let gap = found.deviation.mm();
    if let Surface::Sphere(ball) = found.surface {
        return Ok(Read::Ball(ball, gap));
    }
    Ok(placed(face.surface(), uv, &found.surface)
        .map(|(surface, over, open)| Reading {
            surface,
            over,
            open,
            gap,
        })
        .map_or(Read::Neither, Read::As))
}

/// [`Readings::wall`]'s answer for the net `face` lies on: read over the part of the net's domain the
/// face covers ([`covered`]), and what the face's loops run past an end with no period charged.
fn keeps_to(
    ops: Operands<'_>,
    face: Face<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(Surface, f64)>, BooleanError> {
    let (Some(acc), Surface::Nurbs(net), Some((over, runs))) = (
        Accuracy::new(ops.a.resolution().approx()),
        face.surface(),
        covered(face),
    ) else {
        return Ok(None);
    };
    let kinds = RecognizeKinds::All;
    let found = match recognize_kinds(face.surface(), &over, acc, kinds, budget, stop) {
        Ok(Some(r)) if matches!(r.surface, Surface::Cylinder(_) | Surface::Cone(_)) => r,
        Err(SurfaceError::Exhausted(x)) => return Err(BooleanError::of_budget(x)),
        Err(SurfaceError::Stopped) => return Err(BooleanError::Cancelled),
        Ok(_) | Err(_) => return Ok(None),
    };
    let run = strayed(net, 0.0, &runs);
    Ok(run.map(|run| (found.surface, (found.deviation.mm() + run).next_up())))
}

/// The part of the domain of `face`'s net that holds the face, or a copy of it whole periods away,
/// and the box of the face's loops with what they run past the ends that have no period.
///
/// Along a period that is the whole of it as soon as the face is not proved within one copy
/// ([`Face::uv_cover`]: [`Face::uv_box`] takes a real run past the cut for a rounding where the knots
/// are far from 0). The whole of it is from the net's first knot to its last: `base + period`, both
/// rounded, can lose a knot span at the end. `None` where a box is not there or misses the domain.
fn covered(face: Face<'_>) -> Option<(Extent2d, Extent2d)> {
    let Surface::Nurbs(net) = face.surface() else {
        return None;
    };
    let (cover, uncut, d) = (face.uv_cover()?, face.uv_uncut()?, face.surface().domain());
    let along = |d: ParamDomain, whole: Extent1d, cover: Extent1d, uncut: Extent1d| match d {
        ParamDomain::Periodic { .. } => {
            let within = whole.min() <= cover.min() && cover.max() <= whole.max();
            Some((if within { cover } else { whole }, cover))
        }
        ParamDomain::Bounded(e) => Some((uncut.intersect(e)?, uncut)),
        _ => None,
    };
    let whole = net.domain();
    let [u, v] = [
        along(
            d.u,
            whole.x_interval(),
            cover.x_interval(),
            uncut.x_interval(),
        )?,
        along(
            d.v,
            whole.y_interval(),
            cover.y_interval(),
            uncut.y_interval(),
        )?,
    ];
    let on = |u: Extent1d, v: Extent1d| Extent2d::from_bounds(u.min(), v.min(), u.max(), v.max());
    Some((on(u.0, v.0)?, on(u.1, v.1)?))
}

/// `cut`, the uv box of `face`, with what its cut at the end of a net's period took off before the
/// net's last knot. The box is cut at the first knot plus the period, which is rounded and can stand
/// whole knot spans before the last knot. [`Face::uv_cover`] tells a box cut there from a face that
/// is proved to end there, which keeps its box; so does every face where nothing was rounded away.
fn to_last_knot(face: Face<'_>, cut: Extent2d) -> Extent2d {
    let (Surface::Nurbs(net), Some(cover)) = (face.surface(), face.uv_cover()) else {
        return cut;
    };
    let (d, knots) = (face.surface().domain(), net.domain());
    let end = |d: ParamDomain, cut: f64, cover: f64, last: f64| match d {
        ParamDomain::Periodic { .. } => cut.max(cover.min(last)),
        _ => cut,
    };
    let u = end(d.u, cut.x_max(), cover.x_max(), knots.x_max());
    let v = end(d.v, cut.y_max(), cover.y_max(), knots.y_max());
    Extent2d::from_bounds(cut.x_min(), cut.y_min(), u, v).unwrap_or(cut)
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
            let (over, open) = c.box_holding(points())?;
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
#[allow(clippy::unwrap_used, clippy::float_cmp)]
mod tests {
    use scx_brep::UvSide;
    use scx_brep::iso_face::{box_loops, iso_sheet};
    use scx_num::frame::Sense;
    use scx_num::vector3d::Vec3;
    use scx_surface::Cylinder;

    use super::*;

    /// A square tube round z, 2 across and 1 high, closed along `axis`, its corners at the knots
    /// `base + corners`.
    fn tube(axis: ParamAxis, base: f64, corners: [f64; 5], periodic: bool) -> NurbsSurface<3> {
        let ring = [
            [1.0, 1.0],
            [-1.0, 1.0],
            [-1.0, -1.0],
            [1.0, -1.0],
            [1.0, 1.0],
        ];
        let [a, .., b] = corners;
        let mut round = vec![base + a];
        round.extend(corners.map(|k| base + k));
        round.push(base + b);
        let round = scx_nurbs::KnotVector::new(1, round).unwrap();
        let up = scx_nurbs::KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let at = |[x, y]: [f64; 2], z: f64| [x, y, z];
        let net = |n, m, p| scx_nurbs_surface::Net::new(n, m, p).unwrap();
        let net = match axis {
            ParamAxis::U => {
                let p = ring.iter().flat_map(|&q| [at(q, 0.0), at(q, 1.0)]);
                NurbsSurface::new(round, up, net(5, 2, p.collect()), None)
            }
            ParamAxis::V => {
                let p = [0.0, 1.0].iter().flat_map(|&z| ring.map(|q| at(q, z)));
                NurbsSurface::new(up, round, net(2, 5, p.collect()), None)
            }
        }
        .unwrap();
        if periodic {
            net.with_period(axis).unwrap()
        } else {
            net
        }
    }

    const QUARTERS: [f64; 5] = [0.0, 0.25, 0.5, 0.75, 1.0];

    /// The place on `net`, closed along `axis`, of the foot at `x` along it and halfway up, for
    /// trims over `[lo, hi]` and a point `off` from the foot: the parameter along `axis`.
    fn placed_along(
        net: &NurbsSurface<3>,
        axis: ParamAxis,
        [lo, hi]: [f64; 2],
        x: f64,
        off: Vec3,
        reach: f64,
    ) -> Option<f64> {
        let put = |x: f64, y: f64| match axis {
            ParamAxis::U => Point2::new(x, y),
            ParamAxis::V => Point2::new(y, x),
        };
        let cover = Extent2d::spanning(put(lo, 0.0), put(hi, 1.0)).unwrap();
        let s = Surface::Nurbs(std::sync::Arc::new(net.clone()));
        let foot = put(x, 0.5);
        let got = copy_near(&s, net, cover, foot, s.point(foot) + off, reach)?;
        let (got, across) = match axis {
            ParamAxis::U => (got.x, got.y),
            ParamAxis::V => (got.y, got.x),
        };
        assert_eq!(across, 0.5);
        Some(got)
    }

    /// Row `PF8354`: a foot on a closed net is taken on the copy the face's trims lie on: at the
    /// cut on the trims' side of it, past the cut where the trims run past it, and where it is, to
    /// the bit, if no copy is nearer. A net that closes without a recorded period has its two
    /// ends only: a foot that is neither has no place on the trims' side of the cut.
    #[test]
    fn a_foot_on_a_closed_net_is_written_on_the_trims_side() {
        let far = fmath::powi(2.0, 34);
        let none = Vec3::new(0.0, 0.0, 0.0);
        for axis in [ParamAxis::U, ParamAxis::V] {
            for base in [0.0, far, -far] {
                let read = |periodic, trims: [f64; 2], x: f64| {
                    let net = tube(axis, base, QUARTERS, periodic);
                    let trims = trims.map(|t| base + t);
                    placed_along(&net, axis, trims, base + x, none, 1e-6).map(|x| x - base)
                };
                let what = format!("{axis:?} from {base}");
                for (trims, x, want) in [
                    ([0.75, 1.0], 0.0, 1.0),
                    ([0.75, 1.0], 1.0, 1.0),
                    ([0.75, 1.0], 0.75, 0.75),
                    ([0.75, 1.0], 0.625, 0.625),
                    ([0.0, 0.25], 1.0, 0.0),
                    ([0.75, 1.25], 0.0, 1.0),
                    ([0.75, 1.25], 0.125, 1.125),
                    ([0.75, 1.25], 0.875, 0.875),
                    ([-0.25, 0.25], 0.75, -0.25),
                    ([2.75, 3.0], 0.0, 3.0),
                    ([0.0, 1.0], 1.0, 1.0),
                ] {
                    let got = read(true, trims, x);
                    assert_eq!(got, Some(want), "{what}: {x} by {trims:?}");
                }
                for (trims, x, want) in [
                    ([0.75, 1.0], 0.0, Some(1.0)),
                    ([0.0, 0.25], 1.0, Some(0.0)),
                    ([0.75, 1.0], 0.625, Some(0.625)),
                    ([0.25, 0.5], 0.0, Some(0.0)),
                    ([0.75, 1.0], 0.125, None),
                ] {
                    let got = read(false, trims, x);
                    assert_eq!(got, want, "{what}, no period: {x} by {trims:?}");
                }
            }
            // 0.6 is not given again by a turn on and back
            for periodic in [true, false] {
                let net = tube(axis, 0.0, QUARTERS, periodic);
                for x in [0.6, 0.75 - 2.0 * f64::EPSILON] {
                    let got = placed_along(&net, axis, [0.75, 1.0], x, none, 1e-6);
                    assert_eq!(got, Some(x), "{axis:?} {periodic}");
                }
            }
        }
    }

    /// Row `PF8354` (t2 1268V): the uv written is held to the point the foot was accepted for. The
    /// tube's first side, 2 long, over a knot span of `2^-40`: `2^-41 + 2^-54` is half way along
    /// it, and a period on it rounds to `1 + 2^-41`, `2 * 2^-54 / 2^-40 = 1.2e-4` beside. The foot
    /// at `2^-41` goes over exactly.
    #[test]
    fn a_copy_that_rounds_off_the_point_is_no_place_of_it() {
        let two = |k: i32| fmath::powi(2.0, k);
        let corners = [0.0, two(-40), 0.5, 0.75, 1.0];
        let trims = [1.0, 1.0 + two(-40)];
        let none = Vec3::new(0.0, 0.0, 0.0);
        for axis in [ParamAxis::U, ParamAxis::V] {
            let net = tube(axis, 0.0, corners, true);
            let half = two(-41);
            let read = |x, reach| placed_along(&net, axis, trims, x, none, reach);
            assert_eq!(read(half + two(-54), 1e-5), None, "{axis:?}");
            assert_eq!(read(half + two(-54), 1.3e-4), Some(1.0 + half), "{axis:?}");
            assert_eq!(read(half, 1e-9), Some(1.0 + half), "{axis:?}");
            // no finite copy: a foot that is no number
            let s = Surface::Nurbs(std::sync::Arc::new(net.clone()));
            let cover = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
            let bad = Point2::new(f64::NAN, f64::NAN);
            assert_eq!(copy_near(&s, &net, cover, bad, Point3::ORIGIN, 1e-5), None);
        }
    }

    /// Row `PF8354` (t2 1268V): the reach is spent once. A foot `2^-20` past the cut of a net with
    /// no recorded period, 7.6e-6 along the side: the end on the trims' side is a place of the
    /// foot's own point within 1e-5, and not of a point 5e-6 further on, which the foot is.
    #[test]
    fn the_foots_distance_and_its_move_share_one_reach() {
        for axis in [ParamAxis::U, ParamAxis::V] {
            let net = tube(axis, 0.0, QUARTERS, false);
            let x = fmath::powi(2.0, -20);
            // the first side runs down x
            let read = |on: f64| {
                let off = Vec3::new(-on, 0.0, 0.0);
                placed_along(&net, axis, [0.75, 1.0], x, off, 1e-5)
            };
            assert_eq!(read(0.0), Some(1.0), "{axis:?}");
            assert_eq!(read(5e-6), None, "{axis:?}");
        }
    }

    /// Row `PF8354` (t2 1268V): the two parameters are held together. On a square ring closed both
    /// ways, its first spans `2^-40` long and square to each other, a period on moves the point
    /// 1.22e-4 along either: within 1.5e-4 each, 1.73e-4 the two.
    #[test]
    fn two_parameters_a_period_on_are_held_together() {
        let two = |k: i32| fmath::powi(2.0, k);
        let round = [
            [1.0, 1.0],
            [-1.0, 1.0],
            [-1.0, -1.0],
            [1.0, -1.0],
            [1.0, 1.0],
        ];
        // radius and height: the first side runs up at radius 1
        let section = [
            [1.0, -1.0],
            [1.0, 1.0],
            [3.0, 1.0],
            [3.0, -1.0],
            [1.0, -1.0],
        ];
        let points = round
            .iter()
            .flat_map(|&[x, y]| section.map(|[r, z]| [r * x, r * y, z]))
            .collect();
        let knots = || {
            let k = vec![0.0, 0.0, two(-40), 0.5, 0.75, 1.0, 1.0];
            scx_nurbs::KnotVector::new(1, k).unwrap()
        };
        let points = scx_nurbs_surface::Net::new(5, 5, points).unwrap();
        let net = NurbsSurface::new(knots(), knots(), points, None)
            .and_then(|n| n.with_period(ParamAxis::U))
            .and_then(|n| n.with_period(ParamAxis::V))
            .unwrap();
        let s = Surface::Nurbs(std::sync::Arc::new(net.clone()));
        let end = 1.0 + two(-40);
        let cover = Extent2d::from_bounds(1.0, 1.0, end, end).unwrap();
        let (exact, off) = (two(-41), two(-41) + two(-54));
        let on = 1.0 + exact;
        let read = |u, v| {
            let uv = Point2::new(u, v);
            copy_near(&s, &net, cover, uv, s.point(uv), 1.5e-4)
        };
        assert_eq!(read(off, exact), Some(Point2::new(on, on)));
        assert_eq!(read(exact, off), Some(Point2::new(on, on)));
        assert_eq!(read(off, off), None);
    }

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

    /// A whole wall's net whose knots go from `-2^40` to `2^-14`: its period rounds to one that ends
    /// at 0, three quarters of the turn short. It is given the whole turn all the same, as with
    /// knots from 0 to 1, also over the whole wall's box, which is cut to that rounded end.
    #[test]
    fn a_net_whose_period_rounds_a_span_away_is_given_its_whole_turn() {
        let (first, last) = (-fmath::powi(2.0, 40), fmath::powi(2.0, -14));
        assert_eq!(first + (last - first), 0.0);
        let wall = bore(0.0, 1.0);
        let placed_on = |corners: [f64; 5], to: f64| {
            let knots = [0, 0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 4].map(|i: usize| corners[i]);
            let net = NurbsSurface::new(
                scx_nurbs::KnotVector::new(2, knots.to_vec()).unwrap(),
                wall.knot_vector(ParamAxis::V).clone(),
                wall.points().clone(),
                wall.weights().cloned(),
            )
            .unwrap()
            .with_period(ParamAxis::U)
            .unwrap();
            let net = Surface::Nurbs(std::sync::Arc::new(net));
            let uv = Extent2d::from_bounds(corners[0], 0.0, to, 1.0).unwrap();
            let (_, over, open) = placed(&net, uv, &Surface::Cylinder(upright())).unwrap();
            (over, open)
        };
        let near = placed_on(QUARTERS, 1.0);
        assert!(!near.1);
        let far = [first, 0.0, last / 4.0, last / 2.0, last];
        assert_eq!(placed_on(far, last), near);
        assert_eq!(placed_on(far, 0.0), near);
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

    /// A round wall r 12 as a net with its circle along `axis`, one turn over a period of 1 from
    /// `base + from`, `from` a number of quarters, and 10 high for each 1 of `up` across. `bump` is
    /// how far it stands out over `[2, 5] / 1024` past a whole period from `base`: it is the cylinder
    /// again at both ends of that.
    fn wall_net(
        axis: ParamAxis,
        base: f64,
        from: usize,
        up: [f64; 2],
        bump: f64,
    ) -> NurbsSurface<3> {
        let round = axis == ParamAxis::U;
        // the circle's points, each other one a corner of the square round it
        let ring = 9;
        let turn = [0.0, 1.0, 1.0, 1.0, 0.0, -1.0, -1.0, -1.0];
        let on = |i: usize, z: f64| {
            let i = i + 2 * from;
            [12.0 * turn[(i + 2) % 8], 12.0 * turn[i % 8], 10.0 * z]
        };
        let cells: Vec<(usize, usize)> = if round {
            (0..ring).flat_map(|i| [(i, 0), (i, 1)]).collect()
        } else {
            (0..2)
                .flat_map(|j| (0..ring).map(move |i| (i, j)))
                .collect()
        };
        let (n, m) = if round { (ring, 2) } else { (2, ring) };
        let points = cells.iter().map(|&(i, j)| on(i, up[j])).collect();
        let weight = |i: usize| if i % 2 == 1 { 0.5_f64.sqrt() } else { 1.0 };
        let weights = cells.iter().map(|&(i, _)| weight(i)).collect();
        let points = scx_nurbs_surface::Net::new(n, m, points).unwrap();
        let weights = scx_nurbs_surface::Net::new(n, m, weights).unwrap();
        let start = [0.0, 0.25][from];
        let knots = [0, 0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 4];
        let knots = knots.iter().map(|&k| base + (start + 0.25 * f64::from(k)));
        let knots = scx_nurbs::KnotVector::new(2, knots.collect()).unwrap();
        let line = scx_nurbs::KnotVector::new(1, vec![up[0], up[0], up[1], up[1]]).unwrap();
        let (u, v) = if round { (knots, line) } else { (line, knots) };
        let mut wall = NurbsSurface::new(u, v, points, Some(weights)).unwrap();
        // the period's cut: the net's own start, or a whole turn on
        let (cut, first) = [(0.0, 4), (1.0, 10)][from];
        for k in 1..=6 {
            let at = base + (cut + f64::from(k) / 1024.0);
            wall = wall.insert_knot(axis, at, 1).unwrap();
        }
        // the point that acts over [2, 5] / 1024 alone, at 3/4 of its move in the middle
        let out = 1.0 + bump / 0.75 / 12.0;
        let moved = [0, 1].map(|j| {
            let cell = if round { (first, j) } else { (j, first) };
            let [x, y, z] = *wall.points().get(cell.0, cell.1).unwrap();
            (cell, [out * x, out * y, z])
        });
        wall.with_points_moved(&moved, 1e-9).unwrap()
    }

    /// The sheet over `turn`, from `base` and at least a quarter, and `up` of [`wall_net`]'s wall, on
    /// the net of one period from `base` and of `[0, 1]` up. It is made on a net that holds the box.
    fn round_wall(
        axis: ParamAxis,
        base: f64,
        bump: f64,
        turn: [f64; 2],
        up: [f64; 2],
    ) -> scx_brep::Brep {
        let held = wall_net(axis, base, 1, up, bump);
        let [a, b] = turn.map(|t| base + t);
        let over = match axis {
            ParamAxis::U => Extent2d::from_bounds(a, up[0], b, up[1]),
            ParamAxis::V => Extent2d::from_bounds(up[0], a, up[1], b),
        };
        let wall = wall_net(axis, base, 0, [0.0, 1.0], bump);
        sheet_of(&held, over.unwrap(), wall.with_period(axis).unwrap())
    }

    /// The sheet over the box `over` of `held`, its face then put on `wall`, the same surface there.
    fn sheet_of(held: &NurbsSurface<3>, over: Extent2d, wall: NurbsSurface<3>) -> scx_brep::Brep {
        let doc = scx_brep::Document::default();
        let ring = box_loops(&over).unwrap();
        let on = Surface::Nurbs(std::sync::Arc::new(held.clone()));
        let mut budget = Budget::new(100_000);
        let (sheet, id) = iso_sheet(&on, held, ring, false, &mut budget, doc).unwrap();
        let mut d = sheet.into_draft();
        d.face_mut(id).unwrap().surface = Surface::Nurbs(std::sync::Arc::new(wall));
        d.finish(&doc).unwrap().0
    }

    /// [`Readings::wall`] of [`round_wall`]'s face: the radius read and the bound.
    fn wall_read(body: &scx_brep::Brep) -> Option<(f64, f64)> {
        let face = body
            .faces()
            .find(|f| matches!(f.surface(), Surface::Nurbs(_)));
        let mut readings = Readings::default();
        let read = readings.wall(
            Operands { a: body, b: body },
            Side::A,
            face.unwrap(),
            &mut Budget::new(1_000_000),
            &Stop::new(),
        );
        read.unwrap().map(|(s, off)| match s {
            Surface::Cylinder(c) => (c.radius().mm(), off),
            other => panic!("{other:?}"),
        })
    }

    /// t2 1287R: a wall from a quarter of the turn to 1/128 past its cut, a bump of 0.04 mm in that
    /// 1/128. Where the knots start at `2^34` the uv box takes the 1/128 for a rounding, and the wall
    /// was read as a cylinder by the rest of it. Without the bump it is that cylinder, and so it is
    /// where the wall ends on the cut and the bump is not the face's.
    #[test]
    fn a_wall_is_read_past_the_cut_of_its_net_however_far_the_knots_are() {
        let far = fmath::powi(2.0, 34);
        for axis in [ParamAxis::U, ParamAxis::V] {
            for base in [0.0, far, -far] {
                for (past, bump) in [(1.0, 0.04), (1.0, 0.0), (0.0, 0.04)] {
                    let what = format!("{axis:?} from {base}, {past}/128 past, bump {bump}");
                    let turn = [0.25, 1.0 + past / 128.0];
                    let body = round_wall(axis, base, bump, turn, [0.0, 1.0]);
                    let read = wall_read(&body);
                    if past * bump > 0.0 {
                        assert_eq!(read, None, "{what}");
                    } else {
                        let (r, off) = read.unwrap();
                        assert!((r - 12.0).abs() < 1e-9 && off < 1e-9, "{what}: {r}, {off}");
                    }
                }
                // the bump itself, in its middle
                let body = round_wall(axis, base, 0.04, [0.25, 1.0], [0.0, 1.0]);
                let mid = base + 3.5 / 1024.0;
                let p = match axis {
                    ParamAxis::U => Point2::new(mid, 0.5),
                    ParamAxis::V => Point2::new(0.5, mid),
                };
                let face = body
                    .faces()
                    .find(|f| matches!(f.surface(), Surface::Nurbs(_)));
                let p = face.unwrap().surface().point(p);
                let out = (p.x * p.x + p.y * p.y).sqrt() - 12.0;
                assert!((out - 0.04).abs() < 1e-3, "{axis:?} from {base}: {out}");
            }
        }
    }

    /// t2 1290I: a net whose knots go from `-2^40` to `2^-14`. Its period rounds to `2^40`, which ends
    /// at 0, a whole quarter of the turn short, and the wall was read as a cylinder by the other three
    /// while a pole of the last one stood 0.2 mm out. With that pole on the circle it is the cylinder.
    #[test]
    fn a_period_that_rounds_a_knot_span_away_does_not_hide_it() {
        let (b, end) = (fmath::powi(2.0, 40), fmath::powi(2.0, -14));
        let corners = [-b, -0.75 * b, -0.5 * b, 0.0, end];
        assert_eq!(-b + (end + b), 0.0);
        let knots = [0, 0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 4].map(|i: usize| corners[i]);
        let knots = scx_nurbs::KnotVector::new(2, knots.to_vec()).unwrap();
        let line = scx_nurbs::KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let turn = [0.0, 1.0, 1.0, 1.0, 0.0, -1.0, -1.0, -1.0];
        for axis in [ParamAxis::U, ParamAxis::V] {
            for pole in [12.2, 12.0] {
                let round = axis == ParamAxis::U;
                let cells: Vec<(usize, usize)> = if round {
                    (0..18).map(|k| (k / 2, k % 2)).collect()
                } else {
                    (0..18).map(|k| (k % 9, k / 9)).collect()
                };
                let at = |&(i, j): &(usize, usize)| {
                    let x = if i == 7 {
                        pole
                    } else {
                        12.0 * turn[(i + 2) % 8]
                    };
                    [x, 12.0 * turn[i % 8], [0.0, 10.0][j]]
                };
                let weight = |c: &(usize, usize)| [1.0, 0.5_f64.sqrt()][c.0 % 2];
                let (n, m) = if round { (9, 2) } else { (2, 9) };
                let points = cells.iter().map(at).collect();
                let points = scx_nurbs_surface::Net::new(n, m, points).unwrap();
                let weights = cells.iter().map(weight).collect();
                let weights = scx_nurbs_surface::Net::new(n, m, weights).unwrap();
                let (over, u, v) = if round {
                    let over = Extent2d::from_bounds(corners[1], 0.0, end, 1.0);
                    (over, knots.clone(), line.clone())
                } else {
                    let over = Extent2d::from_bounds(0.0, corners[1], 1.0, end);
                    (over, line.clone(), knots.clone())
                };
                let net = NurbsSurface::new(u, v, points, Some(weights)).unwrap();
                let body = sheet_of(&net, over.unwrap(), net.clone().with_period(axis).unwrap());
                let read = wall_read(&body);
                if pole > 12.0 {
                    assert_eq!(read, None, "{axis:?}");
                } else {
                    let (r, off) = read.unwrap();
                    assert!(
                        (r - 12.0).abs() < 1e-9 && off < 1e-9,
                        "{axis:?}: {r}, {off}"
                    );
                }
            }
        }
    }

    /// What is read of a wall over the turn from the third of the knots `corners` to the one at `to`, its
    /// net closed along `axis` and the last control column but one at `(x, 5)`; and where its uv box
    /// ends. With `x = 5` it is a cylinder.
    fn part_of_turn(axis: ParamAxis, corners: [f64; 5], to: usize, x: f64) -> (f64, Read) {
        let wall = bore(0.0, 1.0);
        let knots = [0, 0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 4].map(|i: usize| corners[i]);
        let ring = scx_nurbs::KnotVector::new(2, knots.to_vec()).unwrap();
        let up = wall.knot_vector(ParamAxis::V).clone();
        let mut points = wall.points().points().to_vec();
        for p in &mut points[14..16] {
            p[0] = x;
        }
        let weights = wall.weights().unwrap().points().to_vec();
        let (rows, cols) = match axis {
            ParamAxis::U => (9, 2),
            ParamAxis::V => (2, 9),
        };
        // row by row, whichever way round they are
        let at = |k: usize| match axis {
            ParamAxis::U => k,
            ParamAxis::V => k % 9 * 2 + k / 9,
        };
        let points = (0..18).map(|k| points[at(k)]).collect();
        let weights = (0..18).map(|k| weights[at(k)]).collect();
        let (u, v) = match axis {
            ParamAxis::U => (ring, up),
            ParamAxis::V => (up, ring),
        };
        let net = NurbsSurface::new(
            u,
            v,
            scx_nurbs_surface::Net::new(rows, cols, points).unwrap(),
            Some(scx_nurbs_surface::Net::new(rows, cols, weights).unwrap()),
        )
        .unwrap();
        let over = match axis {
            ParamAxis::U => Extent2d::from_bounds(corners[2], 0.0, corners[to], 1.0),
            ParamAxis::V => Extent2d::from_bounds(0.0, corners[2], 1.0, corners[to]),
        };
        let closed = net.clone().with_period(axis).unwrap();
        let body = sheet_of(&net, over.unwrap(), closed);
        let face = body
            .faces()
            .find(|f| matches!(f.surface(), Surface::Nurbs(_)))
            .unwrap();
        let ops = Operands { a: &body, b: &body };
        let mut budget = Budget::new(1_000_000);
        let read = read(ops, Side::A, face, &mut budget, &Stop::new()).unwrap();
        let ends = face.uv_box().unwrap();
        let end = match axis {
            ParamAxis::U => ends.x_max(),
            ParamAxis::V => ends.y_max(),
        };
        (end, read)
    }

    /// Knots from `-2^40` to `2^-14`, whose period rounds to one that ends at 0, a quarter short.
    fn far_quarters() -> [f64; 5] {
        let (b, last) = (fmath::powi(2.0, 40), fmath::powi(2.0, -14));
        assert_eq!(-b + (last + b), 0.0);
        [-b, -0.75 * b, -0.5 * b, 0.0, last]
    }

    /// A wall over the second half of the turn, its net's knots from `-2^40` to `2^-14`: the period
    /// rounds to one that ends at 0, a quarter short, and the face's uv box is cut there. The wall is
    /// given as much of the cylinder as with knots from 0 to 1. One that does end at 0 is given its
    /// quarter.
    #[test]
    fn a_wall_whose_box_is_cut_at_a_rounded_period_is_given_all_of_its_part() {
        for axis in [ParamAxis::U, ParamAxis::V] {
            let given = |corners: [f64; 5], to: usize| {
                let (end, read) = part_of_turn(axis, corners, to, 5.0);
                let r = read.reading().unwrap();
                let turn = upright().from_step(Point2::new(TAU, 0.0)).x;
                (end, r.over.x_interval().length() / turn, r.open)
            };
            // half a turn is not open, and is given the whole of it
            for (to, share, open) in [(4, 1.0, false), (3, 0.25, true)] {
                let (_, near, near_open) = given(QUARTERS, to);
                let (end, round, far_open) = given(far_quarters(), to);
                assert_eq!(end, 0.0, "the box ends at the rounded period");
                assert_eq!([near_open, far_open], [open; 2], "to corner {to}");
                for x in [near, round] {
                    assert!((x - share).abs() < 1e-9, "to corner {to}: {near}, {round}");
                }
            }
        }
    }

    /// The same wall with its last quarter, which the cut takes off its box, 0.03 mm off the cylinder
    /// of the others: over all of its part it is none, and it is not read as one within the bound of the
    /// part that is left. Where it ends before that quarter it is still the cylinder.
    #[test]
    fn a_wall_that_leaves_the_cylinder_past_the_rounded_period_is_not_read_as_one() {
        for axis in [ParamAxis::U, ParamAxis::V] {
            for corners in [QUARTERS, far_quarters()] {
                let (_, read) = part_of_turn(axis, corners, 4, 5.1);
                assert!(read.reading().is_none(), "{axis:?} {corners:?}");
                let (_, read) = part_of_turn(axis, corners, 3, 5.1);
                assert!(read.reading().unwrap().gap < 1e-9, "{axis:?} {corners:?}");
            }
        }
    }

    /// A wall whose sides run past an end of its net that has no period, as far as a body may hold
    /// (within its accuracy, 1e-5 mm): how far the net's end piece takes them, 10 mm for 1 of the
    /// parameter, is in the bound (an enclosure, 1.42 times that).
    #[test]
    fn what_a_wall_runs_past_the_end_of_its_net_is_in_the_bound() {
        for axis in [ParamAxis::U, ParamAxis::V] {
            for (up, run) in [
                ([0.0, 1.0 + 5e-7], 5e-6),
                ([-5e-7, 1.0], 5e-6),
                ([0.0, 1.0], 0.0),
            ] {
                let body = round_wall(axis, 0.0, 0.0, [0.25, 0.75], up);
                let (_, off) = wall_read(&body).unwrap();
                assert!(
                    run <= off + 1e-12 && off < 2.0 * run + 1e-9,
                    "{axis:?} {up:?}: {off}"
                );
            }
        }
    }
}
