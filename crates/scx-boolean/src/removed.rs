// Written for solidcorex. Apache-2.0.
//! Films a Boolean leaves out as thinner than the resolution (PF2783; the 12-10
//! sub-resolution ruling (a), (d)): a coincident pair of stage 4 is two faces within
//! coincidence of each other over a patch, built as one place. Where their surfaces stand
//! apart there (blocks a hair apart; a tool whose top lies a hair under the plate's,
//! `PF1647`), the cell between them is a film no thicker than the resolution. Where the cells
//! either side of the film are of one kind and the film of the other, the result has no face
//! there: a wall between two voids is opened ([`Removal::Opened`]) or a gap between two
//! solids closed ([`Removal::Closed`]). Each such pair is found here, with its area, so the
//! result can name the faces left out and record the bound the film puts on its volume
//! ([`scx_brep::Brep::removed`]).
//!
//! A film whose cells beside it differ in kind is not left out: the result's face moves by
//! the film's thickness, within the resolution, and nothing is removed. One between two
//! cells of its own kind is no feature.

use scx_brep::op::Removal;
use scx_brep::{Brep, EdgeShape, Face, FaceId, LinePiece};
use scx_curve::{Circle, Curve};
use scx_num::budget::{Budget, Stop};
use scx_num::certified::gamma;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_ssi::general::SharedRegion;
use scx_surface::Surface;

use crate::cells::{Labels, Membership, Rule, pick};
use crate::classify::{Class, Classes, Contrary, material_back};
use crate::error::{BooleanDefect, BooleanError};
use crate::faceface::{Coincidence, FaceFace, Section};
use crate::footprint::{Amount, Shared, film_volume};
use crate::geom::{Operands, Side, surface_foot};
use crate::guard::{Seat, feet_rounding, slab};

/// A coincident pair whose film the selection leaves out.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Film {
    /// `a`'s face, then `b`'s.
    pub(crate) faces: [FaceId; 2],
    /// How the result leaves it out.
    pub(crate) how: Removal,
    /// The volume it holds ([`crate::footprint::film_volume`]).
    pub(crate) volume: Amount,
    /// An upper bound on its area, in mm²: of the pair's shared region on `a`'s surface.
    pub(crate) area: f64,
    /// Where `a`'s face is planar and the film is left out this way on one side of the
    /// surfaces' crossing only (read at the points asked, by the sign of `b`'s offset along
    /// `a`'s normal): the direction from `a`'s plane toward `b`'s on that side. The film lies
    /// there alone (PF3261, PF3262: a cap's band about its shallow crossing with a face).
    pub(crate) toward: Option<Vec3>,
}

/// A dent the selection leaves unmade where two faces cross within coincidence (PF3875): the
/// cap of a tool dipping a hair under a face's plane, its lump past the plane thinner than the
/// resolution, is not cut from the result (the build reads the pair as one place), though the
/// cells beside the lump differ in kind (a void lump between a void and a solid cell). The
/// surfaces cross under the patch (the offset reads both signs), so the lump is a wedge, no
/// face moved as a whole; where the surfaces stay on one side the film is a face that moved
/// within the resolution, which is not a feature and is not read here.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Dent {
    /// `a`'s face, then `b`'s.
    pub(crate) faces: [FaceId; 2],
    /// The volume of its lumps ([`crate::footprint::film_volume`]).
    pub(crate) volume: Amount,
    /// An upper bound on the pair's area, in mm².
    pub(crate) area: f64,
    /// For `b`'s surface at or past `a`'s along `a`'s normal (`s >= 0`), then behind it: the
    /// operand whose surface bounds the exact solid there, where a dent is read.
    pub(crate) owner: [Option<Side>; 2],
    /// Where `a`'s face is planar, its normal: the direction from `a`'s surface toward `b`'s
    /// where `s >= 0`.
    pub(crate) normal: Option<Vec3>,
}

/// A pair stage 4 did not find coincident whose faces classification still read as one
/// place: a piece of one operand's face, bounded by no section, lying on a face of the
/// other within coincidence ([`crate::classify::Classes::lying`]; a tool top tilted a hair
/// under the plate's, `PF2740`'s film). Asked at its piece's vertices, which lie on the
/// piece's surface; `area` bounds the piece's. A pair may have several pieces, on either
/// side: [`films`] reads them as one film.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Lone {
    /// `a`'s face, then `b`'s.
    pub(crate) faces: [FaceId; 2],
    /// Whether the piece is of `a`'s face (else `b`'s).
    pub(crate) of_a: bool,
    /// The piece's vertices.
    pub(crate) at: Vec<Point3>,
    /// An upper bound on the piece's area ([`area_over`] of its uv box).
    pub(crate) area: f64,
}

/// Every pair of faces read as one place whose film the selection under `rule` leaves
/// out: the coincident pairs of `ff`, in pair order, then the `lone` pairs not among them
/// (one entry per pair and way of leaving out: a film whose surfaces cross under the patch
/// can be opened on one side of the crossing and closed on the other).
///
/// The cells either side of the film and in it are read first for each way `b`'s surface
/// could stand from `a`'s, and for a lone pair each way the normals could face: a pair
/// where no way leaves a film out takes no foot. Else the surfaces' offset is read along
/// `a`'s normal at the corners and the centroid of each polygon a coincident pair shares
/// (where two planes stand furthest apart and nearest), at each point of a region given by
/// points, and at a lone piece's vertices; an offset within the feet's rounding (or a read
/// net's film) is one place there. Two faces on one surface stand apart nowhere: not asked.
///
/// Its work is nothing for a pair whose film would not be left out either way (nor a dent
/// read, PF3875); else one
/// foot on `b`'s face per point asked, and on `a`'s for a lone piece's vertex (a projection
/// for a plane).
///
/// # Errors
///
/// The feet's errors.
pub(crate) fn films(
    ops: Operands<'_>,
    ff: &FaceFace,
    lone: &[Lone],
    rule: &Rule<'_>,
    labels: Labels<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(Vec<Film>, Vec<Dent>), BooleanError> {
    let mut out: Vec<Film> = Vec::new();
    let mut dents: Vec<Dent> = Vec::new();
    let paired: Vec<[FaceId; 2]> = ff.coincident.iter().map(|c| c.faces).collect();
    let asks = ff
        .coincident
        .iter()
        .map(|c| Ask {
            faces: c.faces,
            same: Some(c.same),
            film: c.film,
            at: asked(c).into_iter().map(|uv| (Some(uv), None)).collect(),
            area: Area::Shared(c),
        })
        .chain(lone_asks(lone, &paired));
    for ask in asks {
        stop.check()?;
        let [fa, fb] = ask.faces;
        if out.iter().any(|f| f.faces == ask.faces) {
            continue;
        }
        let defect = || BooleanError::Defect(BooleanDefect::Build);
        let (face_a, face_b) = (
            ops.a.face(fa).ok_or_else(defect)?,
            ops.b.face(fb).ok_or_else(defect)?,
        );
        if face_a.surface() == face_b.surface() {
            continue;
        }
        let cells = labels.face_cells(ops.a, fa)?;
        let b_back = material_back(ops.b, fb)?;
        let how = |s: f64, toward: bool| {
            let [below, between, above] = slab(labels, cells, b_back, s, toward);
            let solid = |m| (rule.solid)(m);
            match (solid(below), solid(between), solid(above)) {
                (false, true, false) => Some(Removal::Opened),
                (true, false, true) => Some(Removal::Closed),
                _ => None,
            }
        };
        let towards: &[bool] = match ask.same {
            Some(true) => &[true],
            Some(false) => &[false],
            None => &[true, false],
        };
        // PF3875: the cell between void, one cell beside it solid: the solid's side, as which of
        // the two surfaces bounds it (the cell below `a`'s and `b`'s lower surface, or above
        // the upper).
        let dent = |s: f64, toward: bool| {
            let [below, between, above] = slab(labels, cells, b_back, s, toward);
            let solid = |m| (rule.solid)(m);
            (!solid(between) && solid(below) != solid(above)).then(|| {
                // `a`'s surface at 0 and `b`'s at `s`: the lower is `b`'s where `s < 0`.
                if solid(below) == (s < 0.0) {
                    Side::B
                } else {
                    Side::A
                }
            })
        };
        if [1.0, -1.0].into_iter().all(|s| {
            towards
                .iter()
                .all(|&t| how(s, t).is_none() && dent(s, t).is_none())
        }) {
            continue;
        }
        // perf: one foot on `b`'s face per point asked (and on `a`'s for a lone piece), only
        // where the selection would leave a film or a dent out one way or the other (PF2783,
        // PF3875).
        let mut ways: [Option<Removal>; 2] = [None, None];
        let mut owner: [Option<Side>; 2] = [None, None];
        let mut crossing = [false; 2];
        for (uv, p) in ask.at {
            let p = match (uv, p) {
                (_, Some(p)) => p,
                (Some(uv), None) => face_a.surface().point(uv),
                (None, None) => continue,
            };
            let Some((s, toward)) = offset(face_a, face_b, uv, p, budget, stop)? else {
                continue;
            };
            if s.abs() <= ask.film + feet_rounding([face_a, face_b], p) {
                continue;
            }
            let i = usize::from(s < 0.0);
            if let Some(slot) = ways.get_mut(i) {
                *slot = slot.or(how(s, toward));
            }
            if let (Some(slot), Some(c)) = (owner.get_mut(i), crossing.get_mut(i)) {
                *c = true;
                *slot = slot.or(dent(s, toward));
            }
        }
        let shared = match ask.area {
            Area::Shared(c) => shared_by(c, face_a),
            Area::Bound(s) => s,
        };
        let area = shared.area;
        let normal = match face_a.surface() {
            Surface::Plane(pl) => Some(pl.frame().z().as_vec()),
            _ => None,
        };
        // PF3875: read where the surfaces cross under the patch (the offset is read on both
        // sides of `a`'s surface).
        if crossing == [true; 2] && owner.iter().any(Option::is_some) {
            dents.push(Dent {
                faces: ask.faces,
                volume: film_volume(ops, ask.faces, &shared, None),
                area,
                owner,
                normal,
            });
        }
        let mut found = ways.into_iter().flatten().peekable();
        if found.peek().is_none() {
            continue;
        }
        let mut seen: Vec<Removal> = Vec::new();
        for how in found {
            if !seen.contains(&how) {
                seen.push(how);
                // `ways[0]` was read where `b` stands above `a` (`s >= 0`), `ways[1]` below.
                let toward = match ways.map(|w| w == Some(how)) {
                    [true, false] => normal,
                    [false, true] => normal.map(|n| -n),
                    _ => None,
                };
                out.push(Film {
                    faces: ask.faces,
                    how,
                    volume: film_volume(ops, ask.faces, &shared, toward),
                    area,
                    toward,
                });
            }
        }
    }
    Ok((out, dents))
}

/// The pairs of `lone` pieces not among the coincident pairs `paired`, each asked once: at all
/// its pieces' vertices, its area bounded by the larger of its two sides' pieces' areas
/// summed (the film lies under the pieces of each side; PF2887: an opened bore's two pieces
/// either side of its seam under one piece of a hole's end).
fn lone_asks<'f>(lone: &[Lone], paired: &[[FaceId; 2]]) -> Vec<Ask<'f>> {
    let mut asks: Vec<(Ask<'f>, [Shared; 2])> = Vec::new();
    for l in lone.iter().filter(|l| !paired.contains(&l.faces)) {
        let at = l.at.iter().map(|&p| (None, Some(p)));
        let add = |sums: &mut [Shared; 2]| {
            if let Some(s) = sums.get_mut(usize::from(!l.of_a)) {
                s.area += l.area;
            }
        };
        if let Some((ask, sums)) = asks.iter_mut().find(|(a, _)| a.faces == l.faces) {
            ask.at.extend(at);
            add(sums);
            continue;
        }
        let mut sums = [Shared::default(), Shared::default()];
        add(&mut sums);
        let ask = Ask {
            faces: l.faces,
            same: None,
            film: 0.0,
            at: at.collect(),
            area: Area::Bound(Shared::default()),
        };
        asks.push((ask, sums));
    }
    asks.into_iter()
        .map(|(mut ask, [a, b])| {
            ask.area = Area::Bound(Shared {
                area: a.area.max(b.area),
                corners: Vec::new(),
                // Each side's area is of its own face.
                on_b: b.area > a.area,
            });
            ask
        })
        .collect()
}

/// One pair [`films`] asks: its faces, whether stage 4 found their normals with each other
/// (`None` for a lone pair: either), a read net's film, the points (in `a`'s uv, or in space)
/// and where its area comes from.
struct Ask<'f> {
    faces: [FaceId; 2],
    same: Option<bool>,
    film: f64,
    at: Vec<(Option<Point2>, Option<Point3>)>,
    area: Area<'f>,
}

/// Where an [`Ask`]'s area comes from.
enum Area<'f> {
    /// A coincident pair's shared polygons ([`shared_by`]).
    Shared(&'f Coincidence),
    /// A bound already found.
    Bound(Shared),
}

/// Where a pair is asked, in `a`'s uv: each shared polygon's corners and centroid, and each
/// point of a region given by points.
fn asked(c: &Coincidence) -> Vec<Point2> {
    let mut at = Vec::new();
    for r in &c.shared {
        match r {
            SharedRegion::Polygon(o) => {
                at.extend(scx_ssi::analytic::centroid(&o.on_a));
                at.extend(o.on_a.iter().copied());
            }
            SharedRegion::InBothFaces(points) => at.extend(points.iter().map(|[a, _]| *a)),
        }
    }
    at
}

/// `b`'s surface's offset from `a`'s near `p`, along `a`'s normal at its foot there, and
/// whether `b`'s normal at its foot is with `a`'s. `uv` is `p`'s on `a`'s surface where `p`
/// lies on it (else `a`'s foot is taken). A plane's foot is read exactly (a projection);
/// any other surface's through its foot. `None` where a normal is not defined (a cone's
/// apex).
fn offset(
    face_a: Face<'_>,
    face_b: Face<'_>,
    uv: Option<Point2>,
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(f64, bool)>, BooleanError> {
    let foot = |face: Face<'_>,
                side: Side,
                budget: &mut Budget|
     -> Result<Option<(Point3, Vec3)>, BooleanError> {
        if let Surface::Plane(pl) = face.surface() {
            let n = pl.frame().z().as_vec();
            return Ok(Some((p - n * (p - pl.frame().origin()).dot(n), n)));
        }
        let (uv, at) = if let (Side::A, Some(uv)) = (side, uv) {
            (uv, p)
        } else {
            let (uv, at, _) = surface_foot(face, side, p, budget, stop)?;
            (uv, at)
        };
        Ok(face
            .surface()
            .normal(uv, [Approach::Above; 2])
            .map(|n| (at, n.as_vec())))
    };
    let (Some((at_a, na)), Some((at_b, nb))) = (
        foot(face_a, Side::A, budget)?,
        foot(face_b, Side::B, budget)?,
    ) else {
        return Ok(None);
    };
    Ok(Some(((at_b - at_a).dot(na), na.dot(nb) > 0.0)))
}

/// An upper bound on the area of what the pair shares, on `a`'s surface: each polygon's
/// area in uv (the shoelace sum, rounded up) times the largest area element `|S_u x S_v|`
/// over its uv box ([`Surface::normal_over`], certified). A region given by points, or a
/// polygon whose area element cannot be enclosed, counts the whole of `a`'s face over its uv
/// box the same way; failing that the result is infinite (no bound is claimed).
///
/// perf: on a cone, a ball, a torus or a net [`CELLS`]`^2` normal enclosures for each polygon, and for
/// each whole face counted that is no plane.
///
/// With it the pieces' corners, for what the walls beside it add across the
/// film's thickness ([`film_volume`]).
fn shared_by(c: &Coincidence, face_a: Face<'_>) -> Shared {
    let surface = face_a.surface();
    let whole = || {
        let b = face_a.uv_cover();
        Shared {
            area: b.map_or(f64::INFINITY, |b| area_over_cells(surface, b)),
            ..Shared::default()
        }
    };
    let mut total = Shared::default();
    for r in &c.shared {
        let SharedRegion::Polygon(o) = r else {
            return whole();
        };
        let Some((b, e)) =
            Extent2d::hull(o.on_a.iter().copied()).and_then(|b| Some((b, element(surface, b)?)))
        else {
            return whole();
        };
        let area = e * shoelace(&o.on_a);
        // Where the area element varies its largest over a whole turn says far too much (PF7597): the
        // cells of the box round the polygon, where they say less.
        total.area += match surface {
            Surface::Plane(_) | Surface::Cylinder(_) => area,
            _ => area.min(area_over_cells(surface, b)),
        };
        total.corners.extend(o.on_a.iter().copied());
    }
    total.area *= 1.0 + gamma(4);
    total
}

/// An upper bound on the area of `surface` over the uv box `b`: the box's area times the
/// largest area element over it ([`Surface::normal_over`], certified); infinite where that
/// cannot be enclosed (no bound is claimed).
pub(crate) fn area_over(surface: &Surface, b: Extent2d) -> f64 {
    element(surface, b).map_or(f64::INFINITY, |e| {
        e * b.x_interval().length() * b.y_interval().length() * (1.0 + gamma(4))
    })
}

/// The cells a side of the uv box is cut into by [`area_over_cells`]: a bound on the work
/// (`CELLS^2` normal enclosures), not a tolerance; the sum is a proved upper bound for any
/// count.
const CELLS: usize = 16;

/// An upper bound on the area of `surface` over the uv box `b`, tighter than [`area_over`]:
/// the box cut into [`CELLS`] by [`CELLS`] cells, each bounded by [`area_over`], the sum
/// rounded up; never more than [`area_over`] of the whole box. One enclosure of the area
/// element over a whole face's box takes the element's largest value anywhere on it, and
/// the interval arithmetic widens it further where the surface is turned away from the axes
/// (rod-review-5 (d): a round thread's wall, `43.5` mm^2, bounded `420.9` in the plain frame
/// and `1213` turned; PF3409). Infinite where an element cannot be enclosed.
///
/// perf: `CELLS^2` normal enclosures of the surface, besides the whole box's one; a plane
/// takes the whole box's one alone (its area element is the same everywhere, so the cells
/// add nothing; PF3679, about 3.6M instructions a record on a box's faces).
pub(crate) fn area_over_cells(surface: &Surface, b: Extent2d) -> f64 {
    let whole = area_over(surface, b);
    if matches!(surface, Surface::Plane(_)) {
        return whole;
    }
    let (x, y) = (b.x_interval(), b.y_interval());
    // The cells share their computed sides, so they cover the box whatever the rounding.
    #[expect(clippy::cast_precision_loss, reason = "a small count")]
    let at = |e: Extent1d, i: usize| {
        if i == CELLS {
            e.max()
        } else {
            e.min() + e.length() * (i as f64) / (CELLS as f64)
        }
    };
    let mut total = 0.0;
    for i in 0..CELLS {
        for j in 0..CELLS {
            let Some(cell) = Extent2d::from_corners(
                Point2::new(at(x, i), at(y, j)),
                Point2::new(at(x, i + 1), at(y, j + 1)),
            ) else {
                return whole;
            };
            total += area_over(surface, cell);
        }
    }
    (total * (1.0 + gamma(CELLS * CELLS))).min(whole)
}

/// The largest area element `|S_u x S_v|` of `surface` over the uv box `b`, rounded up.
fn element(surface: &Surface, b: Extent2d) -> Option<f64> {
    surface.normal_over(b).map(|n| {
        let (x, y, z) = (n.x.mag(), n.y.mag(), n.z.mag());
        (x * x + y * y + z * z).sqrt() * (1.0 + gamma(8))
    })
}

/// The area of the polygon `poly`, its sign dropped, rounded up: the shoelace sum about its
/// first corner, with every term's rounding added.
fn shoelace(poly: &[Point2]) -> f64 {
    let (n, Some(&o)) = (poly.len(), poly.first()) else {
        return 0.0;
    };
    let (mut twice, mut size) = (0.0_f64, 0.0_f64);
    for i in 0..n {
        let (Some(p), Some(q)) = (poly.get(i), poly.get((i + 1) % n)) else {
            continue;
        };
        let t = (p.x - o.x) * (q.y - o.y) - (q.x - o.x) * (p.y - o.y);
        twice += t;
        size += t.abs();
    }
    0.5 * (twice.abs() + gamma(n + 4) * size)
}

/// Which copy of a strip ([`crate::classify::Classes::strips`]) stands for it, and what the
/// result leaves out there (PF3958).
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct StripCopy {
    /// `a`'s piece, then `b`'s.
    pub(crate) pieces: [FaceId; 2],
    /// `a`'s face, then `b`'s.
    pub(crate) faces: [FaceId; 2],
    /// Whether `b`'s piece stands for the strip (else `a`'s, as for any coincident pair).
    pub(crate) b_stands: bool,
    /// Whether `b`'s normal is with `a`'s there: `b`'s piece standing takes `a`'s piece's
    /// cells ([`Labels::sides`]) as they are, else turned.
    pub(crate) with: bool,
    /// How the lump between the two pieces goes: left out where solid ([`Removal::Opened`]),
    /// filled where void ([`Removal::Closed`]); `None` where the standing copy bounds it as
    /// it is, so nothing goes.
    /// Two planes crossing inside the strip have a lump on either side of the crossing, one of
    /// `b` over `a` and one of `a` over `b`, each with its own answer (PF9846).
    pub(crate) how: [Option<Removal>; 2],
    /// An upper bound on the lump's area, in mm², on `a`'s face or on `b`'s, the other 0 (the
    /// smaller piece's over its uv box, [`area_over`]).
    pub(crate) areas: [f64; 2],
    /// The most its sides stand apart, in mm ([`crate::classify::Classes::strip_gaps`]).
    pub(crate) gap: f64,
}

/// A strip of two places a part of which stands the other way round than its pieces are classified by
/// ([`crate::classify::Apart::contrary`]), and what the exact solid has between the planes there.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct ContraryPart {
    /// `a`'s piece, then `b`'s.
    pieces: [FaceId; 2],
    /// `a`'s face, then `b`'s.
    pub(crate) faces: [FaceId; 2],
    /// As [`StripCopy::areas`].
    pub(crate) areas: [f64; 2],
    /// Whether the cells past `a`'s plane, between the two and past `b`'s plane are solid.
    solid: [bool; 3],
    /// Whether `a`'s plane is the farther out of the materials there.
    a_out: bool,
}

impl ContraryPart {
    /// The piece named for the lump the result loses there and how it goes, `kept` whether a piece is in
    /// the result; `None` where the result is right.
    ///
    /// The result has there what lies past the plane of the piece it does not have: with one piece
    /// kept, the cell past the other's plane; with none, the cells either side, which are of one kind.
    /// Two kept are one place ([`crate::build::kept_apart`]).
    pub(crate) fn lost(&self, kept: impl Fn(FaceId) -> bool) -> Option<(FaceId, Removal)> {
        let [past_a, between, past_b] = self.solid;
        let [pa, pb] = self.pieces;
        let (has, goes) = match self.pieces.map(kept) {
            [true, false] => (past_b, pb),
            [false, true] => (past_a, pa),
            [false, false] if past_a == past_b => (past_a, if self.a_out { pa } else { pb }),
            _ => return None,
        };
        match (has, between) {
            (false, true) => Some((goes, Removal::Opened)),
            (true, false) => Some((goes, Removal::Closed)),
            _ => None,
        }
    }
}

/// The [`ContraryPart`] of each strip of two places that has one, read before the selection removes a
/// piece.
///
/// # Errors
///
/// A defect where a face or a piece is missing; those of the labels.
pub(crate) fn contrary_parts(
    ops: Operands<'_>,
    draft: &scx_brep::Draft,
    cls: &Classes,
    rule: &Rule<'_>,
    labels: Labels<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<ContraryPart>, BooleanError> {
    let defect = || BooleanError::Defect(BooleanDefect::Build);
    let mut out = Vec::new();
    for apart in &cls.apart {
        crate::classify::step(budget, stop)?;
        let Some(Contrary { gap, a_out }) = apart.contrary else {
            continue;
        };
        let pieces = apart.pieces;
        // made one place by `kept_apart`, which says so of each that has such a part: the list of
        // strips itself is long, and is not walked for every pair
        if cls.crossed.contains(&pieces) {
            continue;
        }
        let [Some(&(Side::A, fa)), Some(&(Side::B, fb))] = pieces.map(|p| cls.owner.get(&p)) else {
            return Err(defect());
        };
        let [Some(piece_a), Some(piece_b)] = pieces.map(|p| draft.face(p)) else {
            return Err(defect());
        };
        let backs = [material_back(ops.a, fa)?, material_back(ops.b, fb)?];
        // `b`'s plane along `a`'s normal, which runs out of the materials where they are behind it
        let s = if a_out == backs[0] { -gap } else { gap };
        let cells = labels.face_cells(ops.a, fa)?;
        let [below, between, above] =
            slab(labels, cells, backs[1], s, backs[0] == backs[1]).map(|m| (rule.solid)(m));
        out.push(ContraryPart {
            pieces,
            faces: [fa, fb],
            areas: smaller_area([piece_a, piece_b]),
            solid: if s > 0.0 {
                [below, between, above]
            } else {
                [above, between, below]
            },
            a_out,
        });
    }
    Ok(out)
}

/// The area of the smaller of a strip's two pieces, over its uv box, on `a`'s face or on `b`'s.
fn smaller_area(pieces: [crate::film::Piece<'_>; 2]) -> [f64; 2] {
    crate::footprint::smaller(pieces.map(|f| {
        f.uv_cover()
            .map_or(f64::INFINITY, |b| area_over(f.surface(), b))
    }))
}

/// The copy of each strip of `strips` that stands for it under `rule`, where the cells either
/// side of the strip differ in kind (where they do not, the strip bounds nothing and both
/// copies go, as before), and how the lump between the copies goes.
///
/// A strip is two pieces of walls crossing at a small angle, bounded by the same edges (the
/// crossing and an edge lying within coincidence of the other wall), within coincidence of
/// each other all over, so between them is a lump thinner than the resolution, on one side of
/// the crossing. Read as one place, one copy stands for both, whichever operand comes first:
/// the copy whose face goes on past the strip in the result (another of its pieces kept), so
/// no face of the result is a notch or crease under the resolution. Where the standing copy
/// is not the lump's own bound, the lump goes (the 12-12 sub-resolution rule): a solid lump
/// left out ([`Removal::Opened`]: a rod's bump over a block's top, united, the top going on),
/// a void one filled ([`Removal::Closed`]: that bump, intersected, the rod's face going on and
/// left where it stands, as a dent's is, PF3875). Where both faces go on or neither does,
/// `a`'s copy stands, as before. Before PF3958 `a`'s copy always stood: the union dropped the
/// bump unnamed where the block came first, and the intersection filled it unnamed where the
/// rod did and cut it where the block did.
///
/// Read at one point inside `a`'s piece (its draft face's inner point): the strip lies on one
/// side of the crossing that bounds it, so `b`'s surface stands on one side of `a`'s across
/// the piece. Two planes may cross inside the strip instead (two blocks hinged at an edge,
/// #640): their corners told ([`Classes::crossed`]), and both sides are read. An
/// offset there within the feet's rounding, where they do not, is one place: `a`'s copy stands
/// and nothing is left out.
///
/// Its work is nothing where no strip bounds a solid; else one foot on `b`'s face per strip
/// and a reading of the cells of the two faces' other pieces.
///
/// # Errors
///
/// The feet's errors.
#[expect(clippy::too_many_arguments, reason = "the build's read-only context")]
pub(crate) fn strip_copies(
    ops: Operands<'_>,
    draft: &scx_brep::Draft,
    Classes {
        strips,
        strip_gaps: gaps,
        crossed,
        owner,
        class,
        ..
    }: &Classes,
    pieces: &std::collections::BTreeMap<(Side, FaceId), Vec<FaceId>>,
    rule: &Rule<'_>,
    labels: Labels<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<StripCopy>, BooleanError> {
    let mut out = Vec::new();
    let in_strip: std::collections::BTreeSet<FaceId> = strips.iter().flatten().copied().collect();
    for &[pa, pb] in strips {
        stop.check()?;
        let defect = || BooleanError::Defect(BooleanDefect::Build);
        let (Some(&(Side::A, fa)), Some(&(Side::B, fb))) = (owner.get(&pa), owner.get(&pb)) else {
            return Err(defect());
        };
        let (face_a, face_b) = (
            ops.a.face(fa).ok_or_else(defect)?,
            ops.b.face(fb).ok_or_else(defect)?,
        );
        let (Some(piece_a), Some(piece_b)) = (draft.face(pa), draft.face(pb)) else {
            return Err(defect());
        };
        let Some(uv) = piece_a.inner_uv() else {
            continue;
        };
        let p = face_a.surface().point(uv);
        let Some((s, toward)) = offset(face_a, face_b, Some(uv), p, budget, stop)? else {
            continue;
        };
        let crosses = crossed.contains(&[pa, pb]);
        if !crosses && s.abs() <= feet_rounding([face_a, face_b], p) {
            continue;
        }
        let gap = *gaps.get(&[pa, pb]).ok_or_else(defect)?;
        // The point may lie on the crossing itself: either side of it is as good.
        let s = if crosses { gap } else { s };
        let cells = labels.face_cells(ops.a, fa)?;
        let b_back = material_back(ops.b, fb)?;
        let [below, _, above] = slab(labels, cells, b_back, s, toward);
        let solid = |m| (rule.solid)(m);
        if solid(below) == solid(above) {
            continue;
        }
        // The copy whose face goes on past the strip in the result stands: the other face's
        // other pieces all go, so its copy would be a face of its own, a notch or crease
        // under the resolution. Where both or neither go on, `a`'s, as before.
        let goes_on = |side: Side, face: FaceId, piece: FaceId| -> Result<bool, BooleanError> {
            let back = material_back(ops.of(side), face)?;
            for &q in pieces.get(&(side, face)).into_iter().flatten() {
                if q == piece || in_strip.contains(&q) {
                    continue;
                }
                let Some(&c) = class.get(&q) else {
                    continue;
                };
                if matches!(c, Class::On { .. }) {
                    continue;
                }
                if labels
                    .sides(ops, side, face, c, back)?
                    .is_some_and(|sides| pick(rule, sides, back).is_some())
                {
                    return Ok(true);
                }
            }
            Ok(false)
        };
        let a_stands = !goes_on(Side::B, fb, pb)? || goes_on(Side::A, fa, pa)?;
        // `a`'s surface at 0, `b`'s at `s`: the lower is `a`'s where `s > 0`. The cell
        // beside the standing copy, away from the lump, is of the lump's kind where the
        // standing copy is not the lump's true bound: the lump goes, left out where solid,
        // filled where void.
        let lump = |s: f64| {
            let [below, between, above] = slab(labels, cells, b_back, s, toward);
            let beside = if a_stands == (s > 0.0) { below } else { above };
            match (solid(beside) == solid(between), solid(between)) {
                (false, _) => None,
                (true, true) => Some(Removal::Opened),
                (true, false) => Some(Removal::Closed),
            }
        };
        let how = if crosses {
            [lump(s), lump(-s)]
        } else {
            [lump(s), None]
        };
        let areas = smaller_area([piece_a, piece_b]);
        out.push(StripCopy {
            pieces: [pa, pb],
            faces: [fa, fb],
            b_stands: !a_stands,
            with: toward,
            how,
            areas,
            gap,
        });
    }
    Ok(out)
}

/// A lens at a touch point or along a tangent line of stage 4 whose cells the selection
/// leaves out (PF2819; the 12-10 sub-resolution ruling (a), (d)).
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Lens {
    /// `a`'s face, then `b`'s.
    pub(crate) faces: [FaceId; 2],
    /// The contact's feet in each face's uv, `a`'s then `b`'s: where the result's pieces
    /// that bounded the lens are found.
    pub(crate) uv: [Point2; 2],
    /// How the result leaves it out.
    pub(crate) how: Removal,
    /// An upper bound on its area, in mm², on one of the faces (infinite where no bound is
    /// claimed), and the most its sides stand apart, in mm. `None` for a pair neither
    /// [`closest_cap`] nor [`line_bound`] reads: named on its faces, but no record claims a
    /// figure for it, and the result owes one ([`scx_num::cert::Owed::LensBound`], PF6251).
    pub(crate) bound: Option<(f64, f64)>,
    /// The contact a union's neck is collapsed into ([`Removal::Collapsed`]), where it is
    /// straight: the section or lying piece it was read on, end to end, which the record keeps
    /// with the result's edges along it ([`scx_brep::Brep::removed_on`]).
    pub(crate) line: Option<LinePiece>,
    /// The contacts it stands for: the one it was read on and, where `bound` holds the lens all
    /// along its line, the pair's other pieces of that line ([`seats_on`]); for a crescent, the
    /// pieces within its stretch. None for a point's.
    pub(crate) seats: Vec<Seat>,
}

/// Whether the walls `faces` lose at `seats` are all recorded: each contact is one of the wall's
/// own lenses' ([`Lens::seats`]), with a proved figure: a lens that owes its figure
/// ([`Lens::bound`] `None`) records no area, so the wall's own record stands. How many lenses the
/// pair has says nothing of it: two may stand for one contact, or one for a point, and another
/// contact have none (PF6507).
pub(crate) fn walls_recorded(
    found: &[(Lens, Vec<FaceId>)],
    faces: [FaceId; 2],
    seats: &[Seat],
) -> bool {
    let own = found
        .iter()
        .map(|(l, _)| l)
        .filter(|l| l.faces == faces && l.how == Removal::Opened)
        .filter(|l| l.bound.is_some_and(|(area, _)| area.is_finite()));
    seats
        .iter()
        .all(|s| own.clone().any(|l| l.seats.contains(s)))
}

/// Whether `a` and `b` are a plane and a torus, either way round.
fn plane_torus(a: &Surface, b: &Surface) -> bool {
    matches!(
        (a, b),
        (Surface::Plane(_), Surface::Torus(_)) | (Surface::Torus(_), Surface::Plane(_))
    )
}

/// Whether `a` and `b` are two cylinders, whatever their axes, or a cylinder or a cone and a
/// plane: the pairs that touch along a rod's line, or along the generator of a cone lying on
/// its side (PF6507).
fn rods(a: &Surface, b: &Surface) -> bool {
    use Surface::{Cone, Cylinder, Plane};
    matches!(
        (a, b),
        (Cylinder(_), Cylinder(_) | Plane(_))
            | (Cone(_), Plane(_))
            | (Plane(_), Cylinder(_) | Cone(_))
    )
}

/// Whether one of `a` and `b` is a torus and the other a surface that can touch it round a
/// ring: the pairs that touch along a circle whatever their depth under the zone (a ball in a
/// bore or a cone is read as crossing it, PF3112).
pub(crate) fn ringed(a: &Surface, b: &Surface) -> bool {
    use Surface::{Cone, Cylinder, Plane, Sphere, Torus};
    matches!(
        (a, b),
        (
            Torus(_),
            Plane(_) | Cylinder(_) | Cone(_) | Sphere(_) | Torus(_)
        ) | (Plane(_) | Cylinder(_) | Cone(_) | Sphere(_), Torus(_))
    )
}

/// Whether `a` and `b` are cylinders whose axes are not parallel.
pub(crate) fn leaning(a: &Surface, b: &Surface) -> bool {
    match (a, b) {
        (Surface::Cylinder(ca), Surface::Cylinder(cb)) => {
            ca.frame()
                .z()
                .as_vec()
                .cross(cb.frame().z().as_vec())
                .length()
                > 0.0
        }
        _ => false,
    }
}

/// A lens's line: a tangent section's curve over its piece, a seam's that stands for one, or
/// a stretch of the generator beside a crescent.
struct Along<'a> {
    curve: &'a Curve,
    t: Extent1d,
    /// The crescent's widest chord, for such a stretch ([`crate::crescent`]).
    crescent: Option<f64>,
    /// The contacts read along it: one, but for a crescent's stretch.
    seats: Vec<Seat>,
}

type SeamLine<'a> = ([FaceId; 2], &'a Curve, Extent1d, usize);

/// The seams lying on the other operand's face where a rod touches another or a plane along that
/// seam (PF4035 lean-lens-fix-2): the closed form's touch line runs on the seam, stage 4 reads
/// it along the edge and keeps no section, so the lens it stands for would go unnamed. Each is
/// `a`'s face then `b`'s, the seam's curve, its piece's parameters and place in
/// [`FaceFace::lying`]. Where a tangent section
/// of the pair is kept the lens is read from that, and where the pair crosses (acid-4's rods
/// sunk by the zone itself, PF6251) there is no touch: the seam lies within reach of the other
/// wall inside a lens the sections build.
///
/// perf: one pass over the lying pieces, reading edges only for such a pair with no
/// section.
fn seam_lines<'a>(ops: Operands<'a>, ff: &FaceFace) -> Vec<SeamLine<'a>> {
    let mut out: Vec<SeamLine<'a>> = Vec::new();
    for (i, l) in ff.lying.iter().enumerate() {
        let Some(ed) = ops.of(l.side).edge(l.edge) else {
            continue;
        };
        let mut fins = ed.fins().map(|f| f.face);
        let (Some(own), Some(again)) = (fins.next(), fins.next()) else {
            continue;
        };
        if own != again || fins.next().is_some() {
            continue;
        }
        let faces = match l.side {
            Side::A => [own, l.face],
            Side::B => [l.face, own],
        };
        if ff.sections.iter().any(|s| s.faces == faces) || out.iter().any(|x| x.0 == faces) {
            continue;
        }
        let (Some(fa), Some(fb)) = (ops.a.face(faces[0]), ops.b.face(faces[1])) else {
            continue;
        };
        // PF6251: parallel ones too (acid-4's rods touch on the first one's seam), except a
        // coincident pair, whose film is read whole ([`films`]).
        // PF6507: and a torus's seam round a wall about its axis (a ring in its bore).
        let ring = ringed(fa.surface(), fb.surface())
            && matches!(
                ed.shape(),
                EdgeShape::Curve {
                    curve: Curve::Circle(_),
                    ..
                }
            );
        if !(ring || rods(fa.surface(), fb.surface()))
            || ff.coincident.iter().any(|c| c.faces == faces)
        {
            continue;
        }
        if let EdgeShape::Curve { curve, .. } = ed.shape() {
            out.push((faces, curve, l.t, i));
        }
    }
    out
}

/// Every touch point and tangent section of `ff` where the exact surfaces cross, leaving a
/// lens between them thinner than the resolution, and the selection under `rule` leaves
/// the lens out: a solid between two voids ([`Removal::Opened`]), or a void between two
/// solids ([`Removal::Closed`]). Stage 4 reads each contact as the surfaces touching and
/// keeps each face on its own surface, so the lens is not in the result. A union's lens
/// along a tangent section, in both operands with each solid beside it, is the neck that
/// joined them, collapsed into the line the two solids meet along ([`Removal::Collapsed`],
/// PF6251). A lens whose
/// cells beside it differ in kind is not left out: a face moves across it, within the
/// resolution, as a film's does ([`films`]). Surfaces that stand apart at the contact leave
/// no lens: the gap or wall between them is thicker away from it, and stays.
///
/// Along `a`'s normal at the contact `b`'s surface stands at `s` (the feet's offset, as
/// [`crate::guard`] reads it) and, to second order, at `s + x^T K x / 2` a tangent step
/// `x` away, `K` the relative normal curvature (`b`'s, about `a`'s normal, less `a`'s). The
/// surfaces cross around the contact where `K` bends against `s` in every direction across
/// it: at a touch both of `K`'s principal values, at a tangent section the value square to
/// the line. The lens's footprint then is the ellipse `x^T K x <= 2 |s|`, area
/// `2 pi |s| / sqrt(k1 k2)`, or along a section a band. The
/// recorded area is a proved bound: at a touch for planes, spheres and cylinders
/// ([`closest_cap`]), along a line or round a ring for the pairs [`line_bound`] reads. Elsewhere
/// the second-order model says only that there is a lens: it is named, and its figure owed.
///
/// Its work is nothing for a contact whose lens would not be left out either way; else
/// two feet, and three normal curvatures per surface where the offset
/// passes the feet's rounding and gives a kind.
///
/// # Errors
///
/// The feet's errors.
pub(crate) fn lenses(
    ops: Operands<'_>,
    ff: &FaceFace,
    rule: &Rule<'_>,
    labels: Labels<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Lens>, BooleanError> {
    let touches = ff
        .touches
        .iter()
        .map(|t| (t.faces, t.at))
        .chain(ff.clipped.iter().copied())
        .map(|(faces, at)| (faces, at, None));
    let tangent: Vec<(usize, &Section)> = ff
        .sections
        .iter()
        .enumerate()
        .filter(|(_, s)| s.contact == scx_ssi::analytic::Contact::Tangent)
        .collect();
    // PF3410, PF3990: a cone and a cylinder read as one touch along their shared generator, the
    // rest of their section past the tolerance beside it: the crescent between them is the lens
    // ([`crescent_lens`]), once for each stretch of the generator they touch along, whether
    // stage 4 kept a section there or a seam of either lies on it ([`crate::crescent::spans`]).
    let crescents = crate::crescent::spans(ops, ff);
    let beside_crescent = |s: &Section| {
        crescents.iter().any(|c| c.faces == s.faces)
            && ff.crescents.get(&s.faces).is_some_and(|(line, reach)| {
                crate::crescent::along(line, &s.curve, s.t, *reach).is_some()
            })
    };
    let mut stretches: Vec<([FaceId; 2], Curve, Extent1d, f64)> = Vec::new();
    for c in &crescents {
        let line = scx_curve::Line::new(c.line.apex, c.line.d)
            .map_err(|_| BooleanError::Defect(BooleanDefect::Build))?;
        for &t in &c.runs {
            stretches.push((c.faces, Curve::Line(line), t, c.line.wide.mm()));
        }
    }
    let stretched = stretches.iter().map(|(faces, curve, t, chord)| {
        (
            *faces,
            curve.point(t.mid()),
            Some(Along {
                curve,
                t: *t,
                crescent: Some(*chord),
                seats: crate::crescent::seats(ops, ff, *faces, *t),
            }),
        )
    });
    let tangents = tangent
        .iter()
        .filter(|(_, s)| !beside_crescent(s))
        .map(|&(i, s)| {
            (
                s.faces,
                s.curve.point(s.t.mid()),
                Some(Along {
                    curve: &s.curve,
                    t: s.t,
                    crescent: None,
                    seats: vec![Seat::Section(i)],
                }),
            )
        });
    let lying = seam_lines(ops, ff);
    let seams = lying.iter().map(|(faces, curve, t, i)| {
        (
            *faces,
            curve.point(t.mid()),
            Some(Along {
                curve,
                t: *t,
                crescent: None,
                seats: vec![Seat::Lying(*i)],
            }),
        )
    });
    let mut out = Vec::new();
    for (faces, at, along) in touches.chain(tangents).chain(seams).chain(stretched) {
        stop.check()?;
        let [fa, fb] = faces;
        let defect = || BooleanError::Defect(BooleanDefect::Build);
        let (face_a, face_b) = (
            ops.a.face(fa).ok_or_else(defect)?,
            ops.b.face(fb).ok_or_else(defect)?,
        );
        if face_a.surface() == face_b.surface() {
            continue;
        }
        let cells = labels.face_cells(ops.a, fa)?;
        let b_back = material_back(ops.b, fb)?;
        // PF5039: the closed form of a ring and a rod says that there is a lens at its touches, also
        // where the walls bend alike along the rod and the second order says nothing.
        let known = along.is_none() && ff.ring_rod.contains(&faces);
        // PF4035 (the 12-14 ruling on sub-resolution lenses by operation): two leaning
        // cylinders read as one touch line leave their lens a dent where the selection keeps
        // one side of it and not the other (a subtraction): the void it would make is filled,
        // named and recorded as a film's dent is (PF3875).
        // PF6251: so do two parallel ones, and a rod and a plane, one behaviour for them all
        // (the acid rods sunk under the zone, subtracted: the operand kept whole, its groove
        // unmade, named and recorded as the 12-14 PF4056 ruling has a subtraction's lens).
        // PF3553: so do a plane and a torus's outer half read as one touch by the depth rule
        // (`scx_ssi`'s torus section), at the touch or clipped off the plane face.
        // PF6507: and along a ring the torus touches round.
        // PF5039: and a ring torus and a rod, exact or nets, that their closed form found in each other.
        let dents = if along.is_some() {
            rods(face_a.surface(), face_b.surface()) || ringed(face_a.surface(), face_b.surface())
        } else {
            plane_torus(face_a.surface(), face_b.surface()) || known
        };
        // PF6251: a union's tangent line where the walls cross under the zone stands for the
        // neck between the two solids (the lens, in both operands, with each solid beside
        // it): the result meets along the line (an edge of four fins, PF3356), the neck
        // collapsed into it, named and recorded as a tangent point's dip lens is
        // ([`crate::faceface`]'s `dips`, [`Removal::Collapsed`]). A pair whose mouth closes
        // the crevice instead ([`FaceFace::opened`], PF2957) is one solid: no neck is lost.
        let neck = along.is_some() && !ff.opened.contains(&faces);
        let how = |s: f64, toward: bool| {
            let [below, between, above] = slab(labels, cells, b_back, s, toward);
            let solid = |m| (rule.solid)(m);
            let joins = between == Membership::BOTH
                && below != Membership::BOTH
                && above != Membership::BOTH;
            match (solid(below), solid(between), solid(above)) {
                (false, true, false) => Some(Removal::Opened),
                (true, false, true) => Some(Removal::Closed),
                (true, false, false) | (false, false, true) if dents => Some(Removal::Closed),
                (true, true, true) if neck && joins => Some(Removal::Collapsed),
                _ => None,
            }
        };
        if [(1.0, true), (1.0, false), (-1.0, true), (-1.0, false)]
            .into_iter()
            .all(|(s, t)| how(s, t).is_none())
        {
            continue;
        }
        // Planes, spheres and cylinders say by closed forms at the contact, with no foot,
        // whether their surfaces could cross around it the way that leaves a lens out (a
        // union of balls standing apart cannot): the feet are taken only where they could.
        let across = along.as_ref().and_then(|l| {
            l.curve
                .tangent_dir(l.t.mid(), Approach::Above)
                .map(scx_num::math::UnitVec3::as_vec)
        });
        if along.is_some() && across.is_none() {
            continue;
        }
        if let Some(sec) = &along
            && let Some(chord) = sec.crescent
        {
            if let Some((uv, how, area)) =
                crescent_lens([face_a, face_b], sec, chord, ops, &how, budget, stop)?
            {
                out.push(Lens {
                    faces,
                    uv,
                    how,
                    // The crescent was read as one touch: within the pair's coincidence.
                    bound: Some((area, ops.coincidence(face_a.accuracy(), face_b.accuracy()))),
                    line: None,
                    seats: sec.seats.clone(),
                });
            }
            continue;
        }
        if !known && !may_lens(face_a.surface(), face_b.surface(), at, across, &how) {
            continue;
        }
        // perf: two feet per contact and six normal curvatures, only where the selection would
        // leave a lens out one way or the other and the closed forms do not rule a lens out
        // (PF2819).
        let Some(read) = read_at(face_a, face_b, at, budget, stop)? else {
            continue;
        };
        // PF7624: along a line the walls may stand clear at its middle and overlap at one end.
        // The bounds hold the lens all along the line; only its depth is read at that end.
        let s = match &along {
            Some(sec)
                if rods(face_a.surface(), face_b.surface())
                    && !ff.dips.iter().any(|d| d.faces == faces) =>
            {
                overlap_at_ends([face_a, face_b], sec, &read, budget, stop)?.unwrap_or(read.s)
            }
            _ => read.s,
        };
        let rounding = feet_rounding([face_a, face_b], at);
        if s.abs() <= rounding {
            continue;
        }
        let Some(how) = how(s, read.na.dot(read.nb) > 0.0) else {
            continue;
        };
        // A neck within what the operands' own records leave open there is not known to be there:
        // an exact contact, nothing removed (as a corner's sliver, PF3444). Only the records near
        // the contact: a rod's wall holds, along the line it already meets another rod by, that
        // neck's depth, which says nothing of its far side (three rods in a row, PF6251).
        // They must be known to lie all along it ([`own_near`]).
        if how == Removal::Collapsed
            && let Some(l) = &along
        {
            let mut near = 0.0;
            if let Some(piece) = LinePiece::of(l.curve, l.t) {
                near += own_near(ops.a, face_a, &piece, budget, stop)?;
                near += own_near(ops.b, face_b, &piece, budget, stop)?;
            }
            if s.abs() <= rounding + near {
                continue;
            }
        }
        // `b`'s normal curvature about `a`'s normal, less `a`'s, along the tangent `d`.
        let sigma = if read.na.dot(read.nb) > 0.0 {
            1.0
        } else {
            -1.0
        };
        let bend = |face: Face<'_>, uv: Point2, d: Vec3| match face.surface() {
            Surface::Plane(_) => Some(0.0),
            // A sphere bends by `1 / r` in every direction, its poles included (where the
            // jet's partials are degenerate): against a normal pointing away from the
            // centre.
            Surface::Sphere(k) => {
                let r = k.radius().mm();
                let n = k.normal(uv).as_vec();
                Some(-n.dot(k.point(uv) - k.frame().origin()) / (r * r))
            }
            surface => surface
                .normal_curvature(uv, [Approach::Above; 2], d)
                .map(|b| b.along),
        };
        let rel = |d: Vec3| -> Option<f64> {
            Some(sigma * bend(face_b, read.uv[1], d)? - bend(face_a, read.uv[0], d)?)
        };
        // Walls that part along the line leave a lens only where they bend back towards each
        // other across it: a rod leaning off a face, clear of it to both ends, leaves none, and one
        // whose rim's dip is recorded at its point has it there (PF3522's rods).
        if let Some(sec) = &along {
            let Some(tangent) = sec.curve.tangent_dir(sec.t.mid(), Approach::Above) else {
                continue;
            };
            if rel(read.na.cross(tangent.as_vec())).is_some_and(|k| s * k >= 0.0) {
                continue;
            }
        }
        let bound = match &along {
            Some(sec) => line_bound([face_a, face_b], sec.curve, at, rounding),
            None if closed_cap(face_a.surface()) && closed_cap(face_b.surface()) => {
                let depth = s.abs() + rounding;
                let Some(cap) = closest_cap(face_a.surface(), face_b.surface(), depth) else {
                    continue;
                };
                Some(cap)
            }
            None => {
                let Some(t1) = square_to(read.na) else {
                    continue;
                };
                let t2 = read.na.cross(t1);
                let form = |face: Face<'_>, uv: Point2| -> Option<[f64; 3]> {
                    let (k11, k22) = (bend(face, uv, t1)?, bend(face, uv, t2)?);
                    let k33 = bend(face, uv, (t1 + t2) * core::f64::consts::FRAC_1_SQRT_2)?;
                    Some([k11, k33 - 0.5 * (k11 + k22), k22])
                };
                let (Some(own_a), Some(own_b)) =
                    (form(face_a, read.uv[0]), form(face_b, read.uv[1]))
                else {
                    continue;
                };
                // The gap's form, turned so that it is positive where the walls cross all round.
                let toward = -s.signum();
                let ([a11, a12, a22], [b11, b12, b22]) = (own_a, own_b);
                let gap =
                    [(a11, b11), (a12, b12), (a22, b22)].map(|(a, b)| toward * (sigma * b - a));
                // At such a touch the walls stand apart or in each other as the sum of their bends says.
                let [g11, _, g22] = gap;
                let crosses = if known {
                    g11 + g22 > 0.0
                } else {
                    crosses_round(gap, [own_a, own_b])
                };
                if !crosses {
                    continue;
                }
                None
            }
        };
        // The bounds along a line hold the lens past the piece it was read on.
        let mut seats = along.as_ref().map_or_else(Vec::new, |x| x.seats.clone());
        if let Some(x) = along.as_ref().filter(|_| bound.is_some()) {
            let within = ops.coincidence(face_a.accuracy(), face_b.accuracy());
            seats.extend(seats_on(ops, ff, faces, x.curve, within));
        }
        out.push(Lens {
            faces,
            uv: read.uv,
            how,
            bound,
            line: (along.as_ref())
                .filter(|_| how == Removal::Collapsed)
                .and_then(|x| LinePiece::of(x.curve, x.t)),
            seats,
        });
    }
    Ok(out)
}

/// `b`'s offset from `a` at the end of the straight contact `sec` where the walls overlap most,
/// where they stand clear of each other at its middle (`mid`, read there); `None` where they
/// overlap at the middle or at neither end. They bend away from each other across the line the same
/// way all along, as at the middle. A rod or a cone and a plane part along it by an offset that is
/// linear, so an overlap clear of the middle is greatest at an end. Two skew rods' offset need not
/// run one way: an end that overlaps shows that there is a lens, not how deep it is, and one that
/// lies between the three places read is not found here.
///
/// perf: two normal curvatures per lens along a line, and four feet where its middle is clear.
fn overlap_at_ends(
    [face_a, face_b]: [Face<'_>; 2],
    sec: &Along<'_>,
    mid: &Read,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<f64>, BooleanError> {
    let (Curve::Line(_), Some(tangent)) = (
        sec.curve,
        sec.curve.tangent_dir(sec.t.mid(), Approach::Above),
    ) else {
        return Ok(None);
    };
    let across = mid.na.cross(tangent.as_vec());
    let bend = |face: Face<'_>, uv: Point2| match face.surface() {
        Surface::Plane(_) => Some(0.0),
        surface => surface
            .normal_curvature(uv, [Approach::Above; 2], across)
            .map(|b| b.along),
    };
    let (Some(ka), Some(kb)) = (bend(face_a, mid.uv[0]), bend(face_b, mid.uv[1])) else {
        return Ok(None);
    };
    let k = if mid.na.dot(mid.nb) > 0.0 { kb } else { -kb } - ka;
    if mid.s * k < 0.0 {
        return Ok(None);
    }
    let mut most: Option<f64> = None;
    for t in [sec.t.min(), sec.t.max()] {
        let Some(end) = read_at(face_a, face_b, sec.curve.point(t), budget, stop)? else {
            continue;
        };
        if end.s * k < 0.0 && most.is_none_or(|s| end.s.abs() > s.abs()) {
            most = Some(end.s);
        }
    }
    Ok(most)
}

/// The pair's tangent sections and lying pieces that lie on `curve`, a line or a circle, all along
/// to `within`: pieces of the one contact line [`line_bound`]'s figure holds the whole lens of.
///
/// perf: a pass over the sections and the lying pieces per lens along a line.
fn seats_on(
    ops: Operands<'_>,
    ff: &FaceFace,
    faces: [FaceId; 2],
    curve: &Curve,
    within: f64,
) -> Vec<Seat> {
    seats_of(ops, ff, faces)
        .filter(|(_, c, t)| on_line(curve, c, *t, within))
        .map(|(s, _, _)| s)
        .collect()
}

/// The pair's tangent sections, and the pieces of either face's edges lying along the other, each
/// with its curve and its piece.
pub(crate) fn seats_of<'a>(
    ops: Operands<'a>,
    ff: &'a FaceFace,
    faces: [FaceId; 2],
) -> impl Iterator<Item = (Seat, &'a Curve, Extent1d)> {
    let sections = ff
        .sections
        .iter()
        .enumerate()
        .filter(move |(_, s)| s.faces == faces && s.contact == scx_ssi::analytic::Contact::Tangent)
        .map(|(i, s)| (Seat::Section(i), &s.curve, s.t));
    let lying = ff.lying.iter().enumerate().filter_map(move |(i, l)| {
        let ed = ops.of(l.side).edge(l.edge)?;
        let [mine, theirs] = match l.side {
            Side::A => faces,
            Side::B => [faces[1], faces[0]],
        };
        if l.face != theirs || !ed.fins().any(|f| f.face == mine) {
            return None;
        }
        match ed.shape() {
            EdgeShape::Curve { curve, .. } => Some((Seat::Lying(i), curve, l.t)),
            EdgeShape::Collapsed => None,
        }
    });
    sections.chain(lying)
}

/// Whether the piece `t` of `c` lies on `line` to `within`: both ends of a straight piece on a
/// line, as the distance to a line is convex; a circle's by its centre, radius and axis, which
/// move no point of it further than their sum. `false` for every other pair of kinds.
fn on_line(line: &Curve, c: &Curve, t: Extent1d, within: f64) -> bool {
    match (line, c) {
        (Curve::Line(l), Curve::Line(_)) => [t.min(), t.max()].iter().all(|&t| {
            let (w, d) = (c.point(t) - l.point(0.0), l.direction());
            w.cross(d).length() <= within * d.length()
        }),
        (Curve::Circle(p), Curve::Circle(q)) => {
            let ([m, n], [r, s]) = (
                [p, q].map(|k| k.frame().z().as_vec()),
                [p, q].map(|k| k.radius().mm()),
            );
            let turn = (m - n).length().min((m + n).length());
            let moved = p.frame().origin().distance(q.frame().origin());
            moved + (r - s).abs() + turn * s <= within
        }
        _ => false,
    }
}

/// How far the records of `body`'s `face` leave its wall open all along a straight contact, in
/// mm: the largest of those on a boundary edge, and of its pcurve there, that is a line and
/// lies within that record of the contact's two ends ([`Face::accuracy`] is the largest anywhere
/// on the boundary). The distance to a line's segment is convex along the contact, so what
/// holds at both ends holds between them. A curved edge may bow away between any points asked,
/// so none is taken; nor is an edge along a part of the contact, or one whose distance cannot
/// be read.
///
/// perf: up to two feet per straight boundary edge that records more than those before it, for
/// a neck only.
///
/// # Errors
///
/// [`BooleanError::Exhausted`] / [`BooleanError::Cancelled`].
fn own_near(
    body: &Brep,
    face: Face<'_>,
    contact: &LinePiece,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<f64, BooleanError> {
    let mut own = 0.0_f64;
    'uses: for u in face.uses() {
        let records = [u.edge().accuracy(), u.bound()];
        let most = records.into_iter().flatten().map(|r| r.acc.length().mm());
        let most = most.fold(0.0, f64::max);
        let line = matches!(
            u.edge().shape(),
            EdgeShape::Curve {
                curve: Curve::Line(_),
                ..
            }
        );
        if most <= own || !line {
            continue;
        }
        for p in contact.ends() {
            let far = scx_bodyq::edge_distance(body, u.edge().id(), p, budget, stop);
            if crate::filled::asked(far)?.is_none_or(|d| d.mm() > most) {
                continue 'uses;
            }
        }
        own = most;
    }
    Ok(own)
}

/// Whether [`closest_cap`] reads `s`: a plane, a sphere or a cylinder.
fn closed_cap(s: &Surface) -> bool {
    matches!(
        s,
        Surface::Plane(_) | Surface::Sphere(_) | Surface::Cylinder(_)
    )
}

/// PF6251: an upper bound on the area (mm², on one of the faces) and the depth (mm) of the
/// lens two walls, each a plane, a sphere or a cylinder, share about a touch point; `read` is
/// the depth read at the contact, which the bound's is no less than. `None` where the walls do
/// not cross all round (a rod across a wall it lies in, a plane along a rod).
///
/// Proof. The lens is read at its deepest, from the centres, the axes and the plane, so
/// nothing hangs on where the contact was handed in (stage 4's, within the coincidence of
/// both walls and so up to the root of depth times radius off the deepest place). There the
/// two normals are one line, the common perpendicular's, and over the plane square to it a
/// sphere's or a cylinder's sagitta is `sum c_n u^n k^(2n - 1)`, every `c_n` positive, `u` the
/// squared distance from the contact (from its line) and `k` its curvature. So the walls part
/// by at least the half of the relative form, `x^T K x / 2`: at once where they bend away from
/// each other, and with the closer-bent wall the ball inside the other wall, as `K` is
/// positive only there. So the lens stands over a part of the ellipse `x^T K x <= 2 d`, `d` its
/// depth ([`cap_over`]).
///
/// The curvatures' difference inside a wall is `(R - r) / r R`, one rounding of the radii as
/// stored, and two rods' `K`, `a a^T / r + b b^T / R` over their unit normals across the axes,
/// has the determinant `sin^2 / r R`; `tr(B K^-1 B)` is `1 / r` on such a rod (`a` and `b` are
/// each other's dual under `K^-1`).
fn closest_cap(a: &Surface, b: &Surface, read: f64) -> Option<(f64, f64)> {
    use Surface::{Cylinder, Plane, Sphere};
    // The depth and the curvature across the contact of a pair of radii whose centres (or axes)
    // stand `far` apart, read within `off`: outside each other, or the first inside the second.
    let round = |[r, big]: [f64; 2], far: f64, off: f64| -> Option<(f64, f64)> {
        let off = off + gamma(16) * (far + r + big);
        if far > r.max(big) {
            Some((r + big - far + off, 1.0 / r + 1.0 / big))
        } else {
            (r < big).then(|| (far + r - big + off, (big - r) / (r * big)))
        }
    };
    let low = 1.0 - gamma(16);
    // The depth, `det K` from below and the lesser `tr(B K^-1 B)`.
    let (d, det, lean) = match (a, b) {
        (Sphere(p), Sphere(q)) => {
            let (p, q) = if p.radius().mm() <= q.radius().mm() {
                (p, q)
            } else {
                (q, p)
            };
            let (r, big) = (p.radius().mm(), q.radius().mm());
            let far = (q.frame().origin() - p.frame().origin()).length();
            let (d, k) = round([r, big], far, 0.0)?;
            let k = k * low;
            (d, k * k, 2.0 / (k * big * big))
        }
        (Sphere(p), Plane(q)) | (Plane(q), Sphere(p)) => {
            let r = p.radius().mm();
            let v = p.frame().origin() - q.frame().origin();
            let far = v.dot(q.frame().z().as_vec()).abs();
            let d = r - far + gamma(16) * (v.length() + r);
            // The plane's side is flat.
            (d, low / (r * r), 0.0)
        }
        (Sphere(p), Cylinder(q)) | (Cylinder(q), Sphere(p)) => {
            let (r, big) = (p.radius().mm(), q.radius().mm());
            let v = p.frame().origin() - q.frame().origin();
            let z = q.frame().z().as_vec();
            let far = (v - z * v.dot(z)).length();
            let (d, k) = round([r, big], far, gamma(16) * v.length())?;
            let (across, along) = (k * low, low / r);
            let on_ball = (1.0 / across + 1.0 / along) / (r * r);
            (d, across * along, on_ball.min(1.0 / (across * big * big)))
        }
        (Cylinder(p), Cylinder(q)) => {
            let (r, big) = (p.radius().mm(), q.radius().mm());
            let w = p.frame().z().as_vec().cross(q.frame().z().as_vec());
            let sin = w.length() - gamma(16);
            if sin <= 0.0 {
                return None;
            }
            let v = q.frame().origin() - p.frame().origin();
            let far = v.dot(w).abs() / w.length();
            // One rod across the wall it lies in leaves it along its own axis.
            if far <= r.max(big) {
                return None;
            }
            let (d, _) = round([r, big], far, gamma(16) * v.length() / sin)?;
            (d, sin * sin * low / (r * big), 1.0 / r.max(big))
        }
        _ => return None,
    };
    cap_over(d.max(read), det, lean * (1.0 + gamma(32)))
}

/// An upper bound on the area (mm²) of the flatter side of a lens no deeper than `d` standing
/// over a part of the ellipse `x^T K x <= 2 d`, with that depth: `det` is `det K`, from below,
/// `lean` the lesser of the walls' `tr(B K^-1 B)`, `B` a wall's own form.
///
/// Proof. The ellipse's area is `2 pi d / sqrt(det K)`. A wall of form `B` leans at `x` by the
/// angle of sine `|B x|`; over the ellipse `|B x|^2` is at most `2 d t` and `d t / 2` in the
/// mean, with `t = tr(B K^-1 B)`, so its side is `1 / cos`, `1 + d t / 4 (1 - 2 d t)^(-3/2)` in
/// the mean at most, times what it stands over.
fn cap_over(d: f64, det: f64, lean: f64) -> Option<(f64, f64)> {
    if !(det > 0.0 && d > 0.0) {
        return None;
    }
    let flat = 1.0 - 2.0 * d * lean;
    // A wall that turns away inside the ellipse: no figure is claimed.
    let side = if flat > 0.0 {
        1.0 + 0.25 * d * lean / (flat * flat.sqrt())
    } else {
        f64::INFINITY
    };
    let area = 2.0 * core::f64::consts::PI * d / det.sqrt() * side * (1.0 + gamma(64));
    Some((area, d))
}

/// Whether two walls whose relative curvature has the form `gap` at a touch (its 11, 12 and 22
/// parts in the tangent plane) cross all round it to second order: its lesser principal value
/// is past the rounding of the curvatures it is the difference of (`own`, each wall's form).
fn crosses_round(gap: [f64; 3], own: [[f64; 3]; 2]) -> bool {
    let [k11, k12, k22] = gap;
    let mean = 0.5 * (k11 + k22);
    let half = (0.25 * (k11 - k22) * (k11 - k22) + k12 * k12).sqrt();
    let size: f64 = own.iter().flatten().map(|x| x.abs()).sum();
    mean - half - gamma(64) * size > 0.0
}

/// The bound a lens along the touch line `line` through `at` is recorded with, by the pair's
/// kinds: round a circle [`ring_bound`]; along a line [`cone_strip_bound`] for a cone on a
/// plane, else [`strip_bound`]. `None` for a pair none of them reads (two cones along a
/// generator, a NURBS wall): its lens is named on its faces and claims no figure (PF6507).
fn line_bound(faces: [Face<'_>; 2], line: &Curve, at: Point3, rounding: f64) -> Option<(f64, f64)> {
    let surfaces = faces.map(Face::surface);
    match (line, surfaces) {
        (Curve::Circle(ring), _) => ring_bound(surfaces, ring, rounding),
        (_, [Surface::Cone(_), Surface::Plane(_)] | [Surface::Plane(_), Surface::Cone(_)]) => {
            cone_strip_bound(faces, rounding)
        }
        _ => strip_bound(faces, at, rounding),
    }
}

/// The curve a surface of revolution about a ring's axis has in a half plane from that axis,
/// across and up from the ring's centre: a line, or the circle of `radius` about `centre`.
#[derive(Clone, Copy, Debug)]
enum Profile {
    Line { through: Vec2, along: Vec2 },
    Circle { centre: Vec2, radius: f64 },
}

/// The [`Profile`] of `s` moved onto `ring`'s axis, and how far that moves any point of it
/// within `near` of the ring: its axis's offset, and the chord of its turn times the reach
/// from its own origin (from where the axis meets it, for a plane). `None` for a surface that
/// is no revolution, or a plane along the axis.
fn profile(s: &Surface, ring: &Circle, near: f64) -> Option<(Profile, f64)> {
    let (c, n) = (ring.frame().origin(), ring.frame().z().as_vec());
    let rho = ring.radius().mm();
    let off = |o: Point3| {
        let w = o - c;
        (w - n * w.dot(n)).length()
    };
    let up = |o: Point3| (o - c).dot(n);
    let turn = |z: Vec3| (z - n).length().min((z + n).length());
    let axial = |o: Point3, z: Vec3| off(o) + turn(z) * (rho + near + up(o).abs() + off(o));
    let line = |through: Vec2, along: Vec2| {
        let along = along * (1.0 / along.length());
        Profile::Line { through, along }
    };
    Some(match s {
        Surface::Plane(k) => {
            let z = k.frame().z().as_vec();
            let level = (k.frame().origin() - c).dot(z) / n.dot(z);
            if !level.is_finite() {
                return None;
            }
            (
                line(Vec2::new(0.0, level), Vec2::new(1.0, 0.0)),
                turn(z) * (rho + near + level.abs()),
            )
        }
        Surface::Cylinder(k) => (
            line(Vec2::new(k.radius().mm(), 0.0), Vec2::new(0.0, 1.0)),
            axial(k.frame().origin(), k.frame().z().as_vec()),
        ),
        Surface::Cone(k) => {
            let (o, z) = (k.frame().origin(), k.frame().z().as_vec());
            (
                line(
                    Vec2::new(k.radius().mm(), up(o)),
                    Vec2::new(k.slope(), z.dot(n).signum()),
                ),
                axial(o, z),
            )
        }
        Surface::Sphere(k) => (
            Profile::Circle {
                centre: Vec2::new(0.0, up(k.frame().origin())),
                radius: k.radius().mm(),
            },
            off(k.frame().origin()),
        ),
        Surface::Torus(k) => (
            Profile::Circle {
                centre: Vec2::new(k.major().mm(), up(k.frame().origin())),
                radius: k.minor().mm(),
            },
            axial(k.frame().origin(), k.frame().z().as_vec()),
        ),
        _ => return None,
    })
}

/// PF6507: an upper bound on the area (mm², on one of the faces) and the depth (mm) of the lens
/// two surfaces of revolution about the axis of `ring` share round it (a ring torus on a
/// plate, or round a rod). `None` for any other pair, and where the lens at the ring is no
/// thin one.
///
/// Proof. Every half plane through the axis cuts both surfaces, moved onto the axis, in the
/// same two curves, a line or a circle each ([`profile`]), so the lens is one plane lens turned
/// about the axis. Moving a surface by `m` keeps it within the one whose circle is `m` wider
/// (or narrower, for the one round the other) or whose line is `m` further in, so the lens
/// lies in the one so widened, and is no larger. A line `d` inside a circle of radius `r` cuts
/// a chord of half length `w = sqrt(d (2 r - d)) <= sqrt(2 r d)`. Two circles overlapping by
/// `d` share a chord of half length `w` whose sagittas make up `d` (one circle inside the
/// other, differ by it); a sagitta is at least `w^2 / 2 r`, and the narrower circle's passes
/// the wider's by at least `w^2 (1 / r - 1 / R) / 2` (every later term of the series is
/// positive), so `w <= sqrt(2 d / k)`, `k` the sum (the difference) of the curvatures. The
/// side on a line is `2 w` long, on the narrower circle the arc `2 r asin(w / r)`. Turned, a
/// side sweeps its length times the way round at its mean radius (Pappus), at most `2 pi` its
/// largest: no point of the lens is further than `w + d` from where the line of centres meets
/// it. The lens's volume is at most the same area times `d`.
fn ring_bound(surfaces: [&Surface; 2], ring: &Circle, rounding: f64) -> Option<(f64, f64)> {
    // How far from the ring the lens may reach: checked below.
    let near = ring.radius().mm();
    let [(p, ma), (q, mb)] = [
        profile(surfaces[0], ring, near)?,
        profile(surfaces[1], ring, near)?,
    ];
    let moved = ma + mb;
    let low = 1.0 - gamma(16);
    // The depth, the curvatures' sum, the circle the side lies on, and the point of the
    // deepest line across the lens.
    let (d, k, arc, deep) = match (p, q) {
        (Profile::Line { .. }, Profile::Line { .. }) => return None,
        (Profile::Line { through, along }, Profile::Circle { centre, radius })
        | (Profile::Circle { centre, radius }, Profile::Line { through, along }) => {
            let foot = through + along * (centre - through).dot(along);
            let r = radius + moved;
            (r - (centre - foot).length(), 1.0 / r * low, None, foot)
        }
        (
            Profile::Circle {
                centre: c1,
                radius: r1,
            },
            Profile::Circle {
                centre: c2,
                radius: r2,
            },
        ) => {
            let ((small, r), (wide, big)) = if r1 <= r2 {
                ((c1, r1), (c2, r2))
            } else {
                ((c2, r2), (c1, r1))
            };
            let apart = (small - wide).length();
            let deep = wide + (small - wide) * (big / apart);
            let r = r + moved;
            if apart > big {
                let big = big + moved;
                (r + big - apart, (1.0 / r + 1.0 / big) * low, Some(r), deep)
            } else {
                let big = big - moved;
                // The chord must lie past the narrower circle's centre, its arc the short one.
                if big * big <= apart * apart + r * r {
                    return None;
                }
                (apart + r - big, inside_bend(r, big)?, Some(r), deep)
            }
        }
    };
    // The profiles' own rounding: sums of lengths no longer than these.
    let far = [p, q].map(|x| match x {
        Profile::Line { through, .. } => through.length(),
        Profile::Circle { centre, radius } => centre.length() + radius,
    });
    let d = (d + rounding + gamma(64) * (far[0] + far[1] + near)) * (1.0 + gamma(32));
    let w = (2.0 * d / k).sqrt() * (1.0 + gamma(32));
    let reach = w + d + moved;
    let at_ring = (deep - Vec2::new(ring.radius().mm(), 0.0)).length() <= reach;
    // A NaN fails every one of these.
    if !(k > 0.0 && d > 0.0 && w < arc.unwrap_or(1.0 / k) && reach < near && at_ring) {
        return None;
    }
    let side = arc.map_or(2.0 * w, |r| 2.0 * r * scx_num::fmath::asin(w / r));
    let area = core::f64::consts::TAU * (deep.x.abs() + reach) * side * (1.0 + gamma(32));
    area.is_finite().then_some((area, d))
}

/// A lower bound on `1 / r - 1 / big`, how much closer the circle of radius `r` bends than the
/// one round it; `None` where it is not known to. Both radii are taken as rounded sums of lengths
/// no longer than they are: `r` is rounded up and `big` down before they are subtracted, which is
/// then one rounding however near they are (the rounded reciprocals' difference is off by
/// `big / (big - r)` roundings).
fn inside_bend(r: f64, big: f64) -> Option<f64> {
    let (r, big) = (r * (1.0 + gamma(4)), big * (1.0 - gamma(4)));
    (big > r).then(|| (big - r) / (r * big) * (1.0 - gamma(16)))
}

/// PF6507: [`strip_bound`] for a cone and a plane, along the cone's generator. `None` for any
/// other pair, and where the lens is no thin strip.
///
/// Proof. Square to the cone's axis at a height `h` of its face the cone is a circle of radius
/// `r(h)` and the plane a line `D(h)` from the axis, both linear in `h`: so the overlap `r - D`
/// is at most its larger value at the face's two ends, `d`, and `r` at most its larger value
/// there, `R`. While the plane stays on one side of the axis the half chord is
/// `sqrt((r - D)(r + D)) <= sqrt(2 R d) = w`. The plane's side of the lens is made of those
/// chords, stacked along the plane's steepest way up the axis, which climbs `sin g` a unit, `g`
/// the angle of the plane's normal to the axis: its area is at most `2 w H / sin g`, `H` the
/// face's height. The volume is at most `2 w d H`, under that area times `d`.
fn cone_strip_bound(faces: [Face<'_>; 2], rounding: f64) -> Option<(f64, f64)> {
    let (face, c, p) = match (faces[0].surface(), faces[1].surface()) {
        (Surface::Cone(c), Surface::Plane(p)) => (faces[0], c, p),
        (Surface::Plane(p), Surface::Cone(c)) => (faces[1], c, p),
        _ => return None,
    };
    let (o, z) = (c.frame().origin(), c.frame().z().as_vec());
    let n = p.frame().z().as_vec();
    let sin = n.cross(z).length();
    let v = face.uv_box()?.y_interval();
    let heights = [v.min(), v.max()];
    let radii = heights.map(|h| c.radius().mm() + c.slope() * h);
    let offs = heights.map(|h| (o + z * h - p.frame().origin()).dot(n) / sin);
    let most = radii[0].max(radii[1]);
    let d = (radii[0] - offs[0].abs()).max(radii[1] - offs[1].abs());
    // The heights' own rounding: each is a few products of lengths no longer than these.
    let far = (o - p.frame().origin()).length() + heights[0].abs().max(heights[1].abs()) + most;
    let d = (d + (rounding + gamma(32) * far) / sin) * (1.0 + gamma(32));
    let w = (2.0 * most * d).sqrt() * (1.0 + gamma(32));
    let area = 2.0 * w * (heights[1] - heights[0]).abs() / sin * (1.0 + gamma(32));
    // One nappe, the plane on one side of the axis; a NaN fails.
    let whole = radii[0].min(radii[1]) >= 0.0 && offs[0] * offs[1] >= 0.0;
    (whole && d > 0.0 && w < most && area.is_finite()).then_some((area, d))
}

/// PF6251: an upper bound on the area (mm², on one of the faces) and the depth (mm) of the
/// whole lens two cylinders, or a cylinder and a plane, share along the touch line through
/// `at`, not only over the line's own piece (a slanted cap carries the lens past the line's
/// end). `None` for other kinds, and where the lens is no thin strip ([`strip_section`]).
///
/// Proof. The lens is what lies between the two walls, so one side of it is on each face, and
/// the extent of either along the rod's axis `z` bounds that side's length, `h`. Square to `z`
/// the side stands over a half chord of at most `w` at a depth of at most `d`
/// ([`strip_section`], over the farthest of the extent's ends from `at`). On a plane the side
/// is `2 w` wide and `h / cos` long, `cos` the axis's against the plane; on the rod it is the
/// arc, `2 r asin(w / r)`, `h` long.
///
/// perf: closed forms over each face's uv box, per named lens along a line.
fn strip_bound(faces: [Face<'_>; 2], at: Point3, rounding: f64) -> Option<(f64, f64)> {
    let mut best: Option<(f64, f64)> = None;
    for (rod_face, other) in [(faces[0], faces[1]), (faces[1], faces[0])] {
        let Surface::Cylinder(rod) = rod_face.surface() else {
            continue;
        };
        let (z, o) = (rod.frame().z().as_vec(), rod.frame().origin());
        // Each side's extent along the rod's axis from its origin, and what its length is
        // over it: on the rod, whose `v` is the height, then on a plane, whose box's corners
        // lie at its origin's height and a part of each axis.
        let on_rod = rod_face.uv_box().map(|b| (b.min().y, b.max().y, 1.0, true));
        let on_plane = if let Surface::Plane(p) = other.surface() {
            other.uv_box().map(|b| {
                let from = p.frame().origin() - o;
                let part = |lo: f64, hi: f64, axis: Vec3| {
                    let c = axis.dot(z);
                    ((lo * c).min(hi * c), (lo * c).max(hi * c))
                };
                let (u0, u1) = part(b.min().x, b.max().x, p.frame().x().as_vec());
                let (v0, v1) = part(b.min().y, b.max().y, p.frame().y().as_vec());
                let far = b.min().x.abs().max(b.max().x.abs());
                let far = far + b.min().y.abs().max(b.max().y.abs()) + from.length();
                let (base, off) = (from.dot(z), gamma(16) * far);
                let sin = (p.frame().z().as_vec().dot(z)).abs() + gamma(8);
                let cos = (1.0 - sin * sin).max(0.0).sqrt();
                (base + u0 + v0 - off, base + u1 + v1 + off, cos, false)
            })
        } else {
            None
        };
        let (level, off) = ((at - o).dot(z), gamma(8) * (at - o).length());
        for (z0, z1, cos, arc) in [on_rod, on_plane].into_iter().flatten() {
            let h = (z1 - z0) * (1.0 + gamma(4));
            let travel = ((z1 - level).max(level - z0).max(0.0) + off) * (1.0 + gamma(4));
            let Some((w, d)) = strip_section(rod, other.surface(), at, travel, rounding) else {
                continue;
            };
            let r = rod.radius().mm();
            let half = if arc {
                r * scx_num::fmath::asin(w / r)
            } else {
                w / cos
            };
            let area = 2.0 * half * h * (1.0 + gamma(32));
            if area.is_finite() && best.is_none_or(|b| area * d < b.0 * b.1) {
                best = Some((area, d));
            }
        }
    }
    best
}

/// The half chord and the depth of the lens the cylinder `rod` and the wall `other` share, in
/// any section square to the rod's axis `z` within `travel` along it of `at`. `None` where it
/// is no thin strip: a depth or a chord as large as a radius, or no enclosing circle left
/// inside a wall that leans.
///
/// Proof. Square to `z` the rod is a circle of radius `r`. Where the other wall leans, it
/// stands no deeper than one square to the section with a slip added: a cylinder's axis turned
/// onto `z` about its point level with `at` moves by at most `tan (travel)` there, and its
/// section, an ellipse, reaches past its radius `R` by at most `R (1 / cos - 1) <= R tan`, so
/// the leaning wall lies within the straight one of radius `R + slip`, and outside that of
/// `R - slip`, `slip = tan (travel + R)`; a plane moves by at most `sin travel`, its depth read
/// along the section, over `cos`. So the depth is at most `d`: the walls' overlap level with
/// `at`, the slip and the readings' `rounding`. A circle's sagitta over a half chord `w` is at
/// least `w² / 2r`, and the rod inside a wider circle parts from it by at least
/// `w² (1/r - 1/R) / 2` (every later term of the series is positive), which needs the wall's
/// inner circle, of radius `R - slip`, to be wider than the rod. Those sagittas make up at most
/// `d`, so `w <= sqrt(2 d / k)`, `k` the sum of the curvatures, or inside their difference,
/// `(R - slip - r) / r (R - slip)`: read so, from an `R - slip` rounded down, it is a bound
/// from below however near the two radii are.
fn strip_section(
    rod: &scx_surface::Cylinder,
    other: &Surface,
    at: Point3,
    travel: f64,
    rounding: f64,
) -> Option<(f64, f64)> {
    let (up, low) = (1.0 + gamma(16), 1.0 - gamma(16));
    let (z, o, r) = (
        rod.frame().z().as_vec(),
        rod.frame().origin(),
        rod.radius().mm(),
    );
    let (d, k, least) = match other {
        Surface::Plane(p) => {
            let n = p.frame().z().as_vec();
            let sin = n.dot(z).abs() + gamma(8);
            let cos = (1.0 - sin * sin).max(0.0).sqrt() * low;
            let level = o + z * (at - o).dot(z);
            let from = level - p.frame().origin();
            let off = gamma(16) * (from.length() + (at - o).length() + r);
            let d = r - from.dot(n).abs() + off + rounding + sin * travel * up;
            (d / cos, 1.0 / r, r)
        }
        Surface::Cylinder(c) => {
            let (z2, o2, big) = (c.frame().z().as_vec(), c.frame().origin(), c.radius().mm());
            let cos = z.dot(z2).abs() * low;
            let slip = (z.cross(z2).length() + gamma(8)) / cos * (travel + big) * up;
            let level = o2 + z2 * ((at - o2).dot(z) / z.dot(z2));
            let across = level - o;
            let apart = (across - z * across.dot(z)).length();
            let off = (at - o2).length() / cos + across.length() + r + big;
            let off = gamma(32) * off + rounding + slip;
            if apart > r.max(big) {
                let k = 1.0 / r + 1.0 / ((big + slip) * up);
                (r + big - apart + off, k, r.min(big))
            } else {
                // The rod inside the other (the other way round no circle encloses it).
                let inner = big - slip - gamma(8) * (big + slip);
                if inner <= r {
                    return None;
                }
                (apart + r - big + off, (inner - r) / (r * inner), r)
            }
        }
        _ => return None,
    };
    let (d, k) = (d * up, k * low);
    let w = (2.0 * d / k).sqrt() * up;
    (d > 0.0 && d < least && w < r).then_some((w, d))
}

/// PF3410: the crescent beside a cone and a cylinder's shared generator `sec`, read as one
/// touch, as a lens: `chord` its widest, the feet at the stretch's middle, how the
/// selection leaves it out, and an upper bound on its area. The surfaces cross along the
/// generator at a small angle `theta` and part again along the rest: across the line `b`
/// stands `theta x + k x^2 / 2` off `a` along `a`'s normal, `k` the relative normal curvature
/// across (as [`lenses`]), so the crescent, between `x = 0` and the rest at `-2 theta / k`,
/// lies on the side `-sign k` of `a`, whatever `theta`. Its side on the cylinder lies within
/// the arc over the chord from the generator, `2 r asin(chord / 2 r)`, over the section's
/// length and a chord past each end: at most the arc times that, rounded up (PF6507: the
/// chord itself is too little on a rod longer than about `48 r² / chord`). A quarter turn's
/// arc, `pi / 2` chords, stands in for a pair without a cylinder. `None` where the selection
/// keeps the crescent's cells alike (no
/// feature is removed) or `k` gives no side.
// perf: two feet and two normal curvatures per such section, only where the selection
// would leave a lens out one way or the other.
fn crescent_lens(
    [face_a, face_b]: [Face<'_>; 2],
    sec: &Along<'_>,
    chord: f64,
    ops: Operands<'_>,
    how: &dyn Fn(f64, bool) -> Option<Removal>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<([Point2; 2], Removal, f64)>, BooleanError> {
    let mid = sec.t.mid();
    let Some(read) = read_at(face_a, face_b, sec.curve.point(mid), budget, stop)? else {
        return Ok(None);
    };
    let Some(tangent) = sec.curve.tangent_dir(mid, Approach::Above) else {
        return Ok(None);
    };
    let across = read.na.cross(tangent.as_vec());
    let toward = read.na.dot(read.nb) > 0.0;
    let sigma = if toward { 1.0 } else { -1.0 };
    let bend = |face: Face<'_>, uv: Point2| {
        face.surface()
            .normal_curvature(uv, [Approach::Above; 2], across)
            .map(|b| b.along)
    };
    let (Some(kb), Some(ka)) = (bend(face_b, read.uv[1]), bend(face_a, read.uv[0])) else {
        return Ok(None);
    };
    let k = sigma * kb - ka;
    if k == 0.0 || !k.is_finite() {
        return Ok(None);
    }
    let Some(removal) = how(-k.signum(), toward) else {
        return Ok(None);
    };
    let length = sec
        .curve
        .length_bracket(sec.t, ops.a.resolution().zone().mm())
        .map_or(f64::INFINITY, |b| b.upper);
    let rod = [face_a, face_b]
        .into_iter()
        .find_map(|f| match f.surface() {
            Surface::Cylinder(c) => Some(c.radius().mm()),
            _ => None,
        });
    let area = crescent_area(rod, chord, length);
    Ok(Some((read.uv, removal, area)))
}

/// A bound on the area of a crescent's side over a chord of at most `chord` on a rod of radius
/// `rod` (a quarter turn's arc where there is none), `length` long and a chord past each end.
fn crescent_area(rod: Option<f64>, chord: f64, length: f64) -> f64 {
    let arc = rod
        .map(|r| 2.0 * r)
        .filter(|wide| chord < *wide)
        .map_or(core::f64::consts::FRAC_PI_2 * chord, |wide| {
            wide * scx_num::fmath::asin(chord / wide)
        });
    arc * (length + 2.0 * chord) * (1.0 + gamma(32))
}

/// The two faces' surfaces near a point: each foot's uv, the natural unit normals there,
/// and `b`'s offset from `a` along `a`'s normal.
struct Read {
    uv: [Point2; 2],
    na: Vec3,
    nb: Vec3,
    s: f64,
}

/// [`Read`] at `p`; `None` where a normal is not defined (a cone's apex).
fn read_at(
    face_a: Face<'_>,
    face_b: Face<'_>,
    p: Point3,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Read>, BooleanError> {
    let (uv_a, at_a, _) = surface_foot(face_a, Side::A, p, budget, stop)?;
    let (uv_b, at_b, _) = surface_foot(face_b, Side::B, p, budget, stop)?;
    let normal = |face: Face<'_>, uv| {
        face.surface()
            .normal(uv, [Approach::Above; 2])
            .map(scx_num::math::UnitVec3::as_vec)
    };
    let (Some(na), Some(nb)) = (normal(face_a, uv_a), normal(face_b, uv_b)) else {
        return Ok(None);
    };
    Ok(Some(Read {
        uv: [uv_a, uv_b],
        na,
        nb,
        s: (at_b - at_a).dot(na),
    }))
}

/// A unit vector square to the unit `n`.
fn square_to(n: Vec3) -> Option<Vec3> {
    let pick = if n.x.abs() <= n.y.abs() && n.x.abs() <= n.z.abs() {
        Vec3::X
    } else if n.y.abs() <= n.z.abs() {
        Vec3::Y
    } else {
        Vec3::Z
    };
    let t = n.cross(pick);
    let l = t.length();
    (l > 0.0).then(|| t * (1.0 / l))
}

/// Whether `a` and `b` could cross around the contact at `p` so that the selection leaves the
/// lens between them out: some offset sign `s` for which `how` gives a kind and the relative
/// curvature bends against `s` (in every direction at a point; square to `along` at a
/// section). Read by closed forms at `p` for planes, spheres, cylinders and tori, whose normals and
/// curvatures there are those at their feet to within the contact's coincidence; `true` for
/// every other pair (the feet decide).
fn may_lens(
    a: &Surface,
    b: &Surface,
    p: Point3,
    along: Option<Vec3>,
    how: &dyn Fn(f64, bool) -> Option<Removal>,
) -> bool {
    let (Some(na), Some(nb)) = (closed_normal(a, p), closed_normal(b, p)) else {
        return true;
    };
    let toward = na.dot(nb) > 0.0;
    let sigma = if toward { 1.0 } else { -1.0 };
    let rel =
        |d: Vec3| -> Option<f64> { Some(sigma * closed_bend(b, p, d)? - closed_bend(a, p, d)?) };
    let bends: Vec<f64> = if let Some(t) = along {
        let Some(k) = rel(na.cross(t)) else {
            return true;
        };
        vec![k]
    } else {
        let Some(t1) = square_to(na) else {
            return true;
        };
        let t2 = na.cross(t1);
        let (Some(k11), Some(k22), Some(k33)) = (
            rel(t1),
            rel(t2),
            rel((t1 + t2) * core::f64::consts::FRAC_1_SQRT_2),
        ) else {
            return true;
        };
        let k12 = k33 - 0.5 * (k11 + k22);
        let mean = 0.5 * (k11 + k22);
        let gap = (0.25 * (k11 - k22) * (k11 - k22) + k12 * k12).sqrt();
        vec![mean + gap, mean - gap]
    };
    [1.0, -1.0]
        .into_iter()
        .any(|s| how(s, toward).is_some() && bends.iter().all(|&k| s * k < 0.0))
}

/// The natural unit normal of a plane, sphere or cylinder at its point nearest `p`; `None`
/// for other kinds, a sphere's centre or a cylinder's axis.
fn closed_normal(surface: &Surface, p: Point3) -> Option<Vec3> {
    let unit = |v: Vec3| {
        let l = v.length();
        (l > 0.0).then(|| v * (1.0 / l))
    };
    match surface {
        Surface::Plane(k) => Some(k.frame().z().as_vec()),
        Surface::Sphere(k) => unit(p - k.frame().origin()).map(|n| n * k.sense().sign()),
        Surface::Cylinder(k) => {
            let z = k.frame().z().as_vec();
            let v = p - k.frame().origin();
            unit(v - z * v.dot(z)).map(|n| n * k.sense().sign())
        }
        Surface::Torus(k) => {
            let z = k.frame().z().as_vec();
            let v = p - k.frame().origin();
            let out = unit(v - z * v.dot(z))?;
            let tube = k.frame().origin() + out * k.major().mm();
            unit(p - tube).map(|n| n * k.sense().sign())
        }
        _ => None,
    }
}

/// The normal curvature along the tangent `d` at `p` about [`closed_normal`]'s normal, by
/// closed form: 0 on a plane, `-1 / r` on a sphere, `-(1 - (d . axis)^2) / r` on a cylinder
/// (for `d` of unit length), and on a torus Euler's `k_m (1 - c^2) + k_p c^2` with `c` the
/// part of `d` around the axis, `k_m = -1 / minor` along the tube and `k_p = -(n . out) /
/// distance from the axis` around it; negated for a reversed sense; `None` for other kinds
/// and on a torus's axis.
fn closed_bend(surface: &Surface, p: Point3, d: Vec3) -> Option<f64> {
    let l = d.length();
    if l <= 0.0 {
        return None;
    }
    match surface {
        Surface::Plane(_) => Some(0.0),
        Surface::Sphere(k) => Some(-k.sense().sign() / k.radius().mm()),
        Surface::Cylinder(k) => {
            let c = d.dot(k.frame().z().as_vec()) / l;
            Some(-k.sense().sign() * (1.0 - c * c) / k.radius().mm())
        }
        Surface::Torus(k) => {
            let z = k.frame().z().as_vec();
            let v = p - k.frame().origin();
            let radial = v - z * v.dot(z);
            let far = radial.length();
            if far <= 0.0 {
                return None;
            }
            let out = radial * (1.0 / far);
            let n = closed_normal(surface, p)? * k.sense().sign();
            let c = d.dot(z.cross(out)) / l;
            let along_tube = -1.0 / k.minor().mm();
            let around = -n.dot(out) / far;
            Some(k.sense().sign() * (along_tube * (1.0 - c * c) + around * c * c))
        }
        _ => None,
    }
}

#[cfg(test)]
mod tests {
    use core::f64::consts::TAU;

    use scx_num::frame::{Frame, Sense};
    use scx_num::interval::Ivl;
    use scx_num::units::Length;
    use scx_surface::Cylinder;

    use super::*;

    /// PF3409: a cylinder's wall (radius 2, `u` its arc length) over one turn and `3` of its
    /// axis, `2 pi r h` exactly, in its own frame and turned off the axes. The cells' sum
    /// bounds it from above and comes near it (1.30 and 1.47 times), where the whole box's
    /// one enclosure of the area element is 3.07 and 4.46 times it.
    #[test]
    fn a_walls_cells_bound_its_area_near_it() {
        let exact = TAU * 2.0 * 3.0;
        for (z, x) in [
            ([0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
            ([0.3, -0.5, 0.8], [0.7, 0.6, 0.1]),
        ] {
            let frame = Frame::new(
                Point3::new(1.0, -2.0, 0.5),
                Vec3::new(z[0], z[1], z[2]),
                Vec3::new(x[0], x[1], x[2]),
            )
            .unwrap();
            let s = Surface::Cylinder(
                Cylinder::new(frame, Length::from_mm(2.0), Sense::Forward).unwrap(),
            );
            let b =
                Extent2d::from_corners(Point2::new(0.0, 0.0), Point2::new(TAU * 2.0, 3.0)).unwrap();
            let (whole, cells) = (area_over(&s, b), area_over_cells(&s, b));
            assert!(
                exact <= cells && cells <= 1.6 * exact && 2.0 * exact < whole,
                "z {z:?}: exact {exact} cells {cells} whole {whole}"
            );
        }
    }

    fn on(at: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
        let v = |c: [f64; 3]| Vec3::new(c[0], c[1], c[2]);
        Frame::new(Point3::new(at[0], at[1], at[2]), v(z), v(x)).unwrap()
    }

    fn rod(at: [f64; 3], z: [f64; 3], x: [f64; 3], r: f64) -> Cylinder {
        Cylinder::new(on(at, z, x), Length::from_mm(r), Sense::Forward).unwrap()
    }

    /// PF6251: a rod of radius 1 inside a leaning one of radius 2, 1.000005 apart level with
    /// the contact, whose slip over the height is 2.1: no circle of radius `2 - 2.1` encloses
    /// the rod, so no figure is claimed (k 11 and a half chord of 0.618 before). The same pair
    /// with no lean is a strip, its half chord and depth the exact section's or more.
    #[test]
    fn a_strip_inside_a_wall_that_leans_past_the_rod_claims_no_figure() {
        let (r, big, apart) = (1.0, 2.0, 1.000005);
        let at = Point3::new(big, 0.0, 0.0);
        let inner = rod([apart, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0], r);
        let wall =
            |tan: f64| Surface::Cylinder(rod([0.0; 3], [0.0, tan, 1.0], [1.0, 0.0, 0.0], big));
        // slip = tan (travel + R): 0.1 (19 + 2), and what leaves the rod no room at all.
        for travel in [19.0, 8.0] {
            assert!(strip_section(&inner, &wall(0.1), at, travel, 0.0).is_none());
        }
        let (w, d) = strip_section(&inner, &wall(0.0), at, 19.0, 0.0).unwrap();
        // The circles cross at x = (R^2 - r^2 + apart^2) / 2 apart.
        let x = (big * big - r * r + apart * apart) / (2.0 * apart);
        let chord = ((big - x) * (big + x)).sqrt();
        assert!(chord <= w && w <= 1.01 * chord, "{w} against {chord}");
        let depth = apart + r - big;
        assert!(depth <= d && d <= depth + 1e-12, "{d} against {depth}");
        // A little lean, inside the room: still a bound of the straight section.
        let (w1, d1) = strip_section(&inner, &wall(1e-8), at, 19.0, 0.0).unwrap();
        assert!(w1 > w && d1 > d && d1 < depth + 1e-6, "{w1} {d1}");
    }

    /// PF6251: a rod inside a wall hardly wider than it, whose curvatures' difference is all
    /// but cancelled: the half chord is no less than the circles' own.
    #[test]
    fn a_strip_between_nearly_equal_radii_is_bounded() {
        let r = 5.0;
        for more in [1e-3, 1e-6, 1e-9] {
            let big = r + more;
            for depth in [0.1 * more, 0.5 * more] {
                let apart = big - r + depth;
                let inner = rod([apart, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0], r);
                let wall = Surface::Cylinder(rod([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0], big));
                let at = Point3::new(big, 0.0, 0.0);
                // cos of the crossing about the rod's centre, from the radii as stored.
                let more = big - r;
                let c = (more * (big + r) - apart * apart) / (2.0 * apart * r);
                let Some((w, d)) = strip_section(&inner, &wall, at, 10.0, 0.0) else {
                    // A chord of the rod's own size is no thin strip.
                    assert!(c < 0.8, "more {more:e} depth {depth:e}: none at cos {c}");
                    continue;
                };
                let chord = r * ((1.0 - c) * (1.0 + c)).max(0.0).sqrt();
                assert!(
                    chord <= w && depth <= d * (1.0 + 1e-6),
                    "{w} against {chord}"
                );
            }
        }
    }

    /// PF6251: the reviewer's control: unit balls about `(+-a, 0, 0)`, `a = 1 - h / 2`, their
    /// lens `h` deep and its side on either the cap `pi h`. Read off the deepest place, at
    /// `y^2 = 0.9 h`, the feet stand `2 (1 - L) a / L` into each other, a tenth of `h`; the
    /// bound is the deepest place's all the same. So are the bounds of a ball in a wider one
    /// and on a plane, each no less than its lesser cap, `2 pi R (depth on it)`.
    #[test]
    fn a_touch_read_off_its_deepest_place_is_bounded_at_it() {
        let ball = |x: f64, r: f64| {
            let f = on([x, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
            let s = scx_surface::Sphere::new(f, Length::from_mm(r), Sense::Forward);
            Surface::Sphere(s.unwrap())
        };
        let pi = core::f64::consts::PI;
        let h = 5e-6_f64;
        let a = 1.0 - 0.5 * h;
        let l = (a * a + 0.9 * h).sqrt();
        let read = 2.0 * (1.0 - l) * a / l;
        assert!(read < 0.11 * h);
        let (area, d) = closest_cap(&ball(a, 1.0), &ball(-a, 1.0), read).unwrap();
        assert!(pi * h <= area && area <= pi * h * (1.0 + 1e-5), "{area}");
        assert!((d - h).abs() <= 1e-13, "{d}");
        // A ball of 1 in one of `big`, past its wall by `h`.
        for big in [2.0, 1.01] {
            let c = big - 1.0 + h;
            let (area, _) = closest_cap(&ball(0.0, big), &ball(c, 1.0), 0.0).unwrap();
            // The crossing plane, `x` from the wide ball's centre; its cap is `big - x` high.
            let cap = 2.0 * pi * big * (big - (big * big - 1.0 + c * c) / (2.0 * c));
            assert!(cap * (1.0 - 1e-9) <= area, "{area} against {cap}");
            assert!(area <= 1.1 * cap, "{area} against {cap}");
        }
        // A ball on a plane through `x = 1 - h`: the plane's side, a disc.
        let f = on([1.0 - h, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
        let flat = Surface::Plane(scx_surface::Plane::new(f));
        let (area, _) = closest_cap(&ball(0.0, 1.0), &flat, 0.0).unwrap();
        let disc = pi * h * (2.0 - h);
        assert!(disc <= area && area <= disc * (1.0 + 1e-5), "{area}");
    }

    /// PF6251: crossed rods' bound, from the axes alone: `2 pi h sqrt(r R) / sin` to second
    /// order, and none for a rod across the wall it lies in or for parallel ones.
    #[test]
    fn crossed_rods_are_bounded_from_their_axes() {
        let (r, big, h) = (2.0, 3.0, 5e-6);
        for deg in [90.0_f64, 30.0, 1.0] {
            let (s, c) = scx_num::fmath::sin_cos(deg.to_radians());
            let one =
                Surface::Cylinder(rod([0.0, 7.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0], big));
            let two = |z: f64| {
                Surface::Cylinder(rod([4.0 * s, 4.0 * c, z], [s, c, 0.0], [0.0, 0.0, 1.0], r))
            };
            let (area, _) = closest_cap(&one, &two(r + big - h), 0.0).unwrap();
            let want = 2.0 * core::f64::consts::PI * h * (r * big).sqrt() / s;
            assert!(
                want <= area && area <= 1.001 * want,
                "{deg}: {area} against {want}"
            );
            assert!(closest_cap(&one, &two(big - r + h), 0.0).is_none());
        }
        let up =
            |x: f64| Surface::Cylinder(rod([x, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0], 1.0));
        assert!(closest_cap(&up(0.0), &up(2.0 - h), 0.0).is_none());
    }

    /// PF6251: what an edge records is a contact's only where the edge is known to lie all along
    /// it. A block's edge from (0, 0, 1) to (1, 0, 1) with a record of 5e-6 is taken for the
    /// contact between its ends. Bent into the spline `y = k s (s - 1/2) (s - 1)`, which still
    /// passes through both ends and the middle and stands 0.048 k, 8e-6, off between them, it is not.
    #[test]
    fn a_bowed_edge_s_record_is_not_the_contact_s() {
        use scx_num::cert::{Basis, Recorded};
        use scx_num::units::Accuracy;
        use std::sync::Arc;

        let doc = scx_brep::Document::default();
        let size = [1.0; 3].map(Length::from_mm);
        let up = on([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let made = scx_testkit::bodies::made::block(&up, size, &doc).unwrap();
        let near = |p: Point3| p.y.abs() < 1e-9 && (p.z - 1.0).abs() < 1e-9;
        let edge = (made.body.edges())
            .find(|e| {
                e.ends()
                    .iter()
                    .all(|&v| near(made.body.vertex(v).unwrap().point()))
            })
            .unwrap();
        let (edge, ends) = (edge.id(), edge.ends());
        let ends = ends.map(|v| made.body.vertex(v).unwrap().point());
        let contact = LinePiece::new(ends).unwrap();
        for k in [0.0, 1.66e-4] {
            let mut d = made.body.edit();
            let e = d.edge_mut(edge).unwrap();
            e.accuracy = Some(Arc::new(Recorded {
                acc: Accuracy::new(Length::from_mm(5e-6)).unwrap(),
                basis: Basis::Measured,
            }));
            if k > 0.0 {
                let bow = Vec3::new(0.0, k / 6.0, 0.0);
                let at = |s: f64| ends[0] + (ends[1] - ends[0]) * s;
                let c = [at(0.0), at(1.0 / 3.0) + bow, at(2.0 / 3.0) - bow, at(1.0)];
                let c = c.map(|p| [p.x, p.y, p.z]).to_vec();
                let knots = scx_nurbs::KnotVector::new(3, [[0.0; 4], [1.0; 4]].concat()).unwrap();
                let bent = scx_nurbs::NurbsCurve::new(knots, c, None).unwrap();
                let bent = Curve::Nurbs(Arc::new(bent));
                assert!((bent.point(0.5) - contact.at(0.5)).length() < 1e-12);
                e.shape = EdgeShape::Curve {
                    curve: bent,
                    interval: Extent1d::new(0.0, 1.0).unwrap(),
                };
            }
            let body = d.finish(&doc).map_err(|u| u.cause).unwrap().0;
            let face = (body.faces())
                .find(|f| f.uses().any(|u| u.edge().id() == edge))
                .unwrap();
            let (mut budget, stop) = (Budget::unlimited(), Stop::new());
            let own = own_near(&body, face, &contact, &mut budget, &stop).unwrap();
            assert_eq!(own, if k > 0.0 { 0.0 } else { 5e-6 }, "{k}");
        }
    }

    /// A lens of the pair `faces`, left out as `how`, standing for `seats`.
    fn lens(faces: [FaceId; 2], how: Removal, seats: &[Seat]) -> (Lens, Vec<FaceId>) {
        let lens = Lens {
            faces,
            uv: [Point2::new(0.0, 0.0); 2],
            how,
            bound: Some((1.0, 1e-6)),
            line: None,
            seats: seats.to_vec(),
        };
        (lens, Vec::new())
    }

    /// PF6507: two contacts A and B on one pair. A's lens found twice (its line parted, or read
    /// at a section and again at a seam), and a lens at a point, stand for A alone: a wall at B is
    /// not recorded, though the pair has as many lenses as contacts. With a lens of B's own it
    /// is. In every order.
    #[test]
    fn a_wall_is_recorded_only_by_a_lens_at_its_own_contact() {
        let pair = [FaceId::from_raw(3), FaceId::from_raw(5)];
        let (a, a2, b) = (Seat::Section(0), Seat::Lying(4), Seat::Section(1));
        let of = |seats: &[Seat]| lens(pair, Removal::Opened, seats);
        let ask = |found: &[(Lens, Vec<FaceId>)], seats: &[Seat]| {
            let back: Vec<_> = found.iter().rev().cloned().collect();
            let turned: Vec<_> = seats.iter().rev().copied().collect();
            let said = walls_recorded(found, pair, seats);
            for (f, s) in [(found, &turned[..]), (&back, seats), (&back, &turned)] {
                assert_eq!(walls_recorded(f, pair, s), said, "{found:?} {seats:?}");
            }
            said
        };
        for twice in [
            vec![of(&[a]), of(&[a])],
            vec![of(&[a, a2]), of(&[a2, a])],
            vec![of(&[a, a2]), of(&[])],
        ] {
            assert!(ask(&twice, &[a]));
            assert!(!ask(&twice, &[b]));
            assert!(!ask(&twice, &[a, b]));
            let both: Vec<_> = twice.into_iter().chain([of(&[b])]).collect();
            assert!(ask(&both, &[a, b]));
            assert_eq!(ask(&both, &[a, a2, b]), both[0].0.seats.contains(&a2));
        }
        // B's own lens found, its figure owed: no record holds B's wall until it is proved.
        for bound in [None, Some((f64::INFINITY, 1e-6))] {
            let mut owing = of(&[b]);
            owing.0.bound = bound;
            assert!(!ask(&[of(&[a]), owing.clone()], &[a, b]));
            assert!(ask(&[of(&[a]), owing.clone()], &[a]));
            assert!(ask(&[of(&[a]), owing, of(&[b])], &[a, b]));
        }
        // Another pair's lens, a gap's at the same contact, and a wall no lens is read at.
        let other = [FaceId::from_raw(3), FaceId::from_raw(6)];
        assert!(!ask(&[lens(other, Removal::Opened, &[b])], &[b]));
        assert!(!ask(&[lens(pair, Removal::Closed, &[b])], &[b]));
        assert!(!ask(&[of(&[a, b])], &[a, Seat::Other]));
    }

    /// PF6507: a lens's line holds the parted pieces of itself, and no piece beside it.
    #[test]
    fn a_line_holds_its_own_pieces_alone() {
        let line = |y: f64, lean: f64| {
            let d = Vec3::new(1.0, lean, 0.0);
            Curve::Line(scx_curve::Line::new(Point3::new(-3.0, y, 0.0), d).unwrap())
        };
        let circle = |x: f64, r: f64, up: f64| {
            let at = Frame::new(Point3::new(x, 0.0, 0.0), Vec3::new(0.0, 0.0, up), Vec3::X);
            let r = Length::from_mm(r);
            Curve::Circle(Circle::new(at.unwrap(), r, Sense::Forward).unwrap())
        };
        let over = |lo, hi| Extent1d::new(lo, hi).unwrap();
        let on = |l: &Curve, c: &Curve, t| on_line(l, c, t, 1e-5);
        assert!(on(&line(0.0, 0.0), &line(0.0, 0.0), over(7.0, 9.0)));
        assert!(!on(&line(0.0, 0.0), &line(0.1, 0.0), over(7.0, 9.0)));
        // Leaning through the line at its start, 2e-5 off it at 20.
        assert!(on(&line(0.0, 0.0), &line(0.0, 1e-6), over(0.0, 9.0)));
        assert!(!on(&line(0.0, 0.0), &line(0.0, 1e-6), over(0.0, 20.0)));
        assert!(on(
            &circle(0.0, 4.0, 1.0),
            &circle(0.0, 4.0, -1.0),
            over(1.0, 2.0)
        ));
        assert!(!on(
            &circle(0.0, 4.0, 1.0),
            &circle(0.0, 2.0, 1.0),
            over(1.0, 2.0)
        ));
        assert!(!on(
            &circle(0.0, 4.0, 1.0),
            &circle(2e-5, 4.0, 1.0),
            over(1.0, 2.0)
        ));
        assert!(!on(&circle(0.0, 4.0, 1.0), &line(4.0, 0.0), over(0.0, 1.0)));
    }

    /// PF6507: how much closer a circle bends than one just round it is bounded from below. The
    /// difference of the rounded reciprocals, which it replaces, passes the exact value past
    /// `gamma(32)` of it. `big - r` is exact here, so the exact value is `(big - r) / (r big)`.
    #[test]
    fn a_ring_s_bend_inside_its_bore_is_bounded_from_below() {
        let mut worst = 0.0_f64;
        for k in 1..200_u32 {
            let r = 1.0 + f64::from(k) / 777.0;
            for gap in [1e-5, 1e-3] {
                let big = r + gap;
                let exact = Ivl::from(big - r) / (Ivl::from(r) * Ivl::from(big));
                let got = inside_bend(r, big).unwrap();
                assert!(got <= exact.lo, "{r} in {big}: {got:e}");
                assert!(got >= exact.lo * (1.0 - 1e-9), "{r} in {big}: {got:e}");
                worst = worst.max((1.0 / r - 1.0 / big) / exact.hi - 1.0);
            }
        }
        assert!(worst > 100.0 * gamma(32), "{worst:e}");
        assert!(inside_bend(1.0, 1.0).is_none());
    }

    /// PF6507: a crescent 1.5e-3 wide along a rod of radius 1, past the 32 m where the chord's
    /// strip with a chord over each end falls short of the arc's: a control for both.
    #[test]
    fn a_crescent_s_area_holds_the_arc_along_a_long_generator() {
        let (r, chord) = (1.0_f64, 1.5e-3_f64);
        // The arc's series, `chord^3 / 24 r^2` past the chord, to a part in 1e12.
        let arc = chord + chord * chord * chord / (24.0 * r * r);
        for (length, chord_holds) in [(10.0, true), (1e5, false)] {
            let side = arc * length;
            assert_eq!(chord * (length + 2.0 * chord) >= side, chord_holds);
            let got = crescent_area(Some(r), chord, length);
            assert!(side <= got && got <= side + 2.1 * chord * chord, "{length}");
        }
    }
}
