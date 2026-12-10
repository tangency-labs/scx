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
use scx_brep::{Face, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::certified::gamma;
use scx_num::extent2d::Extent2d;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_nurbs::Approach;
use scx_ssi::general::SharedRegion;
use scx_surface::Surface;

use crate::cells::{Labels, Rule};
use crate::classify::material_back;
use crate::error::{BooleanDefect, BooleanError};
use crate::faceface::{Coincidence, FaceFace};
use crate::geom::{Operands, Side, surface_foot};
use crate::guard::{feet_rounding, slab};

/// A coincident pair whose film the selection leaves out.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Film {
    /// `a`'s face, then `b`'s.
    pub(crate) faces: [FaceId; 2],
    /// How the result leaves it out.
    pub(crate) how: Removal,
    /// An upper bound on its area, in mm²: of the pair's shared region on `a`'s surface.
    pub(crate) area: f64,
}

/// A pair stage 4 did not find coincident whose faces classification still read as one
/// place: a piece of one operand's face, bounded by no section, lying on a face of the
/// other within coincidence ([`crate::classify::Classes::lying`]; a tool top tilted a hair
/// under the plate's, `PF2740`'s film). Asked at its piece's vertices, which lie on the
/// piece's surface; `area` bounds the piece's.
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Lone {
    /// `a`'s face, then `b`'s.
    pub(crate) faces: [FaceId; 2],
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
/// Its work is nothing for a pair whose film would not be left out either way; else one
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
) -> Result<Vec<Film>, BooleanError> {
    let mut out: Vec<Film> = Vec::new();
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
        .chain(
            lone.iter()
                .filter(|l| !paired.contains(&l.faces))
                .map(|l| Ask {
                    faces: l.faces,
                    same: None,
                    film: 0.0,
                    at: l.at.iter().map(|&p| (None, Some(p))).collect(),
                    area: Area::Bound(l.area),
                }),
        );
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
        if [1.0, -1.0]
            .into_iter()
            .all(|s| towards.iter().all(|&t| how(s, t).is_none()))
        {
            continue;
        }
        // perf: one foot on `b`'s face per point asked (and on `a`'s for a lone piece), only
        // where the selection would leave a film out one way or the other (PF2783).
        let mut ways: [Option<Removal>; 2] = [None, None];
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
        }
        let mut found = ways.into_iter().flatten().peekable();
        if found.peek().is_none() {
            continue;
        }
        let area = match ask.area {
            Area::Shared(c) => area(c, face_a),
            Area::Bound(a) => a,
        };
        let mut seen: Vec<Removal> = Vec::new();
        for how in found {
            if !seen.contains(&how) {
                seen.push(how);
                out.push(Film {
                    faces: ask.faces,
                    how,
                    area,
                });
            }
        }
    }
    Ok(out)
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
    /// A coincident pair's shared polygons ([`area`]).
    Shared(&'f Coincidence),
    /// A bound already found.
    Bound(f64),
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
     -> Result<Option<(Point3, scx_num::vector3d::Vec3)>, BooleanError> {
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
fn area(c: &Coincidence, face_a: Face<'_>) -> f64 {
    let surface = face_a.surface();
    let face_bound = || {
        face_a
            .uv_box()
            .map_or(f64::INFINITY, |b| area_over(surface, b))
    };
    let mut total = 0.0;
    for r in &c.shared {
        let piece = match r {
            SharedRegion::Polygon(o) => Extent2d::hull(o.on_a.iter().copied())
                .and_then(|b| element(surface, b))
                .map(|e| e * shoelace(&o.on_a)),
            SharedRegion::InBothFaces(_) => None,
        };
        match piece {
            Some(a) => total += a,
            None => return face_bound(),
        }
    }
    total * (1.0 + gamma(4))
}

/// An upper bound on the area of `surface` over the uv box `b`: the box's area times the
/// largest area element over it ([`Surface::normal_over`], certified); infinite where that
/// cannot be enclosed (no bound is claimed).
pub(crate) fn area_over(surface: &Surface, b: Extent2d) -> f64 {
    element(surface, b).map_or(f64::INFINITY, |e| {
        e * b.x_interval().length() * b.y_interval().length() * (1.0 + gamma(4))
    })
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
