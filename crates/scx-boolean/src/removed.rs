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
use scx_num::vector3d::{Point3, Vec3};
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

/// The pairs of `lone` pieces not among the coincident pairs `paired`, each asked once: at all
/// its pieces' vertices, its area bounded by the larger of its two sides' pieces' areas
/// summed (the film lies under the pieces of each side; PF2887: an opened bore's two pieces
/// either side of its seam under one piece of a hole's end).
fn lone_asks<'f>(lone: &[Lone], paired: &[[FaceId; 2]]) -> Vec<Ask<'f>> {
    let mut asks: Vec<(Ask<'f>, [f64; 2])> = Vec::new();
    for l in lone.iter().filter(|l| !paired.contains(&l.faces)) {
        let at = l.at.iter().map(|&p| (None, Some(p)));
        let i = usize::from(!l.of_a);
        if let Some((ask, sums)) = asks.iter_mut().find(|(a, _)| a.faces == l.faces) {
            ask.at.extend(at);
            if let Some(s) = sums.get_mut(i) {
                *s += l.area;
            }
            continue;
        }
        let mut sums = [0.0; 2];
        if let Some(s) = sums.get_mut(i) {
            *s = l.area;
        }
        let ask = Ask {
            faces: l.faces,
            same: None,
            film: 0.0,
            at: at.collect(),
            area: Area::Bound(0.0),
        };
        asks.push((ask, sums));
    }
    asks.into_iter()
        .map(|(mut ask, [a, b])| {
            ask.area = Area::Bound(a.max(b));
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
    /// An upper bound on its area, in mm², on `a`'s surface (infinite where no bound is
    /// claimed).
    pub(crate) area: f64,
}

/// Every touch point and tangent section of `ff` where the exact surfaces cross, leaving a
/// lens between them thinner than the resolution, and the selection under `rule` leaves
/// the lens out: a solid between two voids ([`Removal::Opened`]), or a void between two
/// solids ([`Removal::Closed`]). Stage 4 reads each contact as the surfaces touching and
/// keeps each face on its own surface, so the lens is not in the result. A lens whose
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
/// `2 pi |s| / sqrt(k1 k2)`, or along a section the band `2 sqrt(2 |s| / k)` wide over the
/// section's length (its offset read at its middle and ends, the widest taken). The
/// footprint is the second-order one: exact for the analytic pairs (each surface's sagitta
/// past second order adds to the bend it starts with, so the lens is no wider), a model
/// elsewhere (`coord/test-gaps.md`, PF2819).
///
/// Its work is nothing for a contact whose lens would not be left out either way; else
/// two feet (six at a section), and three normal curvatures per surface where the offset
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
    let touches = ff.touches.iter().map(|t| (t.faces, t.at, None));
    let tangents = ff
        .sections
        .iter()
        .filter(|s| s.contact == scx_ssi::analytic::Contact::Tangent)
        .map(|s| (s.faces, s.curve.point(s.t.mid()), Some(s)));
    let mut out = Vec::new();
    for (faces, at, section) in touches.chain(tangents) {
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
        let how = |s: f64, toward: bool| {
            let [below, between, above] = slab(labels, cells, b_back, s, toward);
            let solid = |m| (rule.solid)(m);
            match (solid(below), solid(between), solid(above)) {
                (false, true, false) => Some(Removal::Opened),
                (true, false, true) => Some(Removal::Closed),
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
        let across = section.and_then(|sec| {
            sec.curve
                .tangent_dir(sec.t.mid(), Approach::Above)
                .map(scx_num::math::UnitVec3::as_vec)
        });
        if section.is_some() && across.is_none() {
            continue;
        }
        if !may_lens(face_a.surface(), face_b.surface(), at, across, &how) {
            continue;
        }
        // perf: two feet per contact (six at a tangent section) and six normal curvatures,
        // only where the selection would leave a lens out one way or the other and the
        // closed forms do not rule a lens out (PF2819).
        let Some(read) = read_at(face_a, face_b, at, budget, stop)? else {
            continue;
        };
        let s = read.s;
        if s.abs() <= feet_rounding([face_a, face_b], at) {
            continue;
        }
        let Some(how) = how(s, read.na.dot(read.nb) > 0.0) else {
            continue;
        };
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
        let area = match section {
            None => {
                let Some(t1) = square_to(read.na) else {
                    continue;
                };
                let t2 = read.na.cross(t1);
                let (Some(k11), Some(k22), Some(k33)) = (
                    rel(t1),
                    rel(t2),
                    rel((t1 + t2) * core::f64::consts::FRAC_1_SQRT_2),
                ) else {
                    continue;
                };
                let k12 = k33 - 0.5 * (k11 + k22);
                let mean = 0.5 * (k11 + k22);
                let gap = (0.25 * (k11 - k22) * (k11 - k22) + k12 * k12).sqrt();
                let (k1, k2) = (mean + gap, mean - gap);
                // Both principal values bend against `s`: the surfaces cross all round.
                if !(s * k1 < 0.0 && s * k2 < 0.0) {
                    continue;
                }
                2.0 * core::f64::consts::PI * s.abs() / (k1 * k2).sqrt() * (1.0 + gamma(16))
            }
            Some(sec) => {
                let Some(tangent) = sec.curve.tangent_dir(sec.t.mid(), Approach::Above) else {
                    continue;
                };
                let across = read.na.cross(tangent.as_vec());
                let Some(k) = rel(across) else {
                    continue;
                };
                if s * k >= 0.0 {
                    continue;
                }
                // The widest the lens stands along the line: its offset at the ends too,
                // where they bend the same way.
                let mut widest = s.abs();
                for t in [sec.t.min(), sec.t.max()] {
                    let p = sec.curve.point(t);
                    if let Some(r) = read_at(face_a, face_b, p, budget, stop)?
                        && r.s * s > 0.0
                    {
                        widest = widest.max(r.s.abs());
                    }
                }
                let length = sec
                    .curve
                    .length_bracket(sec.t, ops.a.resolution().zone().mm())
                    .map_or(f64::INFINITY, |b| b.upper);
                2.0 * (2.0 * widest / k.abs()).sqrt() * length * (1.0 + gamma(16))
            }
        };
        out.push(Lens {
            faces,
            uv: read.uv,
            how,
            area,
        });
    }
    Ok(out)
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
