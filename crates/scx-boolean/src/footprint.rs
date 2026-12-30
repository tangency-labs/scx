// Written for solidcorex. Apache-2.0.
//! PF7541: the most volume a film between two faces read as one place can hold, for the bound
//! the result records on a film it leaves out ([`scx_brep::Removed::bound`]).
//!
//! The film's area is read on one of its faces, and walls that lean carry it wider on the
//! other: a pocket 39 wide where its walls meet a plate's underside, cut to a floor under the
//! resolution short of it, leaves out more than the floor's area times the web's thickness.
//! So the footprint is bounded across the whole thickness.
//!
//! Proof. Let `P` be what the two faces share, over one of them, and `K` the lump left out, no
//! higher than `deep` off that face. Take a line along the film's normal (a radius, for a film on
//! a cylinder or a ball) and a stretch of it in `K`. It ends on `K`'s boundary: on both faces, and
//! then it is over `P`, or at one end at least on something else in the film, and then it is over
//! what that shows the face. So `K` lies over `P` and those shadows, and its volume is no more than
//! `P`'s area times the most the faces part over `P`, and the shadows' areas times `deep`.
//! Nothing is asked of where walls meet, of how many branches a wall has in the film, or of
//! stretches where a wall leaves the film and comes back: each is in its wall's shadow.
//!
//! That something else is one of two kinds.
//! - A face that lies as the film does ([`along`]): a shelf past a step, or more of the plate.
//!   It ends at its own edges, and shows the film its trimmed area.
//! - Any other, a wall. Its trim does not bound `K`: a gap closed under a post, and as much the
//!   web opened under a pocket, goes on along the post's or the pocket's walls to the other face,
//!   past the edge they end at. So a wall is read as its whole surface, wherever `K` can be.
//!
//! Where `K` can be. The result keeps the edges the two faces have in the film, and no film is left
//! between two things of which neither is there: `K` lies over the two faces and the shelves it goes
//! on over. So within the box `all` round those, grown by the film, every wall's shadow is that of
//! its whole surface in `all`, and no trim, no travel of a wall's end and no corner's path is asked
//! for. All of `K`'s shadow is also no more than what `all` itself shows the face ([`shown_by`]).
//! Each figure compared is a bound for the same region, the whole of `all`.
//!
//! Which faces: `K` is in one piece, so what it lies over is a chain from `P`, each link touching
//! one before. A shelf is a link where its box comes on the chain's, whatever stands between: a
//! step square to the film has no shadow and does not end the chain. A wall is a link where its
//! surface, run on, comes on the chain's box. All faces of both operands are asked, until no more
//! are found.
//!
//! A wall's shadow ([`by_lean`]) is the integral over the heights of `cot` of its angle to the face
//! along its level line there. The level lines of a plane, a cylinder, a cone or a ball over a
//! flat face are convex, so those within a box of diagonal `D` are at most `pi D` long, both
//! branches of a closed one counted; a flat wall's is straight, at most `D`. Where a rod lies
//! along the face the lean has no bound, and the shadow is read square to its axis instead, both
//! its sides, over all of its length in the box: at a height where it only touches the face it
//! can lie in the film anywhere along that.
//!
//! All of this is read on `a`'s face, where `P`'s area is known: moved to `b`'s it would grow by the
//! angle between them. On a cone or a torus (PF7597) the lines are the surface's own normals, and
//! its walls are read in cells ([`sheet`]).
//!
//! `deep` past `P`. Where nothing in the film shows the face anything, `K` is over `P` alone, and
//! how far the two part over that is read. Where something does, how far they part there too is
//! asked: two planes by their tilt, two of one round kind in closed form ([`parting`]). For any
//! other pair, and one that parts by more than the walls are looked for in, neither is known. What
//! is stated then is the same sum at the thickness the pair has over `P`: an estimate, short where
//! the two part farther over a wall's shadow, and tagged so ([`Owed::FilmLocal`], [`Amount`]).
//!
//! Where no such sum is read, what is stated is an estimate too: that of the film read on its other
//! face, else the shared area times the thickness. So for one whose first face is a net, or bends
//! too sharply for the film, and one between planes square to each other, whose heights run along the
//! second. No walls are in the last. An estimate as well is any film beside a closed net whose box
//! may leave out a part at its cut ([`cut_short`]).
//!
//! `P` is read on the first face, so an area measured on `b`'s is asked with the operands turned
//! about ([`lump_volume`], [`Shared::on_b`]): moved to `a`'s it is no bound.

use core::f64::consts::PI;

use scx_brep::op::{Removal, Removed};
use scx_brep::{Brep, Draft, Face, FaceId};
use scx_num::cert::{Basis, Owed};
use scx_num::certified::gamma;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::frame::Frame;
use scx_num::interval::Ivl;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Cylinder, Surface};

use crate::geom::Operands;
use crate::guard::feet_rounding;

mod sheet;

/// What a film's two faces share, over one of them.
#[derive(Debug, Clone, Default)]
pub(crate) struct Shared {
    /// An upper bound on its area.
    pub(crate) area: f64,
    /// Their corners in the first face's uv, where the pieces are polygons there.
    pub(crate) corners: Vec<Point2>,
    /// Whether the area is measured on `b`'s face, not `a`'s. It has no corners then.
    pub(crate) on_b: bool,
}

/// What a record states of the volume of a film left out.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Amount {
    /// The volume, mm3: an upper bound, or an estimate where `owed` names a debt.
    pub(crate) mm3: f64,
    /// Why it is no bound ([`Removed::owed`]).
    pub(crate) owed: Option<Owed>,
}

impl Amount {
    /// The same, no less than `mm3`.
    pub(crate) fn at_least(self, mm3: f64) -> Self {
        Self {
            mm3: self.mm3.max(mm3),
            ..self
        }
    }

    /// Records on `draft` a feature left out as `how`, `area` of it, of this volume. The body notes
    /// a debt too, so the result's warnings name it.
    pub(crate) fn note(self, draft: &mut Draft, how: Removal, area: f64) {
        draft.note_removed(Removed {
            how,
            area,
            bound: self.mm3,
            owed: self.owed,
        });
        if let Some(owed) = self.owed {
            draft.note(Basis::Sampled { owed });
        }
    }
}

/// The volume of the film between `faces` (`a`'s, then `b`'s) over `shared`:
/// its whole footprint times the most its sides stand apart, no less than the resolution. An upper
/// bound, or tagged an estimate where the most is not known over all of it (module docs). Infinite
/// where a face of the operands has no box, only: such a bound is true but cannot be saved, as
/// `scx-record` refuses to read one back (no case known).
/// `toward`: as [`crate::guard::pair_depth`]'s.
///
/// perf: one box test per face of both operands, again for each round that finds more of them near
/// the film, and for each near it a closed form; `CELLS^2` boxes and normals for a shelf, and
/// for a torus or a rod no closed form reads. On a cone or a torus the cells of [`sheet::near`] for
/// each wall near it; where no sum is read, all of that again on the other face. Only for a film left
/// out.
pub(crate) fn film_volume(
    ops: Operands<'_>,
    faces: [FaceId; 2],
    shared: &Shared,
    toward: Option<Vec3>,
) -> Amount {
    volume(ops, faces, shared, toward, ops.a.resolution().zone().mm())
}

/// [`film_volume`] of a film taken no thinner than `least`.
fn volume(
    ops: Operands<'_>,
    faces: [FaceId; 2],
    shared: &Shared,
    toward: Option<Vec3>,
    least: f64,
) -> Amount {
    if shared.on_b {
        let first = Shared {
            on_b: false,
            ..shared.clone()
        };
        let [fa, fb] = faces;
        return volume(turned(ops), [fb, fa], &first, toward.map(|u| -u), least);
    }
    let (Some(a), Some(b)) = (ops.a.face(faces[0]), ops.b.face(faces[1])) else {
        return Amount {
            mm3: f64::INFINITY,
            owed: None,
        };
    };
    // The pair was read as one place, so it stands within the reach it was read at.
    let depth = apart(a, b, shared)
        .unwrap_or_else(|| crate::guard::pair_depth(ops, faces, toward).min(reach(ops, [a, b])))
        .max(least);
    // Two planes part farther over what the footprint gains, by their tilt: the tangent, as the
    // height is read along `a`'s normal. Infinite for planes square to each other, no film.
    let tilt = match (a.surface(), b.surface()) {
        (Surface::Plane(p), Surface::Plane(q)) => {
            let (m, n) = (p.frame().z().as_vec(), q.frame().z().as_vec());
            (m.cross(n).length() + gamma(8)) / m.dot(n).abs()
        }
        _ => 0.0,
    };
    let over = shared.area * depth;
    let sum = |grown: Grown| {
        let gained = if grown.area > 0.0 {
            grown.area * grown.deep
        } else {
            0.0
        };
        let mm3 = ((over + gained) * grown.outward + grown.whole) * (1.0 + gamma(6));
        mm3.is_finite().then_some((mm3, grown.owed))
    };
    let short = cut_short(ops).then_some(Owed::FilmLocal);
    if let Some((mm3, owed)) = grown(ops, [a, b], shared, depth, tilt).and_then(sum) {
        return Amount {
            mm3,
            owed: owed.or(short),
        };
    }
    // The shared area is not `b`'s, nor are the corners in its uv: an estimate, whatever is known of
    // the rest.
    let other = Shared {
        area: shared.area,
        ..Shared::default()
    };
    let read = grown(turned(ops), [b, a], &other, depth, tilt).and_then(sum);
    Amount {
        mm3: read.map_or(over, |(mm3, _)| mm3),
        owed: Some(Owed::FilmLocal),
    }
}

/// `ops` with the second first.
const fn turned(ops: Operands<'_>) -> Operands<'_> {
    Operands { a: ops.b, b: ops.a }
}

/// Whether the box of a face may leave out a part of it: a closed net's, whose uv box is cut at the
/// period by a rounding's bar that grows with its parameters ([`Face::uv_cover`], PF7782). The boxes
/// here are of the uv box.
///
/// perf: for each net of the operands its cover, once per film.
fn cut_short(ops: Operands<'_>) -> bool {
    let mut faces = [ops.a, ops.b].into_iter().flat_map(Brep::faces);
    faces.any(|f| {
        matches!(f.surface(), Surface::Nurbs(_) | Surface::Procedural(_))
            && f.uv_cover() != f.uv_box()
    })
}

/// The most the faces `pair` (`a`'s, then `b`'s) part where they are read as one place: the
/// coincidence of all either records, its edges' and their ends' records with it (what stage 4 reads
/// them at is no more, [`crate::contact::pair_accuracy`]), and no less than the resolution.
pub(crate) fn reach(ops: Operands<'_>, [a, b]: [Face<'_>; 2]) -> f64 {
    ops.coincidence(a.rim_accuracy(), b.rim_accuracy())
        .max(ops.a.resolution().zone().mm())
}

/// The volume of the lumps left out between `faces` (`a`'s, then `b`'s), `areas` upper bounds on what
/// they cover of each, a lump in one of the two, and `deep` on how far they part over it, for the
/// records that know no more of its outline (PF7598). Each is a film: walls that lean carry it wider
/// as they do one ([`film_volume`], over all of the face its area is of), so its area times its
/// thickness is not enough. A bound or an estimate as that film's is. Never less than its area times
/// `deep`, nor than its area times the resolution.
///
/// perf: as [`film_volume`], once per record and face measured.
pub(crate) fn lump_volume(
    ops: Operands<'_>,
    faces: [FaceId; 2],
    areas: [f64; 2],
    deep: f64,
) -> Amount {
    let deep = deep.max(ops.a.resolution().zone().mm());
    let mut sum = Amount {
        mm3: 0.0,
        owed: None,
    };
    for (area, on_b) in areas.into_iter().zip([false, true]) {
        if area == 0.0 {
            continue;
        }
        let shared = Shared {
            area,
            corners: Vec::new(),
            on_b,
        };
        let one = volume(ops, faces, &shared, None, deep);
        sum.mm3 = (sum.mm3 + one.mm3) * (1.0 + gamma(1));
        sum.owed = sum.owed.or(one.owed);
    }
    sum
}

/// Two areas of one lump, on `a`'s face and on `b`'s, as [`lump_volume`] takes it: the smaller alone.
pub(crate) fn smaller([a, b]: [f64; 2]) -> [f64; 2] {
    if b < a { [0.0, b] } else { [a, 0.0] }
}

/// The most two planes stand apart over the shared polygons, along `a`'s normal, with its
/// rounding: an affine height is largest at a corner. `None` for any other pair, or with no
/// polygon.
fn apart(a: Face<'_>, b: Face<'_>, shared: &Shared) -> Option<f64> {
    let (Surface::Plane(p), Surface::Plane(q)) = (a.surface(), b.surface()) else {
        return None;
    };
    let n = q.frame().z().as_vec();
    let lean = n.dot(p.frame().z().as_vec()).abs();
    shared
        .corners
        .iter()
        .map(|&uv| {
            let at = p.point(uv);
            (at - q.frame().origin()).dot(n).abs() / lean + feet_rounding([a, b], at)
        })
        .reduce(f64::max)
}

/// What a footprint gains across a film.
struct Grown {
    /// The area gained: the shadows of the walls in the film, summed.
    area: f64,
    /// The most the film is thick over it.
    deep: f64,
    /// The most an area on `a` grows moved off it by the film's thickness.
    outward: f64,
    /// The volume of what no area is stated for ([`sheet::growth`]).
    whole: f64,
    /// Whether `deep` is only the pair's own thickness over what it shares.
    owed: Option<Owed>,
}

/// The most the wall of the first rod parts from the second's over the heights `[lo, hi]` of its own axis
/// ([`parting`]'s proof), with its rounding.
pub(crate) fn rods_part([c, w]: [&Cylinder; 2], [lo, hi]: [f64; 2]) -> f64 {
    let [on, of] = [c, w].map(|x| (x.frame().origin(), x.frame().z().as_vec()));
    let off = |v: f64| scx_ssi::analytic::axis_off(of, on, Ivl::from(v)).hi;
    let e = off(lo).max(off(hi));
    let (z, y) = (on.1, of.1);
    let (r, s) = (c.radius().mm(), w.radius().mm());
    let sin = z.cross(y).length() + gamma(8);
    let cos = (1.0 - sin * sin).max(0.0).sqrt();
    (r - s).abs() + e + (s + e) * (1.0 / cos - 1.0)
}

/// The most two surfaces of one round kind part anywhere beside the box `all`, from the first; `None`
/// for any other pair.
///
/// Proof. From a point of `a`'s axis (or centre) `e` off `b`'s, a line square to it meets `b`'s rod or
/// ball no nearer than `r - e` and no farther than `(r + e) / cos`, `cos` of the axes' angle. How far
/// one axis stands off the other is convex along it, so most at an end of the stretch. Two cones about
/// one line part at each height by no more than their radii there, a difference linear in the height;
/// two rings by no more than their centre circles do, and their tubes' radii.
fn parting(a: &Surface, b: &Surface, all: &Extent3d) -> Option<f64> {
    let size = |x: Vec3| x.length() + size_of(all);
    let one = |a: &Frame, b: &Frame| {
        let from = b.origin() - a.origin();
        let z = a.z().as_vec();
        (z.cross(b.z().as_vec()).length() <= gamma(8)
            && from.cross(z).length() <= gamma(12) * size(from))
        .then(|| from.dot(z))
    };
    let far = match (a, b) {
        (Surface::Cylinder(c), Surface::Cylinder(w)) => {
            rods_part([c, w], stretch(c.frame(), all)) + gamma(16) * size_of(all)
        }
        (Surface::Sphere(c), Surface::Sphere(w)) => {
            let from = c.frame().origin() - w.frame().origin();
            (c.radius().mm() - w.radius().mm()).abs() + from.length() + gamma(16) * size(from)
        }
        (Surface::Cone(c), Surface::Cone(w)) => {
            let up = one(c.frame(), w.frame())?;
            let turned = c.frame().z().as_vec().dot(w.frame().z().as_vec()).signum();
            let apart = |v: f64| {
                let (k, m) = (c.slope() * v, w.slope() * turned * (v - up));
                let sum = c.radius().mm() + k.abs() + w.radius().mm() + m.abs();
                (c.radius().mm() + k - w.radius().mm() - m).abs() + gamma(16) * sum
            };
            let [lo, hi] = stretch(c.frame(), all);
            let from = w.frame().origin() - c.frame().origin();
            apart(lo).max(apart(hi)) + gamma(16) * size(from) * (1.0 + c.slope().abs())
        }
        (Surface::Torus(c), Surface::Torus(w)) => {
            let up = one(c.frame(), w.frame())?;
            let from = w.frame().origin() - c.frame().origin();
            (c.major().mm() - w.major().mm()).abs()
                + (c.minor().mm() - w.minor().mm()).abs()
                + up.abs()
                + gamma(16) * (size(from) + c.major().mm() + w.major().mm())
        }
        _ => return None,
    };
    Some(far * (1.0 + gamma(8)))
}

/// What the footprint `shared` gains over a film between `pair` that is `depth` thick over it,
/// and thicker by `tilt` for each unit of length away from it (module docs). `None` where nothing
/// here bounds it.
fn grown(
    ops: Operands<'_>,
    pair: [Face<'_>; 2],
    shared: &Shared,
    depth: f64,
    tilt: f64,
) -> Option<Grown> {
    let [a, b] = pair;
    let on = a.surface();
    if matches!(on, Surface::Nurbs(_) | Surface::Procedural(_)) {
        return None;
    }
    let bent = matches!(on, Surface::Cone(_) | Surface::Torus(_));
    let first = Extent2d::hull(shared.corners.iter().copied())
        .and_then(|uv| a.surface().box_over(uv))
        .or_else(|| a.bounding_box());
    // `K` lies over the two faces and the shelves (module docs), all of them in the operands' own
    // boxes: no place of it is farther from the shared region than their hull is across. Past
    // `most` it is not thick anywhere, whatever box the rounds below have come to.
    let room = [ops.a, ops.b].into_iter().flat_map(Brep::faces);
    let room = room
        .map(Face::bounding_box)
        .reduce(|x, y| Some(x?.union(y?)))
        .flatten();
    let planes = matches!((on, b.surface()), (Surface::Plane(_), Surface::Plane(_)));
    let parts = room.and_then(|x| parting(on, b.surface(), &x));
    // Walls are looked for within twice the thickness, so a pair that parts by no more is read so.
    let past = if planes {
        Some(depth)
    } else {
        parts.filter(|&p| p <= 2.0 * depth).map(|p| p.max(depth))
    };
    let most = room.map_or(f64::INFINITY, |x| {
        (depth + tilt * x.size().length()) * (1.0 + gamma(8))
    });
    // Thicker is wider: the box the film can reach is grown by four times `deep` on each side, so
    // with the same walls in it, its diagonal grows by `8 3^(1/2)` times what `deep` does at most,
    // and the thickness read there by `feed` times that. Each round takes the sum of all that
    // would follow (`1 / (1 - feed)`, no more than `1 + 2 feed` up to a half), so there is another
    // only where one more face has come into the box, and those are finitely many. From a tilt of
    // `1 / (16 3^(1/2))`, two degrees, that sum is large or there is none: `most` is taken at once.
    let feed = 8.0 * 3.0_f64.sqrt() * tilt;
    let mut deep = past.unwrap_or(depth);
    let owed = past.is_none().then_some(Owed::FilmLocal);
    loop {
        let band = 2.0 * deep;
        let (outward, whole) = if bent {
            sheet::growth(on, band)?
        } else {
            (outward(on, band), 0.0)
        };
        let (area, far) = shadows(ops, [a, b], first, band);
        if area <= 0.0 {
            return Some(Grown {
                area: 0.0,
                deep: depth,
                outward,
                whole,
                owed: None,
            });
        }
        let reached = if tilt > 0.0 { depth + tilt * far } else { deep };
        let enough = reached <= deep || deep >= most;
        if enough || !reached.is_finite() {
            let deep = if enough { deep } else { reached };
            return Some(Grown {
                area,
                deep,
                outward,
                whole,
                owed,
            });
        }
        let next = (deep + (reached - deep) * (1.0 + 2.0 * feed)) * (1.0 + gamma(32));
        deep = if feed <= 0.5 { next.min(most) } else { most };
    }
}

/// The most an area on `on` grows moved off it by `band`.
fn outward(on: &Surface, band: f64) -> f64 {
    match on {
        Surface::Cylinder(c) => 1.0 + band / c.radius().mm(),
        Surface::Sphere(s) => (1.0 + band / s.radius().mm()) * (1.0 + band / s.radius().mm()),
        _ => 1.0,
    }
}

/// The shadows of what lies within `band` of `pair`'s first face beside `first`, the shared
/// region's box, summed, and how far across the box of all the film can reach is (module docs).
/// Infinite where a face has no box.
fn shadows(
    ops: Operands<'_>,
    pair: [Face<'_>; 2],
    first: Option<Extent3d>,
    band: f64,
) -> (f64, f64) {
    let unknown = (f64::INFINITY, f64::INFINITY);
    let on = pair[0].surface();
    let past = 2.0 * band;
    let grown = |x: Option<Extent3d>| x.and_then(|x| x.expanded(past));
    let (Some(mut near), Some(a), Some(b)) = (
        grown(first),
        grown(pair[0].bounding_box()),
        grown(pair[1].bounding_box()),
    ) else {
        return unknown;
    };
    // Where the film can be at all; `near` is where it is known to go, all of `all` once a wall
    // that leans is in it, as nothing says how far along the faces that takes it.
    let mut all = a.union(b).union(near);
    let mut rest: Vec<(Face<'_>, Extent3d)> = Vec::new();
    for (body, own) in [(ops.a, pair[0].id()), (ops.b, pair[1].id())] {
        for face in Brep::faces(body).filter(|f| f.id() != own) {
            let Some(its) = face.bounding_box() else {
                return unknown;
            };
            if !clear(on, &its, band) {
                rest.push((face, its));
            }
        }
    }
    let (mut shelves, mut walls) = (0.0_f64, Vec::new());
    loop {
        let (mut left, mut more) = (Vec::new(), false);
        for (face, its) in rest {
            let surface = face.surface();
            if along(on, surface, &its) {
                if near.are_disjoint(&its, past) {
                    left.push((face, its));
                    continue;
                }
                shelves += trimmed(on, face, &its, band);
            } else {
                if by_lean(on, surface, band, &all).is_some_and(|x| x <= 0.0) {
                    // Square to the film: it shows it nothing here, and ends no chain. Asked
                    // again where the box grows.
                    left.push((face, its));
                    continue;
                }
                if all.are_disjoint(&its, past) || clear(surface, &near, past) {
                    left.push((face, its));
                    continue;
                }
                walls.push(surface);
            }
            more = true;
            all = all.union(its);
            near = if walls.is_empty() {
                near.union(its)
            } else {
                all
            };
        }
        rest = left;
        if !more {
            break;
        }
    }
    let seen: f64 = walls.iter().map(|w| run_on(on, w, &all, band)).sum();
    let sum = (shelves + seen) * (1.0 + gamma(walls.len() + 4));
    // A sum that is no number is not nothing: `min` then gives what the whole box shows.
    let sum = if sum <= 0.0 {
        0.0
    } else {
        sum.min(shown_by(on, &near))
    };
    (sum, near.size().length())
}

/// Whether `face`, a surface trimmed in the box `its`, lies as the film on `on` does, all of it at
/// one height to the rounding: it ends where it is trimmed, and is no wall of the film.
fn along(on: &Surface, face: &Surface, its: &Extent3d) -> bool {
    let size = |x: Vec3| x.length() + size_of(its);
    match (on, face) {
        (Surface::Plane(p), Surface::Plane(q)) => {
            let turn = p.frame().z().as_vec().cross(q.frame().z().as_vec());
            turn.length() <= gamma(8)
        }
        (Surface::Cylinder(c), Surface::Cylinder(w)) => {
            let z = c.frame().z().as_vec();
            let from = w.frame().origin() - c.frame().origin();
            z.cross(w.frame().z().as_vec()).length() <= gamma(8)
                && from.cross(z).length() <= gamma(12) * size(from)
        }
        (Surface::Sphere(s), Surface::Sphere(w)) => {
            let from = w.frame().origin() - s.frame().origin();
            from.length() <= gamma(12) * size(from)
        }
        (Surface::Cone(c), Surface::Cone(w)) => {
            let (z, y) = (c.frame().z().as_vec(), w.frame().z().as_vec());
            let from = w.frame().origin() - c.frame().origin();
            let (k, m) = (c.slope(), w.slope() * z.dot(y).signum());
            z.cross(y).length() <= gamma(8)
                && from.cross(z).length() <= gamma(12) * size(from)
                && (k - m).abs() <= gamma(8) * k.abs()
        }
        (Surface::Torus(t), Surface::Torus(w)) => {
            let from = w.frame().origin() - t.frame().origin();
            let turn = t.frame().z().as_vec().cross(w.frame().z().as_vec());
            let (r, s) = (t.major().mm(), w.major().mm());
            turn.length() <= gamma(8)
                && from.length() <= gamma(12) * size(from)
                && (r - s).abs() <= gamma(8) * r
        }
        _ => false,
    }
}

/// What all of the box `x` shows `on`, at most: an upper bound on any footprint in it.
fn shown_by(on: &Surface, x: &Extent3d) -> f64 {
    let area = match on {
        Surface::Plane(p) => {
            let (n, s) = (p.frame().z().as_vec(), x.size());
            n.x.abs() * s.y * s.z + n.y.abs() * s.z * s.x + n.z.abs() * s.x * s.y
        }
        Surface::Cylinder(c) => {
            let [lo, hi] = stretch(c.frame(), x);
            2.0 * PI * c.radius().mm() * (hi - lo)
        }
        Surface::Sphere(s) => 4.0 * PI * s.radius().mm() * s.radius().mm(),
        Surface::Cone(c) => {
            // Its two ends' greater circle all the way: more than the side has, across the apex too.
            let [lo, hi] = stretch(c.frame(), x);
            let r = |v: f64| (c.radius().mm() + c.slope() * v).abs();
            let (_, cos) = scx_num::fmath::sin_cos(c.half_angle());
            2.0 * PI * r(lo).max(r(hi)) * (hi - lo) / cos
        }
        Surface::Torus(t) => 4.0 * PI * PI * t.major().mm() * t.minor().mm(),
        _ => f64::INFINITY,
    };
    area * (1.0 + gamma(12))
}

/// Whether all of `wall`, a box, stays more than `band` off `on`.
fn clear(on: &Surface, wall: &Extent3d, band: f64) -> bool {
    // A point's distance from any of these changes by no more than the point moves. `size`: of what
    // it was computed from.
    let beyond = |d: f64, size: f64| {
        let half = 0.5 * wall.size().length();
        d > (half + band) * (1.0 + gamma(8)) + gamma(16) * size
    };
    let off = |rho: f64, r: f64| beyond((rho - r).abs(), rho + r);
    match on {
        Surface::Plane(p) => {
            let [lo, hi] = wall.span_along(p.frame().origin(), p.frame().z().as_vec());
            lo > band || hi < -band
        }
        Surface::Cylinder(c) => {
            let from = wall.mid() - c.frame().origin();
            off(from.cross(c.frame().z().as_vec()).length(), c.radius().mm())
        }
        Surface::Sphere(s) => off((wall.mid() - s.frame().origin()).length(), s.radius().mm()),
        Surface::Cone(c) => {
            // From the two lines the cone cuts the plane through the axis and the point in.
            let from = wall.mid() - c.frame().origin();
            let z = c.frame().z().as_vec();
            let r = c.radius().mm() + c.slope() * from.dot(z);
            let (_, cos) = scx_num::fmath::sin_cos(c.half_angle());
            let size = from.length() * (1.0 + c.slope().abs()) + c.radius().mm();
            beyond((from.cross(z).length() - r.abs()).abs() * cos, size)
        }
        Surface::Torus(t) => {
            let from = wall.mid() - t.frame().origin();
            let z = t.frame().z().as_vec();
            let aside = from.cross(z).length() - t.major().mm();
            let d = scx_num::fmath::hypot(aside, from.dot(z));
            let size = from.length() + t.major().mm() + t.minor().mm();
            beyond((d - t.minor().mm()).abs(), size)
        }
        _ => false,
    }
}

/// The most larger an area is over `on`, a plane, a cylinder or a ball, than where it lies, within
/// `band` of it.
fn inward(on: &Surface, band: f64) -> f64 {
    let by = |r: f64| {
        if band < r {
            1.0 / (1.0 - band / r)
        } else {
            f64::INFINITY
        }
    };
    match on {
        Surface::Cylinder(c) => by(c.radius().mm()),
        Surface::Sphere(s) => by(s.radius().mm()) * by(s.radius().mm()),
        _ => 1.0,
    }
}

/// An upper bound on the area over `on` of what of all of the surface `wall`, whatever its trim,
/// lies in the box `all` and within `band` of `on`; infinite where none is known.
fn run_on(on: &Surface, wall: &Surface, all: &Extent3d, band: f64) -> f64 {
    if matches!(on, Surface::Cone(_) | Surface::Torus(_)) {
        return sheet::near(on, wall, all, band).unwrap_or(f64::INFINITY);
    }
    let area = by_lean(on, wall, band, all).or_else(|| match wall {
        // No more than all of it.
        Surface::Sphere(s) => Some(4.0 * PI * s.radius().mm() * s.radius().mm()),
        Surface::Torus(_) => {
            Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).and_then(|uv| in_cells(on, wall, uv, band))
        }
        Surface::Cylinder(w) => {
            let [lo, hi] = stretch(w.frame(), all);
            let round = 2.0 * PI * w.radius().mm() * (1.0 + gamma(4));
            Extent2d::from_bounds(0.0, lo, round, hi).and_then(|uv| in_cells(on, wall, uv, band))
        }
        _ => None,
    });
    area.map_or(f64::INFINITY, |a| a * inward(on, band) * (1.0 + gamma(8)))
}

/// The same of a face that lies along `on`, as it is trimmed in the box `its`. Where its cells
/// cannot be enclosed, twice the square of its box's diagonal: a convex surface in a box has no more
/// area than the box.
fn trimmed(on: &Surface, face: Face<'_>, its: &Extent3d, band: f64) -> f64 {
    let area = face
        .uv_cover()
        .and_then(|uv| in_cells(on, face.surface(), uv, band))
        .unwrap_or_else(|| 2.0 * its.size().dot(its.size()));
    area * inward(on, band) * (1.0 + gamma(8))
}

/// [`run_on`] in closed form, `over` its box and before its growth over a round `on`, rounded up;
/// `None` where the wall's angle to `on` has no bound here and it is no rod along it. Of all of
/// the wall in `over`: whether a trim or something wider is asked is the caller's.
fn by_lean(on: &Surface, wall: &Surface, band: f64, over: &Extent3d) -> Option<f64> {
    let size = over.size().length();
    // The shadow of a wall whose unit normal's part along the film's is `cos` at most and whose
    // level lines within the box are `turns` times its diagonal long. `band` either side of the face.
    let leaning = |cos: f64, turns: f64| {
        // A product of two rounded unit normals: none where the wall stands square.
        let cos = if cos <= gamma(8) { 0.0 } else { cos + gamma(8) };
        let sin = (1.0 - cos * cos).max(0.0).sqrt();
        (sin > 0.0).then(|| 2.0 * band * cos / sin * turns * size * (1.0 + gamma(12)))
    };
    let least = |x: Option<f64>, y: f64| Some(x.map_or(y, |x| x.min(y)));
    match (on, wall) {
        (Surface::Plane(p), Surface::Plane(w)) => leaning(
            p.frame().z().as_vec().dot(w.frame().z().as_vec()).abs(),
            1.0,
        ),
        (Surface::Plane(p), Surface::Cylinder(w)) => {
            let (n, z) = (p.frame().z().as_vec(), w.frame().z().as_vec());
            // Square to the axis the section is a circle, whose heights along the plane's
            // normal are `up` of those in its own plane.
            let up = n.cross(z).length();
            let lean = leaning(up, PI);
            if up <= gamma(8) {
                return lean;
            }
            let high = off_axis(w, over, p.frame().origin(), n).mag();
            let side = round(w.radius().mm(), high / up, band / up);
            least(lean, 2.0 * side * run(w, over))
        }
        (Surface::Plane(p), Surface::Cone(w)) => {
            let (n, z) = (p.frame().z().as_vec(), w.frame().z().as_vec());
            let (sin, cos) = scx_num::fmath::sin_cos(w.half_angle());
            leaning(
                cos.abs() * n.cross(z).length() + sin.abs() * n.dot(z).abs(),
                // A section has a branch on each half of the cone.
                2.0 * PI,
            )
        }
        (Surface::Plane(p), Surface::Sphere(w)) => {
            let n = p.frame().z().as_vec();
            let r = w.radius().mm();
            let high = (w.frame().origin() - p.frame().origin()).dot(n).abs();
            let high = high + gamma(12) * (size_of(over) + r);
            // The whole ring between the two heights, or its lean along the part in the box.
            let ring = 4.0 * PI * (high + band) * band;
            let side = round(r, high, band);
            Some(ring.min(PI * size * side) * (1.0 + gamma(8)))
        }
        (Surface::Cylinder(c), Surface::Plane(w)) => {
            let (z, n) = (c.frame().z().as_vec(), w.frame().z().as_vec());
            // The normal's part along the radius to a point of the wall is no more than its part
            // square to the axis; and it is how far the axis stands off the wall beside the point,
            // over that radius: most at the least radius in the film.
            let off = off_axis(c, over, w.frame().origin(), n);
            // Farther off all of the axis beside the box than the film is from it: not in the film.
            if off.mig() > (c.radius().mm() + band) * (1.0 + gamma(8)) {
                return Some(0.0);
            }
            let high = off.mag();
            let r = c.radius().mm() - band;
            let near = if r > 0.0 { high / r } else { f64::INFINITY };
            leaning(z.cross(n).length().min(near), PI)
        }
        (Surface::Cylinder(c), Surface::Cylinder(w)) => {
            let arcs = rods(c, w, band, over)?;
            Some(arcs * run(w, over))
        }
        (Surface::Sphere(s), Surface::Plane(w)) => {
            let n = w.frame().z().as_vec();
            let from = s.frame().origin() - w.frame().origin();
            let (high, slack) = (from.dot(n).abs(), gamma(12) * from.length());
            // Farther off the centre than the film is: not in it.
            if high - slack > (s.radius().mm() + band) * (1.0 + gamma(8)) {
                return Some(0.0);
            }
            let high = high + slack;
            // At the least radius in the film.
            let r = s.radius().mm() - band;
            if r <= 0.0 {
                None
            } else {
                leaning(high / r, PI)
            }
        }
        _ => None,
    }
}

/// How long the part of `rod` in the box `over` is along its axis.
fn run(rod: &Cylinder, over: &Extent3d) -> f64 {
    let [lo, hi] = stretch(rod.frame(), over);
    (hi - lo) * (1.0 + gamma(4))
}

/// The stretch of the axis of `frame`, a rod's or a cone's, beside the box `over`, from its origin,
/// which may lie anywhere along it.
fn stretch(frame: &Frame, over: &Extent3d) -> [f64; 2] {
    let (o, z) = (frame.origin(), frame.z().as_vec());
    let [lo, hi] = over.span_along(o, z);
    // The corners' offsets from the origin are rounded, and multiplied out.
    let slack =
        gamma(8) * (Vec3::new(o.x, o.y, o.z).length() + lo.abs() + hi.abs() + size_of(over));
    [lo - slack, hi + slack]
}

fn size_of(b: &Extent3d) -> f64 {
    let (lo, hi) = (b.min(), b.max());
    Vec3::new(lo.x, lo.y, lo.z).length() + Vec3::new(hi.x, hi.y, hi.z).length()
}

/// How far the axis of `rod` stands off the plane through `at` square to `n`, signed, beside the box
/// `over`: linear along the axis, so between its ends of the [`stretch`]. Its rounding is in it.
fn off_axis(rod: &Cylinder, over: &Extent3d, at: Point3, n: Vec3) -> Ivl {
    let (o, z) = (rod.frame().origin(), rod.frame().z().as_vec());
    let i = |x: f64| Ivl::new(x, x);
    let base =
        (i(o.x) - i(at.x)) * i(n.x) + (i(o.y) - i(at.y)) * i(n.y) + (i(o.z) - i(at.z)) * i(n.z);
    let rise = i(z.x) * i(n.x) + i(z.y) * i(n.y) + i(z.z) * i(n.z);
    let [lo, hi] = stretch(rod.frame(), over);
    base + Ivl::new(lo, hi) * rise
}

/// How much of the circle of the rod `wall`, square to its axis, lies within `band` of the rod
/// `on` beside it, both its sides and wherever along the wall it is taken; `None` unless their axes are parallel to
/// within `band` over the wall's length.
///
/// Proof. Square to the axes, `d` apart, a point of the wall's circle at the angle `t` from the
/// line of centres is `rho` from `on`'s axis, `rho^2 = d^2 + r^2 + 2 d r cos t`. From either end
/// of that line `|rho^2 - rho_0^2| = 2 d r (1 - cos t) >= 4 d (r t)^2 / (pi^2 r)`, so an arc within
/// a height `h` of the end is at most `(pi / 2) (h (rho + rho_0) r / d)^(1/2)` long to each side. Away
/// from the ends an arc rises faster, and on each side the distance only grows, so what lies in the
/// band there is one arc no longer than that: twice it holds both sides.
fn rods(on: &Cylinder, wall: &Cylinder, band: f64, over: &Extent3d) -> Option<f64> {
    let size = over.size().length();
    let (z, w) = (on.frame().z().as_vec(), wall.frame().z().as_vec());
    let turn = z.cross(w).length();
    if turn * size > band {
        return None;
    }
    let (ra, r) = (on.radius().mm(), wall.radius().mm());
    // The axes' distance beside the wall, not where the frames' origins lie: from one point there
    // it changes by no more than the axes turn apart over the wall.
    let mid = {
        let [lo, hi] = stretch(wall.frame(), over);
        wall.frame().origin() + w * (0.5 * (lo + hi))
    };
    let far = mid - on.frame().origin();
    let d = far.cross(z).length() - turn * size - gamma(12) * (far.length() + size_of(over));
    // The band either side of `on`, and the axes' turn over the wall.
    let h = 4.0 * band;
    (d > band).then(|| PI * (h * 2.0 * (ra + h) * r / (d - band)).sqrt() * (1.0 + gamma(12)))
}

/// How far aside one side of a circle of radius `r` moves across heights within `band` of a line
/// at most `high` from its centre: by its steepest lean there, and no more than the two halves of the cap
/// `band` high at its top, each `(2 r band)^(1/2)` wide.
fn round(r: f64, high: f64, band: f64) -> f64 {
    let cap = 2.0 * (2.0 * r * 2.0 * band).sqrt();
    let cos = (high + band) / r;
    let lean = if cos < 1.0 {
        2.0 * band * cos / (1.0 - cos * cos).sqrt()
    } else {
        f64::INFINITY
    };
    cap.min(lean) * (1.0 + gamma(8))
}

/// The cells a side of a uv box is cut into by [`in_cells`]: a bound on the work, not a
/// tolerance; the sum is an upper bound for any count.
const CELLS: usize = 16;

/// An upper bound on the area over `on` of what of `surface` over `uv` lies within `band` of it:
/// over a plane, the area each of its cells near it shows it; over any other surface, its whole
/// area there. `None` where that cannot be enclosed.
fn in_cells(on: &Surface, surface: &Surface, uv: Extent2d, band: f64) -> Option<f64> {
    let Surface::Plane(p) = on else {
        return Some(crate::removed::area_over_cells(surface, uv)).filter(|a| a.is_finite());
    };
    let (o, n) = (p.frame().origin(), p.frame().z().as_vec());
    sheet::cut(uv, CELLS)
        .map(|cell| shown(surface, cell?, o, n, band))
        .sum::<Option<f64>>()
        .map(|a| a * (1.0 + gamma(CELLS * CELLS)))
}

/// The area `surface` over `cell` shows the plane through `o` square to `n`, at most; 0 where
/// the cell stays more than `band` off that plane, `None` where it cannot be enclosed.
fn shown(surface: &Surface, cell: Extent2d, o: Point3, n: Vec3, band: f64) -> Option<f64> {
    let [lo, hi] = surface.box_over(cell)?.span_along(o, n);
    if lo > band || hi < -band {
        return Some(0.0);
    }
    let normal = surface.normal_over(cell)?;
    let up = normal.dot(Vec3::new(Ivl::from(n.x), Ivl::from(n.y), Ivl::from(n.z)));
    let (w, h) = (cell.x_interval().length(), cell.y_interval().length());
    Some(up.mag() * w * h * (1.0 + gamma(4)))
}

#[cfg(test)]
mod tests;
