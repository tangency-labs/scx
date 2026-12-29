// Written for solidcorex. Apache-2.0.
//! A plane and a NURBS face that meet along a shared edge whose pcurve on the NURBS face is
//! not a side of its box (row `PF2576`, SD250; the `band` module doc, "Creases on a plane").
//!
//! Here a NURBS face includes a blend evaluated on its exact placed net. A fitted net
//! gives no such guarantee on the surface's derivatives.
//!
//! An offset shell's cap plane against a side wall's offset net, or a rim plane against a
//! cavity's: the edge is where the wall's net meets the plane, and its pcurve runs across
//! the net's box. A side band cannot be laid there, and the pair asked whole traced the
//! crease itself from end to end (0.15 to 0.26 s a pair, 70 to 90% of the shell's gate on
//! the loft shells). Yet the edge lies on the plane, so the net's height over the plane is
//! about zero along the pcurve and leaves it at a certified rate: the pair is decided from
//! that height, at the pair's first ask (once the strips, bands and balls leave one), where
//! it can be.
//!
//! **A flat net** (row `PF6926`). The flat face may itself be a net, a plane's NURBS twin: the
//! proof reads only a direction `n` and an enclosure `R` of the face's heights along it, and
//! any pair of surfaces has those. With no plane in the pair, the first net whose control
//! points' heights over the plane through its corners span less than the allowance is the flat face. A
//! round's end on such a face got no side band (its pcurve runs across the round's net) and
//! was asked whole: the intersector swept the crease to the resolution, up to 16.8 million
//! units a pair where the same pair on a plane takes some hundreds.
//! Two nets are tried only where a shared edge runs across the box ([`across_the_box`]): along
//! a side the bands decide them for less.
//!
//! **Heights.** Take `n` the plane frame's normal as stored (any vector: nothing below
//! reads it as unit or as normal to the plane's axes), `h(x) = n . S(x)` on the NURBS face's
//! surface `S`, and `R` an enclosure of `n . P(y)` over the plane face's box (with its
//! pcurves' enclosures on the edges below), `P` the plane's surface (or the flat net's, `R`
//! then the hull of its control points' heights, [`net_heights`]). Every common point
//! `S(x) = P(y)` of the two faces has `y` in the plane face's box, so `h(x)` lies in `R`.
//!
//! **The edge.** Let `p` be the edge's pcurve on the NURBS face and `C` the edge's curve,
//! over the same parameters. `S(p(t))` lies within `acc` of `C(t)` (the face's accuracy on
//! this use, as the bands read it: `gaps::trim_bound`, or the image measured against the edge
//! where that is smaller, `band::image_gap`; a record alone bounds nothing: one that is missing,
//! or states less than the gaps' allowance, was proved by nobody), and
//! `C(t)` within `acc'` of the plane's image of its own pcurve, whose height lies in `R`.
//! So `h(p(t))` lies within `|n| (acc + acc')` of `R`.
//!
//! **The proof.** The face's uv box is cut into cells, each decided on its own; a cell no
//! rule decides is halved across its longer side (in space), and the pair is decided only
//! where every cell is, within [`MAX_CELLS`]. A cell is decided where:
//!
//! - **Apart**: the enclosure of `h` over it misses `R`. No common point has its
//!   parameters there.
//! - **Aside** (row `PF7708`): the flat face is a plane, and the parameters on it of the cell's
//!   image are proved outside that face, by its own cell test. A common point `S(x) = P(y)` has
//!   `y` among them, and no point of the plane's face is there. The heights alone say nothing
//!   past an end of the edge, where the net runs on through the plane beside the plane's face
//!   (a shell's rim past the corner of a cavity wall).
//! - **Outside**: the face's own cell test proves it outside the face (`Face::side_of_cell`).
//!   No point of the face is there.
//! - **At an end**: its image's box lies within the allowance of an end of the shared edge.
//!   That end is a point of the face's boundary, so every point of the cell has `sd` (the
//!   distance to the face's boundary, signed) at most the allowance.
//! - **Beside the edge**: a uv direction `d` is chosen (the one whose image climbs
//!   steepest over the plane at the pcurve's point nearest the cell, `G^-1 grad h`: a choice
//!   of method), and a parameter range `T = [ta, tb]` of the edge, so that `l(x) = x × d` over
//!   the cell lies strictly between `l(p(ta))` and `l(p(tb))` (outward enclosures). Then for
//!   each `x` of the cell, `l(p(t)) - l(x)` changes sign over `T` and, `p` being continuous,
//!   has a root: `x = p(t) + s d` for some `t` in `T`, exactly. The segment from `p(t)` to
//!   `x` lies in the hull `H` of the cell and `p`'s enclosure over `T`. Over `H` enclose
//!   `n . J d` (`J` the partials of `S`) and `|J d|`, with `|n . J d| >= g > 0`. By the mean
//!   value theorem along the segment, `h(x) - h(p(t)) = s (n . J d)(xi)`, so if `x` is a
//!   common point, `|s| g <= e = width(R) + |n| (acc + acc')`, and `S(x)` lies within
//!   `|s| |J d| <= e |J d| / g` of `S(p(t))`, so within that plus `acc` of `C(t)`, a point of
//!   the face's boundary. Where that is within the allowance no common point of the cell
//!   scores past it (`sd` is at most the distance to any boundary point).
//!
//!   *Past an end* (row `PF7708`). Where `T` is the whole edge and `l` over the cell still runs
//!   past `l(p(T))` by at most `m`, take `w` with `l(w) = 1`: some `r = m' w`, `|m'| <= m`,
//!   brings `x + r` back within the range, so `x = p(t) + s d - r`, exactly. The segment from
//!   `p(t)` to `x` lies in `H` as before, and `|s| g <= e + m |n . J w|`, `|S(x) - S(p(t))| <=
//!   |s| |J d| + m |J w|`. With `m = 0` this is the bound above. A round whose edge is a whole
//!   side of its box is so decided in a few cells: its box ends where the pcurve does, to the
//!   rounding of the two, and the cells there were halved down to the corner's allowance.
//!
//! No common point of the faces then has a score past the allowance: the pair holds no
//! crossing, decided from certified enclosures before the intersector is called. Nothing here
//! reads the crease's angle; `e |J d| / g` is the crease's `e / sin theta`, the band's
//! Cramer bound, read on the one face. A cell holding a true crossing away from the edge
//! is never decided (`h` meets `R` there, and its points are no image of the pcurve moved
//! a bounded `s`), so such a pair falls through to the search as before.
//!
//! The work is charged to the pair's budget whether the pair is decided or not, so the search
//! that follows has what is left, and a charge that fails here is lost to the pair's grant.

use std::cell::OnceCell;
use std::collections::BTreeMap;

use scx_brep::{CellSides, EdgeId, EdgeShape, Face, FaceId, Use, UseGeom, UvSide};
use scx_curve::{Curve, Curve2};
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::frame::Frame;
use scx_num::interval::Ivl;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::NurbsSurface;
use scx_surface::patch::Jet1;
use scx_surface::{AlongKept, Surface, net_normal};

use crate::gaps::trim_bound_until;

pub(in crate::cross) mod halves;

/// The most cells one pair is cut into: past it the pair is not decided here and is asked
/// as before. A choice of method (the cells are a proof search; a cell left is never
/// decided by default).
const MAX_CELLS: usize = 4096;

/// The most edges whose ends a cell is held against between two looks at the stop.
const ENDS: usize = 512;

/// The most cells a pair is cut into where the proof is tried before the side bands of an edge
/// they could band ([`Cells::Few`]): some levels of halving at each of the edge's two corners. A
/// choice of method: a pair not decided within it is banded and asked as it was.
const FEW_CELLS: usize = 160;

/// How far [`plane_crease_clean`] cuts a pair before it is left to the search.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(in crate::cross) enum Cells {
    /// [`MAX_CELLS`]: the search it spares is the dearer.
    Most,
    /// [`FEW_CELLS`]: before the bands of an edge along a side.
    Few,
}

/// How many times the parameter range about a cell's nearest edge point is doubled while
/// looking for one whose ends bracket the cell ("Beside the edge"). A search over a stated
/// sizing, as the cells' halving is.
pub(super) const WIDENINGS: u32 = 10;

/// How many even nodes of each shared edge's pcurve the nearest point is chosen among (a
/// choice of method: the proof does not read which node is taken).
pub(super) const NODES: usize = 64;

/// One shared edge as the NURBS face reads it: its pcurve over the edge's parameters, the
/// face's accuracy on it, an enclosure of what a common point's height can differ from the
/// pcurve's by (`e` either way against a plane), the enclosures of the edge's two ends, and the
/// pcurve's even nodes.
struct Crease<'a> {
    pcurve: &'a Curve2,
    span: (f64, f64),
    acc: f64,
    rise: Ivl,
    ends: [Point3<Ivl>; 2],
    nodes: Vec<(f64, Point2)>,
}

/// What the crease proofs keep of a NURBS face for its other pairs in one check.
#[derive(Debug)]
pub(in crate::cross) struct Kept<'a> {
    /// Its whole knot spans, as the wall's cells read them.
    along: AlongKept<'a>,
    /// Its heights along its own normal, once asked ([`Heights::of`]).
    heights: OnceCell<Option<Heights>>,
    /// How far its images of edges lie from those at most, each measured once ([`image_by`]).
    images: BTreeMap<EdgeId, f64>,
}

impl<'a> Kept<'a> {
    fn new(surface: &'a Surface) -> Self {
        Self {
            along: AlongKept::new(surface),
            heights: OnceCell::new(),
            images: BTreeMap::new(),
        }
    }
}

/// A net's heights over the plane through its corners.
#[derive(Clone, Copy, Debug)]
struct Heights {
    /// That plane's normal ([`net_normal`]): any direction serves the proof.
    normal: Vec3,
    /// The hull of `normal . P` over every control point `P`.
    range: Ivl,
}

impl Heights {
    /// `None` where the corners give no normal or a weight is not positive (the hull then
    /// does not hold the net).
    fn of(net: &NurbsSurface<3>) -> Option<Self> {
        let normal = net_normal(net)?;
        if net
            .weights()
            .is_some_and(|w| w.points().iter().any(|&w| w.is_nan() || w <= 0.0))
        {
            return None;
        }
        let [x, y, z] = [normal.x, normal.y, normal.z].map(Ivl::from);
        let range = net
            .points()
            .points()
            .iter()
            .map(|p| x * Ivl::from(p[0]) + y * Ivl::from(p[1]) + z * Ivl::from(p[2]))
            .reduce(Ivl::hull)?;
        Some(Self { normal, range })
    }
}

/// The flat face of a pair, the other, a net, and the direction `n` the heights are read along.
struct Sides<'a> {
    flat: Face<'a>,
    wall: Face<'a>,
    n: Vec3,
    /// The flat face's heights where it is a net.
    heights: Option<Heights>,
}

/// The [`Sides`] of `faces`: a plane and its normal as stored; with no plane, the first net
/// whose heights span less than the allowance, and its own normal. That span is in the bound of
/// "Beside the edge", so a net any less flat could not be proved clear.
///
/// perf: PF6926: every control point of a net is read here, not charged: once a face in one
/// check, whatever the number of its pairs (`kept`).
fn plane_and_wall<'a>(
    [a, b]: [Face<'a>; 2],
    allowed: f64,
    kept: &mut BTreeMap<FaceId, Kept<'a>>,
) -> Option<Sides<'a>> {
    // the exact net alone: a fitted one, even with a small gap bound, cannot certify the climb of
    // the surface it approximates
    let on_plane = |flat, wall: Face<'a>, n| {
        wall.surface().exact_net().map(|_| Sides {
            flat,
            wall,
            n,
            heights: None,
        })
    };
    match (a.surface(), b.surface()) {
        (Surface::Plane(p), _) => on_plane(a, b, p.frame().z().as_vec()),
        (_, Surface::Plane(p)) => on_plane(b, a, p.frame().z().as_vec()),
        (sa, sb) => {
            let (na, nb) = (sa.exact_net()?, sb.exact_net()?);
            let mut on_net = |flat: Face<'a>, net, wall| {
                let h = (*kept
                    .entry(flat.id())
                    .or_insert_with(|| Kept::new(flat.surface()))
                    .heights
                    .get_or_init(|| Heights::of(net)))?;
                (h.range.hi - h.range.lo < allowed).then_some(Sides {
                    flat,
                    wall,
                    n: h.normal,
                    heights: Some(h),
                })
            };
            on_net(a, na, b).or_else(|| on_net(b, nb, a))
        }
    }
}

/// Whether the pair has a flat face, a plane or a net read as one: the crease proof's own.
pub(in crate::cross) fn has_flat<'a>(
    faces: [Face<'a>; 2],
    allowed: f64,
    kept: &mut BTreeMap<FaceId, Kept<'a>>,
) -> bool {
    let plane = |f: Face<'_>| matches!(f.surface(), Surface::Plane(_));
    faces.into_iter().any(plane) || plane_and_wall(faces, allowed, kept).is_some()
}

/// Whether the pair is a flat net and a net that is not flat: the crease proof is then tried at
/// the first ask its bands leave, as for a plane and a net. Two flat nets are left out: their
/// bands and cheap asks decide them for less.
pub(in crate::cross) fn flat_beside_curved<'a>(
    faces: [Face<'a>; 2],
    allowed: f64,
    kept: &mut BTreeMap<FaceId, Kept<'a>>,
) -> bool {
    let [a, b] = faces;
    let mut flat = |f: Face<'a>| {
        let net = f.surface().exact_net()?;
        let h = (*kept
            .entry(f.id())
            .or_insert_with(|| Kept::new(f.surface()))
            .heights
            .get_or_init(|| Heights::of(net)))?;
        Some(h.range.hi - h.range.lo < allowed)
    };
    // A net with no height reading is not flat.
    let nets = [a, b].iter().all(|f| f.surface().exact_net().is_some());
    nets && flat(a).unwrap_or(false) != flat(b).unwrap_or(false)
}

/// An enclosure of `n . S` over `over` for the net `net` of `surface`, `h` its [`Heights`]: the
/// hull of its control points' heights, which holds every point over its domain (positive
/// weights), and, where a pcurve's enclosure runs out of the domain, as far again as the height
/// changes over that step. Read from the points and not as [`Surface::along`], whose partials are
/// enclosed coordinate by coordinate, so that a flat net whose partials turn within its plane
/// (a trapezium) has a range as wide as the turn.
fn net_heights(
    surface: &Surface,
    net: &NurbsSurface<3>,
    h: Heights,
    over: Extent2d,
) -> Option<Ivl> {
    let domain = net.domain();
    let past = |lo: f64, hi: f64, d0: f64, d1: f64| {
        let step = (Ivl::from(d0) - Ivl::from(lo))
            .hi
            .max((Ivl::from(hi) - Ivl::from(d1)).hi)
            .max(0.0);
        Ivl::new(-step, step)
    };
    let u = past(over.x_min(), over.x_max(), domain.x_min(), domain.x_max());
    let v = past(over.y_min(), over.y_max(), domain.y_min(), domain.y_max());
    if u.hi <= 0.0 && v.hi <= 0.0 {
        return Some(h.range);
    }
    let along = surface.along(h.normal, over)?;
    Some(h.range + u * along.du + v * along.dv)
}

/// Whether `faces` are a plane (or a flat net) and a NURBS face one of whose shared edges' pcurves on the
/// net lies too far off every side of its box for a side band to be proved there: the
/// pcurve's enclosure off its nearer side, across the box, at the net's speed across at the
/// pcurve's middle, reaches the allowance (`band`'s `slanted`, read at one point). Sizing
/// only, a choice of when the proof is tried first. Also try a plane against a closed
/// angle-parametrised rim of a net first. Otherwise such a pair would get a tube or be asked
/// whole, so the proof is tried before the strips and bands; any other is tried at its first
/// ask. The proof itself reads none of this.
pub(in crate::cross) fn across_the_box<'a>(
    faces: [Face<'a>; 2],
    shared: &[EdgeId],
    allowed: f64,
    kept: &mut BTreeMap<FaceId, Kept<'a>>,
) -> bool {
    // Before a net's points are read: most pairs share nothing.
    if shared.is_empty() {
        return false;
    }
    let Some(Sides {
        flat, wall: face, ..
    }) = plane_and_wall(faces, allowed, kept)
    else {
        return false;
    };
    let Some(bx) = face.uv_box() else {
        return false;
    };
    face.uses()
        .filter(|u| shared.contains(&u.edge().id()))
        .any(|u| {
            let UseGeom::Pcurve { curve, interval } = u.geom() else {
                return false;
            };
            // A closed conic can lie right on a side but proving its bands
            // repeats the expensive lift bound around the periodic seam.
            // Try the same height proof first, with both lifts still charged.
            if matches!(flat.surface(), Surface::Plane(_))
                && matches!(curve, Curve2::AngleLine(_))
                && u.edge().start().id() == u.edge().end().id()
                && matches!(
                    u.edge().shape(),
                    EdgeShape::Curve {
                        curve: Curve::Circle(_) | Curve::Ellipse(_),
                        ..
                    }
                )
            {
                return true;
            }
            let p = curve.enclose_over(interval.min(), interval.max());
            let across = usize::from(p.y.hi - p.y.lo < p.x.hi - p.x.lo);
            let (e, lo, hi) = if across == 0 {
                (p.x, bx.x_min(), bx.x_max())
            } else {
                (p.y, bx.y_min(), bx.y_max())
            };
            let gap = |c: f64| (e.hi - c).abs().max((e.lo - c).abs());
            let off = gap(lo).min(gap(hi));
            let mid = curve.point(0.5 * (interval.min() + interval.max()));
            let jet = face.surface().jet::<1>(mid, [Approach::Above; 2]);
            let speed = if across == 0 {
                jet.get(1, 0)
            } else {
                jet.get(0, 1)
            };
            speed.is_some_and(|v| off * v.length() >= allowed)
        })
}

/// Whether the plane or flat net and the NURBS face of `faces` (either order), which share the
/// edges `shared`, are proved to hold no crossing past `allowed` (module doc); false for any
/// other pair of kinds and wherever a cell is left undecided. `zone` is the
/// resolution's; `kept` keeps what is read of each NURBS face for its other pairs
/// ([`Kept`]); `budget` is charged the work whether the pair is decided or not.
pub(in crate::cross) fn plane_crease_clean<'a>(
    faces: [Face<'a>; 2],
    shared: &[EdgeId],
    allowed: f64,
    zone: f64,
    kept: &mut BTreeMap<FaceId, Kept<'a>>,
    most: Cells,
    budget: &mut Budget,
) -> bool {
    if shared.is_empty() || allowed.is_nan() || allowed <= 0.0 {
        return false;
    }
    let Some(Sides {
        flat: plane_face,
        wall: face,
        n,
        heights,
    }) = plane_and_wall(faces, allowed, kept)
    else {
        return false;
    };
    let surface = face.surface();
    let (Some(uv), Some(plane_box)) = (face.uv_box(), plane_face.uv_box()) else {
        return false;
    };
    let n_len = {
        let [x, y, z] = [n.x, n.y, n.z].map(Ivl::from);
        (x * x + y * y + z * z).sqrt().hi
    };
    if !n_len.is_finite() || n_len <= 0.0 {
        return false;
    }
    // The plane's heights over its box and its pcurves on the shared edges ("Heights").
    let mut over = plane_box;
    for u in plane_face.uses() {
        if !shared.contains(&u.edge().id()) {
            continue;
        }
        let UseGeom::Pcurve { curve, interval } = u.geom() else {
            return false;
        };
        let q = curve.enclose_over(interval.min(), interval.max());
        let Some(qb) = Extent2d::from_bounds(q.x.lo, q.y.lo, q.x.hi, q.y.hi) else {
            return false;
        };
        over = over.union(qb);
    }
    let flat = plane_face.surface();
    let heights = match (heights, flat.exact_net()) {
        (Some(h), Some(net)) => net_heights(flat, net, h, over),
        _ => flat.along(n, over).map(|x| x.range),
    };
    let Some(r) = heights else {
        return false;
    };
    if !r.is_finite() {
        return false;
    }
    let mut aside = match flat {
        Surface::Plane(p) => Some(Aside::of(plane_face, p.frame())),
        _ => None,
    };
    let most = match most {
        Cells::Most => MAX_CELLS,
        Cells::Few => FEW_CELLS,
    };
    let creases: Option<Vec<Crease<'_>>> = shared
        .iter()
        .map(|&e| crease(face, plane_face, e, r, n_len, zone, allowed, kept, budget))
        .collect();
    let Some(creases) = creases.filter(|c| !c.is_empty()) else {
        return false;
    };
    // A blend evaluates its placed net. Read that net directly for the
    // knot-span height and derivative bounds, keeping the original face
    // for the pcurves and the side of each cell.
    let mut decide = |s: &Surface, along: &mut AlongKept<'_>| {
        cells(
            face,
            s,
            along,
            uv,
            (n, r),
            |image, _| Some(aside.as_mut().is_some_and(|a| a.misses(image))),
            &creases,
            |s, c, cell, n, allowed, _| Some(beside(s, c, cell, n, allowed)),
            allowed,
            most,
            budget,
            None,
            &mut 0,
        )
    };
    if let Surface::Procedural(p) = surface {
        let Some(n) = p.exact_shared_net() else {
            return false;
        };
        let net = Surface::Nurbs(n.clone());
        decide(&net, &mut AlongKept::new(&net))
    } else {
        let kept = kept.entry(face.id()).or_insert_with(|| Kept::new(surface));
        decide(surface, &mut kept.along)
    }
}

/// The shared edge `e` as the NURBS face `face` reads it ([`Crease`]); `None` where it is
/// no curve, either face's use of it is not one pcurve over the edge's parameters, or the
/// bound `e` leaves no room under the allowance.
#[allow(clippy::too_many_arguments)]
fn crease<'a>(
    face: Face<'a>,
    plane_face: Face<'a>,
    e: EdgeId,
    r: Ivl,
    n_len: f64,
    zone: f64,
    allowed: f64,
    kept: &mut BTreeMap<FaceId, Kept<'a>>,
    budget: &mut Budget,
) -> Option<Crease<'a>> {
    let (
        Image {
            pcurve,
            acc,
            curve,
            span,
        },
        plane,
    ) = (
        image_of(face, e, zone, kept, budget)?,
        image_of(plane_face, e, zone, kept, budget)?,
    );
    // `e = width(R) + |n| (acc + acc')`, rounded up ("The edge").
    let e = (Ivl::from(r.hi) - Ivl::from(r.lo)
        + Ivl::from(n_len) * (Ivl::from(acc) + Ivl::from(plane.acc)))
    .hi;
    // Every bound "Beside the edge" reaches is at least `e / |n| + acc` (`g <= |n| |J d|`):
    // past the allowance no cell beside the edge is decided, so the pair is not tried.
    let least = (Ivl::from(e).div_ulp(Ivl::from(n_len)) + Ivl::from(acc)).lo;
    if !(e.is_finite() && least < allowed) {
        return None;
    }
    let ends = [span.0, span.1].map(|t| curve.enclose_over(t, t));
    Some(Crease {
        pcurve,
        span,
        acc,
        rise: Ivl::new(-e, e),
        ends,
        nodes: nodes_of(pcurve, span),
    })
}

/// One face's image of a shared edge: its pcurve over the edge's own parameters, and how far
/// `S(p(t))` lies from the edge's `C(t)` at most.
pub(super) struct Image<'a> {
    pub(super) curve: &'a Curve,
    pub(super) span: (f64, f64),
    pub(super) pcurve: &'a Curve2,
    pub(super) acc: f64,
}

/// The [`Image`] of the edge `e` on `f`; `None` where the edge is no curve, or `f` uses it twice
/// (a seam) or by no pcurve over the edge's parameters.
pub(super) fn image_of<'a>(
    f: Face<'a>,
    e: EdgeId,
    zone: f64,
    kept: &mut BTreeMap<FaceId, Kept<'a>>,
    budget: &mut Budget,
) -> Option<Image<'a>> {
    let mut found = f.uses().filter(|u| u.edge().id() == e);
    let u = found.next()?;
    if found.next().is_some() {
        return None;
    }
    image_by(f, u, zone, kept, budget, &Stop::new())
}

/// [`image_of`] the edge of `u`, the one use `f` has of it; `None` too where `stop` ends one of its
/// searches, whose missing bound is never read as the recorded one. The bound is measured once and
/// `kept` for the proofs asked of the pair later: a unit then, where the searches are charged for
/// themselves.
fn image_by<'a>(
    f: Face<'a>,
    u: Use<'a>,
    zone: f64,
    kept: &mut BTreeMap<FaceId, Kept<'a>>,
    budget: &mut Budget,
    stop: &Stop,
) -> Option<Image<'a>> {
    let edge = u.edge();
    let EdgeShape::Curve { curve, interval } = edge.shape() else {
        return None;
    };
    let UseGeom::Pcurve {
        curve: pcurve,
        interval: on,
    } = u.geom()
    else {
        return None;
    };
    let span = (interval.min(), interval.max());
    if span.0 >= span.1 || on.min() != span.0 || on.max() != span.1 {
        return None;
    }
    let image = |acc| Image {
        curve,
        span,
        pcurve,
        acc,
    };
    let known = kept.entry(f.id()).or_insert_with(|| Kept::new(f.surface()));
    if let Some(&acc) = known.images.get(&edge.id()) {
        stop.check().ok()?;
        budget.charge(1).ok()?;
        return Some(image(acc));
    }
    // A bound on the image's distance from the edge, as the bands read it: the records raise it and
    // never stand for it, since the gaps prove none under their allowance.
    // perf: PF7318: the lift searched once per such edge side whose records are under its
    // allowance, in place of taking them at their word; charged to the pair.
    let acc = trim_bound_until(u, [edge.accuracy(), u.bound()], zone, budget, stop)?;
    stop.check().ok()?;
    // perf: one measured image per such edge side whose recorded accuracy is past the
    // zone, as the bands measure theirs (row PF1483).
    // On angular trims the certified composition works on entire knot
    // spans. Even a record inside the zone can consume the whole
    // allowance: the lower limit in crease is at least 2 acc + acc'.
    // Remeasure large contributions before attempting the joint proof.
    // The trigger only chooses work. Both arguments to min are bounds.
    let acc = if 3. * acc >= zone
        && matches!(
            pcurve,
            Curve2::AngleLine(_) | Curve2::Ellipse(_) | Curve2::Circle(_)
        )
        && matches!(curve, Curve::Ellipse(_) | Curve::Circle(_))
    {
        crate::gaps::joint_lift(u, zone, budget, stop).map_or(acc, |gap| gap.min(acc))
    } else {
        acc
    };
    let acc = if acc > zone {
        super::image_gap(f.surface(), pcurve, curve, span, zone, acc, || {
            stop.check().ok()?;
            budget.charge(1).ok()
        })
        .map_or(acc, |g| g.min(acc))
    } else {
        acc
    };
    stop.check().ok()?;
    // Run out here, the proof is lost: nothing more is charged to it.
    if budget.used() > budget.limit() {
        return None;
    }
    known.images.insert(edge.id(), acc);
    Some(image(acc))
}

/// The pcurve's points at [`NODES`] even steps of `span`, both ends among them.
pub(super) fn nodes_of(pcurve: &Curve2, (t0, t1): (f64, f64)) -> Vec<(f64, Point2)> {
    (0..=NODES)
        .map(|k| {
            let t = if k == NODES {
                t1
            } else {
                t0 + (t1 - t0) * (k as f64 / NODES as f64)
            };
            (t, pcurve.point(t))
        })
        .collect()
}

/// A plane's face and the frame its parameters are read in ("Aside").
struct Aside<'a> {
    sides: CellSides<'a>,
    origin: Point3<Ivl>,
    x: Vec3<Ivl>,
    y: Vec3<Ivl>,
}

impl<'a> Aside<'a> {
    fn of(face: Face<'a>, frame: &Frame) -> Self {
        let lift = |v: Vec3| Vec3::new(Ivl::from(v.x), Ivl::from(v.y), Ivl::from(v.z));
        let o = frame.origin();
        Self {
            sides: face.cell_sides(),
            origin: Point3::new(Ivl::from(o.x), Ivl::from(o.y), Ivl::from(o.z)),
            x: lift(frame.x().as_vec()),
            y: lift(frame.y().as_vec()),
        }
    }

    /// Whether every point of the plane in the box `image` is proved outside the face: its
    /// parameters `u, v` solve `p - origin = u x + v y`, dotted with `x` and `y` (the frame's
    /// axes as stored, read neither as unit nor as square to each other).
    fn misses(&mut self, &[x, y, z]: &[Ivl; 3]) -> bool {
        let p = Point3::new(x, y, z) - self.origin;
        let (px, py) = (p.dot(self.x), p.dot(self.y));
        let (xx, xy, yy) = (self.x.dot(self.x), self.x.dot(self.y), self.y.dot(self.y));
        let det = xx * yy - xy * xy;
        let u = (px * yy - py * xy).div_ulp(det);
        let v = (py * xx - px * xy).div_ulp(det);
        Extent2d::from_bounds(u.lo, v.lo, u.hi, v.hi)
            .is_some_and(|cell| self.sides.side_of(cell) == Some(UvSide::Outside))
    }
}

/// Whether every cell of `uv` is decided (module doc, "The proof"), within `most` cells and
/// the budget (one unit a cell). `n` and `r` are the plane's normal and heights, `aside` the
/// plane's face where it is a plane's, `None` from it where the proof is to end there; `beside`
/// decides a cell beside an edge, and gives `None` where its budget ends it. `tests` is raised by one for every end an open cell is held against
/// and every asking of the face for its side.
/// A constant-coordinate trim spans the cell except possibly at its
/// ends. Travel first along the trim coordinate from the nearest covered
/// coordinate, then across it. Charge the first leg both as distance and
/// as height error. This also covers a rounded-out box at a periodic seam.
/// A non-monotone climb, or a gap too wide for that bound, falls back to
/// the usual subdivision.
fn beside_row(surface: &Surface, c: &Crease<'_>, uv: Extent2d, n: Vec3, allowed: f64) -> bool {
    let Curve2::AngleLine(line) = c.pcurve else {
        return false;
    };
    if line.rate() != 0. {
        return false;
    }
    let v = Ivl::from;
    let u = matches!(line.axis(), scx_curve::AngleAxis::U);
    let extent = |t| {
        let q = c.pcurve.enclose_over(t, t);
        if u { q.x } else { q.y }
    };
    let (a, b) = (extent(c.span.0), extent(c.span.1));
    if !a.is_finite() || !b.is_finite() {
        return false;
    }
    let left = a.hi.min(b.hi);
    let right = a.lo.max(b.lo);
    if left >= right {
        return false;
    }
    let (lo, hi) = if u {
        (uv.x_min(), uv.x_max())
    } else {
        (uv.y_min(), uv.y_max())
    };
    let margin = (v(left) - v(lo)).hi.max((v(hi) - v(right)).hi).max(0.);
    let q = c.pcurve.enclose_over(c.span.0, c.span.1);
    let Some(rect) = Extent2d::from_bounds(q.x.lo, q.y.lo, q.x.hi, q.y.hi) else {
        return false;
    };
    let length = |d: Vec3<Ivl>| (d.x * d.x + d.y * d.y + d.z * d.z).sqrt().hi;
    let dot = |d: Vec3<Ivl>| d.x * v(n.x) + d.y * v(n.y) + d.z * v(n.z);
    let within = |j: &Jet1| {
        let (along, across) = if u { (j.su, j.sv) } else { (j.sv, j.su) };
        let climb = dot(across);
        let g = climb.mig();
        if !climb.is_finite() || g <= 0. {
            return false;
        }
        let h = v(c.rise.mag()) + v(margin) * v(dot(along).mag());
        let d = v(c.acc) + v(margin) * v(length(along)) + (h * v(length(across))).div_ulp(v(g));
        d.is_finite() && d.hi <= allowed
    };
    surface
        .jet1_over_unless(uv.union(rect), |j| !within(j))
        .is_some()
}

/// Whether every cell of `uv` is decided (module doc, "The proof"), within [`MAX_CELLS`] and
/// the budget (one unit a cell).
#[allow(clippy::too_many_arguments)]
fn cells(
    face: Face<'_>,
    surface: &Surface,
    kept: &mut AlongKept<'_>,
    uv: Extent2d,
    (n, r): (Vec3, Ivl),
    mut aside: impl FnMut(&[Ivl; 3], &mut Budget) -> Option<bool>,
    creases: &[Crease<'_>],
    mut beside: impl FnMut(&Surface, &Crease<'_>, Extent2d, Vec3, f64, &mut Budget) -> Option<bool>,
    allowed: f64,
    most: usize,
    budget: &mut Budget,
    stop: Option<&Stop>,
    tests: &mut usize,
) -> bool {
    let stopped = || stop.is_some_and(|s| s.check().is_err());
    if creases.iter().any(|c| {
        matches!(c.pcurve, Curve2::AngleLine(_))
            && budget.charge(1).is_ok()
            && beside_row(surface, c, uv, n, allowed)
    }) {
        return true;
    }
    let mut stack = vec![uv];
    let mut count = 0usize;
    while let Some(cell) = stack.pop() {
        count += 1;
        if stopped() || count > most || budget.charge(1).is_err() {
            return false;
        }
        // The same bits as `surface.along(n, cell)`, its whole knot spans kept.
        let Some(along) = kept.along(n, cell) else {
            return false;
        };
        // Apart: no height of the cell is a plane's.
        if along.range.hi < r.lo || along.range.lo > r.hi {
            continue;
        }
        let Some(image) = surface.box_over(cell) else {
            return false;
        };
        let image = [
            Ivl::new(image.x_min(), image.x_max()),
            Ivl::new(image.y_min(), image.y_max()),
            Ivl::new(image.z_min(), image.z_max()),
        ];
        match aside(&image, budget) {
            None => return false,
            Some(true) => continue,
            Some(false) => {}
        }
        // At an end: every point of the cell within the allowance of a boundary point.
        let mut at_end = false;
        for block in creases.chunks(ENDS) {
            if stopped() {
                return false;
            }
            at_end = block.iter().flat_map(|c| c.ends.iter()).any(|end| {
                *tests += 1;
                farthest(&image, end) <= allowed
            });
            if at_end {
                break;
            }
        }
        if at_end {
            continue;
        }
        *tests += 1;
        if matches!(face.side_of_cell(cell), Some(UvSide::Outside)) {
            continue;
        }
        let mut by_edge = false;
        for c in creases {
            if stopped() {
                return false;
            }
            let Some(decided) = beside(surface, c, cell, n, allowed, budget) else {
                return false;
            };
            by_edge = decided;
            if by_edge {
                break;
            }
        }
        if by_edge {
            continue;
        }
        // Halved across its longer side in space.
        let (lo, hi) = (cell.min(), cell.max());
        let (mx, my) = ((lo.x + hi.x) / 2.0, (lo.y + hi.y) / 2.0);
        let across_u = {
            let jet = surface.jet::<1>(cell.mid(), [Approach::Above; 2]);
            let (su, sv) = (jet.get(1, 0), jet.get(0, 1));
            let (su, sv) = (su.map_or(1.0, Vec3::length), sv.map_or(1.0, Vec3::length));
            (hi.x - lo.x) * su >= (hi.y - lo.y) * sv
        };
        let split_u = || {
            (lo.x < mx && mx < hi.x).then(|| {
                [
                    Extent2d::from_bounds(lo.x, lo.y, mx, hi.y),
                    Extent2d::from_bounds(mx, lo.y, hi.x, hi.y),
                ]
            })
        };
        let split_v = || {
            (lo.y < my && my < hi.y).then(|| {
                [
                    Extent2d::from_bounds(lo.x, lo.y, hi.x, my),
                    Extent2d::from_bounds(lo.x, my, hi.x, hi.y),
                ]
            })
        };
        // The other side where the longer one is too short to halve (a side the surface
        // shrinks to a point along, as at a pole).
        let halves = if across_u {
            split_u().or_else(split_v)
        } else {
            split_v().or_else(split_u)
        };
        // A cell that cannot be halved is not decided.
        let Some([Some(x), Some(y)]) = halves else {
            return false;
        };
        stack.push(x);
        stack.push(y);
    }
    true
}

/// An upper bound on the distance from any point of the box `b` to any point of `p`.
pub(super) fn farthest(b: &[Ivl; 3], p: &Point3<Ivl>) -> f64 {
    let d = [b[0] - p.x, b[1] - p.y, b[2] - p.z].map(Ivl::mag);
    let [x, y, z] = d.map(Ivl::from);
    (x * x + y * y + z * z).sqrt().hi
}

/// Whether every common point of the faces with its parameters in `cell` lies within
/// `allowed` of the edge `c` (module doc, "Beside the edge").
fn beside(surface: &Surface, c: &Crease<'_>, cell: Extent2d, n: Vec3, allowed: f64) -> bool {
    let m = cell.mid();
    // The nearest node, then the direction across the edge there (choices of method).
    let Some((k, &(t_near, at))) = c
        .nodes
        .iter()
        .enumerate()
        .min_by(|x, y| (x.1.1 - m).length().total_cmp(&(y.1.1 - m).length()))
    else {
        return false;
    };
    let Some(d) = steepest(surface, at, n) else {
        return false;
    };
    let l = |x: Ivl, y: Ivl| x * Ivl::from(d.y) - y * Ivl::from(d.x);
    let lc = l(
        Ivl::new(cell.min().x, cell.max().x),
        Ivl::new(cell.min().y, cell.max().y),
    );
    let g = |t: f64| {
        let q = c.pcurve.enclose_over(t, t);
        l(q.x, q.y)
    };
    let (t0, t1) = c.span;
    let dt = (t1 - t0) / NODES as f64;
    // The pcurve's step between nodes beside the nearest.
    let step = c
        .nodes
        .get(k + 1)
        .or_else(|| k.checked_sub(1).and_then(|j| c.nodes.get(j)))
        .map_or(0.0, |&(_, q)| (q - at).length());
    let diag = (cell.max() - cell.min()).length();
    // The first half-width: about the cell's reach along the pcurve.
    let mut half = if step > 0.0 { diag / step * dt } else { dt };
    if !(half.is_finite() && half > 0.0) {
        half = dt;
    }
    for _ in 0..WIDENINGS {
        let (ta, tb) = ((t_near - half).max(t0), (t_near + half).min(t1));
        half *= 2.0;
        if ta >= tb {
            continue;
        }
        let (ga, gb) = (g(ta), g(tb));
        let bracketed = (ga.hi < lc.lo && lc.hi < gb.lo) || (gb.hi < lc.lo && lc.hi < ga.lo);
        let past = if bracketed {
            0.0
        } else if ta <= t0 && tb >= t1 {
            // The whole edge: how far the cell runs past the nearer way round ("Past an end").
            let over = |lo: Ivl, hi: Ivl| {
                (Ivl::from(lo.hi) - Ivl::from(lc.lo))
                    .hi
                    .max((Ivl::from(lc.hi) - Ivl::from(hi.lo)).hi)
                    .max(0.0)
            };
            let (lo, hi) = if ga.lo <= gb.lo { (ga, gb) } else { (gb, ga) };
            if lo.hi > hi.lo {
                return false;
            }
            let m = over(lo, hi);
            // Sizing only: a cell that runs past by more than the allowance at the node's speed
            // is not decided, and is not enclosed to learn it.
            let jet = surface.jet::<1>(at, [Approach::Above; 2]);
            let reach = [jet.get(1, 0), jet.get(0, 1)].map(|v| v.map_or(0.0, Vec3::length));
            if m.is_nan() || m * (reach[0] * d.y.abs()).max(reach[1] * d.x.abs()) > allowed {
                return false;
            }
            m
        } else {
            continue;
        };
        let e = |_, beyond: Option<Ivl>| {
            let e = Ivl::from(c.rise.hi);
            beyond.map_or(e, |b| e + b)
        };
        return held(surface, c, cell, (ta, tb), (n, None), (d, past), e, allowed);
    }
    false
}

/// The bound of "Beside the edge" over the range `(ta, tb)` that brackets `cell` along `d`, but
/// for `past` ("Past an end"): whether it is within `allowed`. `rise` bounds `|s (n . J d)|` from
/// the climb `n . J d` over the hull and what the way past an end adds to it, where there is one.
/// `known` is another enclosure of that climb, met with the jet's own; `None` where there is none.
fn held(
    surface: &Surface,
    c: &Crease<'_>,
    cell: Extent2d,
    (ta, tb): (f64, f64),
    (n, known): (Vec3, Option<Ivl>),
    (d, past): (Vec2, f64),
    rise: impl Fn(Ivl, Option<Ivl>) -> Ivl,
    allowed: f64,
) -> bool {
    let q = c.pcurve.enclose_over(ta, tb);
    let Some(qb) = Extent2d::from_bounds(q.x.lo, q.y.lo, q.x.hi, q.y.hi) else {
        return false;
    };
    let h = cell.union(qb);
    let (du, dv) = (Ivl::from(d.x), Ivl::from(d.y));
    // `w = (d.y, -d.x) / |d|^2`, so that `l(w) = 1`.
    let square = du * du + dv * dv;
    let (wu, wv) = (dv.div_ulp(square), (-du).div_ulp(square));
    let normal = [n.x, n.y, n.z].map(Ivl::from);
    // `e |J d| / g + acc`, rounded up; `None` where the climb `g` is not proved above zero.
    // Outward interval arithmetic throughout, so a wider jet never gives a smaller bound:
    // the jet is read part by part and given up at the first hull already past the
    // allowance (`Surface::jet1_over_unless`, row PF3774).
    let bound = |jet: &Jet1| {
        let along = |u: Ivl, v: Ivl| {
            [
                jet.su.x * u + jet.sv.x * v,
                jet.su.y * u + jet.sv.y * v,
                jet.su.z * u + jet.sv.z * v,
            ]
        };
        let height = |x: [Ivl; 3]| x[0] * normal[0] + x[1] * normal[1] + x[2] * normal[2];
        let length = |x: [Ivl; 3]| (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt().hi;
        let jd = along(du, dv);
        let climb = height(jd);
        let climb = known.map_or(climb, |k| Ivl::new(climb.lo.max(k.lo), climb.hi.min(k.hi)));
        let g = climb.mig();
        if g.is_nan() || g <= 0.0 || !climb.is_finite() {
            return None;
        }
        let len = length(jd);
        let (e, aside) = if past > 0.0 {
            let (jw, past) = (along(wu, wv), Ivl::from(past));
            (
                rise(climb, Some(past * Ivl::from(height(jw).mag()))),
                past * Ivl::from(length(jw)),
            )
        } else {
            (rise(climb, None), Ivl::from(0.0))
        };
        Some(
            ((e * Ivl::from(len)).div_ulp(Ivl::from(g)) + aside)
                .add_ulp(Ivl::from(c.acc))
                .hi,
        )
    };
    let within = |jet: &Jet1| bound(jet).is_some_and(|b| b.is_finite() && b <= allowed);
    surface.jet1_over_unless(h, |j| !within(j)).is_some()
}

/// The uv direction whose image climbs steepest over the plane at `at`, `G^-1 grad h` with
/// `G` the first fundamental form there (a choice of method; the proof holds for any `d`);
/// `None` where the form is singular or the climb is level.
fn steepest(surface: &Surface, at: Point2, n: Vec3) -> Option<Vec2> {
    let jet = surface.jet::<1>(at, [Approach::Above; 2]);
    let (su, sv) = (jet.get(1, 0)?, jet.get(0, 1)?);
    let (e, f, g) = (su.dot(su), su.dot(sv), sv.dot(sv));
    let (hu, hv) = (n.dot(su), n.dot(sv));
    let det = e * g - f * f;
    if det.is_nan() || det <= 0.0 {
        return None;
    }
    let d = Vec2::new((g * hu - f * hv) / det, (e * hv - f * hu) / det);
    let len = d.length();
    (len.is_finite() && len > 0.0).then(|| d / len)
}
#[cfg(test)]
mod tests {
    //! Closed forms: a flat sheet at `z = 0` and a flat wall leaning off it along a shared line
    //! `A B`, the wall a NURBS image of its plane whose uv axes run across the line (so the
    //! edge's pcurve is no side of the wall's box). The faces meet only along the edge: the pair
    //! is decided here, with no ask. The same wall run on past `B` and down through the sheet
    //! (the line beyond `B` inside both faces, about a millimetre from either's boundary) is a
    //! true crossing: no cell beside it is decided, and the search finds the crossing.
    #![allow(clippy::unwrap_used, clippy::panic)]

    use std::sync::Arc;

    use super::*;
    use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
    use scx_brep::{
        Brep, Document, Draft, EdgeGeom, FaceId, FaceRecord, RegionId, ShellRecord, VertexId,
        VertexRecord,
    };
    use scx_curve::{Curve, Line};
    use scx_num::budget::Stop;
    use scx_num::extent1d::Extent1d;
    use scx_num::frame::Sense;
    use scx_surface::Plane;

    use crate::Finding;

    /// The shared line's ends on the sheet.
    const A: Point3 = Point3::new(0.0, 0.8, 0.0);
    const B: Point3 = Point3::new(10.0, 2.4, 0.0);

    /// The wall's point `s` along the line (per mm of `x`) and `t` up it.
    fn wall_at(s: f64, t: f64) -> Point3 {
        Point3::new(A.x + s, A.y + 0.16 * s + t, A.z + 2.0 * t)
    }

    /// The sheet's corners (in order about `+z`, ending `B`, `A`) and the wall's (in `(s, t)`,
    /// in order about its normal, starting `A`, `B`).
    fn body(sheet: &[[f64; 2]], wall: &[[f64; 2]]) -> (Brep, [FaceId; 2], EdgeId) {
        let doc = Document::default();
        let mut d = Draft::new();
        let shell = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
        let vertex = |d: &mut Draft, p: Point3| d.add_vertex(VertexRecord::new(p)).unwrap();
        let line = |d: &mut Draft, a: VertexId, b: VertexId| {
            let (p, q) = (d.vertex(a).unwrap().point(), d.vertex(b).unwrap().point());
            let shape = EdgeShape::Curve {
                curve: Curve::Line(Line::new(p, q - p).unwrap()),
                interval: Extent1d::new(0.0, 1.0).unwrap(),
            };
            d.add_edge(EdgeGeom::new(shape, [a, b])).unwrap()
        };
        let (va, vb) = (vertex(&mut d, A), vertex(&mut d, B));
        let ab = line(&mut d, va, vb);
        // The sheet: its corners, then `B` to `A` along the shared edge reversed.
        let mut ring: Vec<VertexId> = vec![va];
        ring.extend(
            sheet
                .iter()
                .map(|&[x, y]| vertex(&mut d, Point3::new(x, y, 0.0))),
        );
        ring.push(vb);
        let mut flat: Vec<(EdgeId, Sense)> = ring
            .windows(2)
            .map(|w| (line(&mut d, w[0], w[1]), Sense::Forward))
            .collect();
        flat.push((ab, Sense::Reversed));
        // The wall: `A`, `B`, then its corners back to `A`.
        let mut uses = vec![(ab, Sense::Forward)];
        let mut from = vb;
        for &[s, t] in wall {
            let v = vertex(&mut d, wall_at(s, t));
            uses.push((line(&mut d, from, v), Sense::Forward));
            from = v;
        }
        uses.push((line(&mut d, from, va), Sense::Forward));
        let sheet_plane = Surface::Plane(Plane::new(
            Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap(),
        ));
        // The wall's frame: its normal, and `u` up the wall, across the shared line.
        let (along, up) = (B - A, wall_at(0.0, 1.0) - A);
        let wall_plane = Surface::Plane(Plane::new(Frame::new(A, along.cross(up), up).unwrap()));
        let mut ids = Vec::new();
        for (surface, uses) in [(sheet_plane, flat), (wall_plane, uses)] {
            let loops = d.exact_loops(&surface, &[uses], &doc).unwrap();
            ids.push(
                d.add_face(FaceRecord::new(surface, [shell, shell], loops))
                    .unwrap(),
            );
        }
        let body = d.finish(&doc).map_err(|u| u.cause).unwrap().0;
        // The wall as the NURBS image of its plane over its box, the same parameters.
        let wall = body.face(ids[1]).unwrap();
        let image = wall.surface().to_nurbs(&wall.uv_box().unwrap()).unwrap();
        let mut d = body.clone().into_draft();
        d.face_mut(ids[1]).unwrap().surface = Surface::Nurbs(Arc::new(image));
        let body = d.finish(&doc).map_err(|u| u.cause).unwrap().0;
        (body, [ids[0], ids[1]], ab)
    }

    fn decided(body: &Brep, faces: [FaceId; 2], edge: EdgeId) -> bool {
        decided_in(body, faces, edge, Cells::Most)
    }

    fn decided_in(body: &Brep, faces: [FaceId; 2], edge: EdgeId, most: Cells) -> bool {
        let faces = faces.map(|f| body.face(f).unwrap());
        let zone = body.resolution().zone().mm();
        let mut budget = Budget::new(1 << 20);
        plane_crease_clean(
            faces,
            &[edge],
            1e-5,
            zone,
            &mut BTreeMap::new(),
            most,
            &mut budget,
        )
    }

    fn crossings(body: &Brep) -> crate::Findings {
        let doc = Document::with_resolution(body.resolution());
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::default(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        crate::faces_cross(body, &mut cx).unwrap()
    }

    #[test]
    fn a_wall_leaning_off_a_sheet_along_a_slanted_pcurve_is_decided_from_its_heights() {
        let (body, faces, edge) = body(&[[0.0, -3.0], [10.0, -3.0]], &[[10.0, 2.0], [0.0, 2.0]]);
        // The pcurve on the wall crosses its box: no side of it.
        let wall = body.face(faces[1]).unwrap();
        let bx = wall.uv_box().unwrap();
        let u = wall.uses().find(|u| u.edge().id() == edge).unwrap();
        let UseGeom::Pcurve { curve, interval } = u.geom() else {
            panic!("no pcurve")
        };
        let (p, q) = (curve.point(interval.min()), curve.point(interval.max()));
        assert!(
            (p.x - q.x).abs() > 0.1 * (bx.x_max() - bx.x_min())
                && (p.y - q.y).abs() > 0.1 * (bx.y_max() - bx.y_min())
        );
        assert!(decided(&body, faces, edge));
        let f = crossings(&body);
        assert!(f.list.is_empty() && f.undecided.is_empty(), "{f:?}");
    }

    /// Row `PF7708`: the wall run on past `B` and down beside the sheet, whose side ends at `B`:
    /// the wall's heights cross the sheet's plane there, over no point of the sheet.
    #[test]
    fn a_wall_run_on_down_beside_the_sheet_is_decided_from_the_sheets_sides() {
        let (body, faces, edge) = body(
            &[[0.0, -3.0], [10.0, -3.0]],
            &[[13.0, -1.0], [16.0, -1.0], [16.0, 2.0], [0.0, 2.0]],
        );
        assert!(decided(&body, faces, edge));
        let f = crossings(&body);
        assert!(f.list.is_empty() && f.undecided.is_empty(), "{f:?}");
    }

    /// Row `PF7708`: as above, the sheet running on beyond `B` below the wall's line, so that its
    /// box holds the wall there and its own sides do not (a comb's end beside one tooth).
    #[test]
    fn a_wall_run_on_down_through_a_sheets_box_beside_it_is_decided_from_its_sides() {
        let sheet = [
            [0.0, -3.0],
            [18.0, -3.0],
            [18.0, 5.0],
            [17.0, 5.0],
            [17.0, 0.0],
            [10.0, 0.0],
        ];
        let (body, faces, edge) = body(
            &sheet,
            &[[13.0, -1.0], [16.0, -1.0], [16.0, 2.0], [0.0, 2.0]],
        );
        assert!(decided(&body, faces, edge));
        let f = crossings(&body);
        assert!(f.list.is_empty() && f.undecided.is_empty(), "{f:?}");
    }

    /// Row `PF7708`: a wall ending where its edge does is decided in some cells, its corners not
    /// halved down to the allowance; one through the sheet is not decided in any number.
    #[test]
    fn a_wall_as_long_as_its_edge_is_decided_in_few_cells() {
        let along = body(&[[0.0, -3.0], [10.0, -3.0]], &[[10.0, 2.0], [0.0, 2.0]]);
        assert!(decided_in(&along.0, along.1, along.2, Cells::Few));
        let through = body(
            &[[0.0, -3.0], [18.0, -3.0], [18.0, 5.0]],
            &[[13.0, -1.0], [16.0, -1.0], [16.0, 2.0], [0.0, 2.0]],
        );
        assert!(!decided_in(&through.0, through.1, through.2, Cells::Few));
    }

    #[test]
    fn a_wall_run_on_down_through_the_sheet_is_not_decided_and_crosses() {
        let (body, faces, edge) = body(
            &[[0.0, -3.0], [18.0, -3.0], [18.0, 5.0]],
            &[[13.0, -1.0], [16.0, -1.0], [16.0, 2.0], [0.0, 2.0]],
        );
        assert!(!decided(&body, faces, edge));
        // Row PF6377: the cells it read are charged to the pair all the same, and a limit
        // within them is run past, which says the pair lost the proof to its budget.
        let tried = |limit| {
            let mut budget = Budget::new(limit);
            let clean = plane_crease_clean(
                faces.map(|f| body.face(f).unwrap()),
                &[edge],
                1e-5,
                body.resolution().zone().mm(),
                &mut BTreeMap::new(),
                Cells::Most,
                &mut budget,
            );
            assert!(!clean);
            budget.used()
        };
        let work = tried(1 << 20);
        assert!(work > 1, "{work}");
        for limit in [0, 1, work - 1] {
            assert_eq!(tried(limit), limit + 1);
        }
        assert_eq!(tried(work), work);
        let f = crossings(&body);
        assert!(
            f.list
                .iter()
                .any(|x| matches!(x, Finding::FacesCross { .. })),
            "{f:?}"
        );
    }
}
