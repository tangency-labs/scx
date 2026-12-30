// Written for solidcorex. Apache-2.0.
//! A move's change of topology named by the face it closes or passes (row `PT16`, research 88
//! "PT16 as built"): ports of the pin's `closing_band` and `FaceCloses` (`local_operation.rs`,
//! #19904) and of its `past_extent` and `PastSide` (`offset_executive/reach.rs`, #18564).
//!
//! Both read closed forms only, from the faces' surfaces before and after the move, and decide
//! nothing about the body: where they find nothing, the join's own refusal stands.
//! [`crate::offset_faces`] asks them only where the join refuses a change of topology, so no
//! body that builds is touched.
//!
//! - **A band that closes** ([`closing_band`]). A face whose edges, but for its seams, each have
//!   one other face, two faces in all, where the three surfaces are planes, cylinders and cones
//!   about one axis: each side lies on the circle where the face's meridian line crosses the
//!   one across it. Each moved meridian runs parallel to its old one, so moving by a fraction
//!   `t` of the move moves the crossings by `t` of theirs, and the band's length along its
//!   meridian goes linearly from `s0` to `s1`. Where it goes from above the tolerance to below
//!   its negative, the sides pass over each other at `t = s0 / (s0 - s1)`; `largest` is `t`
//!   times the one distance every moved face of the three moves by. Of several, the first.
//! - **A plane past its side** ([`past_side`]). A moved plane beside a kept sphere, a
//!   cylinder whose axis lies in the plane's directions, or a torus whose axis runs along its
//!   normal: the side's extent along the normal is `centre ± radius` (the torus's tube, widened
//!   by its major radius times the axis's tip). Where the old plane cut the side at an angle
//!   (inside the extent by the tolerance) and the new one is past it by the tolerance, no
//!   extension of the side meets it; `largest` is the distance from the old plane to the end.
//! - **A wall missed** ([`scx_local::missed_wall`], row `PF885`, the pin's `corner_refusal`,
//!   #18252). Of the faces the join's refusal names, a moved face whose new surface is proved
//!   apart from a kept cylinder or cone near the corner they shared with a plane: the wall
//!   would have to be cut back or closed.
//! - **Two walls that part** ([`past_crossing`], the pin's `sections_part` and
//!   `corner_sections_part`, #32148). A moved plane beside two kept cones or cylinders that
//!   meet each other, both axes square to it: each cuts the plane in a circle about a fixed
//!   centre whose radius changes linearly with the plane's height, `r + m s`. The circles
//!   cross while `|r_a - r_c| < d < r_a + r_c` (`d` between the axes), so they part at the
//!   nearest root of `r_a + r_c = d` or `r_a - r_c = ±d` on the side the plane moves to; a
//!   plane moved that far or further (to the tolerance) has no corner there (a cone's top
//!   raised past the end of a notch in its rim). `side` is the wall of the smaller circle.

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::{Closure, Cx, Done, Mm, UsedUp};
use scx_brep::{Brep, FaceId};
use scx_num::Proofs;
use scx_num::math::EFF_ZERO;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use crate::error::OffsetError;
use crate::faces::offsets_by;
use crate::join::Offset;
use crate::surface::{Apex, offset_with};

/// The named refusal for the move of `asks` on `body`, if the band check, the side check or
/// the wall check on the faces `found` (where the join found the change) finds one (module
/// docs); `None` otherwise, and wherever a surface has no closed-form offset.
pub(crate) fn named(
    body: &Brep,
    asks: &[(FaceId, Length)],
    found: &[FaceId],
    cx: &mut Cx<'_>,
) -> Option<OffsetError> {
    let moved = moved_surfaces(body, asks, cx)?;
    let tol = body.resolution().zone().mm();
    if let Some((face, beside, largest)) = closing_band(body, &moved, tol) {
        return Some(OffsetError::FaceCloses {
            face,
            beside,
            largest: Length::from_mm(largest),
        });
    }
    if let Some((face, side, largest)) = past_side(body, &moved, tol) {
        return Some(OffsetError::PastSide {
            face,
            side,
            largest: Length::from_mm(largest),
        });
    }
    // A kept wall the moved face no longer meets near their corner (`scx_local::missed_wall`).
    let with: Vec<(FaceId, Surface)> = moved.iter().map(|(&f, s)| (f, s.clone())).collect();
    let found: BTreeSet<FaceId> = found.iter().copied().collect();
    if let Some(m) = scx_local::missed_wall(body, &with, &found).ok().flatten() {
        return Some(OffsetError::MissesWall {
            face: m.face,
            wall: m.wall,
            vertex: m.vertex,
            clear: m.clear,
        });
    }
    // Two kept walls beside the moved plane that no longer cross in it (the pin's
    // `corner_sections_part`, asked after its `corner_refusal`).
    let (face, side, largest) = past_crossing(body, &moved, tol)?;
    Some(OffsetError::PastSide {
        face,
        side,
        largest: Length::from_mm(largest),
    })
}

/// `body` less the band the move of `asks` closes on the way, where the band does not move
/// itself (the pin's eliminated band, #25602, `local_operation.rs` `closing_band` with
/// `set_eliminated_bands`): past the move at which its two sides pass over each other, its
/// two neighbours meet directly (the edge event of the meridian's wavefront), so the band
/// gets no offset face. The pin keeps it in the body and mates the neighbours' new surfaces
/// across it (`local_extension_reach_across` reaching the far neighbour, `band_pairs`
/// pairing the rails); scx deletes it first, its neighbours extended to close the gap
/// ([`scx_local::delete_faces`]), so on the body the move is made on they are neighbours and
/// meet as any two do. Decided up front, as the pin decides it before it builds anything.
/// `None` where no band closes, the first band to close is moved itself (the join's refusal
/// stands, named [`OffsetError::FaceCloses`] by [`named`]), or a surface has no closed-form
/// offset.
///
/// # Errors
///
/// [`OffsetError::FaceCloses`] for a second band that closes once the first is gone (the
/// pin's one event); the deletion's refusal as
/// [`crate::error::OffsetUnsupported::TopologyChanges`], its defect or stop as
/// [`OffsetError::Local`].
pub(crate) fn without_band(
    body: &Brep,
    asks: &[(FaceId, Length)],
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Offset>>, OffsetError> {
    let Some(moved) = moved_surfaces(body, asks, cx) else {
        return Ok(None);
    };
    let tol = body.resolution().zone().mm();
    let Some((face, beside, after)) = closing_band(body, &moved, tol) else {
        return Ok(None);
    };
    if moved.contains_key(&face) {
        return Ok(None);
    }
    let asked: Vec<FaceId> = asks.iter().map(|&(f, _)| f).collect();
    let mut cut = crate::passes::deleted(body, &[face], &asked, cx)?;
    // A second event, once the band is gone, is refused naming it, as the pin does.
    if let Some(moved) = moved_surfaces(&cut.body, asks, cx)
        && let Some((face, beside, largest)) = closing_band(&cut.body, &moved, tol)
    {
        return Err(OffsetError::FaceCloses {
            face,
            beside,
            largest: Length::from_mm(largest),
        });
    }
    // Its two sides are one there: shown on the rim they share, or this one.
    let rim = body.face(face).and_then(|f| {
        f.uses()
            .map(scx_brep::Use::edge)
            .find(|e| e.fins().any(|x| beside.contains(&x.face)))
            .and_then(scx_brep::Edge::middle)
    });
    if let Some(p) = rim {
        cut.report.closed.push(Closure {
            faces: vec![UsedUp {
                face,
                at: [Mm::new(p.x), Mm::new(p.y), Mm::new(p.z)],
                met: beside.to_vec(),
                asked: None,
            }],
            after: Some(Mm::new(after)),
        });
    }
    Ok(Some(cut))
}

/// Each asked face's surface offset by its distance, for the kinds whose offset is a closed
/// form (planes, cylinders, cones, spheres, tori); `None` if any face is refused. A cone is its
/// closed form whatever the face's old radii, as the join takes it: its rims are met again.
fn moved_surfaces(
    body: &Brep,
    asks: &[(FaceId, Length)],
    cx: &mut Cx<'_>,
) -> Option<BTreeMap<FaceId, Surface>> {
    let aim = body.resolution().approx().mm();
    let mut budget = cx.budget();
    let stop = cx.stop;
    let made = offsets_by(body, asks, stop, |face, along| {
        match face.surface() {
            Surface::Plane(_)
            | Surface::Cylinder(_)
            | Surface::Cone(_)
            | Surface::Sphere(_)
            | Surface::Torus(_) => {}
            _ => return Ok(None),
        }
        offset_with(
            face.surface(),
            along,
            (|| face.uv_extent(), None),
            Apex::Remade,
            (aim, None, Proofs::Prove),
            &mut budget,
            stop,
        )
        .map(|o| Some(o.surface))
    })
    .ok()?;
    let mut out = BTreeMap::new();
    for (face, _, _, s) in made {
        out.insert(face, s?);
    }
    Some(out)
}

/// The axis of a cylinder or cone: its origin and its direction (the frame's z by the sense).
fn axis_of(s: &Surface) -> Option<(Point3, Vec3)> {
    match s {
        Surface::Cylinder(c) => Some((c.frame().origin(), *c.frame().z() * c.sense().sign())),
        Surface::Cone(c) => Some((c.frame().origin(), *c.frame().z() * c.sense().sign())),
        _ => None,
    }
}

/// A plane, cylinder or cone about one axis cut by a half-plane through it: the line
/// `n . (r, z) = c` of its meridian, `n` a unit, `r` the distance from the axis (signed: a
/// cone's line runs on through its apex onto the other nappe) and `z` the height along it.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct Meridian {
    pub(crate) n: (f64, f64),
    pub(crate) c: f64,
}

impl Meridian {
    /// The meridian of `s` about the axis through `origin` along the unit `axis`: a plane square
    /// to it is `z = h`; a cylinder or cone about it is `r - σ k z = r0 - σ k z0`, from the
    /// cone's radius `r0 + k v` at height `v = σ (z - z0)` along its own axis. `None` for any
    /// other surface, or one off the axis by more than `tol` or by an angle past `EFF_ZERO`.
    pub(crate) fn of(s: &Surface, origin: Point3, axis: Vec3, tol: f64) -> Option<Self> {
        let height = |p: Point3| (p - origin).dot(axis);
        let along = |z: Vec3| (z.cross(axis).length() <= EFF_ZERO).then(|| z.dot(axis).signum());
        let on_axis = |p: Point3| {
            let d = p - origin;
            (d - axis * d.dot(axis)).length() <= tol
        };
        let line = |a: f64, b: f64, c: f64| {
            let length = scx_num::fmath::hypot(a, b);
            (length > 0.0 && length.is_finite() && c.is_finite()).then(|| Self {
                n: (a / length, b / length),
                c: c / length,
            })
        };
        match s {
            Surface::Plane(p) => {
                along(*p.frame().z())?;
                line(0.0, 1.0, height(p.frame().origin()))
            }
            Surface::Cylinder(c) => {
                along(*c.frame().z())?;
                on_axis(c.frame().origin()).then_some(())?;
                line(1.0, 0.0, c.radius().mm())
            }
            Surface::Cone(c) => {
                let sigma = along(*c.frame().z() * c.sense().sign())?;
                on_axis(c.frame().origin()).then_some(())?;
                let slope = sigma * c.slope();
                line(
                    1.0,
                    -slope,
                    c.radius().mm() - slope * height(c.frame().origin()),
                )
            }
            _ => None,
        }
    }

    /// Where two meridians cross; `None` where they are parallel.
    fn meet(self, other: Self) -> Option<(f64, f64)> {
        let det = self.n.0 * other.n.1 - self.n.1 * other.n.0;
        if det.abs() <= EFF_ZERO {
            return None;
        }
        Some((
            (self.c * other.n.1 - other.c * self.n.1) / det,
            (self.n.0 * other.c - other.n.0 * self.c) / det,
        ))
    }

    /// `moved` turned to run the same way as `self`, and how far it lies from it along
    /// `self.n`; `None` where the two are not parallel.
    fn shift(self, moved: Self) -> Option<(Self, f64)> {
        let cross = self.n.0 * moved.n.1 - self.n.1 * moved.n.0;
        if cross.abs() > EFF_ZERO {
            return None;
        }
        let moved = if self.n.0 * moved.n.0 + self.n.1 * moved.n.1 < 0.0 {
            Self {
                n: (-moved.n.0, -moved.n.1),
                c: -moved.c,
            }
        } else {
            moved
        };
        Some((moved, moved.c - self.c))
    }
}

/// The band the move closes first (module docs): the face, the two beside it and how far the
/// moved faces could move.
fn closing_band(
    body: &Brep,
    moved: &BTreeMap<FaceId, Surface>,
    tol: f64,
) -> Option<(FaceId, [FaceId; 2], f64)> {
    let mut first: Option<(f64, FaceId, [FaceId; 2], f64)> = None;
    for face in body.faces() {
        let id = face.id();
        let mut beside: Vec<FaceId> = Vec::new();
        let mut band = true;
        for u in face.uses() {
            let fins: Vec<FaceId> = u.edge().fins().map(|f| f.face).collect();
            // a seam: the face meets only itself across it
            if fins.iter().all(|&f| f == id) {
                continue;
            }
            let others: Vec<FaceId> = fins.iter().copied().filter(|&f| f != id).collect();
            let (&[other], 2) = (others.as_slice(), fins.len()) else {
                band = false;
                break;
            };
            if !beside.contains(&other) {
                beside.push(other);
            }
        }
        let (&[p, q], true) = (beside.as_slice(), band) else {
            continue;
        };
        let old = |f: FaceId| body.face(f).map(|g| g.surface().clone());
        let (Some(of), Some(op), Some(oq)) = (old(id), old(p), old(q)) else {
            continue;
        };
        let new = |f: FaceId, o: &Surface| moved.get(&f).cloned().unwrap_or_else(|| o.clone());
        let (nf, np, nq) = (new(id, &of), new(p, &op), new(q, &oq));
        // the axis: the first cylinder's or cone's of the three as they stand
        let Some((origin, axis)) = [&of, &op, &oq].into_iter().find_map(axis_of) else {
            continue;
        };
        let meridian = |s: &Surface| Meridian::of(s, origin, axis, tol);
        let [Some(lf), Some(lp), Some(lq), Some(mf), Some(mp), Some(mq)] =
            [&of, &op, &oq, &nf, &np, &nq].map(meridian)
        else {
            continue;
        };
        let (Some((mf, sf)), Some((mp, sp)), Some((mq, sq))) =
            (lf.shift(mf), lp.shift(mp), lq.shift(mq))
        else {
            continue;
        };
        // the moved faces' one distance
        let moves: Vec<f64> = [sf, sp, sq]
            .into_iter()
            .map(f64::abs)
            .filter(|m| *m > tol)
            .collect();
        let Some(&dist) = moves.first() else {
            continue;
        };
        if moves.iter().any(|m| (m - dist).abs() > tol) {
            continue;
        }
        let (Some(xp), Some(xq), Some(yp), Some(yq)) =
            (lf.meet(lp), lf.meet(lq), mf.meet(mp), mf.meet(mq))
        else {
            continue;
        };
        // the band as it stands lies off the axis
        if xp.0 <= tol || xq.0 <= tol {
            continue;
        }
        let along = (-lf.n.1, lf.n.0);
        let length = |a: (f64, f64), b: (f64, f64)| (b.0 - a.0) * along.0 + (b.1 - a.1) * along.1;
        let (s0, s1) = (length(xp, xq), length(yp, yq));
        let (s0, s1) = if s0 < 0.0 { (-s0, -s1) } else { (s0, s1) };
        if !(s0 > tol && s1 < -tol) {
            continue;
        }
        let t = s0 / (s0 - s1);
        // where it closes, off the axis (each crossing moves on a line)
        if xp.0 + t * (yp.0 - xp.0) <= tol {
            continue;
        }
        if first.is_none_or(|(at, ..)| t < at) {
            first = Some((t, id, [p, q], t * dist));
        }
    }
    first.map(|(_, face, beside, largest)| (face, beside, largest))
}

/// The first moved plane past the end of a kept side beside it (module docs): the plane, the
/// side and how far the plane could move.
fn past_side(
    body: &Brep,
    moved: &BTreeMap<FaceId, Surface>,
    tol: f64,
) -> Option<(FaceId, FaceId, f64)> {
    for (&id, new) in moved {
        let Surface::Plane(np) = new else { continue };
        let Some(face) = body.face(id) else { continue };
        let Surface::Plane(op) = face.surface() else {
            continue;
        };
        let n = *np.frame().z();
        // the move keeps the plane's direction
        if op.frame().z().cross(n).length() > EFF_ZERO {
            continue;
        }
        for u in face.uses() {
            for fin in u.edge().fins() {
                let side = fin.face;
                if side == id || moved.contains_key(&side) {
                    continue;
                }
                let Some(s) = body.face(side) else { continue };
                let Some((middle, half)) = extent(s.surface(), n) else {
                    continue;
                };
                let (lo, hi) = (middle - half, middle + half);
                let was = n.dot(op.frame().origin().to_vec());
                let now = n.dot(np.frame().origin().to_vec());
                // the old plane cuts the side at an angle
                if was <= lo + tol || was >= hi - tol {
                    continue;
                }
                // A whole resolution past the end is past it, as less is on it ([`crate::direct::pull::to_tangency`]).
                if now >= hi + tol {
                    return Some((id, side, hi - was));
                }
                if now <= lo - tol {
                    return Some((id, side, was - lo));
                }
            }
        }
    }
    None
}

/// The first moved plane past where two kept cones or cylinders beside it, which meet each
/// other, stop crossing in it (module docs): the plane, the wall of the smaller circle and how
/// far the plane could move.
fn past_crossing(
    body: &Brep,
    moved: &BTreeMap<FaceId, Surface>,
    tol: f64,
) -> Option<(FaceId, FaceId, f64)> {
    let beside = |id: FaceId| -> BTreeSet<FaceId> {
        body.face(id)
            .into_iter()
            .flat_map(scx_brep::Face::uses)
            .flat_map(|u| u.edge().fins().map(|fin| fin.face).collect::<Vec<_>>())
            .filter(|&f| f != id)
            .collect()
    };
    for (&id, new) in moved {
        let Surface::Plane(np) = new else { continue };
        let Some(face) = body.face(id) else { continue };
        let Surface::Plane(op) = face.surface() else {
            continue;
        };
        let n = *np.frame().z();
        if op.frame().z().cross(n).length() > EFF_ZERO {
            continue;
        }
        let was = op.frame().origin();
        let moves = n.dot(np.frame().origin() - was);
        let walls: Vec<FaceId> = beside(id)
            .into_iter()
            .filter(|w| !moved.contains_key(w))
            .collect();
        for (i, &a) in walls.iter().enumerate() {
            let Some(sa) = body.face(a).and_then(|f| section(f.surface(), was, n, tol)) else {
                continue;
            };
            let next = beside(a);
            for &c in walls.iter().skip(i + 1).filter(|c| next.contains(c)) {
                let Some(sc) = body.face(c).and_then(|f| section(f.surface(), was, n, tol)) else {
                    continue;
                };
                if let Some(largest) = sections_part(sa, sc, n, moves, tol) {
                    let side = if sa.1 <= sc.1 { a } else { c };
                    return Some((id, side, largest));
                }
            }
        }
    }
    None
}

/// The circle a cone or cylinder `s` cuts in the plane through `at` with unit normal `n`, its
/// axis square to the plane to `tol` over the sizes in play: its centre, its radius and the
/// radius's change per unit of the plane's height. `None` for other surfaces or a tilted axis.
fn section(s: &Surface, at: Point3, n: Vec3, tol: f64) -> Option<(Point3, f64, f64)> {
    let (frame, radius, slope) = match s {
        Surface::Cylinder(c) => (c.frame(), c.radius().mm(), 0.0),
        Surface::Cone(c) => (c.frame(), c.radius().mm(), c.slope()),
        _ => return None,
    };
    let (origin, axis) = (frame.origin(), *frame.z());
    let up = axis.dot(n);
    let along = (at - origin).dot(n) / up;
    let centre = origin + axis * along;
    let scale = [origin, centre, at]
        .iter()
        .flat_map(|v| [v.x.abs(), v.y.abs(), v.z.abs()])
        .fold(radius.abs(), f64::max);
    (n.cross(axis).length() * scale <= tol).then_some((centre, radius + slope * along, slope / up))
}

/// How far a plane of unit normal `n` moving by `moves` could go before the circles `a` and
/// `c` ([`section`]), which cross in it, part (the pin's `sections_part`, #32148), where the
/// move reaches that to `tol`; `None` for circles that do not cross or a move that stops short.
fn sections_part(
    (ca, ra, ma): (Point3, f64, f64),
    (cc, rc, mc): (Point3, f64, f64),
    n: Vec3,
    moves: f64,
    tol: f64,
) -> Option<f64> {
    let between = cc - ca;
    let d = (between - n * between.dot(n)).length();
    if !((ra - rc).abs() < d && d < ra + rc) {
        return None;
    }
    let largest = [
        (d - ra - rc) / (ma + mc),
        (d - ra + rc) / (ma - mc),
        (-d - ra + rc) / (ma - mc),
    ]
    .into_iter()
    .filter(|s| s.is_finite() && s * moves > 0.0)
    .map(f64::abs)
    .min_by(f64::total_cmp)?;
    // within the tolerance of where they part they touch: no corner there either
    (moves.abs() >= largest - tol).then_some(largest)
}

/// The middle and half-width of `s`'s extent along the unit `n`: a sphere's `centre ± r`, a
/// cylinder's with its axis square to `n`, a torus's tube with its axis along `n` (widened by
/// the major radius times the axis's tip); `None` for anything else.
fn extent(s: &Surface, n: Vec3) -> Option<(f64, f64)> {
    match s {
        Surface::Sphere(b) => Some((n.dot(b.frame().origin().to_vec()), b.radius().mm().abs())),
        Surface::Cylinder(c) if n.dot(*c.frame().z()).abs() <= EFF_ZERO => {
            Some((n.dot(c.frame().origin().to_vec()), c.radius().mm().abs()))
        }
        Surface::Torus(t) => {
            let tip = n.cross(*t.frame().z()).length();
            (tip <= EFF_ZERO).then(|| {
                (
                    n.dot(t.frame().origin().to_vec()),
                    t.minor().mm().abs() + t.major().mm().abs() * tip,
                )
            })
        }
        _ => None,
    }
}
