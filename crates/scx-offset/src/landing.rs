// Written for solidcorex. Apache-2.0.
//! An inward shell whose slot floor lands on the face below it, or passes it (row `PF5723`,
//! SolidCraft's `issue_32553` and `issue_32555`), told from the body and the wall before
//! anything is offset.
//!
//! **The event.** A slot or notch with the flat floor `F` runs out through a flat side `R`. A
//! face `P` lies below `F`, facing the other way, `h` from it. Between them `R` is a strip,
//! from `F`'s edge down to `P`'s, or to the top of the round of radius `r` between `R` and
//! `P`. Moved in by the wall `t`, `F` stands at `h - t` over `P` and the strip's foot at
//! `t`, or at `r` where the round survives (`t < r`: its radius is `r - t`, its axis stays at
//! `r`). The strip is gone once `h - t` is no more than that foot. An offset that keeps every
//! face its loops cannot say so: at the landing `R`'s loop runs along itself, past it the loop
//! crosses itself.
//!
//! **What is built** ([`cavity`]). The identity of `crate::features`, for the landed features
//! alone: the inward offset of the body with them filled, less each one's material grown out.
//! Every other feature stays in the filled body, whose offset passes the ordinary gate. So a
//! pinch elsewhere (a round-ended notch tangent to the back wall's offset, a hole's wall
//! tangent to a side's) is refused there as it is with no landed feature beside it, whichever
//! face or loop it is on: that refusal is the shell's.
//!
//! **What is taken** ([`landed`]). All of it is read from support distances along the body's
//! own planes, so it does not change where the body is turned.
//!
//! - The feature is one of `crate::features`' ([`features::pockets`]), no face of it open. Its
//!   faces are planes, each parallel or square to every other and to every side it runs out
//!   through; `F` is its only face facing as it does, and no part of it lies below one of its
//!   own faces.
//! - The strip is on one side `R`: `F`'s edge and the foot's edge are parallel lines there, and
//!   `F`'s edge, grown by the wall at both ends, lies inside the foot's.
//! - The feature owns the event: every other face of the body but its sides, `P` and the
//!   strips' rounds lies more than two walls behind one of its faces. Asked again of the
//!   filled body's offset, one wall behind the grown face, since a sharp corner of an offset
//!   may reach farther than the wall.
//!
//! - The body has a face that is not a plane. A body of planes alone is read whole from its
//!   faces' sides (`crate::regions`, `crate::terms`), a landed floor and a wall thinner than
//!   the cavity's elsewhere alike.
//!
//! Anything else is no landed feature, and the shell takes its ordinary route.

use std::collections::BTreeSet;

use scx_brep::op::{Cx, Done};
use scx_brep::{Brep, Changes, Edge, EdgeShape, Entity, Face, FaceId, Origin, Use};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::math::EFF_ZERO_RAD;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use crate::consumed::extent_from;
use crate::error::OffsetError;
use crate::features::{self, Feature};
use crate::join::Offset;
use crate::thin::outward_plane;

/// A face's plane: a point on it and its unit normal, out of the material.
type Plane = (Point3, Vec3);

/// What says which features land: [`landed`], or a test's own answer. A cut [`landed`] takes leaves
/// some of the cavity by its own conditions, so what follows the choice where none is left is
/// asked with a cut it would not take.
pub(crate) type Choose =
    fn(&Brep, &BTreeSet<FaceId>, f64, &mut Budget, &Cx<'_>) -> Result<Vec<Landed>, OffsetError>;

/// A feature whose floor lands on the face below it or passes it (module docs).
pub(crate) struct Landed {
    /// The feature.
    pub(crate) feature: Feature,
    /// Its floor.
    pub(crate) floor: FaceId,
    /// The planes of its faces, in the body.
    walls: Vec<Plane>,
    /// The faces its grown material may meet: the sides it runs out through, the face below
    /// and the strips' rounds.
    meets: BTreeSet<FaceId>,
    /// The body's other faces on the planes of those: a rib or a groove parts one side into
    /// several faces, whose offsets are one plane and may be one face.
    level: BTreeSet<FaceId>,
}

impl Landed {
    /// Whether every face of `body` but the feature's own and those it may meet lies more than
    /// `depth` behind one of the feature's faces, by more than two places of the body may be
    /// apart and be one (the zone and the rounding of its coordinates). `changes` made `body`
    /// from the body the feature is of.
    pub(crate) fn apart(&self, body: &Brep, changes: &Changes, depth: f64) -> bool {
        let past = depth + crate::polygons::reach(body);
        body.faces()
            .filter(|f| !self.its_own(f.id(), changes))
            .all(|f| {
                self.walls
                    .iter()
                    .any(|&(o, n)| reach(f, o, -n).is_some_and(|(lo, _)| lo > past))
            })
    }

    /// Whether the face `f`, `changes` after the feature's body, is or came only of the
    /// feature's faces, those it may meet and those on their planes.
    fn its_own(&self, f: FaceId, changes: &Changes) -> bool {
        let of = |x: &FaceId| {
            self.meets.contains(x) || self.level.contains(x) || self.feature.faces().contains(x)
        };
        let came = changes.faces.origins(f).map_or_else(
            || of(&f),
            |from| {
                from.iter().all(|o| match o {
                    Origin::Face(x) | Origin::Offset(Entity::Face(x)) => of(x),
                    _ => false,
                })
            },
        );
        came && changes
            .faces
            .merged
            .iter()
            .filter(|m| m.survivor == f)
            .all(|m| m.absorbed.iter().all(of))
    }
}

/// Bounds on `u · (q - o)` over the points `q` of `face`: from its edges' closed forms, else
/// from its box, which only reaches farther.
fn reach(face: Face<'_>, o: Point3, u: Vec3) -> Option<(f64, f64)> {
    extent_from(face, o, u).or_else(|| {
        let b = face.bounding_box()?;
        b.corners()
            .iter()
            .map(|c| u.dot(*c - o))
            .fold(None, |at: Option<(f64, f64)>, x| {
                Some(at.map_or((x, x), |(lo, hi)| (lo.min(x), hi.max(x))))
            })
    })
}

/// Whether two unit vectors are parallel or opposite.
fn parallel(a: Vec3, b: Vec3) -> bool {
    a.cross(b).length() <= EFF_ZERO_RAD
}

/// Whether two unit vectors are square to each other.
fn square(a: Vec3, b: Vec3) -> bool {
    a.dot(b).abs() <= EFF_ZERO_RAD
}

/// The ends of `e` where it is a straight edge.
fn line(e: Edge<'_>) -> Option<(Point3, Point3)> {
    matches!(
        e.shape(),
        EdgeShape::Curve {
            curve: Curve::Line(_),
            ..
        }
    )
    .then(|| (e.start().point(), e.end().point()))
}

/// The one face across `e` from `f`.
fn across<'a>(body: &'a Brep, e: Edge<'a>, f: FaceId) -> Option<Face<'a>> {
    let mut other = e.fins().map(|x| x.face).filter(|&g| g != f);
    let g = other.next()?;
    other.next().is_none().then(|| body.face(g))?
}

/// What lies under a floor along one side: the face below, how far below the floor, and the
/// round between that face and the side with its radius.
struct Foot {
    below: FaceId,
    h: f64,
    round: Option<(FaceId, f64)>,
}

/// The foot of the strip of side `r` that runs down from the floor `f` (edge `top`), for the
/// wall `t` (module docs). `None` where there is none, or it is of a kind not read.
fn foot(
    body: &Brep,
    r: Face<'_>,
    top: Edge<'_>,
    f: Plane,
    opened: &BTreeSet<FaceId>,
    t: f64,
) -> Option<Foot> {
    let tol = body.resolution().xsect().mm();
    let side = outward_plane(r)?;
    let (a, b) = line(top)?;
    let along = (b - a).normalized()?.as_vec();
    let under = |p: Face<'_>| -> Option<f64> {
        let (o, n) = outward_plane(p)?;
        let h = f.1.dot(f.0 - o);
        (parallel(n, f.1) && n.dot(f.1) < 0.0 && h > tol && !opened.contains(&p.id())).then_some(h)
    };
    // The floor's edge, grown by the wall at both ends, inside the foot's.
    let inside = |e: Edge<'_>| {
        line(e).is_some_and(|(c, d)| {
            let (c, d) = (along.dot(c - a), along.dot(d - a));
            let len = along.dot(b - a);
            (d - c).abs() > tol
                && parallel(along, (line_dir(e)).unwrap_or(f.1))
                && c.min(d) < -t - tol
                && c.max(d) > len + t + tol
        })
    };
    r.uses().map(Use::edge).find_map(|e| {
        if e.id() == top.id() || !inside(e) {
            return None;
        }
        let g = across(body, e, r.id())?;
        if let Some(h) = under(g) {
            return Some(Foot {
                below: g.id(),
                h,
                round: None,
            });
        }
        let Surface::Cylinder(c) = g.surface() else {
            return None;
        };
        let (axis, radius) = (c.frame().z().as_vec(), c.radius().mm());
        if !parallel(axis, along) || opened.contains(&g.id()) || radius <= t {
            return None;
        }
        // The round is tangent to the side and to the face below, its axis its radius inside
        // both.
        let deep = |(o, n): Plane| (n.dot(o - c.frame().origin()) - radius).abs() <= tol;
        if !deep(side) {
            return None;
        }
        g.uses().map(Use::edge).find_map(|e| {
            line(e)?;
            let p = across(body, e, g.id())?;
            let h = under(p)?;
            deep(outward_plane(p)?).then(|| Foot {
                below: p.id(),
                h,
                round: Some((g.id(), radius)),
            })
        })
    })
}

/// A straight edge's unit direction.
fn line_dir(e: Edge<'_>) -> Option<Vec3> {
    let (a, b) = line(e)?;
    Some((b - a).normalized()?.as_vec())
}

/// The feet under the floor `floor` along its sides where at least one is reached by the floor
/// moved in by `t`: every one over the same face. `None` where no strip closes.
fn feet(body: &Brep, floor: Face<'_>, opened: &BTreeSet<FaceId>, t: f64) -> Option<Vec<Foot>> {
    let zone = body.resolution().zone().mm();
    let f = outward_plane(floor)?;
    let feet: Vec<Foot> = floor
        .uses()
        .map(Use::edge)
        .filter_map(|e| {
            let r = across(body, e, floor.id())?;
            square(outward_plane(r)?.1, f.1).then_some(())?;
            foot(body, r, e, f, opened, t)
        })
        .collect();
    let below = feet.first()?.below;
    let lands = |x: &Foot| x.h - t <= x.round.map_or(t, |(_, r)| r) + zone;
    (feet.iter().all(|x| x.below == below) && feet.iter().any(lands)).then_some(feet)
}

/// The features of `body` whose floor, moved in by the wall `t > 0` with the faces `opened`
/// open, lands on the face below or passes it (module docs). Empty where there is none, or
/// where a floor lands and anything about its feature is not of the kind read here: the
/// ordinary route runs. The features are read out of `look`.
///
/// # Errors
///
/// [`OffsetError::Stopped`] and [`OffsetError::Exhausted`].
pub(crate) fn landed(
    body: &Brep,
    opened: &BTreeSet<FaceId>,
    t: f64,
    look: &mut Budget,
    cx: &Cx<'_>,
) -> Result<Vec<Landed>, OffsetError> {
    if body
        .faces()
        .all(|f| matches!(f.surface(), Surface::Plane(_)))
    {
        return Ok(Vec::new());
    }
    // perf: the floors are read first, in closed form, each side's edges once per floor edge
    // on it; the features' convexity is asked only where a strip closes.
    let floors: Vec<(FaceId, Vec<Foot>)> = body
        .faces()
        .filter(|f| !opened.contains(&f.id()))
        .filter_map(|f| Some((f.id(), feet(body, f, opened, t)?)))
        .collect();
    if floors.is_empty() {
        return Ok(Vec::new());
    }
    let Some(found) = features::pockets(body, look, cx)? else {
        return Ok(Vec::new());
    };
    let mut out = Vec::new();
    for feature in found {
        let mut own = floors.iter().filter(|(f, _)| feature.faces().contains(f));
        let (Some((floor, feet)), None) = (own.next(), own.next()) else {
            continue;
        };
        if let Some(l) = owned(body, feature, *floor, feet, opened, t) {
            out.push(l);
        }
    }
    Ok(out)
}

/// `feature` with the floor `floor` over `feet` as a landed feature, where it is of the kind
/// read and owns the event (module docs).
fn owned(
    body: &Brep,
    feature: Feature,
    floor: FaceId,
    feet: &[Foot],
    opened: &BTreeSet<FaceId>,
    t: f64,
) -> Option<Landed> {
    let tol = body.resolution().xsect().mm();
    if feature.faces().iter().any(|f| opened.contains(f)) {
        return None;
    }
    let mut walls = Vec::new();
    let mut sides = BTreeSet::new();
    for &f in feature.faces() {
        let face = body.face(f)?;
        walls.push(outward_plane(face)?);
        for e in face.uses().map(Use::edge) {
            line(e)?;
            sides.extend(e.fins().map(|x| x.face));
        }
    }
    sides.retain(|s| !feature.faces().contains(s));
    let mut planes = walls.clone();
    for &s in &sides {
        planes.push(outward_plane(body.face(s)?)?);
    }
    let straight = walls
        .iter()
        .all(|&(_, a)| planes.iter().all(|&(_, b)| parallel(a, b) || square(a, b)));
    // No part of the feature lies behind one of its own faces, so each bounds it.
    let bounded = walls.iter().all(|&(o, n)| {
        feature.faces().iter().all(|&f| {
            body.face(f)
                .and_then(|f| extent_from(f, o, n))
                .is_some_and(|(lo, _)| lo >= -tol)
        })
    });
    let up = outward_plane(body.face(floor)?)?.1;
    let one_floor = walls.iter().filter(|(_, n)| n.dot(up) > 0.5).count() == 1;
    if !(straight && bounded && one_floor) {
        return None;
    }
    let mut meets = sides;
    for x in feet {
        meets.insert(x.below);
        meets.extend(x.round.map(|(f, _)| f));
    }
    let mut l = Landed {
        feature,
        floor,
        walls,
        meets,
        level: BTreeSet::new(),
    };
    // Every other face stands clear in the body, those on a met plane too; in the offset these
    // last are that plane moved.
    if !l.apart(body, &Changes::default(), 2.0 * t) {
        return None;
    }
    let met: Vec<Plane> = l
        .meets
        .iter()
        .filter_map(|&f| outward_plane(body.face(f)?))
        .collect();
    l.level = body
        .faces()
        .filter(|f| {
            outward_plane(*f).is_some_and(|(o, n)| {
                met.iter()
                    .any(|&(p, m)| parallel(n, m) && n.dot(m) > 0.0 && m.dot(o - p).abs() <= tol)
            })
        })
        .map(Face::id)
        .collect();
    Some(l)
}

/// Whether `body` has a rib or flange the inward wall `t > 0` closes and no thin feature's loop
/// bounds: a crest between two closed plane walls facing away from each other, no wider than
/// two walls, at least one standing on a shoulder below the crest that faces as it does, one end of the
/// crest on a side round that shoulder's outer loop too. The walls' offsets pass each other
/// there, so the crest and both walls go from the cavity and the end's face loses a step: an
/// offset that keeps every face its loops cannot say so. (A boss whose own walls close it all round has a loop on its base: its
/// inset turns inside out whole and is dropped as one.) Closed forms, from the faces' planes.
pub(crate) fn rib_closes(body: &Brep, opened: &BTreeSet<FaceId>, t: f64) -> bool {
    let tol = body.resolution().zone().mm();
    let wide = 2.0 * t + tol;
    let closed = |f: Face<'_>| (!opened.contains(&f.id())).then(|| outward_plane(f))?;
    // The faces across the straight edges of `f`, and those across its outer loop's: a boss that
    // stands clear of every side bounds a hole of its base, and its own walls are no end of it.
    let beside = |f: Face<'_>| -> Vec<FaceId> {
        f.uses()
            .map(Use::edge)
            .filter(|&e| line(e).is_some())
            .filter_map(|e| across(body, e, f.id()).map(Face::id))
            .collect()
    };
    let round = |f: Face<'_>| -> Vec<FaceId> {
        f.loops()
            .filter(|l| l.record().is_outer(f.surface()) == Some(true))
            .flat_map(|l| l.uses().map(Use::edge).collect::<Vec<_>>())
            .filter(|&e| line(e).is_some())
            .filter_map(|e| across(body, e, f.id()).map(Face::id))
            .collect()
    };
    body.faces().any(|crest| {
        let Some((top, up)) = closed(crest) else {
            return false;
        };
        let around = beside(crest);
        // Each wall beside the crest, square to it, and whether its shoulder shares an end with
        // the crest.
        let walls: Vec<(Plane, bool)> = around
            .iter()
            .filter_map(|&w| {
                let wall = body.face(w)?;
                let on = closed(wall).filter(|&(_, n)| square(n, up))?;
                let shoulder = beside(wall)
                    .into_iter()
                    .filter(|&s| s != crest.id())
                    .filter_map(|s| body.face(s))
                    .find(|&s| {
                        outward_plane(s).is_some_and(|(q, n)| {
                            parallel(n, up) && n.dot(up) > 0.0 && up.dot(top - q) > tol
                        })
                    });
                let shares = shoulder.is_some_and(|s| {
                    let ends = round(s);
                    around.iter().any(|e| *e != w && ends.contains(e))
                });
                Some((on, shares))
            })
            .collect();
        walls.iter().enumerate().any(|(i, &((o, n), one))| {
            walls.iter().skip(i + 1).any(|&((p, m), other)| {
                let w = n.dot(o - p);
                (one || other) && parallel(n, m) && n.dot(m) < 0.0 && w > 0.0 && w <= wide
            })
        })
    })
}

/// The cavity of `body`'s inward shell by `thickness` (negative), open through `opened`, where
/// a feature's floor lands (`choose`, [`landed`]); `None` where none does: the ordinary route. Where one
/// does, the split is the shell's only route (`features::cavity_less`).
///
/// # Errors
///
/// As `features::cavity_less`: what the split refuses is the shell's refusal, such as
/// [`OffsetError::WallsTouch`] where the body with the landed features filled is pinched
/// elsewhere. A stop, an exhausted budget and a defect from any step.
pub(crate) fn cavity(
    body: &Brep,
    opened: &BTreeSet<FaceId>,
    thickness: Length,
    choose: Choose,
    look: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Option<Done<Offset>>, OffsetError> {
    let found = choose(body, opened, -thickness.mm(), look, cx)?;
    if cx.stop.is_set() {
        return Err(OffsetError::Stopped);
    }
    if found.is_empty() {
        return Ok(None);
    }
    features::cavity_less(body, opened, thickness, &found, look, cx).map(Some)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use scx_blend::{BlendAsk, Size, blend};
    use scx_boolean::{BooleanOp, boolean};
    use scx_brep::Document;
    use scx_brep::op::PlainCx;
    use scx_num::cert::Owed;
    use scx_num::frame::Frame;
    use scx_surface::blend::Section;

    use super::*;
    use crate::error::{OffsetUnsupported, ShellWhy};
    use crate::join::Join;
    use crate::shell::hollow_choosing;

    /// The shell of `body` closed by `t`, with `choose` for what lands; whether it owes a retry.
    fn shelled(body: &Brep, t: f64, choose: Choose) -> Result<bool, OffsetError> {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let cx = &mut plain.cx(&doc);
        hollow_choosing(body, &[], mm(-t), Join::Extend, choose, None, cx).map(|d| {
            d.body
                .noted()
                .iter()
                .any(|n| n.owed() == Some(Owed::ScxRetry))
        })
    }

    fn mm(v: f64) -> Length {
        Length::from_mm(v)
    }

    fn block(f: &Frame, at: [f64; 3], size: [f64; 3]) -> Brep {
        let o =
            f.origin() + f.x().as_vec() * at[0] + f.y().as_vec() * at[1] + f.z().as_vec() * at[2];
        let f = Frame::new(o, f.z().as_vec(), f.x().as_vec()).unwrap();
        let doc = Document::default();
        scx_make::block(&f, size.map(mm), &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body
    }

    fn less(a: &Brep, b: &Brep) -> Brep {
        let doc = Document::default();
        boolean(a, b, BooleanOp::Subtract, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body
    }

    /// A cup: the block 20 x 20 x 20 less a pocket 14 x 14 from z = 3 up, every wall 3.
    fn cup() -> Brep {
        let f = Frame::WORLD;
        less(
            &block(&f, [0.0; 3], [20.0; 3]),
            &block(&f, [3.0, 3.0, 3.0], [14.0, 14.0, 20.0]),
        )
    }

    /// The cup with its upright edge at the origin rounded by 0.5, which a wall past 0.5 drops
    /// from the cavity's source.
    fn rounded_cup() -> Brep {
        let b = cup();
        let on = |p: Point3| p.x.abs() < 1e-9 && p.y.abs() < 1e-9;
        let e = b
            .edges()
            .find(|e| on(e.start().point()) && on(e.end().point()))
            .unwrap()
            .id();
        let doc = Document::default();
        let asks = [BlendAsk {
            edges: vec![e],
            size: Size::Radius(mm(0.5)),
            section: Section::Circle,
        }];
        blend(&b, &asks, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .done
            .body
    }

    /// The pocket of `b`, its floor and four walls; `meets` every other
    /// face where `all`, else the one it opens through.
    fn pocket(b: &Brep, all: bool) -> Landed {
        let doc = Document::default();
        let feature = features::pockets(b, &mut Budget::unlimited(), &PlainCx::new().cx(&doc))
            .unwrap()
            .unwrap()
            .into_iter()
            .find(|x| {
                let up = |f: &FaceId| {
                    b.face(*f)
                        .and_then(outward_plane)
                        .is_some_and(|p| p.1.z > 0.5)
                };
                x.faces().len() == 5 && x.faces().iter().any(up)
            })
            .unwrap();
        let walls: Vec<Plane> = feature
            .faces()
            .iter()
            .map(|&f| outward_plane(b.face(f).unwrap()).unwrap())
            .collect();
        let own = |f: FaceId| feature.faces().contains(&f);
        let floor = feature
            .faces()
            .iter()
            .copied()
            .find(|&f| outward_plane(b.face(f).unwrap()).unwrap().1.z > 0.5)
            .unwrap();
        let meets = b
            .faces()
            .filter(|f| !own(f.id()))
            .filter(|&f| all || outward_plane(f).is_some_and(|(_, n)| n.z > 0.5))
            .map(Face::id)
            .collect();
        Landed {
            level: BTreeSet::new(),
            feature,
            floor,
            walls,
            meets,
        }
    }

    /// Row `PF5723`: what a wall of 2 closes, read from the planes: a rib right across a block, half
    /// across it or along its edge and a flange, up to 4 thick; not a rib 4.1 thick, nor a boss
    /// that stands clear of every side, nor a rib whose own wall is open.
    #[test]
    fn a_rib_the_wall_closes_is_told_from_its_planes() {
        let doc = Document::default();
        let with = |at, size| {
            let f = Frame::WORLD;
            let base = block(&f, [0.0; 3], [80.0, 40.0, 10.0]);
            let cx = &mut PlainCx::new();
            boolean(
                &base,
                &block(&f, at, size),
                BooleanOp::Union,
                &mut cx.cx(&doc),
            )
            .unwrap()
            .body
        };
        for (at, size, closes) in [
            ([10.0, 0.0, 9.0], [3.0, 40.0, 9.0], true),
            ([10.0, 0.0, 9.0], [4.0, 40.0, 9.0], true),
            ([10.0, 0.0, 9.0], [4.1, 40.0, 9.0], false),
            ([10.0, 0.0, 9.0], [3.0, 20.0, 9.0], true),
            ([0.0, 0.0, 9.0], [3.0, 40.0, 9.0], true),
            ([-10.0, 0.0, 0.0], [11.0, 40.0, 3.0], true),
            ([15.0, 15.0, 9.0], [3.0, 3.0, 9.0], false),
        ] {
            let b = with(at, size);
            assert_eq!(
                rib_closes(&b, &BTreeSet::new(), 2.0),
                closes,
                "{at:?} {size:?}"
            );
        }
        let b = with([10.0, 0.0, 9.0], [3.0, 40.0, 9.0]);
        let wall = b.faces().find(|&f| {
            outward_plane(f).is_some_and(|(o, n)| n.x > 0.5 && (o.x - 13.0).abs() < 1e-9)
        });
        assert!(!rib_closes(&b, &BTreeSet::from([wall.unwrap().id()]), 2.0));
    }

    /// Row `PF5723` (review 1222iL): past the choice there is no second route. A wall of 2 grows
    /// the cup's pocket over all of its cavity: no solid is left of it, and the shell is
    /// refused for that, on the body and on the source a round was dropped from, never the cup
    /// given back whole.
    #[test]
    fn an_empty_cavity_past_the_choice_is_the_shells_refusal() {
        for b in [cup(), rounded_cup()] {
            let e = shelled(&b, 2.0, |b, _, _, _, _| Ok(vec![pocket(b, true)]));
            assert!(matches!(e, Err(OffsetError::NoSolid)), "{e:?}");
        }
    }

    /// Row `PF5723` (review 1222iL): the cup shells by 1 on the ordinary route, but a step of a
    /// chosen split that refuses is the shell's refusal: the made offset too near the cut (by 2,
    /// a face of it 1 from the pocket's), and a deletion that leaves a gap (the pocket's
    /// floor and three walls of four).
    #[test]
    fn a_refused_step_past_the_choice_is_the_shells_refusal() {
        for b in [cup(), rounded_cup()] {
            let retried = shelled(&b, 1.0, landed).unwrap();
            assert!(!retried);
            let near = shelled(&b, 2.0, |b, _, _, _, _| Ok(vec![pocket(b, false)]));
            assert!(
                matches!(
                    near,
                    Err(OffsetError::Unsupported(OffsetUnsupported::Shell(
                        ShellWhy::LandedCut { .. }
                    )))
                ),
                "{near:?}"
            );
            let gap = shelled(&b, 1.0, |b, _, _, _, _| {
                let mut l = pocket(b, true);
                let keep: Vec<FaceId> = l.feature.faces().iter().copied().skip(1).collect();
                l.feature = Feature::of(keep);
                Ok(vec![l])
            });
            assert!(matches!(gap, Err(OffsetError::Local(_))), "{gap:?}");
        }
    }

    /// Row `PF5723` (review 1222iL): a side `2t` and the resolution from a cut is clear of it
    /// just past that, and is not just short of it, wherever the body stands and however it is
    /// turned. Far out the clearance also holds the rounding of the coordinates: a side past the bound
    /// by less than that is not called clear.
    #[test]
    fn a_side_is_clear_of_a_cut_by_the_same_distance_far_from_the_origin() {
        let z = Vec3::Z;
        for (o, turn) in [
            (Point3::ORIGIN, 0.0),
            (Point3::new(1e6, -2e6, 5e5), 0.0),
            (Point3::new(1e6, -2e6, 5e5), 0.3),
        ] {
            let x = Vec3::new(scx_num::fmath::cos(turn), scx_num::fmath::sin(turn), 0.0);
            let f = Frame::new(o, z, x).unwrap();
            let apart = |past: f64| {
                let whole = block(&f, [0.0; 3], [40.0, 40.0, 10.0]);
                let gap = 4.0 + whole.resolution().zone().mm() + past;
                let b = less(&whole, &block(&f, [gap, 10.0, 5.0], [10.0, 20.0, 20.0]));
                pocket(&b, false).apart(&b, &Changes::default(), 4.0)
            };
            assert!(apart(1e-7), "{o:?} {turn}: past the bound");
            assert!(!apart(-1e-7), "{o:?} {turn}: short of the bound");
            assert_eq!(apart(2e-9), o == Point3::ORIGIN, "{o:?} {turn}");
        }
    }
}
