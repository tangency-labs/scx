// Written for solidcorex. Apache-2.0.
//! The foot blends of posts that run out over a carried round (solidcore's #39443, rows `PF10346`
//! and `PF10364`). A plate's side moves and takes its rounded corner along; a boss stands so near that
//! the blend round its foot runs out over that corner. The corner does not come off from under the
//! foot, and beside a foot that stays it goes back without cutting it. So the foot comes off first and
//! goes back last ([`super::carried_offset`]), as if it had been made after the move.
//!
//! The blend at a hole's mouth goes the same way (row `PF14347`): with it on, the corner's round has the flat
//! on both sides of it and its gap is not closed, and a corner that comes to lie over it is not made again
//! across a rounded one.
//!
//! The direct move asks the same of the rounds it takes off ([`super::prepare_turn`]).
//!
//! A foot that runs over a face that moves itself stays on: the corner ends on it there, and follows
//! its side beside it.
//!
//! Decided up front, from the body alone: a torus or a cone from a plane that stays to the wall of a
//! cylinder standing on it, which one of the carried rounds ends on or comes to lie under, or a side that
//! moves beside it does (row `PF13159`), and nothing cuts but that corner: beside the foot are only its
//! two faces, the carried rounds and theirs. Where the corner comes to rest is read off its moved sides
//! ([`Corner`]), so a foot it stays clear of is left alone.

use std::collections::{BTreeMap, BTreeSet};

use scx_blend::Chamfer;
use scx_brep::op::Cx;
use scx_brep::{Brep, EdgeShape, FaceId};
use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;

use super::{AskSize, Carried, Links, Moves, Route, analytic, feet};
use crate::error::OffsetError;
use crate::thin::outward_plane;

/// What runs out over the carried rounds.
#[derive(Debug, Default)]
pub(super) struct Over {
    /// The feet of posts and the mouths of holes, to come off first and go back last.
    pub(super) blends: Vec<Carried>,
    /// The first foot that no carried round ends on yet: left on, it would hang.
    pub(super) hangs: Option<FaceId>,
    /// Whether no carried round ends on one of them yet: it is the move that brings the two together.
    pub(super) reached: bool,
}

/// The feet and the mouths over the rounds `carried` as the faces `asked` move, none of them in `open`.
///
/// # Errors
///
/// A read that ran out of budget or was stopped ([`OffsetError::spent`]): it says nothing of the foot.
///
/// **Cost.** A walk of the edges of each carried round, of each face beside one and of each cone beside the
/// flats it ends on, and one reading of the chain for each torus among these that has the shape of a foot: all
/// on one balance.
pub(super) fn feet(
    body: &Brep,
    carried: &[Carried],
    asked: &BTreeMap<FaceId, Length>,
    open: &BTreeSet<FaceId>,
    cx: &mut Cx<'_>,
) -> Result<Over, OffsetError> {
    cx.counted(|cx| {
        let mut balance = cx.budget();
        let found = feet_on(body, carried, (asked, open), &mut balance, cx);
        (found, balance.used())
    })
}

/// [`feet`], its walks and readings charged to `balance`.
fn feet_on(
    body: &Brep,
    carried: &[Carried],
    (asked, open): (&BTreeMap<FaceId, Length>, &BTreeSet<FaceId>),
    balance: &mut Budget,
    cx: &mut Cx<'_>,
) -> Result<Over, OffsetError> {
    let (mut touched, mut near) = (BTreeSet::new(), BTreeSet::new());
    // the carried rounds, and with them the faces they lie between: one corner's
    let (mut rounds, mut corner) = (BTreeSet::new(), BTreeSet::new());
    for c in carried {
        feet::pay((&mut *balance, cx.stop))?;
        rounds.insert(c.face);
        corner.insert(c.face);
        corner.extend(c.supports);
        if matches!(c.route, Route::Moved(_) | Route::Stays(_)) {
            continue;
        }
        let beside = feet::beside(body, c.face, (&mut *balance, cx.stop))?;
        for g in beside.into_iter().filter(|g| !c.supports.contains(g)) {
            touched.insert(g);
            near.insert(g);
            // (the flats the round ends on: a foot on one of them may come to lie over it)
            if !asked.contains_key(&g)
                && let Some((_, up)) = body.face(g).and_then(outward_plane)
                && let Some(to) = Corner::moved(body, c, asked, up)
            {
                for f in feet::beside(body, g, (&mut *balance, cx.stop))? {
                    feet::pay((&mut *balance, cx.stop))?;
                    if to.reaches(body, f, (&mut *balance, cx.stop))? {
                        near.insert(f);
                    }
                }
            }
        }
    }
    let mut out = Over::default();
    for g in near {
        feet::pay((&mut *balance, cx.stop))?;
        if asked.contains_key(&g) || open.contains(&g) || rounds.contains(&g) {
            continue;
        }
        let Some(surface) = body.face(g).map(scx_brep::Face::surface) else {
            continue;
        };
        if !matches!(surface, Surface::Torus(_) | Surface::Cone(_)) {
            continue;
        }
        let foot = feet::is_foot_shape(body, g, (&mut *balance, cx.stop))?;
        if !foot && !feet::is_mouth_shape(body, g, (&mut *balance, cx.stop))? {
            continue;
        }
        let beside = feet::beside(body, g, (&mut *balance, cx.stop))?;
        if beside.iter().any(|f| asked.contains_key(f)) {
            continue;
        }
        // Whole but for the corner: a hole through the foot, a slot, a rib or another foot across it,
        // or a flat on the post, is not put back by a new blend, and the foot stays on as before.
        let cut = |on: [FaceId; 2]| {
            beside
                .iter()
                .any(|f| !on.contains(f) && !corner.contains(f))
        };
        let read = match surface {
            Surface::Torus(t) => {
                let (mut linked, mut split) = (Links::default(), BTreeSet::new());
                let marks = (&mut linked, &mut split);
                let how = (asked, Moves::Offset, marks, (true, true));
                let read = cx.metered(&mut *balance, |cx| analytic(body, g, t.minor(), how, cx));
                match read {
                    Err(e) if e.spent() => return Err(e),
                    Ok(Some((on, size, section))) if linked.is_empty() && split.is_empty() => {
                        stands(body, on).then_some((on, size, section))
                    }
                    // (a face the read refuses, one of a chain or one beside a face in pieces is no
                    // clean foot alone)
                    _ => None,
                }
            }
            _ => chamfer(body, g, &beside, (&mut *balance, cx.stop))?,
        };
        if let Some((supports, size, section)) = read.filter(|r| !cut(r.0)) {
            let reached = !touched.contains(&g);
            out.reached |= reached;
            if foot && reached && out.hangs.is_none() {
                out.hangs = Some(g);
            }
            out.blends.push(Carried {
                face: g,
                supports,
                size,
                section,
                route: Route::Reblend,
                linked: false,
                picked: false,
                stretches: None,
            });
        }
    }
    Ok(out)
}

/// Where the round of a plate's corner comes to rest between its two sides, seen along its axis.
struct Corner {
    /// A point of its axis.
    centre: Point3,
    /// The ways out of its two sides.
    sides: [Vec3; 2],
    /// A point of each of these that moves, where it comes to rest.
    moved: [Option<Point3>; 2],
    radius: f64,
}

impl Corner {
    /// The round `c` between two flat sides, square to `up`, once these have moved as `asked`; `None` for any
    /// other and where neither moves.
    fn moved(body: &Brep, c: &Carried, asked: &BTreeMap<FaceId, Length>, up: Vec3) -> Option<Self> {
        let (Route::Reblend, Section::Circle, &AskSize::Radius(radius)) =
            (c.route, c.section, &c.size)
        else {
            return None;
        };
        let Some(Surface::Cylinder(round)) = body.face(c.face).map(scx_brep::Face::surface) else {
            return None;
        };
        let by = c.supports.map(|s| asked.get(&s).map_or(0.0, |d| d.mm()));
        if by == [0.0; 2] {
            return None;
        }
        let [n, m] = c.supports.map(|s| body.face(s).and_then(outward_plane));
        let ((p, n), (q, m)) = (n?, m?);
        // (a corner of the plate, its round full: not one between a side and a wall that stands on it)
        let axis = round.frame().z().as_vec();
        if axis.cross(up).length() > scx_local::TANGENT_ANGLE
            || body.face(c.face).map(crate::margin::outward_sign)? * round.sense().sign() < 0.0
        {
            return None;
        }
        let g = n.dot(m);
        let det = 1.0 - g * g;
        if det <= scx_local::TANGENT_ANGLE {
            return None;
        }
        let [d, e] = by;
        Some(Self {
            centre: round.frame().origin() + n * ((d - g * e) / det) + m * ((e - g * d) / det),
            sides: [n, m],
            moved: [(p, n, d), (q, m, e)].map(|(p, n, d)| (d != 0.0).then(|| p + n * d)),
            radius: radius.mm(),
        })
    }

    /// Whether the round, at rest, lies under the foot `f` of a round post by more than the resolution: the
    /// circle the foot ends in runs out past it. It is farthest out on the line from the round's axis through
    /// the post's, and there it is past the round where that line leaves between the two sides. Or whether a
    /// side that moved lies under it so, the post itself still on the plate. The mouth of a hole
    /// is asked of the round alone: a side cuts it as it stands. And where the round opens the wall of the
    /// hole as well, the mouth stays on: it does not go back over a bare hole.
    fn reaches(
        &self,
        body: &Brep,
        f: FaceId,
        (balance, stop): (&mut Budget, &Stop),
    ) -> Result<bool, OffsetError> {
        let (axis, narrow, wide) = match body.face(f).map(scx_brep::Face::surface) {
            Some(Surface::Torus(t)) => (t.frame(), t.major().mm() - t.minor().mm(), t.major().mm()),
            Some(Surface::Cone(c)) => {
                let Some((narrow, wide)) =
                    circles(body, f, c.frame().z().as_vec(), (balance, stop))?
                else {
                    return Ok(false);
                };
                (c.frame(), narrow, wide)
            }
            _ => return Ok(false),
        };
        let z = axis.z().as_vec();
        let to = axis.origin() - self.centre;
        let to = to - z * to.dot(z);
        let far = to.length();
        let [n, m] = self.sides;
        let g = n.dot(m);
        let (p, q) = (to.dot(n), to.dot(m));
        let zone = body.resolution().zone().mm();
        let out = |by: f64| p - g * q > 0.0 && q - g * p > 0.0 && far + by > self.radius;
        if feet::is_mouth_shape(body, f, (balance, stop))? {
            return Ok(out(wide - zone) && !out(narrow + zone));
        }
        if out(wide - zone) {
            return Ok(true);
        }
        let mut under = self.sides.into_iter().zip(self.moved);
        Ok(under.any(|(n, at)| {
            at.is_some_and(|at| {
                let room = (at - axis.origin()).dot(n);
                wide > room + zone && narrow < room - zone
            })
        }))
    }
}

/// The radii of the narrowest and the widest circle about `axis` among the edges of the cone `f`: a unit an edge.
///
/// # Errors
///
/// [`feet::pay`]'s.
fn circles(
    body: &Brep,
    f: FaceId,
    axis: Vec3,
    (balance, stop): (&mut Budget, &Stop),
) -> Result<Option<(f64, f64)>, OffsetError> {
    let mut found: Option<(f64, f64)> = None;
    for u in body.face(f).into_iter().flat_map(scx_brep::Face::uses) {
        feet::pay((&mut *balance, stop))?;
        if let EdgeShape::Curve {
            curve: Curve::Circle(c),
            ..
        } = u.edge().shape()
            && c.frame().z().as_vec().cross(axis).length() <= scx_local::TANGENT_ANGLE
        {
            let r = c.radius().mm();
            found = Some(found.map_or((r, r), |(a, b)| (a.min(r), b.max(r))));
        }
    }
    Ok(found)
}

/// Whether the two faces `on` are a plane and the wall of a cylinder square to it.
fn stands(body: &Brep, on: [FaceId; 2]) -> bool {
    let [a, b] = on;
    [(a, b), (b, a)].into_iter().any(|(flat, wall)| {
        let flat = body.face(flat).and_then(outward_plane);
        let Some(Surface::Cylinder(wall)) = body.face(wall).map(scx_brep::Face::surface) else {
            return false;
        };
        flat.is_some_and(|(_, n)| {
            n.cross(wall.frame().z().as_vec()).length() <= scx_local::TANGENT_ANGLE
        })
    })
}

/// The cone `g` as a chamfer between a plane and a cylinder about its axis, two of the faces
/// `beside` it, its setbacks read from its circles on them; `None` where it is no such chamfer.
/// A unit an edge.
///
/// # Errors
///
/// [`feet::pay`]'s.
fn chamfer(
    body: &Brep,
    g: FaceId,
    beside: &BTreeSet<FaceId>,
    (balance, stop): (&mut Budget, &Stop),
) -> Result<Option<([FaceId; 2], AskSize, Section)>, OffsetError> {
    let Some(face) = body.face(g) else {
        return Ok(None);
    };
    let Surface::Cone(cone) = face.surface() else {
        return Ok(None);
    };
    let axis = cone.frame().z().as_vec();
    // the circles about the axis, each with the face across it
    let mut rims: BTreeMap<FaceId, (Point3, f64)> = BTreeMap::new();
    for u in face.uses() {
        feet::pay((&mut *balance, stop))?;
        let edge = u.edge();
        let EdgeShape::Curve {
            curve: Curve::Circle(c),
            ..
        } = edge.shape()
        else {
            continue;
        };
        if c.frame().z().as_vec().cross(axis).length() > scx_local::TANGENT_ANGLE {
            continue;
        }
        for n in edge.fins().filter(|n| n.face != g) {
            rims.entry(n.face)
                .or_insert_with(|| (c.frame().origin(), c.radius().mm()));
        }
    }
    Ok(setbacks(body, beside, axis, &rims))
}

/// The chamfer's supports and setbacks from its circles `rims` about `axis`, by the face across each.
fn setbacks(
    body: &Brep,
    beside: &BTreeSet<FaceId>,
    axis: Vec3,
    rims: &BTreeMap<FaceId, (Point3, f64)>,
) -> Option<([FaceId; 2], AskSize, Section)> {
    let on = |plane: bool| {
        let mut found = rims.iter().filter(|(f, _)| {
            beside.contains(f)
                && match body.face(**f).map(scx_brep::Face::surface) {
                    Some(Surface::Plane(_)) => plane,
                    Some(Surface::Cylinder(_)) => !plane,
                    _ => false,
                }
        });
        let (&f, &(at, r)) = found.next()?;
        found.next().is_none().then_some((f, at, r))
    };
    let ((flat, at, wide), (wall, up, narrow)) = (on(true)?, on(false)?);
    if !stands(body, [flat, wall]) {
        return None;
    }
    let (first, second) = (wide - narrow, (up - at).dot(axis).abs());
    let zone = body.resolution().zone().mm();
    if first <= zone || second <= zone {
        return None;
    }
    let size = if (first - second).abs() <= zone {
        Chamfer::Equal(Length::from_mm(first))
    } else {
        Chamfer::Distances {
            first: Length::from_mm(first),
            second: Length::from_mm(second),
            along: flat,
        }
    };
    Some(([flat, wall], AskSize::Chamfer(size), Section::Chord))
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use scx_blend::{BlendAsk, Size, blend};
    use scx_boolean::{BooleanOp, boolean};
    use scx_brep::Document;
    use scx_brep::op::{NoTrace, Scratch, Settings};
    use scx_num::frame::Frame;

    use super::*;

    fn mm(x: f64) -> Length {
        Length::from_mm(x)
    }

    /// `f` on a budget of `limit`, and what it charged.
    fn on<T>(limit: u64, f: impl FnOnce(&mut Cx<'_>) -> T) -> (T, u64) {
        let (doc, stop) = (Document::default(), Stop::new());
        let settings = Settings::new().with_budget(limit);
        let mut scratch = Scratch::new();
        let made = f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace));
        (made, scratch.charged())
    }

    /// `body` with the blend `of` on its edge whose middle is nearest `p`.
    fn blended(body: &Brep, p: [f64; 3], of: (Size, Section), cx: &mut Cx<'_>) -> Brep {
        let p = Point3::new(p[0], p[1], p[2]);
        let off = |e: &scx_brep::Edge<'_>| {
            let x = e.bounding_box().unwrap();
            x.min().midpoint(x.max()).distance(p)
        };
        let edge = body.edges().min_by(|a, b| off(a).total_cmp(&off(b)));
        let ask = BlendAsk {
            edges: vec![edge.unwrap().id()],
            size: of.0,
            section: of.1,
        };
        blend(body, &[ask], cx).unwrap().done.body
    }

    /// A plate 40 x 40 x 10 with its corner at (40, 40) rounded 8, and a boss of radius 5 whose foot,
    /// a round or a chamfer of 1.3, runs out over that corner; or a hole there for the boss, and its mouth.
    fn part(round: bool, hole: bool, limit: u64) -> Brep {
        on(limit, |cx| {
            let at = |x, z| Frame::new(Point3::new(x, x, z), Vec3::Z, Vec3::X).unwrap();
            let plate = scx_make::block(&at(0.0, 0.0), [40.0, 40.0, 10.0].map(mm), cx).unwrap();
            let radius = |r| (Size::Radius(mm(r)), Section::Circle);
            let plate = blended(&plate.body, [40.0, 40.0, 5.0], radius(8.0), cx);
            let (from, how) = if hole {
                (-1.0, BooleanOp::Subtract)
            } else {
                (9.0, BooleanOp::Union)
            };
            let tool = scx_make::cylinder(&at(33.4, from), mm(5.0), mm(12.0), cx).unwrap();
            let body = boolean(&plate, &tool.body, how, cx).unwrap();
            let foot = if round {
                radius(1.3)
            } else {
                (Size::Chamfer(Chamfer::Equal(mm(1.3))), Section::Chord)
            };
            blended(&body.body, [33.4, 33.4, 10.0], foot, cx)
        })
        .0
    }

    /// The walks and the readings of a foot, round or chamfer, are on one balance: what they charge
    /// together is enough, no smaller grant is, and each one short is an exhausted budget. A stop set
    /// before is a stop. A round named twice is walked twice.
    #[test]
    fn the_feet_are_read_on_one_budget() {
        let whole = Settings::new().budget().remaining();
        for (by_round, hole) in [(true, false), (false, false), (true, true), (false, true)] {
            let body = part(by_round, hole, whole);
            let corner = body
                .faces()
                .find(|f| matches!(f.surface(), Surface::Cylinder(c) if c.radius() == mm(8.0)))
                .unwrap()
                .id();
            let (sides, _) = on(whole, |cx| {
                feet::beside(&body, corner, (&mut cx.budget(), cx.stop)).unwrap()
            });
            let upright = |f: &FaceId| {
                outward_plane(body.face(*f).unwrap()).is_some_and(|(_, n)| n.z.abs() < 0.5)
            };
            let sides: Vec<FaceId> = sides.into_iter().filter(upright).collect();
            let [a, b] = sides[..] else {
                unreachable!("the corner lies between two sides: {sides:?}")
            };
            let round = |route| Carried {
                face: corner,
                supports: [a, b],
                size: AskSize::Radius(mm(8.0)),
                section: Section::Circle,
                route,
                linked: false,
                picked: false,
                stretches: None,
            };
            let asked = BTreeMap::from([(a, mm(0.4))]);
            let read = |limit, carried: &[Carried], stopped: bool| {
                on(limit, |cx| {
                    if stopped {
                        cx.stop.set();
                    }
                    let found = feet(&body, carried, &asked, &BTreeSet::new(), cx);
                    found.map(|f| f.blends.len())
                })
            };
            let one = [round(Route::Reblend)];
            let (found, charged) = read(whole, &one, false);
            assert_eq!(found.unwrap(), 1);
            assert_eq!(read(charged, &one, false).0.unwrap(), 1);
            for limit in 0..charged {
                let short = read(limit, &one, false).0;
                assert!(matches!(short, Err(OffsetError::Exhausted)), "{limit}");
            }
            let stopped = read(whole, &one, true).0;
            assert!(matches!(stopped, Err(OffsetError::Stopped)));
            let two = [round(Route::Reblend), round(Route::Reblend)];
            assert!(read(whole, &two, false).1 > charged);
        }
    }
}
