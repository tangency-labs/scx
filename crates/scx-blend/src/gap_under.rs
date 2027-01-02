// Written for solidcorex. Apache-2.0.
//! A gap the blend of a circular rim would leave under a boss that hangs over it (row `PF9317`),
//! refused by name ([`KeepError::GapUnder`]). Under [`WallFoot::CutUnder`] that is the body asked
//! for.
//!
//! **What a gap is.** The blend takes the material below the plane the boss stands on, out from its
//! contact circle, and the boss's own above the plane stays. So the result has an *underside* there: a
//! face on that plane with its material on the plane's outer side. Its place says whose it is:
//!
//! - inside the picked rim's own cut, between the contact circle and the rim. An underside elsewhere
//!   on the plane, of another rim's blend, an arm or another solid, is not this rim's.
//! - inside the material of the body as given. One that was there before the blend, over a pocket or
//!   past the part's side, was on its boundary, though the blend may have made its face anew.
//! - not one of the blend's own faces: a chamfer may lie flat on the plane.
//!
//! Each is asked of points of that underside, never of an area summed over the body: what grows or
//! shrinks elsewhere neither blames the rim nor hides its gap. The points are on the underside's edges,
//! and a hair inside them where the edge itself was on the boundary before (the boss's foot): only a
//! point shown to lie on the trimmed underside speaks, as the hair may be more than its width. The
//! rim whose blend the underside runs into at such an edge is named before one that has it in reach only.
//!
//! **Limit.** A gap named is there; one not found is no proof that there is none. Four places of each
//! edge are asked, so a gap that shows between them only is not seen, nor one narrower than the hair's
//! least, nor a point whose place on the underside or in the body as given is not told.
//!
//! perf: one unit for each face the blend made; where a picked circle stands beside a plane, one more
//! for each other face it changed, with a net's read as [`read_as`] does. A rim's reach is read
//! only where the result has an underside on its plane, and a point classified only in that reach.

use std::collections::BTreeSet;

use scx_bodyq::{BodyqError, PointClass, classify_point_under};
use scx_brep::op::{Cx, Proofs};
use scx_brep::{
    Brep, Changes, Edge, EdgeId, EdgeShape, Face, FaceId, FaceSide, Origin, Use, UvSide,
};
use scx_curve::{Circle, Curve};
use scx_num::budget::{Budget, Exhausted, Stop};
use scx_num::frame::Sense;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Plane, Surface, SurfaceError};

use crate::flat::read_as;
use crate::keep_features::KeepError;
use crate::plan::{Bend, Character};
use crate::{BlendAsk, BlendOptions, Blended, InsertError, WallFoot};

/// How far inside an underside's edge a point is asked, in the body's resolutions: the first of these
/// that is still on the underside.
const INSIDE: [f64; 3] = [16.0, 8.0, 4.0];

/// A plane by a point of it and its unit normal out of the material.
type Side = (Point3, Vec3);

/// A picked rim beside a plane, and what its blend took of that plane.
struct Rim<'a> {
    edge: EdgeId,
    /// The size asked.
    size: f64,
    circle: &'a Circle,
    support: FaceId,
    on: Side,
    /// The faces its blend made.
    faces: BTreeSet<FaceId>,
    /// The least and the greatest distance from the axis its cut takes on the plane ([`reach`]),
    /// read once the result has an underside there.
    reach: [f64; 2],
}

/// Refuses `made`, the blend of `asks` on `body`, where it left a gap under a boss beside a convex
/// circular rim (module docs). `spent` is the work done on the blend before. The work done here.
///
/// # Errors
///
/// The refusal, a budget spent and a stop.
pub(crate) fn refused(
    body: &Brep,
    asks: &[BlendAsk],
    opts: &BlendOptions,
    made: &Blended,
    spent: u64,
    cx: &mut Cx<'_>,
) -> Result<u64, InsertError> {
    if opts.wall_foot != WallFoot::Stop {
        return Ok(0);
    }
    let mut budget = cx.budget();
    budget.record(spent);
    let proofs = cx.settings.proofs;
    let found = gap(body, asks, made, proofs, &mut budget, cx.stop);
    let work = budget.used().saturating_sub(spent);
    cx.scratch.note_charged(work);
    match found? {
        Some((support, cause)) => Err(InsertError::Kept {
            face: support,
            cause,
        }),
        None => Ok(work),
    }
}

/// The first gap [`refused`] names, with the face the boss stands on.
fn gap(
    body: &Brep,
    asks: &[BlendAsk],
    made: &Blended,
    proofs: Proofs,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<(FaceId, KeepError)>, InsertError> {
    let zone = body.resolution().zone().mm();
    let mut rims = rims(body, asks, made, budget, stop)?;
    if rims.is_empty() {
        return Ok(None);
    }
    let out = &made.done.body;
    let own: BTreeSet<FaceId> = crate::room::new_faces(&made.made, &made.corners)
        .into_iter()
        .map(|(f, _)| f)
        .collect();
    // the undersides on a rim's plane, each with the rims it is beside
    let mut undersides = Vec::new();
    for id in changed(&made.done.changes) {
        if own.contains(&id) {
            continue;
        }
        let Some(f) = out.face(id) else { continue };
        budget.charge(1).map_err(InsertError::Exhausted)?;
        let Some(plane) = plane_of(out, id, zone, budget, stop)? else {
            continue;
        };
        let Some(n) = out_of(&f, &plane) else {
            continue;
        };
        let beside: Vec<usize> = (0..)
            .zip(&rims)
            .filter(|(_, r)| {
                (plane.frame().origin() - r.on.0).dot(r.on.1).abs() <= zone
                    && (n + r.on.1).length() <= 1e-9
            })
            .map(|(k, _)| k)
            .collect();
        if !beside.is_empty() {
            undersides.push((f, beside));
        }
    }
    if undersides.is_empty() {
        return Ok(None);
    }
    for rim in &mut rims {
        rim.reach = reach(out, rim, zone, budget)?;
    }
    let mut solid = |p: Point3, budget: &mut Budget| inside(body, p, proofs, budget, stop);
    // the rim whose own face the underside runs into, then one that has it in reach
    for runs_into in [true, false] {
        for (f, beside) in &undersides {
            for rim in beside.iter().filter_map(|&k| rims.get(k)) {
                for u in f.uses() {
                    let e = u.edge();
                    if e.fins().any(|x| rim.faces.contains(&x.face)) != runs_into {
                        continue;
                    }
                    if exposed(rim, u, zone, &mut solid, budget, stop)?
                        && convex(body, rim, budget, stop)?
                    {
                        return Ok(Some((
                            rim.support,
                            KeepError::GapUnder {
                                support: rim.support,
                                edge: rim.edge,
                                over: hanging(body, made, f, rim, &own),
                            },
                        )));
                    }
                }
            }
        }
    }
    Ok(None)
}

/// The picked circles beside a plane, by the faces made for them.
fn rims<'a>(
    body: &'a Brep,
    asks: &[BlendAsk],
    made: &Blended,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<Rim<'a>>, InsertError> {
    let zone = body.resolution().zone().mm();
    let mut rims: Vec<Rim<'a>> = Vec::new();
    for m in &made.made {
        budget.charge(1).map_err(InsertError::Exhausted)?;
        let known = rims.iter().any(|r| r.edge == m.edge());
        for r in rims.iter_mut().filter(|r| r.edge == m.edge()) {
            r.faces.insert(m.face());
        }
        if known {
            continue;
        }
        let (Some(e), Some(ask)) = (body.edge(m.edge()), asks.get(m.ask())) else {
            continue;
        };
        let EdgeShape::Curve {
            curve: Curve::Circle(circle),
            ..
        } = e.shape()
        else {
            continue;
        };
        for support in e.fins().map(|f| f.face) {
            let Some(plane) = plane_of(body, support, zone, budget, stop)? else {
                continue;
            };
            let Some(up) = body.face(support).and_then(|f| out_of(&f, &plane)) else {
                continue;
            };
            rims.push(Rim {
                edge: m.edge(),
                size: ask.size.scale().mm(),
                circle,
                support,
                on: (plane.frame().origin(), up),
                faces: BTreeSet::from([m.face()]),
                reach: [0.0; 2],
            });
        }
    }
    Ok(rims)
}

/// The least and the greatest distance from `rim`'s axis its cut takes on the plane: from the rim to
/// the contact circle its faces end on, on the side they lie on. Where all of that circle was in a
/// void nothing is left of it, and a cut toward the axis is taken to reach it.
fn reach(
    out: &Brep,
    rim: &Rim<'_>,
    zone: f64,
    budget: &mut Budget,
) -> Result<[f64; 2], InsertError> {
    let r = rim.circle.radius().mm();
    let (mut span, mut contact) = ([r; 2], None);
    for f in rim.faces.iter().filter_map(|&f| out.face(f)) {
        for u in f.uses() {
            budget.charge(1).map_err(InsertError::Exhausted)?;
            for p in points(u.edge()).into_iter().flatten().map(|(p, _)| p) {
                let at = rim.off(p);
                span = [span[0].min(at), span[1].max(at)];
                if (at - r).abs() > zone && (p - rim.on.0).dot(rim.on.1).abs() <= zone {
                    contact =
                        Some(contact.map_or([at; 2], |[a, b]: [f64; 2]| [a.min(at), b.max(at)]));
                }
            }
        }
    }
    let outward = span[1] - r > r - span[0];
    Ok(match (contact, outward) {
        (Some([_, far]), true) => [r, far],
        (Some([near, _]), false) => [near, r],
        (None, true) => [r, span[1]],
        (None, false) => [0.0, r],
    })
}

impl Rim<'_> {
    /// How far `p` stands from the axis.
    fn off(&self, p: Point3) -> f64 {
        let axis = Vec3::from(self.circle.frame().z());
        let w = p - self.circle.frame().origin();
        (w - axis * w.dot(axis)).length()
    }
}

/// Whether the underside with the use `u` in its loops lies there in what was material of the body as
/// given (`solid`) and in `rim`'s cut.
fn exposed(
    rim: &Rim<'_>,
    u: Use<'_>,
    zone: f64,
    solid: &mut impl FnMut(Point3, &mut Budget) -> Result<bool, InsertError>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, InsertError> {
    let within = |p: Point3| {
        let at = rim.off(p);
        rim.reach[0] - zone <= at && at <= rim.reach[1] + zone
    };
    for (p, along) in points(u.edge()).into_iter().flatten() {
        budget.charge(1).map_err(InsertError::Exhausted)?;
        // a face lies to the left of its loops about its outward normal, here against the rim's;
        // where the material is on the front of its surface, that normal is turned
        let front = u.face().shell(FaceSide::Front).region().is_solid();
        let along = if (u.sense() == Sense::Forward) == front {
            -along
        } else {
            along
        };
        let into = (-rim.on.1).cross(along);
        if within(p) && solid(p, budget)? {
            return Ok(true);
        }
        if into.length().is_nan() || into.length() <= 0.0 {
            continue;
        }
        for hair in INSIDE {
            let q = p + into * (hair * zone / into.length());
            if !on_face(u.face(), q, zone, budget, stop)? {
                continue;
            }
            if within(q) && solid(q, budget)? {
                return Ok(true);
            }
            break;
        }
    }
    Ok(false)
}

/// Whether the point `p` of the plane of `face`, a plane or a net read as one, is shown to lie on the face
/// inside its loops. `false` too where that is not told.
fn on_face(
    face: Face<'_>,
    p: Point3,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, InsertError> {
    budget.charge(1).map_err(InsertError::Exhausted)?;
    let uv = if let Surface::Plane(plane) = face.surface() {
        let (o, f) = (p - plane.frame().origin(), plane.frame());
        Point2::new(o.dot(*f.x()), o.dot(*f.y()))
    } else {
        match face.surface().invert(p, None, None, budget, stop) {
            Ok(i) if i.foot().distance <= zone => i.foot().at,
            Err(SurfaceError::Exhausted(x)) => return Err(InsertError::Exhausted(x)),
            Err(SurfaceError::Stopped) => return Err(InsertError::Stopped),
            Ok(_) | Err(_) => return Ok(false),
        }
    };
    Ok(face.contains_uv(uv) == Some(UvSide::Inside))
}

/// Four points inside the edge `e`, each with the direction its curve runs there.
fn points(e: Edge<'_>) -> [Option<(Point3, Vec3)>; 4] {
    let EdgeShape::Curve { curve, interval } = e.shape() else {
        return [None; 4];
    };
    [0.125, 0.375, 0.625, 0.875].map(|k| {
        let t = interval.min() + k * interval.length();
        let h = 1e-6 * interval.length();
        Some((curve.point(t), curve.point(t + h) - curve.point(t - h)))
    })
}

/// Whether `p` is inside a solid of `body`, off its boundary.
fn inside(
    body: &Brep,
    p: Point3,
    proofs: Proofs,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, InsertError> {
    match classify_point_under(body, p, proofs, budget, stop) {
        Ok(PointClass::In(r)) => Ok(body.region(r).is_some_and(scx_brep::Region::is_solid)),
        Err(BodyqError::Cancelled) => Err(InsertError::Stopped),
        Err(BodyqError::Exhausted { limit }) => Err(InsertError::Exhausted(Exhausted { limit })),
        Ok(_) | Err(_) => Ok(false),
    }
}

/// Whether `rim` is convex: a concave blend adds material, and may well add an underside of its own.
fn convex(
    body: &Brep,
    rim: &Rim<'_>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, InsertError> {
    let bend = crate::plan::character(body, rim.edge, rim.size, budget, stop)
        .map_err(InsertError::Plan)?;
    Ok(matches!(bend, Character::Sharp(Bend::Convex)))
}

/// The face of `body` that stands on `rim`'s plane and has the underside `f` of `made` below it.
fn hanging(
    body: &Brep,
    made: &Blended,
    f: &Face<'_>,
    rim: &Rim<'_>,
    own: &BTreeSet<FaceId>,
) -> Option<FaceId> {
    let stands = |w: FaceId| {
        w != rim.support
            && body.face(w).is_some_and(|w| {
                w.uses()
                    .any(|u| u.edge().fins().any(|x| x.face == rim.support))
            })
    };
    f.uses()
        .flat_map(|u| u.edge().fins())
        .map(|x| x.face)
        .filter(|w| *w != f.id() && !own.contains(w))
        .find_map(|w| match made.done.changes.faces.origins(w) {
            Some(from) => from.iter().find_map(|o| match *o {
                Origin::Face(w) if stands(w) => Some(w),
                _ => None,
            }),
            None => stands(w).then_some(w),
        })
}

/// The faces of the result an edit changed or made.
fn changed(c: &Changes) -> BTreeSet<FaceId> {
    let c = &c.faces;
    c.replaced
        .iter()
        .map(|r| r.0)
        .chain(c.created.iter().map(|r| r.0))
        .chain(c.merged.iter().map(|m| m.survivor))
        .chain(c.split.iter().flat_map(|s| s.pieces.iter().copied()))
        .collect()
}

/// The plane of the face `f` of `b`, a net's as [`read_as`] tells it.
fn plane_of(
    b: &Brep,
    f: FaceId,
    zone: f64,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<Plane>, InsertError> {
    let read = read_as(b, f, 1e-3 * zone, budget, stop).map_err(|h| InsertError::Plan(h.into()))?;
    Ok(match read {
        Some(Surface::Plane(p)) => Some(p),
        _ => None,
    })
}

/// The unit normal of `face`, on `plane`, out of the material. `None` for material on both sides or
/// on none.
pub(crate) fn out_of(face: &Face<'_>, plane: &Plane) -> Option<Vec3> {
    let z = Vec3::from(plane.frame().z());
    let solid = |side| face.shell(side).region().is_solid();
    match (solid(FaceSide::Front), solid(FaceSide::Back)) {
        (true, false) => Some(-z),
        (false, true) => Some(z),
        _ => None,
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
mod tests {
    use scx_brep::Document;
    use scx_brep::op::PlainCx;
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_surface::blend::Section;

    use super::*;
    use crate::{Chamfer, Size};

    /// The bar of 12 by 24 with a boss of 7 beside its axis, 3 high, and the chamfer of 5 of its rim.
    fn bossed(doc: Document) -> Brep {
        let mm = Length::from_mm;
        let boss = Frame::new(Point3::new(-2.0, 0.0, 21.0), Vec3::Z, Vec3::X).unwrap();
        let mut plain = PlainCx::new();
        let cx = &mut plain.cx(&doc);
        let bar = scx_make::cylinder(&Frame::WORLD, mm(12.0), mm(24.0), cx).unwrap();
        let boss = scx_make::cylinder(&boss, mm(7.0), mm(6.0), cx).unwrap();
        scx_boolean::boolean(&bar.body, &boss.body, scx_boolean::BooleanOp::Union, cx)
            .unwrap()
            .body
    }

    /// The chamfer by `d` of the bar's top rim.
    fn chamfer(bar: &Brep, d: f64) -> BlendAsk {
        let on_rim = |p: Point3| {
            (p.z - 24.0).abs() < 1e-6 && (scx_num::fmath::hypot(p.x, p.y) - 12.0).abs() < 1e-6
        };
        let rim = bar.edges().find(|e| {
            points(*e)
                .into_iter()
                .all(|p| p.is_some_and(|(p, _)| on_rim(p)))
        });
        BlendAsk {
            edges: vec![rim.unwrap().id()],
            size: Size::Chamfer(Chamfer::Equal(Length::from_mm(d))),
            section: Section::Chord,
        }
    }

    /// A gap a blend left on nets is read with geometry promotion on and off. The gap is that of a
    /// chamfer asked to cut under the boss; one asked to stop at it leaves none (issue 3841).
    #[test]
    fn a_gap_on_nets_is_read_without_promotion() {
        let doc = Document::default();
        let bar = scx_bodyq::nurbs_twin(&bossed(doc), &[]).unwrap().body;
        let asks = [chamfer(&bar, 5.0)];
        let opts = BlendOptions::default();
        let blended = |opts: &BlendOptions| {
            let cx = &mut PlainCx::new();
            crate::insert::blend_unplaced(&bar, &asks, opts, &mut cx.cx(&doc)).unwrap()
        };
        let (stopped, mut plain) = (blended(&opts), PlainCx::new());
        assert!(refused(&bar, &asks, &opts, &stopped, 0, &mut plain.cx(&doc)).is_ok());
        let mut under = opts.clone();
        under.wall_foot = WallFoot::CutUnder;
        let made = blended(&under);
        for disabled in [false, true] {
            let mut plain = PlainCx::new();
            let settings = scx_brep::op::Settings::new().with_geometry_promotion_disabled(disabled);
            let mut cx = plain.cx(&doc);
            cx.settings = &settings;
            let got = refused(&bar, &asks, &opts, &made, 0, &mut cx);
            let Err(InsertError::Kept {
                cause: KeepError::GapUnder { edge, over, .. },
                ..
            }) = got
            else {
                panic!("{disabled}: {got:?}");
            };
            assert!(edge == asks[0].edges[0] && over.is_some());
        }
    }

    /// The check's work goes on the operation's count, and it has what the blend left of the limit.
    #[test]
    fn the_check_is_charged_and_has_what_the_blend_left() {
        let doc = Document::default();
        let mm = Length::from_mm;
        let bar = scx_make::cylinder(
            &Frame::WORLD,
            mm(12.0),
            mm(24.0),
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body;
        let asks = [chamfer(&bar, 2.0)];
        let opts = BlendOptions::default();
        let made = crate::insert::blend_unplaced(&bar, &asks, &opts, &mut PlainCx::new().cx(&doc));
        let made = made.unwrap();
        let mut plain = PlainCx::with_budget(1000);
        let work = refused(&bar, &asks, &opts, &made, 0, &mut plain.cx(&doc)).unwrap();
        assert!(work > 0 && plain.charged() == work, "{work}");
        let with = |left: u64| {
            let cx = &mut PlainCx::with_budget(1000);
            refused(&bar, &asks, &opts, &made, 1000 - left, &mut cx.cx(&doc))
        };
        assert_eq!(with(work).unwrap(), work);
        assert!(matches!(with(work - 1), Err(InsertError::Exhausted(_))));
    }
}
