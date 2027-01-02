// Written for solidcorex. Apache-2.0.
//! A rolling-ball round at a corner of its radius law (row `PT200`; the pin's
//! `blend::law_corners`, `LawCornerPieces::classify`, `sphere_zone` and `curve_between`, and
//! its executive's `build_law_corners`, pin #22016).
//!
//! The round is the union of its balls. Each piece of a linear law between two planes is a
//! cone ([`scx_surface::blend::law_cone`], or a cylinder where the piece is constant), and
//! [`crate::law_split`] cut the edge at the law's corner, so each piece is the face of its own
//! edge. At the cut vertex one ball, the corner ball, belongs to both pieces: its centre is on
//! both cones' axes and both cones touch it, each along its own circle (a parallel of the
//! cone), and both circles pass through the ball's feet on the two planes, the rails' shared
//! ends. Where the law's slope changes the circles differ, and how they lie decides the
//! corner, as the pin's `classify` does: along the edge, the middle of the circle after lies
//!
//! - within the resolution of the one before: the two are one place, so the pieces meet on one
//!   circle (`Matching`), one edge between them that records how far it stands off each;
//! - ahead of it: the law dips (each cone's circle leans toward its larger balls, away from
//!   the corner), the pieces end apart on their circles, and the corner ball's sphere fills
//!   the zone between them, a face of its own (`Dip`; the pin's `sphere_zone`, here the
//!   sphere itself, trimmed by the two arcs);
//! - behind it: the law peaks, the pieces run past each other and each ends on their
//!   crossing (`Peak`), one curve from foot to foot. Two cones touching one sphere meet in two
//!   plane conics (`scx_ssi::analytic`, the inscribed sphere's pair), and the crossing is the
//!   one whose arc between the feet lies nearer the edge.
//!
//! Each circle is the parallel of its cone through the feet, its arc the one between the
//! feet that faces the edge. G1 at a dip (the zone touches both cones along their circles),
//! G0 at a peak: the shape the law's corner gives.
//!
//! A curved law, or one on curved supports, makes each piece the net of its touch circles
//! (row `PF1092`). Its circle at the corner is its run's section there
//! ([`scx_surface::blend::Blend::section_circle`] at the vertex's station), the corner ball the
//! station's ball, and the corner is classified the same way before any face is made
//! ([`net_kind`]). A dip ends each net on its circle, the end row its net was traced to, and
//! the zone is the corner ball's sphere as for cones (the pin's `build_law_corners` on its
//! skins' end sections). A peak on a net ends each piece on the nets' crossing (row
//! `PF1177`, the pin's general intersection of its two skins and `curve_between`): both nets
//! are read past the vertex, a middle point of the crossing is found by Newton's steps
//! between their tangent planes, and the crossing is marched from it out to each foot (the
//! two nets touch their supports at the feet, so neither a certified trace nor a march from a
//! foot closes there). The marched crossing is sampled (`Owed::RibTangentEnd`).
//!
//! Not the pin's: the pin finds the corners from its skins' C0 knots (`touch_circle`'s
//! `fillet_curve_corners`, `find_law_corner_pieces`) after skinning the whole round and
//! splits its faces there; here each piece is its own edge's face from the start, so the
//! corner is the vertex between them. The zone is the corner ball's sphere, not a rational
//! patch kept beside it, and the crossing of two cones is the closed-form conic, not a
//! general march (a net's is marched, as the pin's).
//!
//! One call per law-corner vertex; nothing loops beyond the two faces and the conics found.

// `!(x <= reach)` refuses a NaN too
#![allow(clippy::neg_cmp_op_on_partial_ord)]

use std::collections::BTreeSet;
use std::sync::Arc;

use scx_brep::{Brep, EdgeId, EdgeShape, VertexId};
use scx_curve::{Curve, Curve2, CurveError, Meeting};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed, Recorded};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length, Resolution};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_ssi::SsiError;
use scx_ssi::analytic::{self, Intersection};
use scx_surface::{Closed, Sphere, Surface, SurfaceError, pcurve_of};

use crate::corner::{At, CornerError, CornerFace, SidesFrom, arc, rib_on, short_arc};
use crate::flat::Halt;
use crate::plan::Plan;
use crate::rib_march::Miss;
use crate::trace::Run;
use crate::turn::face_box;
use crate::{BlendFace, FaceEnd, Rib};

/// How a law corner's two touch circles lie (the pin's `LawCornerKind`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Kind {
    /// One circle, within the tolerance.
    Matching,
    /// The circle after lies ahead of the one before: the corner ball's zone between them.
    Dip,
    /// The circle after lies behind: the pieces cross.
    Peak,
}

/// One piece's end at the corner: its face end, its touch circle's arc between the feet, and
/// the corner ball it reads.
struct Side {
    at: At,
    arc: (Curve, Extent1d),
    ball: (Point3, f64),
    /// The direction its rails leave the vertex in, into the piece: the mean of their unit
    /// tangents at their ends there.
    into: Vec3,
}

/// The face ends at `v` a law corner ends: each piece's end the geometry left to the corner
/// ([`FaceEnd::Corner`]), or a constant piece's join ([`FaceEnd::Join`]); `None` unless
/// there are two and at least one is a corner end of a round of varying radius.
pub(crate) fn ends(all: &[Vec<BlendFace>], v: VertexId) -> Option<[At; 2]> {
    let mut out = Vec::with_capacity(2);
    let mut cone = false;
    for (c, faces) in all.iter().enumerate() {
        for (r, f) in faces.iter().enumerate() {
            for (k, end) in f.ends.iter().enumerate() {
                match end {
                    // a cone's, or a net's (row `PF1092`): the geometry leaves a net's end to
                    // the corner only at a law corner it classified ([`net_kind`])
                    FaceEnd::Corner { vertex } if *vertex == v => {
                        cone |= matches!(f.surface, Surface::Cone(_) | Surface::Procedural(_));
                        out.push((c, r, k));
                    }
                    FaceEnd::Join { vertex, .. } if *vertex == v => out.push((c, r, k)),
                    _ => {}
                }
            }
        }
    }
    match out.as_slice() {
        [a, b] if cone => Some([*a, *b]),
        _ => None,
    }
}

/// Solves the law corner at `v` between the face ends `[a, b]` ([`ends`]): each ends on its
/// touch circle, the zone between them a corner face at a dip, on their crossing at a peak.
///
/// # Errors
///
/// [`CornerError::Faces`] for an end that is no face's; [`CornerError::NotCylinder`] for a
/// piece that is not a cone, a cylinder or a net whose run reads its touch circle at `v`
/// ([`touch`]); [`CornerError::Apart`] where the pieces' feet or
/// corner balls stand apart by more than `reach`; [`CornerError::Shape`] where a circle's arc
/// does not face the edge, or a peak's pieces have no crossing between the feet;
/// [`CornerError::LawCornerPastEnd`] where that curve runs past a piece's other end;
/// [`CornerError::Pcurve`] for a rib off its surface.
#[allow(clippy::too_many_arguments)]
pub(crate) fn solve(
    body: &Brep,
    plan: &Plan,
    all: &mut [Vec<BlendFace>],
    v: VertexId,
    [a, b]: [At; 2],
    reach: f64,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Option<CornerFace>, CornerError> {
    let vertex = body.vertex(v).ok_or(CornerError::Faces)?.point();
    let fa = face(all, a)?;
    // the feet: face a's rails' ends at the vertex, by support
    let [r0, r1] = &fa.rails;
    let feet = [r0, r1].map(|r| r.end_point(a.2));
    let supports = [r0.face, r1.face];
    let one = side(body, plan, all, a, feet, (v, vertex), reach)?;
    // face b's rails end at the same feet: each on the same support, or, where one support
    // changes at the vertex (a chain's next edge, its wall running on smoothly in another
    // face; row `PF6400`), the rail left over at the foot left over
    let [q0, q1] = &face(all, b)?.rails;
    let [s0, s1] = supports;
    let theirs = if q0.face == s0 || q1.face == s1 {
        [q0, q1]
    } else if q0.face == s1 || q1.face == s0 {
        [q1, q0]
    } else {
        return Err(CornerError::Faces);
    };
    for (rail, foot) in theirs.into_iter().zip(feet) {
        let gap = (rail.end_point(b.2) - foot).length();
        if !(gap <= reach) {
            return Err(CornerError::Apart { gap });
        }
    }
    let two = side(body, plan, all, b, feet, (v, vertex), reach)?;
    let gap = (one.ball.0 - two.ball.0).length() + (one.ball.1 - two.ball.1).abs();
    if !(gap <= reach) {
        return Err(CornerError::Apart { gap });
    }
    // along the edge at the vertex, from the piece before into the piece after: the rails'
    // tangents there, not their far ends (the two pieces of an edge closed on itself, cut at
    // its law's corner, end at one far vertex)
    let along = (two.into - one.into)
        .normalized()
        .ok_or(CornerError::Shape)?
        .as_vec();
    let mid = |s: &Side| s.arc.0.point(s.arc.1.mid());
    let kind = classify(mid(&two) - mid(&one), along, res.zone().mm());
    match kind {
        Kind::Matching => {
            let ribs = on_one(all, [&one, &two], res, budget, stop)?;
            end_on(all, [a, b], v, ribs)?;
            Ok(None)
        }
        Kind::Dip => {
            for s in [&one, &two] {
                within_end(body, face(all, s.at)?, v, mid(s), res, budget, stop)?;
            }
            let (centre, radius) = one.ball;
            // the seam opposite the arcs, the poles along the edge, far from them
            let frame = Frame::new(centre, along, centre - mid(&one)).ok_or(CornerError::Shape)?;
            let sphere = Surface::Sphere(
                Sphere::new(frame, Length::from_mm(radius), Sense::Forward)
                    .map_err(|_| CornerError::Shape)?,
            );
            let mut ribs = Vec::with_capacity(2);
            for (slot, s) in [&one, &two].into_iter().enumerate() {
                let (curve, over) = &s.arc;
                ribs.push((
                    slot,
                    pcurve_of(curve, &sphere, *over, res).map_err(CornerError::Pcurve)?,
                ));
                rounded(all, s.at, v, slot, curve, *over, res, budget, stop)?;
            }
            Ok(Some(CornerFace {
                vertex: v,
                surface: sphere,
                ribs,
                like: a,
                sides: SidesFrom::Rib,
                contacts: Vec::new(),
                seams: Vec::new(),
                pole: false,
            }))
        }
        Kind::Peak => {
            let (fa, fb) = (face(all, a)?, face(all, b)?);
            if [fa, fb]
                .iter()
                .all(|f| !matches!(f.surface, Surface::Procedural(_)))
            {
                let (curve, over) = crossing(all, [a, b], feet, vertex, reach, res)?;
                for at in [a, b] {
                    within_end(
                        body,
                        face(all, at)?,
                        v,
                        curve.point(over.mid()),
                        res,
                        budget,
                        stop,
                    )?;
                }
                for at in [a, b] {
                    rounded(all, at, v, 0, &curve, over, res, budget, stop)?;
                }
                return Ok(None);
            }
            // Two pieces that hardly part may both hold one circle within the tolerance, and
            // then cross at too small an angle to march (row `PF6400`). The circles' middles
            // say only whether that is worth asking: both pieces touch the ball along their
            // circles, so they part from it as `gap^2 / r`, by a factor the supports' bends
            // set, which is not bounded here. What decides is the whole arc on each piece, in
            // closed form or by the fit's proved distance ([`on_one`]); where either does not
            // hold it the crossing is marched. The arc is then on both, but where along the
            // edge they cross, how often, and which of the two lies outside between the
            // circles is not settled, so the edge is owed that proof as the marched crossing is
            let gap = (mid(&two) - mid(&one)).length();
            if gap * gap <= res.approx().mm() * one.ball.1 {
                match on_one(all, [&one, &two], res, budget, stop) {
                    Ok(mut ribs) => {
                        let off = ribs
                            .iter()
                            .filter_map(|r| r.stands)
                            .fold(0.0, |m: f64, s| m.max(s.mm()));
                        let owed = Arc::new(Recorded {
                            acc: Accuracy::new(Length::from_mm(off)).ok_or(CornerError::Shape)?,
                            basis: Basis::Sampled {
                                owed: Owed::RibTangentEnd,
                            },
                        });
                        for rib in &mut ribs {
                            rib.sampled = Some(Arc::clone(&owed));
                        }
                        end_on(all, [a, b], v, ribs)?;
                        return Ok(None);
                    }
                    // not proved on both pieces: that says nothing of where they cross, so the
                    // crossing is marched
                    Err(CornerError::Pcurve(_)) => {}
                    Err(e) => return Err(e),
                }
            }
            // a net's (row `PF1177`): marched, sampled as the pin's
            let seed = mid(&one) + (mid(&two) - mid(&one)) * 0.5;
            let x = net_crossing([fa, fb], feet, seed, reach, res, budget, stop)
                .map_err(|e| unmarched(body, plan, v, res, e, budget, stop))?;
            for f in [fa, fb] {
                within_end(body, f, v, x.curve.point(x.over.mid()), res, budget, stop)?;
            }
            let acc = Accuracy::new(Length::from_mm(x.gap)).unwrap_or(Accuracy::ZERO);
            let sampled = Arc::new(Recorded {
                acc,
                basis: Basis::Sampled {
                    owed: x.owed.unwrap_or(Owed::RibTangentEnd),
                },
            });
            for (at, on_blend) in [a, b].into_iter().zip(x.on) {
                let f = crate::corner::face_at(all, at)?;
                if let Some(end) = f.ends.get_mut(at.2) {
                    *end = FaceEnd::Rounded {
                        vertex: v,
                        slot: 0,
                        rib: Rib {
                            grown: None,
                            curve: x.curve.clone(),
                            over: x.over,
                            on_blend,
                            on_face: None,
                            sampled: Some(Arc::clone(&sampled)),
                            stands: None,
                            standoff: None,
                            corner: None,
                        },
                    };
                }
            }
            Ok(None)
        }
    }
}

/// The pin's `classify` of one corner: how far the circle after's middle lies ahead of the
/// one before's (`gap`) along the edge (`along`), against `tol`, the resolution: a zone or a
/// crossing narrower than it is no face and no edge of its own.
pub(crate) fn classify(gap: Vec3, along: Vec3, tol: f64) -> Kind {
    let ahead = gap.dot(along);
    if ahead > tol {
        Kind::Dip
    } else if ahead < -tol {
        Kind::Peak
    } else {
        Kind::Matching
    }
}

/// A net piece's touch circle at a law corner (row `PF1092`): its run's section at the
/// vertex's station.
struct Touch {
    centre: Point3,
    /// The circle's plane's normal (either way).
    axis: Vec3,
    radius: f64,
    /// The middle of the arc between the feet that faces the edge.
    mid: Point3,
    /// The station's ball, the corner ball.
    ball: (Point3, f64),
    /// The spine's direction at the vertex, running toward it.
    toward: Vec3,
}

/// The touch circle at `v` of the run of edge `e` ending there ([`Touch`]); `None` where the
/// run, the edge or the station at the vertex is not there.
fn touch(body: &Brep, plan: &Plan, e: EdgeId, v: VertexId) -> Option<Touch> {
    let (run, _) = plan.chains().iter().find_map(|c| c.run_ending(e, v))?;
    touch_of(body, run, e, v)
}

/// [`touch`] of the run found.
fn touch_of(body: &Brep, run: &Run, e: EdgeId, v: VertexId) -> Option<Touch> {
    let edge = body.edge(e)?;
    let EdgeShape::Curve { interval, .. } = edge.shape() else {
        return None;
    };
    let start = edge.start().id() == v;
    let (t, side) = if start {
        (interval.min(), Approach::Above)
    } else {
        (interval.max(), Approach::Below)
    };
    let blend = run.blend();
    let [s0, s1] = blend.supports();
    let st = blend
        .station_from(t, [s0.rail().point(t), s1.rail().point(t)])
        .ok()?;
    let (centre, radius) = blend.section_circle(&st, side).ok()?;
    let [f0, f1] = st.feet();
    let axis = (f0 - centre).cross(f1 - centre).normalized()?.as_vec();
    let chord = f0 + (f1 - f0) * 0.5;
    let mid = centre + (chord - centre).normalized()?.as_vec() * radius;
    let d = blend.spine().jet::<1>(t, side).d[0].normalized()?.as_vec();
    Some(Touch {
        centre,
        axis,
        radius,
        mid,
        ball: (st.centre(), st.radius()),
        toward: if start { -d } else { d },
    })
}

/// [`classify`] on the two pieces' touch circles.
fn kind_of(one: &Touch, two: &Touch, res: Resolution) -> Kind {
    classify(two.mid - one.mid, one.toward, res.zone().mm())
}

/// How the law corner at the plain join `v` lies where its pieces are nets (row `PF1092`):
/// the pin's [`classify`] on the two runs' touch circles there ([`touch`]), read before any
/// face is made. `None` where `v` does not join two blended edges or a circle is not read.
pub(crate) fn net_kind(body: &Brep, plan: &Plan, v: VertexId, res: Resolution) -> Option<Kind> {
    let &[a, b] = plan.corner(v)?.blended() else {
        return None;
    };
    let (one, two) = (touch(body, plan, a, v)?, touch(body, plan, b, v)?);
    Some(kind_of(&one, &two, res))
}

fn face(all: &[Vec<BlendFace>], at: At) -> Result<&BlendFace, CornerError> {
    all.get(at.0)
        .and_then(|f| f.get(at.1))
        .ok_or(CornerError::Faces)
}

/// That the curve the piece `f` ends on at the law corner `v` stays on the piece's side of the
/// flat face at its edge's other end, read at the curve's middle `mid` alone. The curve bows along
/// the edge by the law's slope times the radius; where that face is square to the edge the middle
/// is the farthest, and past the face the curve crosses the round's own end there, so the round's
/// face would cross itself (row `PF8951`). A middle past the face refuses at any end; one short of
/// a slanted face does not show that the whole curve is. A spline face proved flat is read as its
/// plane (row `PF13656`).
#[allow(clippy::too_many_arguments)]
fn within_end(
    body: &Brep,
    f: &BlendFace,
    v: VertexId,
    mid: Point3,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), CornerError> {
    let Some(edge) = body.edge(f.lead()) else {
        return Err(CornerError::Faces);
    };
    let (a, b) = (edge.start(), edge.end());
    let far = match (a.id() == v, b.id() == v) {
        (true, false) => b,
        (false, true) => a,
        _ => return Ok(()),
    };
    let ends: Vec<_> = crate::past_opening::faces_at(body, far.id())
        .into_iter()
        .filter(|&g| f.rails.iter().all(|r| r.face != g))
        .collect();
    let [end] = ends[..] else {
        return Ok(());
    };
    let plane = crate::flat::proved_plane(body, end, res.zone_accuracy(), budget, stop).map_err(
        |h| match h {
            Halt::Exhausted(x) => CornerError::Exhausted(x),
            Halt::Stopped => CornerError::Stopped,
        },
    )?;
    let Some(plane) = plane else {
        return Ok(());
    };
    // either way: turned out of the edge below
    let out = plane.frame().z().as_vec();
    // the end face may face the round (a wall it runs into): out of the edge, not of the part
    let Some(vertex) = body.vertex(v).map(scx_brep::Vertex::point) else {
        return Err(CornerError::Faces);
    };
    let side = if (vertex - far.point()).dot(out) > 0.0 {
        -1.0
    } else {
        1.0
    };
    let past = (mid - far.point()).dot(out) * side;
    if past > res.approx().mm() {
        return Err(CornerError::LawCornerPastEnd {
            edge: f.lead(),
            past,
        });
    }
    Ok(())
}

/// `cause`, or for a crossing of two nets at the law corner `v` that was not marched, that one of
/// the pieces has nothing left at its middle, where its two ends show it (row `PF13656`): the
/// crossing then lies past the piece's other end, where its net does not reach. It only names the
/// refusal: each end's middle is read on the touch circles alone ([`middles`]), exact for a linear
/// law between planes and near it elsewhere. A budget that ends in the reading, or a stop set
/// there, is the answer in place of `cause`.
fn unmarched(
    body: &Brep,
    plan: &Plan,
    v: VertexId,
    res: Resolution,
    cause: CornerError,
    budget: &mut Budget,
    stop: &Stop,
) -> CornerError {
    if !matches!(cause, CornerError::Trace(_)) {
        return cause;
    }
    match used_up(body, plan, v, res, &mut |n| pay(n, budget, stop)) {
        Ok(Some(named)) | Err(named) => named,
        Ok(None) => cause,
    }
}

/// The refusal of a piece at the law corner `v` whose two ends' middles ([`middles`]) show nothing
/// left between them, if there is one.
fn used_up(
    body: &Brep,
    plan: &Plan,
    v: VertexId,
    res: Resolution,
    paid: &mut impl FnMut(usize) -> Result<(), CornerError>,
) -> Result<Option<CornerError>, CornerError> {
    let Some(here) = middles(body, plan, v, res, paid)? else {
        return Ok(None);
    };
    for (e, m) in here {
        let Some((near, far)) = ends_from(body, e, v) else {
            continue;
        };
        let Some(there) = middles(body, plan, far.0, res, paid)? else {
            continue;
        };
        let along = far.1 - near;
        if (there.into_iter()).any(|(o, w)| o == e && !((w - m).dot(along) > 0.0)) {
            return Ok(Some(CornerError::LawCornersCross {
                edge: e,
                from: near,
                to: far.1,
            }));
        }
    }
    Ok(None)
}

/// The stop polled, then `n` units paid.
fn pay(n: usize, budget: &mut Budget, stop: &Stop) -> Result<(), CornerError> {
    if stop.is_set() {
        return Err(CornerError::Stopped);
    }
    budget.charge(n as u64).map_err(CornerError::Exhausted)
}

/// Each piece's edge at the law corner `v`, in the order the corner's edges were asked, and where
/// the middle of its end there lies: its touch circle's middle, or at a peak the place where the
/// two pieces' tangents there meet. `None` where `v` is no law corner. Each corner, chain and run
/// looked at on the way is `paid` for first ([`pay`]).
fn middles(
    body: &Brep,
    plan: &Plan,
    v: VertexId,
    res: Resolution,
    paid: &mut impl FnMut(usize) -> Result<(), CornerError>,
) -> Result<Option<[(EdgeId, Point3); 2]>, CornerError> {
    let mut corner = None;
    for c in plan.corners() {
        paid(1)?;
        if c.vertex() == v {
            corner = Some(c);
            break;
        }
    }
    let Some(&[a, b]) = corner.map(crate::Corner::blended) else {
        return Ok(None);
    };
    let mut touched = |e: EdgeId| -> Result<Option<Touch>, CornerError> {
        for c in plan.chains() {
            paid(1)?;
            if let Some((run, _)) = c.run_ending_paid(e, v, &mut *paid)? {
                paid(1)?;
                return Ok(touch_of(body, run, e, v));
            }
        }
        Ok(None)
    };
    let Some(one) = touched(a)? else {
        return Ok(None);
    };
    let Some(two) = touched(b)? else {
        return Ok(None);
    };
    if kind_of(&one, &two, res) != Kind::Peak {
        return Ok(Some([(a, one.mid), (b, two.mid)]));
    }
    // the tangent lines at the two middles of the ball's circle through them
    let (centre, r) = one.ball;
    let (p, q) = (
        (one.mid - centre) * (1.0 / r),
        (two.mid - centre) * (1.0 / r),
    );
    let x = centre + (p + q) * (r / (1.0 + p.dot(q)));
    Ok(Some([(a, x), (b, x)]))
}

/// The edge `e` from its end `v`: that end's place, then the other end and its place.
fn ends_from(body: &Brep, e: EdgeId, v: VertexId) -> Option<(Point3, (VertexId, Point3))> {
    let edge = body.edge(e)?;
    let (a, b) = (edge.start(), edge.end());
    let (near, far) = if a.id() == v { (a, b) } else { (b, a) };
    Some((near.point(), (far.id(), far.point())))
}

/// The first face with nothing left at its middle beside a law corner: one of its ends is the rib
/// of a law corner in `corners`, and that rib
/// runs past the rib at its other end (row `PF13656`, [`passes`]). Both ribs run from one rail
/// to the other and lie on the face's surface, in order along both rails, so apart they bound the
/// face, and where one passes the other the face's loop would cross itself.
///
/// The ribs of a short piece meet though its rails are long enough: each leans along the edge by
/// about the law's slope times the radius, one way at a dip and less at a peak, so between a peak
/// and a dip the two lean over each other. Ribs that end together (rails that close
/// to a point) do not pass each other by that. A kind of curve the search does not take leaves the
/// face to the body's own checks, as before this test, and the answer owes the reading.
///
/// # Errors
///
/// [`CornerError::LawCornersCross`] with the law corner's vertex; [`CornerError::Exhausted`] and
/// [`CornerError::Stopped`] from the walk or the search.
// perf: PF13656, two ribs compared for each face beside a law corner that has a rib at its other
// end too; a blend with no law corner pays nothing
pub(crate) fn lapped(
    body: &Brep,
    all: &[Vec<BlendFace>],
    corners: &BTreeSet<VertexId>,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
    rests: &mut Vec<Owed>,
) -> Result<(), (VertexId, CornerError)> {
    let Some(&first) = corners.first() else {
        return Ok(());
    };
    for f in all.iter().flatten() {
        if stop.is_set() {
            return Err((first, CornerError::Stopped));
        }
        budget
            .charge(1)
            .map_err(|x| (first, CornerError::Exhausted(x)))?;
        let [one, two] = &f.ends;
        // a law corner's end, and what the face ends on the other way
        let (v, k, rib, other) = match (one, two) {
            (FaceEnd::Rounded { vertex, rib, .. }, other) if corners.contains(vertex) => {
                (*vertex, 0, rib, other)
            }
            (other, FaceEnd::Rounded { vertex, rib, .. }) if corners.contains(vertex) => {
                (*vertex, 1, rib, other)
            }
            _ => continue,
        };
        // the ribs listed below
        pay(other.rib_count(), budget, stop).map_err(|e| (v, e))?;
        let far = match other {
            FaceEnd::Join { rib, .. } => vec![rib],
            _ => other.last_ribs(),
        };
        let [r0, r1] = &f.rails;
        let into = leaving(r0, k) + leaving(r1, k);
        for r in far {
            if passes(rib, r, into, res, rests, budget, stop).map_err(|e| (v, e))? {
                return Err((v, crossed(body, f, v)));
            }
        }
    }
    Ok(())
}

/// How near two ribs may come, as a share of the resolution, and still be told apart from two that
/// meet ([`passes`]): past the gap a fitted rib keeps from the other where they do meet (4e-9 mm
/// seen).
const TOLD_APART: f64 = 1e-3;

/// Whether rib `b`, at the other end of `a`'s face, meets `a` or lies before it somewhere: `into`
/// runs from `a` into the face. Where the two come within half the resolution of each other is
/// searched for ([`Curve::meetings`]). Between one such place and the next they are further apart,
/// on one side all the way, so the side is read at the middle. Two crossings nearer each other than
/// that are one place, given where the ribs meet, so at a place itself the ribs pass unless `b` lies
/// past `a` by [`TOLD_APART`]. A point at an end of `a` is the rail's, where the ribs are in order
/// or end together, and is not read. Ribs that only come near each other leave the face whole.
///
/// What a `false` rests on without a proof it owes in `rests`: along a stretch, one that runs to a
/// rail too, the side is read at the stretch's middle alone ([`Owed::MeetingOverlapSampled`]); and a
/// search not proved to give every meeting ([`scx_curve::Meetings::proved`]), or one that does not
/// take the curves, may leave out a place where they pass ([`Owed::SplitMeetingsUnproved`]).
fn passes(
    a: &Rib,
    b: &Rib,
    into: Vec3,
    res: Resolution,
    rests: &mut Vec<Owed>,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, CornerError> {
    // in order as far as it was read, without a proof
    let unproved = |rests: &mut Vec<Owed>| {
        owe(rests, Owed::SplitMeetingsUnproved);
        Ok(false)
    };
    let met = match (a.curve).meetings(a.over, &b.curve, b.over, res.approx().mm(), budget, stop) {
        Ok(met) => met,
        Err(CurveError::Exhausted(x)) => return Err(CornerError::Exhausted(x)),
        Err(CurveError::Stopped) => return Err(CornerError::Stopped),
        Err(_) => return unproved(rests),
    };
    let Some(into) = into.normalized().map(scx_num::math::UnitVec3::as_vec) else {
        // no side to read at a meeting
        return if met.proved && met.meets.is_empty() {
            Ok(false)
        } else {
            unproved(rests)
        };
    };
    let apart = res.zone().mm() * TOLD_APART;
    // the meetings' stretches on `a`, in its order
    let mut sampled = false;
    let mut last: Option<f64> = None;
    for m in &met.meets {
        let [from, to] = match m {
            Meeting::Point { t: [t, _], .. } => [*t, *t],
            Meeting::Overlap { over: [o, _], .. } => [o.min(), o.max()],
        };
        let between = last.map(|l| l + (from - l) * 0.5);
        last = Some(to);
        // a point at an end of `a` lies on the rail, where the ribs are in order
        let inside = from > a.over.min() && to < a.over.max();
        let own = (inside || to > from).then_some(from + (to - from) * 0.5);
        sampled |= to > from;
        for (t, least) in [(between, 0.0), (own, apart)] {
            let Some(t) = t else { continue };
            if stop.is_set() {
                return Err(CornerError::Stopped);
            }
            budget.charge(1).map_err(CornerError::Exhausted)?;
            let p = a.curve.point(t);
            let inv = match b.curve.invert_within(p, Some(&b.over), budget, stop) {
                Ok(inv) => inv,
                Err(CurveError::Exhausted(x)) => return Err(CornerError::Exhausted(x)),
                Err(CurveError::Stopped) => return Err(CornerError::Stopped),
                // a curve the meetings' search does not take either
                Err(_) => return unproved(rests),
            };
            if (b.curve.point(inv.foot().at) - p).dot(into) <= least {
                return Ok(true);
            }
        }
    }
    if sampled {
        owe(rests, Owed::MeetingOverlapSampled);
    }
    if met.proved {
        Ok(false)
    } else {
        unproved(rests)
    }
}

/// Adds `owed` to `rests` once.
fn owe(rests: &mut Vec<Owed>, owed: Owed) {
    if !rests.contains(&owed) {
        rests.push(owed);
    }
}

/// The refusal of the face `f` whose ends pass each other, the law's corner at `v` one of them.
fn crossed(body: &Brep, f: &BlendFace, v: VertexId) -> CornerError {
    let edge = f.at_vertex(body, v);
    ends_from(body, edge, v).map_or(CornerError::Faces, |(from, (_, to))| {
        CornerError::LawCornersCross { edge, from, to }
    })
}

/// `rail`'s unit tangent at its face's end `k` ([`crate::FaceRail::end_point`]), pointing
/// into the rail; zero where the rail stands still there.
fn leaving(rail: &crate::FaceRail, k: usize) -> Vec3 {
    let (lo, hi) = (rail.over.min(), rail.over.max());
    let (t, side, sign) = if k == 0 {
        (lo, Approach::Above, 1.0)
    } else {
        (hi, Approach::Below, -1.0)
    };
    let d = rail.curve.jet::<1>(t, side).d[0] * sign;
    d.normalized()
        .map_or(Vec3::new(0.0, 0.0, 0.0), scx_num::math::UnitVec3::as_vec)
}

/// The piece at `at`: its touch circle through `feet` (the cone's parallel there, or a net's
/// section at the vertex, [`touch`]), the arc of it between them that faces the edge (toward
/// `vertex`), and the corner ball it touches.
fn side(
    body: &Brep,
    plan: &Plan,
    all: &[Vec<BlendFace>],
    at: At,
    [p, q]: [Point3; 2],
    (v, vertex): (VertexId, Point3),
    reach: f64,
) -> Result<Side, CornerError> {
    let f = face(all, at)?;
    let (centre, z, rho, ball) = match &f.surface {
        Surface::Cone(_) | Surface::Cylinder(_) => {
            let (frame, sense, slope) = match &f.surface {
                Surface::Cone(c) => (*c.frame(), c.sense(), c.slope()),
                Surface::Cylinder(c) => (*c.frame(), c.sense(), 0.0),
                _ => return Err(CornerError::NotCylinder { edge: f.lead() }),
            };
            let z = frame.z().as_vec() * sense.sign();
            let o = frame.origin();
            // `p`'s height and its radial part: the radius grows by `slope` per unit of
            // height, so the normal there is `e - slope z` and meets the axis `rho` along it
            let h = (p - o).dot(z);
            let centre = o + z * h;
            let rho = (p - centre).length();
            let off = ((q - o).dot(z) - h)
                .abs()
                .max(((q - centre).length() - rho).abs());
            if !(off <= reach) {
                return Err(CornerError::Apart { gap: off });
            }
            let ball = (
                o + z * (h + rho * slope),
                rho * (1.0 + slope * slope).sqrt(),
            );
            (centre, z, rho, ball)
        }
        _ => {
            let t = touch(body, plan, f.at_vertex(body, v), v)
                .ok_or_else(|| CornerError::NotCylinder { edge: f.lead() })?;
            // the face's rails end on the run's feet there
            let off = [p, q]
                .iter()
                .map(|x| ((*x - t.centre).length() - t.radius).abs())
                .fold(0.0, f64::max);
            if !(off <= reach) {
                return Err(CornerError::Apart { gap: off });
            }
            (t.centre, t.axis, t.radius, t.ball)
        }
    };
    let (curve, over) = arc(centre, z, rho, p, q)?;
    // the round's arc faces the edge, whichever way the edge bends
    let chord = p + (q - p) * 0.5;
    if !((curve.point(over.mid()) - chord).dot(vertex - chord) > 0.0) {
        return Err(CornerError::Shape);
    }
    let into = {
        let [r0, r1] = &f.rails;
        leaving(r0, at.2) + leaving(r1, at.2)
    };
    Ok(Side {
        at,
        arc: (curve, over),
        ball,
        into,
    })
}

/// Ends face end `at` on `curve` over `over` at `slot`, the rib shared with every face that
/// names the slot: its pcurve in closed form on a cone or a cylinder, fitted and certified on
/// a net ([`crate::turn::rib_on_net`]).
#[allow(clippy::too_many_arguments)]
fn rounded(
    all: &mut [Vec<BlendFace>],
    at: At,
    v: VertexId,
    slot: usize,
    curve: &Curve,
    over: Extent1d,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), CornerError> {
    let rib = rib_of(face(all, at)?, curve, over, res, budget, stop)?;
    set(all, at, v, slot, rib)
}

/// The rib of `curve` over `over` on piece `f`: in closed form on a cone or a cylinder,
/// fitted on a net, its proved distance with it ([`crate::turn::rib_on_net`]).
fn rib_of(
    f: &BlendFace,
    curve: &Curve,
    over: Extent1d,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Rib, CornerError> {
    if matches!(f.surface, Surface::Procedural(_)) {
        crate::turn::rib_on_net(f, curve, over, res, budget, stop)
    } else {
        rib_on(f, curve, over, res)
    }
}

/// Ends face end `at` on `rib` at `slot`.
fn set(
    all: &mut [Vec<BlendFace>],
    at: At,
    v: VertexId,
    slot: usize,
    rib: Rib,
) -> Result<(), CornerError> {
    let f = crate::corner::face_at(all, at)?;
    if let Some(end) = f.ends.get_mut(at.2) {
        *end = FaceEnd::Rounded {
            vertex: v,
            slot,
            rib,
        };
    }
    Ok(())
}

/// One touch circle's arc as the rib of both pieces: a cone's or a cylinder's where one of
/// them is one, on which it is exact, else the first's. Each rib holds the whole arc on its
/// own piece: in closed form on a cone or a cylinder, within its own proved distance on a net
/// ([`Rib::stands`], none where the net's row is the circle itself).
///
/// # Errors
///
/// [`CornerError::Pcurve`] where a piece does not hold the arc within the tolerance.
fn on_one(
    all: &[Vec<BlendFace>],
    [one, two]: [&Side; 2],
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<[Rib; 2], CornerError> {
    let (fa, fb) = (face(all, one.at)?, face(all, two.at)?);
    let net = |f: &BlendFace| matches!(f.surface, Surface::Procedural(_));
    let (curve, over) = if net(fa) && !net(fb) {
        &two.arc
    } else {
        &one.arc
    };
    Ok([
        rib_of(fa, curve, *over, res, budget, stop)?,
        rib_of(fb, curve, *over, res, budget, stop)?,
    ])
}

/// Ends the two face ends on their `ribs` of one curve, shared at slot 0.
fn end_on(
    all: &mut [Vec<BlendFace>],
    ends: [At; 2],
    v: VertexId,
    ribs: [Rib; 2],
) -> Result<(), CornerError> {
    for (at, rib) in ends.into_iter().zip(ribs) {
        set(all, at, v, 0, rib)?;
    }
    Ok(())
}

/// The two pieces' crossing at a peak: of the conics where their surfaces meet (over boxes
/// about their rails), the one through both feet, its arc between them nearer `vertex`.
fn crossing(
    all: &[Vec<BlendFace>],
    [a, b]: [At; 2],
    [p, q]: [Point3; 2],
    vertex: Point3,
    reach: f64,
    res: Resolution,
) -> Result<(Curve, Extent1d), CornerError> {
    let (fa, fb) = (face(all, a)?, face(all, b)?);
    let (Some(ba), Some(bb)) = (face_box(fa), face_box(fb)) else {
        return Err(CornerError::Shape);
    };
    let Closed::Solved(Intersection::Pieces { curves, .. }) =
        analytic::intersect(&fa.surface, &ba, &fb.surface, &bb, [Accuracy::ZERO; 2], res)
    else {
        return Err(CornerError::Shape);
    };
    let mut best: Option<(f64, Curve, Extent1d)> = None;
    for piece in curves {
        let curve = piece.curve;
        let mut ts = [0.0; 2];
        let mut on = true;
        for (t, x) in ts.iter_mut().zip([p, q]) {
            match curve.invert(x, None) {
                Ok(inv) if inv.foot().distance <= reach => *t = inv.foot().at,
                _ => on = false,
            }
        }
        if !on {
            continue;
        }
        let [t0, t1] = ts;
        let overs: Vec<Extent1d> = if curve.domain().period().is_some() {
            // both ways round: the short arc and the rest of the turn
            short_arc(t0, t1)
                .into_iter()
                .flat_map(|s| {
                    let rest = Extent1d::new(s.max(), s.min() + core::f64::consts::TAU);
                    [Some(s), rest]
                })
                .flatten()
                .collect()
        } else {
            Extent1d::new(t0.min(t1), t0.max(t1))
                .filter(|o| o.length() > 0.0)
                .into_iter()
                .collect()
        };
        for over in overs {
            let d = (curve.point(over.mid()) - vertex).length();
            if best.as_ref().is_none_or(|(e, ..)| d < *e) {
                best = Some((d, curve.clone(), over));
            }
        }
    }
    best.map(|(_, c, o)| (c, o)).ok_or(CornerError::Shape)
}

/// The most alternating feet the crossing's middle point takes ([`net_crossing`]).
const SEED_STEPS: usize = 32;

/// A peak's crossing where either piece is a net: the curve in space and its pcurves on
/// the two pieces' surfaces (each face's own parameters), and the march's sampled gap.
struct Crossing {
    curve: Curve,
    over: Extent1d,
    on: [Curve2; 2],
    gap: f64,
    /// [`Owed::ScxRetry`] where either half's march closed after a step failed (RD53).
    owed: Option<Owed>,
}

/// The two pieces' crossing at a peak where either is a net (row `PF1177`; the pin's
/// `global_surface_intersect` of its two skins, then `curve_between` the rails' points).
/// Both surfaces touch each support along their rails, so at both feet they are tangent to
/// each other: no certified intersection closes there (the general intersector cannot tell
/// the feet from a branch point), and the march closes on one tangent end only. The crossing
/// is therefore marched in two halves, each from a point where the surfaces cross between
/// the feet (`seed`, put on both by alternating feet) out to one foot, closing on it as a
/// tangent end ([`crate::rib_march::between`], row `BL7s`), and the halves joined there. Each
/// surface is read continued a little past its rims and ends ([`crate::turn::beyond`]), as
/// the turn mitre reads it. The rib is sampled (the caller records it,
/// [`Owed::RibTangentEnd`](scx_num::cert::Owed::RibTangentEnd)), as the pin's is.
///
/// # Errors
///
/// [`CornerError::Trace`] where the middle point does not settle on both surfaces or either
/// half's march declines; [`CornerError::Exhausted`] and [`CornerError::Stopped`].
#[allow(clippy::too_many_arguments)]
fn net_crossing(
    [fa, fb]: [&BlendFace; 2],
    [p, q]: [Point3; 2],
    seed: Point3,
    reach: f64,
    res: Resolution,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Crossing, CornerError> {
    use crate::turn::{beyond, net_of, widen};
    let read = |f: &BlendFace, k: f64| -> Result<(Surface, Extent2d), CornerError> {
        let not = CornerError::NotNet { edge: f.lead() };
        if matches!(f.surface, Surface::Procedural(_)) {
            let (s, d) = net_of(f)?;
            let d = beyond(&d, k).ok_or(not)?;
            Ok((widen(&s, d).ok_or(not)?, d))
        } else {
            let d = face_box(f).and_then(|d| beyond(&d, k));
            Ok((f.surface.clone(), d.ok_or(CornerError::Shape)?))
        }
    };
    let (sa, da) = read(fa, 0.25)?;
    let (sb, db) = read(fb, 0.375)?;
    let pick = |k: usize| if k == 0 { (&sa, &da) } else { (&sb, &db) };
    let tol = res.approx().mm();
    let untraced = |at| CornerError::Trace(SsiError::Untraced { at });
    // a point's foot on surface `k`: its parameters and place
    let foot =
        |k: usize, x: Point3, budget: &mut Budget| -> Result<(Point2, Point3), CornerError> {
            let (s, d) = pick(k);
            match s.invert(x, None, Some(d), budget, stop) {
                Ok(i) => {
                    let uv = i.into_foot().at;
                    Ok((uv, s.point(uv)))
                }
                Err(SurfaceError::Exhausted(x)) => Err(CornerError::Exhausted(x)),
                Err(SurfaceError::Stopped) => Err(CornerError::Stopped),
                Err(_) => Err(untraced(x)),
            }
        };
    // the middle: each step to the point nearest the last on both feet's tangent planes
    // (Newton's step for the crossing), which closes on it quadratically where the
    // surfaces cross at an angle
    let normal = |k: usize, uv: Point2| -> Result<Vec3, CornerError> {
        pick(k)
            .0
            .normal(uv, [Approach::Above; 2])
            .map(Vec3::from)
            .ok_or(CornerError::Shape)
    };
    let mut m = seed;
    let mut settled = None;
    for _ in 0..SEED_STEPS {
        budget.charge(1).map_err(CornerError::Exhausted)?;
        let (ua, pa) = foot(0, m, budget)?;
        let (ub, pb) = foot(1, m, budget)?;
        let (na, nb) = (normal(0, ua)?, normal(1, ub)?);
        // m + a na + b nb on both planes: na.(x - pa) = 0, nb.(x - pb) = 0
        let (ra, rb) = (na.dot(pa - m), nb.dot(pb - m));
        let c = na.dot(nb);
        let det = 1.0 - c * c;
        if !(det > 1e-12) {
            return Err(untraced(m));
        }
        let a = (ra - c * rb) / det;
        let b = (rb - c * ra) / det;
        let step = na * a + nb * b;
        // the step, not the surfaces' gap at `m`, says how far the crossing still is: where
        // they cross at a small angle a gap well inside the tolerance leaves it many times
        // that away (row `PF6400`: 4e-7 apart, 1.6e-5 off)
        if (pa - pb).length() <= 0.25 * tol
            && (pa - m).length() <= 0.25 * tol
            && step.length() <= 0.25 * tol
        {
            settled = Some((m, [ua, ub]));
            break;
        }
        m += step;
    }
    let Some(mid) = settled else {
        return Err(untraced(m));
    };
    let mut halves = Vec::with_capacity(2);
    for x in [p, q] {
        let (ua, _) = foot(0, x, budget)?;
        let (ub, _) = foot(1, x, budget)?;
        let half = crate::rib_march::between(
            &sa,
            &sb,
            [Some(da), Some(db)],
            [mid, (x, [ua, ub])],
            tol,
            reach,
            None,
            budget,
            stop,
        )
        .map_err(|miss| match miss {
            Miss::Exhausted(x) => CornerError::Exhausted(x),
            Miss::Stopped => CornerError::Stopped,
            Miss::Declined => untraced(x),
        })?;
        halves.push(half);
    }
    let [one, two]: [crate::rib_march::Marched; 2] =
        halves.try_into().map_err(|_| untraced(mid.0))?;
    // from `p` to the middle, then on to `q`
    let curve = joined3(&one.curve, &two.curve, tol).ok_or_else(|| untraced(mid.0))?;
    let [a1, b1] = &one.on;
    let [a2, b2] = &two.on;
    let on = [
        joined2(a1, a2, tol).ok_or_else(|| untraced(mid.0))?,
        joined2(b1, b2, tol).ok_or_else(|| untraced(mid.0))?,
    ];
    let scx_num::domain::ParamDomain::Bounded(over) = curve.domain() else {
        return Err(untraced(mid.0));
    };
    Ok(Crossing {
        curve,
        over,
        on,
        gap: one.gap.max(two.gap),
        owed: one.owed.or(two.owed),
    })
}

/// Marched rib `one` (from a middle point out to its far end) run backward, then `two`
/// (from the same middle point on): one curve, C0 at the middle.
fn joined3(one: &Curve, two: &Curve, gap: f64) -> Option<Curve> {
    let (Curve::Nurbs(a), Curve::Nurbs(b)) = (one, two) else {
        return None;
    };
    a.reversed()
        .joined(b, gap)
        .ok()
        .map(|c| Curve::Nurbs(Arc::new(c)))
}

/// [`joined3`] for the pcurves on one surface.
fn joined2(one: &Curve2, two: &Curve2, gap: f64) -> Option<Curve2> {
    let (Curve2::Nurbs(a), Curve2::Nurbs(b)) = (one, two) else {
        return None;
    };
    a.reversed()
        .joined(b, gap)
        .ok()
        .map(|c| Curve2::Nurbs(Arc::new(c)))
}

#[cfg(test)]
mod tests;
