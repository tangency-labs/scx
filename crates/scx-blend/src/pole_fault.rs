// Written for solidcorex. Apache-2.0.
//! A blend that fails at a pole of a ball's face (row `PF7287`): what shows that it is the pole
//! it fails at, read where it fails.
//!
//! The chart of a ball's face has no direction at a pole: its line there is one point, and `u`
//! jumps across it. A use that runs on over the pole leaves the chart; a rail through the pole
//! has no one pcurve. Each is seen on the draft or the rail that fails, before it is dropped
//! ([`PoleFault`]). [`named`] then calls the blend's failure [`InsertError::AtPole`] where that
//! pole is the end of an edge asked. A failure that shows no such link stays the defect it is,
//! whatever face or vertex it names (a loop that misses closing by a turn among them: that a pole
//! has come to lie inside the face is one reading of it, a misplaced chart copy another); the
//! pole near it is only told with it ([`InsertError::BesidePole`]).

use scx_brep::{
    Brep, Draft, EdgeId, EdgeShape, Entity, FaceId, FinishCause, GeometryCause, Located, Locus,
    Unfinished, UseGeom, VertexId,
};
use scx_curve::{Curve, Curve2};
use scx_num::error::ErrorKind;
use scx_num::frame::Sense;
use scx_num::units::Resolution;
use scx_num::vector3d::Point3;
use scx_surface::{PcurveError, Pole, Sphere, Surface};

use crate::corner::CornerError;
use crate::{BlendAsk, InsertError};

/// How a failure meets the pole.
#[derive(Debug, Clone, Copy, PartialEq)]
#[non_exhaustive]
pub enum PoleLink {
    /// A use of the draft's ball face runs over the pole and on, off the chart.
    Over {
        /// The draft's edge.
        edge: EdgeId,
        /// The use's sense.
        sense: Sense,
        /// The edge's parameter at the pole.
        at: f64,
    },
    /// A corner's rail runs through the pole on the ball's face.
    Rail {
        /// The rail's parameter at the pole.
        at: f64,
    },
}

/// A failure at a pole of a ball's face, as the failing step saw it.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PoleFault {
    /// The pole.
    pub pole: Point3,
    /// How it is met.
    pub link: PoleLink,
}

/// A ball's face of a draft that does not finish, which the cause names: what tells which face
/// of the body asked it is, whatever id the step gave it; and the pole it fails at, where the
/// draft shows one.
#[derive(Debug, Clone, PartialEq)]
pub struct DraftFault {
    /// The face's ball.
    ball: Sphere,
    /// The face's uses along a curve.
    rim: Vec<(EdgeId, Sense, EdgeShape)>,
    /// The failure at a pole of it.
    pub fault: Option<PoleFault>,
}

/// The uses of `draft`'s `face` along a curve, each with its edge's shape.
fn rim(draft: &Draft, face: FaceId) -> Option<Vec<(EdgeId, Sense, EdgeShape)>> {
    let kept = draft.face(face)?.uses().filter_map(|u| {
        let shape = u.edge()?.shape()?;
        matches!(shape, EdgeShape::Curve { .. })
            .then(|| (u.record().edge, u.sense(), shape.clone()))
    });
    Some(kept.collect())
}

/// A draft that does not finish at `res`, as the blend's error: with the pole it fails at,
/// where the cause is one ([`of_draft`]).
pub(crate) fn unfinished(res: Resolution) -> impl FnOnce(Box<Unfinished>) -> InsertError {
    move |u| {
        let pole = of_draft(&u.draft, &u.cause, res).map(Box::new);
        InsertError::Finish(Box::new(u.cause), pole)
    }
}

/// The ball's face `cause` names in `draft`, with the pole it is at there: a use that leaves the
/// chart over it. No pole for any other cause, and where the draft's own geometry there is not
/// at one; `None` where the cause names no ball's face.
fn of_draft(draft: &Draft, cause: &FinishCause, res: Resolution) -> Option<DraftFault> {
    let (face, ball) = cause.loci().into_iter().find_map(|l| {
        let Locus::Entity(Entity::Face(face)) = l else {
            return None;
        };
        match draft.face(face)?.surface() {
            Surface::Sphere(ball) => Some((face, *ball)),
            _ => None,
        }
    })?;
    Some(DraftFault {
        ball,
        rim: rim(draft, face)?,
        fault: in_draft(draft, cause, res),
    })
}

fn in_draft(draft: &Draft, cause: &FinishCause, res: Resolution) -> Option<PoleFault> {
    let zone = res.zone().mm();
    match *cause {
        FinishCause::Geometry(GeometryCause::OutsideDomain {
            face,
            edge,
            sense,
            at,
        }) => {
            let f = draft.face(face)?;
            let Surface::Sphere(ball) = f.surface() else {
                return None;
            };
            let used = f
                .uses()
                .find(|u| u.record().edge == edge && u.sense() == sense)?;
            let UseGeom::Pcurve { curve, interval } = used.geom() else {
                return None;
            };
            let (pole, at) = crossed(ball, curve, [interval.min(), interval.max()], at)?;
            // the edge itself is there: not a pcurve astray from its edge
            let EdgeShape::Curve { curve, .. } = used.edge()?.shape()? else {
                return None;
            };
            (curve.point(at).distance(pole.point) <= zone).then_some(PoleFault {
                pole: pole.point,
                link: PoleLink::Over { edge, sense, at },
            })
        }
        _ => None,
    }
}

/// The pole whose line `v = const` the pcurve `on` crosses on the way from the end of `over`
/// that lies on the chart to `off`, where it has left it; with the parameter there.
pub(crate) fn crossed(ball: &Sphere, on: &Curve2, over: [f64; 2], off: f64) -> Option<(Pole, f64)> {
    let past = |t: f64| on.point(t).y;
    let pole = ball.poles().into_iter().find(|p| {
        if p.v > 0.5 {
            past(off) > p.v
        } else {
            past(off) < p.v
        }
    })?;
    let beyond = |t: f64| {
        if pole.v > 0.5 {
            past(t) > pole.v
        } else {
            past(t) < pole.v
        }
    };
    if !past(off).is_finite() {
        return None;
    }
    let mut within = over
        .into_iter()
        .find(|&t| past(t).is_finite() && !beyond(t))?;
    let mut off = off;
    // the crossing between the two, to the last bit
    loop {
        let mid = f64::midpoint(within, off);
        if mid == within || mid == off {
            return Some((pole, within));
        }
        if !past(mid).is_finite() {
            return None;
        }
        if beyond(mid) {
            off = mid;
        } else {
            within = mid;
        }
    }
}

/// The refusal `why` of the pcurve of a corner's rail `curve` on a face's surface
/// `support`: at the ball's pole the rail runs through, where it does.
pub(crate) fn over_pole(
    support: &Surface,
    curve: &Curve,
    res: Resolution,
    why: PcurveError,
) -> CornerError {
    let through = || {
        let (Surface::Sphere(ball), PcurveError::CrossesPole { at }) = (support, why) else {
            return None;
        };
        let there = curve.point(at);
        let pole = ball
            .poles()
            .into_iter()
            .find(|p| p.point.distance(there) <= res.zone().mm())?;
        Some(CornerError::OverPole {
            centre: ball.frame().origin(),
            pole: pole.point,
            at,
        })
    };
    through().unwrap_or(CornerError::Pcurve(why))
}

/// `refused` by the pole of a ball's face of `body` it fails at, where that is an end of an edge
/// asked ([`InsertError::AtPole`]); a defect with no link shown to a pole, with the pole the
/// corner it names, or the face of `body` it is on, has at such an end
/// ([`InsertError::BesidePole`]); any other as it is.
pub(crate) fn named(body: &Brep, asks: &[BlendAsk], refused: InsertError) -> InsertError {
    if refused.kind() != ErrorKind::Defect {
        return refused;
    }
    let at_pole = |found: Option<(VertexId, Option<FaceId>)>, link: PoleLink| match found {
        Some((vertex, face)) => InsertError::AtPole {
            face,
            vertex,
            link,
            cause: Box::new(refused.clone()),
        },
        None => refused.clone(),
    };
    let near = match &refused {
        InsertError::Finish(_, Some(seen)) => {
            let ball = Ball::of(&seen.ball);
            // an edge of the witness's that is another curve in `body` speaks against it
            let Some(owners) = owners(body, ball, &seen.rim) else {
                return refused;
            };
            if let Some(PoleFault { pole, link }) = seen.fault {
                return at_pole(asked_end(body, asks, (ball, pole), &owners), link);
            }
            // a draft's face id is that step's own, and may be another face's of `body`: only a
            // face its uses lead back to is told
            if !owners.iter().all(|&f| ball.has(body, f)) {
                return refused;
            }
            ends_on_poles(body, asks).find(|e| owners.contains(&e.face))
        }
        InsertError::CornerSolve {
            cause: CornerError::OverPole {
                centre, pole, at, ..
            },
            ..
        } => {
            let ball = Ball {
                centre: *centre,
                radius: centre.distance(*pole),
            };
            let link = PoleLink::Rail { at: *at };
            return at_pole(asked_end(body, asks, (ball, *pole), &[]), link);
        }
        InsertError::CornerSolve { vertex, .. } => {
            ends_on_poles(body, asks).find(|e| *vertex == e.vertex)
        }
        _ => None,
    };
    match near {
        Some(End { face, vertex }) => InsertError::BesidePole {
            face,
            vertex,
            cause: Box::new(refused),
        },
        None => refused,
    }
}

/// A ball as a point set, however its chart lies on it.
#[derive(Clone, Copy)]
struct Ball {
    centre: Point3,
    radius: f64,
}

impl Ball {
    fn of(ball: &Sphere) -> Self {
        Self {
            centre: ball.frame().origin(),
            radius: ball.radius().mm(),
        }
    }

    /// Whether `body`'s `face` lies on this ball.
    fn has(self, body: &Brep, face: FaceId) -> bool {
        let zone = body.resolution().zone().mm();
        match body.face(face).map(scx_brep::Face::surface) {
            Some(Surface::Sphere(b)) => {
                let b = Self::of(b);
                b.centre.distance(self.centre) <= zone && (b.radius - self.radius).abs() <= zone
            }
            _ => false,
        }
    }
}

/// The faces of `body` that have a use of `rim`: that edge, the same way, over the same piece of
/// its curve or, where the edge parts two faces, any piece of it (the blend trims the edges
/// beside it). A face's own seam trimmed is no such use: it is the chart's, and another body's
/// face on the same surface may have it. The faces on both sides of an edge may use it the same
/// way (a cut keeps its tool's faces turned): the witness's is then the one on its `ball`. Empty
/// where the witness kept no use of `body`'s; `None` where an edge both have runs along another
/// curve in each: the draft is no draft of `body`, and what its other ids say is chance. A seam in
/// both is not asked.
fn owners(body: &Brep, ball: Ball, rim: &[(EdgeId, Sense, EdgeShape)]) -> Option<Vec<FaceId>> {
    fn along(shape: &EdgeShape) -> Option<&Curve> {
        match shape {
            EdgeShape::Curve { curve, .. } => Some(curve),
            EdgeShape::Collapsed => None,
        }
    }
    // a face's own seam in both: the blend lays it again on a circle of its own (`pole_seat`)
    let laid_again = |edge: EdgeId, e: scx_brep::Edge<'_>| {
        let mut of = e.fins().map(|f| f.face);
        of.next() == of.next() && rim.iter().filter(|(x, ..)| *x == edge).count() == 2
    };
    let strange = |(edge, _, shape): &(EdgeId, Sense, EdgeShape)| {
        body.edge(*edge)
            .is_some_and(|e| along(e.shape()) != along(shape) && !laid_again(*edge, e))
    };
    if rim.iter().any(strange) {
        return None;
    }
    let mut of: Vec<FaceId> = rim
        .iter()
        .filter_map(|(edge, sense, shape)| {
            let e = body.edge(*edge)?;
            let whole = e.shape() == shape;
            let trimmed = || {
                let (
                    EdgeShape::Curve { curve, interval },
                    EdgeShape::Curve {
                        curve: on,
                        interval: over,
                    },
                ) = (e.shape(), shape)
                else {
                    return false;
                };
                // Two faces, or one face and none (a trimmed boundary counts): only a face's own
                // seam is left out.
                let mut of = e.fins().map(|f| f.face);
                curve == on
                    && interval.min().max(over.min()) < interval.max().min(over.max())
                    && of.next() != of.next()
            };
            (whole || trimmed()).then_some((e, *sense))
        })
        .flat_map(|(e, sense)| {
            let of = e.fins().filter(|f| f.sense == sense).map(|f| f.face);
            let of: Vec<FaceId> = of.collect();
            let on: Vec<FaceId> = of.iter().copied().filter(|&f| ball.has(body, f)).collect();
            if on.is_empty() { of } else { on }
        })
        .collect();
    of.sort_unstable();
    of.dedup();
    Some(of)
}

/// The vertex of `body` a witness on `ball` was seen at, on its `pole`, and its face there.
///
/// Read on the body before the picks. Where the witness's uses lead back to faces of the body
/// (`owners`), it is on those: they must all lie on the witness's ball, or its own history speaks
/// against it. Where they lead nowhere (a rail keeps none), any face of the body on that ball
/// may be its own, and none is told. Either way those faces must have one vertex at the pole, and
/// an asked edge must end there. `None` otherwise: two balls that touch at the pole, or two
/// halves of one ball, have each their own vertex on the one point.
fn asked_end(
    body: &Brep,
    asks: &[BlendAsk],
    (ball, pole): (Ball, Point3),
    owners: &[FaceId],
) -> Option<(VertexId, Option<FaceId>)> {
    if !owners.iter().all(|&f| ball.has(body, f)) {
        return None;
    }
    let zone = body.resolution().zone().mm();
    let mut at: Vec<(VertexId, FaceId)> = body
        .faces()
        .filter(|f| match owners {
            [] => ball.has(body, f.id()),
            of => of.contains(&f.id()),
        })
        .flat_map(|f| f.uses().map(move |u| (f.id(), u.edge())))
        .flat_map(|(f, e)| [(e.start(), f), (e.end(), f)])
        .filter(|(v, _)| v.point().distance(pole) <= zone)
        .map(|(v, f)| (v.id(), f))
        .collect();
    at.sort_unstable();
    at.dedup();
    let &(vertex, face) = at.first()?;
    if at.iter().any(|a| a.0 != vertex) || !ends_on_poles(body, asks).any(|e| e.vertex == vertex) {
        return None;
    }
    let told = !owners.is_empty() && at.len() == 1;
    Some((vertex, told.then_some(face)))
}

/// An end of an asked edge on a pole of a ball's face there.
struct End {
    face: FaceId,
    vertex: VertexId,
}

fn ends_on_poles<'a>(body: &'a Brep, asks: &'a [BlendAsk]) -> impl Iterator<Item = End> + 'a {
    let zone = body.resolution().zone().mm();
    asks.iter()
        .flat_map(|a| &a.edges)
        .filter_map(|&e| body.edge(e))
        .flat_map(|e| [e.start(), e.end()])
        .flat_map(|v| {
            v.edges()
                .flat_map(scx_brep::Edge::fins)
                .map(move |fin| (v, fin.face))
        })
        .filter_map(move |(v, face)| {
            let Surface::Sphere(ball) = body.face(face)?.surface() else {
                return None;
            };
            ball.poles()
                .iter()
                .any(|p| p.point.distance(v.point()) <= zone)
                .then_some(End {
                    face,
                    vertex: v.id(),
                })
        })
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    use scx_boolean::{BooleanOp, boolean};
    use scx_brep::op::{NoTrace, Scratch, Settings};
    use scx_brep::{EdgeUse, StructureCause};
    use scx_curve::Line2;
    use scx_num::budget::Stop;
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_num::vector2d::{Point2, Vec2};
    use scx_num::vector3d::Vec3;
    use scx_surface::blend::Section;

    use super::*;
    use crate::Size;

    fn with_cx<T>(f: impl FnOnce(&mut scx_brep::op::Cx<'_>) -> T) -> T {
        let doc = scx_brep::Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        f(&mut scx_brep::op::Cx::new(
            &doc,
            &settings,
            &mut scratch,
            &stop,
            &NoTrace,
        ))
    }

    /// The ball of radius 50 about the origin, its seam at 30 degrees, with a 20 x 20 post whose
    /// upright runs out of each pole, and a 10 x 10 peg out of its equator at -90 degrees: the
    /// ball's face has the posts' loop through both poles and the peg's own.
    struct Posts {
        body: Brep,
        ball: FaceId,
        /// The uprights out of the poles, +z first, and the peg's edge on its far end.
        uprights: [EdgeId; 2],
        far: EdgeId,
        /// The poles' vertices, +z first.
        at: [VertexId; 2],
        /// The posts' loop and the peg's.
        loops: [usize; 2],
    }

    fn posts() -> Posts {
        posts_of(20.0)
    }

    /// [`posts`], the posts `wide` by `wide` and the peg half that. Every width has the same ids.
    fn posts_of(wide: f64) -> Posts {
        let half = wide / 4.0;
        let (s, c) = scx_num::fmath::sin_cos(30f64.to_radians());
        let frame = |at: [f64; 3], x: [f64; 2]| {
            Frame::new(
                Point3::new(at[0], at[1], at[2]),
                Vec3::new(0.0, 0.0, 1.0),
                Vec3::new(x[0], x[1], 0.0),
            )
            .unwrap()
        };
        let mm = Length::from_mm;
        let mut body = with_cx(|cx| {
            scx_make::sphere(&frame([0.0; 3], [c, s]), mm(50.0), cx)
                .unwrap()
                .body
        });
        for (at, size) in [
            ([0.0; 3], [wide, wide, 75.0]),
            ([0.0, 0.0, -75.0], [wide, wide, 75.0]),
            ([-half, -75.0, -half], [2.0 * half, 50.0, 2.0 * half]),
        ] {
            body = with_cx(|cx| {
                let tool = scx_make::block(&frame(at, [1.0, 0.0]), size.map(mm), cx).unwrap();
                boolean(&body, &tool.body, BooleanOp::Union, cx)
                    .unwrap()
                    .body
            });
        }
        let ball = body
            .faces()
            .find(|f| matches!(f.surface(), Surface::Sphere(_)))
            .unwrap();
        let at = [50.0, -50.0].map(|z| {
            body.vertices()
                .find(|v| v.point().distance(Point3::new(0.0, 0.0, z)) < 1e-6)
                .unwrap()
                .id()
        });
        let ends = |a: Point3, b: Point3| {
            body.edges()
                .find(|e| {
                    let ends = [e.start().point(), e.end().point()];
                    [[a, b], [b, a]]
                        .iter()
                        .any(|to| ends[0].distance(to[0]) < 1e-6 && ends[1].distance(to[1]) < 1e-6)
                })
                .unwrap()
                .id()
        };
        let uprights = [50.0, -50.0].map(|z: f64| {
            ends(
                Point3::new(0.0, 0.0, z),
                Point3::new(0.0, 0.0, 75f64.copysign(z)),
            )
        });
        let far = ends(
            Point3::new(-half, -75.0, -half),
            Point3::new(half, -75.0, -half),
        );
        let peg = ball
            .loops()
            .position(|l| l.uses().all(|u| u.end().point().y < -40.0))
            .unwrap();
        let through = ball
            .loops()
            .position(|l| l.uses().any(|u| u.end().id() == at[0]))
            .unwrap();
        assert_ne!(peg, through);
        let (ball, loops) = (ball.id(), [through, peg]);
        Posts {
            body,
            ball,
            uprights,
            far,
            at,
            loops,
        }
    }

    fn ball_of(body: &Brep, face: FaceId) -> Sphere {
        match body.face(face).unwrap().surface() {
            Surface::Sphere(ball) => *ball,
            _ => unreachable!(),
        }
    }

    /// `u` translated by `by` in uv, over the same interval.
    fn moved(u: &EdgeUse, by: Vec2) -> EdgeUse {
        let UseGeom::Pcurve { curve, interval } = &u.geom else {
            unreachable!()
        };
        let [a, b] = [interval.min(), interval.max()].map(|t| curve.point(t));
        let along = (b - a) * interval.length().recip();
        let geom = UseGeom::Pcurve {
            curve: Curve2::Line(Line2::new(a + by - along * interval.min(), along).unwrap()),
            interval: *interval,
        };
        EdgeUse::new(u.edge, u.sense, geom)
    }

    /// The ball of [`posts`] alone, cut off above the plane z = `at`: its face runs from that
    /// circle down to the south pole, with its seam to it, and holds the north one only above the
    /// ball's middle (`at` past the ball: whole). With the face.
    fn below(at: f64) -> (Brep, FaceId) {
        let (s, c) = scx_num::fmath::sin_cos(30f64.to_radians());
        let mm = Length::from_mm;
        let body = with_cx(|cx| {
            let z = Vec3::new(0.0, 0.0, 1.0);
            let on = Frame::new(Point3::new(0.0, 0.0, 0.0), z, Vec3::new(c, s, 0.0)).unwrap();
            let ball = scx_make::sphere(&on, mm(50.0), cx).unwrap().body;
            let x = Vec3::new(1.0, 0.0, 0.0);
            let off = Frame::new(Point3::new(-60.0, -60.0, at), z, x).unwrap();
            let tool = scx_make::block(&off, [120.0, 120.0, 120.0].map(mm), cx).unwrap();
            boolean(&ball, &tool.body, BooleanOp::Subtract, cx)
                .unwrap()
                .body
        });
        let ball = body
            .faces()
            .find(|f| matches!(f.surface(), Surface::Sphere(_)));
        let ball = ball.unwrap().id();
        (body, ball)
    }

    /// The first joint of `face` in `draft` that is open, as the finish says it.
    fn first_open(draft: &Draft, face: FaceId) -> FinishCause {
        let ends = |u: scx_brep::Use<'_, scx_brep::Drafting<'_>>| {
            let UseGeom::Pcurve { curve, interval } = u.geom() else {
                unreachable!()
            };
            let ends = [curve.point(interval.min()), curve.point(interval.max())];
            match u.sense() {
                Sense::Forward => ends,
                Sense::Reversed => [ends[1], ends[0]],
            }
        };
        let f = draft.face(face).unwrap();
        let open = f.loops().enumerate().find_map(|(lp, ring)| {
            let at = ring.uses().position(|u| {
                let (a, b) = (ends(u)[1], ends(u.next())[0]);
                (a.x - b.x).abs() > 1e-7 || (a.y - b.y).abs() > 1e-7
            })?;
            Some((lp, at))
        });
        let (lp, at) = open.unwrap();
        FinishCause::Geometry(GeometryCause::LoopOpenInUv {
            face,
            lp,
            at,
            gap: 1.0,
            allowed: 1e-7,
        })
    }

    /// A southern hemisphere with its seam to the south pole, one use of the equator
    /// put a turn off. Two joints are open, by opposite turns, and the pole that is on no loop is
    /// not in the face: a misplaced chart copy is no pole left inside, though the edge asked ends
    /// on the north one.
    #[test]
    fn a_hemisphere_with_a_use_a_turn_off_holds_no_pole_and_stays_a_defect() {
        let p = posts();
        let (half, ball) = below(0.0);
        let mut draft = half.edit();
        let ring = half.face(ball).unwrap().loops().next().unwrap();
        let k = ring
            .uses()
            .position(|u| u.start().point().z.abs() < 1e-9 && u.end().point().z.abs() < 1e-9)
            .unwrap();
        for by in [1.0, -1.0] {
            draft.edit_face(ball, |f| {
                let u = &mut f.loops[0].uses[k];
                *u = moved(u, Vec2::new(by, 0.0));
            });
            let cause = first_open(&draft, ball);
            let seen = of_draft(&draft, &cause, half.resolution()).unwrap();
            assert_eq!(seen.fault, None);
            // nor is the hemisphere the body asked: nothing of that is told
            let refused = finish(&p, &draft, cause);
            assert_eq!(refused.kind(), ErrorKind::Defect);
            let got = named(&p.body, &ask(&[p.uprights[0]]), refused.clone());
            assert_eq!(got, refused);
            draft = half.edit();
        }
    }

    /// Faces of one ball meet at the pole asked: the witness's own face is named, by the uses
    /// it kept, whichever the fins give first; and neither where nothing tells them apart.
    #[test]
    fn of_two_faces_of_the_ball_on_the_pole_the_witnesss_own_is_named() {
        let p = posts();
        let (s, c) = scx_num::fmath::sin_cos(45f64.to_radians());
        let across = Frame::new(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(s, c, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
        );
        let plane = Surface::Plane(scx_surface::Plane::new(across.unwrap()));
        let body = with_cx(|cx| {
            let tools = [scx_boolean::Tool::Surface(&plane)];
            scx_boolean::split_faces(&p.body, &[p.ball], &tools, cx)
                .unwrap()
                .body
        });
        let pieces: Vec<FaceId> = body
            .faces()
            .filter(|f| matches!(f.surface(), Surface::Sphere(_)))
            .map(scx_brep::Face::id)
            .collect();
        // the plane parts the face, and the ball's seam the side with the posts: each piece meets
        // the pole
        assert_eq!(pieces.len(), 3);
        for &piece in &pieces {
            let f = body.face(piece).unwrap();
            assert!(
                f.uses()
                    .any(|u| { u.end().point().distance(Point3::new(0.0, 0.0, 50.0)) < 1e-6 })
            );
        }
        let up = body
            .edges()
            .find(|e| {
                let mut z = [e.start(), e.end()].map(scx_brep::Vertex::point);
                z.sort_by(|a, b| a.z.total_cmp(&b.z));
                z[0].distance(Point3::new(0.0, 0.0, 50.0)) < 1e-6
                    && z[1].distance(Point3::new(0.0, 0.0, 75.0)) < 1e-6
            })
            .unwrap()
            .id();
        for piece in pieces {
            let fault = PoleFault {
                pole: Point3::new(0.0, 0.0, 50.0),
                link: PoleLink::Rail { at: 0.5 },
            };
            for (kept, want) in [
                (rim(&body.edit(), piece).unwrap(), Some(piece)),
                (Vec::new(), None),
            ] {
                let cause = open(&p, 0, 0);
                let seen = DraftFault {
                    ball: ball_of(&body, piece),
                    rim: kept,
                    fault: Some(fault),
                };
                let refused = InsertError::Finish(Box::new(cause), Some(Box::new(seen)));
                let InsertError::AtPole { face, .. } = named(&body, &ask(&[up]), refused) else {
                    unreachable!()
                };
                assert_eq!(face, want);
            }
        }
    }

    /// The ball of radius 50 about `z`, its frame's axis +z.
    fn ball_at(z: f64) -> Brep {
        let (up, x) = (Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0));
        let on = Frame::new(Point3::new(0.0, 0.0, z), up, x).unwrap();
        let mm = Length::from_mm;
        with_cx(|cx| scx_make::sphere(&on, mm(50.0), cx).unwrap().body)
    }

    /// What `body` has on `touch`: each ball's face there, with its seam and that edge's vertex on
    /// the point, the edge asked.
    fn touching(body: &Brep, touch: Point3) -> Vec<(FaceId, EdgeId, VertexId)> {
        body.faces()
            .filter(|f| matches!(f.surface(), Surface::Sphere(_)))
            .map(|f| {
                let used = f.uses().find_map(|u| {
                    let e = u.edge();
                    let v = [e.start(), e.end()]
                        .into_iter()
                        .find(|v| v.point().distance(touch) < 1e-9)?;
                    matches!(e.shape(), EdgeShape::Curve { .. }).then_some((e.id(), v.id()))
                });
                let (edge, vertex) = used.unwrap();
                (f.id(), edge, vertex)
            })
            .collect()
    }

    /// A use of `on`'s face run over the pole `at`, that kept `of`'s uses; and a rail through it.
    fn over_and_rail(
        body: &Brep,
        at: Point3,
        (on, edge, vertex): (FaceId, EdgeId, VertexId),
        of: Option<FaceId>,
    ) -> [InsertError; 2] {
        let ball = ball_of(body, on);
        let (sense, t) = (Sense::Forward, 0.5);
        let link = PoleLink::Over { edge, sense, at: t };
        let seen = DraftFault {
            ball,
            rim: of.map_or_else(Vec::new, |f| rim(&body.edit(), f).unwrap()),
            fault: Some(PoleFault { pole: at, link }),
        };
        let cause = FinishCause::Geometry(GeometryCause::OutsideDomain {
            face: on,
            edge,
            sense,
            at: t,
        });
        [
            InsertError::Finish(Box::new(cause), Some(Box::new(seen))),
            InsertError::CornerSolve {
                vertex,
                at: None,
                cause: CornerError::OverPole {
                    centre: ball.frame().origin(),
                    pole: at,
                    at: t,
                },
            },
        ]
    }

    /// Two balls of one radius that touch at a pole of each, with a vertex each on the one point.
    /// A witness is on the ball its centre says, whichever is picked first: that ball's vertex is
    /// named, and its face where the witness kept uses of it. Where only the other ball's edge is
    /// asked the failure is not at an end of it, and stays a defect; as it does where the uses
    /// kept are the other ball's.
    #[test]
    fn of_two_balls_touching_at_the_pole_only_the_witnesss_own_is_named() {
        let doc = scx_brep::Document::default();
        let (low, high) = (ball_at(0.0), ball_at(100.0));
        let (body, _) = scx_brep::compound(&[&low, &high], &doc).unwrap();
        let touch = Point3::new(0.0, 0.0, 50.0);
        let own = touching(&body, touch);
        assert_eq!(own.len(), 2);
        assert_ne!(own[0].2, own[1].2);
        for (mine, other) in [(own[0], own[1]), (own[1], own[0])] {
            let (face, edge, vertex) = mine;
            let [kept, rail] = over_and_rail(&body, touch, mine, Some(face));
            let [bare, _] = over_and_rail(&body, touch, mine, None);
            for picked in [&[edge][..], &[edge, other.1], &[other.1, edge]] {
                for (refused, told) in [(&kept, Some(face)), (&bare, None), (&rail, None)] {
                    let got = named(&body, &ask(picked), refused.clone());
                    let InsertError::AtPole {
                        face: f,
                        vertex: v,
                        cause,
                        ..
                    } = &got
                    else {
                        unreachable!("{got:?}")
                    };
                    assert_eq!((*f, *v), (told, vertex));
                    assert_eq!(**cause, *refused);
                }
            }
            for refused in [kept, bare, rail] {
                let got = named(&body, &ask(&[other.1]), refused.clone());
                assert_eq!(got, refused);
            }
            let [crossed, _] = over_and_rail(&body, touch, mine, Some(other.0));
            for picked in [&[edge][..], &[other.1], &[edge, other.1]] {
                let got = named(&body, &ask(picked), crossed.clone());
                assert_eq!(got, crossed);
            }
        }
    }

    /// Two halves of one ball as two solids, each with its own vertex on the pole: uses kept of
    /// one name it; none kept, or a rail, may be either's, though one alone is asked.
    #[test]
    fn of_two_halves_of_one_ball_a_witness_without_uses_names_neither() {
        let doc = scx_brep::Document::default();
        let half = |y: f64| {
            with_cx(|cx| {
                let (up, x) = (Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0));
                let on = Frame::new(Point3::new(-60.0, y, -60.0), up, x).unwrap();
                let size = [120.0, 60.0, 120.0].map(Length::from_mm);
                let tool = scx_make::block(&on, size, cx).unwrap().body;
                boolean(&ball_at(0.0), &tool, BooleanOp::Intersect, cx)
                    .unwrap()
                    .body
            })
        };
        let (body, _) = scx_brep::compound(&[&half(0.0), &half(-60.0)], &doc).unwrap();
        let pole = Point3::new(0.0, 0.0, 50.0);
        let mut own = touching(&body, pole);
        own.dedup_by_key(|o| o.2);
        assert_eq!(own.len(), 2);
        for mine in own {
            let (face, edge, vertex) = mine;
            let [kept, rail] = over_and_rail(&body, pole, mine, Some(face));
            let got = named(&body, &ask(&[edge]), kept);
            assert!(
                matches!(got, InsertError::AtPole { face: Some(f), vertex: v, .. } if (f, v) == (face, vertex)),
                "{got:?}"
            );
            let [bare, _] = over_and_rail(&body, pole, mine, None);
            for refused in [bare, rail] {
                assert_eq!(named(&body, &ask(&[edge]), refused.clone()), refused);
            }
        }
    }

    /// An open loop of another body's face that has the asked ball's id: neither that face nor
    /// its pole is told, on the same ball or on a plane. The body's own loop, open the same way,
    /// is.
    #[test]
    fn an_open_loop_of_another_drafts_face_with_the_balls_id_is_told_as_it_is() {
        let p = posts();
        let turned = |of: &Brep| {
            let mut draft = of.edit();
            draft.edit_face(p.ball, |f| {
                let u = &mut f.loops[p.loops[1]].uses[0];
                *u = moved(u, Vec2::new(1.0, 0.0));
            });
            draft
        };
        let picked = ask(&[p.uprights[0]]);
        let cause = || open(&p, p.loops[1], 0);
        let own = finish(&p, &turned(&p.body), cause());
        let got = named(&p.body, &picked, own.clone());
        let beside = InsertError::BesidePole {
            face: p.ball,
            vertex: p.at[0],
            cause: Box::new(own),
        };
        assert_eq!(got, beside);
        let other = posts_of(16.0);
        assert_eq!((other.ball, other.loops), (p.ball, p.loops));
        let refused = finish(&p, &turned(&other.body), cause());
        assert!(matches!(&refused, InsertError::Finish(_, Some(_))));
        let got = named(&p.body, &picked, refused.clone());
        assert_eq!(got, refused);
        // the same number on a plane
        let mut flat = p.body.edit();
        let plane = p.body.faces().find_map(|f| match f.surface() {
            s @ Surface::Plane(_) => Some(s.clone()),
            _ => None,
        });
        flat.edit_face(p.ball, |f| f.surface = plane.unwrap());
        let refused = finish(&p, &flat, cause());
        assert!(matches!(&refused, InsertError::Finish(_, None)));
        let got = named(&p.body, &picked, refused.clone());
        assert_eq!(got, refused);
    }

    /// The rail's pole and centre in a [`CornerError`] do not make it larger: errors that hold it
    /// are at their own limit.
    #[test]
    fn a_corners_error_is_no_larger_for_the_pole() {
        assert!(size_of::<CornerError>() <= 64);
    }

    fn ask(edges: &[EdgeId]) -> [BlendAsk; 1] {
        [BlendAsk {
            edges: edges.to_vec(),
            size: Size::Radius(Length::from_mm(2.0)),
            section: Section::Circle,
        }]
    }

    fn finish(p: &Posts, draft: &Draft, cause: FinishCause) -> InsertError {
        let pole = of_draft(draft, &cause, p.body.resolution()).map(Box::new);
        InsertError::Finish(Box::new(cause), pole)
    }

    fn open(p: &Posts, lp: usize, at: usize) -> FinishCause {
        FinishCause::Geometry(GeometryCause::LoopOpenInUv {
            face: p.ball,
            lp,
            at,
            gap: 1.0,
            allowed: 1e-7,
        })
    }

    /// Both poles ends of asked edges: the pole of the witness is named, not the first picked.
    #[test]
    fn a_failure_at_a_pole_is_named_by_that_pole_in_either_order_of_the_picks() {
        let p = posts();
        let [up, down] = p.uprights;
        for (i, v) in p.at.into_iter().enumerate() {
            let link = PoleLink::Rail { at: 0.5 };
            let fault = PoleFault {
                pole: p.body.vertex(v).unwrap().point(),
                link,
            };
            let seen = DraftFault {
                ball: ball_of(&p.body, p.ball),
                rim: rim(&p.body.edit(), p.ball).unwrap(),
                fault: Some(fault),
            };
            let refused =
                InsertError::Finish(Box::new(open(&p, p.loops[0], 0)), Some(Box::new(seen)));
            for picked in [[up, down], [down, up]] {
                let got = named(&p.body, &ask(&picked), refused.clone());
                assert_eq!(
                    (got.kind(), got.name()),
                    (ErrorKind::Unsupported, "blend_at_pole")
                );
                let want = InsertError::AtPole {
                    face: Some(p.ball),
                    vertex: v,
                    link,
                    cause: Box::new(refused.clone()),
                };
                assert_eq!(got, want);
            }
            // the other pole's edge asked alone: this pole is no end of it
            let got = named(&p.body, &ask(&[p.uprights[1 - i]]), refused.clone());
            assert_eq!(got, refused);
        }
    }

    /// A failure that names the ball's face or the vertex on its pole, but is not at the pole,
    /// stays the defect it is, the pole told beside it.
    #[test]
    fn a_failure_elsewhere_on_the_ball_or_with_another_cause_stays_a_defect() {
        let p = posts();
        let mut draft = p.body.edit();
        let peg = p.body.face(p.ball).unwrap().loops().nth(p.loops[1]);
        let used = peg.unwrap().uses().next().unwrap();
        let (edge, sense) = (used.record().edge, used.sense());
        // that use's pcurve astray from its edge, off the chart past the +z pole's line
        let over = match used.geom() {
            UseGeom::Pcurve { interval, .. } => *interval,
            UseGeom::Point(_) => unreachable!(),
        };
        let line = Line2::new(
            Point2::new(0.7, 0.5 - over.min() / over.length()),
            Vec2::new(0.0, 1.0 / over.length()),
        );
        draft.edit_face(p.ball, |f| {
            f.loops[p.loops[1]].uses[0].geom = UseGeom::Pcurve {
                curve: Curve2::Line(line.unwrap()),
                interval: over,
            };
        });
        // the same use a whole turn round from its neighbours
        let mut turned = p.body.edit();
        let [a, b] = match used.geom() {
            UseGeom::Pcurve { curve, interval } => {
                [curve.point(interval.min()), curve.point(interval.max())]
            }
            UseGeom::Point(_) => unreachable!(),
        };
        let velocity = (b - a) * over.length().recip();
        let from = a - velocity * over.min();
        let line = Line2::new(Point2::new(from.x + 1.0, from.y), velocity);
        turned.edit_face(p.ball, |f| {
            f.loops[p.loops[1]].uses[0].geom = UseGeom::Pcurve {
                curve: Curve2::Line(line.unwrap()),
                interval: over,
            };
        });
        let geometry = |cause| finish(&p, &draft, FinishCause::Geometry(cause));
        let corner = InsertError::CornerSolve {
            vertex: p.at[0],
            at: Some(Point3::new(0.0, 0.0, 50.0)),
            cause: CornerError::Faces,
        };
        for (refused, name) in [
            (
                finish(
                    &p,
                    &draft,
                    FinishCause::Structure(StructureCause::EmptyLoop {
                        face: p.ball,
                        lp: p.loops[1],
                    }),
                ),
                "blend_finish",
            ),
            (
                geometry(GeometryCause::PcurveOffEdge {
                    face: p.ball,
                    edge,
                    sense,
                    at: over.min(),
                    gap: Length::from_mm(1.0),
                    allowed: Length::from_mm(1e-5),
                }),
                "blend_finish",
            ),
            (
                geometry(GeometryCause::OutsideDomain {
                    face: p.ball,
                    edge,
                    sense,
                    at: over.max(),
                }),
                "blend_finish",
            ),
            // the peg's loop open, by some of a turn and by a whole one; and the posts' loop said
            // to be open where it is not
            (finish(&p, &draft, open(&p, p.loops[1], 0)), "blend_finish"),
            (finish(&p, &turned, open(&p, p.loops[1], 0)), "blend_finish"),
            (finish(&p, &draft, open(&p, p.loops[0], 0)), "blend_finish"),
            (corner, "blend_corner_solve"),
        ] {
            let got = named(&p.body, &ask(&[p.uprights[0]]), refused.clone());
            assert_eq!((got.kind(), got.name()), (ErrorKind::Defect, name));
            let beside = InsertError::BesidePole {
                face: p.ball,
                vertex: p.at[0],
                cause: Box::new(refused.clone()),
            };
            assert_eq!(got, beside);
            // no edge asked ends on a pole
            assert_eq!(named(&p.body, &ask(&[p.far]), refused.clone()), refused);
        }
    }
}
