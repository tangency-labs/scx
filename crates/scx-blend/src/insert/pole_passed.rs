// Written for solidcorex. Apache-2.0.
//! A pole of a support that a closed edge's band takes with it while the face goes on past the band
//! (row `PF12538`, #3225): a bore through a ball on a slant, its rim rounded over the ball's pole.
//!
//! A pole is a place in the face's parameters only. The rim stands beside it, a hole in the face; the
//! rail stands on its other side, so it runs once round the axis, and the pole and the start of the
//! face's seam are in the strip. The seam is not moved. Where it starts at the rim and runs to the pole
//! inside the strip, it goes with the pole ([`super::seam_exit`]). Where it only passes the rim by, the
//! rail crosses it: there it ends, and what is left of it in the strip goes with the pole
//! ([`scx_brep::seam::cut_across_holes`]). That cut is asked for here, on the draft: a loop once round
//! the axis beside the loop that has the seam is no face to finish with.
//!
//! Which faces are asked is a selection, read from the joints of the loops and no more: a loop without a
//! pole's line whose joints do not add up to nothing in whole turns, on a face that has a pole's line in
//! another loop. Any sum but none selects. That proves neither that the loop goes round the axis once, nor
//! that no seam is in it, nor what it goes round: what goes and what stays is the cut's to decide, from
//! the crossings, and a face asked for nothing is left as it is.
//!
//! Only the faces the draft wrote are looked at ([`Draft::faces_written`]), each paid for before it is, a
//! block of its uses at a time.
//!
//! A face with both its poles in one strip, and nothing else on it, is [`crate::pole_in_band`]'s: no
//! seam is left on it at all.

use scx_brep::{Draft, EdgeShape, EdgeUse, FaceId, FaceRecord, LoopRecord};
use scx_num::budget::{Budget, Stop};

use super::{InsertError, ring, uv_ends};

/// The faces of `draft` that the blend wrote with a pole's line in one loop and, in another, joints that
/// add up to whole turns (module docs).
///
/// # Errors
///
/// The budget's and the stop's: a unit for each face written, and on a surface that closes one for each
/// loop, and for each use as often as it is looked at (twice at most).
pub(super) fn faces(
    draft: &Draft,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<Vec<FaceId>, InsertError> {
    let mut out = Vec::new();
    for id in draft.faces_written() {
        ring::pay(1, budget, stop)?;
        let Some(rec) = draft.face(id).map(scx_brep::Face::record) else {
            continue;
        };
        let domain = rec.surface.domain();
        if rec.loops.len() < 2 || (domain.u.period(), domain.v.period()) == (None, None) {
            continue;
        }
        let (mut poled, mut round) = (false, false);
        for l in &rec.loops {
            ring::pay(1, budget, stop)?;
            if has_line(draft, l, budget, stop)? {
                poled = true;
            } else if !round {
                round = turns(rec, l, budget, stop)?;
            }
            if poled && round {
                out.push(id);
                break;
            }
        }
    }
    Ok(out)
}

/// Whether a pole's line is in the loop `l`.
fn has_line(
    draft: &Draft,
    l: &LoopRecord,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, InsertError> {
    let line = |u: &EdgeUse| {
        (draft.edge(u.edge)).is_some_and(|e| matches!(e.shape(), Some(EdgeShape::Collapsed)))
    };
    for some in l.uses.chunks(ring::BLOCK) {
        ring::pay(some.len(), budget, stop)?;
        if some.iter().any(line) {
            return Ok(true);
        }
    }
    Ok(false)
}

/// Whether the joints of the loop `l` of `rec` add up to whole turns, not to none. Not where one is a
/// quarter turn or more from a whole number of them, which no loop's is, or an end has no place in the
/// chart. A sum of the joints alone: how the loop runs between them is not read (module docs).
fn turns(
    rec: &FaceRecord,
    l: &LoopRecord,
    budget: &mut Budget,
    stop: &Stop,
) -> Result<bool, InsertError> {
    let domain = rec.surface.domain();
    let turns = |d: f64, period: Option<f64>| period.map_or(0.0, |p| d / p);
    let mut sum = [0.0; 2];
    let nexts = l.uses.iter().cycle().skip(1);
    for (n, (u, next)) in l.uses.iter().zip(nexts).enumerate() {
        if n % ring::BLOCK == 0 {
            ring::pay(ring::BLOCK.min(l.uses.len() - n), budget, stop)?;
        }
        let (Some([_, from]), Some([to, _])) = (uv_ends(u), uv_ends(next)) else {
            return Ok(false);
        };
        let by = [
            turns(from.x - to.x, domain.u.period()),
            turns(from.y - to.y, domain.v.period()),
        ];
        for (sum, by) in sum.iter_mut().zip(by) {
            if (by - by.round()).abs() >= 0.25 {
                return Ok(false);
            }
            *sum += by.round();
        }
    }
    Ok(sum != [0.0; 2])
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use core::f64::consts::TAU;

    use scx_brep::op::PlainCx;
    use scx_brep::{Brep, Document, EdgeGeom, ShellRecord, UseGeom, VertexRecord};
    use scx_curve::{Curve, Curve2, Line, Line2};
    use scx_num::extent1d::Extent1d;
    use scx_num::fmath;
    use scx_num::frame::{Frame, Sense};
    use scx_num::units::Length;
    use scx_num::vector2d::{Point2, Vec2};
    use scx_num::vector3d::{Point3, Vec3};
    use scx_planar::{Region, Segment};
    use scx_surface::{Sphere, Surface};

    use super::ring::tests::stopped_after;
    use super::*;

    /// A bar of `n` sides.
    fn bar(n: usize) -> Brep {
        let doc = Document::default();
        let corner = |i: usize| {
            let turn = TAU * (i % n) as f64 / n as f64;
            Point2::new(50.0 * fmath::cos(turn), 50.0 * fmath::sin(turn))
        };
        let sides = (0..n).map(|i| Segment::line(corner(i), corner(i + 1)));
        let region = Region::new(sides.collect(), vec![], doc.resolution()).unwrap();
        let up = scx_make::Span::new(Length::from_mm(0.0), Length::from_mm(5.0));
        scx_make::extrude(&region, &Frame::WORLD, up, &mut PlainCx::new().cx(&doc))
            .unwrap()
            .body
    }

    /// A ball's face added to `draft`: a loop of `pieces` along a parallel, which come round where
    /// `round` and go back to where they start where not, and beside it one of a pole's line.
    fn ball(draft: &mut Draft, pieces: usize, round: bool) -> FaceId {
        let on = Sphere::new(Frame::WORLD, Length::from_mm(3.0), Sense::Forward).unwrap();
        let on = Surface::Sphere(on);
        let turn = on.domain().u.period().unwrap();
        let over = Extent1d::new(0.0, 1.0).unwrap();
        let v = draft.add_vertex(VertexRecord::new(Point3::ORIGIN)).unwrap();
        let mut used = |shape: EdgeShape, geom: UseGeom| {
            let e = draft.add_edge(EdgeGeom::new(shape, [v, v])).unwrap();
            EdgeUse::new(e, Sense::Forward, geom)
        };
        let at = |i: usize| {
            let part = i as f64 / pieces as f64;
            turn * if round {
                part
            } else {
                0.2 * (0.5 - (part - 0.5).abs())
            }
        };
        let along = (0..pieces).map(|i| {
            let by = Vec2::new(at(i + 1) - at(i), 0.0);
            let shape = EdgeShape::Curve {
                curve: Curve::Line(Line::new(Point3::ORIGIN, Vec3::X).unwrap()),
                interval: over,
            };
            let curve = Curve2::Line(Line2::new(Point2::new(at(i), 0.5), by).unwrap());
            used(
                shape,
                UseGeom::Pcurve {
                    curve,
                    interval: over,
                },
            )
        });
        let along = LoopRecord::new(along.collect());
        let pole = used(EdgeShape::Collapsed, UseGeom::Point(Point2::ORIGIN));
        let loops = vec![along, LoopRecord::new(vec![pole])];
        let region = draft.add_region(true).unwrap();
        let shell = draft.add_shell(ShellRecord::new(region)).unwrap();
        let face = FaceRecord::new(on, [shell; 2], loops);
        draft.add_face(face).unwrap()
    }

    fn asked(draft: &Draft, grant: u64) -> (Result<Vec<FaceId>, InsertError>, u64) {
        let mut budget = Budget::new(grant);
        let got = faces(draft, &mut budget, &Stop::new());
        (got, budget.used())
    }

    /// A blend on a body of many faces looks at those it wrote: the others cost nothing, asked or not.
    #[test]
    fn the_faces_not_written_are_not_looked_at() {
        let mut costs = Vec::new();
        for n in [8, 400] {
            let mut draft = bar(n).edit();
            assert_eq!(asked(&draft, 0), (Ok(vec![]), 0), "{n}");
            let some = draft.faces().next().unwrap().id();
            assert!(draft.face_mut(some).is_some());
            let on = ball(&mut draft, 4, true);
            let (got, cost) = asked(&draft, u64::MAX);
            assert_eq!(got, Ok(vec![on]), "{n}");
            costs.push(cost);
        }
        assert_eq!(costs[0], costs[1]);
    }

    /// A loop that goes back the way it came is none to ask about.
    #[test]
    fn a_loop_that_adds_up_to_no_turn_is_not_selected() {
        let mut draft = bar(3).edit();
        ball(&mut draft, 6, false);
        assert_eq!(asked(&draft, u64::MAX).0, Ok(vec![]));
    }

    /// Faces written by the hundred and a loop of a thousand edges: every grant below what they take is
    /// too short, no more than a block goes by between two looks at the stop, and it ends the walk at each.
    #[test]
    fn many_written_faces_and_uses_are_paid_for_and_can_be_stopped() {
        let mut draft = bar(300).edit();
        let all: Vec<FaceId> = draft.faces().map(scx_brep::Face::id).collect();
        for &f in &all {
            assert!(draft.face_mut(f).is_some());
        }
        let on = ball(&mut draft, 1000, true);
        let (got, cost) = asked(&draft, u64::MAX);
        assert_eq!(got, Ok(vec![on]));
        // each face, the ball's two loops, and the long one's uses twice
        assert_eq!(cost, all.len() as u64 + 1 + 2 + 2 * 1000 + 1);
        for part in 0..64 {
            let short = asked(&draft, cost * part / 64).0;
            assert!(
                matches!(short, Err(InsertError::Exhausted(_))),
                "{part}: {short:?}"
            );
        }
        let looks = all.len() + 1 + 2 + 2 * 1000_usize.div_ceil(ring::BLOCK) + 1;
        for after in 0..looks {
            let stop = Stop::new();
            let got = stopped_after(&stop, after, || {
                faces(&draft, &mut Budget::unlimited(), &stop)
            });
            assert!(matches!(got, Err(InsertError::Stopped)), "{after}: {got:?}");
        }
    }
}
