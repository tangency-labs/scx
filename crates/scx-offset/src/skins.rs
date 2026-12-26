// Written for solidcorex. Apache-2.0.
//! The piece of a round hole's wall that comes back out past the side after the one it runs into
//! (the pin's #37947, solidcraft#37123; row `PF8954`).
//!
//! A round hole runs into a side of a rectangular pocket near the pocket's next side. Its wall,
//! `d` thick, is a circle of radius `r + d` in the section. That circle can pass the next side's
//! moved line twice beyond the pocket's corner: a second piece of the hole's wall stands there. The
//! hole and that side share no edge, so the offset face by face has nothing to make the piece
//! from, and the wall came out thinner than asked. The pin refuses such a shell, unless it proves
//! the piece to lie in other walls.
//!
//! **What is made.** Where the whole disc of the hole is empty space at every height of its wall,
//! every point within `d` of the disc is within `d` of the space the body leaves empty, so it is
//! wall: the shell holds the body's part of the cylinder of radius `r + d`. That part is joined on
//! where the shell lacks some of it; where it lacks none (the piece is in another wall) the shell is
//! returned as it was. Below a blind hole's floor the cylinder goes on by `d`, as the floor's
//! wall and the hole's meet sharp.
//!
//! Where the body fills some of the disc, at any height, the cylinder is not all wall and is never
//! joined on. What is missing of it is thin exactly where it comes nearer than `d` to the hole's own
//! trimmed faces: that distance is searched with certified bounds, on the faces themselves, so the answer is the
//! same however the body lies. The shell is refused by the hole's name unless every missing
//! piece is shown to keep `d` from them (it is then beside something else that crosses the hole, such as a boss
//! across its mouth).
//!
//! Which holes are asked is decided up front from the section
//! ([`crate::strip::short::holes_that_come_back_out`]), with the same bounds that keep a short wall in.
//!
//! perf: for a body with such a hole, at most four Booleans for each, and
//! where the disc is partly filled one distance search in place of the last. Any other body pays the reading of its
//! round holes' ends.

use std::collections::BTreeSet;

use scx_bodyq::{BodyqError, ContactError, faces_contact};
use scx_boolean::BooleanOp;
use scx_brep::op::{Cx, Done};
use scx_brep::{Brep, FaceId, Origin};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_surface::{Aim, Short, Surface};

use crate::error::{OffsetError, OffsetUnsupported};
use crate::join::Join;
use crate::shell::{Shelled, operands_as, solid_boolean};

/// `done`, the shell of `body` by `thickness` open at `open`, with every piece of a round hole's
/// wall that came back out past the next side (module docs).
///
/// # Errors
///
/// [`OffsetError::Unsupported`] for a piece missing of a hole whose disc is not all empty, not shown
/// to keep the wall from the hole's faces; [`OffsetError::Stopped`];
/// [`OffsetError::Boolean`] and [`OffsetError::Make`].
pub(crate) fn with_lost_pieces(
    body: &Brep,
    open: &[FaceId],
    thickness: Length,
    join: Join,
    mut done: Done<Shelled>,
    cx: &mut Cx<'_>,
) -> Result<Done<Shelled>, OffsetError> {
    let wall = -thickness.mm();
    if wall <= 0.0 || join != Join::Extend {
        return Ok(done);
    }
    let tol = body.resolution().zone().mm();
    let asked = crate::strip::short::holes_that_come_back_out(body, wall, tol, cx.stop)
        .map_err(|_| OffsetError::Stopped)?;
    for hole in holes(body, &asked, open, wall) {
        let boolean = |a: &Brep, b: &Brep, op, cx: &mut Cx<'_>| {
            solid_boolean(a, b, op, cx).map_err(OffsetError::Boolean)
        };
        let grown = hole.cylinder(wall, cx)?;
        let skin = boolean(&grown, body, BooleanOp::Intersect, cx)?;
        let missing = boolean(&skin.body, &done.body, BooleanOp::Subtract, cx)?;
        if missing.body.faces().len() == 0 {
            continue;
        }
        let inside = boolean(&hole.cylinder(0.0, cx)?, body, BooleanOp::Intersect, cx)?;
        if inside.body.faces().len() != 0 {
            if hole.is_clear_of(body, &missing.body, (wall, tol), cx)? {
                continue;
            }
            return Err(OffsetError::Unsupported(
                OffsetUnsupported::TopologyChanges {
                    faces: hole.faces,
                    cause: None,
                },
            ));
        }
        let joined = boolean(&done.body, &missing.body, BooleanOp::Union, cx)?;
        let report = done
            .report
            .then(skin.report.kind())
            .then(missing.report.kind())
            .then(joined.report.kind());
        // the joined piece's own faces are the hole's wall moved
        let own = operands_as(joined.changes, |_| {
            vec![Origin::Offset(scx_brep::Entity::Face(hole.face))]
        });
        let changes = done.changes.then(own, &joined.body, |o| o);
        done = Done::new(joined.body, changes, report);
    }
    Ok(done)
}

/// The round holes of the faces `asked` that are not open, each once: a wall in several faces
/// is one hole, known by its faces, as two holes may have one radius and one stored origin and run
/// different ways.
fn holes(body: &Brep, asked: &[FaceId], open: &[FaceId], wall: f64) -> Vec<Hole> {
    let mut seen = BTreeSet::new();
    let mut out = Vec::new();
    for &f in asked {
        if open.contains(&f) || seen.contains(&f) {
            continue;
        }
        if let Some(hole) = Hole::of(body, f, open, wall) {
            seen.extend(hole.faces.iter().copied());
            out.push(hole);
        }
    }
    out
}

/// A round hole: its axis' frame, its radius, and the heights its wall stands between, with how
/// far the wall round it goes on past each.
struct Hole {
    /// The face it was asked for.
    face: FaceId,
    /// Its faces that are not open.
    faces: Vec<FaceId>,
    frame: Frame,
    radius: f64,
    span: [f64; 2],
    past: [f64; 2],
}

impl Hole {
    fn of(body: &Brep, f: FaceId, open: &[FaceId], wall: f64) -> Option<Self> {
        let Surface::Cylinder(c) = body.face(f)?.surface() else {
            return None;
        };
        let (frame, radius) = (*c.frame(), c.radius().mm());
        let axis = frame.z().as_vec();
        let same = |g: &scx_brep::Face<'_>| {
            let Surface::Cylinder(o) = g.surface() else {
                return false;
            };
            let to = o.frame().origin() - frame.origin();
            o.radius().mm().to_bits() == c.radius().mm().to_bits()
                && o.frame().z().as_vec().cross(axis).length() <= 64.0 * f64::EPSILON
                && to.cross(axis).length() <= body.resolution().zone().mm()
        };
        let (mut span, mut past) = ([f64::INFINITY, f64::NEG_INFINITY], [wall; 2]);
        for u in body
            .faces()
            .filter(same)
            .flat_map(|g| g.uses().collect::<Vec<_>>())
        {
            let edge = u.edge();
            let opened = edge.fins().any(|n| open.contains(&n.face));
            for q in [edge.start().point(), edge.end().point()] {
                let h = (q - frame.origin()).dot(axis);
                if h < span[0] {
                    (span[0], past[0]) = (h, wall);
                }
                if h > span[1] {
                    (span[1], past[1]) = (h, wall);
                }
                // an open floor has no wall under it
                if opened && h <= span[0] {
                    past[0] = 0.0;
                }
                if opened && h >= span[1] {
                    past[1] = 0.0;
                }
            }
        }
        let faces = body
            .faces()
            .filter(same)
            .map(scx_brep::Face::id)
            .filter(|g| !open.contains(g))
            .collect();
        (span[1] > span[0]).then_some(Self {
            face: f,
            faces,
            frame,
            radius,
            span,
            past,
        })
    }

    /// Whether every point of `missing` is shown to be the wall `d` from the hole's faces, less an
    /// allowance of two zones (`tol`): a right cavity stands at `d` itself, which no search tells from less.
    /// Only a certified lower bound of at least `d - 2 tol` shows it. A search cut short (its
    /// budget, or the precision of its parts) still supplies the bound it had proved, and is held to
    /// the same; one that supplies less shows nothing. A stop is [`OffsetError::Stopped`].
    fn is_clear_of(
        &self,
        body: &Brep,
        missing: &Brep,
        (d, tol): (f64, f64),
        cx: &mut Cx<'_>,
    ) -> Result<bool, OffsetError> {
        let theirs: Vec<FaceId> = missing.faces().map(scx_brep::Face::id).collect();
        // decided `tol` under `d`, to a bracket `tol` wide: `d - 2 tol` at least where it straddles
        let aim = Aim::Decide {
            allowance: d - tol,
            width: tol,
        };
        if d <= 2.0 * tol {
            return Ok(false);
        }
        let mut budget = cx.budget();
        let found = faces_contact(
            body,
            &self.faces,
            missing,
            &theirs,
            aim,
            &mut budget,
            cx.stop,
        );
        let gap = match found {
            Ok(found) => found.gap,
            Err(
                ContactError::Short {
                    why: Short::Stopped,
                    ..
                }
                | ContactError::Query(BodyqError::Cancelled),
            ) => return Err(OffsetError::Stopped),
            Err(ContactError::Short { reached, .. }) => reached.gap,
            Err(ContactError::Query(_)) => return Ok(false),
        };
        Ok(gap.lower() >= d - 2.0 * tol)
    }

    /// The hole's cylinder grown by `by`: with the wall's own reach past its ends where `by` is
    /// not zero.
    fn cylinder(&self, by: f64, cx: &mut Cx<'_>) -> Result<Brep, OffsetError> {
        let past = if by > 0.0 { self.past } else { [0.0; 2] };
        let axis = self.frame.z().as_vec();
        let low = self.span[0] - past[0];
        let at = Frame::new(
            self.frame.origin() + axis * low,
            axis,
            self.frame.x().as_vec(),
        );
        let height = Length::from_mm(self.span[1] + past[1] - low);
        let unread = OffsetError::Unsupported(OffsetUnsupported::TopologyChanges {
            faces: Vec::new(),
            cause: None,
        });
        let Some(at) = at else { return Err(unread) };
        scx_make::cylinder(&at, Length::from_mm(self.radius + by), height, cx)
            .map(|made| made.body)
            .map_err(|_| unread)
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use scx_boolean::boolean;
    use scx_brep::Document;
    use scx_brep::op::PlainCx;
    use scx_num::vector3d::{Point3, Vec3};

    use super::*;

    fn block(at: [f64; 3], size: [f64; 3], cx: &mut Cx<'_>) -> Brep {
        let at = Frame::new(Point3::new(at[0], at[1], at[2]), Vec3::Z, Vec3::X).unwrap();
        scx_make::block(&at, size.map(Length::from_mm), cx)
            .unwrap()
            .body
    }

    /// A bore of radius 3, 30 long from the origin along `along`.
    fn bore(along: Vec3, cx: &mut Cx<'_>) -> Brep {
        let at = Frame::new(Point3::ORIGIN, along, Vec3::Y).unwrap();
        scx_make::cylinder(&at, Length::from_mm(3.0), Length::from_mm(30.0), cx)
            .unwrap()
            .body
    }

    fn round(b: &Brep) -> Vec<FaceId> {
        b.faces()
            .filter(|f| matches!(f.surface(), Surface::Cylinder(_)))
            .map(scx_brep::Face::id)
            .collect()
    }

    /// Two bores of one radius from one origin, along X and along Z, are two holes in either
    /// order; one bore cut in two by a slot along it is one hole of two faces.
    #[test]
    fn holes_are_known_by_their_faces() {
        let doc = Document::default();
        let mut plain = PlainCx::new();
        let cx = &mut plain.cx(&doc);
        let foot = block([10.0, -5.0, -5.0], [10.0, 10.0, 25.0], cx);
        let arm = block([-5.0, -5.0, 10.0], [25.0, 10.0, 10.0], cx);
        let mut b = boolean(&foot, &arm, BooleanOp::Union, cx).unwrap().body;
        for along in [Vec3::X, Vec3::Z] {
            let tool = bore(along, cx);
            b = boolean(&b, &tool, BooleanOp::Subtract, cx).unwrap().body;
        }
        let mut asked = round(&b);
        for _ in 0..2 {
            let found = holes(&b, &asked, &[], 1.0);
            let [p, q] = found.as_slice() else {
                panic!("{} holes", found.len())
            };
            assert_eq!(p.frame.origin(), q.frame.origin());
            assert!(p.frame.z().as_vec().dot(q.frame.z().as_vec()).abs() < 1e-12);
            assert!(p.faces.iter().all(|f| !q.faces.contains(f)));
            assert_eq!(p.faces.len() + q.faces.len(), asked.len());
            asked.reverse();
        }
        let plate = block([-10.0, -10.0, 0.0], [20.0, 20.0, 10.0], cx);
        let tool = bore(Vec3::Z, cx);
        let b = boolean(&plate, &tool, BooleanOp::Subtract, cx)
            .unwrap()
            .body;
        let slot = block([-6.0, -1.0, -1.0], [12.0, 2.0, 12.0], cx);
        let b = boolean(&b, &slot, BooleanOp::Subtract, cx).unwrap().body;
        let asked = round(&b);
        assert_eq!(asked.len(), 2);
        let found = holes(&b, &asked, &[], 1.0);
        assert_eq!(found.len(), 1);
        assert_eq!(found.first().unwrap().faces.len(), 2);
    }
}
