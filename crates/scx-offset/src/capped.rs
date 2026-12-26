// Written for solidcorex. Apache-2.0.
//! An open flat that cuts an open dome off (row `PF7214`; Brett, D126, 2026-12-23): a cylinder
//! under a half ball cut off square, hollowed with the ball and the flat both open.
//!
//! The flat meets no wall, only the dome, so no wall's offset has it for an end. What the wall
//! beside the dome runs up to is the outside of the body: its inside goes on past the tangent
//! circle to the ball, or to the flat where that comes first, and leaves a ring of the face it
//! meets, as it does under a whole dome, under a flat open alone, and under a cone band with its
//! flat. That is the body less the cavity of the body with the dome run on over the flat, so the
//! cavity's source is made from the body with the dome run on over it ([`scx_local::ball_run_on`]:
//! the ball's part that its other rim bounds, with the ball's own seam laid on it, so the flat's rim
//! is not left in the way of the wall's new rim), before the faces of [`crate::drop`] go. Decided up
//! front from the faces, for a ball with its poles anywhere (row `PF7666`). The route is the same
//! whichever of the two the wall reaches, so the shell changes smoothly with the height of the cut
//! and not at all with how the dome is split (`crate::shell::one_opening` joins it first).
//!
//! The pin stops the wall at the tangent circle for a cut up to 13.1 of the ball's 15 and runs it
//! on for one at 13.5 (its `a_split_dome_cut_off_below_the_crossing_is_bridged_as_a_whole_one`,
//! solidcraft#34154, asserts the first at 12).

use std::collections::{BTreeMap, BTreeSet};

use scx_brep::op::Cx;
use scx_brep::{Brep, Changes, FaceId, FaceSide};
use scx_surface::Surface;

use crate::error::OffsetError;
use crate::extinct::one_sided;

/// A body with its open domes run on over the open flats that cut them off.
#[derive(Clone, Debug)]
pub(crate) struct RunOn {
    pub(crate) body: Brep,
    /// From the body with the flats.
    pub(crate) changes: Changes,
    pub(crate) flats: BTreeSet<FaceId>,
    /// The domes: what the cavity keeps of one need not lie on what the body has of it, which
    /// ends at the flat.
    pub(crate) domes: BTreeSet<FaceId>,
}

/// `body` with each dome of `opened` run on over the plane faces of `opened` that cut it off, where
/// what is then left of the dome's rims is one circle; `None` where there is none.
///
/// # Errors
///
/// [`OffsetError::Local`] naming the dome, where one so taken could not be written whole: the
/// wall under it would else stop short of the outside of the body without a word.
pub(crate) fn run_on(
    body: &Brep,
    opened: &BTreeSet<FaceId>,
    cx: &Cx<'_>,
) -> Result<Option<RunOn>, OffsetError> {
    let mut domes: BTreeMap<FaceId, BTreeSet<FaceId>> = BTreeMap::new();
    for &f in opened {
        if let Some(dome) = dome_of(body, f, opened) {
            domes.entry(dome).or_default().insert(f);
        }
    }
    let mut out: Option<RunOn> = None;
    for (dome, flats) in domes {
        let now = out.as_ref().map_or(body, |o| &o.body);
        let ran = scx_local::ball_run_on(now, dome, &flats, cx).map_err(OffsetError::Local)?;
        let Some((made, changes)) = ran else {
            continue;
        };
        out = Some(match out {
            None => RunOn {
                body: made,
                changes,
                flats,
                domes: BTreeSet::from([dome]),
            },
            Some(mut before) => {
                before.flats.extend(flats);
                before.domes.insert(dome);
                RunOn {
                    changes: before.changes.then(changes, &made, |o| o),
                    body: made,
                    flats: before.flats,
                    domes: before.domes,
                }
            }
        });
    }
    Ok(out)
}

/// The dome that the plane face `flat` cuts off: the one face of `opened` beside every edge of
/// it, a sphere's with the material on the ball's own side.
fn dome_of(body: &Brep, flat: FaceId, opened: &BTreeSet<FaceId>) -> Option<FaceId> {
    let face = body.face(flat)?;
    if !matches!(face.surface(), Surface::Plane(_)) || face.loops().len() != 1 {
        return None;
    }
    let mut found: Option<FaceId> = None;
    for u in face.uses() {
        let mut others = u.edge().fins().map(|n| n.face).filter(|&f| f != flat);
        let dome = others.next()?;
        if others.next().is_some() || found.is_some_and(|d| d != dome) {
            return None;
        }
        found = Some(dome);
    }
    let dome = found.filter(|d| opened.contains(d) && one_sided(body, *d))?;
    let ball = body.face(dome)?;
    // the sphere's natural normal points away from its centre: the material behind it
    let holds = ball.shell(FaceSide::Back).region().is_solid();
    (matches!(ball.surface(), Surface::Sphere(_)) && holds).then_some(dome)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use std::collections::BTreeSet;

    use scx_boolean::{BooleanOp, Tool, boolean, split_faces};
    use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
    use scx_brep::record::{EdgeGeom, EdgeShape, VertexRecord};
    use scx_brep::{Brep, Document, FaceId, FaceSide, Located, Locus, VertexId};
    use scx_curve::{Curve, Line};
    use scx_local::{LocalDefect, LocalError};
    use scx_num::budget::Stop;
    use scx_num::extent1d::Extent1d;
    use scx_num::frame::Frame;
    use scx_num::units::Length;
    use scx_num::vector3d::{Point3, Vec3};
    use scx_surface::{Plane, Surface};

    use crate::error::OffsetError;
    use crate::join::Join;

    fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
    }

    /// A cylinder of radius 5 from z = 0 to 10, a ball of radius 5 on each end, cut off flat at
    /// z = -2 and 12.
    fn two_domes() -> Brep {
        let mm = Length::from_mm;
        let up = |x: f64, y: f64, z: f64| Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X);
        with_cx(|cx| {
            let mut body = scx_make::cylinder(&up(0.0, 0.0, 0.0).unwrap(), mm(5.0), mm(10.0), cx)
                .unwrap()
                .body;
            for z in [0.0, 10.0] {
                let ball = scx_make::sphere(&up(0.0, 0.0, z).unwrap(), mm(5.0), cx).unwrap();
                body = boolean(&body, &ball.body, BooleanOp::Union, cx)
                    .unwrap()
                    .body;
            }
            for z in [-22.0, 12.0] {
                let past = up(-20.0, -20.0, z).unwrap();
                let past = scx_make::block(&past, [40.0, 40.0, 20.0].map(mm), cx).unwrap();
                body = boolean(&body, &past.body, BooleanOp::Subtract, cx)
                    .unwrap()
                    .body;
            }
            body
        })
    }

    /// `body` with a wire standing 1 off the flat `flat`, out from a vertex of its rim.
    fn with_wire(body: &Brep, flat: FaceId) -> Brep {
        let foot = body.face(flat).unwrap().uses().next().unwrap();
        with_wire_at(body, flat, foot.edge().start().id())
    }

    /// `body` with a wire 1 long out from the vertex `foot` of its face `on`, along z.
    fn with_wire_at(body: &Brep, on: FaceId, foot: VertexId) -> Brep {
        let face = body.face(on).unwrap();
        let side = [FaceSide::Front, FaceSide::Back]
            .into_iter()
            .find(|&s| !face.shell(s).region().is_solid())
            .unwrap();
        let shell = face.shell(side).id();
        let foot = body.vertex(foot).unwrap();
        let (from, at) = (foot.id(), foot.point());
        let out = if at.z > 0.0 { Vec3::Z } else { -Vec3::Z };
        let mut draft = body.edit();
        let to = draft.add_vertex(VertexRecord::new(at + out)).unwrap();
        let wire = EdgeShape::Curve {
            curve: Curve::Line(Line::new(at, out).unwrap()),
            interval: Extent1d::new(0.0, 1.0).unwrap(),
        };
        let wire = draft.add_edge(EdgeGeom::new(wire, [from, to])).unwrap();
        draft.shell_mut(shell).unwrap().wires.push(wire);
        draft.finish(&Document::default()).unwrap().0
    }

    /// Two domes, each cut off by its own flat: both are run on. With a wire on the rim of the
    /// second's flat its cap is taken by the same tests, but the rim's vertex cannot go: the
    /// error names that dome, after the first was written, and the shell gives the error too.
    #[test]
    fn a_second_dome_that_cannot_be_run_on_is_named() {
        let body = two_domes();
        let open: BTreeSet<FaceId> = body
            .faces()
            .filter(|f| matches!(f.surface(), Surface::Sphere(_) | Surface::Plane(_)))
            .map(scx_brep::Face::id)
            .collect();
        assert_eq!(open.len(), 4);
        let on = with_cx(|cx| super::run_on(&body, &open, cx))
            .unwrap()
            .unwrap();
        assert_eq!((on.domes.len(), on.flats.len()), (2, 2));

        let second = *on.domes.last().unwrap();
        let flat = on
            .flats
            .iter()
            .copied()
            .find(|&f| super::dome_of(&body, f, &open) == Some(second))
            .unwrap();
        let held = with_wire(&body, flat);
        let names = |e: &OffsetError| {
            matches!(e, OffsetError::Local(LocalError::Defect(LocalDefect::Cap { face, cause }))
                if *face == second && matches!(**cause, LocalDefect::Finish(_)))
        };
        let e = with_cx(|cx| super::run_on(&held, &open, cx)).unwrap_err();
        assert!(names(&e), "{e:?}");
        assert_eq!(e.loci()[0], Locus::Entity(second.into()));
        let asked: Vec<FaceId> = open.iter().copied().collect();
        let wall = Length::from_mm(-1.0);
        let e = with_cx(|cx| crate::shell(&held, &asked, wall, Join::Extend, cx)).unwrap_err();
        assert!(names(&e), "{e:?}");
    }

    /// A dome in quarters is taken to be joined whole (`crate::shell::one_opening`). A wire from the
    /// corner where the four meet holds it on the joined face, and the body does not finish: that is
    /// the shell's error, and the pieces are not shelled apart after it.
    #[test]
    fn a_split_dome_that_cannot_be_joined_after_all_is_an_error() {
        let mm = Length::from_mm;
        let at = |z: f64| Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap();
        let mut body = with_cx(|cx| {
            let rod = scx_make::cylinder(&at(0.0), mm(5.0), mm(10.0), cx).unwrap();
            let ball = scx_make::sphere(&at(10.0), mm(5.0), cx).unwrap();
            boolean(&rod.body, &ball.body, BooleanOp::Union, cx)
                .unwrap()
                .body
        });
        let domes = |b: &Brep| -> Vec<FaceId> {
            b.faces()
                .filter(|f| matches!(f.surface(), Surface::Sphere(_)))
                .map(scx_brep::Face::id)
                .collect()
        };
        for (p, n) in [
            (Point3::new(0.3, 0.0, 0.0), Vec3::X),
            (Point3::new(0.0, 0.2, 0.0), Vec3::Y),
        ] {
            let plane = Plane::new(Frame::new(p, n, Vec3::Z).unwrap());
            let tool = [Tool::Surface(&Surface::Plane(plane))];
            body = with_cx(|cx| split_faces(&body, &domes(&body), &tool, cx))
                .unwrap()
                .body;
        }
        let open = domes(&body);
        let shelled = |b: &Brep| with_cx(|cx| crate::shell(b, &open, mm(-1.0), Join::Extend, cx));
        assert!(shelled(&body).is_ok());

        let corner = (body.vertices())
            .find(|v| (v.point().x - 0.3).abs() < 1e-9 && (v.point().y - 0.2).abs() < 1e-9)
            .unwrap();
        let on = corner
            .edges()
            .flat_map(scx_brep::Edge::fins)
            .next()
            .unwrap()
            .face;
        let held = with_wire_at(&body, on, corner.id());
        let e = shelled(&held).unwrap_err();
        assert!(
            matches!(
                e,
                OffsetError::Local(LocalError::Defect(LocalDefect::Finish(_)))
            ),
            "{e:?}"
        );
    }
}
