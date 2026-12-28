// Written for solidcorex. Apache-2.0.
//! A wall moved a little along its own axis off the round about its mouth, all but the planes held as
//! nets and geometry promotion disabled (row `PF9882`): the round stands as the plain face it is, and the
//! wall meets it on the round's own side of the old rim, or the move is refused. The body is the solid of revolution of the
//! moved wall and the standing round, whose volume is known in closed form.
use scx_num::{fmath::asin, vector3d::sqrt};
use std::f64::consts::PI;
use std::sync::Arc;

use super::{
    Affine, BlendAsk, Brep, Budget, Cx, Document, Motion, Point3, Scratch, Section, Size, Stop,
    Surface, Vec3, direct, mm,
};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{NoTrace, Proofs, Settings};
use scx_num::frame::Frame;

const ROUND: f64 = 0.3;

/// The wall turned about the y axis: a ball of 5 about y = 8, or a cone from y = 3 on, its radius
/// growing by `slope` with y.
#[derive(Clone, Copy, Debug)]
enum Wall {
    Ball,
    Cone { foot: f64, slope: f64 },
}

fn tool(wall: Wall, axis: Vec3, cx: &mut Cx<'_>) -> Brep {
    let axis = *axis.normalized().unwrap();
    let side = if axis.x.abs() < 0.9 { Vec3::X } else { Vec3::Y };
    let side = *(side - axis * side.dot(axis)).normalized().unwrap();
    match wall {
        Wall::Ball => {
            let at = Frame::new(Point3::new(0., 8., 0.), axis, side).unwrap();
            scx_make::sphere(&at, mm(5.), cx).unwrap().body
        }
        Wall::Cone { foot, slope } => {
            let at = Frame::new(Point3::new(0., 3., 0.), Vec3::Y, Vec3::X).unwrap();
            let radii = [mm(foot), mm(foot + 11. * slope)];
            scx_make::cone(&at, radii, mm(11.), cx).unwrap().body
        }
    }
}

/// The volume of the block with the wall moved by `d` along y while the round stands: `boss` stands on
/// the block's top, else the wall is a pocket's.
fn standing(wall: Wall, boss: bool, d: f64) -> f64 {
    let out = if boss { 1. } else { -1. };
    let mid = 10. + out * ROUND;
    // The round's middle line, and the way from the wall square to it, `(radius, y)`.
    let (ring, [nr, ny]) = match wall {
        Wall::Ball => {
            let (reach, up) = (5. + ROUND, mid - 8.);
            let ring = sqrt(reach * reach - up * up);
            (ring, [ring / reach, up / reach])
        }
        Wall::Cone { foot, slope } => {
            let long = sqrt(1. + slope * slope);
            (
                foot + slope * (mid - 3.) + ROUND * long,
                [1. / long, -slope / long],
            )
        }
    };
    // How far the moved wall stands past the round, square to the two, and their meeting on the
    // side of the block's top: off the foot of the round's middle on the wall, along the wall.
    let (gap, [er, ey]) = match wall {
        Wall::Ball => {
            let up = mid - 8. - d;
            let apart = sqrt(ring * ring + up * up);
            // from the round's middle to the chord the two circles share
            let to = (apart * apart + ROUND * ROUND - 25.) / (2. * apart);
            (to, [ring / apart, up / apart])
        }
        Wall::Cone { .. } => (ROUND + d * ny, [nr, ny]),
    };
    let half = sqrt(ROUND * ROUND - gap * gap);
    // Along the wall toward the block's top: down for a boss, up for a pocket.
    let meet = mid - gap * ey - out * half * er;
    let arc = |z: f64| {
        let high = sqrt((ROUND * ROUND - z * z).max(0.));
        let turn = z * high + ROUND * ROUND * asin((z / ROUND).clamp(-1., 1.));
        (ring * ring + ROUND * ROUND) * z - z * z * z / 3. - ring * turn
    };
    let side = |y: f64| match wall {
        Wall::Ball => {
            let z = y - 8. - d;
            25. * z - z * z * z / 3.
        }
        Wall::Cone { foot, slope } => {
            let r = foot + slope * (y - d - 3.);
            r * r * r / (3. * slope)
        }
    };
    let round = (arc(meet - mid) - arc(10. - mid)) * out;
    let far = match (wall, boss) {
        (Wall::Ball, true) => 13. + d,
        (Wall::Ball, false) => 3. + d,
        (Wall::Cone { .. }, true) => 14.,
        (Wall::Cone { .. }, false) => 3.,
    };
    let walled = (side(far) - side(meet)) * out;
    8000. + out * PI * (round + walled)
}

fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        scx_mass::RelAccuracy::new(1e-11).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The body with every face but the planes held as the net of its own part of its surface.
fn on_nets(body: &Brep, doc: Document) -> Brep {
    let mut draft = body.edit();
    for f in body.faces() {
        if !matches!(f.surface(), Surface::Plane(_)) {
            let net = f.surface().to_nurbs(&f.uv_box().unwrap()).unwrap();
            draft.face_mut(f.id()).unwrap().surface = Surface::Nurbs(Arc::new(net));
        }
    }
    draft.finish(&doc).unwrap().0
}

/// The volume built, its check clean, less that of the body whose round stands; or the refusal.
/// `far` turns the part and puts it 9 m off first; `whole` takes each surface's whole net, not that of
/// the face's own part.
fn moved(
    wall: Wall,
    axis: Vec3,
    (boss, far, whole): (bool, bool, bool),
    d: f64,
) -> Result<f64, String> {
    let (doc, stop, mut sc) = (Document::default(), Stop::new(), Scratch::new());
    let set = Settings::new()
        .with_proofs(Proofs::Sample)
        .with_geometry_promotion_disabled(true);
    let cx = &mut Cx::new(&doc, &set, &mut sc, &stop, &NoTrace);
    let at = Frame::new(Point3::new(-10., -10., -10.), Vec3::Z, Vec3::X).unwrap();
    let block = scx_make::block(&at, [mm(20.); 3], cx).unwrap().body;
    let op = if boss {
        BooleanOp::Union
    } else {
        BooleanOp::Subtract
    };
    let part = boolean(&block, &tool(wall, axis, cx), op, cx).unwrap().body;
    let side = part
        .faces()
        .find(|f| !matches!(f.surface(), Surface::Plane(_)))
        .unwrap()
        .id();
    let top = |p: Point3| (p.y - 10.).abs() < 1e-9;
    let mut edges: Vec<_> = part
        .face(side)
        .unwrap()
        .uses()
        .map(scx_brep::Use::edge)
        .filter(|e| top(e.start().point()) && top(e.end().point()))
        .map(scx_brep::Edge::id)
        .collect();
    edges.sort();
    edges.dedup();
    let ask = BlendAsk {
        edges,
        size: Size::Radius(mm(ROUND)),
        section: Section::Circle,
    };
    let mut part = scx_blend::blend(&part, &[ask], cx).unwrap().done.body;
    let turn = Affine::rotation(Point3::ORIGIN, Vec3::new(0.48, 0.6, 0.64), 1.07).unwrap();
    if far {
        let mut draft = part.edit();
        draft.transform(&turn, &doc).unwrap();
        let off = Affine::translation(Vec3::new(5000., -3000., 7000.));
        draft.transform(&off, &doc).unwrap();
        part = draft.finish(&doc).unwrap().0;
    }
    let nets = if whole {
        scx_bodyq::nurbs_twin(&part, &[]).unwrap().body
    } else {
        on_nets(&part, doc)
    };
    assert!((volume(&nets) - standing(wall, boss, 0.)).abs() < 2e-5);
    let up = Vec3::new(0., d, 0.);
    let by = Motion::Translate(if far { turn.apply_vec(up) } else { up });
    let done = direct::move_faces(&nets, &[side], by, cx).map_err(|e| format!("{e:?}"))?;
    let check = scx_check::check(&done.body, cx, scx_check::Scope::Full).unwrap();
    assert!(check.is_clean(), "{:?} {:?}", check.list, check.undecided);
    Ok(volume(&done.body) - standing(wall, boss, d))
}

/// The standing body to its volume, or a refusal by name: never the body with the wall's other
/// meeting with the round, past the old rim.
fn stands_or_refused(what: &str, got: Result<f64, String>) {
    match got {
        Ok(off) => assert!(off.abs() < 2e-5, "{what}: off by {off:e}"),
        Err(e) => assert!(e.contains("Refused(Replace(GapDoesNotClose"), "{what}: {e}"),
    }
}

#[test]
fn a_cone_moved_off_a_standing_round_never_meets_it_past_the_rim() {
    for (far, boss, d) in [
        (false, false, 0.002),
        (false, false, 0.05),
        (false, true, 0.05),
        (true, false, 0.01),
        (true, true, 0.01),
    ] {
        let (foot, slope, d) = if boss { (5., -0.2, d) } else { (3., 0.2, -d) };
        let got = moved(Wall::Cone { foot, slope }, Vec3::Y, (boss, far, false), d);
        stands_or_refused(&format!("boss {boss} far {far} {d}"), got);
    }
}

#[test]
fn a_ball_moved_off_a_standing_round_never_meets_it_past_the_rim() {
    for d in [0.01, 0.09] {
        let got = moved(Wall::Ball, Vec3::Z, (true, true, false), d);
        stands_or_refused(&format!("{d}"), got);
    }
}

#[test]
fn a_leaning_balls_whole_net_meets_the_standing_round_on_the_rounds_side() {
    let lean = Vec3::new(1., 2., 3.);
    for (boss, d) in [(false, 0.01), (true, 0.05)] {
        let off = moved(Wall::Ball, lean, (boss, false, true), d).unwrap();
        assert!(off.abs() < 1e-9, "boss {boss} {d}: off by {off:e}");
    }
}
