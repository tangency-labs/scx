// Written for solidcorex. Apache-2.0.
//! Row `PF9998`: a Boolean leaves a solid that takes no part in it as it was, to the bit. A Boolean
//! writes its result's nets that are planes, cones, cylinders or balls as those (row `PF4669`); it
//! did so to every solid of the body, so one far from the tool lost its nets, and history told each
//! of its faces as changed.
//!
//! From plain values, all on nets: a 20 x 20 x 10 block that a tool works on; a cylinder of radius
//! 3, a cone frustum and a 4 mm cube beside it, which none reaches.

#![allow(clippy::unwrap_used, clippy::panic)]

use std::collections::BTreeSet;

use scx_bodyq::{nurbs_twin, nurbs_twin_of};
use scx_boolean::{BooleanOp, NoItems, boolean};
use scx_brep::op::{Cx, Done, NoTrace, Proofs, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Changes, Document, FaceId, Origin};
use scx_num::budget::Stop;
use scx_num::cert::{Basis, Owed};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_testkit::bodies::made;

fn at(x: f64, y: f64, z: f64) -> Frame {
    Frame::new(Point3::new(x, y, z), Vec3::Z, Vec3::X).unwrap()
}

/// A block from its corner `o`.
fn block(o: [f64; 3], size: [f64; 3]) -> Brep {
    let f = at(o[0], o[1], o[2]);
    made::block(&f, size.map(Length::from_mm), &Document::default())
        .unwrap()
        .body
}

fn run(a: &Brep, b: &Brep, op: BooleanOp, proofs: Proofs, promotes: bool) -> Done<NoItems> {
    let doc = Document::default();
    let settings = Settings::new()
        .with_proofs(proofs)
        .with_geometry_promotion_disabled(!promotes);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, op, &mut cx).unwrap()
}

fn done(a: &Brep, b: &Brep, op: BooleanOp, proofs: Proofs, promotes: bool) -> (Brep, Changes) {
    let done = run(a, b, op, proofs, promotes);
    (done.body, done.changes)
}

fn union(a: &Brep, b: &Brep) -> Brep {
    done(a, b, BooleanOp::Union, Proofs::Prove, true).0
}

fn net(b: &Brep) -> Brep {
    nurbs_twin(b, &[]).unwrap().body
}

fn is_net(b: &Brep, f: FaceId) -> bool {
    matches!(b.face(f).unwrap().surface(), Surface::Nurbs(_))
}

/// The cylinder, the frustum and the cube, clear of the block and of each other.
fn beside() -> Brep {
    let mm = Length::from_mm;
    let doc = Document::default();
    let rod = made::cylinder(&at(40.0, 0.0, 0.0), mm(3.0), mm(9.0), &doc).unwrap();
    let cone = made::cone(&at(60.0, 0.0, 0.0), [mm(4.0), mm(2.0)], mm(5.0), &doc).unwrap();
    union(
        &union(&rod.body, &cone.body),
        &block([0.0, 50.0, 0.0], [4.0; 3]),
    )
}

/// What of `was`, the faces of `body`, their edges and corners, is not in `out` to the bit under its
/// own id, or is told of in `changes`.
fn changed(body: &Brep, was: &BTreeSet<FaceId>, out: &Brep, changes: &Changes) -> Vec<String> {
    let mut wrong = Vec::new();
    for &f in was {
        let face = body.face(f).unwrap();
        if !out.face(f).is_some_and(|g| face.same_content(g)) {
            wrong.push(format!("{f:?} is another"));
        }
        if changes.faces.kept(f) != [f] || changes.faces.touch(f).is_some() {
            wrong.push(format!("{f:?} is told as changed"));
        }
        for u in face.uses() {
            let e = u.edge();
            if !out.edge(e.id()).is_some_and(|g| e.same_content(g)) {
                wrong.push(format!("{:?} is another", e.id()));
            }
            if changes.edges.kept(e.id()) != [e.id()] || changes.edges.touch(e.id()).is_some() {
                wrong.push(format!("{:?} is told as changed", e.id()));
            }
            for v in e.ends() {
                let p = body.vertex(v).unwrap().point();
                if out.vertex(v).map(scx_brep::Vertex::point) != Some(p)
                    || changes.vertices.kept(v) != [v]
                    || changes.vertices.touch(v).is_some()
                {
                    wrong.push(format!("{v:?} is another"));
                }
            }
        }
    }
    wrong
}

#[test]
fn a_solid_no_tool_reaches_keeps_its_records_and_history() {
    let part = net(&union(&block([0.0; 3], [20.0, 20.0, 10.0]), &beside()));
    let (own, others): (Vec<_>, Vec<_>) = part.faces().partition(|f| {
        let b = f.bounding_box().unwrap();
        b.max().x < 21.0 && b.max().y < 21.0
    });
    assert_eq!((own.len(), others.len()), (6, 3 + 3 + 6));
    let others: BTreeSet<FaceId> = others.iter().map(|f| f.id()).collect();
    let tools = [
        ("across a corner", block([18.0, 18.0, 8.0], [6.0; 3])),
        // it touches no face of the block: a cavity, and the block takes part all the same
        ("closed in the block", block([8.0, 8.0, 3.0], [4.0; 3])),
    ];
    let mut wrong = Vec::new();
    for (tool_name, tool) in &tools {
        for op in [BooleanOp::Subtract, BooleanOp::Union] {
            for proofs in [Proofs::Prove, Proofs::Sample] {
                for promotes in [true, false] {
                    let what = format!("{tool_name}, {op:?}, {proofs:?}, promotes {promotes}");
                    let (out, changes) = done(&part, tool, op, proofs, promotes);
                    for w in changed(&part, &others, &out, &changes) {
                        wrong.push(format!("{what}: {w}"));
                    }
                    // the block takes part in all but a union that swallows the tool whole
                    let swallowed = op == BooleanOp::Union && *tool_name != "across a corner";
                    let nets = own.iter().filter(|f| is_net(&out, f.id())).count();
                    let want = if promotes && !swallowed { 0 } else { 6 };
                    if nets != want {
                        wrong.push(format!("{what}: {nets} of the block's faces are nets"));
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// The rule asks nothing of which operand a solid came with.
#[test]
fn two_solids_apart_are_joined_as_they_were_either_way_round() {
    let (a, b) = (net(&block([0.0; 3], [20.0, 20.0, 10.0])), net(&beside()));
    for (a, b) in [(&a, &b), (&b, &a)] {
        let (out, changes) = done(a, b, BooleanOp::Union, Proofs::Prove, true);
        assert_eq!(out.faces().len(), 18);
        let own = a.faces().map(scx_brep::Face::id).collect();
        assert_eq!(changed(a, &own, &out, &changes), Vec::<String>::new());
        for f in b.faces() {
            let from = |o: &Origin| matches!(o, Origin::Operand(_, e) if *e == f.id().into());
            let now: Vec<_> = (changes.faces.created.iter())
                .filter(|(_, os)| os.iter().any(from))
                .collect();
            let [(g, _)] = now[..] else {
                panic!("{:?} is in {} faces", f.id(), now.len());
            };
            assert!(f.same_surface(out.face(*g).unwrap()), "{:?}", f.id());
        }
    }
}

/// How many of the faces of `b` that `on` picks by their boxes' ends are nets, and how many there are.
fn nets(b: &Brep, on: impl Fn(Point3, Point3) -> bool) -> [usize; 2] {
    let on: Vec<FaceId> = (b.faces())
        .filter(|f| f.bounding_box().is_some_and(|b| on(b.min(), b.max())))
        .map(scx_brep::Face::id)
        .collect();
    [on.iter().filter(|f| is_net(b, **f)).count(), on.len()]
}

/// One the tool only touches takes part, though the cut leaves it whole: its nets are written as
/// the planes they are, as they were before the row.
#[test]
fn a_solid_the_tool_only_touches_takes_part() {
    let part = net(&union(
        &block([0.0; 3], [20.0, 20.0, 10.0]),
        &block([30.0, 0.0, 0.0], [6.0; 3]),
    ));
    let cube = |a: Point3, _: Point3| a.x > 29.0;
    for (what, tool) in [
        (
            "flush on its side",
            block([15.0, 1.0, 1.0], [15.0, 4.0, 4.0]),
        ),
        (
            "flush over its side",
            block([15.0, -1.0, -1.0], [15.0, 9.0, 9.0]),
        ),
        ("along an edge", block([15.0, 1.0, 6.0], [15.0, 4.0, 3.0])),
        ("at a corner", block([15.0, 6.0, 6.0], [15.0, 4.0, 3.0])),
    ] {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let (out, _) = done(&part, &tool, BooleanOp::Subtract, proofs, true);
            assert_eq!(out.lumps().count(), 2, "{what}");
            let [left, of] = nets(&out, cube);
            assert!(
                of >= 6 && left == 0,
                "{what}, {proofs:?}: {left} of {of} are nets"
            );
            let (out, _) = done(&part, &tool, BooleanOp::Subtract, proofs, false);
            let [left, of] = nets(&out, cube);
            assert_eq!(left, of, "{what}, {proofs:?}, promotion off");
        }
    }
}

/// A cavity goes with the solid it is in, and a solid standing in the cavity is one of its own.
#[test]
fn a_cavity_takes_part_with_its_solid_and_an_island_in_it_does_not() {
    let hollow = |x: f64| {
        let cut = |a: &Brep, b: &Brep| done(a, b, BooleanOp::Subtract, Proofs::Prove, true).0;
        let shell = cut(
            &block([x, 0.0, 0.0], [20.0; 3]),
            &block([x + 4.0, 4.0, 4.0], [12.0; 3]),
        );
        union(&shell, &block([x + 8.0, 8.0, 8.0], [4.0; 3]))
    };
    let part = net(&union(&hollow(0.0), &hollow(50.0)));
    let tool = block([18.0, 18.0, 18.0], [6.0; 3]);
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let (out, changes) = done(&part, &tool, BooleanOp::Subtract, proofs, true);
        assert_eq!(out.lumps().count(), 4);
        let island = |a: Point3, b: Point3| {
            a.x > 7.0 && b.x < 13.0 && a.y > 7.0 && b.y < 13.0 && a.z > 7.0 && b.z < 13.0
        };
        assert_eq!(nets(&out, island), [6, 6], "the island");
        assert_eq!(
            nets(&out, |a, b| a.x < 40.0 && !island(a, b)),
            [0, 6 + 3 + 6]
        );
        let far = (part.faces())
            .filter(|f| f.bounding_box().unwrap().min().x > 40.0)
            .map(scx_brep::Face::id)
            .collect::<BTreeSet<_>>();
        assert_eq!(far.len(), 18);
        assert_eq!(changed(&part, &far, &out, &changes), Vec::<String>::new());
    }
}

/// A block a ring only grazes, by a lens under the resolution whose deepest point is off the face's
/// rim: the lens is left out, nothing of the ring is in the result, and the block was touched all the
/// same. So it is where the ring passes the rim within the resolution and cuts no lens off (its
/// equator and the rim meet at a point that no edge of the result has). At 0.02 beside the touch the
/// ring is 3.6e-5 off, clear of the block.
#[test]
fn a_block_a_ring_grazes_beside_its_rim_takes_part() {
    let mm = Length::from_mm;
    let doc = Document::default();
    for turn in [0.0_f64, 0.4] {
        let x = Vec3::new(fmath::cos(turn), fmath::sin(turn), 0.0);
        let f = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, x).unwrap();
        let ring = made::torus(&f, mm(4.0), mm(1.5), &doc).unwrap().body;
        for (off, d, left) in [
            (1e-3, 1e-7, 0),
            (4e-3, 3e-6, 0),
            (2e-3, 1e-7, 0),
            (1e-2, 3e-6, 0),
            (2e-2, 1e-7, 1),
        ] {
            let b = block([5.5 - d, off, -0.3], [1.0, 0.6, 0.6]);
            let far: Vec<FaceId> = (b.faces())
                .filter(|f| f.bounding_box().unwrap().min().x > 6.0)
                .map(scx_brep::Face::id)
                .collect();
            assert_eq!(far.len(), 1);
            let part = nurbs_twin_of(&b, &far).unwrap().body;
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let (out, _) = done(&part, &ring, BooleanOp::Subtract, proofs, true);
                assert_eq!(out.faces().len(), 6);
                let nets = out.faces().filter(|f| is_net(&out, f.id())).count();
                assert_eq!(nets, left, "off {off}, {d} deep, {proofs:?}, turned {turn}");
            }
        }
    }
}

/// A block standing in a notch of another, their tops in one plane and nothing touching: the tool
/// takes the standing one's top corner, its own top in that plane too, inside the box of the notched
/// one's top and off the face. Under Sample that is decided by samples on the notched one's faces, and
/// the result still says so, on the solid cut or on the body.
#[test]
fn a_solid_flush_with_the_tool_and_clear_of_it_keeps_its_records() {
    let notched = done(
        &block([0.0; 3], [40.0, 40.0, 10.0]),
        &block([20.0, 10.0, -1.0], [21.0, 20.0, 12.0]),
        BooleanOp::Subtract,
        Proofs::Prove,
        true,
    );
    let part = net(&union(&notched.0, &block([25.0, 15.0, 0.0], [10.0; 3])));
    let tool = block([33.0, 18.0, 7.0], [4.0, 4.0, 3.0]);
    let standing = |f: &scx_brep::Face<'_>| {
        f.bounding_box().unwrap().min().x > 24.0
            && f.bounding_box().unwrap().min().y > 14.0
            && f.bounding_box().unwrap().max().y < 26.0
    };
    let others: BTreeSet<FaceId> = (part.faces())
        .filter(|f| !standing(f))
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!((part.faces().len(), others.len()), (16, 10));
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for promotes in [true, false] {
            let made = run(&part, &tool, BooleanOp::Subtract, proofs, promotes);
            let out = &made.body;
            assert_eq!(out.lumps().count(), 2);
            assert_eq!(
                changed(&part, &others, out, &made.changes),
                Vec::<String>::new()
            );
            for owed in [Owed::SurfaceFoot, Owed::SampledRoots] {
                let kind = WarningKind::Decided { owed };
                let said = made.report.warnings.iter().any(|w| w.kind == kind);
                let kept = out.noted().contains(&Basis::Decided { owed });
                assert_eq!([said, kept], [proofs == Proofs::Sample; 2], "{owed:?}");
            }
        }
    }
}
