// Written for solidcorex. Apache-2.0.
//! The pin's #34763 (solidcraft#32208): a cone (base radius 15, height 20, apex up) whose apex
//! sits 2e-5 or 5e-5 inside a block's underside, joined to and met with the block, at sizes 1
//! and 1000. The underside cuts the cone in a circle of radius `r = 15/20 d`; the tip above it is
//! `pi/3 r^2 d`. Joined: the block and the cone less the tip, 8 faces,
//! 15 edges (the block's 12, two circles, the cone's seam) and 10 vertices. Met: the tip, 2 of
//! each, and in scx's records a third edge, the collapsed one that marks the cone's pole at the
//! apex.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;
use core::fmt::Write;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape};
use scx_check::{Class, Scope};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{block, cone};

fn mm(v: f64) -> Length {
    Length::from_mm(v)
}

fn at(o: [f64; 3]) -> Frame {
    Frame::new(Point3::new(o[0], o[1], o[2]), Vec3::Z, Vec3::X).unwrap()
}

/// `op`'s faces, edges with a curve, collapsed edges and vertices, its volume, and what is wrong with it: a finding of the
/// Full check, or a recorded accuracy over twice the body's resolution (the pin's bound on an
/// edge's tolerance; it gave the circle 9.79e-5).
fn run(a: &Brep, b: &Brep, op: BooleanOp) -> Result<([usize; 4], f64, String), String> {
    let doc = Document::default();
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let body = boolean(a, b, op, &mut cx)
        .map_err(|e| format!("{e:?}"))?
        .body;
    let collapsed = body
        .edges()
        .filter(|e| *e.shape() == EdgeShape::Collapsed)
        .count();
    let counts = [
        body.faces().count(),
        body.edges().count() - collapsed,
        collapsed,
        body.vertices().count(),
    ];
    let mut wrong = String::new();
    let report = scx_check::check(&body, &mut cx, Scope::Full).map_err(|e| format!("{e:?}"))?;
    if !report.is_clean() || report.class != Class::Solid {
        wrong = format!("{report:?}").chars().take(600).collect();
    }
    // `None` is within the resolution
    let most = 2.0 * body.resolution().zone().mm();
    let edges = body.edges().filter_map(scx_brep::Edge::accuracy);
    let uses = body
        .faces()
        .flat_map(scx_brep::Face::uses)
        .filter_map(scx_brep::Use::bound);
    let vertices = body.vertices().filter_map(scx_brep::Vertex::accuracy);
    for r in edges.chain(uses).chain(vertices) {
        let acc = r.acc.length().mm();
        if acc > most {
            let _ = write!(wrong, " accuracy {acc:e} over {most:e}");
        }
    }
    let volume = scx_mass::volume(
        &body,
        scx_mass::RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .map_err(|e| format!("volume: {e:?}"))?
    .value;
    Ok((counts, volume, wrong))
}

fn moved(b: &Brep, map: &Affine) -> Brep {
    let doc = Document::with_resolution(b.resolution());
    let mut d = b.edit();
    d.transform(map, &doc).unwrap();
    d.finish(&doc).map(|(b, _)| b).unwrap()
}

/// The issue's exact rotation, its axes' images, moved by `to`.
fn turned(to: [f64; 3]) -> Affine {
    let t = 1.0 / 3.0;
    Affine::from_axes(
        Vec3::new(t, 2.0 * t, -2.0 * t),
        Vec3::new(2.0 * t, t, 2.0 * t),
        Vec3::new(2.0 * t, -2.0 * t, -t),
        Point3::new(to[0], to[1], to[2]),
    )
}

#[test]
fn a_cones_tip_a_hair_inside_a_face_is_joined_and_met() {
    let doc = Document::default();
    let poses = [
        ("as built", None),
        ("turned", Some(turned([0.0; 3]))),
        ("turned far", Some(turned([1e5, -2e5, 5e4]))),
    ];
    let mut failures = Vec::new();
    for s in [1.0, 1000.0] {
        for d in [2e-5, 5e-5] {
            for (pose, map) in &poses {
                let (r0, h) = (15.0 * s, 20.0 * s);
                let mut c = cone(
                    &at([30.0 * s, 20.0 * s, 0.0]),
                    [mm(r0), mm(0.0)],
                    mm(h),
                    &doc,
                )
                .unwrap()
                .body;
                let size = [60.0 * s, 40.0 * s, 25.0 * s];
                let mut b = block(&at([0.0, 0.0, h - d]), size.map(mm), &doc)
                    .unwrap()
                    .body;
                if let Some(map) = map {
                    (c, b) = (moved(&c, map), moved(&b, map));
                }
                let r = r0 / h * d;
                let tip = PI / 3.0 * r * r * d;
                let whole = size.iter().product::<f64>() + PI / 3.0 * r0 * r0 * h - tip;
                for (op, counts, want) in [
                    (BooleanOp::Union, [8, 15, 0, 10], whole),
                    (BooleanOp::Intersect, [2, 2, 1, 2], tip),
                ] {
                    let got = run(&c, &b, op);
                    match got {
                        Ok((n, v, f))
                            if n == counts
                                && f.is_empty()
                                && v > 0.0
                                && (v - want).abs() <= 1e-6 * want => {}
                        got => failures
                            .push(format!("{s} {d:e} {pose} {op:?}: {got:?}, want {want:e}")),
                    }
                }
            }
        }
    }
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}

/// PF9299: what a cone's tip `2e-5` inside a face leaves in common with the block is a cone two
/// resolutions high on a disc of radius `1.5e-5`: each ray passes within coincidence of the
/// disc's rim, so the Full check states that it did not settle which way the shell faces, and
/// finds nothing. The body is clean, and is not said to be proved.
#[test]
fn a_cone_s_tip_two_resolutions_deep_owes_its_side() {
    use scx_num::cert::Owed;
    let doc = Document::default();
    let c = cone(&at([30.0, 20.0, 0.0]), [mm(15.0), mm(0.0)], mm(20.0), &doc).unwrap();
    let b = block(
        &at([0.0, 0.0, 20.0 - 2e-5]),
        [60.0, 40.0, 25.0].map(mm),
        &doc,
    )
    .unwrap();
    let (mut scratch, stop, settings) = (Scratch::new(), Stop::new(), Settings::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let tip = boolean(&c.body, &b.body, BooleanOp::Intersect, &mut cx).unwrap();
    let found = scx_check::check(&tip.body, &mut cx, Scope::Full).unwrap();
    assert!(found.is_clean(), "{found:?}");
    assert!(!found.is_proved(), "{found:?}");
    assert!(
        found.unchecked.iter().any(|(_, o)| *o == Owed::ShellFacing),
        "{found:?}"
    );
}
