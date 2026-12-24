// Written for solidcorex. Apache-2.0.
//! The wall under a capsule whose dome is cut off flat, both open (Brett, D126, row PF7214): it
//! runs up to where it meets the outside of the body.

#![allow(clippy::unwrap_used)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, Tool, boolean, split_faces};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{cos, sin};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, shell};
use scx_surface::{Plane, Surface};

/// The ball's axis off the cylinder's, and its seam: straight up, and the seam elsewhere.
const BALLS: [(f64, f64); 2] = [(0.0, 0.0), (0.0, 0.6131)];

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    let v = |a: [f64; 3]| Vec3::new(a[0], a[1], a[2]);
    Frame::new(Point3::new(o[0], o[1], o[2]), v(z), v(x)).unwrap()
}

/// A cylinder of radius 5 to z = 10 under a half ball, cut off flat at `cut`.
fn capsule(ball: (f64, f64), cut: f64) -> Brep {
    capsule_cut(ball, cut, 0.0)
}

/// [`capsule`], the cut leaning: at `cut` on the axis and rising by `slope` along x.
fn capsule_cut((lean, seam): (f64, f64), cut: f64, slope: f64) -> Brep {
    let mm = Length::from_mm;
    let up = |x: f64| frame([0.0, 0.0, x], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let ball = frame(
        [0.0, 0.0, 10.0],
        [0.0, -sin(lean), cos(lean)],
        [cos(seam), sin(seam) * cos(lean), sin(seam) * sin(lean)],
    );
    with_cx(|cx| {
        let rod = scx_make::cylinder(&up(0.0), mm(5.0), mm(10.0), cx).unwrap();
        let ball = scx_make::sphere(&ball, mm(5.0), cx).unwrap();
        let whole = boolean(&rod.body, &ball.body, BooleanOp::Union, cx).unwrap();
        let above = frame(
            [-20.0, -20.0, cut - 20.0 * slope],
            [-slope, 0.0, 1.0],
            [1.0, 0.0, slope],
        );
        let above = scx_make::block(&above, [40.0, 40.0, 20.0].map(mm), cx).unwrap();
        boolean(&whole.body, &above.body, BooleanOp::Subtract, cx)
            .unwrap()
            .body
    })
}

/// The ball's faces and the flat over them.
fn top(b: &Brep) -> Vec<FaceId> {
    b.faces()
        .filter(|f| match f.surface() {
            Surface::Sphere(_) => true,
            Surface::Plane(p) => p.frame().origin().z > 1.0,
            _ => false,
        })
        .map(scx_brep::Face::id)
        .collect()
}

/// The solid left by a wall `t`: the cup below z = 10, and over it, up to the flat or to where
/// the wall's inside meets the ball, the ring between them.
fn volume_of(t: f64, cut: f64) -> f64 {
    let a = 5.0 - t;
    let up = (cut - 10.0).min((25.0 - a * a).sqrt());
    PI * (250.0 - a * a * (10.0 - t) + (25.0 - a * a) * up - up * up * up / 3.0)
}

fn measured(b: &Brep) -> f64 {
    let acc = RelAccuracy::new(1e-11).unwrap();
    let (mut s, mut n) = (Scratch::new(), Budget::unlimited());
    volume(b, acc, &mut s, &mut n, &Stop::new()).unwrap().value
}

/// What is wrong with the shell of `b` open at `open`, a clean solid of `faces` faces.
fn wrong(b: &Brep, open: &[FaceId], t: f64, want: f64, faces: usize) -> Option<String> {
    let made = with_cx(|cx| shell(b, open, Length::from_mm(-t), Join::Extend, cx));
    let made = match made {
        Ok(d) => d.body,
        Err(e) => return Some(format!("{e:?}")),
    };
    let report = with_cx(|cx| scx_check::check(&made, cx, Scope::Full)).unwrap();
    let v = measured(&made);
    let good = report.is_clean()
        && report.class == Class::Solid
        && (v - want).abs() < 1e-9 * want
        && made.faces().count() == faces;
    (!good).then(|| {
        format!(
            "volume {v} for {want}, {} faces for {faces}, {report:?}",
            made.faces().count()
        )
    })
}

/// Cut below where the wall's inside meets the ball a ring of the flat is left with a ring of the
/// ball; from there up only the ball's, and the height of the cut is nothing to the shell. A wall
/// of 1 meets it at 13, one of 2 at 14.
#[test]
fn a_wall_under_a_cut_dome_runs_up_to_the_outside() {
    assert!((volume_of(1.0, 12.9) / PI - 123.970_333_333_333_33).abs() < 1e-9);
    assert!((volume_of(1.0, 15.0) / PI - 124.0).abs() < 1e-12);
    let mut found = Vec::new();
    for ball in BALLS {
        for (t, meets) in [(1.0, 13.0), (2.0, 14.0)] {
            for cut in [10.5, 11.0, 12.0, 12.9, 13.0, 13.1, 14.0, 14.5] {
                let b = capsule(ball, cut);
                let faces = if cut < meets { 6 } else { 5 };
                let why = wrong(&b, &top(&b), t, volume_of(t, cut), faces);
                found.extend(why.map(|w| format!("ball {ball:?}, wall {t}, cut {cut}: {w}")));
            }
        }
    }
    assert!(found.is_empty(), "{}", found.join("\n"));
}

/// A leaning cut, all of it under where the wall's inside meets the ball: the solid less the
/// inside's cylinder up to the cut, whose mean height over it is the one on the axis.
#[test]
fn a_wall_under_a_leaning_cut_runs_up_to_it() {
    let mut found = Vec::new();
    for ball in BALLS {
        for cut in [11.5, 12.0] {
            let b = capsule_cut(ball, cut, 0.2);
            let want = measured(&b) - PI * 16.0 * (cut - 1.0);
            let why = wrong(&b, &top(&b), 1.0, want, 6);
            found.extend(why.map(|w| format!("ball {ball:?}, cut {cut}: {w}")));
        }
    }
    assert!(found.is_empty(), "{}", found.join("\n"));
}

/// The cut dome in two faces opens as one does.
#[test]
fn a_cut_dome_in_two_faces_opens_as_one() {
    let mut found = Vec::new();
    let across = [
        ("across", [0.0, 0.0, 11.0], [0.0, 0.0, 1.0]),
        ("leaning", [0.0, 0.0, 11.0], [-0.1, 0.0, 1.0]),
    ];
    for (what, at, n) in across {
        for cut in [12.0, 13.5] {
            let b = capsule((0.0, 0.0), cut);
            let domes: Vec<FaceId> = b
                .faces()
                .filter(|f| matches!(f.surface(), Surface::Sphere(_)))
                .map(scx_brep::Face::id)
                .collect();
            let plane = Surface::Plane(Plane::new(frame(at, n, [0.3, 1.0, 0.1])));
            let b = with_cx(|cx| split_faces(&b, &domes, &[Tool::Surface(&plane)], cx))
                .unwrap()
                .body;
            let open = top(&b);
            assert_eq!(open.len(), 3, "{what}");
            let faces = if cut < 13.0 { 6 } else { 5 };
            let why = wrong(&b, &open, 1.0, volume_of(1.0, cut), faces);
            found.extend(why.map(|w| format!("{what}, cut {cut}: {w}")));
        }
    }
    assert!(found.is_empty(), "{}", found.join("\n"));
}

/// A cut dome at each end of one wall: both ends run up to their flats.
#[test]
fn a_wall_between_two_cut_domes_runs_up_to_both() {
    let mm = Length::from_mm;
    let b = capsule((0.0, 0.0), 12.0);
    let b = with_cx(|cx| {
        let ball = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let ball = scx_make::sphere(&ball, mm(5.0), cx).unwrap();
        let whole = boolean(&b, &ball.body, BooleanOp::Union, cx).unwrap();
        let under = frame([-20.0, -20.0, -22.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let under = scx_make::block(&under, [40.0, 40.0, 20.0].map(mm), cx).unwrap();
        boolean(&whole.body, &under.body, BooleanOp::Subtract, cx)
            .unwrap()
            .body
    });
    let open: Vec<FaceId> = b
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Sphere(_) | Surface::Plane(_)))
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(open.len(), 4);
    // the wall's ring 10 long, and at each end the ball's slab 2 high less the inside's cylinder
    let want = PI * (9.0 * 10.0 + 2.0 * (9.0 * 2.0 - 8.0 / 3.0));
    assert_eq!(wrong(&b, &open, 1.0, want, 6), None);
}
