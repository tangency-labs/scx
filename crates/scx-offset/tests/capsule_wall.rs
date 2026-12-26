// Written for solidcorex. Apache-2.0.
//! The wall under a capsule whose dome is cut off flat, both open (Brett, D126, row PF7214): it
//! runs up to where it meets the outside of the body.

#![allow(clippy::unwrap_used)]

use core::f64::consts::{FRAC_PI_2, PI};

use scx_boolean::{BooleanOp, Tool, boolean, split_faces};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document, EdgeShape, Entity, FaceId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{acos, cos, sin};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_offset::{Join, OffsetError, offset_faces, shell};
use scx_surface::{Plane, Sphere, Surface};

/// The lean at which the ball's pole is on the new rim of a wall of 1, at 13: `acos(3 / 5)`.
const POLE_ON_RIM: f64 = 0.927_295_218_001_612_2;

/// The ball's axis off the cylinder's, and its seam's turn about it: straight up, the seam at the
/// cylinder's and elsewhere; leaning so that the ball's pole is under each wall's new rim (0.05,
/// 0.4), over that of the wall of 2 alone (0.8), over both, so that they pass it (1.2), and on the
/// cylinder's own rim (row PF7666).
const BALLS: [(f64, f64); 14] = [
    (0.0, 0.0),
    (0.0, 0.6131),
    (0.05, 0.0),
    (0.4, 0.0),
    (0.4, 2.0),
    (0.8, 0.0),
    (POLE_ON_RIM, 0.0),
    (POLE_ON_RIM, 0.6131),
    (0.8, 4.0),
    (1.2, 0.0),
    (1.2, 0.6131),
    (1.2, FRAC_PI_2),
    (FRAC_PI_2, 0.0),
    (FRAC_PI_2, 0.6131),
];

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    let v = |a: [f64; 3]| Vec3::new(a[0], a[1], a[2]);
    Frame::new(Point3::new(o[0], o[1], o[2]), v(z), v(x)).unwrap()
}

/// A cylinder of radius 5 to z = 10 under a half ball, cut off flat at `cut` (whole at 15).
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
        if cut >= 15.0 {
            return whole.body;
        }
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
    unclean(made.map(|d| d.body), want, faces)
}

/// What keeps `made` from being a solid of `faces` faces with the volume `want` that the full check
/// finds nothing against.
fn unclean(made: Result<Brep, OffsetError>, want: f64, faces: usize) -> Option<String> {
    let made = match made {
        Ok(b) => b,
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
            for cut in [10.5, 11.0, 12.0, 12.9, 13.0, 13.1, 14.0, 14.5, 15.0] {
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

/// The cut dome in several faces opens as one does: across, leaning, in halves, in halves and then
/// across (row PF7876), wherever the ball's poles are. Every plane passes under the rim, which
/// stands at z 13 or at the cut, so what is left of the dome is in as many faces as the dome was
/// (row PF7489).
#[test]
fn a_cut_dome_in_several_faces_opens_as_one() {
    let mut found = Vec::new();
    let across = ([0.0, 0.0, 11.0], [0.0, 0.0, 1.0]);
    let halves = ([0.3, 0.0, 0.0], [1.0, 0.0, 0.0]);
    let splits = [
        ("across", vec![across]),
        ("leaning", vec![([0.0, 0.0, 11.0], [-0.1, 0.0, 1.0])]),
        ("halves", vec![halves]),
        ("halves, then across", vec![halves, across]),
        ("across, then halves", vec![across, halves]),
    ];
    for (what, planes) in splits {
        for ball in [(0.0, 0.0), (0.4, 2.0), (1.2, 0.0), (FRAC_PI_2, 0.6131)] {
            for cut in [12.0, 13.5] {
                let mut b = capsule(ball, cut);
                for &(at, n) in &planes {
                    let domes: Vec<FaceId> = b
                        .faces()
                        .filter(|f| matches!(f.surface(), Surface::Sphere(_)))
                        .map(scx_brep::Face::id)
                        .collect();
                    let plane = Surface::Plane(Plane::new(frame(at, n, [0.3, 1.0, 0.1])));
                    b = with_cx(|cx| split_faces(&b, &domes, &[Tool::Surface(&plane)], cx))
                        .unwrap()
                        .body;
                }
                let open = top(&b);
                assert!(open.len() > 2 * planes.len(), "{what}");
                // the flat is open too; the ball's own seam can split a piece once more
                let left = open.len() - 1;
                let faces = if cut < 13.0 { 5 } else { 4 } + left;
                let why = wrong(&b, &open, 1.0, volume_of(1.0, cut), faces);
                found.extend(why.map(|w| format!("{what}, ball {ball:?}, cut {cut}: {w}")));
            }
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

/// A ball wider than its rod, cut off flat, both open: the ball is taken off the rod's ring whole, and
/// its cut is nothing to the shell. The ball's lower pole is inside the rod or in the ball's own
/// face; on the rod's rim itself the Boolean does not cut the ball (`HornPole`).
#[test]
fn a_rod_under_a_wider_cut_ball_keeps_its_ring_under_it() {
    let mm = Length::from_mm;
    // the ring from 1 up to where the ball leaves its inside, and from there to its outside
    let inside = 21.0_f64.sqrt();
    let ring = 5.0 * (13.0 - inside) + (21.0 * inside - 64.0) / 3.0 - 16.0 * (inside - 4.0);
    let want = PI * (9.0 + ring);
    let mut found = Vec::new();
    // the last two a ten-thousandth to either side of the rim, at asin(3 / 5)
    let rim = FRAC_PI_2 - POLE_ON_RIM;
    for lean in [0.0, 0.3, 0.9, rim - 1e-4, rim + 1e-4] {
        for cut in [15.0, 17.0] {
            let b = with_cx(|cx| {
                let up = |z: f64| frame([0.0, 0.0, z], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
                let rod = scx_make::cylinder(&up(0.0), mm(3.0), mm(10.0), cx).unwrap();
                let ball = frame(
                    [0.0, 0.0, 14.0],
                    [0.0, -sin(lean), cos(lean)],
                    [1.0, 0.0, 0.0],
                );
                let ball = scx_make::sphere(&ball, mm(5.0), cx).unwrap();
                let whole = boolean(&rod.body, &ball.body, BooleanOp::Union, cx).unwrap();
                let above = frame([-20.0, -20.0, cut], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
                let above = scx_make::block(&above, [40.0, 40.0, 20.0].map(mm), cx).unwrap();
                boolean(&whole.body, &above.body, BooleanOp::Subtract, cx)
                    .unwrap()
                    .body
            });
            let why = wrong(&b, &top(&b), 1.0, want, 5);
            found.extend(why.map(|w| format!("lean {lean}, cut {cut}: {w}")));
        }
    }
    assert!(found.is_empty(), "{}", found.join("\n"));
}

/// The wall alone moved in under a ball that keeps its place and its poles: the rod runs on up into
/// the ball, and the ball's rim goes with it. Whole, and cut off flat, where the ball's seam may
/// cross the flat's rim on its way.
#[test]
fn a_wall_moved_under_a_ball_runs_on_to_it_wherever_its_poles_are() {
    let mut found = Vec::new();
    for ball in BALLS {
        for (t, cut) in [0.1, 1.0, 2.0]
            .into_iter()
            .flat_map(|t| [(t, 14.5), (t, 15.0)])
        {
            let b = capsule(ball, cut);
            let asks: Vec<(FaceId, Length)> = (b.faces())
                .filter(|f| matches!(f.surface(), Surface::Cylinder(_)))
                .map(|f| (f.id(), Length::from_mm(-t)))
                .collect();
            let made = match with_cx(|cx| offset_faces(&b, &asks, Join::Extend, cx)) {
                Ok(d) => d.body,
                Err(e) => {
                    found.push(format!("ball {ball:?}, wall {t}, cut {cut}: {e:?}"));
                    continue;
                }
            };
            // the rod to where it meets the ball, and the ball from there to the cut
            let a = 5.0 - t;
            let up = (25.0 - a * a).sqrt();
            let over = |h: f64| 25.0 * h - h * h * h / 3.0;
            let want = PI * (a * a * (10.0 + up) + over(cut - 10.0) - over(up));
            let faces = if cut < 15.0 { 4 } else { 3 };
            let v = measured(&made);
            let report = with_cx(|cx| scx_check::check(&made, cx, Scope::Full)).unwrap();
            let n = made.faces().count();
            if !report.is_clean() || (v - want).abs() > 1e-9 * want || n != faces {
                found.push(format!(
                    "ball {ball:?}, wall {t}, cut {cut}: volume {v} for {want}, {n} faces, {report:?}"
                ));
            }
        }
    }
    assert!(found.is_empty(), "{}", found.join("\n"));
}

/// The heights over the new rim's plane at which the ball's pole is put, each to either side; the
/// pole is 5/4 of it off the rim. One zone off is 8e-6, where a check takes the rim as through the
/// pole and no longer; past it the ball's seam from the pole to the rim can be as short as that.
const BESIDE: [f64; 13] = [
    0.0, 1e-9, 1e-7, 1e-6, 3.2e-6, 4.8e-6, 6.4e-6, 8e-6, 8.4e-6, 1e-5, 1.5e-5, 8e-5, 8e-4,
];

/// The wall alone moved in by 1 under a whole ball, its new rim a circle of radius 4 at z = 13, with
/// the ball's pole on that rim and up to 1e-3 to either side of it, wherever the ball's seam is:
/// across the rim, along it, and away from it. Every one is built, clean. No shell, so nothing is
/// tried a second time.
///
/// Before PF7666 two of the ten at 8e-6 were built: the pole in the face, with its seam straight to the
/// rim beside it and straight away from it (a quarter turn either way). They are among these.
#[test]
fn a_wall_moved_to_a_rim_beside_the_ball_s_pole_runs_on_to_it() {
    // the rod up to 13, and over it the ball's part above that height
    let want = PI * (16.0 * 13.0 + 250.0 / 3.0 - 66.0);
    let mut found = Vec::new();
    for over in BESIDE {
        for side in [1.0, -1.0] {
            for seam in [0.0, 0.6131, FRAC_PI_2, PI, -FRAC_PI_2] {
                let lean = acos((3.0 + side * over) / 5.0);
                let b = capsule((lean, seam), 15.0);
                let asks: Vec<(FaceId, Length)> = (b.faces())
                    .filter(|f| matches!(f.surface(), Surface::Cylinder(_)))
                    .map(|f| (f.id(), Length::from_mm(-1.0)))
                    .collect();
                let made = with_cx(|cx| offset_faces(&b, &asks, Join::Extend, cx));
                let why = unclean(made.map(|d| d.body), want, 3);
                found.extend(why.map(|w| format!("{over} to {side}, seam {seam}: {w}")));
            }
        }
    }
    assert!(found.is_empty(), "{}", found.join("\n"));
}

/// The capsule shelled by 1 with the ball's pole as near the wall's new rim as that, cut under it and
/// over it, and whole: built and clean, wherever the ball's seam is. A cut at 13 has the pole on its
/// own rim, and the Boolean does not make it.
#[test]
fn a_shell_with_the_ball_s_pole_beside_the_new_rim() {
    let mut found = Vec::new();
    for over in BESIDE {
        for side in [1.0, -1.0] {
            for seam in [0.0, 0.6131, PI] {
                let lean = acos((3.0 + side * over) / 5.0);
                for cut in [12.0, 14.0, 15.0] {
                    let b = capsule((lean, seam), cut);
                    let faces = if cut < 13.0 { 6 } else { 5 };
                    let why = wrong(&b, &top(&b), 1.0, volume_of(1.0, cut), faces);
                    let at = format!("{over} to {side}, seam {seam}, cut {cut}");
                    found.extend(why.map(|w| format!("{at}: {w}")));
                }
            }
        }
    }
    assert!(found.is_empty(), "{}", found.join("\n"));
}

/// The cut dome in several faces, each on a net over its own window of the ball, opens as the ball's own
/// faces do, whichever is picked first and however much is proved (rows PF7670 and PF7876), and what is
/// left of it keeps its pieces (row PF7489).
#[test]
fn a_cut_dome_in_several_net_faces_opens_as_one() {
    let (mut found, mut nets, mut all) = (Vec::new(), 0, 0);
    let across = ([0.0, 0.0, 11.0], [0.0, 0.0, 1.0]);
    let halves = ([0.3, 0.0, 0.0], [1.0, 0.0, 0.0]);
    let side = |x: f64| ([x, 0.0, 0.0], [1.0, 0.0, 0.0]);
    for (what, planes) in [
        ("whole", vec![]),
        ("across", vec![across]),
        ("halves", vec![halves]),
        ("halves, then across", vec![halves, across]),
        ("three", vec![side(-1.5), side(1.5)]),
    ] {
        for ball in [(0.0, 0.0), (0.4, 2.0)] {
            for cut in [12.0, 13.5] {
                let domes = |b: &Brep| -> Vec<FaceId> {
                    b.faces()
                        .filter(|f| matches!(f.surface(), Surface::Sphere(_)))
                        .map(scx_brep::Face::id)
                        .collect()
                };
                let mut b = capsule(ball, cut);
                for &(at, n) in &planes {
                    let plane = Surface::Plane(Plane::new(frame(at, n, [0.3, 1.0, 0.1])));
                    b = with_cx(|cx| split_faces(&b, &domes(&b), &[Tool::Surface(&plane)], cx))
                        .unwrap()
                        .body;
                }
                let open = top(&b);
                let count = domes(&b).len();
                let twin = scx_bodyq::nurbs_twin_of(&b, &domes(&b)).unwrap();
                // a leaning ball's face that runs over its seam stays on its sphere
                nets += twin.rewritten.len();
                all += count;
                let b = twin.body;
                // the flat is open too; each piece reaches under the rim, and what is left keeps the split
                let faces = if cut < 13.0 { 5 } else { 4 } + open.len() - 1;
                let back: Vec<FaceId> = open.iter().rev().copied().collect();
                for (picks, proofs) in [
                    (&open, Proofs::Prove),
                    (&back, Proofs::Prove),
                    (&open, Proofs::Defer),
                    (&open, Proofs::Sample),
                ] {
                    let doc = Document::default();
                    let settings = Settings::new().with_proofs(proofs);
                    let (mut scratch, stop) = (Scratch::new(), Stop::new());
                    let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                    let made = shell(&b, picks, Length::from_mm(-1.0), Join::Extend, cx);
                    let why = unclean(made.map(|d| d.body), volume_of(1.0, cut), faces);
                    let at = format!("{what}, ball {ball:?}, cut {cut}, {proofs:?}, {picks:?}");
                    found.extend(why.map(|w| format!("{at}: {w}")));
                }
            }
        }
    }
    assert!(2 * nets > all, "{nets} nets of {all}");
    assert!(found.is_empty(), "{}", found.join("\n"));
}

/// The capsule whole, its dome in one piece or split across, in halves, in both, and in three, on nets of the
/// dome alone and of every curved face: open at all of the dome it is what the ball's own faces give,
/// closed form and faces, whichever piece is picked first and however much is proved. The dome's top piece
/// holds the ball's pole, which its net is a point at by rounding alone at this radius: the ball is
/// taken for its sphere with that pole made a point, and the result says so (row PF8809).
#[test]
fn a_whole_capsule_on_nets_opens_at_its_dome() {
    let (mut found, mut told) = (Vec::new(), 0);
    let across = ([0.0, 0.0, 12.0], [0.0, 0.0, 1.0]);
    let halves = ([0.3, 0.0, 0.0], [1.0, 0.0, 0.0]);
    let side = |x: f64| ([x, 0.0, 0.0], [1.0, 0.0, 0.0]);
    let curved = |b: &Brep, all: bool| -> Vec<FaceId> {
        b.faces()
            .filter(|f| match f.surface() {
                Surface::Sphere(_) => true,
                Surface::Cylinder(_) => all,
                _ => false,
            })
            .map(scx_brep::Face::id)
            .collect()
    };
    for (what, planes) in [
        ("whole", vec![]),
        ("across", vec![across]),
        ("halves", vec![halves]),
        ("halves, then across", vec![halves, across]),
        ("three", vec![side(-1.5), side(1.5)]),
    ] {
        for ball in [(0.0, 0.0), (0.0, 0.6131), (0.4, 2.0)] {
            let mut b = capsule(ball, 15.0);
            for &(at, n) in &planes {
                let plane = Surface::Plane(Plane::new(frame(at, n, [0.3, 1.0, 0.1])));
                b = with_cx(|cx| split_faces(&b, &curved(&b, false), &[Tool::Surface(&plane)], cx))
                    .unwrap()
                    .body;
            }
            let open = curved(&b, false);
            // every piece reaches under the rim at 13, and is left there; the middle one of three runs
            // over the top, so its two ends are
            let faces = 4 + open.len() + usize::from(what == "three");
            let back: Vec<FaceId> = open.iter().rev().copied().collect();
            let own = wrong(&b, &open, 1.0, volume_of(1.0, 15.0), faces);
            found.extend(own.map(|w| format!("{what}, ball {ball:?}, its own faces: {w}")));
            for all in [false, true] {
                let nets = scx_bodyq::nurbs_twin_of(&b, &curved(&b, all)).unwrap().body;
                for (picks, proofs) in [
                    (&open, Proofs::Prove),
                    (&back, Proofs::Prove),
                    (&open, Proofs::Sample),
                ] {
                    let doc = Document::default();
                    let settings = Settings::new().with_proofs(proofs);
                    let (mut scratch, stop) = (Scratch::new(), Stop::new());
                    let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                    let made = shell(&nets, picks, Length::from_mm(-1.0), Join::Extend, cx);
                    if let Ok(made) = &made {
                        told += usize::from(made.report.warnings.iter().any(|w| {
                            matches!(w.kind, WarningKind::PolesMadePoints { within, .. }
                                if within.mm() < 1e-9)
                        }));
                    }
                    let why = unclean(made.map(|d| d.body), volume_of(1.0, 15.0), faces);
                    let at = format!("{what}, ball {ball:?}, all {all}, {proofs:?}, {picks:?}");
                    found.extend(why.map(|w| format!("{at}: {w}")));
                }
            }
        }
    }
    assert!(found.is_empty(), "{}", found.join("\n"));
    assert!(told > 0, "no shell said it made a pole a point");
}

/// The capsule on nets hollowed with nothing open, whole and its dome split across, walls inward and outward,
/// at a radius whose net's pole is a point by rounding alone: a rod's cavity under a ball's, or the skin round
/// the solid, in closed form, as on the ball's own faces. With the split dome's top left on its net the Prove
/// shells were not clean in the full check (row PF8809).
#[test]
fn a_capsule_on_nets_is_hollowed_closed() {
    // over PI: a rod of radius `r` and length `h` under half a ball
    let solid = |r: f64, h: f64| r * r * h + 2.0 / 3.0 * r * r * r;
    let plane = Surface::Plane(Plane::new(frame(
        [0.0, 0.0, 12.0],
        [0.0, 0.0, 1.0],
        [1.0, 0.0, 0.0],
    )));
    let mut found = Vec::new();
    for ball in [(0.0, 0.0), (0.4, 2.0)] {
        let whole = capsule(ball, 15.0);
        let split = with_cx(|cx| split_faces(&whole, &top(&whole), &[Tool::Surface(&plane)], cx));
        for (what, own) in [("whole", whole), ("split", split.unwrap().body)] {
            let nets = scx_bodyq::nurbs_twin(&own, &[]).unwrap().body;
            let faces = 2 * own.faces().count();
            for (form, b) in [("own", &own), ("nets", &nets)] {
                for t in [1.0, 2.5, -1.0] {
                    let want = PI * (solid(5.0, 10.0) - solid(5.0 - t, 10.0 - t)).abs();
                    let why = wrong(b, &[], t, want, faces);
                    found.extend(why.map(|w| format!("{what}, {ball:?}, {form}, wall {t}: {w}")));
                }
            }
        }
    }
    assert!(found.is_empty(), "{}", found.join("\n"));
}

/// The dome in two by a plane beside or through its pole, the first piece's net of the ball itself and the others' of
/// one larger by a two-thousandth of the zone: they open as one, on the first one's sphere. What the result
/// says of each piece that holds the pole is its net's distance from the sphere it was put on, that
/// difference with it, not from its own (row PF8809).
#[test]
fn a_net_dome_of_unlike_halves_says_how_far_each_was_moved() {
    let (mut found, mut moved) = (Vec::new(), 0);
    for (x, way) in [
        (0.3, 1.0),
        (0.3, -1.0),
        (-0.3, 1.0),
        (-0.3, -1.0),
        (0.0, 1.0),
    ] {
        let halves = Plane::new(frame([x, 0.0, 0.0], [way, 0.0, 0.0], [0.0, 1.0, 0.0]));
        let b = capsule((0.0, 0.0), 15.0);
        let halves = Surface::Plane(halves);
        let b = with_cx(|cx| split_faces(&b, &top(&b), &[Tool::Surface(&halves)], cx))
            .unwrap()
            .body;
        let open = top(&b);
        let apart = 5e-4 * b.resolution().zone().mm();
        let mut draft = b.edit();
        for &f in &open[1..] {
            draft.edit_face(f, |r| {
                if let Surface::Sphere(s) = r.surface {
                    let larger = Sphere::new(*s.frame(), Length::from_mm(5.0 + apart), s.sense());
                    r.surface = Surface::Sphere(larger.unwrap());
                }
            });
        }
        let b = draft.finish(&Document::default()).unwrap().0;
        let nets = scx_bodyq::nurbs_twin_of(&b, &open).unwrap().body;
        let at_pole: Vec<FaceId> = (open.iter().copied())
            .filter(|&f| {
                let mut uses = nets.face(f).unwrap().uses();
                uses.any(|u| matches!(u.edge().shape(), EdgeShape::Collapsed))
            })
            .collect();
        let made = with_cx(|cx| shell(&nets, &open, Length::from_mm(-1.0), Join::Extend, cx));
        let said: Vec<(FaceId, f64)> = (made.iter())
            .flat_map(|d| &d.report.warnings)
            .filter_map(|w| match (w.entity, w.kind) {
                (Entity::Face(f), WarningKind::PolesMadePoints { within, .. }) => {
                    Some((f, within.mm()))
                }
                _ => None,
            })
            .collect();
        let right = |&(f, within): &(FaceId, f64)| {
            let by = if f == open[0] { 0.0 } else { apart };
            by <= within && within < by + 1e-10
        };
        if said.iter().map(|s| s.0).ne(at_pole.iter().copied()) || !said.iter().all(right) {
            found.push(format!(
                "x {x} {way}: {said:?} of {open:?}, pole {at_pole:?}"
            ));
        }
        moved += said.iter().filter(|s| s.0 != open[0]).count();
        let why = unclean(made.map(|d| d.body), volume_of(1.0, 15.0), 4 + open.len());
        found.extend(why.map(|w| format!("x {x} {way}: {w}")));
    }
    assert!(found.is_empty(), "{}", found.join("\n"));
    assert!(
        moved > 0,
        "no piece at the pole was put on another's sphere"
    );
}
