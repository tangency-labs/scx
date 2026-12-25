// Written for solidcorex. Apache-2.0.
//! PF8328, the pin's #37341 with nets: two balls of radius 6 on one centre, their poles in
//! different places, each less a quarter wedge about the centre's upright, one or both turned to
//! NURBS, joined. Volumes are the ball's by angle.

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::disallowed_methods,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;

use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape};
use scx_check::{Class, Findings, Scope, Undecided};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_testkit::bodies::made::{block, sphere};

/// The turns of the first ball about z, y and z in degrees, the wedges' first sides, and the
/// degrees of the join.
const TURNS: [([f64; 3], [f64; 2], f64); 6] = [
    ([90.0, 90.0, 40.0], [60.0, 160.0], 360.0),
    ([210.0, 90.0, 200.0], [45.0, 120.0], 345.0),
    ([300.0, 90.0, 150.0], [75.0, 160.0], 355.0),
    ([300.0, 30.0, 150.0], [75.0, 160.0], 355.0),
    ([240.0, 90.0, 150.0], [60.0, 160.0], 360.0),
    ([300.0, 50.0, 200.0], [45.0, 135.0], 360.0),
];

fn about_z(v: Vec3, deg: f64) -> Vec3 {
    let (s, c) = deg.to_radians().sin_cos();
    Vec3::new(c * v.x - s * v.y, s * v.x + c * v.y, v.z)
}

fn about_y(v: Vec3, deg: f64) -> Vec3 {
    let (s, c) = deg.to_radians().sin_cos();
    Vec3::new(c * v.x + s * v.z, v.y, c * v.z - s * v.x)
}

/// The ball turned by `turns`, less the quarter from `from` degrees about z.
fn cut_ball(turns: [f64; 3], from: f64, proofs: Proofs) -> Brep {
    let doc = Document::default();
    let origin = Point3::new(0.0, 0.0, 0.0);
    let turned = |v| about_z(about_y(about_z(v, turns[0]), turns[1]), turns[2]);
    let frame = Frame::new(origin, turned(Vec3::Z), turned(Vec3::X)).unwrap();
    let ball = sphere(&frame, Length::from_mm(6.0), &doc).unwrap().body;
    let low = Point3::new(0.0, 0.0, -40.0);
    let side = Frame::new(low, Vec3::Z, about_z(Vec3::X, from)).unwrap();
    let quarter = block(&side, [60.0, 60.0, 80.0].map(Length::from_mm), &doc);
    joined(&ball, &quarter.unwrap().body, BooleanOp::Subtract, proofs).unwrap()
}

fn joined(a: &Brep, b: &Brep, how: BooleanOp, proofs: Proofs) -> Result<Brep, String> {
    let (got, report) = checked(a, b, how, proofs)?;
    if report.is_clean() && report.class == Class::Solid {
        Ok(got)
    } else {
        Err(format!("{report:?}"))
    }
}

/// `a how b` and what the Full check says of it.
fn checked(a: &Brep, b: &Brep, how: BooleanOp, proofs: Proofs) -> Result<(Brep, Findings), String> {
    let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let got = boolean(a, b, how, &mut cx)
        .map_err(|e| format!("{e:?}"))?
        .body;
    let report = scx_check::check(&got, &mut cx, Scope::Full).map_err(|e| format!("{e:?}"))?;
    Ok((got, report))
}

fn vol(b: &Brep) -> f64 {
    let (accuracy, stop) = (RelAccuracy::new(1e-10).unwrap(), Stop::new());
    let mut budget = Budget::unlimited();
    volume(b, accuracy, &mut Scratch::new(), &mut budget, &stop)
        .unwrap()
        .value
}

/// The eight joins of turn `i`, each ball as itself and as its net, in both orders.
fn joins(i: usize, proofs: Proofs) -> Vec<(String, Brep, Brep)> {
    let (turns, [p, q], _) = TURNS[i];
    let (a, b) = (cut_ball(turns, p, proofs), cut_ball([0.0; 3], q, proofs));
    let twin = |x: &Brep| {
        let twin = scx_bodyq::nurbs_twin(x, &[]).unwrap();
        assert!(twin.kept.is_empty(), "turn {i}: {:?}", twin.kept);
        twin.body
    };
    let (na, nb) = (twin(&a), twin(&b));
    let sides = [("a", &a), ("net a", &na)];
    let others = [("b", &b), ("net b", &nb)];
    let mut out = Vec::new();
    for (x, one) in sides {
        for (y, other) in others {
            let name = |x, y| format!("turn {i} {proofs:?}: {x} with {y}");
            out.push((name(x, y), one.clone(), other.clone()));
            out.push((name(y, x), other.clone(), one.clone()));
        }
    }
    out
}

fn right(got: &Brep, i: usize, name: &str) {
    let want = TURNS[i].2 * 0.8 * PI;
    let v = vol(got);
    assert!((v - want).abs() <= 1e-9 * want, "{name}: {v}, want {want}");
}

/// Every join builds a solid of the right volume, clean under the Full check. At turn 0 the
/// first ball's own seam is cut at 150 and 160 degrees, and its middle piece is kept.
#[test]
fn balls_and_their_nets_join_whatever_their_poles() {
    for i in 0..TURNS.len() {
        for (name, x, y) in joins(i, Proofs::Sample) {
            let got = joined(&x, &y, BooleanOp::Union, Proofs::Sample);
            right(&got.unwrap_or_else(|e| panic!("{name}: {e}")), i, &name);
        }
    }
}

/// The same under Prove. The upright ball's net has its poles where the other ball's wedge sides
/// end: at turns 1 to 3 the Full check does not decide there whether the two balls' faces cross, by
/// the distance to the net's own trims (it finds nothing). Every other join is clean.
#[test]
fn balls_and_their_nets_join_whatever_their_poles_proved() {
    for i in 0..TURNS.len() {
        for (name, x, y) in joins(i, Proofs::Prove) {
            let (got, report) = checked(&x, &y, BooleanOp::Union, Proofs::Prove)
                .unwrap_or_else(|e| panic!("{name}: {e}"));
            right(&got, i, &name);
            assert!(
                report.list.is_empty() && report.class == Class::Solid,
                "{name}: {report:?}"
            );
            let open = (1..=3).contains(&i) && name.contains("net b");
            assert!(
                report.undecided.is_empty()
                    || open && matches!(report.undecided[..], [Undecided::FacesCross { .. }]),
                "{name}: {:?}",
                report.undecided
            );
        }
    }
}

/// PF8486: at turn 0 the first ball's net is a face from its pole with two quarter arcs of the
/// joined outline across it. The volume it encloses with the other face is enclosed in a few
/// thousand cells, as the analytic ball's is: a cell over a knot line of the net is split along
/// the arc where the arc's slope makes its width, not towards the pole.
#[test]
fn the_volume_of_a_joined_ball_is_enclosed_in_few_cells() {
    for (name, x, y) in joins(0, Proofs::Sample) {
        let got = joined(&x, &y, BooleanOp::Union, Proofs::Sample)
            .unwrap_or_else(|e| panic!("{name}: {e}"));
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let v = scx_mass::enclose_volume(&got, 1.0, &mut budget, &stop).unwrap();
        let want = 288.0 * PI;
        assert!(v.lo <= want && want <= v.hi, "{name}: {v:?}");
        assert!(v.hi - v.lo <= 1.0 && v.cells <= 4096, "{name}: {v:?}");
    }
}

/// A ball standing on its pole at a corner of a cube turned by a hundredth, its seam running up
/// through the cube's bottom just beside that corner. The seam's piece from the pole to the bottom
/// parts two faces of the ball's outside that become one, and goes with them: kept, it was a slit,
/// and the pole's vertex no manifold one. The ball as itself and as its net, whose face beside
/// the seam stays one of its own: its counts are not asked. The volume the two share is an
/// integral's. With the piece itself cut at two places it is the same run from the pole to the
/// bottom, and goes whole (t2 1288T).
#[test]
fn a_seam_piece_from_the_pole_to_the_boundary_is_not_kept_as_a_slit() {
    let doc = Document::default();
    let mm = Length::from_mm;
    let axis = Vec3::new(0.6, 0.8, 0.0);
    let (sin, cos) = 1e-2_f64.sin_cos();
    let turned = |v: Vec3| v * cos + axis.cross(v) * sin + axis * (axis.dot(v) * (1.0 - cos));
    let corner = Frame::new(Point3::new(0.0, 0.0, 0.0), turned(Vec3::Z), turned(Vec3::X)).unwrap();
    let cube = block(&corner, [2.0; 3].map(mm), &doc).unwrap().body;
    let middle = Frame::new(Point3::new(0.0, 0.0, 1.0), Vec3::Z, Vec3::Y).unwrap();
    let ball = sphere(&middle, mm(1.0), &doc).unwrap().body;
    let net = scx_bodyq::nurbs_twin(&ball, &[]).unwrap().body;
    // the piece, about 0.01 long, in one and in three
    let [cut_ball_seam, cut_net_seam] =
        [&ball, &net].map(|b| seam_cut_from(b, Point3::new(0.0, 0.0, 0.0), [0.006, 0.003]));
    let (own, shared) = (4.0 * PI / 3.0, 1.043_960_170_6);
    let both = 8.0 + own - shared;
    let mut bad = Vec::new();
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for (kind, ball) in [
            ("ball", &ball),
            ("net", &net),
            ("cut ball", &cut_ball_seam),
            ("cut net", &cut_net_seam),
        ] {
            for (name, a, b, how, want, counts) in [
                ("cube + ball", &cube, ball, BooleanOp::Union, both, (7, 18)),
                ("ball + cube", ball, &cube, BooleanOp::Union, both, (7, 18)),
                (
                    "ball - cube",
                    ball,
                    &cube,
                    BooleanOp::Subtract,
                    own - shared,
                    (4, 8),
                ),
                (
                    "cube - ball",
                    &cube,
                    ball,
                    BooleanOp::Subtract,
                    8.0 - shared,
                    (7, 16),
                ),
            ] {
                let got = joined(a, b, how, proofs).map(|got| {
                    let right = (vol(&got) - want).abs() < 1e-9;
                    (right, (got.faces().count(), got.edges().count()))
                });
                let right = match &got {
                    Ok((volume, found)) => *volume && (kind != "ball" || *found == counts),
                    Err(_) => false,
                };
                if !right {
                    bad.push(format!(
                        "{kind}, {name}, {proofs:?}: {got:?}, want {counts:?}"
                    ));
                }
            }
        }
    }
    assert!(bad.is_empty(), "{}", bad.join("\n"));
}

/// `body` with the edge a face runs over its own seam at cut at these distances from its end `from`,
/// the farthest first.
fn seam_cut_from(body: &Brep, from: Point3, at: [f64; 2]) -> Brep {
    let seam = body.edges().find(|e| {
        let faces: Vec<_> = e.fins().map(|f| f.face).collect();
        faces.len() == 2 && faces[0] == faces[1]
    });
    let seam = seam.unwrap();
    let EdgeShape::Curve { curve, interval } = seam.shape() else {
        panic!("the seam has no curve");
    };
    let far = |t: f64| (curve.point(t) - from).length();
    let up = far(interval.min()) < far(interval.max());
    let mut ts = at.map(|d| {
        let (mut near, mut off) = (interval.min(), interval.max());
        if !up {
            (near, off) = (off, near);
        }
        assert!(far(near) < 1e-9 && far(off) > d);
        for _ in 0..60 {
            let t = 0.5 * (near + off);
            if far(t) < d {
                near = t;
            } else {
                off = t;
            }
        }
        near
    });
    // from the far end, so that the edge keeps its start
    ts.sort_by(|a, b| b.total_cmp(a));
    let mut draft = body.edit();
    for t in ts {
        draft.split_edge(seam.id(), t).unwrap();
    }
    draft.finish(&Document::default()).unwrap().0
}

/// `body` with each edge a face runs over its own seam at cut in `n` alike, and how many cuts.
fn seam_in_pieces(body: &Brep, n: u32) -> (Brep, usize) {
    let mut draft = body.edit();
    let mut cuts = 0;
    for e in body.edges() {
        let faces: Vec<_> = e.fins().map(|f| f.face).collect();
        let EdgeShape::Curve { interval, .. } = e.shape() else {
            continue;
        };
        if faces.len() != 2 || faces[0] != faces[1] {
            continue;
        }
        // from the far end, so that the edge keeps its start
        for i in (1..n).rev() {
            let t = interval.min() + interval.length() * f64::from(i) / f64::from(n);
            draft.split_edge(e.id(), t).unwrap();
            cuts += 1;
        }
    }
    (draft.finish(&Document::default()).unwrap().0, cuts)
}

/// t2 1288T: where the seam is one edge or is cut at places inside the pieces the join leaves of
/// it, the join is the same solid, clean under the Full check, on balls and on their nets: a run of
/// seam from the merged face's boundary to its boundary is a slit in however many pieces.
#[test]
fn balls_join_alike_with_their_seams_in_pieces() {
    let mut failed = Vec::new();
    for i in 0..TURNS.len() {
        for (name, x, y) in joins(i, Proofs::Sample) {
            for n in [1, 8, 15] {
                let ((x, cx), (y, cy)) = (seam_in_pieces(&x, n), seam_in_pieces(&y, n));
                assert!(n == 1 || cx + cy > 0, "{name}: no seam");
                match joined(&x, &y, BooleanOp::Union, Proofs::Sample) {
                    Ok(got) => right(&got, i, &format!("{name} in {n}")),
                    Err(e) => failed.push(format!("{name} in {n}: {e}")),
                }
            }
        }
    }
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}
