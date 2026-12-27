// Written for solidcorex. Apache-2.0.
//! [`split_faces`], [`trim`] and [`split_sheet`] on NURBS faces, and tools' cuts crossing on a
//! curved face (PF1248), judged against closed forms. The pin's `split_faces` cuts any face
//! through its surface intersection and merges the curves on the face in its uv
//! (`merge_curves_on_surface`); here the faces are exact NURBS images of a cylinder and of
//! planes, so each piece's area has a closed form. No answer is read from the pin.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;
use std::sync::Arc;

use scx_boolean::{Tool, split_faces, split_sheet, trim};
use scx_brep::iso_face::{box_loops, iso_sheet};
use scx_brep::op::{Cx, Done, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Cylinder, Plane, Surface};

fn frame(o: [f64; 3], z: [f64; 3]) -> Frame {
    let x = if z[2].abs() > 0.5 {
        [1.0, 0.0, 0.0]
    } else {
        [0.0, 0.0, 1.0]
    };
    let z = Vec3::new(z[0], z[1], z[2]);
    let x = Vec3::new(x[0], x[1], x[2]);
    let x = x - z * (x.dot(z) / z.dot(z));
    Frame::new(Point3::new(o[0], o[1], o[2]), z, x).unwrap()
}

fn run<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

/// One face on the exact NURBS image of `s` over `over`, as a sheet.
fn nurbs_sheet(s: &Surface, over: Extent2d) -> Brep {
    let n = match s {
        Surface::Cylinder(c) => c.to_nurbs(&over).unwrap(),
        Surface::Plane(p) => p.to_nurbs(&over).unwrap(),
        _ => panic!("not a test surface"),
    };
    let on = Surface::Nurbs(Arc::new(n.clone()));
    let loops = box_loops(&n.domain()).unwrap();
    iso_sheet(
        &on,
        &n,
        loops,
        true,
        &mut Budget::unlimited(),
        Document::default(),
    )
    .unwrap()
    .0
}

/// Half the r 5 cylinder about z, y >= 0 (u arc length 0..5 pi from +x), z in 0..10, as NURBS.
fn half_tube() -> Brep {
    let c = Cylinder::new(
        frame([0.0; 3], [0.0, 0.0, 1.0]),
        Length::from_mm(5.0),
        Sense::Forward,
    )
    .unwrap();
    nurbs_sheet(
        &Surface::Cylinder(c),
        Extent2d::from_bounds(0.0, 0.0, 5.0 * PI, 10.0).unwrap(),
    )
}

/// The plane through `o` with normal `n` as a NURBS sheet over `-half..half` in both.
fn plane_sheet(o: [f64; 3], n: [f64; 3], half: f64) -> Brep {
    let p = Surface::Plane(Plane::new(frame(o, n)));
    nurbs_sheet(&p, Extent2d::from_bounds(-half, -half, half, half).unwrap())
}

fn plane(o: [f64; 3], n: [f64; 3]) -> Surface {
    Surface::Plane(Plane::new(frame(o, n)))
}

fn sheet_tool(s: &Brep) -> Tool<'_> {
    Tool::Sheet {
        sheet: s,
        facing: s.faces().next().unwrap().id(),
    }
}

fn faces(b: &Brep) -> Vec<FaceId> {
    b.faces().map(scx_brep::Face::id).collect()
}

fn area(b: &Brep, f: FaceId) -> f64 {
    scx_mass::face_area(
        b.face(f).unwrap(),
        scx_mass::RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The areas of `f`'s pieces in the result, ascending.
fn piece_areas(done: &Done<scx_boolean::NoItems>, f: FaceId) -> Vec<f64> {
    let pieces = done
        .changes
        .faces
        .split_of(f)
        .map_or_else(|| vec![f], |s| s.pieces.clone());
    let mut a: Vec<f64> = pieces.into_iter().map(|p| area(&done.body, p)).collect();
    a.sort_by(f64::total_cmp);
    a
}

fn same(got: &[f64], want: &[f64]) {
    assert_eq!(got.len(), want.len(), "pieces {got:?}, want {want:?}");
    for (g, w) in got.iter().zip(want) {
        assert!(
            (g - w).abs() <= 1e-6 * w.abs().max(1.0),
            "pieces {got:?}, want {want:?}"
        );
    }
}

#[test]
fn a_nurbs_face_by_a_plane() {
    // z = 5 halves the half tube: two pieces of 5 pi by 5.
    let b = half_tube();
    let f = faces(&b);
    let z5 = plane([0.0, 0.0, 5.0], [0.0, 0.0, 1.0]);
    let done = run(|cx| split_faces(&b, &f, &[Tool::Surface(&z5)], cx)).unwrap();
    same(&piece_areas(&done, f[0]), &[25.0 * PI; 2]);
}

#[test]
fn a_nurbs_face_by_two_planes_crossing_on_it() {
    // z = 5 (a closed form against a plane) and x = 0 cross on the face at (0, 5, 5): four
    // quarters of 5 pi / 2 by 5.
    let b = half_tube();
    let f = faces(&b);
    let z5 = plane([0.0, 0.0, 5.0], [0.0, 0.0, 1.0]);
    let x0 = plane([0.0; 3], [1.0, 0.0, 0.0]);
    let done =
        run(|cx| split_faces(&b, &f, &[Tool::Surface(&z5), Tool::Surface(&x0)], cx)).unwrap();
    same(&piece_areas(&done, f[0]), &[12.5 * PI; 4]);
}

#[test]
fn a_nurbs_face_by_two_nurbs_sheets_crossing_on_it() {
    // The same two planes as NURBS sheets: neither tool is a plane, so the cuts cross where
    // their pcurves meet in the face's uv.
    let b = half_tube();
    let f = faces(&b);
    let z5 = plane_sheet([0.0, 0.0, 5.0], [0.0, 0.0, 1.0], 20.0);
    let x0 = plane_sheet([0.0; 3], [1.0, 0.0, 0.0], 20.0);
    let done = run(|cx| split_faces(&b, &f, &[sheet_tool(&z5), sheet_tool(&x0)], cx)).unwrap();
    same(&piece_areas(&done, f[0]), &[12.5 * PI; 4]);
}

#[test]
fn a_box_top_by_two_nurbs_sheets_crossing_on_it() {
    // x = 0 and x = y as NURBS sheets through the box's axis: on the top, 20 by 20, sectors of
    // 45 and 135 degrees, areas 50, 150, 50, 150.
    let bx = scx_testkit::bodies::made::block(
        &frame([-10.0, -10.0, -10.0], [0.0, 0.0, 1.0]),
        [Length::from_mm(20.0); 3],
        &Document::default(),
    )
    .unwrap()
    .body;
    let all = faces(&bx);
    let a = plane_sheet([0.0; 3], [1.0, 0.0, 0.0], 30.0);
    let c = plane_sheet([0.0; 3], [1.0, -1.0, 0.0], 30.0);
    let done = run(|cx| split_faces(&bx, &all, &[sheet_tool(&a), sheet_tool(&c)], cx)).unwrap();
    let top = all
        .iter()
        .copied()
        .find(|&f| {
            bx.face(f)
                .unwrap()
                .loops()
                .all(|l| l.uses().all(|u| (u.start().point().z - 10.0).abs() < 1e-9))
        })
        .unwrap();
    same(&piece_areas(&done, top), &[50.0, 50.0, 150.0, 150.0]);
}

#[test]
fn a_nurbs_sheet_trimmed_and_split_by_a_nurbs_sheet() {
    // The half tube by the NURBS plane z = 5: the half above kept (25 pi), or both halves.
    let b = half_tube();
    let z5 = plane_sheet([0.0, 0.0, 5.0], [0.0, 0.0, 1.0], 20.0);
    let done = run(|cx| trim(&b, &z5, &[Point3::new(0.0, 5.0, 8.0)], cx)).unwrap();
    let kept: f64 = faces(&done.body).iter().map(|&f| area(&done.body, f)).sum();
    same(&[kept], &[25.0 * PI]);
    let parts = run(|cx| split_sheet(&b, &z5, cx)).unwrap();
    assert_eq!(parts.len(), 2);
    for p in &parts {
        let a: f64 = faces(&p.body).iter().map(|&f| area(&p.body, f)).sum();
        same(&[a], &[25.0 * PI]);
    }
}

#[test]
fn a_nurbs_face_by_a_nurbs_tube_and_a_plane_crossing_on_it() {
    // A NURBS tube about the line y = 3, z = 5 (along x), radius 1.5, meets the half tube in two
    // closed loops, one each side of x = 0; z = 5 halves the face and each loop. Neither cut
    // is a line or a conic on the NURBS face, so they cross where their pcurves meet in uv:
    // six pieces, adding to the face's 50 pi, mirror pairs across z = 5 of equal area.
    let b = half_tube();
    let f = faces(&b);
    let c = Cylinder::new(
        frame([-20.0, 3.0, 5.0], [1.0, 0.0, 0.0]),
        Length::from_mm(1.5),
        Sense::Forward,
    )
    .unwrap();
    let tube = nurbs_sheet(
        &Surface::Cylinder(c),
        Extent2d::from_bounds(0.0, 0.0, 3.0 * PI, 40.0).unwrap(),
    );
    let z5 = plane([0.0, 0.0, 5.0], [0.0, 0.0, 1.0]);
    let done = run(|cx| split_faces(&b, &f, &[sheet_tool(&tube), Tool::Surface(&z5)], cx)).unwrap();
    let got = piece_areas(&done, f[0]);
    assert_eq!(got.len(), 6, "{got:?}");
    same(&[got.iter().sum()], &[50.0 * PI]);
    for pair in got.chunks(2) {
        same(&pair[..1], &pair[1..]);
    }
}

#[test]
fn a_nurbs_face_by_a_nurbs_tube_tangent_at_a_crossing_and_a_plane() {
    // PF1256: the tube of radius 2 about y = 3, z = 5 touches the half tube at (0, 5, 5),
    // where the two surfaces are tangent and their intersection, a figure eight, crosses
    // itself; z = 5 runs through the node too. Six pieces: each lobe halved by z = 5, and the
    // face outside the lobes halved. A lobe on the r 5 face at angle phi from +x spans
    // z = 5 +- sqrt(4 - (5 sin phi - 3)^2); with 5 sin phi = 3 + 2 sin psi its area is
    // the integral of 8 cos^2 psi / cos phi over psi in [-pi/2, pi/2] (Simpson below), and
    // each half is half of it.
    let b = half_tube();
    let f = faces(&b);
    let c = Cylinder::new(
        frame([-20.0, 3.0, 5.0], [1.0, 0.0, 0.0]),
        Length::from_mm(2.0),
        Sense::Forward,
    )
    .unwrap();
    let tube = nurbs_sheet(
        &Surface::Cylinder(c),
        Extent2d::from_bounds(0.0, 0.0, 4.0 * PI, 40.0).unwrap(),
    );
    let z5 = plane([0.0, 0.0, 5.0], [0.0, 0.0, 1.0]);
    let done = run(|cx| split_faces(&b, &f, &[sheet_tool(&tube), Tool::Surface(&z5)], cx)).unwrap();
    let lobe = {
        let g = |psi: f64| {
            let s = (3.0 + 2.0 * scx_num::fmath::sin(psi)) / 5.0;
            let c = (1.0 - s * s).sqrt();
            if c > 0.0 {
                {
                    let cp = scx_num::fmath::cos(psi);
                    8.0 * cp * cp / c
                }
            } else {
                0.0
            }
        };
        let n = 20_000;
        let h = PI / f64::from(n);
        let sum: f64 = (0..=n)
            .map(|i| {
                let w = if i == 0 || i == n {
                    1.0
                } else if i % 2 == 1 {
                    4.0
                } else {
                    2.0
                };
                w * g(-PI / 2.0 + f64::from(i) * h)
            })
            .sum();
        sum * h / 3.0
    };
    let half = lobe / 2.0;
    let rest = (50.0 * PI - 2.0 * lobe) / 2.0;
    same(
        &piece_areas(&done, f[0]),
        &[half, half, half, half, rest, rest],
    );
}

/// A sheet standing on its straight side `y = z = 0`, `x` from 0 to 10, as a ball's pipe on the crease it
/// was rolled over: `y = 2 v`, `z = 2 v (1 - v) a + 5 v^2` with `a` from `next[0]` to `next[1]` along x.
fn beside(next: [f64; 2]) -> Brep {
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};
    let points = [(0.0, next[0]), (10.0, next[1])]
        .into_iter()
        .flat_map(|(x, a)| [[x, 0.0, 0.0], [x, 1.0, a], [x, 2.0, 5.0]])
        .collect();
    let n = NurbsSurface::new(
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        Net::new(2, 3, points).unwrap(),
        None,
    )
    .unwrap();
    let loops = box_loops(&n.domain()).unwrap();
    let on = Surface::Nurbs(Arc::new(n.clone()));
    let doc = Document::default();
    iso_sheet(&on, &n, loops, true, &mut Budget::unlimited(), doc)
        .unwrap()
        .0
}

#[test]
fn a_pipe_beside_a_plane_is_not_cut_and_one_that_dips_through_it_is() {
    // PF6891. Tangent to z = 0 at x = 0 and clear of it on the way to x = 10: nothing to cut.
    let z0 = plane([0.0; 3], [0.0, 0.0, 1.0]);
    let clear = beside([0.0, 3.0]);
    let f = faces(&clear);
    let done = run(|cx| split_faces(&clear, &f, &[Tool::Surface(&z0)], cx)).unwrap();
    assert_eq!(piece_areas(&done, f[0]).len(), 1);
    // With a = 4 u - 1 it is under the plane where v (5 - 2 a) < -2 a, u < 1/4: that piece's area by
    // the midpoint rule on S = (10 u, 2 v, z).
    let dips = beside([-1.0, 3.0]);
    let f = faces(&dips);
    let done = run(|cx| split_faces(&dips, &f, &[Tool::Surface(&z0)], cx)).unwrap();
    let n = 2000;
    let mut under = 0.0;
    for i in 0..n {
        let u = 0.25 * (f64::from(i) + 0.5) / f64::from(n);
        let a = 4.0 * u - 1.0;
        let top = -2.0 * a / (5.0 - 2.0 * a);
        for j in 0..200 {
            let v = top * (f64::from(j) + 0.5) / 200.0;
            let (zu, zv) = (8.0 * v * (1.0 - v), 2.0 * a * (1.0 - 2.0 * v) + 10.0 * v);
            let cell = 0.25 / f64::from(n) * top / 200.0;
            under += cell * (4.0 * zu * zu + 100.0 * zv * zv + 400.0).sqrt();
        }
    }
    let got = piece_areas(&done, f[0]);
    assert_eq!(got.len(), 2, "{got:?}");
    assert!((got[0] - under).abs() < 1e-4, "{got:?}, {under}");
}

/// A sheet 100 square at `z = 1`: a flat base moved 1 up, its net fitted under Sample. With
/// `bump`, the base has a bump 1 high and 9 wide between the fit's samples (control point 5 of
/// 11 each way acts on parameters 0.23 to 0.32 alone), which the net lacks. The sheet's edges
/// are the net's, the face the definition.
fn sampled_offset_sheet(bump: bool) -> Brep {
    use scx_num::Proofs;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, NurbsSurface};
    use scx_surface::{Offset, Procedural, WholeBox};
    let mut k = vec![0.0; 5];
    k.extend([0.23, 0.25, 0.265, 0.285, 0.30, 0.32]);
    k.extend([1.0; 5]);
    let n = k.len() - 5;
    let g: Vec<f64> = (0..n)
        .map(|i| k[i + 1..i + 5].iter().sum::<f64>() / 4.0)
        .collect();
    let at = |i: usize, j: usize| {
        let z = if bump && (i, j) == (5, 5) { 1.0 } else { 0.0 };
        [100.0 * g[i], 100.0 * g[j], z]
    };
    let points = (0..n).flat_map(|i| (0..n).map(move |j| (i, j)));
    let points = points.map(|(i, j)| at(i, j)).collect();
    let kv = || KnotVector::new(4, k.clone()).unwrap();
    let base = NurbsSurface::new(kv(), kv(), Net::new(n, n, points).unwrap(), None).unwrap();
    let whole = Extent2d::from_bounds(0.0, 0.0, 1.0, 1.0).unwrap();
    let offset = Offset::regular_on(
        Surface::Nurbs(Arc::new(base)),
        Length::from_mm(1.0),
        whole,
        (whole, &WholeBox),
        (1e-5, Proofs::Sample),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    let p = Arc::new(Procedural::new(offset).unwrap());
    assert!(p.pad_is_estimate() && p.net_pad() < 1e-9);
    let sheet = iso_sheet(
        &Surface::Nurbs(Arc::clone(p.shared_net())),
        p.net(),
        box_loops(&p.net().domain()).unwrap(),
        true,
        &mut Budget::unlimited(),
        Document::default(),
    )
    .unwrap()
    .0;
    let id = sheet.faces().next().unwrap().id();
    let mut d = sheet.into_draft();
    d.face_mut(id).unwrap().surface = Surface::Procedural(p);
    d.finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

/// Row PF7071: a block over the bump alone, its bottom at `z = 1.236`, between what the net has
/// there (1) and what the face has (1.371). Under Prove the face's net is no longer taken for
/// it on the samples' word: the block is refused, naming the face, where it left the sheet whole
/// in silence (and an empty common part). Under Sample the net is still read, and what is left
/// says on whose word (`Owed::SampledRoots`, `Owed::OffsetFit`).
#[test]
fn a_block_over_what_a_sampled_net_missed_is_refused_under_prove() {
    use scx_boolean::{BooleanError, BooleanOp, BooleanUnsupported, boolean};
    use scx_brep::Entity;
    use scx_num::Proofs;
    let sheet = sampled_offset_sheet(true);
    let id = sheet.faces().next().unwrap().id();
    let block = block_at([26.5, 26.5, 1.236], [2.0, 2.0, 30.0]);
    let ask = |op, proofs| under(proofs, |cx| boolean(&sheet, &block, op, cx));
    for op in [BooleanOp::Subtract, BooleanOp::Intersect] {
        let got = ask(op, Proofs::Prove);
        assert!(
            matches!(
                got,
                Err(BooleanError::Unsupported(BooleanUnsupported::Nurbs { at, .. })) if at == Entity::Face(id)
            ),
            "{op:?}: {:?}",
            got.map(|d| d.body.faces().len())
        );
    }
    let left = ask(BooleanOp::Subtract, Proofs::Sample).unwrap().body;
    assert_eq!(owed_by_the_net(&left), [true; 2]);
}

/// Row PF7071: a sampled net that is right is proved so and read as before. A post 20 square
/// through the sheet cuts a square hole in it, or the square out of it, under Prove and Sample alike, and
/// under Prove nothing left owes the fit.
#[test]
fn a_block_through_a_sampled_net_that_holds_cuts_it_in_both_modes() {
    use scx_boolean::{BooleanOp, boolean};
    use scx_num::Proofs;
    let sheet = sampled_offset_sheet(false);
    let block = block_at([40.0, 40.0, -5.0], [20.0, 20.0, 30.0]);
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for (op, edges) in [(BooleanOp::Subtract, 8), (BooleanOp::Intersect, 4)] {
            let got = under(proofs, |cx| boolean(&sheet, &block, op, cx))
                .unwrap()
                .body;
            assert_eq!(
                (got.faces().len(), got.edges().len()),
                (1, edges),
                "{proofs:?} {op:?}"
            );
            // the cut's corners stand at the post's, on the sheet
            let near = |x: f64| (x - 40.0).abs().min((x - 60.0).abs()) < 1e-4;
            let on = |v: &Point3| near(v.x) && near(v.y) && (v.z - 1.0).abs() < 1e-4;
            let corners = got.vertices().map(scx_brep::Vertex::point).filter(on);
            assert_eq!(corners.count(), 4, "{proofs:?} {op:?}");
            let sample = proofs == Proofs::Sample;
            let all: Vec<_> = got.edges().map(scx_brep::op::Marks::of_edge).collect();
            assert_eq!(
                owed_by_the_net(&got),
                [sample; 2],
                "{proofs:?} {op:?} {all:?}"
            );
        }
    }
}

/// Row PF7071 (review 1222yP): the debt of a sampled net's proof reaches the result wherever the
/// answer rests on the net, under Defer and Sample. The block over the bump the net lacks:
/// taken from the sheet it leaves it whole, and with every edge and vertex owing a retry
/// already those stay and the net's debt is a warning; less the sheet, or in common with it, it
/// leaves nothing of the sheet at all.
#[test]
fn a_sampled_nets_debt_reaches_the_result_with_no_slot_for_it() {
    use scx_boolean::{BooleanOp, boolean};
    use scx_brep::op::{Done, Marks, WarningKind};
    use scx_num::cert::{Basis, Recorded};
    use scx_num::units::Accuracy;
    use scx_num::{Owed, Proofs};
    let owes = |d: &Done<_>| {
        let warned = |k| matches!(k, WarningKind::Deferred { owed } if owed == Owed::OffsetFit);
        let on = scx_brep::op::deferred(&d.body);
        [
            on.iter().any(|&(_, o)| o == Owed::OffsetFit),
            d.report.warnings.iter().any(|w| warned(w.kind)),
        ]
    };
    let sheet = sampled_offset_sheet(true);
    let block = block_at([26.5, 26.5, 1.236], [2.0, 2.0, 30.0]);
    let mut full = sheet.clone().into_draft();
    let retry = Arc::new(Recorded {
        acc: Accuracy::ZERO,
        basis: Basis::Sampled {
            owed: Owed::PinRetry,
        },
    });
    let edges: Vec<_> = full.edges().map(scx_brep::Edge::id).collect();
    let ends: Vec<_> = full.vertices().map(scx_brep::Vertex::id).collect();
    for e in edges {
        full.edge_mut(e).unwrap().accuracy = Some(Arc::clone(&retry));
    }
    for v in ends {
        full.vertex_mut(v).unwrap().accuracy = Some(Arc::clone(&retry));
    }
    let full = full
        .finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0;
    for proofs in [Proofs::Defer, Proofs::Sample] {
        let ask = |a: &Brep, b: &Brep, op| under(proofs, |cx| boolean(a, b, op, cx)).unwrap();
        let free = ask(&sheet, &block, BooleanOp::Subtract);
        assert_eq!(owes(&free), [true, false], "{proofs:?}");

        let taken = ask(&full, &block, BooleanOp::Subtract);
        assert_eq!(owes(&taken), [false, true], "{proofs:?}");
        // the retries stay. The march's own decision under Sample goes on one edge whatever
        // that owes, as every decision does (`Brep::owe`), beside the retry there (row PF7569),
        // and the body keeps the retry's note.
        let retry = |m: Marks| m.0.sampled().any(|o| o == Owed::PinRetry);
        let on: Vec<Marks> = taken.body.edges().map(Marks::of_edge).collect();
        let decided = (on.iter()).filter(|m| m.0.decided().any(|o| o == Owed::MarchCert));
        let over = usize::from(proofs == Proofs::Sample);
        assert_eq!(decided.count(), over, "{proofs:?} {on:?}");
        assert_eq!(on.iter().filter(|&&m| retry(m)).count(), 4, "{on:?}");
        assert!(taken.body.vertices().all(|v| retry(Marks::of_vertex(v))));
        if proofs == Proofs::Sample {
            let note = Basis::Sampled {
                owed: Owed::PinRetry,
            };
            assert!(taken.body.noted().contains(&note));
        }

        let gone = ask(&block, &sheet, BooleanOp::Subtract);
        assert_eq!(gone.body.faces().len(), 6, "{proofs:?}");
        assert!(owes(&gone).contains(&true), "{proofs:?}");

        let none = ask(&sheet, &block, BooleanOp::Intersect);
        assert_eq!(none.body.faces().len(), 0, "{proofs:?}");
        assert_eq!(owes(&none), [false, true], "{proofs:?}");
    }
}

/// Whether `body` owes the decision that a face was read by samples (kept on the body, whatever
/// its edges owe besides), and whether some entity says a sampled net's proof was skipped.
fn owed_by_the_net(body: &Brep) -> [bool; 2] {
    use scx_num::Owed;
    let decided = (body.noted().iter()).any(|b| b.decided() == Some(Owed::SampledRoots));
    let deferred = scx_brep::op::deferred(body);
    [decided, deferred.iter().any(|&(_, o)| o == Owed::OffsetFit)]
}

fn under<T>(proofs: scx_num::Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn block_at(corner: [f64; 3], size: [f64; 3]) -> Brep {
    let at = frame(corner, [0.0, 0.0, 1.0]);
    scx_testkit::bodies::made::block(&at, size.map(Length::from_mm), &Document::default())
        .unwrap()
        .body
}

/// A net the cut takes whole leaves its debt on what the cut worked on, not on the sheet it never
/// reached (row `PF9998`): with one tool, and with the net gone at the first of two.
#[test]
fn a_net_cut_away_leaves_no_debt_on_a_sheet_beside() {
    use scx_boolean::{BooleanOp, Faces, Membership, Rule, boolean, merge};
    use scx_brep::Entity;
    use scx_num::{Owed, Proofs};
    let doc = Document::default();
    let up = |x: f64, y: f64| plane_sheet([x, y, 1.0], [0.0, 0.0, 1.0], 10.0);
    let (far, net, cut) = (
        up(-100.0, 0.0),
        sampled_offset_sheet(false),
        up(120.0, 50.0),
    );
    let part = scx_brep::compound(&[&far, &net, &cut], &doc).unwrap().0;
    let one = block_at([-5.0; 3], [125.0, 110.0, 10.0]);
    let first = block_at([-5.0; 3], [110.0, 110.0, 10.0]);
    let second = block_at([108.0, -5.0, -5.0], [12.0, 110.0, 10.0]);
    for proofs in [Proofs::Defer, Proofs::Sample] {
        let whole = under(proofs, |cx| boolean(&part, &one, BooleanOp::Subtract, cx)).unwrap();
        let steps = under(proofs, |cx| {
            // the sheets are what stands in no tool, seen from both sides
            let none =
                |p: Membership, q: Membership| (p, q) == (Membership::NONE, Membership::NONE);
            let rule = Rule {
                solid: &|_| false,
                faces: Faces::Where(&none),
            };
            merge(&[&part, &first, &second], cx)?.select(&rule, cx)
        })
        .unwrap();
        for (how, body) in [("one", &whole.body), ("two", &steps.body)] {
            assert_eq!(body.faces().len(), 2, "{how} {proofs:?}");
            let on: Vec<Entity> = (scx_brep::op::deferred(body).into_iter())
                .filter_map(|(at, o)| (o == Owed::OffsetFit).then_some(at))
                .collect();
            assert!(!on.is_empty(), "{how} {proofs:?}");
            let kept = (body.faces())
                .find(|f| f.bounding_box().unwrap().max().x < -80.0)
                .unwrap();
            let was = far.faces().next().unwrap();
            assert!(kept.same_content(was), "{how} {proofs:?}");
            for u in kept.uses() {
                let e = u.edge();
                assert!(e.accuracy().is_none(), "{how} {proofs:?}: {:?}", e.id());
                assert!(!on.contains(&Entity::Edge(e.id())));
                assert!(
                    e.ends()
                        .into_iter()
                        .all(|v| !on.contains(&Entity::Vertex(v)))
                );
            }
        }
    }
}
