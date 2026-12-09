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
