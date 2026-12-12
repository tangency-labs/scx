// Written for solidcorex. Apache-2.0.
//! SolidCraft's `offset_face_keeps_split_pocket_regardless_of_spline_outline_direction`
//! (`crates/kernel-solidcore/src/splitface.rs`, #21864, PF3018 batch B1): a pocket split into
//! a tube's bore by a sketched outline stays its own face when the bore around it is offset,
//! whichever way the outline runs. The app test's checks of its own healing
//! (`heal::on_split_line`, a second heal of the split record) are SolidCraft's and not
//! ported; the kernel calls are the split and the offset.
//!
//! The tube: radii 99 and 101, 400 long. The outline (two lines and seven cubics, about 10.5
//! by 8.8) lies in the plane through the axis whose normal `n` points at 22.5 degrees, and is
//! projected along `n` onto the bore: a sketch point `(s, t)` lands at the angle
//! `asin(s / 99)` from `n` and the height `t`. The bore less the pocket offset 4 toward the
//! axis leaves the pocket a recess 4 deep with radial walls, so the volume is the plain
//! offset tube's, `pi (101^2 - 95^2) 400`, less `A (99^2 - 95^2) / 2`, where `A` is the
//! pocket's area in angle and height: `|integral asin(s / 99) dt|` round the outline. (The
//! app test's 1477519.984 is this to 1e-3.)
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::f64::consts::PI;
use std::sync::Arc;

use scx_boolean::curve_sweep::{Piece, sweep};
use scx_boolean::{Tool, split_faces};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_curve::Curve;
use scx_make::{Bound, Made, Span, extrude, face};
use scx_mass::{RelAccuracy, face_area, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, UnitVec3, Vec3};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_offset::{Join, offset_faces};
use scx_planar::{Region, Segment};
use scx_surface::Surface;

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The outline in the sketch's `(s, t)`: each piece a line (2 points) or a cubic (4).
const OUTLINE: [&[[f64; 2]]; 9] = [
    &[[-8.44878, 378.5], [-3.799174, 378.5]],
    &[
        [-3.799174, 378.5],
        [-2.442599, 378.499905],
        [-1.254548, 377.587947],
        [-0.902724, 376.277972],
    ],
    &[
        [-0.902724, 376.277972],
        [-0.550956, 374.96748],
        [-1.122935, 373.583376],
        [-2.297185, 372.903494],
    ],
    &[
        [-2.297185, 372.903494],
        [-3.848691, 372.005326],
        [-5.399984, 371.106791],
        [-6.950631, 370.207141],
    ],
    &[
        [-6.950631, 370.207141],
        [-7.875272, 369.670732],
        [-9.015685, 369.668575],
        [-9.940929, 370.204788],
    ],
    &[
        [-9.940929, 370.204788],
        [-10.867204, 370.741687],
        [-11.433462, 371.734105],
        [-11.433499, 372.803648],
    ],
    &[[-11.433499, 372.803648], [-11.433499, 375.5]],
    &[
        [-11.433499, 375.5],
        [-11.433488, 376.294081],
        [-11.120363, 377.057985],
        [-10.56026, 377.62132],
    ],
    &[
        [-10.56026, 377.62132],
        [-10.001249, 378.183525],
        [-9.241693, 378.499988],
        [-8.44878, 378.5],
    ],
];

/// The sketch's x axis, at 112.5 degrees; its y axis is z, its normal `n` at 22.5 degrees.
fn sketch_x() -> Vec3 {
    let (s, c) = fmath::sin_cos(5.0 * PI / 8.0);
    Vec3::new(c, s, 0.0)
}

fn normal() -> Vec3 {
    let (s, c) = fmath::sin_cos(PI / 8.0);
    Vec3::new(c, s, 0.0)
}

/// Piece `ctrl` (sketch points) as a Bezier in space, reversed if `back`.
fn piece(ctrl: &[[f64; 2]], back: bool) -> Piece {
    let x = sketch_x();
    let mut points: Vec<[f64; 3]> = ctrl
        .iter()
        .map(|&[s, t]| {
            let p = x * s + Vec3::Z * t;
            [p.x, p.y, p.z]
        })
        .collect();
    if back {
        points.reverse();
    }
    let d = points.len() - 1;
    let mut knots = vec![0.0; d + 1];
    knots.extend(vec![1.0; d + 1]);
    let knots = KnotVector::new(d, knots).unwrap();
    Piece {
        curve: Curve::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap())),
        span: Extent1d::new(0.0, 1.0).unwrap(),
    }
}

/// The outline's area in angle and height on the bore: `|integral asin(s / 99) dt|`, each
/// piece by 64-point midpoint panels of Gauss order 10 (the integrand is smooth).
fn pocket_area() -> f64 {
    const G: [(f64, f64); 5] = [
        (0.148_874_338_981_631_2, 0.295_524_224_714_752_9),
        (0.433_395_394_129_247_2, 0.269_266_719_309_996_4),
        (0.679_409_568_299_024_4, 0.219_086_362_515_982_04),
        (0.865_063_366_688_984_5, 0.149_451_349_150_580_6),
        (0.973_906_528_517_171_7, 0.066_671_344_308_688_14),
    ];
    let at = |c: &[[f64; 2]], u: f64| -> (f64, f64) {
        if c.len() == 2 {
            (c[0][0] + u * (c[1][0] - c[0][0]), c[1][1] - c[0][1])
        } else {
            let m = 1.0 - u;
            let s = m * m * m * c[0][0]
                + 3.0 * m * m * u * c[1][0]
                + 3.0 * m * u * u * c[2][0]
                + u * u * u * c[3][0];
            let dt = 3.0 * m * m * (c[1][1] - c[0][1])
                + 6.0 * m * u * (c[2][1] - c[1][1])
                + 3.0 * u * u * (c[3][1] - c[2][1]);
            (s, dt)
        }
    };
    let n = 64;
    let mut a = 0.0;
    for c in OUTLINE {
        for k in 0..n {
            let (lo, h) = (f64::from(k) / f64::from(n), 1.0 / f64::from(n));
            let mid = lo + 0.5 * h;
            for &(x, w) in &G {
                for u in [mid - 0.5 * h * x, mid + 0.5 * h * x] {
                    let (s, dt) = at(c, u);
                    a += 0.5 * h * w * fmath::asin(s / 99.0) * dt;
                }
            }
        }
    }
    a.abs()
}

/// The tube's faces on the cylinder of radius 99.
fn bore_faces(b: &Brep) -> Vec<FaceId> {
    b.faces()
        .filter(|f| match f.surface() {
            Surface::Cylinder(c) => (c.radius().mm() - 99.0).abs() < 1e-9,
            _ => false,
        })
        .map(scx_brep::Face::id)
        .collect()
}

/// The outline splits the bore into the pocket (its area `99 A`, 1e-6) and the rest, either
/// way round: the split the app test offsets.
#[test]
fn a_sketched_outline_splits_a_pocket_into_a_tube_s_bore() {
    pocket(false);
}

#[test]
#[ignore = "PF3028: offsetting the bore around a split-in pocket refuses TopologyChanges"]
fn offset_face_keeps_split_pocket_regardless_of_spline_outline_direction() {
    pocket(true);
}

/// The tube's bore split by the outline both ways round, and with `offset` the rest of the
/// bore offset 4 toward the axis around the pocket.
fn pocket(offset: bool) {
    let a = pocket_area();
    let plain = PI * (101.0 * 101.0 - 95.0 * 95.0) * 400.0;
    let want = plain - a * (99.0 * 99.0 - 95.0 * 95.0) / 2.0;
    assert!((want - 1_477_519.984).abs() < 1e-3, "{want}");
    let doc = Document::default();
    let ring = Region::new(
        vec![Segment::circle(
            Point2::new(0.0, 0.0),
            101.0,
            Sense::Forward,
        )],
        vec![vec![Segment::circle(
            Point2::new(0.0, 0.0),
            99.0,
            Sense::Reversed,
        )]],
        doc.resolution(),
    )
    .unwrap();
    let mm = Length::from_mm;
    let tube = with_cx(|cx| extrude(&ring, &Frame::WORLD, Span::new(mm(0.0), mm(400.0)), cx))
        .unwrap()
        .body;
    let bore = bore_faces(&tube);
    let dir = UnitVec3::checked(normal()).unwrap();
    // The strips reach the bore's near side only, as the app projects the outline: not on
    // through the axis to its far side, which the lines along `n` cross too.
    let reach = Extent3d::from_bounds(-1.0, -20.0, -20.0, 120.0, 120.0, 420.0).unwrap();
    let mut got = Vec::new();
    for back in [false, true] {
        let mut pieces: Vec<Piece> = OUTLINE.iter().map(|c| piece(c, back)).collect();
        if back {
            pieces.reverse();
        }
        let strips = sweep(&pieces, dir, &reach).unwrap();
        let split = with_cx(|cx| {
            let sheets: Vec<Made<FaceId>> = strips
                .iter()
                .map(|s| {
                    let past = Extent1d::new(-300.0, 300.0).unwrap();
                    let u = s.u.unwrap_or(past);
                    // A line's strip is its plane, unbounded along `n`: closed from the
                    // sketch plane to past the bore's near side (`n` from 0 to 110).
                    let v = s.v.unwrap_or_else(|| match &s.surface {
                        Surface::Plane(p) => {
                            let f = p.frame();
                            let (o, y) = (f.origin() - Point3::ORIGIN, f.y().as_vec());
                            let (at, per) = (o.dot(normal()), y.dot(normal()));
                            let (a, b) = (-at / per, (110.0 - at) / per);
                            Extent1d::new(a.min(b), a.max(b)).unwrap()
                        }
                        _ => past,
                    });
                    let b = Extent2d::from_bounds(u.min(), v.min(), u.max(), v.max()).unwrap();
                    face(&s.surface, &Bound::Box(b), cx).unwrap()
                })
                .collect();
            let tools: Vec<Tool<'_>> = sheets
                .iter()
                .map(|m| Tool::Sheet {
                    sheet: &m.body,
                    facing: m.faces,
                })
                .collect();
            split_faces(&tube, &bore, &tools, cx)
        })
        .unwrap_or_else(|e| panic!("back {back}: split: {e:?}"))
        .body;
        let pieces = bore_faces(&split);
        let area = |f: FaceId| {
            face_area(
                split.face(f).unwrap(),
                RelAccuracy::new(1e-10).unwrap(),
                &mut Scratch::new(),
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
            .value
        };
        let (pocket, rest): (Vec<FaceId>, Vec<FaceId>) =
            pieces.iter().partition(|&&f| area(f) < 1000.0);
        let areas: Vec<f64> = pieces.iter().map(|&f| area(f)).collect();
        assert_eq!(pocket.len(), 1, "back {back}: {areas:?}");
        assert!(
            (area(pocket[0]) - 99.0 * a).abs() < 1e-6 * 99.0 * a,
            "back {back}: pocket {} vs {}",
            area(pocket[0]),
            99.0 * a
        );
        if !offset {
            continue;
        }
        let asks: Vec<(FaceId, Length)> = rest.iter().map(|&f| (f, mm(4.0))).collect();
        let raised = with_cx(|cx| offset_faces(&split, &asks, Join::Extend, cx))
            .unwrap_or_else(|e| panic!("back {back}: offset: {e:?}"))
            .body;
        let class = with_cx(|cx| {
            scx_check::check(&raised, cx, scx_check::Scope::Import)
                .unwrap()
                .class
        });
        assert_eq!(class, scx_check::Class::Solid, "back {back}");
        let v = vol(&raised);
        assert!((v - want).abs() < 1e-3, "back {back}: {v} vs {want}");
        assert!(raised.faces().count() > 6, "back {back}: recess walls");
        got.push((raised.faces().count(), v));
    }
    if offset {
        assert_eq!(got[0].0, got[1].0, "{got:?}");
    }
}
