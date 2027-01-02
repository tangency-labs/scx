// Written for solidcorex. Apache-2.0.
//! `thicken` of a sheet on a B-spline, its rim on iso lines of the face (research 88 rows
//! `PF655`, `PF509`): the walls planar or ruled, the volumes against closed forms and the
//! Steiner integral of the sheet itself.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use core::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_4, PI, SQRT_2};
use std::sync::Arc;

use scx_boolean::{Cut, imprint_curves};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document, Entity, UseGeom};
use scx_check::{Class, Scope};
use scx_curve::{Curve, Curve2};
use scx_make::loft::loft_sheet;
use scx_make::{BodyKind, Bound, PatchSide, SplineBody, SplineEdge, SplineFace};
use scx_mass::{RelAccuracy, area, volume};
use scx_num::Proofs;
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::{Frame, Sense};
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_offset::{
    Join, OffsetError, OffsetFacesError, OffsetSurfaceError, OffsetUnsupported, Part, SheetWhy,
    Thicken, offset_faces, shell, thicken,
};
use scx_surface::{Plane, Surface};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn thick(sheet: &Brep, how: Thicken) -> Result<Brep, OffsetError> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    thicken(sheet, how, Join::Extend, &mut cx).map(|d| d.body)
}

pub(crate) fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn sound(b: &Brep) {
    let class = scx_check::check(
        b,
        &mut PlainCx::new().cx(&Document::default()),
        Scope::Import,
    )
    .unwrap()
    .class;
    assert_eq!(class, Class::Solid);
}

fn close(what: &str, got: f64, want: f64, tol: f64) {
    assert!((got - want).abs() <= tol, "{what}: {got} vs {want}");
}

fn faces(b: &Brep) -> [usize; 2] {
    let planes = b
        .faces()
        .filter(|f| matches!(f.surface(), Surface::Plane(_)))
        .count();
    [planes, b.faces().len() - planes]
}

/// The sheet of a net of `rows` by 2 points, degree `p` by 1, on one Bézier piece.
fn sheet_of(p: usize, rows: &[[[f64; 3]; 2]], weights: Option<Vec<f64>>) -> Brep {
    let n = rows.len();
    let knots = [vec![0.0; p + 1], vec![1.0; p + 1]].concat();
    let s = NurbsSurface::new(
        KnotVector::new(p, knots).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        Net::new(n, 2, rows.iter().flatten().copied().collect()).unwrap(),
        weights.map(|w| Net::new(n, 2, w).unwrap()),
    )
    .unwrap();
    scx_make::nurbs_sheet(s, None, &mut PlainCx::new().cx(&Document::default()))
        .unwrap()
        .body
}

/// The sheet `z = 0.15 cos(pi x / 2) cos(pi y / 2)` over a square of side `n`, read at the
/// Greville points of `n` spans of degree 5 each way: its rim stands on crests, where the normal
/// lies in the rim's own plane.
fn wavy_sheet(n: u32) -> Brep {
    let p = 5;
    let mut knots = vec![0.0; p + 1];
    knots.extend((1..n).map(f64::from));
    knots.extend(vec![f64::from(n); p + 1]);
    let k = KnotVector::new(p, knots).unwrap();
    let count = k.point_count();
    let at: Vec<f64> = (0..count)
        .map(|i| k.knots()[i + 1..=i + p].iter().sum::<f64>() / 5.0)
        .collect();
    let c = |x: f64| scx_num::fmath::cos(PI / 2.0 * x);
    let points = at
        .iter()
        .flat_map(|&x| at.iter().map(move |&y| [x, y, 0.15 * c(x) * c(y)]))
        .collect();
    let net = Net::new(count, count, points).unwrap();
    let s = NurbsSurface::new(k.clone(), k, net, None).unwrap();
    scx_make::nurbs_sheet(s, None, &mut PlainCx::new().cx(&Document::default()))
        .unwrap()
        .body
}

/// Issue #4013: a sheet of 40 spans each way, wavy both ways, thickened by 0.5. Its offset's fit
/// ends at the search's cap past the body's aim and within the coarser one, so the wall is that net
/// and the retry is owed: it was refused `SheetWhy::Net`. The volume is `d A - d^2 I(H) + d^3 I(K) / 3`
/// (`H`, `K` the mean and Gaussian curvature toward the wall), integrated over the net itself, 10
/// Gauss points a span each way, by a program apart from scx: 801.082652. The wall stands within a
/// ten-thousandth of 0.5 of the exact offset, over an area of 1602.2, and says how near.
#[test]
fn a_sheet_of_many_spans_is_thickened_by_the_fit_its_cap_leaves() {
    let sheet = wavy_sheet(40);
    let (doc, stop) = (Document::default(), Stop::new());
    let settings = Settings::new().with_proofs(Proofs::Sample);
    let mut scratch = Scratch::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let made = thicken(&sheet, Thicken::Out(mm(0.5)), Join::Extend, &mut cx).unwrap();
    close("volume", vol(&made.body), 801.082_652, 1e-3);
    assert_eq!(made.body.faces().len(), 6);
    let full = scx_check::check(&made.body, &mut cx, Scope::Full).unwrap();
    assert_eq!(full.class, Class::Solid, "{:?}", full.list);
    // the wall's face says how far it may be off, and is no farther at 161 x 161 parameters
    let [raised] = made.report.raised.as_slice() else {
        panic!("{:?}", made.report.raised)
    };
    let off = raised.after.length().mm();
    assert!(
        raised.before.length().mm() < off && off <= 0.5e-4,
        "{off:e}"
    );
    let Entity::Face(wall) = raised.entity else {
        panic!("{raised:?}")
    };
    let base = sheet.faces().next().unwrap().surface();
    let wall = made.body.face(wall).unwrap().surface();
    let worst = (0..=160)
        .flat_map(|i| (0..=160).map(move |j| Point2::new(0.25 * f64::from(i), 0.25 * f64::from(j))))
        .map(|uv| {
            let n = base.normal(uv, [Approach::Above; 2]).unwrap().as_vec();
            wall.point(uv).distance(base.point(uv) + n * 0.5)
        })
        .fold(0.0, f64::max);
    assert!(worst <= off, "{worst:e} past {off:e}");
    let owed = |o: Owed| {
        let owes = |k: &WarningKind| matches!(k, WarningKind::Sampled { owed } if *owed == o);
        made.report.warnings.iter().any(|w| owes(&w.kind))
    };
    assert!(owed(Owed::PinRetry), "{:?}", made.report.warnings);
}

/// `z = x^2 / 8` over `|x| <= 4`, 10 long in y.
fn trough() -> Brep {
    let row = |x: f64, z: f64| [[x, 0.0, z], [x, 10.0, z]];
    sheet_of(2, &[row(-4.0, 2.0), row(0.0, -2.0), row(4.0, 2.0)], None)
}

/// The trough's solid on its side of the focus by `up` and on the other by `down`: the
/// parabola's arc length `L` and turn `theta = pi / 2` give `h (t L -+ t^2 theta / 2)`.
fn trough_volume(up: f64, down: f64) -> f64 {
    let l = 4.0 * 2f64.sqrt() + 4.0 * scx_num::fmath::ln(1.0 + 2f64.sqrt());
    10.0 * ((up + down) * l - (up * up - down * down) * PI / 4.0)
}

/// PF509: the parabolic trough thickened 1 towards its focus, away from it and both ways. Its
/// four rims lie in planes with the sheet's normals, so its walls are planes.
#[test]
fn a_parabolic_trough_thickens_to_its_closed_form() {
    let sheet = trough();
    let focus = Point3::new(0.0, 5.0, 0.5);
    let toward = Thicken::Toward {
        point: focus,
        thickness: mm(1.0),
    };
    let away = Thicken::Toward {
        point: Point3::new(0.0, 5.0, -0.5),
        thickness: mm(1.0),
    };
    // up is the natural normal, towards the focus
    let both = Thicken::Both {
        out: mm(0.5),
        inside: mm(0.75),
    };
    for (name, how, want) in [
        ("toward", toward, trough_volume(1.0, 0.0)),
        ("away", away, trough_volume(0.0, 1.0)),
        ("both", both, trough_volume(0.5, 0.75)),
    ] {
        let made = thick(&sheet, how).unwrap();
        sound(&made);
        assert_eq!(faces(&made), [4, 2], "{name}");
        // the net is within half the zone (5e-7) of the offset: that over the area at most
        close(name, vol(&made), want, 1e-6 * 110.0);
    }
    close(
        "the case's",
        trough_volume(1.0, 0.0),
        83.969_504_341_731,
        1e-12,
    );
}

/// The saddle `(10 a, 10 b, 4 (2a - 1)(2b - 1))` between two skew lines, with these weights.
fn saddle(weights: Option<Vec<f64>>) -> Brep {
    sheet_of(
        1,
        &[
            [[0.0, 0.0, 4.0], [0.0, 10.0, -4.0]],
            [[10.0, 0.0, -4.0], [10.0, 10.0, 4.0]],
        ],
        weights,
    )
}

/// The [`saddle`]'s area and the integral of its Gauss curvature `K`. The mean curvature's integral is
/// zero by symmetry, so the layer of `h` to one side holds `h A + h^3 / 3 (integral of K dA)`.
fn saddle_integrals() -> (f64, f64) {
    let (mut area, mut gauss) = (0.0, 0.0);
    let n = 400;
    for i in 0..n {
        for j in 0..n {
            let at = |k: i32| (f64::from(k) + 0.5) / f64::from(n);
            let (p, q) = (0.8 * (2.0 * at(j) - 1.0), 0.8 * (2.0 * at(i) - 1.0));
            let w = 1.0 + p * p + q * q;
            let cell = 100.0 / f64::from(n * n);
            area += w.sqrt() * cell;
            gauss -= 0.16 * 0.16 / (w * w.sqrt()) * cell;
        }
    }
    (area, gauss)
}

/// A saddle between two skew lines: every rim is a line whose normals turn, so every wall is
/// ruled between the line and a spline.
#[test]
fn a_saddle_thickens_between_ruled_walls() {
    let sheet = saddle(None);
    let (area, gauss) = saddle_integrals();
    for how in [Thicken::Out(mm(2.0)), Thicken::In(mm(2.0))] {
        let made = thick(&sheet, how).unwrap();
        sound(&made);
        assert_eq!(faces(&made), [0, 6]);
        close("saddle", vol(&made), 2.0 * area + 8.0 / 3.0 * gauss, 5e-4);
    }
    let both = Thicken::Both {
        out: mm(1.0),
        inside: mm(1.0),
    };
    let made = thick(&sheet, both).unwrap();
    sound(&made);
    close("both", vol(&made), 2.0 * area + 2.0 / 3.0 * gauss, 5e-4);
}

fn changes(r: &Result<Brep, OffsetError>) -> bool {
    matches!(
        r,
        Err(OffsetError::Unsupported(
            OffsetUnsupported::TopologyChanges { .. }
        ))
    )
}

/// The trough's least radius of curvature is 4, on the focus's side: it is built to just
/// short of that and refused past it, and built to any thickness on the other side. Past it
/// the offset folds on the face, refused as that fold (the pin's fold test, row `PF2686`;
/// the sweep's unproved one to one before), the largest wall named at about 4.
#[test]
fn a_trough_thickens_up_to_its_radius() {
    let sheet = trough();
    let made = thick(&sheet, Thicken::Out(mm(3.9))).unwrap();
    close("3.9", vol(&made), trough_volume(3.9, 0.0), 1e-6 * 110.0);
    match thick(&sheet, Thicken::Out(mm(4.1))) {
        Err(OffsetError::Faces(OffsetFacesError::Face {
            cause:
                OffsetSurfaceError::Collapses {
                    part: Part::Fold { .. },
                    at,
                    ..
                },
            ..
        })) => close("largest wall", at.abs(), 4.0, 1e-3),
        r => panic!("{:?}", r.map(|_| ())),
    }
    let made = thick(&sheet, Thicken::In(mm(20.0))).unwrap();
    close("-20", vol(&made), trough_volume(0.0, 20.0), 1e-6 * 440.0);
}

/// A cubic loop open by 2 between its ends, nowhere bent tighter than 4, 10 long in y: its
/// ends' inner normals lean together at 60 to 91.4 and meet at a height of 91.4 / 60 = 1.52.
fn open_loop() -> NurbsSurface<3> {
    let row = |x: f64, z: f64| [[x, 0.0, z], [x, 10.0, z]];
    let rows = [
        row(-1.0, 0.0),
        row(-24.0, 20.0),
        row(24.0, 20.0),
        row(1.0, 0.0),
    ];
    NurbsSurface::new(
        KnotVector::new(3, [[0.0; 4], [1.0; 4]].concat()).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        Net::new(4, 2, rows.concat()).unwrap(),
        None,
    )
    .unwrap()
}

fn loop_sheet(trim: Option<&Bound>) -> Brep {
    let doc = Document::default();
    scx_make::nurbs_sheet(open_loop(), trim, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

/// The loop thickened inwards is built below the height its ends meet at and refused above
/// it, though nothing folds.
#[test]
fn an_open_loop_is_refused_where_its_ends_meet() {
    let sheet = loop_sheet(None);
    sound(&thick(&sheet, Thicken::In(mm(1.5))).unwrap());
    assert!(changes(&thick(&sheet, Thicken::In(mm(1.55)))));
    sound(&thick(&sheet, Thicken::Out(mm(3.0))).unwrap());
}

/// `scx_check::check_feature` of a sheet's thickening under `proofs`.
fn checked(made: &Brep, sheet: &Brep, proofs: Proofs) -> scx_check::Findings {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    scx_check::check_feature(made, sheet, &[], &mut cx).unwrap()
}

/// Row PF6570: what Sample leaves owed ([`Owed::ThickenSweep`]) the feature check asks. The
/// loop at 1.55, whose ends pass through each other, is built and owed, and the check finds
/// faces that cross; at 1.5 it finds none. Neither is ever reported proved: the sweep stays
/// listed as owed.
#[test]
fn the_feature_check_finds_the_meeting_a_sampled_thicken_owes() {
    let sheet = loop_sheet(None);
    for (t, meets) in [(1.5, false), (1.55, true)] {
        let made = thick_under(&sheet, Thicken::In(mm(t)), Proofs::Sample).unwrap();
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let found = checked(&made, &sheet, proofs);
            let crosses = found
                .list
                .iter()
                .any(|f| matches!(f, scx_check::Finding::FacesCross { .. }));
            assert_eq!(crosses, meets, "{t} {proofs:?}: {:?}", found.list);
            assert_eq!(found.is_clean(), !meets, "{t} {proofs:?}: {found:?}");
        }
        let sampled = checked(&made, &sheet, Proofs::Sample);
        assert!(!sampled.is_proved());
        let owes = |o: Owed| sampled.unchecked.iter().any(|(_, x)| *x == o);
        assert!(owes(Owed::ThickenSweep), "{t}: {:?}", sampled.unchecked);
        // every pair of the new faces was asked
        assert!(!owes(Owed::CrossPairs), "{t}: {:?}", sampled.unchecked);
    }
}

/// Row PF6570: the loop trimmed so that its two ends stand at different `y` (each end's
/// quarter cut away beside the other's), thickened to 1.55. The crossing of the whole loop's
/// ends is in the box round the face and not in the solid: Prove builds it, the sweep owed
/// since its search reads the box, and the check of the whole body finds nothing. Its volume
/// is `t L - t^2 theta / 2` over each strip in `y`, `L` the strip's arc and `theta` its turn.
/// Before, the box's crossing refused it.
#[test]
fn a_loop_whose_crossing_is_trimmed_away_thickens() {
    let p = |u: f64, v: f64| Point2::new(u, v);
    let corners = [
        p(0.0, 0.0),
        p(0.7, 0.0),
        p(0.7, 0.6),
        p(1.0, 0.6),
        p(1.0, 1.0),
        p(0.3, 1.0),
        p(0.3, 0.4),
        p(0.0, 0.4),
    ];
    let outer = (0..8)
        .map(|i| scx_planar::Segment::line(corners[i], corners[(i + 1) % 8]))
        .collect();
    let region =
        scx_planar::Region::new(outer, Vec::new(), Document::default().resolution()).unwrap();
    let sheet = loop_sheet(Some(&Bound::Region(region)));
    let t = 1.55;
    let made = thick_under(&sheet, Thicken::In(mm(t)), Proofs::Prove).unwrap();
    let owed = scx_brep::op::deferred(&made);
    assert!(
        owed.iter().any(|(_, o)| *o == Owed::ThickenSweep),
        "{owed:?}"
    );
    let tangent = |u: f64| {
        let (a, b, c) = (
            3.0 * (1.0 - u) * (1.0 - u),
            6.0 * u * (1.0 - u),
            3.0 * u * u,
        );
        Vec3::new(-23.0 * a + 48.0 * b - 23.0 * c, 0.0, 20.0 * a - 20.0 * c)
    };
    // Simpson's rule on 200 cells: the speed is smooth, its error far below the skins'
    let section = |a: f64, b: f64| {
        let h = (b - a) / 200.0;
        let arc: f64 = (0..=200)
            .map(|i| {
                let w = if i == 0 || i == 200 {
                    1.0
                } else if i % 2 == 1 {
                    4.0
                } else {
                    2.0
                };
                w * tangent(a + h * f64::from(i)).length()
            })
            .sum::<f64>()
            * h
            / 3.0;
        // the tangent turns one way, by less than a whole turn
        let angle = |u: f64| {
            let d = tangent(u);
            scx_num::fmath::atan2(d.z, d.x)
        };
        let turn = (angle(a) - angle(b)).rem_euclid(2.0 * PI);
        (t * arc - t * t * turn / 2.0, arc)
    };
    let strips = [(0.0, 0.7, 4.0), (0.3, 0.7, 2.0), (0.3, 1.0, 4.0)];
    let (truth, area) = strips.iter().fold((0.0, 0.0), |(v, s), &(a, b, y)| {
        let (cut, arc) = section(a, b);
        (v + y * cut, s + y * arc)
    });
    close("trimmed", vol(&made), truth, 2.0 * 1e-6 * area);
    let found = checked(&made, &sheet, Proofs::Prove);
    assert!(found.is_clean(), "{found:?}");
}

/// The saddle with the weights `p_i q_j` at its corners is the same surface at another speed, its rims
/// lines as rational curves of unlike end weights: the same solid (row `PF13442`).
#[test]
fn a_saddle_of_unlike_weights_thickens_as_one_of_none() {
    let (area, gauss) = saddle_integrals();
    for weights in [
        [1.0, 2.0, 1.0, 2.0],
        [1.0, 1.0, 0.25, 0.25],
        [1.0, 2.0, 3.0, 6.0],
    ] {
        let sheet = saddle(Some(weights.to_vec()));
        for (how, h) in [(Thicken::Out(mm(1.0)), 1.0), (Thicken::In(mm(2.0)), 2.0)] {
            let name = format!("{weights:?} {how:?}");
            let made = thick(&sheet, how).unwrap_or_else(|e| panic!("{name}: {e:?}"));
            let doc = Document::default();
            let found = scx_check::check(&made, &mut PlainCx::new().cx(&doc), Scope::Full).unwrap();
            assert_eq!(found.class, Class::Solid, "{name}");
            assert!(found.list.is_empty(), "{name}: {found:?}");
            assert_eq!(faces(&made), [0, 6], "{name}");
            let truth = h * area + h * h * h / 3.0 * gauss;
            close(&name, vol(&made), truth, 5e-4);
        }
    }
}

/// The sections of #23139's dome at y = 0, 66, 160 and 240: the 16 control points of a closed
/// uniform cubic spline each, round a superellipse (x across, z up). Points 4 and 12 lie on
/// x = 0 with their neighbours mirrored across it.
const DOME_SECTIONS: [(f64, [[f64; 2]; 16]); 4] = [
    (
        0.0,
        [
            [190.0, 0.0],
            [178.7738, 45.3765],
            [145.5368, 72.7684],
            [90.753, 89.3869],
            [0.0, 95.0],
            [-90.753, 89.3869],
            [-145.5368, 72.7684],
            [-178.7738, 45.3765],
            [-190.0, 0.0],
            [-178.7738, -35.8236],
            [-145.5368, -57.4487],
            [-90.753, -70.5686],
            [0.0, -75.0],
            [90.753, -70.5686],
            [145.5368, -57.4487],
            [178.7738, -35.8236],
        ],
    ),
    (
        66.0,
        [
            [200.0, 0.0],
            [188.1829, 47.7647],
            [153.1966, 76.5983],
            [95.5295, 94.0915],
            [0.0, 100.0],
            [-95.5295, 94.0915],
            [-153.1966, 76.5983],
            [-188.1829, 47.7647],
            [-200.0, 0.0],
            [-188.1829, -50.153],
            [-153.1966, -80.4282],
            [-95.5295, -98.796],
            [0.0, -105.0],
            [95.5295, -98.796],
            [153.1966, -80.4282],
            [188.1829, -50.153],
        ],
    ),
    (
        160.0,
        [
            [190.0, 0.0],
            [178.7738, 42.9883],
            [145.5368, 68.9385],
            [90.753, 84.6823],
            [0.0, 90.0],
            [-90.753, 84.6823],
            [-145.5368, 68.9385],
            [-178.7738, 42.9883],
            [-190.0, 0.0],
            [-178.7738, -47.7647],
            [-145.5368, -76.5983],
            [-90.753, -94.0915],
            [0.0, -100.0],
            [90.753, -94.0915],
            [145.5368, -76.5983],
            [178.7738, -47.7647],
        ],
    ),
    (
        240.0,
        [
            [150.0, 0.0],
            [141.1372, 33.4353],
            [114.8975, 53.6188],
            [71.6471, 65.864],
            [0.0, 70.0],
            [-71.6471, 65.864],
            [-114.8975, 53.6188],
            [-141.1372, 33.4353],
            [-150.0, 0.0],
            [-141.1372, -38.2118],
            [-114.8975, -61.2787],
            [-71.6471, -75.2732],
            [0.0, -80.0],
            [71.6471, -75.2732],
            [114.8975, -61.2787],
            [141.1372, -38.2118],
        ],
    ),
];

/// The control points 2 backwards of a closed uniform cubic spline as its 49 Bézier points
/// (16 pieces, every inner knot triple), the pin's `closed_spline_section`.
fn bezier_ring(cvs: &[[f64; 2]; 16], y: f64) -> Vec<Vec3> {
    let q = |j: usize| {
        let [x, z] = cvs[(18 - j % 16) % 16];
        Vec3::new(x, y, z)
    };
    let mut out = Vec::new();
    for j in 0..16 {
        let (before, here, after) = (q(j + 15), q(j), q(j + 1));
        out.push((before + here * 4.0 + after) * (1.0 / 6.0));
        out.push((here * 2.0 + after) * (1.0 / 3.0));
        out.push((here + after * 2.0) * (1.0 / 3.0));
    }
    out.push(out[0]);
    out
}

/// The cubic loft through [`DOME_SECTIONS`], section `y` at `v = y / 240`: closed in u, its
/// seam at x > 0, the plane x = 0 at the joints u = 6 and u = 14.
fn dome() -> NurbsSurface<3> {
    let rings = DOME_SECTIONS.map(|(y, cvs)| bezier_ring(&cvs, y));
    let basis = |v: f64| {
        let w = 1.0 - v;
        [w * w * w, 3.0 * v * w * w, 3.0 * v * v * w, v * v * v]
    };
    let (a, b) = (
        basis(DOME_SECTIONS[1].0 / 240.0),
        basis(DOME_SECTIONS[2].0 / 240.0),
    );
    let det = a[1] * b[2] - a[2] * b[1];
    let mut points = Vec::new();
    for ((&p, &q), (&r, &s)) in rings[0]
        .iter()
        .zip(&rings[1])
        .zip(rings[2].iter().zip(&rings[3]))
    {
        let (q, r) = (q - p * a[0] - s * a[3], r - p * b[0] - s * b[3]);
        let first = (q * b[2] - r * a[2]) * (1.0 / det);
        let second = (r * a[1] - q * b[1]) * (1.0 / det);
        points.extend([p, first, second, s].map(|x| [x.x, x.y, x.z]));
    }
    let mut knots = vec![0.0; 4];
    for i in 1..16 {
        knots.extend([f64::from(i); 3]);
    }
    knots.extend([16.0; 4]);
    NurbsSurface::new(
        KnotVector::new(3, knots).unwrap(),
        KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap(),
        Net::new(49, 4, points).unwrap(),
        None,
    )
    .unwrap()
}

/// [`dome`] with its cut at the joint `at` of its sections and its `u` from `start`: the same
/// surface, the parameter running round it from another place.
fn dome_from(at: usize, start: f64) -> NurbsSurface<3> {
    let d = dome();
    let row = |i: usize| (0..4).map(move |j| (i, j));
    // 48 rows round, and the first again.
    let points = (0..49)
        .flat_map(|i| row((i + 3 * at) % 48))
        .map(|(i, j)| *d.points().get(i, j).unwrap())
        .collect();
    let knots = d.knots(ParamAxis::U).iter().map(|k| k + start).collect();
    NurbsSurface::new(
        KnotVector::new(3, knots).unwrap(),
        d.knot_vector(ParamAxis::V).clone(),
        Net::new(49, 4, points).unwrap(),
        None,
    )
    .unwrap()
}

/// The pieces of `surface` (closed in `u`, 16 long) between the parameters `cuts` after its
/// start, stitched.
fn sewn(surface: &NurbsSurface<3>, cuts: [f64; 2]) -> Result<Brep, scx_stitch::StitchError> {
    joined(&pieces(surface, cuts), scx_stitch::Want::Sheets)
}

/// The sheets of [`sewn`].
fn pieces(surface: &NurbsSurface<3>, [a, b]: [f64; 2]) -> Vec<Brep> {
    let d = surface.domain();
    let u0 = d.min().x;
    let piece = |[lo, hi]: [f64; 2]| {
        let over = Extent2d::from_bounds(u0 + lo, d.min().y, u0 + hi, d.max().y).unwrap();
        let cx = &mut PlainCx::new();
        scx_make::nurbs_sheet(
            surface.clone(),
            Some(&Bound::Box(over)),
            &mut cx.cx(&Document::default()),
        )
        .unwrap()
        .body
    };
    [[0.0, a], [a, b], [b, 16.0]].map(piece).into()
}

fn joined(parts: &[Brep], want: scx_stitch::Want) -> Result<Brep, scx_stitch::StitchError> {
    let cx = &mut PlainCx::new();
    let parts: Vec<&Brep> = parts.iter().collect();
    scx_stitch::stitch(&parts, want, &mut cx.cx(&Document::default())).map(|s| s.done.body)
}

/// The flat sheet inside the section of `surface` at `v`, `y` up, its boundary in three edges
/// meeting at the cut and at `cuts`.
fn cap(surface: &NurbsSurface<3>, v: f64, cuts: [f64; 2]) -> Brep {
    let iso = Arc::new(surface.iso(ParamAxis::V, v).unwrap());
    let u0 = surface.domain().min().x;
    let at = [0.0, cuts[0], cuts[1], 16.0].map(|u| u0 + u);
    let on = Surface::Nurbs(Arc::new(surface.clone()));
    let points: Vec<Point3> = at[..3]
        .iter()
        .map(|&u| on.point(Point2::new(u, v)))
        .collect();
    let frame = Frame::new(
        Point3::new(0.0, points[0].y, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let body = SplineBody {
        points,
        edges: (0..3)
            .map(|i| SplineEdge {
                curve: Curve::Nurbs(iso.clone()),
                interval: Extent1d::new(at[i], at[i + 1]).unwrap(),
                ends: [i, (i + 1) % 3],
                accuracy: None,
            })
            .collect(),
        collapsed: Vec::new(),
        faces: vec![SplineFace {
            surface: Surface::Plane(Plane::new(frame)),
            front: Sense::Forward,
            loops: vec![(0..3).map(|i| (i, Sense::Forward)).collect()],
            pcurves: Vec::new(),
        }],
        kind: BodyKind::Sheet,
    };
    let cx = &mut PlainCx::new();
    scx_make::spline_body(&body, &cx.cx(&Document::default()))
        .unwrap()
        .body
}

/// The turn by 0.7 about a line along (1, 2, 3) off the origin.
fn turn() -> Affine {
    Affine::rotation(
        Point3::new(30.0, -20.0, 10.0),
        Vec3::new(1.0, 2.0, 3.0),
        0.7,
    )
    .unwrap()
}

/// Three pieces of a closed net join round it, across its cut too, where their pcurves are a
/// period apart (PF717: `Defect(Pcurve(LoopOpen { gap: 16 }))` while the pieces' surface had
/// no period). The faces, edges and vertices are the pin's.
#[test]
fn the_pieces_of_a_closed_net_join_across_its_cut() {
    let turned = dome().transformed(&turn()).unwrap();
    let cases = [
        ("the dome", dome(), [6.0, 14.0]),
        ("turned", turned, [6.0, 14.0]),
        ("its cut elsewhere", dome_from(5, 0.0), [1.0, 9.0]),
        ("its start at -5.25", dome_from(0, -5.25), [6.0, 14.0]),
        ("cuts inside its spans", dome_from(3, 2.5), [3.3, 11.7]),
    ];
    for (name, surface, cuts) in cases {
        let b = sewn(&surface, cuts).unwrap_or_else(|e| panic!("{name}: {e:?}"));
        assert_eq!(
            [b.faces().len(), b.edges().len(), b.vertices().len()],
            [3, 9, 6],
            "{name}"
        );
        // Every use is on its exact line, the cut's as the others.
        for e in b.edges() {
            for u in e.uses() {
                assert!(
                    matches!(
                        u.geom(),
                        UseGeom::Pcurve {
                            curve: Curve2::Line(_),
                            ..
                        }
                    ),
                    "{name}"
                );
            }
        }
        // Open along the two rims alone: each joint is used twice.
        let twice = b.edges().filter(|e| e.uses().len() == 2).count();
        assert_eq!(twice, 3, "{name}");
        let got = area(
            &b,
            RelAccuracy::new(1e-9).unwrap(),
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
        .value;
        let want = integral(&Surface::Nurbs(Arc::new(surface)), [64, 16], |_, _| 1.0);
        close(name, got, want, 1e-8 * want);
    }
}

/// The same pieces and a flat end at each rim close to a solid: its volume is the flux of
/// `(x, 0, z) / 2` through the side (none through the ends, whose normal is `y`).
#[test]
fn the_pieces_of_a_closed_net_and_its_flat_ends_are_a_solid() {
    for (name, surface, cuts) in [
        ("the dome", dome(), [6.0, 14.0]),
        ("its cut elsewhere", dome_from(5, -5.25), [1.0, 9.0]),
    ] {
        let mut parts = pieces(&surface, cuts);
        parts.extend([0.0, 1.0].map(|v| cap(&surface, v, cuts)));
        let b = joined(&parts, scx_stitch::Want::Solid).unwrap_or_else(|e| panic!("{name}: {e:?}"));
        sound(&b);
        assert_eq!(
            [b.faces().len(), b.edges().len(), b.vertices().len()],
            [5, 9, 6],
            "{name}"
        );
        let side = Surface::Nurbs(Arc::new(surface));
        let flux = integral(&side, [64, 16], |uv, n| {
            let p = side.point(uv);
            f64::midpoint(p.x * n.x, p.z * n.z)
        });
        close(name, vol(&b), flux.abs(), 1e-8 * flux.abs());
    }
}

/// The stitched pieces thicken to the layer's volume, the cut off the axis planes and not at a
/// joint of the pieces' own: 12 faces, 24 edges and 12 vertices, as the pin's.
#[test]
fn a_turned_dome_stitched_of_its_pieces_thickens() {
    let map = turn();
    let surface = dome_from(5, -5.25).transformed(&map).unwrap();
    let inside = map.apply(Point3::new(0.0, 120.0, 0.0));
    let sheet = sewn(&surface, [1.0, 9.0]).unwrap();
    let how = Thicken::Toward {
        point: inside,
        thickness: mm(3.2),
    };
    let b = thick(&sheet, how).unwrap();
    sound(&b);
    assert_eq!(
        [b.faces().len(), b.edges().len(), b.vertices().len()],
        [12, 24, 12]
    );
    let truth = layer_truth(&surface, 3.2, inside, [64, 16]);
    close("the layer", vol(&b), truth, 1e-6 * truth);
}

/// A net whose end rows are one curve within the zone but not to rounding is not given a
/// period: its evaluation past an end would jump by the gap.
#[test]
fn a_nearly_closed_net_has_no_period() {
    let d = dome();
    let shifted = |by: f64| {
        let mut points: Vec<[f64; 3]> = d.points().points().to_vec();
        for p in points.iter_mut().skip(48 * 4) {
            p[2] += by;
        }
        d.with_points(Net::new(49, 4, points).unwrap()).unwrap()
    };
    for (by, period) in [(0.0, Some(16.0)), (5e-6, None), (1e-3, None)] {
        let over = Extent2d::from_bounds(0.0, 0.0, 6.0, 1.0).unwrap();
        let b = scx_make::nurbs_sheet(
            shifted(by),
            Some(&Bound::Box(over)),
            &mut PlainCx::new().cx(&Document::default()),
        )
        .unwrap()
        .body;
        let face = b.faces().next().unwrap();
        let Surface::Nurbs(n) = face.surface() else {
            panic!("a NURBS face");
        };
        assert_eq!(n.period(ParamAxis::U), period, "{by}");
        assert_eq!(n.period(ParamAxis::V), None, "{by}");
    }
}

/// A closed net with a crease at its cut takes no period, so its crease is named, and a piece
/// that starts at the cut has the normal of its own side there: its two layers together are
/// twice the area.
#[test]
fn a_net_creased_at_its_cut_keeps_its_sides_apart() {
    let ring = [[0.0, 0.0], [20.0, 30.0], [-20.0, 30.0], [0.0, 0.0]];
    let points = ring
        .iter()
        .flat_map(|&[x, y]| [[x, y, 0.0], [x, y, 10.0]])
        .collect();
    let drop = NurbsSurface::new(
        KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        Net::new(4, 2, points).unwrap(),
        None,
    )
    .unwrap();
    let sheet = |over: Option<Extent2d>| {
        scx_make::nurbs_sheet(
            drop.clone(),
            over.map(Bound::Box).as_ref(),
            &mut PlainCx::new().cx(&Document::default()),
        )
        .unwrap()
        .body
    };
    let whole = thick(&sheet(None), Thicken::Out(mm(0.5)));
    assert!(
        matches!(
            whole,
            Err(OffsetError::Unsupported(OffsetUnsupported::Sheet(
                SheetWhy::Crease { .. }
            )))
        ),
        "{whole:?}"
    );
    let half = sheet(Extent2d::from_bounds(0.0, 0.0, 0.5, 1.0));
    let acc = RelAccuracy::new(1e-9).unwrap();
    let over = area(
        &half,
        acc,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    let layers = [Thicken::Out(mm(0.5)), Thicken::In(mm(0.5))].map(|how| {
        let b = thick(&half, how).unwrap();
        sound(&b);
        vol(&b)
    });
    close("both layers", layers[0] + layers[1], over, 1e-6 * over);
}

/// A circular tube of radius 5 about z, from z = 0 to 4: four rational arcs round `u`, the net
/// with its period, as a STEP file's closed surface has it.
fn tube() -> NurbsSurface<3> {
    let (points, weights) = (0..9)
        .flat_map(|k| {
            let (s, c) = scx_num::fmath::sin_cos(f64::from(k) * FRAC_PI_4);
            let (r, w) = if k % 2 == 1 {
                (5.0 * SQRT_2, FRAC_1_SQRT_2)
            } else {
                (5.0, 1.0)
            };
            [0.0, 4.0].map(|z| ([r * c, r * s, z], w))
        })
        .unzip();
    let round = vec![0.0, 0.0, 0.0, 1.0, 1.0, 2.0, 2.0, 3.0, 3.0, 4.0, 4.0, 4.0];
    NurbsSurface::new(
        KnotVector::new(2, round).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        Net::new(9, 2, points).unwrap(),
        Some(Net::new(9, 2, weights).unwrap()),
    )
    .unwrap()
    .with_period(ParamAxis::U)
    .unwrap()
}

/// A net that comes with its period thickens to the closed form, both ways. Its evaluation over
/// a box that passes the cut by a rounding lost the derivatives.
#[test]
fn a_tube_with_its_period_thickens_to_its_closed_form() {
    let sheet = scx_make::nurbs_sheet(tube(), None, &mut PlainCx::new().cx(&Document::default()))
        .unwrap()
        .body;
    let aim = sheet.resolution().approx().mm();
    // The other face's radius, the net's normal being outward. That face is a fit, off by up to
    // the aim all over.
    for (what, how, r) in [
        ("out", Thicken::Out(mm(0.5)), 5.5),
        ("in", Thicken::In(mm(0.5)), 4.5),
    ] {
        let b = thick(&sheet, how).unwrap_or_else(|e| panic!("{what}: {e:?}"));
        sound(&b);
        let want = PI * (r * r - 25.0_f64).abs() * 4.0;
        close(what, vol(&b), want, aim * 2.0 * PI * r * 4.0);
    }
}

/// The wall of a cylinder whose net has its period offsets out and in, and shells, to the
/// closed forms: tubes of radius 5.5 and 4.5, and a cup 0.5 thick outward (the offset net
/// keeps the period, so the seam has its rule; PF1404). Until PF1404 this test asserted the
/// `Replace(Seam)` refusal of all three.
#[test]
fn a_wall_with_its_period_offsets_and_shells_to_its_closed_forms() {
    let wall = tube();
    let rim = |v| Curve::Nurbs(Arc::new(wall.iso(ParamAxis::V, v).unwrap()));
    let seam = Curve::Nurbs(Arc::new(wall.iso(ParamAxis::U, 0.0).unwrap()));
    let edge = |curve, to, ends| SplineEdge {
        curve,
        interval: Extent1d::new(0.0, to).unwrap(),
        ends,
        accuracy: None,
    };
    let (f, b) = (Sense::Forward, Sense::Reversed);
    let face = |surface, front, loops| SplineFace {
        surface,
        front,
        loops,
        pcurves: Vec::new(),
    };
    let flat = |z| {
        let at = Point3::new(0.0, 0.0, z);
        let (up, x) = (Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0));
        Surface::Plane(Plane::new(Frame::new(at, up, x).unwrap()))
    };
    let round = vec![vec![(0, f), (2, f), (1, b), (2, b)]];
    let body = SplineBody {
        points: vec![Point3::new(5.0, 0.0, 0.0), Point3::new(5.0, 0.0, 4.0)],
        edges: vec![
            edge(rim(0.0), 4.0, [0, 0]),
            edge(rim(1.0), 4.0, [1, 1]),
            edge(seam, 1.0, [0, 1]),
        ],
        collapsed: Vec::new(),
        faces: vec![
            face(Surface::Nurbs(Arc::new(wall.clone())), f, round),
            face(flat(0.0), b, vec![vec![(0, f)]]),
            face(flat(4.0), f, vec![vec![(1, f)]]),
        ],
        kind: BodyKind::Solid,
    };
    let cx = &mut PlainCx::new();
    let doc = Document::default();
    let solid = scx_make::spline_body(&body, &cx.cx(&doc)).unwrap().body;
    close("the solid", vol(&solid), 100.0 * PI, 1e-6);
    let ids: Vec<_> = solid.faces().map(scx_brep::Face::id).collect();
    let moved = |d| {
        offset_faces(
            &solid,
            &[(ids[0], mm(d))],
            Join::Extend,
            &mut PlainCx::new().cx(&doc),
        )
    };
    let hollow = shell(
        &solid,
        &[ids[2]],
        mm(0.5),
        Join::Extend,
        &mut PlainCx::new().cx(&doc),
    );
    // tube r 5.5 h 4; tube r 4.5 h 4; cup: r 5.5 h 4.5 less the solid r 5 h 4.
    let cup = PI * (5.5 * 5.5 * 4.5 - 25.0 * 4.0);
    for (what, r, want) in [
        ("out", moved(0.5).map(|d| d.body), PI * 5.5 * 5.5 * 4.0),
        ("in", moved(-0.5).map(|d| d.body), PI * 4.5 * 4.5 * 4.0),
        ("shell", hollow.map(|d| d.body), cup),
    ] {
        let b = r.unwrap_or_else(|e| panic!("{what}: {e:?}"));
        sound(&b);
        close(what, vol(&b), want, 1e-6);
    }
}

/// The integral over `surface` of `f` at each point's parameters and unit normal, by three
/// Gauss points each way on every one of `cells` in `u` and in `v`.
fn integral(surface: &Surface, cells: [u32; 2], f: impl Fn(Point2, Vec3) -> f64) -> f64 {
    let x = 0.6_f64.sqrt();
    let rule = [(-x, 5.0 / 18.0), (0.0, 8.0 / 18.0), (x, 5.0 / 18.0)];
    let Surface::Nurbs(net) = surface else {
        panic!("a net");
    };
    let over = net.domain();
    let (w, h) = (
        over.x_length() / f64::from(cells[0]),
        over.y_length() / f64::from(cells[1]),
    );
    let mut total = 0.0;
    for (i, j) in (0..cells[0]).flat_map(|i| (0..cells[1]).map(move |j| (i, j))) {
        for ((a, p), (b, q)) in rule.iter().flat_map(|x| rule.map(|y| (*x, y))) {
            let uv = Point2::new(
                over.min().x + w * (f64::from(i) + f64::midpoint(a, 1.0)),
                over.min().y + h * (f64::from(j) + f64::midpoint(b, 1.0)),
            );
            let jet = surface.jet::<1>(uv, [Approach::Above; 2]);
            let m = jet.get(1, 0).unwrap().cross(jet.get(0, 1).unwrap());
            total += p * q * w * h * m.length() * f(uv, m.normalized().unwrap().as_vec());
        }
    }
    total
}

/// The volume between `surface` and its offset by `t` along its normal, taken towards
/// `inside`: the integral of `t - t^2 H + t^3 K / 3` over it, `H` and `K` its mean and Gauss
/// curvatures.
pub(crate) fn layer_truth(
    surface: &NurbsSurface<3>,
    t: f64,
    inside: Point3,
    cells: [u32; 2],
) -> f64 {
    let s = Surface::Nurbs(Arc::new(surface.clone()));
    integral(&s, cells, |uv, n| {
        let n = if n.dot(inside - s.point(uv)) > 0.0 {
            n
        } else {
            -n
        };
        let jet = s.jet::<2>(uv, [Approach::Above; 2]);
        let d = |i, j| jet.get(i, j).unwrap();
        let (su, sv) = (d(1, 0), d(0, 1));
        let (l, k, g) = (d(2, 0).dot(n), d(1, 1).dot(n), d(0, 2).dot(n));
        let (e, f, o) = (su.dot(su), su.dot(sv), sv.dot(sv));
        let w2 = e * o - f * f;
        let mean = (e * g - 2.0 * f * k + o * l) / (2.0 * w2);
        let gauss = (l * g - k * k) / w2;
        t - t * t * mean + t * t * t * gauss / 3.0
    })
}

/// #23139: the dome cut along x = 0 thickens 3.2 inwards as the uncut one does: the cuts run
/// along knot lines of the net, where its knots are triple and the surface smooth in fact, and
/// with the seam they leave three faces. Each thickens to its own four-sided piece, with no
/// wall between them.
#[test]
fn a_dome_cut_along_its_sections_joints_thickens_as_the_uncut_one() {
    let doc = Document::default();
    let knots = dome().knot_vector(ParamAxis::U).clone();
    let inwards = Thicken::Toward {
        point: Point3::new(0.0, 120.0, 0.0),
        thickness: mm(3.2),
    };
    let sections = DOME_SECTIONS.map(|(y, cvs)| {
        let points = bezier_ring(&cvs, y).into_iter().map(|p| [p.x, p.y, p.z]);
        let curve = NurbsCurve::new(knots.clone(), points.collect(), None).unwrap();
        let on = Extent1d::new(0.0, 16.0).unwrap();
        vec![PatchSide::new(Curve::Nurbs(curve.into()), on)]
    });
    let uncut = loft_sheet(
        &sections,
        3,
        [scx_make::loft::Leave::default(); 2],
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    // The pin's area of the same sheet.
    let pin = 230082.969612909;
    let (rel, stop) = (RelAccuracy::new(1e-11).unwrap(), Stop::new());
    let got = area(
        &uncut,
        rel,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &stop,
    )
    .unwrap();
    close("the sheet", got.value, pin, 1e-10 * pin);
    let face = uncut.faces().next().unwrap();
    let Surface::Nurbs(surface) = face.surface() else {
        panic!("a NURBS dome");
    };
    let face = face.id();
    let joints = [6.0 / 16.0, 14.0 / 16.0].map(|u| {
        let c = surface.iso(ParamAxis::U, u).unwrap();
        Cut::whole(Curve::Nurbs(Arc::new(c)))
    });
    let cut = imprint_curves(&uncut, face, &joints, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .done
        .body;
    assert_eq!(cut.faces().len(), 3);
    let whole = thick(&uncut, inwards).unwrap();
    let pieces = thick(&cut, inwards).unwrap();
    assert_eq!([whole.faces().len(), pieces.faces().len()], [4, 12]);
    sound(&pieces);
    let truth = layer_truth(surface, 3.2, Point3::new(0.0, 120.0, 0.0), [64, 16]);
    let coarse = layer_truth(surface, 3.2, Point3::new(0.0, 120.0, 0.0), [32, 8]);
    close("the truth", coarse, truth, 1e-8 * truth);
    close("the dome", vol(&whole), truth, 1e-6 * truth);
    close("the cut dome", vol(&pieces), vol(&whole), 2e-8 * truth);
}

/// The trough moved `d` towards its focus ([`scx_offset::offset_sheets`]), a sheet on the
/// procedural offset of its net (`Definition::Offset`, which has no exact net of its own).
fn offset_trough(d: f64) -> Brep {
    let sheet = trough();
    let face = sheet.faces().next().unwrap().id();
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let made = scx_offset::offset_sheets(&sheet, &[(face, mm(d))], 1e-7, &mut cx)
        .unwrap()
        .done
        .body;
    let on = made.faces().next().unwrap();
    assert!(matches!(
        on.surface(),
        Surface::Procedural(p) if matches!(p.definition(), scx_surface::Definition::Offset(_))
    ));
    made
}

/// PF716: a sheet on a procedural offset (no exact net of its own) thickens as the sheet it
/// was moved from would between the two heights: the trough moved 0.5 towards its focus and
/// thickened 1 further is the trough's layer from 0.5 to 1.5.
#[test]
fn a_sheet_on_a_procedural_offset_thickens_to_its_closed_form() {
    let sheet = offset_trough(0.5);
    let toward = Thicken::Toward {
        point: Point3::new(0.0, 5.0, 1.5),
        thickness: mm(1.0),
    };
    let made = thick(&sheet, toward).unwrap();
    sound(&made);
    let want = trough_volume(1.5, 0.0) - trough_volume(0.5, 0.0);
    close("offset trough", vol(&made), want, 1e-6 * 110.0);
}

/// PF1620 (check-walls-2): the trough thickened from its procedural offset has that offset
/// as a wall, a fit within its certified bound. The full check asks the offset's pairs as its
/// net, every strip and band carrying the bound, and decides them: no pair is refused
/// (before, each of the offset's pairs was refused `SsiRefused`, `Procedural`).
#[test]
fn a_thickened_procedural_offset_has_its_pairs_decided() {
    let toward = Thicken::Toward {
        point: Point3::new(0.0, 5.0, 1.5),
        thickness: mm(1.0),
    };
    let made = thick(&offset_trough(0.5), toward).unwrap();
    let found = scx_check::check(
        &made,
        &mut PlainCx::new().cx(&Document::default()),
        Scope::Full,
    )
    .unwrap();
    assert!(found.list.is_empty(), "{found:?}");
    assert!(
        !found
            .undecided
            .iter()
            .any(|u| matches!(u, scx_check::Undecided::SsiRefused { .. })),
        "{:?}",
        found.undecided
    );
}

/// PF716 slice 2: the offset trough turned in space is a placed offset (`Offset::place` not
/// the identity), which has no exact route to its base's net: its sweep is proved on its
/// definition (the offset's own enclosures, not its fitted net's, whose normals are not bounded
/// against it), owing nothing, and it thickens to the same closed form as the unturned one.
#[test]
fn a_sheet_on_a_placed_procedural_offset_thickens_on_its_definition() {
    let map = turn();
    let doc = Document::default();
    let mut draft = offset_trough(0.5).edit();
    draft.transform(&map, &doc).unwrap();
    let sheet = draft.finish(&doc).unwrap().0;
    let on = sheet.faces().next().unwrap();
    assert!(matches!(
        on.surface(),
        Surface::Procedural(p) if matches!(p.definition(), scx_surface::Definition::Offset(o) if *o.place() != Affine::IDENTITY)
    ));
    let toward = Thicken::Toward {
        point: map.apply(Point3::new(0.0, 5.0, 1.5)),
        thickness: mm(1.0),
    };
    let made = thick(&sheet, toward).unwrap();
    sound(&made);
    let owed = scx_brep::op::sampled_warnings(&made);
    assert!(owed.is_empty(), "{owed:?}");
    let want = trough_volume(1.5, 0.0) - trough_volume(0.5, 0.0);
    close("placed offset trough", vol(&made), want, 1e-6 * 110.0);
}

fn thick_under(sheet: &Brep, how: Thicken, proofs: Proofs) -> Result<Brep, OffsetError> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (
        Settings::new().with_proofs(proofs),
        Scratch::new(),
        Stop::new(),
    );
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    thicken(sheet, how, Join::Extend, &mut cx).map(|d| d.body)
}

/// PF4462: under `Proofs::Sample` the trough is thickened without the sweep's proof (bound
/// site ThickenSweep): the same solid as under Prove, the sweep owed on it
/// (`Owed::ThickenSweep`, listed by `op::deferred`), and past its radius refused by the same
/// fold, the pin's test of each face. Under Prove nothing is owed. PF4504: the layers' nets
/// are the pin's sampled fit under Sample (`Owed::OffsetFit`).
#[test]
fn a_trough_thickens_unswept_under_sample_with_the_sweep_owed() {
    let sheet = trough();
    let owed = |b: &Brep| -> Vec<Owed> {
        scx_brep::op::deferred(b)
            .into_iter()
            .map(|(_, o)| o)
            .collect()
    };
    let proved = thick_under(&sheet, Thicken::Out(mm(1.0)), Proofs::Prove).unwrap();
    assert!(!owed(&proved).contains(&Owed::ThickenSweep));
    let sampled = thick_under(&sheet, Thicken::Out(mm(1.0)), Proofs::Sample).unwrap();
    assert!(
        owed(&sampled).contains(&Owed::ThickenSweep),
        "{:?}",
        owed(&sampled)
    );
    // PF4504: the layer nets are the pin's sampled fit under Sample, owed; none under Prove
    assert!(owed(&sampled).contains(&Owed::OffsetFit));
    assert!(!owed(&proved).contains(&Owed::OffsetFit));
    sound(&sampled);
    assert_eq!(faces(&sampled), [4, 2]);
    // Each layer's net is within the aim (half the zone, 5e-7) of its offset, the sampled
    // net by its stated bound and the proved one by its certificate, over at most 110 of
    // area each: the two solids within twice that of each other.
    close("sampled", vol(&sampled), vol(&proved), 2.0 * 1e-6 * 110.0);
    close(
        "truth",
        vol(&sampled),
        trough_volume(1.0, 0.0),
        1e-6 * 110.0,
    );
    match thick_under(&sheet, Thicken::Out(mm(4.1)), Proofs::Sample) {
        Err(OffsetError::Faces(OffsetFacesError::Face {
            cause:
                OffsetSurfaceError::Collapses {
                    part: Part::Fold { .. },
                    at,
                    ..
                },
            ..
        })) => close("largest wall", at.abs(), 4.0, 1e-3),
        r => panic!("{:?}", r.map(|_| ())),
    }
}

/// Two disjoint parabolic strips in one sheet, of heights `heights`: the first at z 0 to 20,
/// the second at z 40 to 60, each the quadratic Bézier (-10, 0), (0, 2 h), (10, 0) swept 20
/// along z, `y = h (1 - x^2 / 100)`, whose apex radius is 50 / h. Its natural normal,
/// x × z = -y, points towards the focus.
fn two_parabola_sheet(heights: [f64; 2]) -> Brep {
    let strips: Vec<Brep> = heights
        .iter()
        .enumerate()
        .map(|(i, &h)| {
            let z = 40.0 * i as f64;
            let row = |x: f64, y: f64| [[x, y, z], [x, y, z + 20.0]];
            sheet_of(
                2,
                &[row(-10.0, 0.0), row(0.0, 2.0 * h), row(10.0, 0.0)],
                None,
            )
        })
        .collect();
    let doc = Document::default();
    scx_stitch::gather(
        &strips.iter().collect::<Vec<_>>(),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

/// The pin's #33649 (T-5017, `a_fold_names_the_least_wall_over_every_face`): a fold refusal
/// names the least largest wall over every face the offset moves, not the first folding
/// face's. Two strips fold at 11 towards their centres (apex radii 10 and 50 / 20 = 2.5): the
/// refusal names the tighter strip and 2.5 whichever is found first; a wall of 3, under the
/// first strip's 10, still folds the second; a wall of 2.4, under the bound named, builds.
#[test]
#[ignore = "PF4872: scx thicken refuses a sheet of two pieces (Unsupported Sheet Pieces), where the pin thickens it; the least-fold rule is held by folding_form_wall meanwhile"]
fn a_fold_names_the_least_wall_over_every_face() {
    for heights in [[5.0, 20.0], [20.0, 5.0]] {
        let sheet = two_parabola_sheet(heights);
        assert_eq!(sheet.faces().len(), 2);
        // the tighter strip: the one whose box reaches z 40 when it is the second
        let tight_high = heights[1] > heights[0];
        for t in [11.0, 3.0] {
            match thick(&sheet, Thicken::Out(mm(t))) {
                Err(OffsetError::Faces(OffsetFacesError::Face {
                    face,
                    cause:
                        OffsetSurfaceError::Collapses {
                            part: Part::Fold { .. },
                            at,
                            ..
                        },
                })) => {
                    close(&format!("{heights:?} t{t}"), at.abs(), 2.5, 1e-3);
                    let high = sheet.face(face).unwrap().bounding_box().unwrap().min().z > 30.0;
                    assert_eq!(high, tight_high, "{heights:?} t{t}");
                }
                r => panic!("{heights:?} t{t}: {:?}", r.map(|_| ())),
            }
        }
        let thick24 = thick(&sheet, Thicken::Out(mm(2.4)));
        assert!(thick24.is_ok(), "{heights:?} t2.4: {:?}", thick24.err());
    }
}
