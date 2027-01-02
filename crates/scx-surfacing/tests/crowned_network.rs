// Written for solidcorex. Apache-2.0.
//! A crown on a flat boundary surface, the way SolidCraft makes one over four sketch lines: the
//! sheet is a network's face (`scx_surfacing::bridge::boundary_surface`), not a planar one, and
//! `scx_repair::crown_sheet` raises it to a dome.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use scx_brep::op::{Cx, NoTrace, PlainCx, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_make::{EndOrder, PatchSide};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_repair::{Continuity, Fill, crown_sheet};
use scx_surface::Surface;
use scx_surfacing::bridge::{BoundaryCurve, CurveSource, boundary_surface};

fn g0(source: CurveSource) -> BoundaryCurve {
    BoundaryCurve {
        source,
        order: EndOrder::G0,
        strength: None,
    }
}

fn line(a: Point3, b: Point3) -> BoundaryCurve {
    let l = scx_curve::Line::new(a, b - a).unwrap();
    g0(CurveSource::Side(PatchSide::new(
        scx_curve::Curve::Line(l),
        Extent1d::new(0.0, 1.0).unwrap(),
    )))
}

/// The flat sheet over four lines drawn round a loop, the first and third across the others.
fn sheet(corners: [Point3; 4]) -> Brep {
    let side = |k: usize| line(corners[k], corners[(k + 1) % 4]);
    boundary_surface(
        &[side(0), side(2)],
        &[side(1), side(3)],
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body
}

/// `sheet` crowned by 0.5: the dome's area, and how far it stands off the plane through `o`
/// along `n` where it is highest.
fn crowned(sheet: &Brep, o: Point3, n: Vec3, proofs: Proofs) -> (f64, f64) {
    let (d, settings) = (Document::default(), Settings::new().with_proofs(proofs));
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    let made = crown_sheet(sheet, 0.5, Continuity::G1, &mut cx).unwrap();
    assert_eq!(made.holes[0].fill, Fill::Dome);
    let body = made.done.body;
    let area = scx_mass::area(
        &body,
        scx_mass::RelAccuracy::new(1e-8).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value;
    let f = body.faces().next().unwrap();
    let Surface::Nurbs(net) = f.surface() else {
        unreachable!("a dome is a net")
    };
    let middle = |a| {
        let over = net.knot_vector(a).domain();
        f64::midpoint(over.min(), over.max())
    };
    let uv = Point2::new(
        middle(scx_nurbs_surface::ParamAxis::U),
        middle(scx_nurbs_surface::ParamAxis::V),
    );
    (area, (f.surface().point(uv) - o).dot(n))
}

/// Issue #4935: on a plane at 45 degrees the dome over a rectangle's four lines rises on one side,
/// whichever line comes first and whichever way round they are drawn, under both proof modes, with
/// the area it has on the level plane.
#[test]
fn a_crown_over_four_lines_rises_on_one_side_of_a_plane_at_45_degrees() {
    let rectangle = [[-17.1, -21.3], [22.9, -21.3], [22.9, 26.2], [-17.1, 26.2]];
    let on = |(o, x, y): (Point3, Vec3, Vec3), start: usize, back: bool| {
        sheet([0, 1, 2, 3].map(|k| {
            let [a, b] = rectangle[(if back { start + 4 - k } else { start + k }) % 4];
            o + x * a + y * b
        }))
    };
    let level = (Point3::new(0.0, 0.0, 0.0), Vec3::X, Vec3::Y);
    let (area, top) = crowned(&on(level, 0, false), level.0, Vec3::Z, Proofs::Prove);
    assert!(top > 44.0, "{top}");
    let r = core::f64::consts::FRAC_1_SQRT_2;
    let mut wrong = Vec::new();
    for o in [Point3::new(3.7, -1.3, 2.9), Point3::new(41.3, 7.9, -15.1)] {
        let plane = (o, Vec3::Y, Vec3::new(r, 0.0, r));
        for (start, back) in (0..4).flat_map(|k| [(k, false), (k, true)]) {
            let flat = on(plane, start, back);
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let (a, t) = crowned(&flat, o, Vec3::new(r, 0.0, -r), proofs);
                if (a - area).abs() > 1e-6 * area || (t - top).abs() > 1e-6 * top {
                    wrong.push(format!(
                        "{o:?} {proofs:?} from {start}, back {back}: {a} {t}"
                    ));
                }
            }
        }
    }
    assert!(
        wrong.is_empty(),
        "{area} {top}, {} of 32: {wrong:#?}",
        wrong.len()
    );
}
