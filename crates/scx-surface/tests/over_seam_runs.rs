// Written for solidcorex. Apache-2.0.
//! A curve that lies along a closed net's seam, against a face that runs over the seam (row
//! `PF10413`): the run is told whole, as on a face the seam does not part.
#![allow(clippy::unwrap_used)]

use scx_curve::Curve;
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::units::{Length, Resolution};
use scx_num::vector3d::{Point3, Vec3, sqrt};
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_surface::{CurveSurfaceHit, Surface, SurfaceError, intersect_curve};

const TOL: f64 = 1e-6;

/// Four cubic quarters round the z axis, closed at (`foot`, 0, 0), each 2.7e-4 of the radius off the
/// circle at most; radius `foot` at z = 0 and `head` at z = 5, held as repeating. `bent`: the first
/// quarter leaves the seam as two flat strips instead, the first `bent[0]` tolerances wide along the
/// seam's plane, the next leaning off it by `bent[1]`.
fn tube(foot: f64, head: f64, bent: Option<[f64; 2]>) -> Surface {
    let k = 4.0 / 3.0 * (sqrt(2.0) - 1.0);
    let mut round = Vec::new();
    for [x, y] in [[1.0, 0.0], [0.0, 1.0], [-1.0, 0.0], [0.0, -1.0]] {
        let turned = |a: f64, b: f64| [a * x - b * y, a * y + b * x];
        round.extend([turned(1.0, 0.0), turned(1.0, k), turned(k, 1.0)]);
    }
    round.push([1.0, 0.0]);
    let mut joins = vec![0.25, 0.5, 0.75];
    if let Some([wide, slope]) = bent {
        let y = wide * TOL;
        let x = slope * (1.0 - y);
        let strips = [
            [1.0, y / 6.0],
            [1.0, y / 3.0],
            [1.0, y / 2.0],
            [1.0 + x / 6.0, y / 2.0 + (1.0 - y) / 6.0],
            [1.0 + x / 3.0, y / 2.0 + (1.0 - y) / 3.0],
            [1.0 + x / 2.0, 0.5],
            [1.0 + 2.0 * x / 3.0, 0.5 + (1.0 - y) / 6.0],
            [k, 1.0],
        ];
        round.splice(1..3, strips);
        joins.splice(0..0, [wide * 1e-7, 0.09]);
    }
    let points = round
        .iter()
        .flat_map(|[x, y]| [[foot * x, foot * y, 0.0], [head * x, head * y, 5.0]])
        .collect();
    let mut knots = vec![0.0; 4];
    for at in joins {
        knots.extend([at; 3]);
    }
    knots.extend([1.0; 4]);
    let around = KnotVector::new(3, knots).unwrap();
    let up = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    NurbsSurface::new(around, up, Net::new(round.len(), 2, points).unwrap(), None)
        .unwrap()
        .with_period(ParamAxis::U)
        .unwrap()
        .into()
}

fn hits(
    points: Vec<[f64; 3]>,
    s: &Surface,
    from: f64,
) -> Result<Vec<CurveSurfaceHit>, SurfaceError> {
    let ends = [0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0];
    let c = NurbsCurve::new(KnotVector::new(3, ends.to_vec()).unwrap(), points, None).unwrap();
    let over = Extent2d::from_bounds(from, 0.0, 0.25, 1.0).unwrap();
    let zone = Resolution::new(Length::from_mm(TOL)).unwrap();
    intersect_curve(
        &Curve::from(c),
        &Extent1d::new(0.0, 1.0).unwrap(),
        s,
        &over,
        zone,
        &mut Budget::new(400_000),
        &Stop::new(),
    )
}

/// A curve about the seam's top end, straight but for `off` its control points stand off the wall:
/// its middle `at` along the ring and up, its half length `half`, `[ring, up, out]` its way.
fn about_the_top(at: [f64; 3], way: [f64; 3], half: f64, off: [f64; 4]) -> Vec<[f64; 3]> {
    let frame = |[ring, up, out]: [f64; 3]| Vec3::new(out, ring, up);
    let way = *frame(way).normalized().unwrap();
    [-1.0, -1.0 / 3.0, 1.0 / 3.0, 1.0]
        .into_iter()
        .zip(off)
        .map(|(along, off)| {
            let p = Point3::new(2.0, 0.0, 5.0)
                + frame(at) * TOL
                + way * (half * along)
                + Vec3::X * (off * TOL);
            [p.x, p.y, p.z]
        })
        .collect()
}

/// Short bows along the top over the seam, `h + 0.4 s + s^2` tolerances off the wall at `s` from -1 to
/// 1 (lines 18/91 and 18/102 of the table that lost them): one run, from the start to where that is 1,
/// at `s = 1` and at `s = 0.820`.
#[test]
fn a_short_bow_over_the_seam_is_one_run() {
    let bow = [1.0, -1.0 / 3.0, -1.0 / 3.0, 1.0];
    for (ring, turn, h, end) in [(0.6, 0.01, -0.4, 1.0), (0.0, 0.0, 0.0, 0.910)] {
        let way = [fmath::cos(turn), fmath::sin(turn), 0.02];
        let points = about_the_top([ring, 0.05, h], way, 2e-5, bow);
        let found = hits(points, &tube(2.0, 2.0, None), -0.25).unwrap();
        assert!(
            matches!(found[..], [CurveSurfaceHit::Overlap { t }]
                if t.min() <= 0.0 && (t.max() - end).abs() < 0.01),
            "{h}: {found:?}"
        );
    }
}

/// Two strips joined at a bend too slight for the net to be read as creased (0.8 and 0.46 degrees),
/// 30 and 1 tolerances past the seam: the curve lies on the first and leaves the second by 3.39 and
/// 1.16 tolerances. A run there may not hold a place farther off than the tolerance; left undecided.
#[test]
fn a_curve_that_leaves_a_strip_past_a_slight_bend_is_not_told_as_lying_on_it() {
    let b = 0.05;
    for (wide, slope, h, tilt) in [(30.0, 0.014, 0.0, -0.005), (1.0, -0.008, 0.9, 0.005)] {
        let points = about_the_top(
            [0.6, 0.05, h],
            [1.0, 0.0, tilt],
            300.0 * TOL,
            [b, -b / 3.0, -b / 3.0, b],
        );
        let found = hits(points, &tube(2.0, 2.0, Some([wide, slope])), -0.25);
        assert!(
            matches!(found, Err(SurfaceError::Undecided { .. })),
            "{wide}: {found:?}"
        );
    }
}
