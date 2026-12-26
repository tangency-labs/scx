// Written for solidcorex. Apache-2.0.
//! A bore open at a plate's side, its rim and the side's edge along it blended where every face
//! is a NURBS net (row PF8667).

#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::PI;

use scx_brep::{Brep, EdgeId, EdgeShape};
use scx_num::fmath;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_surface::Surface;

use crate::sc::{block, chamfer, cut, frame, mm, sound, vol, with_cx};

/// The edges of `b` on the circle of radius `r` about the origin in z = 0.
fn rim(b: &Brep, r: f64) -> Vec<EdgeId> {
    let on = |q: Point3| (fmath::hypot(q.x, q.y) - r).abs() < 1e-7 && q.z.abs() < 1e-7;
    b.edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => [0.0, 0.37, 1.0]
                .iter()
                .all(|k| on(curve.point(interval.min() + k * interval.length()))),
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect()
}

/// What is taken off the plate about a hole of radius `hole(h)` at the depth `h`, `cut(h)` after
/// the blend, down to `depth`, both cut off at the side `gap` from the axis: the discs summed by
/// Simpson's rule over `s`, `h = depth s^2`.
fn taken(gap: f64, depth: f64, hole: impl Fn(f64) -> f64, cut: impl Fn(f64) -> f64) -> f64 {
    let disc = |rho: f64| {
        let past = if rho > gap {
            rho * rho * fmath::acos(gap / rho) - gap * (rho * rho - gap * gap).sqrt()
        } else {
            0.0
        };
        PI * rho * rho - past
    };
    let n = 20_000_u32;
    (0..=n)
        .map(|i| {
            let weight = match i {
                _ if i == 0 || i == n => 1.0,
                _ if i % 2 == 1 => 4.0,
                _ => 2.0,
            };
            let s = f64::from(i) / f64::from(n);
            let h = depth * s * s;
            weight * 2.0 * depth * s / (3.0 * f64::from(n)) * (disc(cut(h)) - disc(hole(h)))
        })
        .sum()
}

/// A plate 40 x 30 x 10 with its top on z = 0 and a bore of radius 5 about z through it, `gap`
/// from its side at y = `gap`; the bore's seam lies along `x`.
fn bored(gap: f64, x: [f64; 3]) -> Brep {
    let plate = block([-20.0, gap - 30.0, -10.0], [40.0, 30.0, 10.0]);
    cut(&plate, &drill(x))
}

/// The bore's tool: a cylinder of radius 5 about z, its seam along `x`.
fn drill(x: [f64; 3]) -> Brep {
    let axis = frame([0.0, 0.0, -20.0], [0.0, 0.0, 1.0], x);
    with_cx(|cx| {
        let made = scx_make::cylinder(&axis, mm(5.0), mm(40.0), cx);
        made.unwrap().body
    })
}

/// [`bored`], the plate running on 10 past its side below 3 from its top.
fn stepped(gap: f64, x: [f64; 3]) -> Brep {
    let plate = block([-20.0, gap - 30.0, -10.0], [40.0, 40.0, 10.0]);
    let plate = cut(&plate, &block([-30.0, gap, -3.0], [60.0, 40.0, 10.0]));
    cut(&plate, &drill(x))
}

/// `b` with every face a NURBS net.
fn nets(b: &Brep) -> Brep {
    scx_bodyq::nurbs_twin(b, &[]).unwrap().body
}

/// The open rim chamfered 2 and 0.8, the bore 4 from the side, takes off the
/// closed form (the pin's 53.443088 and 8.205270 at 4). The blend's surface is within the zone
/// (1e-6) of the true one, so what it takes is off by at most that over the blend's area. The
/// chamfers 4 from the side were refused `blend_flatten`: a run-out was looked for along the rim,
/// which no run-out has, and the wall's net was continued past its sides over itself for it.
#[test]
fn an_open_bore_s_rim_on_nets_is_blended_as_on_the_plate() {
    let (r, gap) = (5.0, 4.0);
    let b = nets(&bored(gap, [1.0, 0.0, 0.0]));
    let edges = rim(&b, r);
    assert_eq!(edges.len(), 1);
    for size in [2.0, 0.8] {
        let after = chamfer(&b, &edges, size).unwrap_or_else(|e| panic!("{size}: {e:?}"));
        sound(&format!("chamfer {size}"), &after);
        let want = taken(gap, size, |_| r, |h| r + size - h);
        let off = vol(&b) - vol(&after) - want;
        // the zone over the chamfer, as long as its rim on the top
        let arc = 2.0 * (PI - fmath::acos(gap / (r + size)));
        let area = arc * (r + 0.5 * size) * size * core::f64::consts::SQRT_2;
        assert!(off.abs() <= 1e-6 * area, "{size}: {off:e} off {want}");
    }
}

/// The upright edge between the side and the bore's wall, chamfered 2 and 0.8, takes off 10 times
/// its section: the triangle of the edge, the foot `d` along the side and the foot `d` round the
/// wall, less the wall's circular segment. The run-out there puts the planes on their planes, and
/// the wall's net beside them is continued past its sides, no farther than they meet: continued
/// over itself, a rim's pcurve ran to the net's end (`blend_flatten`, `Jumps`).
#[test]
fn the_edge_of_an_open_bore_on_nets_is_chamfered_as_on_the_plate() {
    let upright = |b: &Brep| -> Vec<EdgeId> {
        let on = |q: Point3| (q.x + 3.0).abs() < 1e-7 && (q.y - 4.0).abs() < 1e-7;
        b.edges()
            .filter(|e| on(e.start().point()) && on(e.end().point()))
            .map(scx_brep::Edge::id)
            .collect()
    };
    let plain = bored(4.0, [1.0, 0.0, 0.0]);
    let twin = nets(&plain);
    for size in [2.0, 0.8] {
        let (sin, cos) = (fmath::sin(size / 5.0), fmath::cos(size / 5.0));
        // the foot on the wall is lower than the edge by `4 - (4 cos - 3 sin)`
        let triangle = 0.5 * size * (4.0 - 4.0 * cos + 3.0 * sin);
        let want = 10.0 * (triangle - 12.5 * (size / 5.0 - sin));
        for (form, b) in [("plain", &plain), ("nets", &twin)] {
            let case = format!("{form}, chamfer {size}");
            let edges = upright(b);
            assert_eq!(edges.len(), 1, "{case}");
            let after = chamfer(b, &edges, size).unwrap_or_else(|e| panic!("{case}: {e:?}"));
            sound(&case, &after);
            let got = vol(b) - vol(&after);
            // the zone over the chamfer, 10 high and under twice its size wide
            assert!(
                (got - want).abs() <= 1e-6 * 20.0 * size,
                "{case}: {got} vs {want}"
            );
        }
    }
}

/// No blend's sheet of `b` goes round the rim's axis, z, by a whole turn or to within a hundredth
/// of one: it would lie on itself. The turn is that of the sheet's own points, summed along it at
/// both sides and between them.
fn laps(case: &str, b: &Brep) {
    let mut sheets = 0;
    for f in b.faces() {
        if let Surface::Procedural(p) = f.surface() {
            let d = p.net().domain();
            for across in [0.0, 0.5, 1.0] {
                let v = d.y_min() + across * (d.y_max() - d.y_min());
                let angle = |i: u32| {
                    let u = d.x_min() + (d.x_max() - d.x_min()) * f64::from(i) / 720.0;
                    let q = f.surface().point(Point2::new(u, v));
                    fmath::atan2(q.y, q.x)
                };
                let whole = core::f64::consts::TAU;
                let round: f64 = (0..720)
                    .map(|i| {
                        let step = angle(i + 1) - angle(i);
                        step - whole * (step / whole).round()
                    })
                    .sum();
                let turn = round.abs() / whole;
                assert!(
                    turn > 0.5 && turn < 0.99,
                    "{case}, at {across}: {turn} of a turn"
                );
            }
            sheets += 1;
        }
    }
    assert!(sheets > 0, "{case}: no sheet");
}

/// Row `PF8856`: a rim cut in two by a leaning ball's seam runs on past its two ends no farther
/// than a whole one: what its links leave open together, not what each leaves.
#[test]
fn a_rim_in_two_links_does_not_run_on_round_to_itself() {
    let plate = block([-20.0, -26.0, -10.0], [40.0, 30.0, 10.0]);
    let ball = with_cx(|cx| {
        let axis = frame([0.0; 3], [0.3, -0.4, 0.86], [1.0, 0.2, 0.0]);
        scx_make::sphere(&axis, mm(5.0), cx).unwrap().body
    });
    let plain = cut(&plate, &ball);
    let wall: Vec<_> = (plain.faces())
        .filter(|f| !matches!(f.surface(), Surface::Plane(_)))
        .map(scx_brep::Face::id)
        .collect();
    let b = scx_bodyq::nurbs_twin(&plain, &wall).unwrap().body;
    let edges = rim(&b, 5.0);
    assert_eq!(edges.len(), 2);
    let after = chamfer(&b, &edges, 2.0).unwrap();
    sound("a leaning ball", &after);
    laps("a leaning ball", &after);
    // the line from 2 along the top to 2 along the ball
    let (s, c) = (5.0 * fmath::sin(0.4), 5.0 * fmath::cos(0.4));
    let line = |h: f64| 7.0 + (c - 7.0) * h / s;
    let want = taken(4.0, s, |h| (25.0 - h * h).sqrt(), line);
    let off = vol(&b) - vol(&after) - want;
    // the zone over the chamfer, under 7 pi round each side of the axis and 3 across
    assert!(off.abs() <= 1e-6 * 42.0 * PI, "{off:e} off {want}");
}

/// Row `PF8856`: the plate's planes nets and the bore's wall left a cylinder, wherever the wall's
/// seam is, on the plate and on a plate stepped down past the side, whose bore goes all the way
/// round below the step. The chamfer's sheet, run on past both ends of the rim round the
/// cylinder, stops short of itself: it went on to where its two ends were one section, and the
/// full check named it (`SidesOverlap`).
#[test]
fn an_open_rim_s_chamfer_does_not_run_on_round_to_itself() {
    let r = 5.0;
    let axes = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.6, 0.8, 0.0]];
    for (gap, step, x) in [
        (4.0, false, axes[0]),
        (4.0, false, axes[1]),
        (3.0, false, axes[2]),
        (4.0, true, axes[0]),
        (4.5, true, axes[1]),
    ] {
        let plain = if step { stepped(gap, x) } else { bored(gap, x) };
        let wall: Vec<_> = (plain.faces())
            .filter(|f| !matches!(f.surface(), Surface::Plane(_)))
            .map(scx_brep::Face::id)
            .collect();
        let b = scx_bodyq::nurbs_twin(&plain, &wall).unwrap().body;
        let edges = rim(&b, r);
        for size in [2.0, 0.8] {
            let case = format!("{gap} from the side, step {step}, seam {x:?}, chamfer {size}");
            let after = chamfer(&b, &edges, size).unwrap_or_else(|e| panic!("{case}: {e:?}"));
            sound(&case, &after);
            laps(&case, &after);
            let want = taken(gap, size, |_| r, |h| r + size - h);
            let off = vol(&b) - vol(&after) - want;
            let area = 2.0 * PI * (r + 0.5 * size) * size * core::f64::consts::SQRT_2;
            assert!(off.abs() <= 1e-6 * area, "{case}: {off:e} off {want}");
        }
    }
}
