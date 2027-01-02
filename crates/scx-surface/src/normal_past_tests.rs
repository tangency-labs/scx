// Written for solidcorex. Apache-2.0.
//! [`Surface::normal_past_over`] against closed forms (the pin's `NetNormals::past` tests,
//! #36095, on scx's surfaces).
#![allow(clippy::unwrap_used, clippy::panic)]

use core::f64::consts::{FRAC_PI_2, PI};
use std::sync::Arc;

use scx_num::budget::{Budget, Stop};
use scx_num::certified::gamma;
use scx_num::extent2d::Extent2d;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Vec3;
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};

use super::{Ask, Cell, Free, NormalPast, PaidTrim, Trim, half_sum};
use crate::{Cylinder, Sphere, Surface, SurfaceError};

/// `0.01` degrees.
const HUNDREDTH: f64 = 0.01 * PI / 180.0;

/// A trim that is a box of the parameters, counting the points it is offered.
struct Within {
    face: Extent2d,
    offered: usize,
}

impl Trim for Within {
    fn is_off(&mut self, cell: Extent2d) -> bool {
        let (f, c) = (self.face, cell);
        c.max().x <= f.min().x
            || c.min().x >= f.max().x
            || c.max().y <= f.min().y
            || c.min().y >= f.max().y
    }
    fn is_inside(&mut self, uv: Point2) -> bool {
        self.offered += 1;
        let (lo, hi) = (self.face.min(), self.face.max());
        lo.x < uv.x && uv.x < hi.x && lo.y < uv.y && uv.y < hi.y
    }
}

/// A trim that proves nothing.
struct Nothing;

impl Trim for Nothing {
    fn is_off(&mut self, _: Extent2d) -> bool {
        false
    }
    fn is_inside(&mut self, _: Point2) -> bool {
        false
    }
}

fn uv(u0: f64, v0: f64, u1: f64, v1: f64) -> Extent2d {
    Extent2d::from_bounds(u0, v0, u1, v1).unwrap()
}

/// A Bezier net from its rows of points (`u` along the rows' order).
fn net(rows: &[Vec<[f64; 3]>]) -> Surface {
    let (p, q) = (rows.len() - 1, rows[0].len() - 1);
    let knots = |d: usize| {
        let k = [vec![0.0; d + 1], vec![1.0; d + 1]].concat();
        KnotVector::new(d, k).unwrap()
    };
    let points = Net::new(p + 1, q + 1, rows.concat()).unwrap();
    let n = NurbsSurface::new(knots(p), knots(q), points, None).unwrap();
    Surface::Nurbs(Arc::new(n))
}

/// The answer over the box `over` trimmed to `face`, a witness checked: inside the face, its
/// normal past the angle.
fn past(s: &Surface, over: Extent2d, face: Extent2d, d: Vec3, angle: f64) -> NormalPast {
    let mut trim = Within { face, offered: 0 };
    let mut budget = Budget::unlimited();
    let out = s
        .normal_past_over(over, d, angle, &mut trim, &mut budget, &Stop::new())
        .unwrap();
    if let NormalPast::Somewhere(at) = out {
        assert!(trim.is_inside(at), "{at:?}");
        let n = s
            .normal(at, [scx_nurbs::Approach::Above; 2])
            .unwrap()
            .as_vec();
        let d = d * (1.0 / d.x.abs().max(d.y.abs()).max(d.z.abs()));
        let turns = fmath::atan2(n.cross(d).length(), n.dot(d));
        assert!(turns > angle, "{at:?} turns {turns}, not past {angle}");
    }
    out
}

fn somewhere(p: NormalPast) -> bool {
    matches!(p, NormalPast::Somewhere(_))
}

const UNIT: fn() -> Extent2d = || uv(0.0, 0.0, 1.0, 1.0);

/// A wall along `+x` swept along a cubic across it: every normal is square to `x`. Its
/// interval's cones reach past 90.01 degrees; none is proved past it, and all are past 89.
#[test]
fn a_wall_along_a_direction_is_within_a_quarter_turn_where_its_interval_reaches_past() {
    let curve = [[0.0, 0.0], [0.0, 20.0], [10.0, 35.0], [10.0, 60.0]];
    let row = |x: f64| curve.iter().map(|&[y, z]| [x, y, z]).collect::<Vec<_>>();
    let s = net(&[row(0.0), row(10.0)]);
    let x = Vec3::X;
    for d in [x, -x] {
        let whole = s
            .normal_angle_over(
                UNIT(),
                d,
                &mut |_| false,
                &mut Budget::unlimited(),
                &Stop::new(),
            )
            .unwrap()
            .unwrap();
        assert!(whole[1] > FRAC_PI_2 + HUNDREDTH, "{whole:?}");
        let at = |angle| past(&s, UNIT(), UNIT(), d, angle);
        assert_eq!(at(FRAC_PI_2 + HUNDREDTH), NormalPast::Nowhere);
        assert!(somewhere(at(89.0_f64.to_radians())));
    }
}

/// `z = a (X^2 + Y^2)` over `[-1, 1]^2`, normals `(-2 a X, -2 a Y, 1)`.
fn paraboloid(a: f64) -> Surface {
    let side = [-1.0, 0.0, 1.0];
    let height = [1.0, -1.0, 1.0];
    let rows = (0..3).map(|i| {
        let point = |j: usize| [side[i], side[j], a * (height[i] + height[j])];
        (0..3).map(point).collect()
    });
    net(&rows.collect::<Vec<_>>())
}

/// The paraboloid's half `X <= 0`: from `+x` its normals reach a quarter turn on its edge alone.
/// Nothing is past 90.01 degrees, though the rest of the surface, inside the box asked about but
/// off the face, is; and in the other sense a point is.
#[test]
fn a_face_square_to_a_direction_only_along_its_edge_leans_back_nowhere() {
    let s = paraboloid(0.25);
    let half = uv(0.0, 0.0, 0.5, 1.0);
    let x = Vec3::X;
    let angle = FRAC_PI_2 + HUNDREDTH;
    assert_eq!(past(&s, half, half, x, angle), NormalPast::Nowhere);
    assert_eq!(past(&s, UNIT(), half, x, angle), NormalPast::Nowhere);
    assert!(somewhere(past(&s, UNIT(), UNIT(), x, angle)));
    assert!(somewhere(past(&s, half, half, x, 88.0_f64.to_radians())));
    assert!(somewhere(past(&s, half, half, -x, angle)));
}

/// A flat square net of normal `+z`, and a direction `lean` radians past square to it.
fn leaning(lean: f64) -> (Surface, Vec3) {
    let row = |x: f64| vec![[x, 0.0, 0.0], [x, 10.0, 0.0]];
    let d = Vec3::new(fmath::cos(lean), 0.0, -fmath::sin(lean));
    (net(&[row(0.0), row(10.0)]), d)
}

/// A face leaning back 0.02 and 0.011 degrees is past 0.01 and nowhere past 0.03 and 0.012; one
/// at exactly 0.01 is never proved past it. A direction as long as a float can be, or as
/// short, answers as a unit one does.
#[test]
fn a_lean_past_a_hundredth_of_a_degree_is_found_and_a_tie_is_not() {
    let degree = PI / 180.0;
    for (lean, beyond) in [(0.02, 0.03), (0.011, 0.012)] {
        let (s, d) = leaning(lean * degree);
        for d in [d, d * 1e308, d * 1e-300] {
            let at = |angle| past(&s, UNIT(), UNIT(), d, FRAC_PI_2 + angle);
            assert!(somewhere(at(HUNDREDTH)), "{lean} from {d:?}");
            assert_eq!(at(beyond * degree), NormalPast::Nowhere);
        }
    }
    let (s, d) = leaning(HUNDREDTH);
    let tie = past(&s, UNIT(), UNIT(), d, FRAC_PI_2 + HUNDREDTH);
    assert!(!somewhere(tie), "{tie:?}");
}

/// A piece past the angle is a witness only where the face takes its middle: a face on one
/// corner of the net is found within three rounds of quarters, and one that takes no point
/// leaves the answer unknown.
#[test]
fn a_piece_past_the_angle_is_a_witness_only_on_the_face() {
    let (s, d) = leaning(2.0 * HUNDREDTH);
    let ask = |trim: &mut dyn Trim| {
        let angle = FRAC_PI_2 + HUNDREDTH;
        s.normal_past_over(
            UNIT(),
            d,
            angle,
            trim,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap()
    };
    let face = uv(0.0, 0.0, 0.2, 0.2);
    let mut corner = Within { face, offered: 0 };
    let NormalPast::Somewhere(at) = ask(&mut corner) else {
        panic!("no witness in the corner")
    };
    assert!(at.x < 0.2 && at.y < 0.2, "{at:?}");
    assert!(corner.offered <= 1 + 4 + 16, "{} points", corner.offered);
    assert_eq!(ask(&mut Nothing), NormalPast::Unknown);
}

/// The round kinds are read by their own ranges: a whole sphere has normals past any angle
/// below a half turn (the pin proves neither), a cylinder's are square to its axis. Nothing is
/// proved from no direction or past an angle outside a half turn; a stop and an empty budget are
/// errors.
#[test]
fn the_round_kinds_answer_by_their_own_ranges() {
    let mm = Length::from_mm;
    let z = Vec3::Z;
    let ball = Surface::Sphere(Sphere::new(Frame::WORLD, mm(5.0), Sense::Forward).unwrap());
    for angle in [0.0, 1.0, 3.0] {
        assert!(somewhere(past(&ball, UNIT(), UNIT(), z, angle)), "{angle}");
    }
    assert_eq!(past(&ball, UNIT(), UNIT(), z, PI), NormalPast::Nowhere);
    let tube = Surface::Cylinder(Cylinder::new(Frame::WORLD, mm(2.0), Sense::Forward).unwrap());
    let wall = uv(0.0, 0.0, 4.0 * PI, 7.0);
    let at = |angle| past(&tube, wall, wall, z, angle);
    assert_eq!(at(FRAC_PI_2 + HUNDREDTH), NormalPast::Nowhere);
    assert!(somewhere(at(FRAC_PI_2 - HUNDREDTH)));
    for (d, angle) in [(z * 0.0, 1.0), (z, 4.0), (z, -0.1), (z, f64::NAN)] {
        assert_eq!(past(&tube, wall, wall, d, angle), NormalPast::Unknown);
    }
    let ask = |budget: &mut Budget, stop: &Stop| {
        let mut trim = Within {
            face: wall,
            offered: 0,
        };
        tube.normal_past_over(wall, z, 1.0, &mut trim, budget, stop)
    };
    let stop = Stop::new();
    stop.set();
    let stopped = ask(&mut Budget::unlimited(), &stop);
    assert!(matches!(stopped, Err(SurfaceError::Stopped)));
    let spent = ask(&mut Budget::new(0), &Stop::new());
    assert!(matches!(spent, Err(SurfaceError::Exhausted(_))));
}

/// A paid trim's answers come from the walk's own balance: the net's knots and points, a unit a cell and
/// three an answer, spent on one less, wherever that ends.
#[test]
fn a_trim_is_paid_from_the_walks_balance() {
    struct Dear(Within, u64);
    fn three(budget: &mut Budget, stop: &Stop) -> Result<(), SurfaceError> {
        stop.check().map_err(|_| SurfaceError::Stopped)?;
        budget.charge(3).map_err(SurfaceError::Exhausted)
    }
    impl Dear {
        fn paid(&mut self, r: Result<(), SurfaceError>) -> Result<&mut Within, SurfaceError> {
            r?;
            self.1 += 1;
            Ok(&mut self.0)
        }
    }
    impl PaidTrim for Dear {
        fn is_off(
            &mut self,
            cell: Extent2d,
            budget: &mut Budget,
            stop: &Stop,
        ) -> Result<bool, SurfaceError> {
            let paid = three(budget, stop);
            Ok(self.paid(paid)?.is_off(cell))
        }
        fn is_inside(
            &mut self,
            uv: Point2,
            budget: &mut Budget,
            stop: &Stop,
        ) -> Result<bool, SurfaceError> {
            let paid = three(budget, stop);
            Ok(self.paid(paid)?.is_inside(uv))
        }
    }
    let s = net(&[
        vec![[0.0, 0.0, 0.0], [0.0, 10.0, 0.0]],
        vec![[10.0, 0.0, 0.0], [10.0, 10.0, 8.0]],
    ]);
    let face = uv(0.1, 0.2, 0.7, 0.9);
    for angle in [0.1, 0.5, 0.7, 1.5] {
        let ask = |grant: u64, stop: &Stop| {
            let mut trim = Dear(Within { face, offered: 0 }, 0);
            let mut budget = Budget::new(grant);
            let z = Vec3::Z;
            let got = s.normal_past_over_paid(UNIT(), z, angle, &mut trim, &mut budget, stop);
            (got, trim.1, budget.used())
        };
        let free = past(&s, UNIT(), face, Vec3::Z, angle);
        let stop = Stop::new();
        let (got, answers, all) = ask(u64::MAX, &stop);
        assert_eq!(got, Ok(free), "{angle}");
        // eight knots and four points, and no more cells than answers
        assert!(
            3 * answers + 12 < all && all <= 4 * answers + 12,
            "{all} for {answers}"
        );
        assert_eq!(ask(all, &stop).0, Ok(free));
        for grant in 0..all {
            let got = ask(grant, &stop).0;
            assert!(
                matches!(got, Err(SurfaceError::Exhausted(_))),
                "{grant}: {got:?}"
            );
        }
        stop.set();
        assert_eq!(ask(u64::MAX, &stop), (Err(SurfaceError::Stopped), 0, 0));
    }
}

/// The strip `z = t^2` over `u` in `[1, 1 + 3e]`, three floats' spacing wide, asked up to
/// `1 + 2e`: past 0.86 radians for `t` in `(0.5813, 2/3)`, where the middle of the span is no
/// float. No float there is strictly inside the trim, so the answer is `Unknown`, never
/// `Nowhere`; over the whole of it, and with the parameters turned, too. At an angle its normals
/// do not reach it is `Nowhere`.
#[test]
fn a_span_with_no_float_at_its_middle_loses_no_strip() {
    let e = f64::EPSILON;
    let span = |d: usize, a: f64, b: f64| {
        KnotVector::new(d, [vec![a; d + 1], vec![b; d + 1]].concat()).unwrap()
    };
    let rows = [[0.0, 0.0], [0.5, 0.0], [1.0, 1.0]];
    let points = rows.map(|[x, z]| [[x, 0.0, z], [x, 1.0, z]]).concat();
    let narrow = NurbsSurface::new(
        span(2, 1.0, 1.0 + 3.0 * e),
        span(1, 0.0, 1.0),
        Net::new(3, 2, points).unwrap(),
        None,
    )
    .unwrap();
    let s = Surface::Nurbs(Arc::new(narrow));
    let whole = uv(1.0, 0.0, 1.0 + 3.0 * e, 1.0);
    let face = uv(1.0, 0.0, 1.0 + 2.0 * e, 1.0);
    let ask = |face, angle| past(&s, whole, face, Vec3::Z, angle);
    assert_eq!(ask(face, 0.86), NormalPast::Unknown);
    assert_ne!(ask(whole, 0.86), NormalPast::Nowhere);
    // `atan(2)`, the steepest of the span, is 1.1072
    assert_eq!(ask(whole, 1.11), NormalPast::Nowhere);

    let turned: Vec<_> = [0.0, 1.0]
        .iter()
        .flat_map(|&y| rows.map(|[x, z]| [x, y, z]))
        .collect();
    let turned = NurbsSurface::new(
        span(1, 0.0, 1.0),
        span(2, 1.0, 1.0 + 3.0 * e),
        Net::new(2, 3, turned).unwrap(),
        None,
    )
    .unwrap();
    let s = Surface::Nurbs(Arc::new(turned));
    let (whole, face) = (
        uv(0.0, 1.0, 1.0, 1.0 + 3.0 * e),
        uv(0.0, 1.0, 1.0, 1.0 + 2.0 * e),
    );
    // `S_u x S_v` looks down here
    assert_eq!(past(&s, whole, face, -Vec3::Z, 0.86), NormalPast::Unknown);
}

/// The halves of a cell cover it, whatever its middle, and a point it gives lies strictly
/// inside.
#[test]
fn the_parts_of_a_cell_cover_it() {
    let e = f64::EPSILON;
    for (a, b) in [
        (0.0, 1.0),
        (1.0, 1.0 + e),
        (1.0, 1.0 + 3.0 * e),
        (-1.0, e / 4.0),
    ] {
        let cell = Cell::of([a, b], [a, b]);
        let parts: Vec<_> = cell.parts(true).map(|(c, _, _)| c).collect();
        assert_eq!(parts.len(), 4);
        let (first, last) = (parts[0].outer().unwrap(), parts[3].outer().unwrap());
        assert!(first.min().x == a && last.max().y == b);
        assert!(first.max().x >= last.min().x && first.max().y >= last.min().y);
        for p in parts.iter().chain([&cell]).filter_map(Cell::inner_point) {
            assert!(a < p.x && p.x < b, "{p:?} in {a} {b}");
        }
        let exact = 0.5 * (a + b) - a == b - 0.5 * (a + b) && b - a > 4.0 * e;
        if exact && a == 0.0 {
            assert_eq!(first.max(), last.min());
        }
    }
    assert_eq!(half_sum(1.0, 1.0 + e), [1.0, 1.0 + e]);
    assert_eq!(half_sum(1.0, 3.0), [2.0, 2.0]);
}

/// A net of many spans takes the normal's polynomials of a span only as it reads it: none for a
/// set stop or an empty budget, none for a span off the trim, and at most one for each unit
/// charged.
#[test]
fn a_net_of_many_spans_is_read_as_it_is_charged() {
    let count = 200_usize;
    #[allow(clippy::cast_precision_loss)]
    let breaks: Vec<[f64; 2]> = (0..count).map(|i| [i as f64, (i + 1) as f64]).collect();
    let spans = [breaks.clone(), breaks];
    let s = net(&[
        vec![[0.0, 0.0, 0.0], [0.0, 1.0, 0.0]],
        vec![[1.0, 0.0, 0.0], [1.0, 1.0, 0.0]],
    ]);
    let ask = Ask {
        angle: 1.0,
        d: Vec3::Z,
        cos: [fmath::cos(1.0) - gamma(4), fmath::cos(1.0) + gamma(4)],
        len: [1.0 - gamma(4), 1.0 + gamma(4)],
    };
    let run = |face: Extent2d, budget: &mut Budget, stop: &Stop| {
        let mut made = 0;
        let mut form = |_: &Extent2d| {
            made += 1;
            None
        };
        let mut trim = Within { face, offered: 0 };
        let out = s.past_on(&spans, &ask, &mut form, &mut Free(&mut trim), budget, stop);
        (out, made)
    };
    let all = uv(0.0, 0.0, 200.0, 200.0);
    let stop = Stop::new();
    stop.set();
    let (out, made) = run(all, &mut Budget::unlimited(), &stop);
    assert!(matches!(out, Err(SurfaceError::Stopped)) && made == 0);
    let (out, made) = run(all, &mut Budget::new(0), &Stop::new());
    assert!(matches!(out, Err(SurfaceError::Exhausted(_))) && made == 0);
    let (out, made) = run(all, &mut Budget::new(7), &Stop::new());
    assert!(matches!(out, Err(SurfaceError::Exhausted(_))) && made == 7);
    // one span in from the corner: four spans are not off it
    let (out, made) = run(uv(0.0, 0.0, 1.5, 1.5), &mut Budget::new(5000), &Stop::new());
    assert!(matches!(out, Ok(NormalPast::Nowhere) | Err(_)), "{out:?}");
    assert_eq!(made, 4);
}
