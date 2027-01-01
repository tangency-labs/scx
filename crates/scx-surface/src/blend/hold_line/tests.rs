// Written for solidcorex. Apache-2.0.
//! Rounds held on a straight and on a curved edge, against closed forms; what is refused, by
//! name; and nets fitted to them, moved a little, and of another shape.

#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use scx_curve::{Circle, Circle2, Curve2, Line, Line2};
use scx_num::frame::{Frame, Frame2, Sense};
use scx_num::vector2d::Vec2;
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::Net;

use super::*;
use crate::blend::{
    BlendNet, Folding, NetFit, NetParts, NoIdentityCause, OffsetBlendError, Side, SpanClaim,
    SpanProof, StationCache, StationError, Undecided,
};
use crate::{Plane, Surface};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn plane(origin: Point3, x: Vec3, z: Vec3) -> Arc<Surface> {
    Arc::new(Surface::Plane(Plane::new(
        Frame::new(origin, z, x).unwrap(),
    )))
}

fn line2(origin: [f64; 2], along: [f64; 2]) -> Curve2 {
    let [[x, y], [u, v]] = [origin, along];
    Curve2::Line(Line2::new(Point2::new(x, y), Vec2::new(u, v)).unwrap())
}

fn circle2(x: Vec2, r: f64) -> Curve2 {
    let frame = Frame2::new(Point2::ORIGIN, x).unwrap();
    Curve2::Circle(Circle2::new(frame, mm(r), Sense::Forward).unwrap())
}

/// A round to hold on an edge: its supports, kept one first, and the edge with its run.
#[derive(Clone)]
struct Case {
    sides: [Support; 2],
    edge: Curve,
    span: [f64; 2],
}

/// The asked size, which no ball of these has.
const ASKED: f64 = 3.0;

impl Case {
    fn blend(&self, kept: usize) -> Blend {
        let [a, b] = self.sides.clone();
        let sides = if kept == 0 { [a, b] } else { [b, a] };
        let size = Size::Constant(mm(ASKED));
        Blend::new(sides, self.edge.clone(), size, Section::Circle).unwrap()
    }

    fn line(&self, kept: usize) -> Result<HoldLine, HoldLineError> {
        let (budget, stop) = (&mut Budget::unlimited(), &Stop::new());
        let least = self
            .blend(kept)
            .least_hold_radius(kept, &self.edge, self.span, budget, stop)?;
        Ok(HoldLine {
            kept_support: kept,
            cliff_curve: self.edge.clone(),
            cliff_span: self.span,
            min_effective_r: least,
        })
    }

    fn held(&self, kept: usize) -> Blend {
        attach(self.blend(kept), self.line(kept).unwrap()).unwrap()
    }

    /// Why it can't be held.
    fn why(&self) -> HoldLineError {
        self.line(0).unwrap_err()
    }
}

fn attach(blend: Blend, line: HoldLine) -> Result<Blend, HoldLineError> {
    blend
        .with_hold_line(line, &mut Budget::unlimited(), &Stop::new())
        .map_err(|e| match e {
            BlendError::HoldLine(e) => e,
            e => panic!("{e:?}"),
        })
}

/// The edge along x at y = 0, z = 2, over 0 to 10, on a wall leaning by `lean` from upright; the
/// floor tilted by `tilt` about the x axis, its rail `near` from the axis at x = 0 and `grow`
/// more for each millimetre.
fn straight(lean: f64, tilt: f64, near: f64, grow: f64) -> Case {
    let [sl, cl, st, ct] = [
        fmath::sin(lean),
        fmath::cos(lean),
        fmath::sin(tilt),
        fmath::cos(tilt),
    ];
    let top = Point3::new(0.0, 0.0, 2.0);
    let floor = plane(Point3::ORIGIN, Vec3::X, Vec3::new(0.0, -st, ct));
    let wall = plane(top, Vec3::X, Vec3::new(0.0, cl, sl));
    Case {
        sides: [
            Support::new(floor, Side::Front, line2([0.0, near], [1.0, grow])),
            Support::new(wall, Side::Front, line2([0.0, 0.0], [1.0, 0.0])),
        ],
        edge: Curve::Line(Line::new(top, Vec3::X).unwrap()),
        span: [0.0, 10.0],
    }
}

/// The edge a circle of radius 10 about the z axis in the top z = 2, over a quarter of it; the
/// kept rail the circle of radius `near` on the floor, `across` the axis from the edge or not.
fn curved(near: f64, across: bool) -> Case {
    let top = Point3::new(0.0, 0.0, 2.0);
    let rim = Frame::new(top, Vec3::Z, Vec3::X).unwrap();
    let from = Vec2::new(if across { -1.0 } else { 1.0 }, 0.0);
    Case {
        sides: [
            Support::new(
                plane(Point3::ORIGIN, Vec3::X, Vec3::Z),
                Side::Front,
                circle2(from, near),
            ),
            Support::new(
                plane(top, Vec3::X, Vec3::Z),
                Side::Front,
                circle2(Vec2::new(1.0, 0.0), 10.0),
            ),
        ],
        edge: Curve::Circle(Circle::new(rim, mm(10.0), Sense::Forward).unwrap()),
        span: [0.0, core::f64::consts::FRAC_PI_2],
    }
}

/// The five held rounds the tests below share.
fn cases() -> [Case; 5] {
    [
        straight(0.0, 0.0, 1.5, 0.0),
        straight(0.4, 0.3, 1.5, 0.0),
        straight(0.4, 0.0, 1.0, 0.1),
        curved(8.5, false),
        curved(11.5, false),
    ]
}

/// The controls of the section at `t` as one rational quadratic arc, from the first support's side:
/// each `[w x, w y, w z, w]`.
fn section(blend: &Blend, t: f64) -> [[f64; 4]; 3] {
    let s = blend.hold_line_station(t).unwrap();
    let [k, p] = [s.kept_point, s.cliff_point].map(|p| p - s.center);
    let r = s.effective_r;
    let half = k + p;
    let w = half.length() / (2.0 * r);
    // where the tangents at the two contacts meet
    let apex = half * (2.0 * r * r / half.dot(half));
    let mut out = [(k, 1.0), (apex, w), (p, 1.0)].map(|(d, w)| {
        let q = s.center + d;
        [q.x * w, q.y * w, q.z * w, w]
    });
    if blend.hold_line().unwrap().kept_support == 1 {
        out.reverse();
    }
    out
}

/// A net fitted to `blend` over `a` to `b`: in each of `n` equal spans the cubic that has the
/// section's controls and their rates at its ends; control `[row, column]` of `moved` moved by it.
fn fitted(
    blend: &Blend,
    [a, b]: [f64; 2],
    n: usize,
    moved: Option<([usize; 2], Vec3)>,
) -> NurbsSurface<3> {
    let h = (b - a) / n as f64;
    let (mut knots, mut rows) = (vec![a; 4], Vec::new());
    for i in 0..n {
        let t = a + h * i as f64;
        let end = if i + 1 == n { b } else { t + h };
        knots.extend([end; 3]);
        let rate = |t: f64| {
            // one-sided at the ends of the run, both to the fourth order in `e`
            let e = 1e-3 * h;
            let at = |k: f64| section(blend, (t + k * e).clamp(a, b));
            let w = if t - 2.0 * e < a {
                [
                    (0.0, -25.0),
                    (1.0, 48.0),
                    (2.0, -36.0),
                    (3.0, 16.0),
                    (4.0, -3.0),
                ]
            } else if t + 2.0 * e > b {
                [
                    (0.0, 25.0),
                    (-1.0, -48.0),
                    (-2.0, 36.0),
                    (-3.0, -16.0),
                    (-4.0, 3.0),
                ]
            } else {
                [
                    (-2.0, 1.0),
                    (-1.0, -8.0),
                    (0.0, 0.0),
                    (1.0, 8.0),
                    (2.0, -1.0),
                ]
            };
            let all = w.map(|(k, c)| (at(k), c));
            core::array::from_fn::<[f64; 4], 3, _>(|j| {
                core::array::from_fn(|x| {
                    all.iter().map(|(s, c)| c * s[j][x]).sum::<f64>() / (12.0 * e)
                })
            })
        };
        let (p, q, dp, dq) = (section(blend, t), section(blend, end), rate(t), rate(end));
        let inner = |base: [[f64; 4]; 3], d: [[f64; 4]; 3], by: f64| {
            core::array::from_fn::<[f64; 4], 3, _>(|j| {
                core::array::from_fn(|x| base[j][x] + d[j][x] * by)
            })
        };
        if i == 0 {
            rows.push(p);
        }
        rows.extend([inner(p, dp, h / 3.0), inner(q, dq, -h / 3.0), q]);
    }
    knots.push(b);
    let weights = rows.iter().flatten().map(|c| c[3]).collect();
    let mut points: Vec<[f64; 3]> = rows
        .iter()
        .flatten()
        .map(|c| [c[0] / c[3], c[1] / c[3], c[2] / c[3]])
        .collect();
    if let Some(([i, j], by)) = moved {
        let p = &mut points[3 * i + j];
        *p = [p[0] + by.x, p[1] + by.y, p[2] + by.z];
    }
    let u = KnotVector::new(3, knots).unwrap();
    let v = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let rows = rows.len();
    let weights = Some(Net::new(rows, 3, weights).unwrap());
    NurbsSurface::new(u, v, Net::new(rows, 3, points).unwrap(), weights).unwrap()
}

const TOL: f64 = 1e-4;

fn net_of(blend: &Blend, [a, b]: [f64; 2], net: NurbsSurface<3>) -> Result<BlendNet, NetError> {
    let along = Extent1d::new(a, b).unwrap();
    let (budget, stop) = (&mut Budget::unlimited(), &Stop::new());
    BlendNet::from_hold_line(blend.clone(), along, TOL, net, budget, stop)
}

/// The ball's radius, its centre and its two contacts by hand: straight and curved edges, leaning
/// walls and floors, a radius that grows along the edge, either support the kept one.
#[test]
fn the_ball_is_the_one_that_rolls_on_the_edge() {
    // on the level floor `k` from the edge's foot, 2 below the edge: r = (k^2 + 4) / 4
    let level = |k: f64| (k * k + 4.0) / 4.0;
    for kept in [0, 1] {
        for lean in [0.0, 0.4, -0.3] {
            let b = straight(lean, 0.0, 1.0, 0.1).held(kept);
            for t in [0.0, 3.7, 10.0] {
                let k = 1.0 + 0.1 * t;
                let s = b.hold_line_station(t).unwrap();
                assert!((s.effective_r - level(k)).abs() < 1e-12, "{s:?}");
                assert!(s.center.distance(Point3::new(t, k, level(k))) < 1e-12);
                assert!(s.kept_point.distance(Point3::new(t, k, 0.0)) < 1e-12);
                assert!(s.cliff_point.distance(Point3::new(t, 0.0, 2.0)) < 1e-12);
            }
            let least = b.hold_line().unwrap().min_effective_r.mm();
            assert!((least - 1.25).abs() < 1e-12);
        }
        // the floor tilted: 2 up is 2 cos(tilt) off it and 2 sin(tilt) along it
        let (s, c) = (2.0 * fmath::sin(0.3), 2.0 * fmath::cos(0.3));
        let r = ((1.5 - s) * (1.5 - s) + c * c) / (2.0 * c);
        let b = straight(0.4, 0.3, 1.5, 0.0).held(kept);
        assert!((b.hold_line_station(4.0).unwrap().effective_r - r).abs() < 1e-12);
        // inside the curved edge and outside it
        for near in [8.5, 11.5] {
            let b = curved(near, false).held(kept);
            for t in [0.0, 0.9, core::f64::consts::FRAC_PI_2] {
                let s = b.hold_line_station(t).unwrap();
                let (x, y) = (near * fmath::cos(t), near * fmath::sin(t));
                assert!(s.center.distance(Point3::new(x, y, level(1.5))) < 1e-12);
                assert!((s.effective_r - level(1.5)).abs() < 1e-12);
            }
        }
    }
}

/// The blend with its supports in the other order is held on the same edge, by the same balls.
#[test]
fn the_other_way_round_keeps_the_same_support() {
    for case in cases() {
        for kept in [0, 1] {
            let b = case.held(kept);
            let o = b.other_way();
            assert_eq!(o.hold_line().unwrap().kept_support, 1 - kept);
            assert!(o != b && o.other_way() == b);
            let t = 0.5 * (case.span[0] + case.span[1]);
            assert_eq!(o.hold_line_station(t), b.hold_line_station(t));
            let line = o.hold_line().unwrap().clone();
            assert_eq!(attach(case.blend(1 - kept), line).unwrap(), o);
        }
    }
}

/// Each thing asked of a hold line, refused by its own name.
#[test]
fn what_does_not_fit_is_refused_by_name() {
    let good = straight(0.4, 0.0, 1.5, 0.0);
    let line = good.line(0).unwrap();
    for kept in [2, 7, usize::MAX] {
        let line = HoldLine {
            kept_support: kept,
            ..line.clone()
        };
        let e = attach(good.blend(0), line).unwrap_err();
        assert_eq!(e, HoldLineError::Support { kept });
    }
    for span in [
        [9.0, 3.0],
        [7.0, 7.0],
        [f64::NAN, 3.0],
        [0.0, f64::INFINITY],
        [-1e308, 1e308],
    ] {
        let case = Case {
            span,
            ..good.clone()
        };
        assert!(matches!(case.why(), HoldLineError::Span { .. }), "{span:?}");
    }
    let twice = Case {
        span: [0.0, 7.0],
        ..curved(8.5, false)
    };
    assert!(matches!(twice.why(), HoldLineError::Span { .. }));
    for stated in [2.5, 1.56, 1.562_505, -3.0, 0.0, f64::NAN, f64::INFINITY] {
        let line = HoldLine {
            min_effective_r: mm(stated),
            ..line.clone()
        };
        let e = attach(good.blend(0), line).unwrap_err();
        assert!(
            matches!(e, HoldLineError::LeastRadius { .. }),
            "{stated}: {e:?}"
        );
    }
    // the edge's curve a millimetre on, against the kept rail: the same edge, other balls
    let on = Point3::new(1.0, 0.0, 2.0);
    let shifted = Case {
        sides: [
            good.sides[0].clone(),
            good.sides[1].with_rail(line2([1.0, 0.0], [1.0, 0.0])),
        ],
        edge: Curve::Line(Line::new(on, Vec3::X).unwrap()),
        ..good.clone()
    };
    let HoldLineError::NotSquare { t, by } = shifted.why() else {
        panic!("{:?}", shifted.why());
    };
    assert!(t == 0.0 && (by - 1.0).abs() < 1e-12);
    // the edge not on the other support's rail; below the floor; on it
    let mut off = good.clone();
    off.sides[1] = off.sides[1].with_rail(line2([0.0, 0.5], [1.0, 0.0]));
    assert!(matches!(off.why(), HoldLineError::RailOffEdge { by, .. } if (by - 0.5).abs() < 1e-12));
    let mut under = good.clone();
    let [floor, _] = &good.sides;
    under.sides[0] = Support::new(Arc::clone(floor.shared()), Side::Back, floor.rail().clone());
    assert_eq!(under.why(), HoldLineError::Behind { t: 0.0 });
    // a ball about the far side of a small circle has the rest of that circle in it
    let inside = curved(1.0, true);
    assert_eq!(inside.why(), HoldLineError::EdgeInside { t: 0.0 });
    // the edge straight above the floor's contact: no arc is the shorter one
    assert_eq!(
        straight(0.0, 0.0, 0.0, 0.0).why(),
        HoldLineError::NoArc { t: 0.0 }
    );
    // another section, another size, another spine
    let sides = || good.sides.clone();
    let other = [
        Blend::new(
            sides(),
            good.edge.clone(),
            Size::Constant(mm(3.0)),
            Section::Chord,
        ),
        Blend::new(
            sides(),
            good.edge.clone(),
            Size::ChordWidth(mm(3.0)),
            Section::Circle,
        ),
    ];
    for b in other {
        let e = attach(b.unwrap(), line.clone()).unwrap_err();
        assert_eq!(e, HoldLineError::NotARound);
    }
    let spine = Curve::Line(Line::new(on, Vec3::X).unwrap());
    let b = Blend::new(sides(), spine, Size::Constant(mm(3.0)), Section::Circle).unwrap();
    assert_eq!(attach(b, line.clone()).unwrap_err(), HoldLineError::Form);
    // and nothing is said past the edge's run
    let b = good.held(0);
    for t in [-1e-9, 10.1, f64::NAN] {
        let e = b.hold_line_station(t).unwrap_err();
        assert!(matches!(e, HoldLineError::Outside { .. }), "{t}");
    }
    assert_eq!(
        good.blend(0).hold_line_station(1.0),
        Err(HoldLineError::NoHoldLine)
    );
}

/// The least radius is the one read to rounding, however small the ball is: of one of 7.8e-6, zero,
/// a negative radius and one a hair over it are all refused, though each is within 1e-5 of it.
#[test]
fn a_small_least_radius_is_no_less_exact() {
    let mut case = straight(0.4, 0.0, 7.5e-6, 0.0);
    let top = Point3::new(0.0, 0.0, 1e-5);
    let wall = plane(
        top,
        Vec3::X,
        Vec3::new(0.0, fmath::cos(0.4), fmath::sin(0.4)),
    );
    case.sides[1] = Support::new(wall, Side::Front, line2([0.0, 0.0], [1.0, 0.0]));
    case.edge = Curve::Line(Line::new(top, Vec3::X).unwrap());
    let line = case.line(0).unwrap();
    // (7.5^2 + 10^2) / 20, in 1e-6
    let least = line.min_effective_r.mm();
    assert!((least - 7.8125e-6).abs() < 1e-18, "{least:e}");
    assert!(attach(case.blend(0), line.clone()).is_ok());
    for stated in [0.0, -1e-6, -3e-6, 7.9e-6, 1.5e-5, least * (1.0 + 1e-9)] {
        let line = HoldLine {
            min_effective_r: mm(stated),
            ..line.clone()
        };
        let e = attach(case.blend(0), line).unwrap_err();
        assert!(
            matches!(e, HoldLineError::LeastRadius { .. }),
            "{stated:e}: {e:?}"
        );
    }
}

/// Whether its balls fold over one another is not decided, with the same radius all along or not:
/// its sections are no envelope's.
#[test]
fn whether_held_balls_fold_is_undecided() {
    for case in cases() {
        let b = case.held(0);
        let along = Extent1d::new(case.span[0], case.span[1]).unwrap();
        let fold = |b: &Blend| b.balls_fold(along, TOL, [false; 2], &Stop::new()).unwrap();
        assert!(fold(&case.blend(0)).is_clear());
        let radius = b.hold_line().unwrap().min_effective_r.mm();
        assert_eq!(fold(&b), Folding::Undecided { radius });
    }
}

/// A bent edge: at the bend no one plane is square to it, so a station there is refused, read
/// from either side; as the end of the run it has one direction.
#[test]
fn a_corner_of_the_edge_is_read_on_the_side_the_run_has() {
    let bent = |span: [f64; 2]| {
        let points = vec![[0.0, 0.0, 2.0], [5.0, 0.0, 2.0], [10.0, 5.0, 2.0]];
        let knots = KnotVector::new(1, vec![0.0, 0.0, 5.0, 10.0, 10.0]).unwrap();
        let edge = Curve::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap()));
        let mut case = straight(0.0, 0.0, 1.5, 0.0);
        let top = plane(Point3::new(0.0, 0.0, 2.0), Vec3::X, Vec3::Z);
        let rail = {
            let points = vec![[0.0, 0.0], [5.0, 0.0], [10.0, 5.0]];
            let knots = KnotVector::new(1, vec![0.0, 0.0, 5.0, 10.0, 10.0]).unwrap();
            Curve2::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap()))
        };
        case.sides[1] = Support::new(top, Side::Front, rail);
        Case { edge, span, ..case }
    };
    assert!(bent([0.0, 5.0]).line(0).is_ok());
    assert!(matches!(
        bent([2.0, 8.0]).why(),
        HoldLineError::NotSquare { t, .. } if t >= 5.0
    ));
}

/// The stations are paid for before they are read, and a stop or a short budget comes out as
/// itself.
#[test]
fn stations_are_paid_for() {
    let case = straight(0.4, 0.0, 1.5, 0.0);
    let line = case.line(0).unwrap();
    let mut exact = Budget::new(65);
    let idle = Stop::new();
    let held = case
        .blend(0)
        .with_hold_line(line.clone(), &mut exact, &idle)
        .unwrap();
    assert_eq!(exact.used(), 65);
    let e = case
        .blend(0)
        .with_hold_line(line.clone(), &mut Budget::new(64), &idle);
    assert!(matches!(
        e,
        Err(BlendError::HoldLine(HoldLineError::Exhausted(_)))
    ));
    let set = Stop::new();
    set.set();
    let mut none = Budget::new(65);
    let e = case
        .blend(0)
        .with_hold_line(line, &mut none, &set)
        .unwrap_err();
    assert!(e == BlendError::HoldLine(HoldLineError::Stopped) && none.used() == 0);

    // the net's rows: as many units for each span, whatever else the net holds
    let along = Extent1d::new(0.0, 10.0).unwrap();
    let paid = |n: usize| {
        let mut b = Budget::unlimited();
        let net = fitted(&held, [0.0, 10.0], n, None);
        BlendNet::from_hold_line(held.clone(), along, TOL, net, &mut b, &idle).unwrap();
        b.used()
    };
    assert_eq!(paid(8), 4 * paid(2));
    let net = || fitted(&held, [0.0, 10.0], 2, None);
    let of =
        |b: &mut Budget, stop| BlendNet::from_hold_line(held.clone(), along, TOL, net(), b, stop);
    assert!(of(&mut Budget::new(paid(2)), &idle).is_ok());
    let short = of(&mut Budget::new(paid(2) - 1), &idle);
    assert!(matches!(short, Err(NetError::Exhausted(_))));
    let mut none = Budget::unlimited();
    assert!(of(&mut none, &set) == Err(NetError::Stopped) && none.used() == 0);
}

/// Nothing that answers for a blend of two tangent supports answers for one held on an edge, where
/// the same blend, held on none, is answered: no closed form, no certified or sampled net, no
/// station, no offset, and no net read back as one of those.
#[test]
fn a_held_round_is_never_read_as_a_round_of_two_supports() {
    let case = straight(0.0, 0.0, 1.5, 0.0);
    let (plain, held) = (case.blend(0), case.held(0));
    assert!(plain.two_sided() && !held.two_sided() && plain != held);
    assert!(plain.exact().is_some() && held.exact().is_none());
    assert!(held.still(mm(0.0)).is_none() && held.extrusion_round().is_none());
    let along = Extent1d::new(0.0, 10.0).unwrap();
    assert!(!held.revolves(along));
    let (budget, stop) = (&mut Budget::unlimited(), &Stop::new());
    let net = plain
        .to_nurbs(along, TOL, NetFit::Exact, budget, stop)
        .unwrap();
    assert!(net.bound().is_some());
    let refused = Err(NetError::HeldOnEdge);
    let exact = NetFit::Exact;
    assert_eq!(held.to_nurbs(along, TOL, exact, budget, stop), refused);
    assert_eq!(
        held.to_nurbs_sampled(along, &[], &[], TOL, exact, budget, stop),
        refused
    );
    let parts = |blend: &Blend| {
        BlendNet::from_parts(NetParts {
            blend: blend.clone(),
            tolerance: TOL,
            fit: exact,
            joints: Vec::new(),
            claims: vec![SpanClaim::Certified; net.spans().len()],
            net: net.hermite().clone(),
            revolved: None,
            reserve: None,
        })
    };
    assert!(parts(&plain).is_ok());
    assert_eq!(parts(&held), refused);
    assert!(plain.station_in(5.0, &mut StationCache::new()).is_ok());
    assert_eq!(
        held.station_in(5.0, &mut StationCache::new()).unwrap_err(),
        StationError::HeldOnEdge { t: 5.0 }
    );
    assert!(plain.offset(mm(0.5), TOL, budget, stop).is_ok());
    assert!(matches!(
        held.offset(mm(0.5), TOL, budget, stop),
        Err(OffsetBlendError::NoIdentity {
            cause: NoIdentityCause::HeldOnEdge
        })
    ));
}

/// A net fitted to the round is taken with the distance measured, and states no bound; either
/// support kept, over the whole run or a part of it.
#[test]
fn a_fitted_net_is_measured_against_the_balls() {
    for case in cases() {
        for kept in [0, 1] {
            let b = case.held(kept);
            let [lo, hi] = case.span;
            for run in [[lo, hi], [lo + 0.2 * (hi - lo), lo + 0.7 * (hi - lo)]] {
                let net = net_of(&b, run, fitted(&b, run, 8, None)).unwrap();
                assert!(net.bound().is_none() && net.undecided() == Some(Undecided::Sampled));
                let far = net.sampled().unwrap();
                assert!(far <= TOL && !net.is_over_tolerance(), "{far:e}");
                assert_eq!(net.spans().len(), 8);
                // read again between the samples, by the closed form of the ball
                let mut most = 0.0_f64;
                for i in 0..=40 {
                    let t = run[0] + (run[1] - run[0]) * (f64::from(i) / 40.0);
                    let s = b.hold_line_station(t.min(run[1])).unwrap();
                    for j in 0..=10 {
                        let v = f64::from(j) / 10.0;
                        let [x, y, z] = net.net().point([t, v], [Approach::Above; 2]).unwrap();
                        let r = Point3::new(x, y, z).distance(s.center);
                        most = most.max((r - s.effective_r).abs());
                    }
                }
                assert!(most <= 2.0 * far + 1e-12, "{most:e} {far:e}");
                // it is not edited, and merges no spans
                let (budget, stop) = (&mut Budget::unlimited(), &Stop::new());
                let part = Extent1d::new(run[0], 0.5 * (run[0] + run[1])).unwrap();
                assert_eq!(net.edited(part, budget, stop), Err(NetError::HeldOnEdge));
                assert_eq!(net.coarsened(0.0), net);
                let mid = 0.5 * (run[0] + run[1]);
                assert!(net.definition_jet(mid, 0.5, Approach::Above).is_none());
            }
        }
    }
    // the curved ones are fits, so there is a distance to measure: a cubic with the right ends and
    // rates is off by 10 h^4 / 384 on the edge, 6e-4 for a span a quarter of this run
    let b = curved(8.5, false).held(0);
    let run = [0.0, core::f64::consts::FRAC_PI_2];
    let far = |n| net_of(&b, run, fitted(&b, run, n, None)).unwrap().sampled();
    let (coarse, fine) = (far(8).unwrap(), far(16).unwrap());
    assert!(coarse > 1e-6 && fine < 0.1 * coarse, "{coarse:e} {fine:e}");
    assert!(matches!(
        net_of(&b, run, fitted(&b, run, 4, None)),
        Err(NetError::HoldLine(HoldLineError::NetOff { by, .. })) if by > TOL && by < 7e-4
    ));
}

/// Nets that are not the round's: flat across, moved inside with both sides right, a side off its
/// contact, the supports the other way round, over another run, and turned back.
#[test]
fn a_net_of_another_shape_is_refused() {
    let case = straight(0.4, 0.0, 1.5, 0.0);
    let (b, run) = (case.held(0), case.span);
    let off = |net: NurbsSurface<3>| match net_of(&b, run, net) {
        Err(NetError::HoldLine(HoldLineError::NetOff { by, .. })) => by,
        other => panic!("{other:?}"),
    };
    let strip = |u: [f64; 2], points: Vec<[f64; 3]>| {
        let k = |a, b| KnotVector::new(1, vec![a, a, b, b]).unwrap();
        NurbsSurface::new(
            k(u[0], u[1]),
            k(0.0, 1.0),
            Net::new(2, 2, points).unwrap(),
            None,
        )
        .unwrap()
    };
    let flat = |u| {
        let [k0, p0, k1, p1] = [
            [0.0, 1.5, 0.0],
            [0.0, 0.0, 2.0],
            [10.0, 1.5, 0.0],
            [10.0, 0.0, 2.0],
        ];
        strip(u, vec![k0, p0, k1, p1])
    };
    // a quarter across, the chord 2.5 long is inside the ball of 1.5625 by more than half its sagitta
    assert!(off(flat([0.0, 10.0])) > 0.25);
    assert_eq!(
        net_of(&b, run, flat([0.0, 1.0])).unwrap_err(),
        NetError::HoldLine(HoldLineError::NetRun)
    );
    for (at, by) in [
        ([4, 1], Vec3::new(0.0, 0.0, 0.01)),
        ([4, 0], Vec3::new(0.0, 0.01, 0.0)),
        ([4, 2], Vec3::new(0.0, 0.0, 0.01)),
    ] {
        let far = off(fitted(&b, run, 4, Some((at, by))));
        assert!((TOL..0.01).contains(&far), "{at:?}: {far:e}");
    }
    let swapped = fitted(&case.held(1), run, 4, None);
    assert!(off(swapped) > 1.0);
    // no net for a blend held on none, for a tolerance of none, or past the edge's run
    let net = || fitted(&b, run, 4, None);
    assert_eq!(
        net_of(&case.blend(0), run, net()).unwrap_err(),
        NetError::HoldLine(HoldLineError::NoHoldLine)
    );
    let short = Case {
        span: [0.0, 9.0],
        ..case
    };
    assert!(matches!(
        net_of(&short.held(0), run, net()).unwrap_err(),
        NetError::HoldLine(HoldLineError::Outside { .. })
    ));
    let along = Extent1d::new(0.0, 10.0).unwrap();
    for tol in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        let (budget, stop) = (&mut Budget::unlimited(), &Stop::new());
        let made = BlendNet::from_hold_line(b.clone(), along, tol, net(), budget, stop);
        assert_eq!(made, Err(NetError::Refused), "{tol}");
    }
    // each span keeps its own distance
    let good = net_of(&b, run, net()).unwrap();
    for s in good.spans() {
        assert!(matches!(
            s.proof(),
            SpanProof::Unproven { sampled, why: Undecided::Sampled } if sampled <= TOL
        ));
    }
}
