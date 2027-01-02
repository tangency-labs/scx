// Written for solidcorex. Apache-2.0.
//! Rounds held on a straight and on a curved edge, against closed forms; what is refused, by
//! name; and nets fitted to them, moved a little, and of another shape.

#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use scx_curve::{Circle, Circle2, Line, Line2};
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
        self.line_with(kept, HoldSection::Envelope)
    }

    fn line_with(&self, kept: usize, section: HoldSection) -> Result<HoldLine, HoldLineError> {
        let (budget, stop) = (&mut Budget::unlimited(), &Stop::new());
        let least = self
            .blend(kept)
            .least_hold_radius_for(kept, &self.edge, self.span, section, budget, stop)?;
        Ok(HoldLine {
            kept_support: kept,
            cliff_curve: self.edge.clone(),
            cliff_span: self.span,
            min_effective_r: least,
            section,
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

/// The controls of the section at `t` as one rational quadratic arc on the section circle,
/// from the first support's side: each `[w x, w y, w z, w]`.
fn section(blend: &Blend, t: f64) -> [[f64; 4]; 3] {
    let s = blend.hold_line_station(t).unwrap();
    let [k, p] = [s.kept_point, s.cliff_point].map(|p| p - s.section_center);
    let r = s.section_radius;
    let half = k + p;
    let w = half.length() / (2.0 * r);
    // where the tangents at the two contacts meet
    let apex = half * (2.0 * r * r / half.dot(half));
    let mut out = [(k, 1.0), (apex, w), (p, 1.0)].map(|(d, w)| {
        let q = s.section_center + d;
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

/// Varying-radius characteristic circle `(X - C) . C' + r r' = 0` on both a strongly tapering
/// planar strip (axis-aligned and double-turned) and a curved `Cylinder` kept support (`m' != 0`
/// and `r' != 0`): verifies exact analytic `r'(t)` and `C'(t)` against finite differences,
/// verifies both contacts and all `point_at(v)` points lie on both the sphere and envelope plane,
/// and verifies `section_radius == r sqrt(1 - (r'/|C'|)^2) < r`.
#[test]
fn varying_radius_characteristic_circle_plane_and_cylinder() {
    use scx_num::math::Affine;

    // Helper: check every kinematic and envelope invariant on `blend` at interior `ts`.
    let check_blend = |label: &str, blend: &Blend, ts: &[f64]| {
        let eps = 1e-6;
        for &t in ts {
            let s = blend.hold_line_station(t).unwrap();
            let s_lo = blend.hold_line_station(t - eps).unwrap();
            let s_hi = blend.hold_line_station(t + eps).unwrap();

            // 1. Exact analytic r'(t) and C'(t) vs central finite difference (< 1e-9).
            let r_d = s.effective_r_deriv.unwrap();
            let c_d = s.center_deriv.unwrap();
            let r_fd = (s_hi.effective_r - s_lo.effective_r) / (2.0 * eps);
            let c_fd = (s_hi.center - s_lo.center) * (1.0 / (2.0 * eps));
            assert!(
                (r_d - r_fd).abs() < 1e-9,
                "{label} t={t}: r' analytic={r_d} fd={r_fd}"
            );
            assert!(
                (c_d - c_fd).length() < 1e-9,
                "{label} t={t}: C' analytic={c_d:?} fd={c_fd:?}"
            );

            // 2. Varying radius shrinks section circle: rho = r sqrt(1 - (r'/|C'|)^2) < r.
            let vc = c_d.length();
            let ratio = r_d / vc;
            assert!(
                ratio.abs() > 0.05,
                "{label} t={t}: expected strong taper, ratio={ratio}"
            );
            let expected_rho = s.effective_r * (1.0 - ratio * ratio).sqrt();
            assert!(
                (s.section_radius - expected_rho).abs() < 1e-12 && s.section_radius < s.effective_r,
                "{label} t={t}: section_radius={} expected={expected_rho} r={}",
                s.section_radius,
                s.effective_r
            );
            assert!((s.section_normal.length() - 1.0).abs() < 1e-12);

            // 3. Both contacts lie on `(X - C) . C' + r r' = 0` and on the section circle.
            for (name, pt) in [("kept", s.kept_point), ("cliff", s.cliff_point)] {
                let env = (pt - s.center).dot(c_d) + s.effective_r * r_d;
                assert!(
                    env.abs() < 1e-11,
                    "{label} t={t} {name}: envelope residual {env:e}"
                );
                let d_sec = pt.distance(s.section_center);
                assert!(
                    (d_sec - s.section_radius).abs() < 1e-11,
                    "{label} t={t} {name}: section radius residual {:e}",
                    d_sec - s.section_radius
                );
            }

            // 4. Every point on `point_at(v)` for v in [0, 1] lies on BOTH the sphere and the
            //    envelope plane to < 1e-11, with exact endpoints and None outside [0, 1].
            assert!(s.point_at(0.0).unwrap().distance(s.kept_point) < 1e-12);
            assert!(s.point_at(1.0).unwrap().distance(s.cliff_point) < 1e-12);
            assert!(s.point_at(-1e-6).is_none());
            assert!(s.point_at(1.0 + 1e-6).is_none());
            assert!(s.point_at(f64::NAN).is_none());
            for k in 0..=10 {
                let v = f64::from(k) / 10.0;
                let x = s.point_at(v).unwrap();
                let sphere_err = (x.distance(s.center) - s.effective_r).abs();
                let env_err = ((x - s.center).dot(c_d) + s.effective_r * r_d).abs();
                assert!(
                    sphere_err < 1e-11 && env_err < 1e-11,
                    "{label} t={t} v={v}: sphere={sphere_err:e} env={env_err:e}"
                );
            }
        }
    };

    // (a) Axis-aligned strongly tapering planar strip: k(t) = 2 + 0.4 t, t in [0, 5].
    let mut taper = straight(0.4, 0.0, 2.0, 0.4);
    taper.span = [0.0, 5.0];
    check_blend("plane_axis_kept0", &taper.held(0), &[0.5, 2.5, 4.5]);
    check_blend("plane_axis_kept1", &taper.held(1), &[0.5, 2.5, 4.5]);

    // (b) Double-turned + translated copy of the same planar taper (frame-invariance check).
    let r1 = Affine::rotation(Point3::new(3.0, -2.0, 5.0), Vec3::new(0.6, 0.8, 0.0), 0.53).unwrap();
    let r2 = Affine::rotation(Point3::new(-1.0, 4.0, 2.0), Vec3::new(0.0, 0.6, 0.8), 0.71).unwrap();
    let xf = r2 * r1;
    let turned_floor = plane(
        xf.apply(Point3::ORIGIN),
        xf.apply_vec(Vec3::X),
        xf.apply_vec(Vec3::Z),
    );
    let wall_top = xf.apply(Point3::new(0.0, 0.0, 2.0));
    let wall_n = xf.apply_vec(Vec3::new(0.0, fmath::cos(0.4), fmath::sin(0.4)));
    let turned_wall = plane(wall_top, xf.apply_vec(Vec3::X), wall_n);
    let turned_case = Case {
        sides: [
            Support::new(turned_floor, Side::Front, line2([0.0, 2.0], [1.0, 0.4])),
            Support::new(turned_wall, Side::Front, line2([0.0, 0.0], [1.0, 0.0])),
        ],
        edge: Curve::Line(Line::new(wall_top, xf.apply_vec(Vec3::X)).unwrap()),
        span: [0.0, 5.0],
    };
    check_blend("plane_turned", &turned_case.held(0), &[0.5, 2.5, 4.5]);

    // (c) Curved Cylinder kept support (`R = 5` about X through `(0, 0, 5)`, `Side::Back` so
    //     inward normal m(theta) = (0, -sin theta, cos theta) varies continuously along the rail).
    let cyl_frame = Frame::new(
        Point3::new(0.0, 0.0, 5.0),
        Vec3::X,
        Vec3::new(0.0, 0.0, -1.0),
    )
    .unwrap();
    let cyl = Arc::new(Surface::Cylinder(
        crate::Cylinder::new(cyl_frame, mm(5.0), Sense::Forward).unwrap(),
    ));
    let edge_pt = Point3::new(0.0, 0.0, 2.0);
    let cyl_case = Case {
        sides: [
            // u = 5 * theta = 1.5 + 0.5 t (theta in [0.3, 0.9] rad), v = t along X
            Support::new(cyl, Side::Back, line2([1.5, 0.0], [0.5, 1.0])),
            Support::new(
                plane(edge_pt, Vec3::X, Vec3::Y),
                Side::Front,
                line2([0.0, 0.0], [1.0, 0.0]),
            ),
        ],
        edge: Curve::Line(Line::new(edge_pt, Vec3::X).unwrap()),
        span: [0.0, 6.0],
    };
    check_blend("cylinder_kept0", &cyl_case.held(0), &[1.0, 3.0, 5.0]);
}

/// When `|r'(t)| >= |C'(t)|` (e.g. a curved support at its focal radius `r = R` with `r' != 0`
/// so `K' + r m' = 0` and `C' = r' m`), no real envelope section circle exists and the station is
/// refused with [`HoldLineError::NoSection`].
#[test]
fn no_section_is_refused_by_name() {
    let cyl = Arc::new(Surface::Cylinder(
        crate::Cylinder::new(Frame::WORLD, mm(5.0), Sense::Forward).unwrap(),
    ));
    // Rail K(t) = (5 cos t, 5 sin t, 0) on R=5 cylinder (u = 5 t, v = 0), inward normal m = (-cos t, -sin t, 0).
    // At t = 0: K(0) = (5, 0, 0), P(0) = (0, 5, 0), r(0) = 5 = R so K'(0) + r m'(0) = 0 identically.
    // Degree-1 NURBS edge with P'(0) = (1000, 1e-3, 0) passes NotSquare (5e-6 <= 1e-5) and EdgeInside,
    // yielding r'(0) = 1e-3 and C'(0) = (-1e-3, 0, 0) so |r'| == |C'| -> NoSection.
    let knots = KnotVector::new(1, vec![0.0, 0.0, 1e-4, 1e-4]).unwrap();
    let edge = Curve::Nurbs(Arc::new(
        NurbsCurve::new(knots, vec![[0.0, 5.0, 0.0], [0.1, 5.0 + 1e-7, 0.0]], None).unwrap(),
    ));
    let top_knots = KnotVector::new(1, vec![0.0, 0.0, 1e-4, 1e-4]).unwrap();
    let other_rail = Curve2::Nurbs(Arc::new(
        NurbsCurve::new(top_knots, vec![[0.0, 5.0], [0.1, 5.0 + 1e-7]], None).unwrap(),
    ));
    let fold_case = Case {
        sides: [
            Support::new(cyl, Side::Back, line2([0.0, 0.0], [5.0, 0.0])),
            Support::new(
                plane(Point3::ORIGIN, Vec3::X, Vec3::Z),
                Side::Front,
                other_rail,
            ),
        ],
        edge,
        span: [0.0, 1e-4],
    };
    let err = fold_case.why();
    assert_eq!(err, HoldLineError::NoSection { t: 0.0 });
    assert_eq!(err.name(), "hold_line_no_section");
    assert_eq!(err.kind(), ErrorKind::Refused);
    assert!(err.to_string().contains("section"));
}

/// On a strongly tapering hold line (`|r'/|C'|| ~ 0.35..0.60`), a NURBS net lofted through the
/// true envelope section circles passes [`BlendNet::from_hold_line`] well within `TOL`, whereas a
/// net lofted through the old constant-radius great circles is rejected with
/// [`HoldLineError::NetOff`].
#[test]
fn characteristic_net_passes_and_great_circle_net_is_rejected_on_taper() {
    let mut taper = straight(0.4, 0.0, 2.0, 0.4);
    taper.span = [0.0, 5.0];
    let b = taper.held(0);

    // 1. Characteristic-circle NURBS net passes cleanly within TOL.
    let char_net = net_of(&b, taper.span, fitted(&b, taper.span, 8, None)).unwrap();
    assert!(char_net.sampled().unwrap() <= TOL);

    // 2. Old great-circle NURBS net (centred at `s.center` with `s.effective_r`) is rejected.
    let n = 8_usize;
    let [a, end] = taper.span;
    let at = |i: usize| {
        if i == n {
            end
        } else {
            a + (end - a) * (i as f64 / n as f64)
        }
    };
    let (mut pts, mut wts) = (Vec::new(), Vec::new());
    for i in 0..=n {
        let s = b.hold_line_station(at(i)).unwrap();
        let [k, p] = [s.kept_point, s.cliff_point].map(|q| q - s.center);
        let half = k + p;
        let apex = half * (2.0 * s.effective_r * s.effective_r / half.dot(half));
        for (d, w) in [
            (k, 1.0),
            (apex, half.length() / (2.0 * s.effective_r)),
            (p, 1.0),
        ] {
            let q = s.center + d;
            pts.push([q.x, q.y, q.z]);
            wts.push(w);
        }
    }
    let mut u_knots = vec![a];
    u_knots.extend((0..=n).map(at));
    u_knots.push(end);
    let great_net = NurbsSurface::new(
        KnotVector::new(1, u_knots).unwrap(),
        KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap(),
        Net::new(n + 1, 3, pts).unwrap(),
        Some(Net::new(n + 1, 3, wts).unwrap()),
    )
    .unwrap();
    let err = net_of(&b, taper.span, great_net).unwrap_err();
    assert!(
        matches!(err, NetError::HoldLine(HoldLineError::NetOff { by, .. }) if by > 0.1),
        "expected great-circle net to be rejected by > 0.1 mm on strong taper, got {err:?}"
    );
}

/// Constant-radius hold lines (`r' == 0`) reduce identically to the great circle:
/// `section_center == center` and `section_radius == effective_r`.
#[test]
fn constant_radius_characteristic_matches_great_circle() {
    for case in [
        straight(0.0, 0.0, 1.5, 0.0),
        straight(0.4, 0.3, 1.5, 0.0),
        curved(8.5, false),
        curved(11.5, false),
    ] {
        let b = case.held(0);
        let t = 0.5 * (case.span[0] + case.span[1]);
        let s = b.hold_line_station(t).unwrap();
        assert!(s.effective_r_deriv.unwrap().abs() < 1e-14, "{s:?}");
        assert!(s.center_deriv.is_some(), "{s:?}");
        assert!(s.section_center.distance(s.center) < 1e-14, "{s:?}");
        assert!((s.section_radius - s.effective_r).abs() < 1e-14, "{s:?}");
        let mid = s.point_at(0.5).unwrap();
        assert!((mid.distance(s.center) - s.effective_r).abs() < 1e-14);
    }
}

/// PR #4848 Review Must-Fix #2: when the turn on the section circle crosses 180 degrees between
/// stations (here from ~170 to ~190 degrees over `t in [0, 1]`, crossing at `t = 0.497` strictly
/// between the 65 grid stations while the ball-centre angle stays near 136 degrees), the shorter
/// arc would jump sides and must be refused with [`HoldLineError::NoArc`]. Staying strictly below
/// 180 degrees over `[0, 0.45]` succeeds cleanly.
#[test]
fn arc_jumping_sides_past_180_is_refused() {
    let inv116 = 1.0 / 1.16_f64;
    let s116 = 1.16_f64.sqrt();
    let u_k = Vec3::new(0.4 / s116, 0.0, -1.0 / s116);
    let eval_homog = |t: f64| -> [f64; 4] {
        let r = 1.0 + 0.4 * t;
        let u = 0.18 * (t - 0.497);
        let w = 1.0 + u * u;
        let o = Vec3::new(t - 0.4 * r * inv116, 0.0, r * inv116);
        let rho = r / s116;
        let wp = o * w + (u_k * (-(1.0 - u * u)) + Vec3::Y * (-2.0 * u)) * rho;
        [wp.x, wp.y, wp.z, w]
    };
    let ts = [0.0, 1.0 / 3.0, 2.0 / 3.0, 1.0];
    let vals = ts.map(eval_homog);
    let bez_weights = [
        [1.0, 0.0, 0.0, 0.0],
        [-5.0 / 6.0, 3.0, -3.0 / 2.0, 1.0 / 3.0],
        [1.0 / 3.0, -3.0 / 2.0, 3.0, -5.0 / 6.0],
        [0.0, 0.0, 0.0, 1.0],
    ];
    let mut pts = Vec::with_capacity(4);
    let mut wts = Vec::with_capacity(4);
    for row in bez_weights {
        let mut h = [0.0_f64; 4];
        for k in 0..4 {
            for j in 0..4 {
                h[j] += row[k] * vals[k][j];
            }
        }
        pts.push([h[0] / h[3], h[1] / h[3], h[2] / h[3]]);
        wts.push(h[3]);
    }
    let u_knots = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let edge = Curve::Nurbs(Arc::new(
        NurbsCurve::new(u_knots.clone(), pts.clone(), Some(wts.clone())).unwrap(),
    ));
    let mut surf_pts = Vec::with_capacity(8);
    let mut surf_wts = Vec::with_capacity(8);
    for (p, &w) in pts.iter().zip(&wts) {
        surf_pts.push(*p);
        surf_wts.push(w);
        surf_pts.push([p[0], p[1], p[2] + 1.0]);
        surf_wts.push(w);
    }
    let across_surf = Arc::new(Surface::Nurbs(Arc::new(
        NurbsSurface::new(
            u_knots,
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            Net::new(4, 2, surf_pts).unwrap(),
            Some(Net::new(4, 2, surf_wts).unwrap()),
        )
        .unwrap(),
    )));
    let make_case = |span: [f64; 2]| Case {
        sides: [
            Support::new(
                plane(Point3::ORIGIN, Vec3::X, Vec3::Z),
                Side::Front,
                line2([0.0, 0.0], [1.0, 0.0]),
            ),
            Support::new(
                Arc::clone(&across_surf),
                Side::Front,
                line2([0.0, 0.0], [1.0, 0.0]),
            ),
        ],
        edge: edge.clone(),
        span,
    };

    // Full span [0, 1] crosses 180 degrees at t = 0.497 -> refused as NoArc!
    let err = make_case([0.0, 1.0]).why();
    assert!(
        matches!(err, HoldLineError::NoArc { t } if (0.48..=0.52).contains(&t)),
        "expected NoArc near 180-deg side flip, got {err:?}"
    );
    // Staying strictly on one side ([0.0, 0.45], turn 170..179 deg) succeeds cleanly.
    let one_side = make_case([0.0, 0.45]).held(0);
    assert!(
        one_side
            .hold_line_station(0.25)
            .unwrap()
            .point_at(0.5)
            .unwrap()
            .y
            > 0.5
    );
}

/// PR #4848 Review Must-Fix #3 + dimensionless cross-product scaling:
/// 1. Slow edge parametrization (`speed = 1e-7`) produces the exact same section circle as
///    unit-speed parametrization (never silently degrades to the great circle).
/// 2. Small-radius constant contact (`r ~ 1e-5`, unscaled cross product `~2e-13 < 1e-12`) stays
///    valid with a unit section normal.
#[test]
fn slow_parameterization_and_small_radius_scale_invariance() {
    let a = 1e-7_f64;
    let top = Point3::new(0.0, 0.0, 2.0);
    let floor = plane(Point3::ORIGIN, Vec3::X, Vec3::Z);
    let wall = plane(
        top,
        Vec3::X,
        Vec3::new(0.0, fmath::cos(0.4), fmath::sin(0.4)),
    );
    let make_edge = |speed: f64, len: f64| {
        let t_end = len / speed;
        let knots = KnotVector::new(1, vec![0.0, 0.0, t_end, t_end]).unwrap();
        let edge = Curve::Nurbs(Arc::new(
            NurbsCurve::new(knots, vec![[0.0, 0.0, 2.0], [len, 0.0, 2.0]], None).unwrap(),
        ));
        let k_rail = Curve2::Nurbs(Arc::new(
            NurbsCurve::new(
                KnotVector::new(1, vec![0.0, 0.0, t_end, t_end]).unwrap(),
                vec![[0.0, 2.0], [len, 2.0 + 0.4 * len]],
                None,
            )
            .unwrap(),
        ));
        let w_rail = Curve2::Nurbs(Arc::new(
            NurbsCurve::new(
                KnotVector::new(1, vec![0.0, 0.0, t_end, t_end]).unwrap(),
                vec![[0.0, 0.0], [len, 0.0]],
                None,
            )
            .unwrap(),
        ));
        Case {
            sides: [
                Support::new(Arc::clone(&floor), Side::Front, k_rail),
                Support::new(Arc::clone(&wall), Side::Front, w_rail),
            ],
            edge,
            span: [0.0, t_end],
        }
    };
    let fast = make_edge(1.0, 5.0).held(0);
    let slow = make_edge(a, 5.0).held(0);
    for x in [0.5, 2.5, 4.5] {
        let sf = fast.hold_line_station(x).unwrap();
        let ss = slow.hold_line_station(x / a).unwrap();
        assert!(sf.section_center.distance(ss.section_center) < 1e-11);
        assert!((sf.section_radius - ss.section_radius).abs() < 1e-11);
        assert!(
            sf.point_at(0.5)
                .unwrap()
                .distance(ss.point_at(0.5).unwrap())
                < 1e-11
        );
    }

    // Small-radius constant-radius repro (unscaled cross product ~2e-13 < 1e-12).
    let tiny_top = Point3::new(0.0, 0.0, 2e-5);
    let tiny_wall = plane(tiny_top, Vec3::X, Vec3::Y);
    let tiny_case = Case {
        sides: [
            Support::new(
                Arc::clone(&floor),
                Side::Front,
                Curve2::Nurbs(Arc::new(
                    NurbsCurve::new(
                        KnotVector::new(1, vec![0.0, 0.0, 10.0, 10.0]).unwrap(),
                        vec![[0.0, 2e-8], [1e-6, 2e-8]],
                        None,
                    )
                    .unwrap(),
                )),
            ),
            Support::new(
                tiny_wall,
                Side::Front,
                Curve2::Nurbs(Arc::new(
                    NurbsCurve::new(
                        KnotVector::new(1, vec![0.0, 0.0, 10.0, 10.0]).unwrap(),
                        vec![[0.0, 0.0], [1e-6, 0.0]],
                        None,
                    )
                    .unwrap(),
                )),
            ),
        ],
        edge: Curve::Nurbs(Arc::new(
            NurbsCurve::new(
                KnotVector::new(1, vec![0.0, 0.0, 10.0, 10.0]).unwrap(),
                vec![[0.0, 0.0, 2e-5], [1e-6, 0.0, 2e-5]],
                None,
            )
            .unwrap(),
        )),
        span: [0.0, 10.0],
    };
    let tiny_held = tiny_case.held(0);
    let st = tiny_held.hold_line_station(5.0).unwrap();
    assert!((st.section_normal.length() - 1.0).abs() < 1e-12);
    assert!(st.point_at(0.5).is_some());
}

/// PR #4848 Review Point 4: a corner in the ball's path (here a two-piece floor contact line with
/// different growth rates meeting at `t = 5.0`) is refused with [`HoldLineError::PathCorner`]
/// under [`HoldSection::Envelope`], while still accepted under legacy [`HoldSection::GreatCircle`].
#[test]
fn path_corner_is_refused_by_name_and_legacy_great_circle_still_reads() {
    let mut corner = straight(0.4, 0.0, 1.0, 0.1);
    let two_piece_rail = Curve2::Nurbs(Arc::new(
        NurbsCurve::new(
            KnotVector::new(1, vec![0.0, 0.0, 5.0, 10.0, 10.0]).unwrap(),
            vec![[0.0, 1.0], [5.0, 1.5], [10.0, 3.0]],
            None,
        )
        .unwrap(),
    ));
    corner.sides[0] = corner.sides[0].with_rail(two_piece_rail);

    let err = corner.why();
    assert_eq!(err, HoldLineError::PathCorner { t: 5.0 });
    assert_eq!(err.name(), "hold_line_path_corner");
    assert_eq!(err.kind(), ErrorKind::Refused);
    assert!(err.to_string().contains("corner"));

    // Legacy GreatCircle (v41-42 compatibility) accepts the same piecewise rail without error
    // and leaves envelope derivatives as None.
    let legacy = corner.line_with(0, HoldSection::GreatCircle).unwrap();
    let held_legacy = attach(corner.blend(0), legacy).unwrap();
    let st = held_legacy.hold_line_station(5.0).unwrap();
    assert_eq!(st.section_center, st.center);
    assert_eq!(st.section_radius, st.effective_r);
    assert!(st.effective_r_deriv.is_none());
    assert!(st.center_deriv.is_none());
}

/// PR #4848 Review Pass-2 Point 1: a ball of radius 1 rolling along x on the floor `z = 0` and
/// then back (`x = sin(pi (t - 0.003))`) while the edge climbs from 60 to 80 degrees never nears
/// 180 degrees. `HoldSection::GreatCircle` must accept it just like `main` (v41/v42 compatibility),
/// and `HoldSection::Envelope` must not misclassify the reversing centre velocity as `NoArc`.
#[test]
fn reversing_ball_great_circle_accepted_and_envelope_not_no_arc() {
    use scx_nurbs::fit::{End, interpolate};

    let n = 64_usize;
    let pi = core::f64::consts::PI;
    let ts: Vec<f64> = (0..=n).map(|i| i as f64 / n as f64).collect();
    let x_at = |t: f64| fmath::sin(pi * (t - 0.003));
    let dx_at = |t: f64| pi * fmath::cos(pi * (t - 0.003));
    let theta_at = |t: f64| (60.0 + 20.0 * t).to_radians();
    let dtheta = 20.0_f64.to_radians();

    let rail_pts: Vec<[f64; 2]> = ts.iter().map(|&t| [x_at(t), 0.0]).collect();
    let rail_curve = interpolate(
        &rail_pts,
        &ts,
        3,
        &End::Tangent {
            d1: [dx_at(0.0), 0.0],
        },
        &End::Tangent {
            d1: [dx_at(1.0), 0.0],
        },
    )
    .unwrap()
    .into_curve()
    .unwrap();

    let edge_pt = |t: f64| {
        let th = theta_at(t);
        [x_at(t), fmath::sin(th), 1.0 - fmath::cos(th)]
    };
    let edge_vel = |t: f64| {
        let th = theta_at(t);
        [dx_at(t), fmath::cos(th) * dtheta, fmath::sin(th) * dtheta]
    };
    let edge_pts: Vec<[f64; 3]> = ts.iter().map(|&t| edge_pt(t)).collect();
    let edge_nurbs = interpolate(
        &edge_pts,
        &ts,
        3,
        &End::Tangent { d1: edge_vel(0.0) },
        &End::Tangent { d1: edge_vel(1.0) },
    )
    .unwrap()
    .into_curve()
    .unwrap();

    // Ruled surface along +Z through the edge curve so across_rail(t) = (t, 0) lies on the edge.
    let e_pts = edge_nurbs.points();
    let mut surf_pts = Vec::with_capacity(e_pts.len() * 2);
    for p in e_pts {
        surf_pts.push(*p);
        surf_pts.push([p[0], p[1], p[2] + 1.0]);
    }
    let across_surf = Arc::new(Surface::Nurbs(Arc::new(
        NurbsSurface::new(
            edge_nurbs.knot_vector().clone(),
            KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
            Net::new(e_pts.len(), 2, surf_pts).unwrap(),
            None,
        )
        .unwrap(),
    )));

    let case = Case {
        sides: [
            Support::new(
                plane(Point3::ORIGIN, Vec3::X, Vec3::Z),
                Side::Front,
                Curve2::Nurbs(Arc::new(rail_curve)),
            ),
            Support::new(across_surf, Side::Front, line2([0.0, 0.0], [1.0, 0.0])),
        ],
        edge: Curve::Nurbs(Arc::new(edge_nurbs)),
        span: [0.0, 1.0],
    };

    // GreatCircle must accept it cleanly (matching `main` / v41-42 saved files).
    let gc_line = case.line_with(0, HoldSection::GreatCircle).unwrap();
    let gc_held = attach(case.blend(0), gc_line).unwrap();
    let st_gc = gc_held.hold_line_station(0.53125).unwrap();
    assert!((st_gc.effective_r - 1.0).abs() < 1e-6);
    assert!(st_gc.effective_r_deriv.is_none());
    assert!(st_gc.center_deriv.is_none());

    // Envelope compares consecutive section normals directly (not against C'/P'), so a reversing
    // path whose arc stays on the same side (60..80 deg) is NOT refused as NoArc.
    let env_res = case.line_with(0, HoldSection::Envelope);
    assert!(
        !matches!(env_res, Err(HoldLineError::NoArc { .. })),
        "reversing 60..80 deg ball must not fail with NoArc, got {env_res:?}"
    );
    let env_held = attach(case.blend(0), env_res.unwrap()).unwrap();
    let st_env = env_held.hold_line_station(0.53125).unwrap();
    assert!((st_env.effective_r - 1.0).abs() < 1e-6);
    assert!(st_env.effective_r_deriv.is_some());
    assert!(st_env.center_deriv.is_some());
}

/// The rim at z = 2 of a slot, two straight legs and the half circle of radius `end` between them
/// as one curve, held by a ball outside it: the floor's contact is 1.5 further out all along.
fn slot(leg: f64, end: f64) -> Case {
    let quarter = core::f64::consts::FRAC_PI_2 * end;
    let [a, b, c, d] = [
        leg,
        leg + quarter,
        leg + 2.0 * quarter,
        2.0 * (leg + quarter),
    ];
    let knots = vec![0.0, 0.0, 0.0, a, a, b, b, c, c, d, d, d];
    let rim = |r: f64| {
        let half = 0.5 * leg;
        [
            [0.0, -r],
            [half, -r],
            [leg, -r],
            [leg + r, -r],
            [leg + r, 0.0],
            [leg + r, r],
            [leg, r],
            [half, r],
            [0.0, r],
        ]
    };
    let w = core::f64::consts::FRAC_1_SQRT_2;
    let weights = || Some(vec![1.0, 1.0, 1.0, w, 1.0, w, 1.0, 1.0, 1.0]);
    let on = || KnotVector::new(2, knots.clone()).unwrap();
    let flat = |r: f64| {
        let c = NurbsCurve::new(on(), rim(r).to_vec(), weights()).unwrap();
        Curve2::Nurbs(Arc::new(c))
    };
    let edge = rim(end).map(|[x, y]| [x, y, 2.0]).to_vec();
    let edge = NurbsCurve::new(on(), edge, weights()).unwrap();
    let at = |z: f64| plane(Point3::new(0.0, 0.0, z), Vec3::X, Vec3::Z);
    Case {
        sides: [
            Support::new(at(0.0), Side::Front, flat(end + 1.5)),
            Support::new(at(2.0), Side::Front, flat(end)),
        ],
        edge: Curve::Nurbs(Arc::new(edge)),
        span: [0.0, d],
    }
}

/// Round the end of a long slot the section turns by more than a right angle from one of the 65
/// stations to the next. The centre's path turns with it, so the arc has not changed sides.
#[test]
fn a_hairpin_between_two_stations_is_held() {
    for (leg, end) in [(10.0, 5.0), (100.0, 2.0), (100.0, 1.0), (200.0, 3.0)] {
        let case = slot(leg, end);
        for section in [HoldSection::Envelope, HoldSection::GreatCircle] {
            let line = case
                .line_with(0, section)
                .unwrap_or_else(|e| panic!("leg {leg}, end {end}, {section:?}: {e}"));
            assert!((line.min_effective_r.mm() - 1.5625).abs() < 1e-12);
            attach(case.blend(0), line).unwrap();
        }
    }
}

/// An edge that climbs by 37 degrees over a ball of radius `1 + grow t`, whose centre moves along
/// the floor by `slow t`.
fn climbing(slow: f64, grow: f64) -> Case {
    climbing_sized(1.0, slow, grow)
}

/// [`climbing`] with the ball, the edge and the centre's way `size` times as large.
fn climbing_sized(size: f64, slow: f64, grow: f64) -> Case {
    climbing_at(size, slow, grow, Point3::ORIGIN, LEVEL)
}

/// The axes of the whole part as it is drawn, and turned so that each goes into every coordinate.
const LEVEL: [Vec3; 3] = [Vec3::X, Vec3::Y, Vec3::Z];
const TURNED: [Vec3; 3] = [
    Vec3::new(2.0 / 3.0, 2.0 / 3.0, 1.0 / 3.0),
    Vec3::new(-2.0 / 3.0, 1.0 / 3.0, 2.0 / 3.0),
    Vec3::new(1.0 / 3.0, -2.0 / 3.0, 2.0 / 3.0),
];

/// [`climbing_sized`] with its origin at `at` and its axes along `axes`.
fn climbing_at(size: f64, slow: f64, grow: f64, at: Point3, axes: [Vec3; 3]) -> Case {
    // with `u = 1 + t` and `r = 1 + grow t`: x = slow t, y = 2 r u / (1 + u^2),
    // z = 2 r u^2 / (1 + u^2), as sums of powers of t over the weight 1 + u^2
    let powers = [
        [0.0, 2.0 * slow, 2.0 * slow, slow],
        [2.0, 2.0 + 2.0 * grow, 2.0 * grow, 0.0],
        [2.0, 4.0 + 2.0 * grow, 2.0 + 4.0 * grow, 2.0 * grow],
        [2.0, 2.0, 1.0, 0.0],
    ];
    let rail = spline2(
        1,
        vec![0.0, 0.0, 1.0, 1.0],
        vec![[0.0, 0.0], [size * slow, 0.0]],
    );
    over_powers(size, &powers.map(|p| p.to_vec()), rail, at, axes)
}

/// An edge `[x, y, z] / w` over 0 to 1, each given by its powers of the parameter, with the floor's
/// contact on `rail`; `size` times as large, the rail as it is. The part's origin is at `at`, its axes
/// are `axes`.
fn over_powers(
    size: f64,
    powers: &[Vec<f64>; 4],
    rail: Curve2,
    at: Point3,
    axes: [Vec3; 3],
) -> Case {
    let n = powers[3].len() - 1;
    let choose = |n: usize, k: usize| (0..k).fold(1.0, |c, i| c * (n - i) as f64 / (i + 1) as f64);
    let bernstein = powers.each_ref().map(|p| {
        (0..=n)
            .map(|i| {
                (0..=i)
                    .map(|k| p[k] * choose(i, k) / choose(n, k))
                    .sum::<f64>()
            })
            .collect::<Vec<_>>()
    });
    let weights = &bernstein[3];
    let points: Vec<[f64; 3]> = (0..=n)
        .map(|i| {
            let [x, y, z] = [0, 1, 2].map(|k| size * bernstein[k][i] / weights[i]);
            (at + (axes[0] * x + axes[1] * y + axes[2] * z)).to_array()
        })
        .collect();
    let knots = || KnotVector::new(n, [vec![0.0; n + 1], vec![1.0; n + 1]].concat()).unwrap();
    let wall = points
        .iter()
        .flat_map(|&p| [p, (Point3::from_array(p) + axes[0]).to_array()])
        .collect();
    let wall = NurbsSurface::new(
        knots(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        Net::new(n + 1, 2, wall).unwrap(),
        Some(Net::new(n + 1, 2, weights.iter().flat_map(|&w| [w, w]).collect()).unwrap()),
    )
    .unwrap();
    let edge = NurbsCurve::new(knots(), points, Some(weights.clone())).unwrap();
    Case {
        sides: [
            Support::new(plane(at, axes[0], axes[2]), Side::Front, rail),
            Support::new(
                Arc::new(Surface::Nurbs(Arc::new(wall))),
                Side::Front,
                line2([0.0, 0.0], [1.0, 0.0]),
            ),
        ],
        edge: Curve::Nurbs(Arc::new(edge)),
        span: [0.0, 1.0],
    }
}

fn spline2(degree: usize, knots: Vec<f64>, points: Vec<[f64; 2]>) -> Curve2 {
    let knots = KnotVector::new(degree, knots).unwrap();
    Curve2::Nurbs(Arc::new(NurbsCurve::new(knots, points, None).unwrap()))
}

/// The edge is no more than 1e-5 mm off square, yet where the centre hardly moves the section's
/// plane would miss it by far more: by 0.16 mm in the first row, by 0.43 mm at the start of the
/// second. Refused, however slow the centre is. The great arc ends on the edge.
#[test]
fn a_section_that_misses_the_edge_is_refused() {
    for (size, slow, grow) in [
        (1.0, 1e-5, 1e-6),
        (1.0, 0.25e-6, 0.12e-6),
        (1.0, 0.8e-6, 0.4e-6),
        (1.0, 0.25e-8, 0.12e-8),
        (1.0, 1e-10, 0.5e-10),
        // 0.13 mm off, and 500 m where the ball has a radius of 4 km
        (1.0, 3e-12, 4e-13),
        (4e6, 3e-12, 4e-13),
        (1.0, 4.2e-12, 4e-13),
        (4e6, 4.2e-12, 4e-13),
        // the radius stays, and the contact drifts by next to nothing: not at rest, and its own
        // section cannot be told from rounding
        (1.0, 1e-14, 0.0),
    ] {
        let case = climbing_sized(size, slow, grow);
        let got = case.line_with(0, HoldSection::Envelope);
        assert!(
            matches!(got, Err(HoldLineError::NoSection { .. })),
            "{size} {slow} {grow}: {got:?}"
        );
        let great = case.line_with(0, HoldSection::GreatCircle).unwrap();
        let held = attach(case.blend(0), great).unwrap();
        let s = held.hold_line_station(1.0).unwrap();
        assert!(s.point_at(1.0).unwrap().distance(s.cliff_point) < 1e-12 * size);
    }
}

/// A large coordinate hides no motion, across it, along it or in a part that is turned as a whole:
/// with the great arc the section's plane would miss the edge by 0.15 mm in the unshifted rows.
#[test]
fn a_shift_or_a_turn_of_the_part_hides_no_motion() {
    for slow in [3e-12, 3e-11] {
        for b in [0.0, 1e3, 1e4] {
            for to in [Vec3::Y, Vec3::X, Vec3::Z, Vec3::new(1.0, -1.0, 1.0)] {
                for axes in [LEVEL, TURNED] {
                    let at = Point3::ORIGIN + to * b;
                    let case = climbing_at(1.0, slow, slow * 0.4 / 3.0, at, axes);
                    let got = case.line_with(0, HoldSection::Envelope);
                    assert!(
                        matches!(got, Err(HoldLineError::NoSection { .. })),
                        "{slow} {at:?} {axes:?}: {got:?}"
                    );
                    case.line_with(0, HoldSection::GreatCircle).unwrap();
                }
            }
        }
    }
}

/// A ball that stands still has no characteristic plane: its section is the great arc, whether its
/// contact stands still too or runs round it in a seat of its own radius, away from the origin.
#[test]
fn a_ball_that_stands_still_has_the_great_arc() {
    // a seat of radius `r` about `at`, its axes along `axes`
    let seated = |r: f64, at: Point3, [x, _, z]: [Vec3; 3]| {
        let seat = Surface::Sphere(
            crate::Sphere::new(Frame::new(at, z, x).unwrap(), mm(r), Sense::Forward).unwrap(),
        );
        let top = at + z * (0.6 * r);
        let rim = Circle::new(Frame::new(top, z, x).unwrap(), mm(0.8 * r), Sense::Forward);
        Case {
            sides: [
                Support::new(Arc::new(seat), Side::Back, line2([0.0, 0.35], [0.15, 0.0])),
                Support::new(
                    plane(top, x, z),
                    Side::Front,
                    circle2(Vec2::new(1.0, 0.0), 0.8 * r),
                ),
            ],
            edge: Curve::Circle(rim.unwrap()),
            span: [0.0, 1.5],
        }
    };
    let far = |b: f64| Point3::new(b, -b, b);
    let all = [
        climbing(0.0, 0.0),
        climbing_at(1.0, 0.0, 0.0, far(1e3), LEVEL),
        climbing_at(1.0, 0.0, 0.0, Point3::ORIGIN, TURNED),
        climbing_at(1.0, 0.0, 0.0, far(1e3), TURNED),
        seated(2.0, Point3::ORIGIN, LEVEL),
        seated(2.0, Point3::ORIGIN, TURNED),
        seated(2.0, Point3::new(300.0, -400.0, 500.0), LEVEL),
        seated(2.0, Point3::new(300.0, -400.0, 500.0), TURNED),
        seated(0.001, far(300.0), LEVEL),
        seated(0.02, far(1e4), LEVEL),
        seated(2.0, far(1e6), LEVEL),
    ];
    for (i, case) in all.into_iter().enumerate() {
        let [new, old] = [HoldSection::Envelope, HoldSection::GreatCircle].map(|s| {
            let line = case.line_with(0, s);
            attach(
                case.blend(0),
                line.unwrap_or_else(|e| panic!("{i} {s:?}: {e:?}")),
            )
            .unwrap()
        });
        for part in [0.0, 0.3, 1.0] {
            let t = part * case.span[1];
            let [a, b] = [&new, &old].map(|h| h.hold_line_station(t).unwrap());
            assert!(a.section_center == a.center && a.section_radius == a.effective_r);
            let [a, b] = [a, b].map(|s| s.point_at(0.5).unwrap());
            assert!(a.distance(b) < 1e-12);
        }
    }

    // to show it, the stations are read once more: each is paid, and the stop asked
    let case = climbing(0.0, 0.0);
    let blend = case.blend(0);
    let read = |budget: &mut Budget, stop: &Stop| {
        blend.least_hold_radius(0, &case.edge, case.span, budget, stop)
    };
    let mut exact = Budget::new(130);
    assert!(read(&mut exact, &Stop::new()).is_ok() && exact.used() == 130);
    for grant in [129, 65, 1] {
        let got = read(&mut Budget::new(grant), &Stop::new());
        assert!(matches!(got, Err(HoldLineError::Exhausted(_))), "{got:?}");
    }
}

/// A ball that starts from rest, `x = t^2`, does not stand still: its centre has no direction at the
/// start, so no section is known there. The great arc is.
#[test]
fn a_ball_at_rest_for_an_instant_has_no_section_there() {
    let rail = spline2(
        2,
        vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
        vec![[0.0, 0.0], [0.0, 0.0], [1.0, 0.0]],
    );
    let powers = [
        vec![0.0, 0.0, 2.0, 2.0, 1.0],
        vec![2.0, 2.0, 0.0, 0.0, 0.0],
        vec![2.0, 4.0, 2.0, 0.0, 0.0],
        vec![2.0, 2.0, 1.0, 0.0, 0.0],
    ];
    let case = over_powers(1.0, &powers, rail, Point3::ORIGIN, LEVEL);
    assert_eq!(case.why(), HoldLineError::NoSection { t: 0.0 });
    case.line_with(0, HoldSection::GreatCircle).unwrap();
    // from a little later on it rolls
    let later = Case {
        span: [0.125, 1.0],
        ..case
    };
    later.held(0);
}

/// Knots of a curve of degree 5 in three pieces, its run `long`, that meet once differentiable.
fn quick_knots(long: f64, [a, b]: [f64; 2]) -> Vec<f64> {
    let mut knots = vec![0.0; 6];
    knots.extend([a; 5]);
    knots.extend([b; 5]);
    knots.extend([long; 6]);
    knots
}

/// The controls of such a curve: the first coordinate the parameter, the second `side` at the ends
/// and, on the middle piece, `side` with its two middle controls at `turn`.
fn quick(long: f64, [a, b]: [f64; 2], side: f64, turn: f64) -> Vec<[f64; 2]> {
    let mut out = vec![[0.0, side]];
    for (from, to) in [(0.0, a), (a, b), (b, long)] {
        out.extend((1..=5).map(|i| {
            let y = if from == a && (i == 2 || i == 3) {
                turn
            } else {
                side
            };
            [from + (to - from) * f64::from(i) / 5.0, y]
        }));
    }
    out
}

/// The edge at z = 2 over the curve `flat`, on the level plane there.
fn level_edge(knots: &[f64], flat: &[[f64; 2]]) -> (Curve, Support) {
    let up = flat.iter().map(|&[x, y]| [x, y, 2.0]).collect();
    let on = KnotVector::new(5, knots.to_vec()).unwrap();
    let top = plane(Point3::new(0.0, 0.0, 2.0), Vec3::X, Vec3::Z);
    (
        Curve::Nurbs(Arc::new(NurbsCurve::new(on, up, None).unwrap())),
        Support::new(top, Side::Front, spline2(5, knots.to_vec(), flat.to_vec())),
    )
}

/// The arc changes sides and back within a span of the edge that lies between the first two of the
/// 65 stations. It is seen on the edge's own span, and each of those stations is paid for. The
/// great arc is asked at the 65 alone, as in the versions that saved it.
#[test]
fn a_quick_change_of_side_on_a_span_of_the_edge_is_refused() {
    let at = [0.004, 0.012];
    let knots = quick_knots(1.0, at);
    let case = |turn: f64| {
        let (edge, across) = level_edge(&knots, &quick(1.0, at, 4e-6, turn));
        let floor = plane(Point3::ORIGIN, Vec3::X, Vec3::Z);
        Case {
            sides: [
                Support::new(floor, Side::Front, line2([0.0, 0.0], [1.0, 0.0])),
                across,
            ],
            edge,
            span: [0.0, 1.0],
        }
    };
    let turns = case(-12e-6);
    assert!(
        matches!(turns.why(), HoldLineError::NoArc { t } if t > at[0] && t < at[1]),
        "{:?}",
        turns.why()
    );
    turns.line_with(0, HoldSection::GreatCircle).unwrap();

    // without the turn: three pieces of the first part, four stations on each in place of one
    let stays = case(4e-6);
    let paid = |section, grant: u64| {
        let (mut budget, stop) = (Budget::new(grant), Stop::new());
        let (edge, span) = (&stays.edge, stays.span);
        let blend = stays.blend(0);
        let got = blend.least_hold_radius_for(0, edge, span, section, &mut budget, &stop);
        (got, budget.used())
    };
    let (got, used) = paid(HoldSection::Envelope, 76);
    assert!(got.is_ok() && used == 76, "{got:?} {used}");
    let (got, _) = paid(HoldSection::Envelope, 75);
    assert!(matches!(got, Err(HoldLineError::Exhausted(_))));
    let (got, used) = paid(HoldSection::GreatCircle, 65);
    assert!(got.is_ok() && used == 65);
}

/// A net of one span over an edge that swerves within a short span of its own: the samples of the
/// net's span alone all lie where the edge is straight. The ball touches the edge at its own top,
/// so it stays square to it however the edge swerves in the level plane.
#[test]
fn a_net_that_misses_a_swerve_of_the_edge_is_refused() {
    let (at, tilt) = ([0.04, 0.12], 0.3);
    let (sin, cos) = (fmath::sin(tilt), fmath::cos(tilt));
    let knots = quick_knots(10.0, at);
    let case = |by: f64| {
        let flat = quick(10.0, at, 0.0, by);
        let (edge, across) = level_edge(&knots, &flat);
        // the ball under the edge's point, tangent to the floor: both linear in y
        let rail = flat.iter().map(|&[x, y]| {
            let r = (2.0 * cos - sin * y) / (1.0 + cos);
            [x, cos * y + sin * (2.0 - r)]
        });
        let floor = plane(Point3::ORIGIN, Vec3::X, Vec3::new(0.0, -sin, cos));
        Case {
            sides: [
                Support::new(
                    floor,
                    Side::Front,
                    spline2(5, knots.clone(), rail.collect()),
                ),
                across,
            ],
            edge,
            span: [0.0, 10.0],
        }
    };
    let run = [0.0, 10.0];
    let straight = case(0.0).held(0);
    net_of(&straight, run, fitted(&straight, run, 1, None)).unwrap();
    // either way: the radius grows on one side and shrinks on the other, and the least one read
    // is that of the swerve
    for by in [-0.05, 0.05] {
        let held = case(by).held(0);
        let got = net_of(&held, run, fitted(&held, run, 1, None));
        assert!(
            matches!(got, Err(NetError::HoldLine(HoldLineError::NetOff { at: [t, _], by }))
                if t > at[0] && t < at[1] && by > 1e-3),
            "{got:?}"
        );
    }
}
