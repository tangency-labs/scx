// Written for solidcorex. Apache-2.0.
//! The blend net's truths (row BL3): the bound is at least the sampled distance on every
//! span; a cylinder round's net is within its bound of the cylinder (and a rim round's of
//! its torus); an edit certifies only the spans it touches; a Gⁿ section is certified by
//! the feet's series (row `BL3b`), and unproven by name where it has none.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use std::sync::Arc;

use scx_curve::{Circle, Circle2, Curve, Curve2, Line, Line2};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::{Frame, Frame2, Sense};
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};

use super::super::{
    Blend, Fullness, KnotLine, Law, LawRound, Measure, Section, Side, Size, SmoothOrder, Support,
};
use super::{
    BlendNet, NetError, NetFit, NetJoint, NetParts, PartsCause, SpanClaim, SpanProof, Undecided,
};
use crate::{Cylinder, Plane, Surface};

const ABOVE: [Approach; 2] = [Approach::Above, Approach::Above];

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn frame(origin: Point3, z: Vec3) -> Frame {
    let hint = if z.x.abs() > 0.9 {
        Vec3::new(0.0, 1.0, 0.0)
    } else {
        Vec3::new(1.0, 0.0, 0.0)
    };
    Frame::new(origin, z, hint).unwrap()
}

fn plane(o: Point3, z: Vec3) -> Surface {
    Surface::Plane(Plane::new(frame(o, z)))
}

fn edge_rail() -> Curve2 {
    Curve2::Line(Line2::new(Point2::new(0.0, 0.0), Vec2::new(1.0, 0.0)).unwrap())
}

/// The round of the edge between `z = 0` and `y = 0` with the spine `spine`: its surface is
/// the cylinder of radius `r` about the line `(x, r, r)`.
fn square(r: f64, section: Section, spine: Curve) -> Blend {
    let o = Point3::ORIGIN;
    Blend::new(
        [
            Support::new(
                Arc::new(plane(o, Vec3::new(0.0, 0.0, 1.0))),
                Side::Front,
                edge_rail(),
            ),
            Support::new(
                Arc::new(plane(o, Vec3::new(0.0, 1.0, 0.0))),
                Side::Front,
                edge_rail(),
            ),
        ],
        spine,
        Size::Constant(mm(r)),
        section,
    )
    .unwrap()
}

fn x_line(r: f64) -> Curve {
    Curve::Line(Line::new(Point3::new(0.0, r, r), Vec3::new(1.0, 0.0, 0.0)).unwrap())
}

/// A circle spine in the plane `z = r` through `(0, r, r)` at the angle `pi / 2`: the
/// stations' planes turn, so the feet's series are not linear in `t`.
fn bent(r: f64) -> Curve {
    let c = Point3::new(0.0, -10.0, r);
    Curve::Circle(
        Circle::new(
            frame(c, Vec3::new(0.0, 0.0, 1.0)),
            mm(10.0 + r),
            Sense::Forward,
        )
        .unwrap(),
    )
}

/// The round on a bore's rim: the plane `z = 10`, the bore of radius 5 about `(15, 15)`,
/// rounded by 0.3 on the circle spine its centre runs on; its surface is the torus about
/// the bore's axis of major radius 5.3 and minor 0.3, centred at height 9.7.
fn rim() -> Blend {
    let z = Vec3::new(0.0, 0.0, 1.0);
    let axis = Point3::new(15.0, 15.0, 0.0);
    let bore = Surface::Cylinder(Cylinder::new(frame(axis, z), mm(5.0), Sense::Reversed).unwrap());
    let top = plane(Point3::new(15.0, 15.0, 10.0), z);
    let spine = Curve::Circle(
        Circle::new(
            frame(Point3::new(15.0, 15.0, 9.7), z),
            mm(5.3),
            Sense::Forward,
        )
        .unwrap(),
    );
    Blend::new(
        [
            Support::new(
                Arc::new(top),
                // the ball sits below the top, in the stock
                Side::Back,
                Curve2::Circle(Circle2::new(Frame2::WORLD, mm(5.0), Sense::Forward).unwrap()),
            ),
            Support::new(
                Arc::new(bore),
                Side::Back,
                // the reversed bore's height runs down its axis, and its u is arc length
                // round the bore (radius 5), not the angle
                Curve2::Line(Line2::new(Point2::new(0.0, -9.7), Vec2::new(5.0, 0.0)).unwrap()),
            ),
        ],
        spine,
        Size::Constant(mm(0.3)),
        Section::Circle,
    )
    .unwrap()
}

fn run(a: f64, b: f64) -> Extent1d {
    Extent1d::new(a, b).unwrap()
}

/// `b` with the section `section`.
fn with_section(b: &Blend, section: Section) -> Blend {
    Blend::new(b.supports().clone(), b.spine().clone(), b.size(), section).unwrap()
}

fn net(b: &Blend, along: Extent1d, tol: f64) -> BlendNet {
    b.to_nurbs(
        along,
        tol,
        NetFit::Exact,
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
}

/// The net's points over a grid of each span, with the span's bound.
fn grid(n: &BlendNet, each: usize) -> Vec<(Point3, f64)> {
    let mut out = Vec::new();
    for s in n.spans() {
        let SpanProof::Certified { bound } = s.proof() else {
            panic!("unproven span {s:?}");
        };
        let (a, b) = (s.along().min(), s.along().max());
        for i in 0..=each {
            let t = a + (b - a) * i as f64 / each as f64;
            for j in 0..=each {
                let tau = j as f64 / each as f64;
                let [x, y, z] = n.net().point([t, tau], ABOVE).unwrap();
                out.push((Point3::new(x, y, z), bound));
            }
        }
    }
    out
}

/// Truth row: a cylinder round's net is within its bound of the cylinder, on a straight
/// spine and on a turning one, for an arc and for a chord-free wide section.
#[test]
fn a_cylinder_rounds_net_is_within_bound_of_the_cylinder() {
    for r in [0.5, 2.0] {
        for (spine, along) in [(x_line(r), run(-1.0, 3.0)), (bent(r), run(1.3, 1.8))] {
            let n = net(&square(r, Section::Circle, spine), along, 1e-6);
            assert!(n.bound().is_some_and(|b| b <= 1e-6), "{:?}", n.spans());
            for (p, bound) in grid(&n, 6) {
                let off = Vec2::new(p.y - r, p.z - r).length();
                let gap = (off - r).abs();
                assert!(gap <= bound + 1e-12, "{gap} > {bound} at {p:?}");
                // on the quarter between the feet
                assert!(p.y <= r + 1e-9 && p.z <= r + 1e-9, "{p:?}");
            }
        }
    }
}

/// The rim round's net (circle spine, a plane and a cylinder) is within its bound of the
/// torus over the whole turn, through `t = 0` and each quarter, where a foot crosses an axis
/// of the top's frame and the feet's Krawczyk test closes only by widening what pokes out
/// (80, "`BL3c` as built").
#[test]
fn a_rims_net_is_within_bound_of_its_torus() {
    let n = net(&rim(), run(0.0, core::f64::consts::TAU), 1e-6);
    assert!(n.bound().is_some_and(|b| b <= 1e-6), "{:?}", n.spans());
    for (p, bound) in grid(&n, 5) {
        let rho = Vec2::new(p.x - 15.0, p.y - 15.0).length();
        let gap = (Vec2::new(rho - 5.3, p.z - 9.7).length() - 0.3).abs();
        assert!(gap <= bound + 1e-12, "{gap} > {bound}");
    }
}

/// Truth row: the bound is at least the sampled distance on every span.
#[test]
fn the_bound_is_at_least_the_sampled_distance() {
    let cases = [
        (square(1.0, Section::Circle, bent(1.0)), run(1.2, 1.9)),
        (square(1.0, Section::Chord, bent(1.0)), run(1.2, 1.9)),
        // the rim's round is its revolution net (ruled 12-06): its chord's is the Hermite net
        (
            with_section(&rim(), Section::Chord),
            run(0.0, core::f64::consts::FRAC_PI_2),
        ),
    ];
    for (b, along) in cases {
        let n = net(&b, along, 1e-5);
        let mut memo = super::SectionMemo::new();
        for s in n.spans() {
            let SpanProof::Certified { bound } = s.proof() else {
                panic!("unproven {s:?}");
            };
            let [lo, hi] = [s.along().min(), s.along().max()]
                .map(|t| super::knot(&b, n.layout, t, &mut memo, super::How::Certified).unwrap());
            let seen = super::sampled(&b, n.layout, &lo, &hi, &mut memo);
            assert!(seen <= bound, "{seen} > {bound}");
        }
    }
}

/// A cubic spine in the plane `z = 1` along `x`, with a knot of multiplicity `m` at `t = 1`
/// where the derivative of order `4 - m` is the first to jump: at 3 the two pieces share only
/// their point and tangent line, one twice as fast as the other.
fn knotted(m: usize) -> Curve {
    let points: &[[f64; 2]] = match m {
        1 => &[[-2.0, 1.1], [-1.2, 1.3], [0.0, 1.1], [1.2, 1.2], [2.0, 1.3]],
        2 => &[
            [-2.0, 1.1],
            [-1.4, 1.3],
            [-0.6, 1.2],
            [0.3, 1.05],
            [1.2, 1.2],
            [2.0, 1.3],
        ],
        _ => &[
            [-2.0, 1.1],
            [-1.4, 1.3],
            [-0.6, 1.2],
            [0.0, 1.1],
            [0.3, 1.05],
            [1.2, 1.2],
            [2.0, 1.3],
        ],
    };
    let mut k = vec![0.0; 4];
    k.resize(4 + m, 1.0);
    k.resize(8 + m, 2.0);
    let points = points.iter().map(|&[x, y]| [x, y, 1.0]).collect();
    let kv = KnotVector::new(3, k).unwrap();
    Curve::Nurbs(Arc::new(NurbsCurve::new(kv, points, None).unwrap()))
}

/// Truth row (`PF790`): across a knot of the spine where a derivative jumps, of any
/// multiplicity, each span's bound is at least the sampled distance. Each span reads the
/// spine's piece it lies on: with the piece above read for both, the span below stores the
/// other piece's slope and is compared with that same slope, so its bound is false.
#[test]
fn a_bound_holds_on_both_sides_of_a_spines_knot() {
    for (section, tol) in [
        (Section::Circle, 1e-5),
        (Section::Chord, 1e-5),
        (g(SmoothOrder::G2), 1e-4),
    ] {
        for m in 1..=3 {
            let b = square(1.0, section, knotted(m));
            let n = net(&b, run(0.0, 2.0), tol);
            let mut memo = super::SectionMemo::new();
            for s in n.spans() {
                let SpanProof::Certified { bound } = s.proof() else {
                    panic!("unproven {s:?} at multiplicity {m}");
                };
                let [lo, hi] = [s.along().min(), s.along().max()].map(|t| {
                    super::knot(&b, n.layout, t, &mut memo, super::How::Certified).unwrap()
                });
                let seen = super::sampled(&b, n.layout, &lo, &hi, &mut memo);
                assert!(seen <= bound, "{seen} > {bound} at {m} on {:?}", s.along());
            }
        }
    }
}

/// Truth row (`PF790`): the net's normals on the two sides of a spine's knot are one: the
/// sections turn with the spine's tangent line, which does not jump, and only how fast they
/// are run along does.
#[test]
fn the_normals_agree_on_both_sides_of_a_spines_knot() {
    for m in 1..=3 {
        let b = square(1.0, Section::Circle, knotted(m));
        let n = net(&b, run(0.0, 2.0), 1e-5);
        let at = |tau: f64, side: Approach| {
            let j = n
                .net()
                .jet::<1>([1.0, tau], [side, Approach::Above])
                .unwrap();
            let v = |p: [f64; 3]| Vec3::new(p[0], p[1], p[2]);
            let (du, dv) = (v(j.get(1, 0).unwrap()), v(j.get(0, 1).unwrap()));
            (du, du.cross(dv) * (1.0 / du.cross(dv).length()))
        };
        let mut jump = 0.0_f64;
        for i in 0..=8 {
            let tau = f64::from(i) / 8.0;
            let ((da, na), (db, nb)) = (at(tau, Approach::Below), at(tau, Approach::Above));
            assert!(
                na.cross(nb).length() < 1e-12 && na.dot(nb) > 0.0,
                "{na:?} {nb:?}"
            );
            jump = jump.max((da - db).length());
        }
        // the parameter's speed does jump where the spine's second derivative can: the
        // feet's rate reads how fast the station's plane turns
        assert_eq!(jump > 1e-3, m >= 2, "{jump} at multiplicity {m}");
    }
}

/// A wall that is a parabola along `x` on each side of its knot line `x = 1/2`, bent up
/// before it and down after it.
fn bent_wall() -> NurbsSurface<3> {
    let points = [(0.0, 0.02), (0.25, 0.0), (0.75, 0.0), (1.0, -0.05)]
        .into_iter()
        .flat_map(|(x, z)| [-1.0, 2.0].map(|y| [x, y, z]))
        .collect();
    let ku = KnotVector::new(2, vec![0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0]).unwrap();
    let kv = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    NurbsSurface::new(ku, kv, Net::new(4, 2, points).unwrap(), None).unwrap()
}

/// Row PF2589: a rail that crosses a support's knot line and crosses it back (a foot that
/// dips into a cluster of knots and out again) puts the run on the far side between the two
/// joints and on the near side again past the second. Each region's support is cut to the
/// side the nearest joint on the line names; the farther joint used to cut the last region to
/// the middle's side first, after which the near side's cut found the support wholly on the
/// other side and the net was refused.
#[test]
fn a_line_crossed_and_crossed_back_cuts_each_region_to_its_own_side() {
    let f = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let b = Blend::new(
        [
            Support::new(
                Arc::new(Surface::Nurbs(Arc::new(bent_wall()))),
                Side::Front,
                edge_rail(),
            ),
            Support::new(
                Arc::new(Surface::Plane(Plane::new(f))),
                Side::Front,
                edge_rail(),
            ),
        ],
        Curve::Line(Line::new(Point3::new(0.0, 0.1, 0.1), Vec3::new(1.0, 0.0, 0.0)).unwrap()),
        Size::Constant(mm(0.1)),
        Section::Circle,
    )
    .unwrap();
    let line = KnotLine {
        support: 0,
        axis: ParamAxis::U,
        knot: 0.5,
    };
    let i = |a: f64, b: f64| scx_num::interval::Ivl { lo: a, hi: b };
    // down across the line at 0.3 (the stations before it above the line), back up at 0.7
    let down = NetJoint::new(0.3, line, false, i(0.29, 0.31), [i(0.0, 1.0); 4]).unwrap();
    let up = NetJoint::new(0.7, line, true, i(0.69, 0.71), [i(0.0, 1.0); 4]).unwrap();
    let at = super::JointsAt::of(run(0.0, 1.0), &[down, up])
        .unwrap()
        .unwrap();
    let regions = at.regions(&b, run(0.0, 1.0)).unwrap();
    let domains: Vec<[f64; 2]> = regions
        .iter()
        .map(|(r, _)| {
            let Surface::Nurbs(n) = r.supports()[0].surface() else {
                panic!("{r:?}");
            };
            let d = n.knot_vector(ParamAxis::U).domain();
            [d.min(), d.max()]
        })
        .collect();
    assert_eq!(domains, [[0.5, 1.0], [0.0, 0.5], [0.5, 1.0]]);
}

/// Truth row (`PF790`): across a knot line of a support where only its second derivatives
/// jump, the spans on both sides are certified and each one's bound is at least the stored
/// net's distance from the blend. The wall is a parabola along `x` on each side of `x = 1/2`,
/// bent up before it and down after it, and the ball's foot crosses the line.
#[test]
fn a_bound_holds_on_both_sides_of_a_supports_knot_line() {
    const R: f64 = 0.1;
    let wall = bent_wall();
    let f = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let spine = Line::new(Point3::new(0.0, R, R), Vec3::new(1.0, 0.0, 0.0)).unwrap();
    for (section, tol) in [(Section::Circle, 1e-7), (Section::Chord, 1e-7)] {
        let b = Blend::new(
            [
                Support::new(
                    Arc::new(Surface::Nurbs(Arc::new(wall.clone()))),
                    Side::Front,
                    edge_rail(),
                ),
                Support::new(
                    Arc::new(Surface::Plane(Plane::new(f))),
                    Side::Front,
                    edge_rail(),
                ),
            ],
            Curve::Line(spine),
            Size::Constant(mm(R)),
            section,
        )
        .unwrap();
        let line = KnotLine {
            support: 0,
            axis: ParamAxis::U,
            knot: 0.5,
        };
        let seed = [Point2::new(0.5, (R + 1.0) / 3.0), Point2::new(0.5, -R)];
        let j = b.rail_joint(line, 0.5, seed, 1.0).unwrap();
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let n = b
            .to_nurbs_across(
                run(0.2, 0.8),
                &[j.net],
                &[],
                tol,
                NetFit::Exact,
                &mut budget,
                &stop,
            )
            .unwrap();
        let mut memo = super::SectionMemo::new();
        let mut sides = [0; 2];
        for s in n.spans() {
            let SpanProof::Certified { bound } = s.proof() else {
                panic!("unproven {s:?}");
            };
            let (lo, hi) = (s.along().min(), s.along().max());
            sides[usize::from(lo >= j.t)] += 1;
            for i in 1..16 {
                let t = lo + (hi - lo) * f64::from(i) / 16.0;
                let st = super::station::solve(&b, t).unwrap();
                let exact = super::section_controls(&b, n.layout, &st, &mut memo).unwrap();
                for k in 0..=8 {
                    let tau = f64::from(k) / 8.0;
                    let p = super::eval_layout(n.layout, &exact, tau).unwrap();
                    let [x, y, z] = n.net().point([t, tau], [Approach::Above; 2]).unwrap();
                    let seen = (p - Vec3::new(x, y, z)).length();
                    assert!(seen <= bound, "{seen} > {bound} at {t} {tau}");
                }
            }
        }
        assert!(sides.iter().all(|&k| k > 0), "{sides:?}");
    }
}

/// Truth row: a Gⁿ net's bound is at least the sampled distance on every span, on a
/// straight spine, a turning one and a bore's rim.
#[test]
fn a_smooth_bound_is_at_least_the_sampled_distance() {
    let cases = [
        (
            square(1.0, g(SmoothOrder::G2), x_line(1.0)),
            run(0.0, 2.0),
            1e-7,
        ),
        (
            square(1.0, g(SmoothOrder::G3), bent(1.0)),
            run(0.2, 0.5),
            1e-4,
        ),
    ];
    for (b, along, tol) in cases {
        let n = net(&b, along, tol);
        let mut memo = super::SectionMemo::new();
        for s in n.spans() {
            let SpanProof::Certified { bound } = s.proof() else {
                panic!("unproven {s:?}");
            };
            let [lo, hi] = [s.along().min(), s.along().max()]
                .map(|t| super::knot(&b, n.layout, t, &mut memo, super::How::Certified).unwrap());
            let seen = super::sampled(&b, n.layout, &lo, &hi, &mut memo);
            assert!(seen <= bound, "{seen} > {bound}");
        }
    }
}

/// A conic section's net is certified too.
#[test]
fn a_conic_net_is_certified() {
    let rho = super::super::Rho::new(0.6).unwrap();
    let n = net(
        &square(1.0, Section::Conic(rho), bent(1.0)),
        run(1.3, 1.8),
        1e-6,
    );
    assert!(n.bound().is_some_and(|b| b <= 1e-6), "{:?}", n.spans());
}

/// Truth row: an edit certifies only the spans it touches, keeping the rest to the bit.
#[test]
fn an_edit_recertifies_only_the_touched_spans() {
    let b = square(1.0, Section::Circle, bent(1.0));
    let n = net(&b, run(1.2, 1.8), 1e-7);
    let spans = n.spans().len();
    let wider = n
        .edited(run(1.2, 1.9), &mut Budget::unlimited(), &Stop::new())
        .unwrap();
    let fresh = net(&b, run(1.8, 1.9), 1e-7);
    assert_eq!(wider.spans().len(), spans + fresh.spans().len());
    assert_eq!(&wider.spans()[..spans], n.spans());
    assert!(wider.bound().is_some_and(|x| x <= 1e-7));
    // cutting inside one span recertifies just its kept part
    let cut = n.spans()[0].along();
    let mid = 0.5 * (cut.min() + cut.max());
    let shorter = n
        .edited(run(mid, 1.8), &mut Budget::unlimited(), &Stop::new())
        .unwrap();
    assert!((spans..=spans + 1).contains(&shorter.spans().len()));
    assert_eq!(
        &shorter.spans()[shorter.spans().len() - (spans - 1)..],
        &n.spans()[1..]
    );
}

/// A section with no series is unproven, by name, with a small sampled distance (a Gⁿ round
/// of a fullness the series does not solve for); a spent budget names the budget.
#[test]
fn undecided_spans_are_named() {
    let section = Section::Smooth {
        order: SmoothOrder::G2,
        fullness: Fullness::MiddleRadius(mm(2.0)),
    };
    let n = net(&square(1.0, section, x_line(1.0)), run(0.0, 1.0), 1e-4);
    assert_eq!(n.undecided(), Some(Undecided::NoSeries));
    assert!(n.bound().is_none());
    for s in n.spans() {
        let SpanProof::Unproven { sampled, why } = s.proof() else {
            panic!("{s:?}");
        };
        assert_eq!(why, Undecided::NoSeries);
        assert!(sampled <= 1e-4, "{sampled}");
    }
    let b = square(1.0, Section::Circle, bent(1.0));
    let n = b
        .to_nurbs(
            run(1.2, 1.9),
            1e-9,
            NetFit::Exact,
            &mut Budget::new(1),
            &Stop::new(),
        )
        .unwrap();
    assert_eq!(n.undecided(), Some(Undecided::Budget));
    let stop = Stop::new();
    stop.set();
    assert_eq!(
        b.to_nurbs(
            run(1.2, 1.9),
            1e-6,
            NetFit::Exact,
            &mut Budget::unlimited(),
            &stop
        ),
        Err(NetError::Stopped)
    );
    assert_eq!(
        b.to_nurbs(
            run(1.0, 1.0),
            1e-6,
            NetFit::Exact,
            &mut Budget::unlimited(),
            &Stop::new()
        ),
        Err(NetError::Refused)
    );
}

/// A net's run is its end knots: a run they differ from by the last place is refused by
/// name, either end, and a zero's sign is the knot's.
#[test]
fn a_run_off_the_nets_end_knots_is_refused() {
    let b = square(1.0, Section::Circle, x_line(1.0));
    let n = b
        .to_nurbs(
            run(0.0, 1.0),
            1e-6,
            NetFit::Exact,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
    let done: Vec<_> = n.laid().collect();
    let made = |lo: f64, hi: f64, done: &[_]| {
        super::build(
            &n.blend,
            run(lo, hi),
            n.tolerance,
            n.fit,
            n.layout,
            done,
            Vec::new(),
            n.how,
        )
    };
    assert_eq!(made(0.0, 1.0, &done).unwrap(), n);
    let off = -1.743_152_798_421_049_5e-32;
    assert_eq!(
        made(off, 1.0, &done),
        Err(NetError::Ends {
            run: off,
            knot: 0.0
        })
    );
    assert_eq!(
        made(0.0, 1.0_f64.next_down(), &done),
        Err(NetError::Ends {
            run: 1.0_f64.next_down(),
            knot: 1.0
        })
    );
    let signed = made(-0.0, 1.0, &done).unwrap();
    assert_eq!(signed.along().min().to_bits(), 0.0_f64.to_bits());
}

fn g(order: SmoothOrder) -> Section {
    Section::Smooth {
        order,
        fullness: Fullness::EqualArea,
    }
}

/// A Gⁿ round between two planes on a straight spine is certified, in one span (its control
/// points do not move along the spine, so the Hermite interpolant is exact), and its bound is
/// at least the sampled distance (truth row).
#[test]
fn a_smooth_round_on_a_straight_spine_is_certified() {
    for order in [SmoothOrder::G2, SmoothOrder::G3, SmoothOrder::G4] {
        let b = square(1.0, g(order), x_line(1.0));
        let n = net(&b, run(0.0, 3.0), 1e-7);
        assert_eq!(n.undecided(), None, "{order:?}");
        let bound = n.bound().unwrap();
        assert!(bound <= 1e-7, "{order:?}: {bound}");
        assert_eq!(n.spans().len(), 1, "{order:?}");
    }
}

/// A Gⁿ round on a turning spine (the planes meet at a right angle along an edge the spine
/// leaves) is certified, with the bound over the sampled distance on every span.
#[test]
fn a_smooth_round_on_a_turning_spine_is_certified() {
    let b = square(1.0, g(SmoothOrder::G2), bent(1.0));
    // the planes' edge is a line, but this spine turns away from it: the stations' planes
    // turn, and the section changes along the run
    let n = net(&b, run(0.2, 0.7), 1e-4);
    assert_eq!(n.undecided(), None);
    let bound = n.bound().unwrap();
    assert!(bound <= 1e-4, "{bound}");
    for s in n.spans() {
        let SpanProof::Certified { bound } = s.proof() else {
            panic!("{s:?}");
        };
        assert!(bound.is_finite() && bound >= 0.0);
    }
}

/// A Gⁿ round between a plane and a cylinder (the bore's rim, a turning spine on a curved
/// support) is certified over the whole turn's span it is run on.
#[test]
fn a_smooth_rim_is_certified() {
    let mut b = rim();
    b = Blend::new(
        b.supports().clone(),
        b.spine().clone(),
        b.size(),
        g(SmoothOrder::G2),
    )
    .unwrap();
    let n = net(&b, run(0.3, 0.8), 1e-3);
    assert_eq!(n.undecided(), None);
    assert!(n.bound().unwrap() <= 1e-3);
}

// ---- fit modes (row BL26) ------------------------------------------------------------------

fn fitted(b: &Blend, along: Extent1d, tol: f64, fit: NetFit) -> BlendNet {
    b.to_nurbs(along, tol, fit, &mut Budget::unlimited(), &Stop::new())
        .unwrap()
}

/// Every span's certificate is within its fit's allowance, and every sampled point of the net
/// is within its span's certificate of the cylinder the blend defines (the definition's
/// closed form), so the net is within the stated bound of the definition.
fn within_stated_bound(n: &BlendNet, r: f64, tol: f64, fit: NetFit) -> f64 {
    let mut most = 0.0_f64;
    for s in n.spans() {
        let SpanProof::Certified { bound } = s.proof() else {
            panic!("unproven {s:?}");
        };
        let allow = fit.allowance(tol, n.along(), s.along().min(), s.along().max());
        assert!(bound <= allow, "{bound} > allowance {allow}");
    }
    for (p, bound) in grid(n, 6) {
        let gap = (Vec2::new(p.y - r, p.z - r).length() - r).abs();
        assert!(gap <= bound + 1e-12, "{gap} > {bound} at {p:?}");
        most = most.max(gap);
    }
    most
}

/// Truth row: exact reproduces the definition to rounding (a straight spine's net is the
/// cylinder itself), and is what `to_nurbs` built before the fit argument.
#[test]
fn exact_reproduces_the_definition_to_rounding() {
    let n = fitted(
        &square(1.0, Section::Circle, x_line(1.0)),
        run(-1.0, 3.0),
        1e-9,
        NetFit::Exact,
    );
    assert_eq!(n.fit(), NetFit::Exact);
    assert!(n.bound().is_some_and(|b| b <= 1e-12), "{:?}", n.bound());
    let most = within_stated_bound(&n, 1.0, 1e-9, NetFit::Exact);
    assert!(most <= 1e-12, "{most}");
}

/// Truth row: reduce and taper stay within their stated bound of the definition (certified
/// span by span, and sampled against the cylinder), with fewer spans than exact.
#[test]
fn reduce_and_taper_stay_within_their_stated_bound() {
    let (r, tol, loose) = (1.0, 1e-9, 1e-4);
    let b = square(r, Section::Circle, bent(r));
    let along = run(0.8, 1.9);
    let exact = fitted(&b, along, tol, NetFit::Exact);
    let reduce = fitted(&b, along, tol, NetFit::Reduce { bound: loose });
    let taper = fitted(&b, along, tol, NetFit::Taper { bound: loose });
    for (n, fit) in [
        (&exact, NetFit::Exact),
        (&reduce, NetFit::Reduce { bound: loose }),
        (&taper, NetFit::Taper { bound: loose }),
    ] {
        assert_eq!(n.fit(), fit);
        let most = within_stated_bound(n, r, tol, fit);
        assert!(most <= loose, "{most}");
    }
    let (e, rd, tp) = (
        exact.spans().len(),
        reduce.spans().len(),
        taper.spans().len(),
    );
    assert!(rd < e, "reduce {rd} spans, exact {e}");
    assert!(
        tp < e && rd <= tp,
        "taper {tp} spans, reduce {rd}, exact {e}"
    );
    // taper is tight at the ends of the run: its end spans are within the tolerance
    let first = taper.spans().first().unwrap().proof();
    let last = taper.spans().last().unwrap().proof();
    for p in [first, last] {
        assert!(
            matches!(p, SpanProof::Certified { bound } if bound <= tol),
            "{p:?}"
        );
    }
}

/// A bound below the tolerance, or not finite, is refused.
#[test]
fn a_fit_bound_below_the_tolerance_is_refused() {
    let b = square(1.0, Section::Circle, bent(1.0));
    for bound in [1e-9, f64::NAN, f64::INFINITY] {
        for fit in [NetFit::Reduce { bound }, NetFit::Taper { bound }] {
            assert_eq!(
                b.to_nurbs(
                    run(1.2, 1.9),
                    1e-6,
                    fit,
                    &mut Budget::unlimited(),
                    &Stop::new()
                ),
                Err(NetError::Refused),
                "{fit:?}"
            );
        }
    }
}

/// Truth row (62 F16): a Gⁿ face asked with reduce or taper answers by name, with the order
/// and the fit; asked exact it builds.
#[test]
fn a_smooth_face_with_reduce_or_taper_answers_by_name() {
    for order in [SmoothOrder::G2, SmoothOrder::G3, SmoothOrder::G4] {
        let b = square(1.0, g(order), x_line(1.0));
        for fit in [
            NetFit::Reduce { bound: 1e-3 },
            NetFit::Taper { bound: 1e-3 },
        ] {
            let err = b
                .to_nurbs(
                    run(0.0, 2.0),
                    1e-7,
                    fit,
                    &mut Budget::unlimited(),
                    &Stop::new(),
                )
                .unwrap_err();
            assert_eq!(err, NetError::ContactNeedsExact { fit, order });
            assert_eq!(err.name(), "blend_net_contact_needs_exact");
            assert_eq!(err.kind(), scx_num::error::ErrorKind::Refused);
        }
        assert_eq!(
            fitted(&b, run(0.0, 2.0), 1e-7, NetFit::Exact).undecided(),
            None
        );
    }
}

/// A tapered net's edit keeps only the spans still within the moved allowance; every span of
/// the edited net is within it, and the net is the same as a fresh one over the run for the
/// spans it recertified.
#[test]
fn a_tapered_edit_holds_the_moved_allowance() {
    let (r, tol, loose) = (1.0, 1e-9, 1e-4);
    let fit = NetFit::Taper { bound: loose };
    let b = square(r, Section::Circle, bent(r));
    let n = fitted(&b, run(1.0, 1.5), tol, fit);
    let wider = n
        .edited(run(1.0, 1.9), &mut Budget::unlimited(), &Stop::new())
        .unwrap();
    assert_eq!(wider.fit(), fit);
    within_stated_bound(&wider, r, tol, fit);
    assert!(wider.spans().iter().any(|s| !n.spans().contains(s)));
}

/// A blend's face is exactly its net (research 74 §89): as a procedural surface it takes
/// the net's box, normal box and gaps, the same answers as the net read as a NURBS
/// surface, where it had no gap or normal and a box widened by the net's gap to the
/// rolling-ball surface (none where that gap is unproven). The round's foot line on `z = 0` is on the net within the
/// net's bound.
#[test]
fn a_blend_face_answers_as_its_net() {
    use crate::gap::{Aim, curve_surface_gap};
    use crate::procedural::{BlendSurface, Procedural};
    use scx_num::extent2d::Extent2d;
    let n = net(
        &square(1.0, Section::Circle, x_line(1.0)),
        run(-1.0, 3.0),
        1e-6,
    );
    let bound = n.bound().unwrap();
    let d = n.net().domain();
    let (lo, hi) = (d.min(), d.max());
    let uv = Extent2d::from_bounds(lo.x, lo.y, lo.x + 0.3 * (hi.x - lo.x), hi.y).unwrap();
    let nurbs = Surface::Nurbs(Arc::new(n.net().clone()));
    let face = Surface::Procedural(Arc::new(Procedural::new(BlendSurface::from(n)).unwrap()));
    let want = nurbs.normal_over(uv).unwrap();
    assert_eq!(face.normal_over(uv), Some(want));
    // The face's box is the net's, rounded outward (no bound added).
    let (got, net_box) = (face.box_over(uv).unwrap(), nurbs.box_over(uv).unwrap());
    for k in scx_num::vector3d::Axis::ALL {
        let (g0, g1) = (got.min_at(k), got.max_at(k));
        let (n0, n1) = (net_box.min_at(k), net_box.max_at(k));
        assert!(g0 <= n0 && n1 <= g1, "{got:?} against {net_box:?}");
        assert!(
            n0 - g0 <= 1e-12 && g1 - n1 <= 1e-12,
            "{got:?} against {net_box:?}"
        );
    }
    let foot =
        Curve::Line(Line::new(Point3::new(0.0, 1.0, 0.0), Vec3::new(1.0, 0.0, 0.0)).unwrap());
    let over = run(0.0, 2.0);
    let gap = |s: &Surface| {
        curve_surface_gap(
            &foot,
            &over,
            s,
            Aim::Width(1e-7),
            &mut Budget::new(1_000_000),
            &Stop::new(),
        )
    };
    let got = gap(&face).unwrap();
    assert_eq!(Ok(got), gap(&nurbs));
    assert!(got.upper() <= bound + 1e-7, "{got:?} against {bound:e}");
}

/// Row SD249: a blend face's hulls, Bézier patches and distance floor are its net's, with no
/// pad, whatever the net's bound to the rolling-ball surface (research 74 §89): the face is its
/// net. A net unproven over a span (here every span: a Gⁿ section with no series, bound
/// none, as the elbow rounds' vanishing ends are) left them all `None` before, its infinite
/// bound padding every control point.
#[test]
fn a_blend_faces_hulls_and_floor_are_its_nets_unproven_or_not() {
    use crate::procedural::{BlendSurface, Procedural};
    use scx_num::extent2d::Extent2d;
    let section = Section::Smooth {
        order: SmoothOrder::G2,
        fullness: Fullness::MiddleRadius(mm(2.0)),
    };
    let unproven = net(&square(1.0, section, x_line(1.0)), run(0.0, 1.0), 1e-4);
    assert!(unproven.bound().is_none());
    let proven = net(
        &square(1.0, Section::Circle, x_line(1.0)),
        run(-1.0, 3.0),
        1e-6,
    );
    assert!(proven.bound().unwrap() > 0.0);
    for n in [unproven, proven] {
        let d = n.net().domain();
        let nurbs = Surface::Nurbs(Arc::new(n.net().clone()));
        let p = Procedural::new(BlendSurface::from(n)).unwrap();
        assert_eq!(p.net_pad(), 0.0);
        let face = Surface::Procedural(Arc::new(p));
        let (lo, hi) = (d.min(), d.max());
        let uv = Extent2d::from_bounds(lo.x, lo.y, 0.5 * (lo.x + hi.x), hi.y).unwrap();
        let boxes = |h: &crate::hull::Hulls| {
            (0..)
                .map_while(|k| h.get(k))
                .map(|c| c.bbox().unwrap())
                .collect::<Vec<_>>()
        };
        let over = boxes(&nurbs.hulls_over(&uv).unwrap());
        assert!(!over.is_empty());
        assert_eq!(boxes(&face.hulls_over(&uv).unwrap()), over);
        assert_eq!(
            boxes(&face.hulls().unwrap()),
            boxes(&nurbs.hulls().unwrap())
        );
        assert_eq!(
            face.bezier_patches().unwrap().len(),
            nurbs.bezier_patches().unwrap().len()
        );
        // A point 5 above the face: the floor proves it at least 4 away, as the net's does.
        let far = Point3::new(1.0, 1.0, 5.0);
        let floor = face.distance_floor(far, Some(&uv), 4.0).unwrap();
        assert_eq!(Some(floor), nurbs.distance_floor(far, Some(&uv), 4.0));
        assert!(floor >= 4.0, "{floor}");
    }
}

// ---- a stored net (row PF729) ----------------------------------------------------------------

/// What a record stores of `n`.
fn parts(n: &BlendNet) -> NetParts {
    NetParts {
        blend: n.blend().clone(),
        tolerance: n.tolerance(),
        fit: n.fit(),
        joints: n.joints().to_vec(),
        claims: n.spans().iter().map(|s| s.proof().into()).collect(),
        net: n.hermite().clone(),
        revolved: n.revolved_run(),
        reserve: n.reserve(),
    }
}

/// `n` as it reads back from a record.
pub(in crate::blend) fn stored(n: &BlendNet) -> Result<BlendNet, NetError> {
    BlendNet::from_parts(parts(n))
}

/// `n` as it reads back from a record that gives it `joints`.
pub(in crate::blend) fn stored_with(
    n: &BlendNet,
    joints: Vec<NetJoint>,
) -> Result<BlendNet, NetError> {
    BlendNet::from_parts(NetParts { joints, ..parts(n) })
}

/// Every way a net comes to be reads back as that net, what it was decided by included, so an
/// edit of the one read is the edit of the one written.
#[test]
fn a_stored_net_reads_back_the_same() {
    let (b, stop) = (square(1.0, Section::Circle, bent(1.0)), Stop::new());
    let along = run(1.2, 1.8);
    let all = Budget::unlimited;
    let exact = net(&b, along, 1e-7);
    let sampled = b
        .to_nurbs_sampled(along, &[], &[], 1e-7, NetFit::Exact, &mut all(), &stop)
        .unwrap();
    assert_ne!(exact.spans().len(), sampled.spans().len());
    let spent = b
        .to_nurbs(along, 1e-9, NetFit::Exact, &mut Budget::new(0), &stop)
        .unwrap();
    let smooth = net(&square(1.0, g(SmoothOrder::G3), bent(1.0)), along, 1e-6);
    for n in [
        &exact,
        &sampled,
        &spent,
        &smooth,
        &fitted(&b, along, 1e-7, NetFit::Reduce { bound: 1e-3 }),
        &fitted(&b, along, 1e-7, NetFit::Taper { bound: 1e-3 }),
        &net(&rim(), run(0.0, 1.2), 1e-6),
        &exact.edited(run(1.2, 1.9), &mut all(), &stop).unwrap(),
    ] {
        let back = stored(n).unwrap();
        assert_eq!(&back, n);
        assert_eq!(format!("{back:?}"), format!("{n:?}"));
    }
}

/// A net that is not one a build gives is refused, each fault by its name.
#[test]
fn a_net_that_is_not_a_blends_is_refused() {
    let b = square(1.0, Section::Circle, bent(1.0));
    let n = net(&b, run(1.2, 1.8), 1e-7);
    let refused = |change: &dyn Fn(&mut NetParts)| {
        let mut p = parts(&n);
        change(&mut p);
        BlendNet::from_parts(p).unwrap_err()
    };
    let is = |cause, change: &dyn Fn(&mut NetParts)| {
        assert_eq!(refused(change), NetError::Parts(cause));
    };
    let [inner, next] = [1, 2].map(|i| n.spans()[i].along().min());
    is(PartsCause::ProofCount, &|p| {
        p.claims.pop();
    });
    for claim in [
        SpanClaim::Closing {
            gap: -1.0,
            sampled: 0.0,
        },
        // sampled among certified
        SpanClaim::Unproven {
            sampled: 0.0,
            why: Undecided::Sampled,
        },
    ] {
        is(PartsCause::Proof, &|p| p.claims[1] = claim);
    }
    // the section's other way, and another section's form
    is(PartsCause::Spans, &|p| p.net = p.net.swapped());
    is(PartsCause::Section, &|p| {
        p.blend = square(1.0, g(SmoothOrder::G2), bent(1.0));
    });
    is(PartsCause::Section, &|p| {
        p.blend = square(1.0, Section::Chord, bent(1.0));
    });
    let joint = |t: f64, w: f64| {
        let line = KnotLine {
            support: 0,
            axis: ParamAxis::U,
            knot: 0.5,
        };
        let i = |a: f64, b: f64| scx_num::interval::Ivl { lo: a, hi: b };
        NetJoint::new(t, line, true, i(t - w, t + w), [i(0.0, 1.0); 4]).unwrap()
    };
    // well formed, but the blend crosses no knot line there
    assert!(matches!(
        refused(&|p| p.joints = vec![joint(inner, 1e-9), joint(next, 1e-9)]),
        NetError::NotProved { .. }
    ));
    for joints in [
        vec![joint(0.5 * (inner + next), 1e-9)],
        vec![joint(next, 1e-9), joint(inner, 1e-9)],
        vec![joint(inner, 1.0)],
        vec![joint(inner, 1e-9), joint(inner, 1e-9)],
    ] {
        is(PartsCause::Joint, &|p| p.joints.clone_from(&joints));
    }
    assert_eq!(refused(&|p| p.tolerance = 0.0), NetError::Refused);
    let low = NetFit::Reduce { bound: 1e-9 };
    assert_eq!(refused(&|p| p.fit = low), NetError::Refused);
}

/// A span is certified on reading by its own proof, never by the record's word: one with a
/// control point moved, and a sampled net called certified, are refused or proved, and a
/// bound given is that proof's.
#[test]
fn a_claim_of_a_certificate_is_proved() {
    let b = square(1.0, Section::Circle, bent(1.0));
    let along = run(1.2, 1.8);
    let n = net(&b, along, 1e-7);
    let spans = n.spans().len();
    let cols = n.net().points().rows().next().unwrap().len();
    for row in 0..=3 * spans {
        let mut p = parts(&n);
        let mut pts = n.net().points().clone().into_points();
        pts[row * cols + 1][2] += 1e-4;
        let w = n.net().weights().unwrap().clone();
        let net = |pts| Net::new(3 * spans + 1, cols, pts).unwrap();
        let [ku, kv] = [ParamAxis::U, ParamAxis::V].map(|a| n.net().knot_vector(a).clone());
        p.net = NurbsSurface::new(ku, kv, net(pts), Some(w)).unwrap();
        // called unproven, the same net is taken as what it says
        let mut q = p.clone();
        q.claims.fill(SpanClaim::Unproven {
            sampled: 1e-4,
            why: Undecided::Sampled,
        });
        assert_eq!(BlendNet::from_parts(q).unwrap().bound(), None);
        match BlendNet::from_parts(p) {
            Err(NetError::NotProved { t: [a, b], bound }) => {
                assert!(bound > 1e-7, "{row}: {bound:e}");
                let k = n.spans().iter().position(|s| s.along().min() == a).unwrap();
                assert_eq!(n.spans()[k].along().max(), b);
                assert!((3 * k..=3 * k + 3).contains(&row), "{row} in span {k}");
            }
            r => panic!("{row}: {r:?}"),
        }
    }
    // a net of the sampled fit, coarser than its tolerance proves
    let coarse = b
        .to_nurbs_sampled(
            along,
            &[],
            &[],
            1e-7,
            NetFit::Exact,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
    let mut p = parts(&coarse);
    p.claims.fill(SpanClaim::Certified);
    assert!(matches!(
        BlendNet::from_parts(p),
        Err(NetError::NotProved { .. })
    ));
}

/// A net across a spine's knot reads back the same, and one whose span below the knot holds
/// the slope of the piece above, as nets were built before row `PF790`, is refused: that
/// span's proof reads the spine's piece it lies on.
#[test]
fn a_stored_span_is_proved_on_its_side_of_a_spines_knot() {
    let tol = 1e-5;
    let b = square(1.0, Section::Circle, knotted(3));
    let n = net(&b, run(0.0, 2.0), tol);
    assert_eq!(stored(&n).as_ref(), Ok(&n));
    let i = n
        .spans()
        .iter()
        .position(|s| s.along().max() == 1.0)
        .unwrap();
    let a = n.spans()[i].along().min();
    let mut memo = super::SectionMemo::new();
    let k = super::knot(&b, n.layout, 1.0, &mut memo, super::How::Certified).unwrap();
    let step = (1.0 - a) / 3.0;
    let (mut pts, mut ws) = (Vec::new(), Vec::new());
    for (j, s) in n.laid().enumerate() {
        let mut rows = s.rows;
        if j == i {
            for ((p, q), d) in rows[2].iter_mut().zip(&k.q).zip(&k.after.dq) {
                *p = core::array::from_fn(|c| q[c] - step * d[c]);
            }
        }
        let keep = if j + 1 == n.spans().len() { 4 } else { 3 };
        for &[x, y, z, w] in rows.iter().take(keep).flatten() {
            pts.push([x / w, y / w, z / w]);
            ws.push(w);
        }
    }
    let cols = k.q.len();
    let rows = pts.len() / cols;
    let [ku, kv] = [ParamAxis::U, ParamAxis::V].map(|x| n.net().knot_vector(x).clone());
    let mut p = parts(&n);
    p.net = NurbsSurface::new(
        ku,
        kv,
        Net::new(rows, cols, pts).unwrap(),
        Some(Net::new(rows, cols, ws).unwrap()),
    )
    .unwrap();
    match BlendNet::from_parts(p) {
        Err(NetError::NotProved { t, bound }) => {
            assert_eq!(t, [a, 1.0]);
            assert!(bound > tol, "{bound:e}");
        }
        r => panic!("{r:?}"),
    }
}

/// However many maps moved a face, its net is the blend's mapped once by the placement they
/// make: the face a record of the definition, the net and the placement reads back as.
#[test]
fn a_face_moved_again_is_the_face_placed_once() {
    use crate::procedural::BlendSurface;
    let n = net(
        &square(1.0, Section::Circle, bent(1.0)),
        run(1.2, 1.8),
        1e-7,
    );
    let (s, c) = fmath::sin_cos(0.01);
    let turn = Affine::from_axes(
        Vec3::new(c, s, 0.0),
        Vec3::new(-s, c, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Point3::new(0.1, -0.2, 0.3),
    );
    let mut f = BlendSurface::from(n.clone());
    for i in 0..100 {
        f = f.transformed(&turn).unwrap();
        if i == 50 {
            f = f.reversed(ParamAxis::U);
        }
    }
    let once = BlendSurface::placed(n.clone(), f.place(), f.flip()).unwrap();
    assert_eq!(once, f);
    // one map's norm (Frobenius', sqrt 3 for a turn) and rounding, not a hundred's
    let most = 1.7321 * n.bound().unwrap() + 1e-12;
    assert!(f.bound() <= most, "{:e} over {most:e}", f.bound());
}

// ---- placement (row MR1z) --------------------------------------------------------------------

/// [`rim`] moved by `d`: the plane, the bore and the spine's circle carried along, the rails
/// in the supports' own parameters unchanged.
fn rim_at(d: Vec3, section: Section) -> Blend {
    let z = Vec3::new(0.0, 0.0, 1.0);
    let axis = Point3::new(15.0, 15.0, 0.0) + d;
    let bore = Surface::Cylinder(Cylinder::new(frame(axis, z), mm(5.0), Sense::Reversed).unwrap());
    let top = plane(Point3::new(15.0, 15.0, 10.0) + d, z);
    let spine = Curve::Circle(
        Circle::new(
            frame(Point3::new(15.0, 15.0, 9.7) + d, z),
            mm(5.3),
            Sense::Forward,
        )
        .unwrap(),
    );
    Blend::new(
        [
            Support::new(
                Arc::new(top),
                Side::Back,
                Curve2::Circle(Circle2::new(Frame2::WORLD, mm(5.0), Sense::Forward).unwrap()),
            ),
            Support::new(
                Arc::new(bore),
                Side::Back,
                Curve2::Line(Line2::new(Point2::new(0.0, -9.7), Vec2::new(5.0, 0.0)).unwrap()),
            ),
        ],
        spine,
        Size::Constant(mm(0.3)),
        section,
    )
    .unwrap()
}

/// Truth row (MR1z): a net's certificate does not depend on where the blend stands. The
/// rim's round, an arc and a G2 section, is certified a million out as it is in place, within
/// the same tolerance: each knot's exact control points are enclosed about its own station's
/// centre, so no weight's enclosure is multiplied by the distance from the origin.
#[test]
fn a_far_nets_certificate_is_its_certificate_in_place() {
    let far = Vec3::new(1.0e6, -1.0e6, 1.0e6);
    let cases = [(Section::Circle, 1e-6), (g(SmoothOrder::G2), 1e-5)];
    for (section, tol) in cases {
        let mut spans = Vec::new();
        for d in [Vec3::new(0.0, 0.0, 0.0), far] {
            let n = net(&rim_at(d, section), run(0.3, 0.8), tol);
            assert_eq!(n.undecided(), None, "{section:?} at {d:?}: {:?}", n.spans());
            assert!(n.bound().is_some_and(|b| b <= tol), "{section:?} at {d:?}");
            let o = Vec2::new(15.0 + d.x, 15.0 + d.y);
            // the arc's net lies on the torus; the G2 section is not a circle
            let on_torus = if matches!(section, Section::Circle) {
                grid(&n, 4)
            } else {
                Vec::new()
            };
            for (p, bound) in on_torus {
                let rho = Vec2::new(p.x - o.x, p.y - o.y).length();
                let gap = (Vec2::new(rho - 5.3, p.z - d.z - 9.7).length() - 0.3).abs();
                // the point's own rounding at its distance, and the bound
                assert!(gap <= bound + 1e-9, "{gap} > {bound} at {p:?}");
            }
            spans.push(n.spans().len());
        }
        eprintln!("MR1Z spans {section:?}: {spans:?}");
    }
}

/// A span with a knot of the spine inside it is not proved, at any allowance: the certificate
/// takes the sections as smooth there, and a net read back may hold such a span where one
/// being built never does (row `PF791`).
#[test]
fn a_span_over_a_spines_knot_is_not_proved() {
    let b = square(1.0, Section::Circle, knotted(3));
    let layout = b.layout();
    let mut memo = super::SectionMemo::new();
    let mut span = |t0: f64, t1: f64| {
        let [p, q] =
            [t0, t1].map(|t| super::knot(&b, layout, t, &mut memo, super::How::Certified).unwrap());
        let rows = super::coefs(&p, &q);
        super::certify(&b, layout, &p, &q, &rows, 1.0, &mut memo)
    };
    // the knot is at 1
    assert!(matches!(span(0.9, 1.0), super::Cert::Within(_)));
    assert!(matches!(span(1.0, 1.1), super::Cert::Within(_)));
    assert!(matches!(
        span(0.95, 1.05),
        super::Cert::Failed(Undecided::Break)
    ));
}

/// The round at the foot of a post, whose normal planes each hold two balls, one either side
/// of the post: rails that lead a station to the far one past `t = 0.5` give a run with two
/// branches, and no span is proved from a section of one to a section of the other (row
/// `PF791`). The round itself is in the revolution class, whose net is the revolution decided
/// from the definition (ruled 12-06), so the branches are shown on its chord's Hermite net.
#[test]
fn a_span_between_two_branches_is_not_proved() {
    let z = Vec3::new(0.0, 0.0, 1.0);
    let post = Cylinder::new(frame(Point3::ORIGIN, z), mm(10.0), Sense::Forward).unwrap();
    let ring = Circle::new(
        frame(Point3::new(0.0, 0.0, 1.0), z),
        mm(11.0),
        Sense::Forward,
    )
    .unwrap();
    // each rail's point in the spine's plane at the angle `t`, or across the post from it
    let rail = |at: fn(f64) -> [f64; 2], jump: f64| {
        let pi = core::f64::consts::PI;
        let kv = KnotVector::new(1, vec![0.0, 0.0, 0.5, 0.5 + 1e-9, 1.0, 1.0]).unwrap();
        let points = vec![at(0.0), at(0.5), at(0.5 + jump * pi), at(1.0 + jump * pi)];
        Curve2::Nurbs(Arc::new(NurbsCurve::new(kv, points, None).unwrap()))
    };
    let blend = |jump: f64| {
        Blend::new(
            [
                Support::new(
                    Arc::new(plane(Point3::ORIGIN, z)),
                    Side::Front,
                    rail(|a| [11.0 * fmath::cos(a), 11.0 * fmath::sin(a)], jump),
                ),
                Support::new(
                    Arc::new(Surface::Cylinder(post)),
                    Side::Front,
                    rail(|a| [10.0 * a, 1.0], jump),
                ),
            ],
            Curve::Circle(ring),
            Size::Constant(mm(1.0)),
            Section::Circle,
        )
        .unwrap()
    };
    let one = net(&blend(0.0), run(0.4, 0.61), 1e-4);
    assert!(one.bound().is_some(), "{:?}", one.spans());
    // the round's net is its revolution, whatever its rails' seeds
    assert!(blend(1.0).revolves(run(0.4, 0.61)));
    assert!(matches!(one.leader(), super::Leader::Arcs(_)));
    let two = with_section(&blend(1.0), Section::Chord);
    let x = |t: f64| super::station::solve(&two, t).unwrap().feet()[1].x;
    assert!(x(0.4) > 5.0 && x(0.61) < -5.0, "{} {}", x(0.4), x(0.61));
    let got = two.to_nurbs(
        run(0.4, 0.61),
        1e-4,
        NetFit::Exact,
        &mut Budget::unlimited(),
        &Stop::new(),
    );
    let n = got.unwrap();
    assert!(n.bound().is_none());
    for s in n.spans() {
        let (lo, hi) = (s.along().min(), s.along().max());
        let across = lo <= 0.5 && hi > 0.5;
        let proved = matches!(s.proof(), SpanProof::Certified { .. });
        assert!(proved != across, "{s:?}");
    }
}

/// The rolling ball of the Bernstein radius law `values` over `x` from 0 to 20 along the edge
/// between `z = 0` and `y = 0` (row `PF1092`), the ball on the planes' fronts.
fn law_round(values: &[f64]) -> Blend {
    law_round_at(Point3::ORIGIN, values)
}

/// [`law_round`] with its spine from `o` (the planes through it).
fn law_round_at(o: Point3, values: &[f64]) -> Blend {
    let law = Law::new(Measure::Radius, LawRound::RollingBall, values, 0.0, 0.05).unwrap();
    Blend::new(
        [
            Support::new(
                Arc::new(plane(o, Vec3::new(0.0, 0.0, 1.0))),
                Side::Front,
                edge_rail(),
            ),
            Support::new(
                Arc::new(plane(o, Vec3::new(0.0, 1.0, 0.0))),
                Side::Front,
                edge_rail(),
            ),
        ],
        Curve::Line(Line::new(o, Vec3::new(1.0, 0.0, 0.0)).unwrap()),
        Size::Law(law),
        Section::Circle,
    )
    .unwrap()
}

/// Truth row (blend-exec7 slice 1): the fold is named at its onset, solved inside the scan's
/// bracket, whatever the run's start (so wherever the scan's stations fall), to 1e-9; a law
/// whose balls do not fold is certified clear.
#[test]
fn a_folds_onset_does_not_hang_on_the_scans_stations() {
    let b = law_round(&[2.0, 2.0, 40.0, 3.0]);
    let stop = Stop::new();
    let whole = b.balls_fold(run(0.0, 20.0), &stop).unwrap().unwrap();
    assert!(whole > 3.0 && whole < 40.0, "{whole}");
    for a in [0.3, 1.1, 2.7] {
        let r = b.balls_fold(run(a, 20.0), &stop).unwrap().unwrap();
        assert!(
            (r - whole).abs() <= 1e-9 * whole,
            "from {a}: {r} vs {whole}"
        );
    }
    let clear = law_round(&[2.0, 3.0, 3.0, 2.0]);
    assert_eq!(clear.balls_fold(run(0.0, 20.0), &stop).unwrap(), None);
}

/// The round where a post's cavity (radius 10 about `z`) meets its ceiling `z = 10`, rounded
/// by 6 (PF1552's one-post shell): the ball's centre runs on the circle of radius 4 at height
/// 4, inside the ball's own radius, so the round is a spindle torus, no analytic kind.
fn post_rim() -> Blend {
    let z = Vec3::new(0.0, 0.0, 1.0);
    let wall = Surface::Cylinder(
        Cylinder::new(frame(Point3::ORIGIN, z), mm(10.0), Sense::Forward).unwrap(),
    );
    let ceiling = plane(Point3::new(0.0, 0.0, 10.0), z);
    let spine = Curve::Circle(
        Circle::new(
            frame(Point3::new(0.0, 0.0, 4.0), z),
            mm(4.0),
            Sense::Forward,
        )
        .unwrap(),
    );
    Blend::new(
        [
            Support::new(
                Arc::new(ceiling),
                // the ball is below the ceiling and inside the wall
                Side::Back,
                Curve2::Circle(Circle2::new(Frame2::WORLD, mm(4.0), Sense::Forward).unwrap()),
            ),
            Support::new(
                Arc::new(wall),
                Side::Back,
                // the wall's u is arc length round it (radius 10), its v the height
                Curve2::Line(Line2::new(Point2::new(0.0, 4.0), Vec2::new(10.0, 0.0)).unwrap()),
            ),
        ],
        spine,
        Size::Constant(mm(6.0)),
        Section::Circle,
    )
    .unwrap()
}

/// The point of `n` at the spine parameter `t` and the section's `tau`, through its leader.
fn led_point(n: &BlendNet, t: f64, tau: f64) -> Point3 {
    let [x, y, z] = n.net().point([n.leader().u(t), tau], ABOVE).unwrap();
    Point3::new(x, y, z)
}

/// Truth row (PF1552, the pin's exact round of class Circle with a revolution net): the post
/// rim's spindle round is revolved exactly, 3 spans for three quarters of a turn (the pin's
/// 3) and 4 for the whole turn, each within its rounding of the spindle torus; its feet at
/// every spine parameter are the station's, through the leader map.
#[test]
fn a_spindle_rounds_revolution_net_is_exact() {
    use core::f64::consts::{FRAC_PI_2, PI, TAU};
    let b = post_rim();
    let three = b
        .to_nurbs_revolved(run(0.0, 1.5 * PI), 1e-9)
        .unwrap()
        .unwrap();
    assert!(matches!(three.leader(), super::Leader::Arcs(_)));
    assert_eq!(three.spans().len(), 3);
    let ends: Vec<f64> = three.spans().iter().map(|s| s.along().max()).collect();
    for (got, want) in ends.iter().zip([FRAC_PI_2, PI, 1.5 * PI]) {
        assert!((got - want).abs() <= 1e-15 * TAU, "{got} vs {want}");
    }
    assert_eq!(
        three.spans().last().map(|s| s.along().max()),
        Some(1.5 * PI)
    );
    let bound = three.bound().unwrap();
    assert!(bound <= 1e-12, "{bound}");
    let whole = b.to_nurbs_revolved(run(0.0, TAU), 1e-9).unwrap().unwrap();
    assert_eq!(whole.spans().len(), 4);
    for k in 0..=24 {
        let t = 1.5 * PI * f64::from(k) / 24.0;
        let (c, s) = (fmath::cos(t), fmath::sin(t));
        // the station's feet are the net's ends down `v`
        let st = super::station::solve(&b, t).unwrap();
        for (tau, foot) in [(0.0, st.feet()[0]), (1.0, st.feet()[1])] {
            let gap = (led_point(&three, t, tau) - foot).length();
            assert!(gap <= 1e-9, "t {t} tau {tau}: {gap}");
        }
        for j in 0..=8 {
            let p = led_point(&three, t, f64::from(j) / 8.0);
            // in the meridian plane at `t`, on the ball about `(4, 4)` there
            let rho = p.x * c + p.y * s;
            let off = (p.y * c - p.x * s).abs();
            let gap = (Vec2::new(rho - 4.0, p.z - 4.0).length() - 6.0).abs();
            assert!(off <= 1e-12 && gap <= bound + 1e-12, "{off} {gap} at {p:?}");
            // between the feet: below the ceiling, inside the wall
            assert!(p.z <= 10.0 + 1e-12 && rho <= 10.0 + 1e-12, "{p:?}");
        }
    }
}

/// The revolution net is the class's alone: a round along a line or a bent spine between two
/// planes has none, and a bore's rim (a ring torus) has one within its rounding of the torus.
#[test]
fn only_coaxial_rounds_are_revolved() {
    assert!(
        square(1.0, Section::Circle, x_line(1.0))
            .to_nurbs_revolved(run(0.0, 1.0), 1e-9)
            .unwrap()
            .is_none()
    );
    assert!(
        square(1.0, Section::Circle, bent(1.0))
            .to_nurbs_revolved(run(1.2, 1.9), 1e-9)
            .unwrap()
            .is_none()
    );
    let n = rim()
        .to_nurbs_revolved(run(0.3, 2.0), 1e-9)
        .unwrap()
        .unwrap();
    let bound = n.bound().unwrap();
    for s in n.spans() {
        let [lo, hi] = [s.along().min(), s.along().max()];
        for k in 0..=6 {
            let t = lo + (hi - lo) * f64::from(k) / 6.0;
            for j in 0..=6 {
                let p = led_point(&n, t, f64::from(j) / 6.0);
                let rho = Vec2::new(p.x - 15.0, p.y - 15.0).length();
                let gap = (Vec2::new(rho - 5.3, p.z - 9.7).length() - 0.3).abs();
                assert!(gap <= bound + 1e-12, "{gap} > {bound}");
            }
        }
    }
}

/// Wiring (PF1552 slice 2): the certified exact net of a round in the revolution class is
/// its revolution net, chosen up front by [`Blend::to_nurbs`] (one span per quarter, led by
/// the arcs map), and it reads back from its parts as built, to the bit; the sampled fit
/// and a fitted net keep the Hermite net, led by the spine.
#[test]
fn the_class_takes_its_revolution_net_and_reads_back() {
    use core::f64::consts::PI;
    let b = post_rim();
    let along = run(0.0, 1.5 * PI);
    let mut budget = Budget::unlimited();
    let n = b
        .to_nurbs(along, 1e-9, NetFit::Exact, &mut budget, &Stop::new())
        .unwrap();
    assert!(matches!(n.leader(), super::Leader::Arcs(_)));
    assert_eq!(n.spans().len(), 3);
    assert_eq!(n.revolved_run(), Some(along));
    assert!(b.revolves(along));
    let back = stored(&n).unwrap();
    assert!(back.net() == n.net() && back.leader() == n.leader());
    assert_eq!(back.along(), along);
    // the Hermite parts of the same net are not a build's
    let hermite = BlendNet::from_parts(NetParts {
        revolved: None,
        reserve: None,
        ..parts(&n)
    });
    assert!(hermite.is_err());
    let sampled = b
        .to_nurbs_sampled(
            run(0.0, 0.1),
            &[],
            &[],
            1e-6,
            NetFit::Exact,
            &mut budget,
            &Stop::new(),
        )
        .unwrap();
    assert_eq!(sampled.leader(), super::Leader::Spine);
    assert_eq!(sampled.revolved_run(), None);
}

/// A run past one turn (a face run on past its ends, PF1552's post rim over
/// `[-0.2146, 6.4978]`) is revolved too, the quarter arcs taken round again: one span per
/// quarter it meets, every point on the spindle within the bound, the feet the station's.
#[test]
fn a_revolution_net_runs_on_past_a_turn() {
    let b = post_rim();
    let along = run(-0.2146018366025516, 6.497787143782138);
    let n = net(&b, along, 1e-9);
    assert!(matches!(n.leader(), super::Leader::Arcs(_)));
    assert_eq!(n.spans().len(), 6);
    let bound = n.bound().unwrap();
    assert!(bound <= 1e-12, "{bound}");
    for k in 0..=48 {
        let t = along.min() + along.length() * f64::from(k) / 48.0;
        let (c, s) = (fmath::cos(t), fmath::sin(t));
        let st = super::station::solve(&b, t).unwrap();
        for (tau, foot) in [(0.0, st.feet()[0]), (1.0, st.feet()[1])] {
            let gap = (led_point(&n, t, tau) - foot).length();
            assert!(gap <= 1e-9, "t {t} tau {tau}: {gap}");
        }
        for j in 0..=8 {
            let p = led_point(&n, t, f64::from(j) / 8.0);
            let rho = p.x * c + p.y * s;
            let off = (p.y * c - p.x * s).abs();
            let gap = (Vec2::new(rho - 4.0, p.z - 4.0).length() - 6.0).abs();
            assert!(off <= 1e-12 && gap <= bound + 1e-12, "{off} {gap} at {p:?}");
        }
    }
}

// ------------------------------------------------------------------- the walled net

/// The pin's blob (`wall_plane` tests): a closed cubic profile, counter-clockwise from `+z`
/// with a C0 seam, pushed from `z = -5` to the plane `z = 0`, moved by `at`; rounded by 1
/// inside under the plane (the top edge of a boss rounded). The spine is the profile in the
/// plane.
fn blob(at: Vec3) -> Blend {
    let pts = [
        (10.0, 0.0),
        (10.0, 6.0),
        (4.0, 9.0),
        (-6.0, 8.0),
        (-10.0, 0.0),
        (-7.0, -8.0),
        (3.0, -9.0),
        (10.0, -6.0),
        (10.0, 0.0),
    ];
    let knots = vec![
        0.0, 0.0, 0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 6.0, 6.0, 6.0,
    ];
    let p = |x: f64, y: f64, z: f64| [x + at.x, y + at.y, z + at.z];
    let mut cps = Vec::new();
    for &(x, y) in &pts {
        cps.push(p(x, y, -5.0));
        cps.push(p(x, y, 0.0));
    }
    let wall = NurbsSurface::new(
        KnotVector::new(3, knots.clone()).unwrap(),
        KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap(),
        Net::new(pts.len(), 2, cps).unwrap(),
        None,
    )
    .unwrap();
    let spine = NurbsCurve::new(
        KnotVector::new(3, knots.clone()).unwrap(),
        pts.iter().map(|&(x, y)| p(x, y, 0.0)).collect(),
        None,
    )
    .unwrap();
    // the rails: the profile in the plane's uv, the wall's top line
    let o = Point3::new(at.x, at.y, at.z);
    let top = plane(o, Vec3::new(0.0, 0.0, 1.0));
    let Surface::Plane(pl) = &top else {
        unreachable!()
    };
    let uv: Vec<[f64; 2]> = pts
        .iter()
        .map(|&(x, y)| {
            let q = pl.frame().to_local(Point3::new(x + at.x, y + at.y, at.z));
            [q.x, q.y]
        })
        .collect();
    let on_plane = Curve2::Nurbs(Arc::new(
        NurbsCurve::new(KnotVector::new(3, knots).unwrap(), uv, None).unwrap(),
    ));
    let on_wall = Curve2::Line(Line2::new(Point2::new(0.0, 1.0), Vec2::new(1.0, 0.0)).unwrap());
    Blend::new(
        [
            Support::new(
                Arc::new(Surface::Nurbs(Arc::new(wall))),
                Side::Back,
                on_wall,
            ),
            Support::new(Arc::new(top), Side::Back, on_plane),
        ],
        Curve::Nurbs(Arc::new(spine)),
        Size::Constant(mm(1.0)),
        Section::Circle,
    )
    .unwrap()
}

/// The walled net of the blob (row PF2149): quintic along `u`, every span certified within
/// the tolerance, and every point of it on the ball's circle about the closed form's centre
/// (the truth: the centre is `c + a r n + b r N`, here inside the blob and below the plane),
/// within its bound.
#[test]
fn a_walled_round_is_its_closed_form_within_its_bound() {
    let b = blob(Vec3::new(0.0, 0.0, 0.0));
    let along = run(0.0, 6.0);
    assert!(b.walled(along).is_some());
    let n = net(&b, along, 1e-3);
    assert_eq!(n.net().knot_vector(ParamAxis::U).degree(), 5);
    let bound = n.bound().unwrap();
    assert!(bound <= 1e-3, "{bound}");
    let Some(Curve::Nurbs(spine)) = b.spine().single() else {
        unreachable!()
    };
    let z = Vec3::new(0.0, 0.0, 1.0);
    for i in 0..=240 {
        let t = 6.0 * f64::from(i) / 240.0;
        let [x, y, w] = spine.point(t, Approach::Above).unwrap();
        let [_, d] = spine.derivs::<2>(t, Approach::Above).unwrap();
        let c = Vec3::new(x, y, w);
        let big_n = z
            .cross(Vec3::new(d[0], d[1], d[2]))
            .normalized()
            .unwrap()
            .as_vec();
        // inside (left of the counter-clockwise profile) and below the plane
        let centre = c - z + big_n;
        for v in [0.0, 0.25, 0.5, 0.75, 1.0] {
            let [px, py, pz] = n.net().point([t, v], ABOVE).unwrap();
            let p = Vec3::new(px, py, pz);
            let off = ((p - centre).length() - 1.0).abs();
            assert!(off <= bound, "t {t} v {v}: {off} over {bound}");
            // in the spine's normal plane
            assert!(
                (p - c)
                    .dot(Vec3::new(d[0], d[1], d[2]).normalized().unwrap().as_vec())
                    .abs()
                    <= bound
            );
        }
    }
}

/// The pin's `a_closed_form_round_is_proved_again_by_its_own_certificate`: the walled net
/// reads back as itself, its bounds proved again by its own certificate, and so does the
/// same round far from the origin.
#[test]
fn a_walled_net_is_proved_again_by_its_own_certificate() {
    for at in [Vec3::new(0.0, 0.0, 0.0), Vec3::new(4.0e3, -2.5e3, 7.0e2)] {
        let b = blob(at);
        let n = net(&b, run(0.0, 6.0), 1e-3);
        assert_eq!(n.net().knot_vector(ParamAxis::U).degree(), 5);
        assert!(n.bound().is_some_and(|x| x <= 1e-3));
        assert_eq!(stored(&n).as_ref(), Ok(&n), "at {at:?}");
    }
}

/// The pin's `a_closed_form_net_moved_off_its_definition_is_refused`: a plane-row control
/// point moved in the plane by twice the tolerance is not proved on reading back (the pin
/// moved it by ten of the net's bounds; here a read-back span is proved against its
/// allowance, the tolerance, as the Hermite net's).
#[test]
fn a_walled_net_moved_off_its_definition_is_refused() {
    let b = blob(Vec3::new(0.0, 0.0, 0.0));
    let n = net(&b, run(0.0, 6.0), 1e-3);
    let s = n.net();
    let (wp, w) = (s.weighted_points().unwrap(), s.weights().unwrap());
    let mut pts = wp.points().to_vec();
    // the middle row's plane foot (the plane is support 1, its foot the last column)
    let i = 3 * (pts.len() / 6) + 2;
    pts[i][0] += 2.0e-3;
    let moved = NurbsSurface::from_homogeneous(
        s.knot_vector(ParamAxis::U).clone(),
        s.knot_vector(ParamAxis::V).clone(),
        Net::new(pts.len() / 3, 3, pts).unwrap(),
        Net::new(w.points().len() / 3, 3, w.points().to_vec()).unwrap(),
    )
    .unwrap();
    let got = BlendNet::from_parts(NetParts {
        net: moved,
        ..parts(&n)
    });
    assert!(matches!(got, Err(NetError::NotProved { .. })), "{got:?}");
}

/// A run past the spine's domain, or a fit other than exact, keeps the Hermite net.
#[test]
fn a_walled_round_past_its_spine_keeps_the_hermite_net() {
    let b = blob(Vec3::new(0.0, 0.0, 0.0));
    assert!(b.walled(run(-0.1, 6.0)).is_none());
    let n = net(&b, run(0.5, 1.5), 1e-3);
    assert_eq!(n.net().knot_vector(ParamAxis::U).degree(), 5);
    let reduced = b
        .to_nurbs(
            run(0.5, 1.5),
            1e-3,
            NetFit::Reduce { bound: 1e-2 },
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
    assert_eq!(reduced.net().knot_vector(ParamAxis::U).degree(), 3);
}

/// The distinct span ends of a net's `u` knots.
fn span_count(s: &NurbsSurface<3>) -> usize {
    let mut k = s.knots(ParamAxis::U).to_vec();
    k.dedup();
    k.len() - 1
}

/// Truth row (PF2287): a certified net coarsened with no reserve has far fewer spans, its
/// bound is the certified bound plus how far it moved and within the tolerance, and every
/// point of the coarse net over a fine grid lies within that bound of the cylinder.
#[test]
fn a_coarse_net_is_within_its_bound_of_the_cylinder() {
    for r in [0.5, 2.0] {
        for (spine, along) in [(x_line(r), run(-1.0, 3.0)), (bent(r), run(1.3, 1.8))] {
            let fine = net(&square(r, Section::Circle, spine), along, 1e-7);
            let coarse = fine.coarsened(0.0);
            let (before, after) = (span_count(fine.net()), span_count(coarse.net()));
            assert_eq!(before, fine.spans().len());
            assert_eq!(coarse.spans(), fine.spans());
            assert_eq!(coarse.hermite(), fine.hermite());
            assert!(after < before, "{after} of {before}");
            let bound = coarse.bound().unwrap();
            assert!(bound >= fine.bound().unwrap() + coarse.removed(), "{bound}");
            assert!(bound <= 1e-7, "{bound}");
            let d = coarse.net().domain();
            for i in 0..=400 {
                let t = d.x_interval().min() + d.x_interval().length() * f64::from(i) / 400.0;
                for j in 0..=8 {
                    let tau = f64::from(j) / 8.0;
                    let [x, y, z] = coarse.net().point([t, tau], ABOVE).unwrap();
                    let gap = (Vec2::new(y - r, z - r).length() - r).abs();
                    assert!(gap <= bound + 1e-12, "{gap} > {bound} at {x} {t}");
                }
            }
        }
    }
}

/// A reserve that leaves no budget keeps the certified net, the reserve recorded; a reserve
/// that leaves some coarsens less than none.
#[test]
fn the_reserve_limits_the_coarse_net() {
    let fine = net(
        &square(1.0, Section::Circle, bent(1.0)),
        run(1.2, 1.8),
        1e-7,
    );
    let none = fine.coarsened(1e-7);
    assert_eq!(none.net(), fine.net());
    assert_eq!(none.removed(), 0.0);
    assert_eq!(none.reserve(), Some(1e-7));
    assert_eq!(none.bound(), fine.bound());
    let [all, half] = [0.0, 0.5e-7].map(|r| fine.coarsened(r));
    assert!(span_count(all.net()) <= span_count(half.net()));
    assert!(half.bound().unwrap() + 0.5e-7 <= 1e-7);
    // not a reserve: kept as built
    assert_eq!(fine.coarsened(f64::NAN).net(), fine.net());
}

/// The coarse net keeps a spine's knot as a span end, and a sampled or revolution net is not
/// coarsened.
#[test]
fn the_coarse_net_keeps_its_breaks_and_leaves_other_nets() {
    for m in 1..=3 {
        let fine = net(
            &square(1.0, Section::Circle, knotted(m)),
            run(0.0, 2.0),
            1e-6,
        );
        let coarse = fine.coarsened(0.0);
        assert!(coarse.net().knots(ParamAxis::U).contains(&1.0), "{m}");
        assert!(span_count(coarse.net()) <= fine.spans().len(), "{m}");
        assert!(coarse.bound().unwrap() <= 1e-6, "{m}");
    }
    let b = square(1.0, Section::Circle, bent(1.0));
    let sampled = b
        .to_nurbs_sampled(
            run(1.2, 1.8),
            &[],
            &[],
            1e-7,
            NetFit::Exact,
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
    assert_eq!(sampled.coarsened(0.0).net(), sampled.net());
    let revolved = net(&rim(), run(0.0, 1.2), 1e-6);
    assert_eq!(revolved.coarsened(0.0).net(), revolved.net());
}

/// A coarse net reads back the same from its parts (the certified net and the reserve), and
/// an edit keeps coarsening it with its reserve.
#[test]
fn a_coarse_net_reads_back_and_edits_coarse() {
    let b = square(1.0, Section::Circle, bent(1.0));
    let fine = net(&b, run(1.2, 1.8), 1e-7);
    for n in [
        fine.coarsened(0.0),
        fine.coarsened(0.3e-7),
        fitted(&b, run(1.2, 1.8), 1e-7, NetFit::Taper { bound: 1e-5 }).coarsened(0.0),
    ] {
        assert!(n.removed() > 0.0);
        let back = stored(&n).unwrap();
        assert_eq!(back, n);
        let edited = n
            .edited(run(1.2, 1.9), &mut Budget::unlimited(), &Stop::new())
            .unwrap();
        assert_eq!(edited.reserve(), n.reserve());
        assert!(edited.removed() > 0.0);
        assert!(span_count(edited.net()) < edited.spans().len());
    }
}

/// Row PF2811: a station asked for strictly inside the run is a span end of the sampled net,
/// its row there the exact station's feet (to rounding), where without it the fit's row
/// between its own knots stands off them; one at the run's end or outside it adds nothing.
#[test]
fn a_station_inside_the_run_holds_the_exact_feet() {
    let (b, stop) = (square(1.0, Section::Circle, bent(1.0)), Stop::new());
    let along = run(1.2, 1.8);
    let all = Budget::unlimited;
    let plain = b
        .to_nurbs_sampled(along, &[], &[], 1e-7, NetFit::Exact, &mut all(), &stop)
        .unwrap();
    let t = plain
        .spans()
        .iter()
        .find_map(|s| {
            let a = s.along();
            (a.length() > 0.0).then(|| a.min() + 0.37 * a.length())
        })
        .unwrap();
    let held = b
        .to_nurbs_sampled(
            along,
            &[],
            &[t, 1.2, 2.5],
            1e-7,
            NetFit::Exact,
            &mut all(),
            &stop,
        )
        .unwrap();
    assert_eq!(held.spans().len(), plain.spans().len() + 1);
    assert!(held.spans().iter().any(|s| s.along().min() == t));
    let st = super::station::solve(&b, t).unwrap();
    for (tau, foot) in [(0.0, st.feet()[0]), (1.0, st.feet()[1])] {
        let gap = (led_point(&held, t, tau) - foot).length();
        assert!(gap <= 1e-14, "tau {tau}: {gap}");
    }
}

/// Row PF2811: a station a hair from a cut is that cut, whether the hair is its spine point
/// within the tolerance or a span shorter than `SHORT_SPAN` in the parameter (near-tangent
/// joins put the crossing `8.9e-8` past the edge's end); one clear of both is a new cut.
#[test]
fn a_station_beside_a_cut_is_that_cut() {
    let b = square(1.0, Section::Circle, bent(1.0));
    let cuts = vec![1.2, 1.5, 1.8];
    let kept = |st: &[f64]| super::stationed(b.spine(), cuts.clone(), st, 1e-9);
    assert_eq!(kept(&[1.5 + 3e-15]), cuts);
    assert_eq!(kept(&[1.5 - 8.9e-8, 1.8 - 5.8e-7]), cuts);
    assert_eq!(kept(&[1.5 + 1e-4]), vec![1.2, 1.5, 1.5 + 1e-4, 1.8]);
    assert_eq!(kept(&[1.2, 1.9]), cuts);
}

/// Row PF2482 (research 99 §9.1a option (b), §9.2): under `Proofs::Defer` a net is the pin's
/// sampled fit, the same net as [`Blend::to_nurbs_sampled`] builds, but every span says it is
/// [`Undecided::Deferred`], not parity debt: [`BlendNet::sampled`] gives nothing and
/// [`BlendNet::deferred`] gives its largest sampled distance with the basis a record of it
/// carries. It proves nothing (no bound), and reads back from its parts as built.
#[test]
fn a_deferred_net_is_the_sampled_fit_marked_deferred() {
    use scx_num::cert::{Basis, Owed};
    let (b, stop) = (square(1.0, Section::Circle, bent(1.0)), Stop::new());
    let along = run(1.2, 1.8);
    let all = Budget::unlimited;
    let deferred = b
        .to_nurbs_deferred(along, &[], &[], 1e-7, NetFit::Exact, &mut all(), &stop)
        .unwrap();
    let sampled = b
        .to_nurbs_sampled(along, &[], &[], 1e-7, NetFit::Exact, &mut all(), &stop)
        .unwrap();
    assert_eq!(deferred.net(), sampled.net());
    assert_eq!(deferred.spans().len(), sampled.spans().len());
    for (d, s) in deferred.spans().iter().zip(sampled.spans()) {
        assert_eq!(d.along(), s.along());
        let SpanProof::Unproven { sampled: ds, why } = d.proof() else {
            panic!("a deferred span is unproven: {d:?}");
        };
        assert_eq!(why, Undecided::Deferred);
        assert!(
            matches!(s.proof(), SpanProof::Unproven { sampled, why: Undecided::Sampled } if sampled == ds)
        );
    }
    assert_eq!(deferred.sampled(), None);
    assert_eq!(deferred.undecided(), Some(Undecided::Deferred));
    assert!(deferred.bound().is_none());
    let most = sampled.sampled().unwrap();
    assert!(most <= 1e-7, "{most}");
    assert_eq!(
        deferred.deferred(),
        Some((
            most,
            Basis::Deferred {
                owed: Owed::BlendNet
            }
        ))
    );
    assert_eq!(sampled.deferred(), None);
    assert_eq!(net(&b, along, 1e-7).deferred(), None);
    let back = stored(&deferred).unwrap();
    assert_eq!(back, deferred);
    assert_eq!(back.deferred(), deferred.deferred());
}

/// Row PF2482: a round of the revolution class keeps its exact revolution net under
/// `Proofs::Defer`, as under Prove (it proves nothing by refinement): the same net, nothing
/// deferred.
#[test]
fn a_deferred_round_of_the_revolution_class_keeps_its_exact_net() {
    use core::f64::consts::PI;
    let b = post_rim();
    let along = run(0.0, 1.5 * PI);
    let all = Budget::unlimited;
    let proved = b
        .to_nurbs(along, 1e-9, NetFit::Exact, &mut all(), &Stop::new())
        .unwrap();
    let deferred = b
        .to_nurbs_deferred(
            along,
            &[],
            &[],
            1e-9,
            NetFit::Exact,
            &mut all(),
            &Stop::new(),
        )
        .unwrap();
    assert_eq!(deferred, proved);
    assert_eq!(deferred.deferred(), None);
    assert!(deferred.bound().is_some());
}

/// Row PF2482 (research 99 §9.2): a procedural face on a deferred net says so
/// ([`NetProof::Deferred`], with the net's estimate), so a reader that needs a proved bound
/// never reads it as certified; a use on one of its rows records the estimate as deferred.
#[test]
fn a_face_on_a_deferred_net_is_deferred_not_certified() {
    use crate::procedural::{BlendSurface, NetProof, Procedural};
    use scx_num::cert::{Basis, Owed};
    let (b, stop) = (square(1.0, Section::Circle, bent(1.0)), Stop::new());
    let along = run(1.2, 1.8);
    let n = b
        .to_nurbs_deferred(
            along,
            &[],
            &[],
            1e-7,
            NetFit::Exact,
            &mut Budget::unlimited(),
            &stop,
        )
        .unwrap();
    let (estimate, basis) = n.deferred().unwrap();
    let p = Procedural::new(BlendSurface::from(n)).unwrap();
    assert_eq!(p.proof(), NetProof::Deferred { estimate, basis });
    let row = p.row_record().unwrap();
    assert_eq!(
        row.basis,
        Basis::Deferred {
            owed: Owed::BlendNet
        }
    );
    assert_eq!(row.acc.length().mm(), estimate);
    let proved = Procedural::new(BlendSurface::from(net(&b, along, 1e-7))).unwrap();
    assert!(matches!(proved.proof(), NetProof::Certified { .. }));
}

/// The pin's `wr_594_rails_meet_at_one_end_point` (WR-594, row PF2122): a round whose
/// section closes to a point at an end of its run, where each foot, solved on its own
/// support, misses the other by about the point's rounding. Here the run starts at
/// `x = 30` (`AT`), where the law's radius is `R0`, so the feet `(30, R0, 0)` and
/// `(30, 0, R0)` are `R0 sqrt 2` (4.2e-12) apart: past the effective zero (1e-12) and within
/// the rounding of their point (`1024 eps (1 + 30)`, 7.1e-12). The net's end row is one
/// exact point, the feet's midpoint, and the span there is still certified (the moved row
/// is the stored data its certificate holds). The other end, whose feet are `2 sqrt 2`
/// apart, is a full section.
#[test]
fn rails_that_meet_at_an_end_end_at_one_point() {
    const R0: f64 = 3e-12;
    const TOL: f64 = 1e-7;
    let first = end_row(R0, TOL);
    let bits = |p: &[f64; 3]| p.map(f64::to_bits);
    // the corners (weight one) to the bit, the middle pole to its weight's rounding
    assert_eq!(bits(&first[0]), bits(&first[first.len() - 1]), "{first:?}");
    let meet = [AT, R0 / 2.0, R0 / 2.0];
    for p in &first {
        let d = (0..3).map(|i| (p[i] - meet[i]).abs()).fold(0.0, f64::max);
        assert!(d <= 64.0 * f64::EPSILON * AT, "an exact pole: {first:?}");
    }
    let b = law_round_at(Point3::new(AT, 0.0, 0.0), &[R0, 2.0, 2.0, 2.0]);
    let n = net(&b, run(0.0, 20.0), TOL);
    let pts = n.net().points();
    let last = pts.row(pts.nrows() - 1).unwrap();
    let (a, z) = (last[0], last[last.len() - 1]);
    let apart = (0..3)
        .map(|i| (a[i] - z[i]) * (a[i] - z[i]))
        .sum::<f64>()
        .sqrt();
    assert!((apart - 2.0 * 2.0_f64.sqrt()).abs() < 1e-9, "{last:?}");
    for s in n.spans() {
        assert!(
            matches!(s.proof(), SpanProof::Certified { bound } if bound <= TOL),
            "{s:?}"
        );
    }
}

/// Feet that already agree to the effective zero (`R0 sqrt 2`, 7.1e-13, below 1e-12), or
/// that differ by more than the rounding of their point (1.4e-9, inside the tolerance but
/// past 7.1e-12), are left as solved (row PF2122): the first row's corners are the feet,
/// apart by their own distance. The vertex the rails end on is made apart from the net, so a
/// wider move would leave it.
#[test]
fn feet_at_one_point_or_past_its_rounding_are_left_as_solved() {
    const TOL: f64 = 1e-7;
    for r0 in [5e-13, 1e-9] {
        let first = end_row(r0, TOL);
        let (a, z) = (first[0], first[first.len() - 1]);
        let apart = (0..3)
            .map(|i| (a[i] - z[i]) * (a[i] - z[i]))
            .sum::<f64>()
            .sqrt();
        let want = r0 * 2.0_f64.sqrt();
        assert!((apart - want).abs() <= 1e-3 * want, "r0 {r0}: {first:?}");
    }
}

/// Where the rails' run starts in [`rails_that_meet_at_an_end_end_at_one_point`].
const AT: f64 = 30.0;

/// The first row of the net of the law round from `AT` whose radius there is `r0`.
fn end_row(r0: f64, tol: f64) -> Vec<[f64; 3]> {
    let b = law_round_at(Point3::new(AT, 0.0, 0.0), &[r0, 2.0, 2.0, 2.0]);
    let n = net(&b, run(0.0, 20.0), tol);
    n.net().points().row(0).unwrap().to_vec()
}

/// The pin's `non_finite_tolerance_is_refused_and_rails_kept` (WR-594): a tolerance that
/// is not finite decides no meeting of the feet, so the net is refused by name before any
/// row is built (the pin refused it before either rail was edited).
#[test]
fn a_tolerance_not_finite_is_refused_before_the_ends_meet() {
    let b = law_round(&[R0_FAR, 2.0, 2.0, 2.0]);
    for tol in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        let got = b.to_nurbs(
            run(0.0, 20.0),
            tol,
            NetFit::Exact,
            &mut Budget::unlimited(),
            &Stop::new(),
        );
        assert!(matches!(got, Err(NetError::Refused)), "tol {tol}: {got:?}");
    }
}

/// A start radius whose feet no finite tolerance below it joins.
const R0_FAR: f64 = 0.5;

/// Row `SD3`: a constant ball's progress read from the supports' jets at the feet (the pin's
/// `judge_ball_at`, [`super::ball_progress`]) is the station's series reading of it
/// ([`super::progress_of`]) to rounding, over the feet and over the arc: a square edge's round
/// on a turning spine, a bore's rim (its progress `rho / (rho + r)`-type closed form is
/// checked in `blend_exact`), and a round on a curved NURBS wall, whose normal turns along
/// both parameters.
#[test]
fn a_balls_progress_from_the_feet_jets_is_the_series_progress() {
    const R: f64 = 0.1;
    let points = [(0.0, 0.02), (0.25, -0.03), (0.75, 0.04), (1.0, -0.05)]
        .into_iter()
        .flat_map(|(x, z)| [(-1.0, 0.0), (0.5, 0.03), (2.0, -0.02)].map(|(y, dz)| [x, y, z + dz]))
        .collect();
    let ku = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let kv = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let wall = NurbsSurface::new(ku, kv, Net::new(4, 3, points).unwrap(), None).unwrap();
    let f = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let spine = Line::new(Point3::new(0.0, R, R), Vec3::new(1.0, 0.0, 0.0)).unwrap();
    let curved = Blend::new(
        [
            Support::new(
                Arc::new(Surface::Nurbs(Arc::new(wall))),
                Side::Front,
                edge_rail(),
            ),
            Support::new(
                Arc::new(Surface::Plane(Plane::new(f))),
                Side::Front,
                edge_rail(),
            ),
        ],
        Curve::Line(spine),
        Size::Constant(mm(R)),
        Section::Circle,
    )
    .unwrap();
    let blends = [
        (
            "bent",
            square(1.0, Section::Circle, bent(1.0)),
            [1.35, 1.55, 1.75],
        ),
        ("rim", rim(), [0.5, 2.0, 4.0]),
        ("curved", curved, [0.2, 0.5, 0.8]),
    ];
    let mut judged = 0;
    for (what, b, ts) in &blends {
        for &t in ts {
            let s = super::station::solve(b, t).unwrap().near();
            for arc in [false, true] {
                let (Some((jl, jc)), Some((sl, sc))) = (
                    super::ball_progress(b, &s, arc),
                    super::progress_of(b, &s, arc),
                ) else {
                    panic!("{what} {t} {arc}: not read");
                };
                let (jet, series) = (jl / jc, sl / sc);
                assert!(
                    (jet - series).abs() <= 1e-9 * (1.0 + series.abs()),
                    "{what} {t} {arc}: {jet} against {series}"
                );
                judged += 1;
            }
        }
    }
    assert_eq!(judged, 18);
}

/// A span end at `t` whose row holds the two rail points `rails` (weight one) and a middle
/// point between them, for the joint rules' unit tests.
fn rail_knot(t: f64, rails: [[f64; 3]; 2]) -> super::Knot {
    let [a, b] = rails;
    let mid: [f64; 3] = core::array::from_fn(|i| 0.5 * (a[i] + b[i]) + 0.1);
    let q = [a, mid, b].map(|[x, y, z]| [x, y, z, 1.0]).to_vec();
    super::Knot {
        t,
        x: [0.0; 4],
        after: super::Side {
            dq: vec![[0.0; 4]; q.len()],
            exact: None,
        },
        q,
        before: None,
    }
}

/// Row `PF2585`: at a rail joint the sampled fit's two regions share the midpoint of their
/// rows, so each is half the jump from its own section (a valley's foot jumps across it);
/// a certified net keeps the row below, whose spread its spans owe.
#[test]
fn a_sampled_net_shares_the_midpoint_row_at_a_joint() {
    let below = rail_knot(1.0, [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]]);
    let above = rail_knot(1.0, [[0.0, 6.7e-6, 0.0], [1.0, 0.0, 0.0]]);
    for how in [super::How::Sampled, super::How::Deferred] {
        let (mut b, mut a) = (below.clone(), above.clone());
        super::share_joint_row(&mut b, &mut a, how);
        assert_eq!(a.q, b.q, "{how:?}");
        assert_eq!(a.q[0], [0.0, 3.35e-6, 0.0, 1.0], "{how:?}");
        assert_eq!(a.q[2], below.q[2], "{how:?}");
        assert_eq!(
            (a.after, b.after),
            (above.after.clone(), below.after.clone())
        );
    }
    let (mut b, mut a) = (below.clone(), above);
    super::share_joint_row(&mut b, &mut a, super::How::Certified);
    assert_eq!((&a.q, &b.q), (&below.q, &below.q));
}

/// Row `PF2584`: under the sampled fit a spine's knot within the curve check's inner pole
/// zone of a rail joint, at either rail, is not a span end; one past the zone, one that is
/// not the spine's knot, or one beside an end that is not a joint is kept.
#[test]
fn a_sampled_net_drops_a_spines_knot_that_leaves_a_pole_beside_a_joint() {
    let b = square(1.0, Section::Circle, knotted(1));
    let zone = scx_curve::INNER_POLE_ZONE;
    let ends = |gap: f64, knot: f64| {
        vec![
            rail_knot(0.5, [[-0.5, 0.0, 0.0], [-0.5, 1.0, 0.0]]),
            rail_knot(knot, [[0.0, 0.0, 0.0], [0.0, 1.0, 0.0]]),
            rail_knot(1.0 + 4e-7, [[0.0, 0.0, gap], [0.0, 1.0, 1e-3]]),
        ]
    };
    let ts = |k: &[super::Knot]| k.iter().map(|k| k.t).collect::<Vec<_>>();
    let mut near = ends(0.9 * zone, 1.0);
    super::drop_pole_cuts(b.spine(), &mut near, [false, true]);
    assert_eq!(ts(&near), [0.5, 1.0 + 4e-7]);
    for (gap, knot, joint) in [
        (1.1 * zone, 1.0, [false, true]),
        (0.9 * zone, 1.0 - 1e-7, [false, true]),
        (0.9 * zone, 1.0, [true, false]),
    ] {
        let mut kept = ends(gap, knot);
        super::drop_pole_cuts(b.spine(), &mut kept, joint);
        assert_eq!(kept.len(), 3, "{gap} {knot} {joint:?}");
    }
    // the joint below the region: the knot after it is dropped the same way
    let mut after = ends(0.9 * zone, 1.0);
    after.reverse();
    for (k, t) in after.iter_mut().zip([0.9, 1.0, 1.5]) {
        k.t = t;
    }
    super::drop_pole_cuts(b.spine(), &mut after, [true, false]);
    assert_eq!(ts(&after), [0.9, 1.5]);
}

/// Row `PF2687`: a run that ends one rounding past a knot of the spine (an edge the Boolean
/// cut at a closed face's seam, ending `3.6e-15` past its intersection curve's knot there)
/// leaves a sliver span whose rails are inner poles. The sampled fit drops the knot; a
/// certified net keeps it and refuses ([`super::end_sliver`]); a knot past the zone, or an
/// end that is a joint, is no sliver.
#[test]
fn a_run_ending_a_rounding_past_a_spines_knot_leaves_no_sliver() {
    let b = square(1.0, Section::Circle, knotted(1));
    let zone = scx_curve::INNER_POLE_ZONE;
    let end = 1.0_f64.next_up();
    let ends = |gap: f64| {
        vec![
            rail_knot(0.5, [[-0.5, 0.0, 0.0], [-0.5, 1.0, 0.0]]),
            rail_knot(1.0, [[0.0, 0.0, 0.0], [0.0, 1.0, 0.0]]),
            rail_knot(end, [[0.0, 0.0, gap], [0.0, 1.0, gap]]),
        ]
    };
    let ts = |k: &[super::Knot]| k.iter().map(|k| k.t).collect::<Vec<_>>();
    for how in [super::How::Sampled, super::How::Deferred] {
        let mut sampled = ends(0.9 * zone);
        super::drop_end_slivers(b.spine(), &mut sampled, [false, true], how);
        assert_eq!(ts(&sampled), [0.5, end], "{how:?}");
        assert_eq!(super::end_sliver(b.spine(), &sampled, [false, true]), None);
    }
    let mut certified = ends(0.9 * zone);
    super::drop_end_slivers(
        b.spine(),
        &mut certified,
        [false, true],
        super::How::Certified,
    );
    assert_eq!(ts(&certified), [0.5, 1.0, end]);
    assert_eq!(
        super::end_sliver(b.spine(), &certified, [false, true]),
        Some(end)
    );
    // past the zone, or the end a joint (not the run's own end): kept, no sliver
    for (gap, outer) in [(1.1 * zone, [false, true]), (0.9 * zone, [true, false])] {
        for how in [super::How::Sampled, super::How::Certified] {
            let mut kept = ends(gap);
            super::drop_end_slivers(b.spine(), &mut kept, outer, how);
            assert_eq!(kept.len(), 3, "{gap} {outer:?} {how:?}");
            assert_eq!(super::end_sliver(b.spine(), &kept, outer), None);
        }
    }
}

/// A cylinder's rim (radius 10, top at 10) under the two-distance conic (row `SD32`, the
/// pin's `two_distance_fillet_of_a_cylinder_rim_revolves_the_conic`): setbacks 4 along the
/// top and 2 down the wall, so the centre stands 2 below the top and 4 inside the wall, at
/// `(rho, h) = (6, 8)`, and the section is the quarter ellipse about it with semi-axes 4 and
/// 2, the middle weight `cos 45`.
fn conic_rim(size: Size) -> Blend {
    let z = Vec3::new(0.0, 0.0, 1.0);
    let wall = Surface::Cylinder(
        Cylinder::new(frame(Point3::ORIGIN, z), mm(10.0), Sense::Forward).unwrap(),
    );
    let top = plane(Point3::new(0.0, 0.0, 10.0), z);
    let spine = Curve::Circle(
        Circle::new(
            frame(Point3::new(0.0, 0.0, 8.0), z),
            mm(6.0),
            Sense::Forward,
        )
        .unwrap(),
    );
    let w = core::f64::consts::FRAC_1_SQRT_2;
    let rho = super::super::Rho::new(w / (1.0 + w)).unwrap();
    Blend::new(
        [
            Support::new(
                Arc::new(top),
                Side::Back,
                Curve2::Circle(Circle2::new(Frame2::WORLD, mm(6.0), Sense::Forward).unwrap()),
            ),
            Support::new(
                Arc::new(wall),
                Side::Back,
                Curve2::Line(Line2::new(Point2::new(0.0, 8.0), Vec2::new(10.0, 0.0)).unwrap()),
            ),
        ],
        spine,
        size,
        Section::Conic(rho),
    )
    .unwrap()
}

/// Truth row (`SD32`, the pin's exact conic on a circle spine): the two-distance conic about
/// a cylinder's rim takes its revolution net up front, one span per quarter, every point on
/// the quarter ellipse about `(6, 8)` with semi-axes 4 and 2 in the meridian within the
/// bound, and at every spine parameter the net's section is the generator's at that station
/// (feet, apex and weight). Equal offsets (a constant radius with the conic) revolve too;
/// a conic along a line has no revolution net.
#[test]
fn a_conic_rims_revolution_net_is_the_quarter_ellipse() {
    use core::f64::consts::PI;
    let b = conic_rim(Size::Offsets([mm(2.0), mm(4.0)]));
    let along = run(0.0, 1.5 * PI);
    let n = net(&b, along, 1e-9);
    assert!(matches!(n.leader(), super::Leader::Arcs(_)));
    assert_eq!(n.spans().len(), 3);
    let bound = n.bound().unwrap();
    assert!(bound <= 1e-12, "{bound}");
    let back = stored(&n).unwrap();
    assert!(back.net() == n.net() && back.leader() == n.leader());
    let mut memo = super::SectionMemo::new();
    for k in 0..=24 {
        let t = along.min() + along.length() * f64::from(k) / 24.0;
        let (c, s) = (fmath::cos(t), fmath::sin(t));
        let st = super::station::solve(&b, t).unwrap();
        let section = b.section_at(&st, &mut memo).unwrap();
        for j in 0..=8 {
            let tau = f64::from(j) / 8.0;
            let p = led_point(&n, t, tau);
            let [x, y, z] = section.curve().point(tau, Approach::Above).unwrap();
            let gap = (p - Point3::new(x, y, z)).length();
            assert!(gap <= 1e-9, "t {t} tau {tau}: {gap}");
            let rho = p.x * c + p.y * s;
            let off = (p.y * c - p.x * s).abs();
            let e = {
                let (x, y) = ((rho - 6.0) / 4.0, (p.z - 8.0) / 2.0);
                x * x + y * y
            } - 1.0;
            assert!(off <= 1e-12 && e.abs() <= 1e-12, "{off} {e} at {p:?}");
        }
    }
    let round = conic_rim(Size::Constant(mm(3.0)));
    assert!(round.revolves(along));
    let rho = super::super::Rho::new(0.6).unwrap();
    assert!(
        square(1.0, Section::Conic(rho), x_line(1.0))
            .to_nurbs_revolved(run(0.0, 1.0), 1e-9)
            .unwrap()
            .is_none()
    );
}
