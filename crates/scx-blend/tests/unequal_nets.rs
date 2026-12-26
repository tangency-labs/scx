// Written for solidcorex. Apache-2.0.
//! Rows `PF7566` and `PF7351`: three rounds of one convexity at a corner, one of another size,
//! between nets (every face its exact NURBS image). The corner is the one stored planes give:
//! where the odd round is the larger, the torus the pair's ball sweeps round it, against Pappus;
//! where it is the smaller, the small ball rolled along the crease of the pair's rounds.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;
use std::sync::Arc;

use scx_blend::{
    BlendAsk, Blended, GeomError, InsertError, PlanError, SetbackWhy, Size, TraceError, blend,
};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, UseGeom};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::extent1d::Extent1d;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::Surface;
use scx_surface::blend::{RailError, Section};
use scx_testkit::bodies::made::{self, Region, Segment, Span};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// Prove and Sample, each with geometry promotion on and off.
fn settings() -> Vec<(String, Settings)> {
    [Proofs::Prove, Proofs::Sample]
        .into_iter()
        .flat_map(|p| [false, true].map(|off| (p, off)))
        .map(|(p, off)| {
            let s = Settings::new()
                .with_proofs(p)
                .with_geometry_promotion_disabled(off);
            (format!("{p:?} promotion off {off}"), s)
        })
        .collect()
}

fn with_cx<T>(settings: &Settings, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, settings, &mut scratch, &stop, &NoTrace))
}

fn prism(pts: &[[f64; 2]], z0: f64, z1: f64) -> Brep {
    let doc = Document::default();
    let segs = (0..pts.len())
        .map(|i| {
            let (a, b) = (pts[i], pts[(i + 1) % pts.len()]);
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    made::extrude(&region, &Frame::WORLD, Span::new(mm(z0), mm(z1)), &doc)
        .unwrap()
        .body
}

fn square(lo: f64, hi: f64) -> [[f64; 2]; 4] {
    [[lo, lo], [hi, lo], [hi, hi], [lo, hi]]
}

/// `body` with every face its NURBS image.
fn twin(body: &Brep) -> Brep {
    let t = scx_bodyq::nurbs_twin(body, &[]).unwrap().body;
    assert!(t.faces().all(|f| matches!(f.surface(), Surface::Nurbs(_))));
    t
}

/// The edge whose middle is nearest `q`.
fn edge_at(body: &Brep, q: [f64; 3]) -> EdgeId {
    let q = Point3::new(q[0], q[1], q[2]);
    let far = |e: &scx_brep::Edge| {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            return f64::INFINITY;
        };
        (curve.point(interval.mid()) - q).length()
    };
    body.edges()
        .min_by(|a, b| far(a).total_cmp(&far(b)))
        .unwrap()
        .id()
}

/// One corner: a body, its pair's two edges and its odd edge by their middles, the pair's
/// length, the odd edge's, and the half angle between the pair.
struct Corner {
    name: String,
    body: Brep,
    at: [[f64; 3]; 3],
    pair: f64,
    odd: f64,
    half: f64,
    concave: bool,
}

/// A kite prism's sharp corner of angle `deg`, 20 high.
fn kite(deg: f64) -> Corner {
    let (l, h) = (40.0, 20.0);
    let t = (0.5 * deg).to_radians();
    let (ct, st) = (scx_num::fmath::cos(t), scx_num::fmath::sin(t));
    let pts = [
        [0.0, 0.0],
        [l * ct, -l * st],
        [l / ct, 0.0],
        [l * ct, l * st],
    ];
    Corner {
        name: format!("kite {deg}"),
        body: prism(&pts, 0.0, h),
        at: [
            [0.5 * l * ct, -0.5 * l * st, h],
            [0.5 * l * ct, 0.5 * l * st, h],
            [0.0, 0.0, 0.5 * h],
        ],
        pair: l,
        odd: h,
        half: t,
        concave: false,
    }
}

/// A square pocket's corner, 30 x 30 x 12 in a block.
fn pocket() -> Corner {
    let (outer, cavity) = (
        prism(&square(0.0, 50.0), 0.0, 20.0),
        prism(&square(10.0, 40.0), 8.0, 20.0),
    );
    let body = with_cx(&Settings::new(), |cx| {
        boolean(&outer, &cavity, BooleanOp::Subtract, cx)
    })
    .unwrap()
    .body;
    Corner {
        name: "pocket".into(),
        body,
        at: [[25.0, 10.0, 8.0], [10.0, 25.0, 8.0], [10.0, 10.0, 14.0]],
        pair: 30.0,
        odd: 12.0,
        half: 0.25 * PI,
        concave: true,
    }
}

impl Corner {
    /// What rounding the pair `r` and the odd edge `big` takes (or fills, concave): each
    /// round's section times its length, the pair's round the odd one's arc by Pappus.
    fn moved(&self, r: f64, big: f64) -> f64 {
        let (cot, turn) = (
            scx_num::fmath::cos(self.half) / scx_num::fmath::sin(self.half),
            PI - 2.0 * self.half,
        );
        let section = r * r * (1.0 - 0.25 * PI);
        self.odd * big * big * (cot - 0.5 * turn)
            + 2.0 * (self.pair - big * cot) * section
            + turn * (big * section - r * r * r * (5.0 / 6.0 - 0.25 * PI))
    }

    /// What rounding the pair `r` and the odd edge `small < r` takes (or fills, concave): the
    /// sections' lengths, and the small ball's band along the crease of the pair's rounds
    /// (`scx_testkit::tight_corner`).
    fn creased(&self, r: f64, small: f64) -> f64 {
        let (cot, turn) = (
            scx_num::fmath::cos(self.half) / scx_num::fmath::sin(self.half),
            PI - 2.0 * self.half,
        );
        self.odd * small * small * (cot - 0.5 * turn)
            + 2.0 * (self.pair - r * cot) * r * r * (1.0 - 0.25 * PI)
            + scx_testkit::tight_corner::holds(r, small, turn)
    }

    fn rounded(
        &self,
        body: &Brep,
        [r, big]: [f64; 2],
        reversed: bool,
        settings: &Settings,
    ) -> Result<Blended, InsertError> {
        let mut asks: Vec<BlendAsk> = (self.at.iter().zip([r, r, big]))
            .map(|(&q, size)| BlendAsk {
                edges: vec![edge_at(body, q)],
                size: Size::Radius(mm(size)),
                section: Section::Circle,
            })
            .collect();
        if reversed {
            asks.reverse();
        }
        with_cx(settings, |cx| blend(body, &asks, cx))
    }
}

fn vol(b: &Brep) -> f64 {
    let acc = RelAccuracy::new(1e-12).unwrap();
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    volume(b, acc, &mut Scratch::new(), &mut budget, &stop)
        .unwrap()
        .value
}

/// `body` with the net at the middle `q` of a face, a rectangle's uv box, raised along `out` by
/// `high` times the product of a quadratic spline of `knots` (0 to 1 across the box) and
/// `coefs` in each direction, `coefs` read from the box's corner nearest `from`.
fn raised(
    body: Brep,
    [q, from, out]: [[f64; 3]; 3],
    (knots, coefs): (&[f64], &[f64]),
    high: f64,
) -> Brep {
    let [q, from] = [q, from].map(|p| Point3::new(p[0], p[1], p[2]));
    let mid = |f: &scx_brep::Face<'_>| f.surface().point(f.uv_box().unwrap().mid());
    let face = body
        .faces()
        .min_by(|a, b| (mid(a) - q).length().total_cmp(&(mid(b) - q).length()))
        .unwrap();
    let (id, s, over) = (face.id(), face.surface().clone(), face.uv_box().unwrap());
    let (i, j) = (over.x_interval(), over.y_interval());
    // each direction run from the end nearest `from`
    let at = |u: f64, v: f64| s.point(Point2::new(i.evaluate(u), j.evaluate(v)));
    let far = |u: f64, v: f64| (at(u, v) - from).length();
    let turned = [
        far(1.0, 0.0) + far(1.0, 1.0) < far(0.0, 0.0) + far(0.0, 1.0),
        far(0.0, 1.0) + far(1.0, 1.0) < far(0.0, 0.0) + far(1.0, 0.0),
    ];
    let along = |turned: bool| -> (Vec<f64>, Vec<f64>) {
        if turned {
            (
                knots.iter().rev().map(|k| 1.0 - k).collect(),
                coefs.iter().rev().copied().collect(),
            )
        } else {
            (knots.to_vec(), coefs.to_vec())
        }
    };
    let [(ku, cu), (kv, cv)] = turned.map(along);
    // where a control point stands on the flat net
    let stands = |k: &[f64], n: usize| 0.5 * (k[n + 1] + k[n + 2]);
    let mut points = Vec::new();
    for (a, x) in cu.iter().enumerate() {
        for (b, y) in cv.iter().enumerate() {
            let p = at(stands(&ku, a), stands(&kv, b)).to_array();
            points.push([0, 1, 2].map(|k| p[k] + high * x * y * out[k]));
        }
    }
    let on = |k: &[f64], e: Extent1d| {
        KnotVector::new(2, k.iter().map(|&t| e.evaluate(t)).collect()).unwrap()
    };
    let net = Net::new(cu.len(), cv.len(), points).unwrap();
    let net = NurbsSurface::new(on(&ku, i), on(&kv, j), net, None).unwrap();
    let mut d = body.into_draft();
    d.face_mut(id).unwrap().surface = Surface::Nurbs(Arc::new(net));
    d.finish(&Document::default()).unwrap().0
}

/// `body` with the net at the middle `q` of a face bowed out by `bow` in its middle, its edges
/// where they were.
fn bowed(body: Brep, q: [f64; 3], out: [f64; 3], bow: f64) -> Brep {
    // the middle control point's share there is a quarter
    let spline = (&[0.0, 0.0, 0.0, 1.0, 1.0, 1.0][..], &[0.0, 1.0, 0.0][..]);
    raised(body, [q, q, out], spline, 4.0 * bow)
}

/// A block's corner at the origin, 20 by 20 by `h`.
fn plate(h: f64) -> Corner {
    Corner {
        name: format!("plate {h}"),
        body: prism(&square(0.0, 20.0), 0.0, h),
        at: [[10.0, 0.0, h], [0.0, 10.0, h], [0.0, 0.0, 0.5 * h]],
        pair: 20.0,
        odd: h,
        half: 0.25 * PI,
        concave: false,
    }
}

fn corners() -> Vec<Corner> {
    vec![kite(45.0), kite(90.0), kite(120.0), pocket()]
}

/// The odd round the larger: the ring torus's solid, as on stored planes, in both orders.
#[test]
fn a_larger_odd_round_between_nets_is_rolled_round() {
    for c in corners() {
        let net = twin(&c.body);
        // every setting and order at one corner, one of each at the others
        let whole = c.name == "kite 90";
        for big in [3.0, 4.0] {
            let r = 2.0;
            let moved = c.moved(r, big);
            let want = vol(&c.body) + if c.concave { moved } else { -moved };
            for (i, (mode, s)) in settings().into_iter().enumerate() {
                for reversed in [false, true] {
                    // Prove and Sample, promotion off, the orders turned about
                    if !(whole && big < 4.0 || i % 2 == 1 && reversed == (i == 1)) {
                        continue;
                    }
                    let name = format!("{} R {big} {mode} reversed {reversed}", c.name);
                    let out = c
                        .rounded(&net, [r, big], reversed, &s)
                        .unwrap_or_else(|e| panic!("{name}: {e:?}"));
                    let body = &out.done.body;
                    assert!(out.fills().is_empty(), "{name}: filled");
                    assert_eq!(body.faces().count(), c.body.faces().count() + 4, "{name}");
                    let v = vol(body);
                    // each round's net lies within the approximation tolerance of the rolled
                    // ball: the volume within its area times that
                    let area = 0.5 * PI * (2.0 * c.pair * r + c.odd * big) + 4.0 * PI * r * big;
                    let tol = body.resolution().approx().mm();
                    assert!((v - want).abs() <= area * tol, "{name}: {v} for {want}");
                    let found = with_cx(&s, |cx| scx_check::check(body, cx, Scope::Full)).unwrap();
                    assert_eq!(found.class, Class::Solid, "{name}");
                    assert!(found.list.is_empty(), "{name}: {:?}", found.list);
                }
            }
        }
    }
}

/// Whether a blend is refused where a rail's crossing of a knot of a round's net is not proved.
fn at_a_knot(e: &InsertError) -> bool {
    matches!(
        e,
        InsertError::Plan(PlanError::Trace {
            cause: TraceError::Rail {
                cause: RailError::KnotLine { .. },
                ..
            },
            ..
        })
    )
}

/// The odd round the smaller at one corner: the pair's rounds first, and the small ball along the
/// crease they leave, the solid of the tight corner on stored planes. Every setting at size 1, in
/// both orders where `orders` says so, and `Prove` and `Sample` with promotion off at 0.5 and 1.8.
/// Under `Prove` with promotion off the crease crosses a knot of both rounds' nets at one station,
/// where the trace proves no joint: refused by name at 0.5 and 1, built at 1.8.
fn rolled_along_the_crease(c: &Corner, orders: bool) {
    let net = twin(&c.body);
    for small in [0.5, 1.0, 1.8] {
        let moved = c.creased(2.0, small);
        let want = vol(&c.body) + if c.concave { moved } else { -moved };
        for (i, (mode, s)) in settings().into_iter().enumerate() {
            for reversed in [false, true] {
                let one = reversed == (i == 1);
                let asked = if small == 1.0 {
                    orders || one
                } else {
                    i % 2 == 1 && one
                };
                if !asked {
                    continue;
                }
                let name = format!("{} R {small} {mode} reversed {reversed}", c.name);
                let out = match c.rounded(&net, [2.0, small], reversed, &s) {
                    Ok(out) => out,
                    // settings()[1]: Prove, promotion off
                    Err(e) if i == 1 && small < 1.5 && at_a_knot(&e) => continue,
                    Err(e) => panic!("{name}: {e:?}"),
                };
                let body = &out.done.body;
                assert!(out.fills().is_empty(), "{name}: filled");
                assert_eq!(body.faces().count(), c.body.faces().count() + 4, "{name}");
                let v = vol(body);
                // the rounds' area by the tolerance, as above
                let area = 0.5 * PI * (2.0 * c.pair * 2.0 + c.odd * small) + 8.0 * PI * small;
                let tol = body.resolution().approx().mm();
                assert!((v - want).abs() <= area * tol, "{name}: {v} for {want}");
                let found = with_cx(&s, |cx| scx_check::check(body, cx, Scope::Full)).unwrap();
                assert_eq!(found.class, Class::Solid, "{name}");
                assert!(found.list.is_empty(), "{name}: {:?}", found.list);
            }
        }
    }
}

// one test a corner, so that each is short; the orders are turned about at the first
#[test]
fn a_smaller_odd_round_between_nets_is_rolled_along_the_crease() {
    rolled_along_the_crease(&kite(90.0), true);
}

#[test]
fn a_smaller_odd_round_at_a_sharp_corner_of_nets_is_rolled_along_the_crease() {
    rolled_along_the_crease(&kite(45.0), false);
}

#[test]
fn a_smaller_odd_round_at_a_blunt_corner_of_nets_is_rolled_along_the_crease() {
    rolled_along_the_crease(&kite(120.0), false);
}

#[test]
fn a_smaller_odd_round_in_a_pocket_of_nets_is_rolled_along_the_crease() {
    rolled_along_the_crease(&pocket(), false);
}

/// The smaller odd round under a top that is no plane: the crease is read off the pair's rounds
/// as built. To first order what it takes changes by -9.222498 per mm the top is bowed (the
/// rounds' push, as [`SIDE`]'s, over the pair's rounds and the crease's band). Beside the tolerance
/// (5e-6) `Sample` builds it; wider bows, and `Prove`, are refused by the passes, and never filled.
#[test]
fn a_smaller_odd_round_under_a_bowed_top_is_rolled_or_refused() {
    let c = plate(20.0);
    for (bow, built) in [(1e-6, true), (-1.5e-5, true), (1e-3, false), (-1e-2, false)] {
        let net = bowed(twin(&c.body), [10.0, 10.0, 20.0], [0.0, 0.0, 1.0], bow);
        for (i, (mode, s)) in settings().into_iter().enumerate().skip(1).step_by(2) {
            let name = format!("bow {bow:e} {mode}");
            match c.rounded(&net, [2.0, 1.0], false, &s) {
                Ok(o) => {
                    assert!(o.fills().is_empty(), "{name}: filled");
                    let took = vol(&net) - vol(&o.done.body);
                    let off = took - c.creased(2.0, 1.0) + 9.222_498 * bow;
                    assert!(
                        off.abs() <= slack(&net) + 10.0 * bow * bow,
                        "{name}: {off:e}"
                    );
                }
                // `Prove`, the crease at a knot of the pair's nets; `Sample`, the pair's piece not
                // traced over its joint with a wide bow's round
                Err(e) => {
                    let named = match &e {
                        InsertError::Geom {
                            cause:
                                GeomError::RollOn {
                                    cause: TraceError::RollOn { .. },
                                },
                            ..
                        } => i == 3 && !built,
                        e => i == 1 && at_a_knot(e),
                    };
                    assert!(named, "{name}: {e:?}");
                }
            }
        }
    }
}

/// The rounds' area by the approximation tolerance: how far off a volume may be where each
/// round's net lies within that of the rolled ball.
fn slack(body: &Brep) -> f64 {
    let area = 0.5 * PI * (2.0 * 20.0 * 2.0 + 20.0 * 3.0) + 24.0 * PI;
    area * body.resolution().approx().mm()
}

/// What the larger odd round, 3 beside two of 2, takes at the cube's corner whose top is bowed
/// out by the first number, less what it takes under a flat top. Worked out without the kernel:
/// the prism outside the odd round under the bowed top, and the height between that top and the
/// highest of the balls of 2 that touch it and the odd-rounded wall from inside, by Gauss
/// quadrature over the wall (16 and 24 points a piece agree to 5e-7; under a
/// flat top it is the closed form to 5e-12).
const BOWED: [(f64, f64); 4] = [
    (1e-3, -0.009_257_0),
    (-1e-3, 0.009_259_2),
    (0.4, -3.523_172_8),
    (-0.4, 3.885_475_9),
];

/// Row `PF7638`: a cube's corner on nets, its top bowed in or out by any amount, is rolled round
/// as under a flat top, never filled. Before, a top proved curved (bowed 1.5e-5 mm, the
/// tolerance being 5e-6) sent the corner to the setback fill, 10 mm3 off with no warning.
#[test]
fn a_corner_under_a_bowed_top_is_rolled_round() {
    let c = plate(20.0);
    let near = [4e-6, 1.5e-5].map(|b| [(b, None), (-b, None)]);
    for (bow, more) in near
        .into_iter()
        .flatten()
        .chain(BOWED.map(|(b, m)| (b, Some(m))))
    {
        let net = bowed(twin(&c.body), [10.0, 10.0, 20.0], [0.0, 0.0, 1.0], bow);
        for (mode, s) in settings().into_iter().skip(1).step_by(2) {
            let name = format!("bow {bow:e} {mode}");
            let o = c.rounded(&net, [2.0, 3.0], false, &s);
            let o = o.unwrap_or_else(|e| panic!("{name}: {e:?}"));
            assert!(o.fills().is_empty(), "{name}: filled");
            let off = vol(&net)
                - vol(&o.done.body)
                - c.moved(2.0, 3.0)
                - more.unwrap_or(-9.258_088 * bow);
            // the small bows to first order, as [`SIDE`]
            assert!(off.abs() <= slack(&net) + 1e-6, "{name}: {off:e}");
            let found = with_cx(&s, |cx| scx_check::check(&o.done.body, cx, Scope::Full)).unwrap();
            assert_eq!(found.class, Class::Solid, "{name}");
            assert!(found.list.is_empty(), "{name}: {:?}", found.list);
        }
    }
}

/// Row `PF7949`: the pair alone under a bowed top. Under a flat one two rounds of 2 mitred at the
/// corner take `36 s + 8/3`, `s = 4 - pi` a round's section: 20 mm of each, less what both take
/// near the corner. To first order in the bow each ball rises with the top where it touches it,
/// 2 from its edge: with `B(t) = t (20 - t) / 100` that takes `2 B(x) (B(y) - B(2))` more over
/// `0 < y < 2`, `y < x < 20`, whose integral is -9.2014222.
#[test]
fn a_pair_under_a_bowed_top_is_mitred() {
    let c = plate(20.0);
    for bow in [1e-6, -1.5e-5, 1e-3, -1e-3, 1e-2, -1e-2] {
        let net = bowed(twin(&c.body), [10.0, 10.0, 20.0], [0.0, 0.0, 1.0], bow);
        for (mode, s) in settings() {
            let name = format!("bow {bow:e} {mode}");
            let pair = BlendAsk {
                edges: vec![edge_at(&net, c.at[0]), edge_at(&net, c.at[1])],
                size: Size::Radius(mm(2.0)),
                section: Section::Circle,
            };
            let o = with_cx(&s, |cx| blend(&net, &[pair], cx));
            let o = o.unwrap_or_else(|e| panic!("{name}: {e:?}"));
            assert_eq!(o.done.body.faces().count(), 8, "{name}");
            let want = 36.0 * (4.0 - PI) + 8.0 / 3.0 - 9.201_422_2 * bow;
            let off = vol(&net) - vol(&o.done.body) - want;
            assert!(
                off.abs() <= slack(&net) + 10.0 * bow * bow,
                "{name}: {off:e}"
            );
            let found = with_cx(&s, |cx| scx_check::check(&o.done.body, cx, Scope::Full)).unwrap();
            assert_eq!(found.class, Class::Solid, "{name}");
            assert!(found.list.is_empty(), "{name}: {:?}", found.list);
            assert!(found.undecided.is_empty(), "{name}: {:?}", found.undecided);
        }
    }
}

/// The edge between the pair's two pieces, from `(2, 3, 20)` to `(0, 3, 18)`: each use's record
/// covers what its face stands off the edge, read at 257 points. Beside a side bowed in one of
/// them stands off by a quarter of the bow at least; beside one bowed out the pieces meet.
fn joint_is_recorded(body: &Brep, bow: f64, name: &str) {
    let near = |p: Point3, q: [f64; 3]| (p - Point3::new(q[0], q[1], q[2])).length() < 1e-3;
    let ends = |e: &scx_brep::Edge<'_>| [e.start().point(), e.end().point()];
    let joint = |e: &scx_brep::Edge<'_>| {
        let [a, b] = ends(e);
        let (top, low) = ([2.0, 3.0, 20.0], [0.0, 3.0, 18.0]);
        near(a, top) && near(b, low) || near(b, top) && near(a, low)
    };
    let edge = body.edges().find(joint).unwrap();
    let EdgeShape::Curve { curve, .. } = edge.shape() else {
        panic!("{name}: no curve");
    };
    let mut widest = 0.0_f64;
    for u in edge.uses() {
        let UseGeom::Pcurve {
            curve: pc,
            interval,
        } = u.geom()
        else {
            panic!("{name}: no pcurve");
        };
        let off = (0..=256)
            .map(|i| interval.evaluate(f64::from(i) / 256.0))
            .map(|t| (u.face().surface().point(pc.point(t)) - curve.point(t)).length())
            .fold(0.0, f64::max);
        let held = u.bound().map_or(1e-12, |r| r.acc.length().mm());
        assert!(off <= held, "{name}: {off:e} past {held:e}");
        widest = widest.max(off);
    }
    if bow < 0.0 {
        assert!(widest > -bow / 4.0, "{name}: {widest:e}");
    } else {
        assert!(widest < 1e-12, "{name}: {widest:e}");
    }
}

/// What the larger odd round takes more, to first order, per mm its side wall is bowed out: the
/// bow over the wall it takes away, less the bow's push on the rounds (each ball's centre moves
/// with the wall where it touches it), integrated without the kernel. The same sum for a bowed
/// top is -9.258088, where the figures of [`BOWED`] at 1e-3 give -9.2581.
const SIDE: f64 = -14.314_219;

/// Row `PF7761`: a side wall bowed out, by less and by more than the tolerance (5e-6). Under
/// `Sample` the round along it is fitted, and meets the pair's piece at the fit's angle: the
/// second pass rolls on over it, as over any joint within the pin's tangency tolerance. Bowed in by
/// 1.5e-5 to 2e-5 (row `PF7872`) the pair's two pieces stand 5.1e-6 to 7.3e-6 apart at the joint,
/// past a fit's tolerance and within a join's.
#[test]
fn a_corner_beside_a_bowed_side_is_rolled_round() {
    let c = plate(20.0);
    for size in [1e-7, 1e-6, 4e-6, 1.5e-5, 2e-5, 3e-5] {
        for bow in [size, -size] {
            let net = bowed(twin(&c.body), [10.0, 0.0, 10.0], [0.0, -1.0, 0.0], bow);
            for (mode, s) in settings().into_iter().skip(1).step_by(2) {
                let name = format!("bow {bow:e} {mode}");
                let o = c.rounded(&net, [2.0, 3.0], false, &s);
                let o = o.unwrap_or_else(|e| panic!("{name}: {e:?}"));
                assert!(o.fills().is_empty(), "{name}: filled");
                let off = vol(&net) - vol(&o.done.body) - c.moved(2.0, 3.0) - SIDE * bow;
                assert!(
                    off.abs() <= slack(&net) + 10.0 * size * size,
                    "{name}: {off:e}"
                );
                if (1.2e-5..2.5e-5).contains(&size) {
                    joint_is_recorded(&o.done.body, bow, &name);
                    let found =
                        with_cx(&s, |cx| scx_check::check(&o.done.body, cx, Scope::Full)).unwrap();
                    assert_eq!(found.class, Class::Solid, "{name}");
                    assert!(found.list.is_empty(), "{name}: {:?}", found.list);
                    assert!(found.undecided.is_empty(), "{name}: {:?}", found.undecided);
                }
            }
        }
    }
}

/// Where two corners at the ends of one edge ask its round first and second, the refusal names the
/// corner turned about there (the smaller odd round), not another such corner of the blend that
/// agrees with itself: an L's edge between uprights of 1 and 3, its other edges there 2, and a
/// corner of 2, 2 and 1 apart from it, below it and above it.
#[test]
fn an_order_two_corners_do_not_agree_on_is_refused_where_they_meet() {
    let ell = [
        [0.0, 0.0],
        [20.0, 0.0],
        [20.0, 15.0],
        [15.0, 15.0],
        [15.0, 20.0],
        [0.0, 20.0],
    ];
    let net = twin(&prism(&ell, 0.0, 20.0));
    for (z, other) in [(20.0, 0.0), (0.0, 20.0)] {
        let one = |q: [f64; 3], r: f64| BlendAsk {
            edges: vec![edge_at(&net, q)],
            size: Size::Radius(mm(r)),
            section: Section::Circle,
        };
        let apart = [
            one([0.0, 20.0, 10.0], 1.0),
            one([0.0, 10.0, other], 2.0),
            one([7.5, 20.0, other], 2.0),
        ];
        let met = [
            one([20.0, 0.0, 10.0], 1.0),
            one([20.0, 15.0, 10.0], 3.0),
            one([10.0, 0.0, z], 2.0),
            one([20.0, 7.5, z], 2.0),
            one([17.5, 15.0, z], 2.0),
        ];
        let at = Point3::new(20.0, 0.0, z);
        for (mode, s) in settings().into_iter().skip(1).step_by(2) {
            let name = format!("z {z} {mode}");
            let alone = with_cx(&s, |cx| blend(&net, &met, cx));
            let both = with_cx(&s, |cx| blend(&net, &[&apart[..], &met[..]].concat(), cx));
            for got in [alone, both] {
                let got = got.map(|o| vol(&o.done.body));
                let Err(InsertError::ViaSetback { vertex, why, .. }) = got else {
                    panic!("{name}: {got:?}");
                };
                assert_eq!(why, SetbackWhy::UnequalSizes, "{name}");
                let p = net.vertex(vertex).unwrap().point();
                assert!((p - at).length() < 1e-9, "{name}: {p:?}");
            }
        }
    }
}

/// A net's part outside its face says nothing of the corner. An L's top, flat over the face and
/// raised only over the corner cut away, and a top whose one bump a hole takes: each is the
/// corner of the same solid on flat nets, the larger odd round rolled round, the smaller
/// rolled along the pair's crease. (The box of either face holds four points of the net no plane is near.)
#[test]
fn a_net_raised_outside_its_face_leaves_the_corner_as_it_is() {
    let ell = prism(
        &[
            [0.0, 0.0],
            [20.0, 0.0],
            [20.0, 15.0],
            [15.0, 15.0],
            [15.0, 20.0],
            [0.0, 20.0],
        ],
        0.0,
        20.0,
    );
    let holed = with_cx(&Settings::new(), |cx| {
        let hole = prism(&square(8.0, 12.0), -1.0, 21.0);
        boolean(
            &prism(&square(0.0, 20.0), 0.0, 20.0),
            &hole,
            BooleanOp::Subtract,
            cx,
        )
    });
    let raise = |body: &Brep, knots: &[f64], coefs: &[f64], high: f64| {
        let k: Vec<f64> = knots.iter().map(|x| x / 20.0).collect();
        let (mid, up) = ([10.0, 10.0, 20.0], [0.0, 0.0, 1.0]);
        raised(twin(body), [mid, [0.0, 0.0, 20.0], up], (&k, coefs), high)
    };
    // 0.001 max(0, (x - 15) / 5)^2 max(0, (y - 15) / 5)^2, and a bump over 8 to 12
    let beyond = [0.0, 0.0, 0.0, 15.0, 20.0, 20.0, 20.0];
    let bump = [0.0, 0.0, 0.0, 8.0, 9.0, 11.0, 12.0, 20.0, 20.0, 20.0];
    let holed = holed.unwrap().body;
    let cases = [
        ("L", raise(&ell, &beyond, &[0.0, 0.0, 0.0, 1.0], 1e-3), ell),
        (
            "hole",
            raise(&holed, &bump, &[0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0], 0.1),
            holed,
        ),
    ];
    let c = plate(20.0);
    for (what, net, flat) in cases {
        for (mode, s) in settings().into_iter().skip(1).step_by(2) {
            let name = format!("{what} {mode}");
            for body in [twin(&flat), net.clone()] {
                let o = c.rounded(&body, [2.0, 3.0], false, &s);
                let o = o.unwrap_or_else(|e| panic!("{name}: {e:?}"));
                assert!(o.fills().is_empty(), "{name}: filled");
                let off = vol(&flat) - vol(&o.done.body) - c.moved(2.0, 3.0);
                assert!(off.abs() <= slack(&body), "{name}: {off:e}");
                // `Prove` on nets, refused as above
                if s.proofs == Proofs::Prove {
                    continue;
                }
                let o = c.rounded(&body, [2.0, 1.0], false, &s);
                let o = o.unwrap_or_else(|e| panic!("{name}: {e:?}"));
                assert!(o.fills().is_empty(), "{name}: filled");
                let off = vol(&flat) - vol(&o.done.body) - c.creased(2.0, 1.0);
                assert!(off.abs() <= slack(&body), "{name}: {off:e}");
            }
        }
    }
}
