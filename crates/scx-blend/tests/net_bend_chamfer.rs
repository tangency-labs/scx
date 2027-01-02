// Written for solidcorex. Apache-2.0.
//! Row `PF7463`: an equal chamfer along a straight edge whose wall, a net or a spline, bends
//! across the edge. Truth (ruling D59): each foot the distance asked along its face's section.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_blend::{BlendAsk, Chamfer, Size, blend};
use scx_bodyq::nurbs_twin;
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::Scope;

use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

const HIGH: f64 = 60.0;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// `f` under `proofs`, geometry promotion on or, as the case lab runs a twin, off.
fn within<T>(proofs: Proofs, promoted: bool, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new()
        .with_proofs(proofs)
        .with_geometry_promotion_disabled(!promoted);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn size(body: &Brep) -> f64 {
    volume(
        body,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The slab's bowed side, from its corner at (20, 20) to the one at (20, 0): a cubic.
const BOW: [[f64; 2]; 4] = [[20.0, 20.0], [24.0, 14.0], [24.0, 6.0], [20.0, 0.0]];

fn bow(t: f64) -> [f64; 2] {
    let u = 1.0 - t;
    let w = [u * u * u, 3.0 * u * u * t, 3.0 * u * t * t, t * t * t];
    [0, 1].map(|k| w.iter().zip(BOW).map(|(w, p)| w * p[k]).sum())
}

/// The radius of the round side: a cylinder through the same two corners.
const ROUND: f64 = 20.0;

fn round(t: f64) -> [f64; 2] {
    let a = std::f64::consts::FRAC_PI_6 * (1.0 - 2.0 * t);
    let c = 20.0 - ROUND * fmath::cos(std::f64::consts::FRAC_PI_6);
    [c + ROUND * fmath::cos(a), 10.0 + ROUND * fmath::sin(a)]
}

/// What a chamfer `d` along both faces takes off the corner (20, 20) of a slab 60 high whose
/// side is `side`: the section's area by the shoelace rule on 200 000 chords.
fn taken(side: impl Fn(f64) -> [f64; 2], d: f64) -> f64 {
    let n = 200_000;
    let mut at = side(0.0);
    let (mut run, mut twice) = (0.0, 0.0);
    let cross =
        |a: [f64; 2], b: [f64; 2]| (a[0] - 20.0) * (b[1] - 20.0) - (b[0] - 20.0) * (a[1] - 20.0);
    for i in 1..=n {
        let next = side(f64::from(i) / f64::from(n));
        let step = fmath::hypot(next[0] - at[0], next[1] - at[1]);
        if run + step >= d {
            let part = (d - run) / step;
            let foot = [0, 1].map(|k| at[k] + part * (next[k] - at[k]));
            twice += cross(at, foot);
            let top = [20.0 - d, 20.0];
            twice += cross(foot, top);
            return HIGH * twice.abs() / 2.0;
        }
        run += step;
        twice += cross(at, next);
        at = next;
    }
    panic!("no foot at {d}");
}

fn slab(side: Segment) -> Brep {
    let p = |x: f64, y: f64| Point2::new(x, y);
    let segs = vec![
        Segment::line(p(20.0, 20.0), p(0.0, 20.0)),
        Segment::line(p(0.0, 20.0), p(0.0, 0.0)),
        Segment::line(p(0.0, 0.0), p(20.0, 0.0)),
        side,
    ];
    let doc = Document::default();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let span = scx_make::Span::new(mm(0.0), mm(HIGH));
    within(Proofs::Prove, true, |cx| {
        scx_make::extrude(&region, &Frame::WORLD, span, cx)
    })
    .unwrap()
    .body
}

fn bowed() -> Brep {
    let p = |k: usize| Point2::new(BOW[k][0], BOW[k][1]);
    slab(Segment::cubic(p(3), p(2), p(1), p(0)))
}

/// The same slab with the round side, cut out of a rod.
fn rounded() -> Brep {
    let doc = Document::default();
    let c = 20.0 - ROUND * fmath::cos(std::f64::consts::FRAC_PI_6);
    let at = Frame::new(Point3::new(c, 10.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    let rod = made::cylinder(&at, mm(ROUND), mm(HIGH), &doc).unwrap().body;
    let at = Frame::new(Point3::new(0.0, 0.0, -1.0), Vec3::Z, Vec3::X).unwrap();
    let keep = made::block(&at, [mm(40.0), mm(20.0), mm(HIGH + 2.0)], &doc)
        .unwrap()
        .body;
    within(Proofs::Prove, true, |cx| {
        boolean(&rod, &keep, BooleanOp::Intersect, cx)
    })
    .unwrap()
    .body
}

/// The upright edge at (20, 20).
fn corner(body: &Brep) -> EdgeId {
    let found: Vec<EdgeId> = body
        .edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                [interval.min(), interval.max()].into_iter().all(|t| {
                    let q = curve.point(t);
                    (q.x - 20.0).abs() < 1e-9 && (q.y - 20.0).abs() < 1e-9
                })
            }
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect();
    let [e] = *found.as_slice() else {
        panic!("{found:?}");
    };
    e
}

/// `edges` of `body` chamfered `d`: built clean with the volume `want`, or what is wrong.
fn judged(
    (body, edges): (&Brep, &[EdgeId]),
    (d, want): (f64, f64),
    proofs: Proofs,
    promoted: bool,
) -> Result<(), String> {
    let ask = BlendAsk {
        edges: edges.to_vec(),
        size: Size::Chamfer(Chamfer::Equal(mm(d))),
        section: Section::Chord,
    };
    let got = within(proofs, promoted, |cx| blend(body, &[ask], cx));
    let got = match got {
        Err(e) => Err(format!("{e:?}")),
        Ok(b) => {
            let r = within(proofs, promoted, |cx| {
                scx_check::check(&b.done.body, cx, Scope::Full)
            })
            .unwrap();
            let says = crate::sc::stated(body, &b.done.body);
            let found = if r.is_clean() {
                String::new()
            } else {
                format!("{:?} {:?}", r.list, r.undecided)
            };
            Ok((size(&b.done.body), found, says))
        }
    };
    let (v, found, says) = got?;
    // no farther off than the body itself says, the truths being read to 1e-6
    if found.is_empty() && (v - want).abs() <= says + 1e-6 {
        return Ok(());
    }
    Err(format!(
        "{v:.7}, off {:+.3e}, stated {says:.3e}; {found}",
        v - want
    ))
}

/// A side of the slab's section, by its parameter from the chamfered corner.
type Side = fn(f64) -> [f64; 2];

/// Beside a straight edge: the wall a spline, a cylinder, and each as nets.
#[test]
fn a_chamfer_beside_a_bent_wall_keeps_its_distances() {
    let nets = |b: &Brep| nurbs_twin(b, &[]).unwrap().body;
    let (bowed, rounded) = (bowed(), rounded());
    let bodies: [(&str, Brep, Side); 4] = [
        ("spline", bowed.clone(), bow),
        ("spline nets", nets(&bowed), bow),
        ("cylinder", rounded.clone(), round),
        ("cylinder nets", nets(&rounded), round),
    ];
    let mut wrong = Vec::new();
    for (name, body, side) in bodies {
        let e = [corner(&body)];
        for proofs in [Proofs::Sample, Proofs::Prove] {
            for promoted in [true, false] {
                for d in [1.0, 3.0] {
                    let want = size(&body) - taken(side, d);
                    if let Err(e) = judged((&body, &e), (d, want), proofs, promoted) {
                        wrong.push(format!("{name} {proofs:?} promotion {promoted} d {d}: {e}"));
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// The plate 40 x 20 x 40 as nets, half a ball of radius 10 cut out of its face `y = 0` or standing
/// on it, the ball's axis `lean` degrees off that face's plane; and their rim's edges.
fn balled(lean: f64, op: BooleanOp) -> (Brep, Vec<EdgeId>) {
    let doc = Document::default();
    let at = Frame::new(Point3::new(-20.0, 0.0, -20.0), Vec3::Z, Vec3::X).unwrap();
    let plate = made::block(&at, [mm(40.0), mm(20.0), mm(40.0)], &doc)
        .unwrap()
        .body;
    let (s, c) = fmath::sin_cos(lean.to_radians());
    let at = Frame::new(Point3::ORIGIN, Vec3::new(0.0, s, c), Vec3::X).unwrap();
    let ball = made::sphere(&at, mm(10.0), &doc).unwrap().body;
    let body = within(Proofs::Prove, true, |cx| boolean(&plate, &ball, op, cx))
        .unwrap()
        .body;
    let body = nurbs_twin(&body, &[]).unwrap().body;
    let rim: Vec<EdgeId> = body
        .edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => (0..5).all(|k| {
                let q = curve.point(interval.min() + interval.length() * f64::from(k) / 4.0);
                q.y.abs() < 1e-6 && (fmath::hypot(q.x, q.z) - 10.0).abs() < 1e-6
            }),
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert!(!rim.is_empty(), "lean {lean} {op:?}");
    (body, rim)
}

/// Row `PF7497`: the rim of half a ball in, or on, a plate, as nets, chamfered 1. Truth: Pappus'
/// integral with the foot a tenth of a radian round the ball (Simpson, 2e5 steps). At 1 degree
/// the refusal at the seam stands.
#[test]
fn a_ball_s_rim_on_nets_keeps_its_distances_whatever_way_its_axis_leans() {
    let mut wrong = Vec::new();
    for (name, op, want) in [
        ("pocket", BooleanOp::Subtract, 29_873.770_371_9),
        ("dome", BooleanOp::Union, 34_126.229_628_1),
    ] {
        for lean in [0.0, 1.0, 30.0, 60.0, 90.0] {
            let (body, rim) = balled(lean, op);
            for proofs in [Proofs::Sample, Proofs::Prove] {
                let label = format!("{name} lean {lean}");
                let got = judged((&body, &rim), (1.0, want), proofs, false);
                if let Err(e) = got
                    && !(lean == 1.0 && e.contains("AtSeam"))
                {
                    wrong.push(format!("{label} {proofs:?}: {e}"));
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// A body of [`a_chamfer_between_nets_that_bend_keeps_its_distances`] by its kind and its wall's
/// radius, as nets, with its two rims.
fn walled(kind: &str, r: f64) -> (Brep, Vec<EdgeId>) {
    let doc = Document::default();
    let at =
        |o: [f64; 3], z: Vec3, x: Vec3| Frame::new(Point3::new(o[0], o[1], o[2]), z, x).unwrap();
    let block = |o: [f64; 3], d: [f64; 3]| {
        made::block(&at(o, Vec3::Z, Vec3::X), d.map(mm), &doc)
            .unwrap()
            .body
    };
    let rod = |o: [f64; 3], long: f64| {
        made::cylinder(&at(o, Vec3::X, Vec3::Y), mm(r), mm(long), &doc)
            .unwrap()
            .body
    };
    let of = |a: &Brep, b: &Brep, op: BooleanOp| {
        within(Proofs::Prove, true, |cx| boolean(a, b, op, cx))
            .unwrap()
            .body
    };
    let half = r * 3.0_f64.sqrt() / 2.0;
    // how far a point is off the two rims
    let (body, rims): (Brep, Box<dyn Fn(Point3) -> f64>) = match kind {
        "groove" => (
            of(
                &block([0.0; 3], [60.0, 60.0, 20.0]),
                &rod([-1.0, 30.0, 20.0 + r / 2.0], 62.0),
                BooleanOp::Subtract,
            ),
            Box::new(move |q| fmath::hypot((q.y - 30.0).abs() - half, q.z - 20.0)),
        ),
        "bar" => (
            of(
                &rod([0.0, 30.0, 0.0], 60.0),
                &block([-1.0, -20.0, r / 2.0], [62.0, 100.0, 50.0]),
                BooleanOp::Subtract,
            ),
            Box::new(move |q| fmath::hypot((q.y - 30.0).abs() - half, q.z - r / 2.0)),
        ),
        "ring" => {
            let ring = made::torus(
                &at([0.0, 0.0, 20.0 + r / 2.0], Vec3::Z, Vec3::X),
                mm(25.0),
                mm(r),
                &doc,
            )
            .unwrap()
            .body;
            (
                of(
                    &block([-50.0, -50.0, 0.0], [100.0, 100.0, 20.0]),
                    &ring,
                    BooleanOp::Subtract,
                ),
                Box::new(move |q| {
                    let out = fmath::hypot(q.x, q.y) - 25.0;
                    fmath::hypot(out.abs() - half, q.z - 20.0)
                }),
            )
        }
        "slit" => {
            let yc = 5.0 - (r * r - 4.0).sqrt();
            let slit = of(
                &block([-1.0, 2.0, 6.0], [62.0, 4.0, 5.0]),
                &rod([-2.0, yc, 8.0], 64.0),
                BooleanOp::Intersect,
            );
            (
                of(
                    &block([0.0; 3], [60.0, 20.0, 10.0]),
                    &slit,
                    BooleanOp::Subtract,
                ),
                Box::new(|q| fmath::hypot((q.y - 3.5).abs() - 1.5, q.z - 10.0)),
            )
        }
        _ => panic!("{kind}"),
    };
    let body = nurbs_twin(&body, &[]).unwrap().body;
    let edges: Vec<EdgeId> = body
        .edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => (0..5).all(|k| {
                rims(curve.point(interval.min() + interval.length() * f64::from(k) / 4.0)) < 1e-6
            }),
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert!(edges.len() >= 2, "{kind} {r}: {edges:?}");
    (body, edges)
}

/// Row `PF7463`: a plane and a wall that bends across the edge, every face a net, both rims
/// chamfered. Truth: the section between the edge and the two feet, each its distance along its
/// face, in closed form; along a line times its length, round the ring by Pappus. A ball's feet
/// take 27 percent less from the groove of radius 5 at 1, and 72 percent more from the bar.
#[test]
fn a_chamfer_between_nets_that_bend_keeps_its_distances() {
    let mut wrong = Vec::new();
    for (kind, r, d, taken) in [
        ("groove", 5.0, 1.0, 46.629_789),
        ("groove", 5.0, 3.0, 308.459_990),
        ("groove", 20.0, 1.0, 50.690_095),
        ("groove", 20.0, 3.0, 432.205_108),
        ("bar", 5.0, 1.0, 56.601_823),
        ("bar", 5.0, 3.0, 571.730_517),
        ("bar", 20.0, 1.0, 53.189_658),
        ("bar", 20.0, 3.0, 499.598_869),
        ("ring", 5.0, 1.0, 122.076_502),
        ("ring", 5.0, 3.0, 807.546_366),
        ("ring", 20.0, 1.0, 132.706_358),
        ("ring", 20.0, 3.0, 1_131.510_327),
        ("slit", 5.0, 1.0, 57.510_521),
        ("slit", 5.0, 3.0, 477.797_963),
        ("slit", 20.0, 1.0, 59.662_203),
        ("slit", 20.0, 3.0, 502.919_112),
    ] {
        let (body, rims) = walled(kind, r);
        let want = size(&body) - taken;
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let got = judged((&body, &rims), (d, want), proofs, false);
            // open: a rim that runs over the block's own side, beside a wall that is a curved net,
            // is refused by name, as on main; its truth stands in the table above
            let open = kind == "slit" && d == 3.0;
            let named =
                matches!(&got, Err(e) if e.contains("Unrolled") && e.contains("TracedWall"));
            if got.is_err() && !(open && named) {
                wrong.push(format!("{kind} {r} {d} {proofs:?}: {got:?}"));
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:?}");
}

/// Row `PF7497`: a wall that bulges, `z = k y (1 - y)` for `y` from 0 to 1, lofted 10 along `x`
/// between two equal sections, over a flat side `y = 0` down to `z = -10`. The edge between them,
/// a straight one, chamfered `a` along the wall and `b` down the flat. Truth: the foot on the wall
/// at arc length `a`, `y` 0.024833398 for `k` 4 and 0.008374189 for `k` 12, and the area between
/// the wall and the chord to (0, -b), `b y / 2 + k y^3 / 6`, times 10. The same to 1e-11 by the
/// parabola's length in closed form, by quadrature, and by the shoelace rule on 20 000 and 40 000
/// chords of the wall at equal steps of its slope.
/// Lengths read as chords of one tangent plane take 0.331409, 0.007005 and 0.674198.
///
/// And the wall whose `k` grows evenly from 4 to 8 along `x`, so that every section is another:
/// the same area, its foot by the parabola's length in closed form, integrated along `x` (the same
/// to 1e-12 by adaptive quadrature and by 30 Gauss points, to 1e-10 by the shoelace rule); chords of
/// one tangent plane take 0.011719 for 0.1 and 0.05.
#[test]
fn an_unequal_chamfer_under_a_lofted_wall_that_bulges_keeps_its_distances() {
    let p = |y: f64, z: f64| Point2::new(y, z);
    let mut wrong = Vec::new();
    for (ks, a, b, taken) in [
        ([4.0, 4.0], 0.1, 1.0, 0.124_269_088),
        ([4.0, 4.0], 0.1, 0.05, 0.006_310_447),
        ([12.0, 12.0], 0.1, 4.0, 0.167_495_519),
        ([4.0, 8.0], 0.1, 1.0, 0.086_780_380),
        ([4.0, 8.0], 0.1, 0.05, 0.004_388_551),
    ] {
        let outline = |k: f64| {
            vec![
                Segment::line(p(0.0, -10.0), p(1.0, -10.0)),
                Segment::line(p(1.0, -10.0), p(1.0, 0.0)),
                // the parabola of control points (1, 0), (0.5, k / 2), (0, 0), raised to a cubic
                Segment::Cubic {
                    start: p(1.0, 0.0),
                    c1: p(2.0 / 3.0, k / 3.0),
                    c2: p(1.0 / 3.0, k / 3.0),
                    end: p(0.0, 0.0),
                },
                Segment::line(p(0.0, 0.0), p(0.0, -10.0)),
            ]
        };
        let [k0, k1] = ks;
        let sections: Vec<_> = [(0.0, k0), (10.0, k1)]
            .map(|(x, k)| {
                let at = Frame::new(Point3::new(x, 0.0, 0.0), Vec3::X, Vec3::Y).unwrap();
                scx_make::loft::Section::new(at, outline(k))
            })
            .into();
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let body = within(proofs, true, |cx| {
                scx_make::loft::loft(
                    &sections,
                    &scx_make::loft::Loft::new(scx_make::loft::LoftRules::as_saved()),
                    cx,
                )
            })
            .unwrap()
            .body;
            let edge = body
                .edges()
                .find(|e| {
                    let ends = [e.start().point(), e.end().point()];
                    ends.iter().all(|q| fmath::hypot(q.y, q.z) < 1e-9)
                })
                .unwrap();
            let wall = edge
                .fins()
                .map(|f| f.face)
                .find(|f| {
                    // the flat side faces along y everywhere, the wall nowhere
                    let f = body.face(*f).unwrap();
                    let mid = f.uv_box().unwrap().mid();
                    let n = f.surface().normal(mid, [scx_nurbs::Approach::Above; 2]);
                    n.unwrap().as_vec().y.abs() < 0.9
                })
                .unwrap();
            let ask = BlendAsk {
                edges: vec![edge.id()],
                size: Size::Chamfer(Chamfer::Distances {
                    first: mm(a),
                    second: mm(b),
                    along: wall,
                }),
                section: Section::Chord,
            };
            let got = within(proofs, true, |cx| blend(&body, &[ask], cx));
            let text = match got {
                Err(e) => format!("{e:?}"),
                Ok(out) => {
                    let out = out.done.body;
                    let r =
                        within(proofs, true, |cx| scx_check::check(&out, cx, Scope::Full)).unwrap();
                    let miss = size(&body) - size(&out) - taken;
                    let says = crate::sc::stated(&body, &out);
                    if r.is_clean() && miss.abs() <= says + 2e-7 * taken {
                        continue;
                    }
                    format!("off {miss:+.3e}, stated {says:.3e}, clean {}", r.is_clean())
                }
            };
            wrong.push(format!("{ks:?} {a} {b} {proofs:?}: {text}"));
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}
