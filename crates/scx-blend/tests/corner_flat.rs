// Written for solidcorex. Apache-2.0.
//! Two picked edges of a narrow flat whose other faces meet at an angle are one corner (row
//! `PF3962`, ruled by the owner 12-14): rounded as one round tangent to both sides at the asked
//! radius, the flat taken and reported (`FeatureRemoved { Rounded }` and its record), against
//! the closed form: the body less the corner's `L r² (cot(θ/2) - (π - θ)/2)`, the sliver between
//! the flat and the corner inside what the round takes. The corner round runs up to the width
//! where the two rounds meet as one (`PF4029`); unequal radii round the corner at the larger,
//! the smaller pick named (`PF4027`); equal chamfers cut one chamfer set back from the flat's
//! own edges (`PF4028`). A flat wider than the bands takes two blends, as before. A flat
//! whose end edges are curves (a column under a dome or on a hump not running along the flat,
//! `PF4148`) is one corner too.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{
    BlendAsk, BlendOptions, Chamfer, ChamfersMeet, InsertError, RollWhy, Size, blend, blend_with,
};
use scx_boolean::{BooleanOp, boolean_with};
use scx_brep::op::{Cx, MergeFaces, Mm, NoTrace, NotHonoured, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_mass::{MassSpec, RelAccuracy, mass, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn prism(profile: &[[f64; 2]], h: f64) -> Brep {
    let doc = Document::default();
    let n = profile.len();
    let segs = (0..n)
        .map(|i| {
            let (a, b) = (profile[i], profile[(i + 1) % n]);
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    made::extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(h)), &doc)
        .unwrap()
        .body
}

fn edge_at(body: &Brep, q: Point3) -> EdgeId {
    let mut best = (f64::INFINITY, None);
    for e in body.edges() {
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            let d = (curve.point(interval.mid()) - q).length();
            if d < best.0 {
                best = (d, Some(e.id()));
            }
        }
    }
    best.1.unwrap()
}

fn vol(b: &Brep) -> f64 {
    let (mut s, mut budget) = (Scratch::new(), Budget::unlimited());
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut s,
        &mut budget,
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn corner_body(w: f64) -> Brep {
    prism(
        &[
            [0.0, 0.0],
            [10.0, 0.0],
            [10.0, 10.0 - w],
            [10.0 - w, 10.0],
            [0.0, 10.0],
        ],
        5.0,
    )
}

fn run(body: &Brep, asks: &[BlendAsk]) -> Result<scx_blend::Blended, InsertError> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend(body, asks, &mut cx)
}

/// [`run`] with one plane asked for where two chamfers overlap on the flat between them.
fn run_one_plane(body: &Brep, asks: &[BlendAsk]) -> Result<scx_blend::Blended, InsertError> {
    let opts = BlendOptions {
        chamfers_meet: ChamfersMeet::OnePlane,
        ..BlendOptions::default()
    };
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend_with(body, asks, &opts, &mut cx)
}

fn sound(b: &Brep) {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(b, &mut cx, scx_check::Scope::Full).unwrap();
    assert_eq!(report.class, scx_check::Class::Solid, "{report:?}");
}

fn close(a: f64, b: f64) {
    assert!((a - b).abs() <= 1e-9 * b.abs().max(1.0), "{a} != {b}");
}

fn rounded(got: &scx_blend::Blended) -> bool {
    got.done.report.warnings.iter().any(|w| {
        matches!(
            w.kind,
            WarningKind::FeatureRemoved {
                how: scx_brep::op::Removal::Rounded
            }
        )
    })
}

#[test]
fn a_flat_narrower_than_both_bands_is_one_corner_at_any_width() {
    // row PF3962: the corner cut back `c` = 0.1 and 0.25 along each side, the flat c sqrt 2
    // wide (each round's band on it is tan(22.5 deg) = 0.414 wide), gives the same quarter
    // round about (9, 9): the block less the sliver less 5 (1 - pi/4), the sliver inside
    for c in [0.1, 0.25] {
        let body = corner_body(c);
        let e1 = edge_at(&body, Point3::new(10.0, 10.0 - c, 2.5));
        let e2 = edge_at(&body, Point3::new(10.0 - c, 10.0, 2.5));
        let got = run(
            &body,
            &[BlendAsk {
                edges: vec![e1, e2],
                size: Size::Radius(mm(1.0)),
                section: Section::Circle,
            }],
        )
        .unwrap();
        sound(&got.done.body);
        close(
            vol(&got.done.body),
            500.0 - 5.0 * (1.0 - core::f64::consts::PI / 4.0),
        );
        assert!(rounded(&got));
        let removed = got.done.body.removed();
        let [r] = removed else { panic!("{removed:?}") };
        // the flat's area, and bound 0: the result is exact, so the mass is not widened
        close(r.area, 5.0 * c * 2.0_f64.sqrt());
        assert!(r.bound.abs() <= 0.0, "{r:?}");
        let (mut s, mut budget) = (Scratch::new(), Budget::unlimited());
        let m = mass(
            &got.done.body,
            &MassSpec::new(RelAccuracy::new(1e-12).unwrap()),
            &mut s,
            &mut budget,
            &Stop::new(),
        )
        .unwrap();
        assert!(m.removed.abs() <= 0.0, "{}", m.removed);
    }
    // cut back 0.3 and 0.45, the flats 0.42 and 0.64 are wider than either band but narrower
    // than the two together (0.83): the same corner (row PF4029; refused TooLarge before)
    for c in [0.3, 0.45] {
        let body = corner_body(c);
        let e1 = edge_at(&body, Point3::new(10.0, 10.0 - c, 2.5));
        let e2 = edge_at(&body, Point3::new(10.0 - c, 10.0, 2.5));
        let got = run(&body, &r1(vec![e1, e2])).unwrap();
        sound(&got.done.body);
        close(
            vol(&got.done.body),
            500.0 - 5.0 * (1.0 - core::f64::consts::PI / 4.0),
        );
        assert!(rounded(&got));
    }
}

#[test]
fn two_asks_of_one_radius_round_the_corner_as_one() {
    // the two edges in two asks of the same radius: the same corner, the round's face made
    // for the first ask
    let body = corner_body(1e-4);
    let e1 = edge_at(&body, Point3::new(10.0, 9.9999, 2.5));
    let e2 = edge_at(&body, Point3::new(9.9999, 10.0, 2.5));
    let ask = |e: EdgeId| BlendAsk {
        edges: vec![e],
        size: Size::Radius(mm(1.0)),
        section: Section::Circle,
    };
    let got = run(&body, &[ask(e2), ask(e1)]).unwrap();
    sound(&got.done.body);
    close(
        vol(&got.done.body),
        500.0 - 5.0 * (1.0 - core::f64::consts::PI / 4.0),
    );
    assert!(
        got.made.iter().all(|m| m.ask() == 0 && m.edge() == e2),
        "{:?}",
        got.made
    );
}

#[test]
fn a_flat_at_an_acute_corner_is_rounded_across_it() {
    // a 60 degree corner: the prism (0,0), (10,0), its apex at 60 degrees broken by a flat
    // 0.05 wide; the round r = 1 tangent to both sides takes r^2 (cot 30 - (pi - pi/3) / 2)
    // of section off the sharp triangle along the height 5
    let s3 = 3.0_f64.sqrt();
    let apex = [5.0, 5.0 * s3];
    let w = 0.05;
    // points w / 2 down each side from the apex, a flat between them square to the bisector
    let down = |to: [f64; 2]| {
        let (dx, dy) = (to[0] - apex[0], to[1] - apex[1]);
        let l = (dx * dx + dy * dy).sqrt();
        [apex[0] + dx / l * w, apex[1] + dy / l * w]
    };
    let (pa, pb) = (down([10.0, 0.0]), down([0.0, 0.0]));
    let body = prism(&[[0.0, 0.0], [10.0, 0.0], pa, pb], 5.0);
    let mid = |p: [f64; 2]| Point3::new(p[0], p[1], 2.5);
    let e1 = edge_at(&body, mid(pa));
    let e2 = edge_at(&body, mid(pb));
    let got = run(
        &body,
        &[BlendAsk {
            edges: vec![e1, e2],
            size: Size::Radius(mm(1.0)),
            section: Section::Circle,
        }],
    )
    .unwrap();
    sound(&got.done.body);
    let tri = 0.5 * 10.0 * 5.0 * s3 * 5.0;
    let corner = s3 - core::f64::consts::PI / 3.0;
    close(vol(&got.done.body), tri - 5.0 * corner);
    assert!(rounded(&got));
}

/// The 10 x 10 x 5 block with its corner cut back `c1` along `x = 10` and `c2` along
/// `y = 10`, and the flat's edges on those faces.
fn cut_block(c1: f64, c2: f64) -> (Brep, [EdgeId; 2]) {
    let body = prism(
        &[
            [0.0, 0.0],
            [10.0, 0.0],
            [10.0, 10.0 - c1],
            [10.0 - c2, 10.0],
            [0.0, 10.0],
        ],
        5.0,
    );
    let e1 = edge_at(&body, Point3::new(10.0, 10.0 - c1, 2.5));
    let e2 = edge_at(&body, Point3::new(10.0 - c2, 10.0, 2.5));
    (body, [e1, e2])
}

fn one_each(edges: [EdgeId; 2], sizes: [Size; 2], section: Section) -> Vec<BlendAsk> {
    edges
        .into_iter()
        .zip(sizes)
        .map(|(e, size)| BlendAsk {
            edges: vec![e],
            size,
            section,
        })
        .collect()
}

/// The isosceles wedge on a base 10 wide, its apex angle `theta`, the apex broken by a flat
/// `w` wide square to the bisector, 5 long; its two flat edges and the sharp wedge's volume.
fn wedge(theta: f64, w: f64) -> (Brep, [EdgeId; 2], f64) {
    let h = 5.0 / fmath::tan(theta / 2.0);
    let s = w / (2.0 * fmath::sin(theta / 2.0));
    let down = |x: f64| {
        let l = fmath::hypot(x, -h);
        [x / l * s, h - h / l * s]
    };
    let (pa, pb) = (down(5.0), down(-5.0));
    let body = prism(&[[-5.0, 0.0], [5.0, 0.0], pa, pb], 5.0);
    let e1 = edge_at(&body, Point3::new(pa[0], pa[1], 2.5));
    let e2 = edge_at(&body, Point3::new(pb[0], pb[1], 2.5));
    (body, [e1, e2], 5.0 * h * 5.0)
}

/// The closed forms at the wedge of apex `theta` with its flat `w` wide, both flat edges
/// rounded `r`, length 5: one corner round (the sharp wedge less `r² (cot(θ/2) - (π - θ)/2)`),
/// and two rounds (less the sliver and two of `r² (tan(α/2) - α/2)`, `α = (π - θ)/2` each
/// edge's turn).
fn wedge_truths(theta: f64, w: f64, r: f64, sharp: f64) -> [f64; 2] {
    let pi = core::f64::consts::PI;
    let a = (pi - theta) / 2.0;
    let one = sharp - 5.0 * r * r * (1.0 / fmath::tan(theta / 2.0) - a);
    let sliver = w * w / (4.0 * fmath::tan(theta / 2.0));
    let two = sharp - 5.0 * sliver - 2.0 * 5.0 * r * r * (fmath::tan(a / 2.0) - a / 2.0);
    [one, two]
}

#[test]
fn the_corner_round_runs_on_until_the_two_rounds_meet_as_one() {
    // row PF4029 (the owner's 12-14 Q3): both edges of a flat rounded r = 1 at a wedge of
    // apex θ; the two rounds' bands, tan(α/2) each, meet at w2 = 2 tan(α/2) (0.83 at 90
    // degrees). Under w2 one corner round, the flat taken; past it two rounds. At w2 the two
    // closed forms are one body (tan α (1 - t²) = 2t, t = tan(α/2)): no jump, no refused width
    for deg in [30.0_f64, 60.0, 90.0, 120.0, 150.0] {
        let theta = deg.to_radians();
        let w2 = 2.0 * fmath::tan((core::f64::consts::PI - theta) / 4.0);
        let (_, _, sharp) = wedge(theta, w2);
        let [one, two] = wedge_truths(theta, w2, 1.0, sharp);
        close(one, two);
        for f in [0.02, 0.6, 0.99, 1.01, 1.2] {
            let w = f * w2;
            let (body, [e1, e2], sharp) = wedge(theta, w);
            let got = run(&body, &r1(vec![e1, e2])).unwrap();
            sound(&got.done.body);
            let [one, two] = wedge_truths(theta, w, 1.0, sharp);
            assert_eq!(rounded(&got), f < 1.0, "{deg} {f}");
            close(vol(&got.done.body), if f < 1.0 { one } else { two });
        }
    }
}

#[test]
fn unequal_radii_on_a_narrow_flat_round_the_corner_at_the_larger() {
    // row PF4027 (the owner's 12-14 Q1): rounds of two radii on the two edges of a narrow
    // flat, whose bands overlap on it, round the corner once at the larger radius R (the
    // block less 5 R² (1 - π/4)); the smaller pick is named with the radius asked and built,
    // and the made round answers for the larger pick
    let pi = core::f64::consts::PI;
    for (ra, rb) in [(1.0, 1.2), (1.5, 1.2), (1.5, 1.5001)] {
        for c in [1e-4, 0.1, 0.5] {
            let (body, [e1, e2]) = cut_block(c, c);
            let asks = one_each(
                [e1, e2],
                [Size::Radius(mm(ra)), Size::Radius(mm(rb))],
                Section::Circle,
            );
            let got = run(&body, &asks).unwrap();
            sound(&got.done.body);
            let big = ra.max(rb);
            close(
                vol(&got.done.body),
                500.0 - 5.0 * big * big * (1.0 - pi / 4.0),
            );
            assert!(rounded(&got));
            let (small, large, asked) = if ra < rb { (e1, e2, ra) } else { (e2, e1, rb) };
            let named: Vec<_> = got
                .done
                .report
                .warnings
                .iter()
                .filter(|w| matches!(w.kind, WarningKind::PickNotHonoured { .. }))
                .collect();
            let [w] = named.as_slice() else {
                panic!("{named:?}")
            };
            assert_eq!(w.entity, scx_brep::Entity::Edge(small));
            assert_eq!(
                w.kind,
                WarningKind::PickNotHonoured {
                    why: NotHonoured::CornerAtLarger {
                        by: large,
                        asked: Mm::new(asked),
                        built: Mm::new(big),
                    }
                }
            );
            assert!(got.made.iter().all(|m| m.edge() == large), "{:?}", got.made);
        }
    }
    // a flat 1.13 wide (cut back 0.8) fits rounds 1 and 1.2 side by side (bands 0.41 and
    // 0.50): two rounds, as asked, nothing named
    let c: f64 = 0.8;
    let (body, [e1, e2]) = cut_block(c, c);
    let asks = one_each(
        [e1, e2],
        [Size::Radius(mm(1.0)), Size::Radius(mm(1.2))],
        Section::Circle,
    );
    let got = run(&body, &asks).unwrap();
    sound(&got.done.body);
    assert!(!rounded(&got));
    let t = fmath::tan(pi / 8.0);
    close(
        vol(&got.done.body),
        500.0 - 5.0 * c * c / 2.0 - 5.0 * (1.0 + 1.44) * (t - pi / 8.0),
    );
}

#[test]
fn equal_chamfers_on_a_narrow_flat_set_back_from_its_edges() {
    // row PF4028, asked for since PF8849 (Brett D159): chamfers d on both edges of a flat
    // narrower than 2d cut, under `ChamfersMeet::OnePlane`, one chamfer across the corner, d back from the flat's own edges
    // along each side: the block less the triangle with legs c1 + d and c2 + d
    for (c1, c2, d) in [
        (1e-4, 1e-4, 1.0),
        (0.3, 0.3, 1.0),
        (1.2, 1.2, 1.25),
        (0.02, 0.2, 1.0),
    ] {
        let (body, [e1, e2]) = cut_block(c1, c2);
        let got = run_one_plane(
            &body,
            &[BlendAsk {
                edges: vec![e1, e2],
                size: Size::Chamfer(Chamfer::Equal(mm(d))),
                section: Section::Chord,
            }],
        )
        .unwrap();
        sound(&got.done.body);
        close(vol(&got.done.body), 500.0 - 5.0 * (c1 + d) * (c2 + d) / 2.0);
        assert!(rounded(&got));
        assert!(got.made.iter().all(|m| m.edge() == e1), "{:?}", got.made);
    }
    // a flat 2.12 wide (cut back 1.5) fits chamfers 1 side by side: two chamfers, as asked
    let c: f64 = 1.5;
    let (body, [e1, e2]) = cut_block(c, c);
    let got = run_one_plane(
        &body,
        &[BlendAsk {
            edges: vec![e1, e2],
            size: Size::Chamfer(Chamfer::Equal(mm(1.0))),
            section: Section::Chord,
        }],
    )
    .unwrap();
    sound(&got.done.body);
    assert!(!rounded(&got));
    let each = 0.5 * fmath::sin(3.0 * core::f64::consts::PI / 4.0);
    close(
        vol(&got.done.body),
        500.0 - 5.0 * c * c / 2.0 - 2.0 * 5.0 * each,
    );
}

#[test]
fn mixed_or_unequal_chamfer_picks_on_a_narrow_flat_are_not_one_corner() {
    // a round on one edge and a chamfer on the other, or chamfers of two setbacks: no one
    // corner blend is meant; answered as before (no flat taken)
    let (body, [e1, e2]) = cut_block(1e-4, 1e-4);
    let mixed = [
        BlendAsk {
            edges: vec![e1],
            size: Size::Radius(mm(1.0)),
            section: Section::Circle,
        },
        BlendAsk {
            edges: vec![e2],
            size: Size::Chamfer(Chamfer::Equal(mm(1.0))),
            section: Section::Chord,
        },
    ];
    let unequal = one_each(
        [e1, e2],
        [
            Size::Chamfer(Chamfer::Equal(mm(1.0))),
            Size::Chamfer(Chamfer::Equal(mm(1.2))),
        ],
        Section::Chord,
    );
    for asks in [mixed.to_vec(), unequal] {
        let got = run(&body, &asks);
        assert!(got.as_ref().is_err() || !rounded(got.as_ref().unwrap()));
    }
}

/// A rib 5 tall on a 20 x 5 base, its walls drafted `draft` degrees each and its top `top`
/// wide, and its two top edges.
fn rib(top: f64, draft: f64) -> (Brep, [EdgeId; 2]) {
    let t = fmath::tan(draft.to_radians());
    let (half_top, half_bot) = (top / 2.0, top / 2.0 + 5.0 * t);
    let body = prism(
        &[
            [-10.0, 0.0],
            [10.0, 0.0],
            [10.0, 5.0],
            [half_bot, 5.0],
            [half_top, 10.0],
            [-half_top, 10.0],
            [-half_bot, 5.0],
            [-10.0, 5.0],
        ],
        5.0,
    );
    let e1 = edge_at(&body, Point3::new(half_top, 10.0, 2.5));
    let e2 = edge_at(&body, Point3::new(-half_top, 10.0, 2.5));
    (body, [e1, e2])
}

fn r1(edges: Vec<EdgeId>) -> [BlendAsk; 1] {
    [BlendAsk {
        edges,
        size: Size::Radius(mm(1.0)),
        section: Section::Circle,
    }]
}

fn interacts(got: &Result<scx_blend::Blended, InsertError>) -> bool {
    matches!(
        got,
        Err(InsertError::Unrolled {
            why: RollWhy::Interacts { .. },
            ..
        })
    )
}

#[test]
fn a_rib_whose_walls_meet_within_reach_is_rounded_as_its_pointed_twin() {
    // row PF3962 (12-14): a 0.5 top on walls drafted 10 or 30 degrees; the walls meet 1.42 or
    // 0.43 above the top and the round's feet (r cot(draft) down from there) lie on the walls,
    // so the top is one corner with them: the result is the pointed rib's own R1 round
    for draft in [10.0_f64, 30.0] {
        let (body, [e1, e2]) = rib(0.5, draft);
        let got = run(&body, &r1(vec![e1, e2])).unwrap();
        sound(&got.done.body);
        assert!(rounded(&got));
        // the pointed twin, its apex rounded directly
        let t = fmath::tan(draft.to_radians());
        let (half_bot, apex) = (0.25 + 5.0 * t, 10.0 + 0.25 / t);
        let sharp = prism(
            &[
                [-10.0, 0.0],
                [10.0, 0.0],
                [10.0, 5.0],
                [half_bot, 5.0],
                [0.0, apex],
                [-half_bot, 5.0],
                [-10.0, 5.0],
            ],
            5.0,
        );
        let e = edge_at(&sharp, Point3::new(0.0, apex, 2.5));
        let twin = run(&sharp, &r1(vec![e])).unwrap();
        close(vol(&got.done.body), vol(&twin.done.body));
    }
}

#[test]
fn a_rib_whose_walls_meet_past_the_body_answers_as_before() {
    // row PF3962 (12-14): walls drafted 1 degree meet 14.3 above the 0.5 top, and the round's
    // feet would lie 57 mm down them, past the walls: not one corner. The rounds answer as
    // before (Interacts), the top not deleted first
    let (body, [e1, e2]) = rib(0.5, 1.0);
    let got = run(&body, &r1(vec![e1, e2]));
    assert!(interacts(&got), "{got:?}");
}

/// A block `w` x 3 x 5 whose corner at (`w`, 3) is broken by a 0.1 flat, both the flat's edges asked `R4`.
fn broken_corner(w: f64) -> Result<scx_blend::Blended, InsertError> {
    let c = 0.1;
    let body = prism(
        &[[0.0, 0.0], [w, 0.0], [w, 3.0 - c], [w - c, 3.0], [0.0, 3.0]],
        5.0,
    );
    let e1 = edge_at(&body, Point3::new(w, 3.0 - c, 2.5));
    let e2 = edge_at(&body, Point3::new(w - c, 3.0, 2.5));
    run(&body, &r4(vec![e1, e2]))
}

fn r4(edges: Vec<EdgeId>) -> [BlendAsk; 1] {
    [BlendAsk {
        edges,
        size: Size::Radius(mm(4.0)),
        section: Section::Circle,
    }]
}

#[test]
fn a_round_wider_than_one_side_face_rests_on_its_far_edge() {
    // row PF3962 (12-14) refused this: the round's foot lies 4 from the corner, past the 2.9 side
    // face. Row PF13149 (12-31): a round wider than its face keeps the face's far edge (D123, younger
    // than that refusal), and one round goes over a narrow flat, so it is the round the block gets
    // without the flat. Its axis is 4 under the top and 4 from the far edge at (10, 0)
    let got = broken_corner(10.0).unwrap();
    let along = 15f64.sqrt();
    let half = fmath::asin(24f64.sqrt() / 8.0);
    let segment = 8.0 * (2.0 * half - fmath::sin(2.0 * half));
    let by_hand = 150.0 - 5.0 * (1.5 * along - segment);
    assert!((by_hand - 134.947_434).abs() < 1e-6, "{by_hand}");
    close(vol(&got.done.body), by_hand);
    sound(&got.done.body);
    assert!(rounded(&got));
    let sharp = prism(&[[0.0, 0.0], [10.0, 0.0], [10.0, 3.0], [0.0, 3.0]], 5.0);
    let e = edge_at(&sharp, Point3::new(10.0, 3.0, 2.5));
    let twin = run(&sharp, &r4(vec![e])).unwrap();
    close(vol(&got.done.body), vol(&twin.done.body));
}

#[test]
fn a_round_wider_than_both_side_faces_answers_as_before() {
    // rows PF3962 and PF13149: both side faces are 2.9 wide, so a ball of 4 would need the far edges of
    // both: not one corner, answered as before (Interacts)
    let got = broken_corner(3.0);
    assert!(interacts(&got), "{got:?}");
}

/// `body` less everything past the plane through `o` with normal `n` (a slab 50 thick on the
/// normal's side).
fn cut_past(body: &Brep, o: Point3, n: Vec3) -> Brep {
    let doc = Document::default();
    let square = [
        [-100.0, -100.0],
        [100.0, -100.0],
        [100.0, 100.0],
        [-100.0, 100.0],
    ];
    let segs = (0..4)
        .map(|i| {
            let (a, b) = (square[i], square[(i + 1) % 4]);
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let frame = Frame::new(o, n, Vec3::new(1.0, 0.0, 0.0)).unwrap();
    let slab = made::extrude(&region, &frame, Span::new(mm(0.0), mm(50.0)), &doc)
        .unwrap()
        .body;
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean_with(
        body,
        &slab,
        BooleanOp::Subtract,
        MergeFaces::AcrossOperandEdges,
        &mut cx,
    )
    .unwrap()
    .body
}

#[test]
fn a_corner_whose_ends_slope_is_rounded_as_its_pointed_twin() {
    // row PF4057: the 10 x 10 x 5 block's corner cut back 0.1 or 0.3, its top cut by a plane
    // falling away from the flat along both sides (and, once, its bottom too): the top's
    // edges on the side faces run into the strip between the flat's edges and the round's
    // feet. The round runs out through the end faces as the pointed twin's does: the same
    // body as the sharp block cut alike with its corner rounded at the larger radius, Full
    // clean, the flat reported gone, the record the trapezoid's area
    let top = (Point3::new(10.0, 10.0, 4.0), Vec3::new(-0.15, -0.1, 1.0));
    let bottom = (Point3::new(10.0, 10.0, 1.0), Vec3::new(-0.1, 0.2, -1.0));
    let z_top = |x: f64, y: f64| 4.0 + 0.15 * (x - 10.0) + 0.1 * (y - 10.0);
    for (c, [ra, rb], both) in [
        (0.1, [1.0, 1.0], false),
        (0.3, [1.0, 1.0], false),
        (0.3, [1.0, 1.5], false),
        (0.3, [1.0, 1.0], true),
    ] {
        let cut = |b: Brep| {
            let b = cut_past(&b, top.0, top.1);
            if both {
                cut_past(&b, bottom.0, bottom.1)
            } else {
                b
            }
        };
        let (body, [e1, e2]) = {
            let body = cut(corner_body(c));
            let mid = |x: f64, y: f64| Point3::new(x, y, z_top(x, y) / 2.0 + 0.5);
            let e1 = edge_at(&body, mid(10.0, 10.0 - c));
            let e2 = edge_at(&body, mid(10.0 - c, 10.0));
            (body, [e1, e2])
        };
        let got = run(
            &body,
            &one_each(
                [e1, e2],
                [Size::Radius(mm(ra)), Size::Radius(mm(rb))],
                Section::Circle,
            ),
        )
        .unwrap();
        sound(&got.done.body);
        assert!(rounded(&got), "c {c} r {ra}/{rb}");
        let twin = cut(prism(
            &[[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0]],
            5.0,
        ));
        let k = edge_at(&twin, Point3::new(10.0, 10.0, 2.0));
        let sharp = run(
            &twin,
            &[BlendAsk {
                edges: vec![k],
                size: Size::Radius(mm(ra.max(rb))),
                section: Section::Circle,
            }],
        )
        .unwrap();
        close(vol(&got.done.body), vol(&sharp.done.body));
        let removed = got.done.body.removed();
        let [r] = removed else { panic!("{removed:?}") };
        let flat = |z0: f64, z1: f64| z1 - z0;
        let len = |x: f64, y: f64| {
            let lo = if both {
                1.0 - 0.1 * (x - 10.0) + 0.2 * (y - 10.0)
            } else {
                0.0
            };
            flat(lo, z_top(x, y))
        };
        close(
            r.area,
            c * 2.0_f64.sqrt() * (len(10.0, 10.0 - c) + len(10.0 - c, 10.0)) / 2.0,
        );
    }
}

#[test]
fn a_corner_whose_top_rises_away_from_the_flat_is_rounded_as_its_pointed_twin() {
    // row PF4140: the 10 x 10 x 5 block's corner cut back 0.3 (and once 0.1), its top cut by
    // a plane rising away from the flat along both sides (and, once, its bottom too). Deleting
    // the flat, the two sides meet at the sharp corner and the top and the bottom only far
    // past it, beyond the sides' meet: both pairs close, and the one the spokes meet first
    // is the corner (main refused `Ambiguous`). Rounds, and equal chamfers asked as one plane,
    // build the pointed twin's body, Full clean
    let top = (Point3::new(10.0, 10.0, 4.0), Vec3::new(0.15, 0.1, 1.0));
    let bottom = (Point3::new(10.0, 10.0, 1.0), Vec3::new(-0.1, 0.2, -1.0));
    let z_top = |x: f64, y: f64| 4.0 - 0.15 * (x - 10.0) - 0.1 * (y - 10.0);
    for (c, size, both) in [
        (0.3, [Size::Radius(mm(1.0)), Size::Radius(mm(1.0))], false),
        (0.1, [Size::Radius(mm(1.0)), Size::Radius(mm(1.0))], false),
        (0.3, [Size::Radius(mm(1.0)), Size::Radius(mm(1.5))], false),
        (0.3, [Size::Radius(mm(1.0)), Size::Radius(mm(1.0))], true),
        (
            0.3,
            [
                Size::Chamfer(Chamfer::Equal(mm(1.0))),
                Size::Chamfer(Chamfer::Equal(mm(1.0))),
            ],
            false,
        ),
    ] {
        let label = format!("c {c} {size:?} both {both}");
        let cut = |b: Brep| {
            let b = cut_past(&b, top.0, top.1);
            if both {
                cut_past(&b, bottom.0, bottom.1)
            } else {
                b
            }
        };
        let body = cut(corner_body(c));
        let mid = |x: f64, y: f64| Point3::new(x, y, z_top(x, y) / 2.0 + 0.5);
        let e1 = edge_at(&body, mid(10.0, 10.0 - c));
        let e2 = edge_at(&body, mid(10.0 - c, 10.0));
        let (asks, twin_size) = match size {
            [Size::Chamfer(_), _] => (
                vec![BlendAsk {
                    edges: vec![e1, e2],
                    size: Size::Chamfer(Chamfer::Equal(mm(1.0))),
                    section: Section::Chord,
                }],
                // set back from the flat's own edges: c + d from the sharp corner
                Size::Chamfer(Chamfer::Equal(mm(c + 1.0))),
            ),
            [Size::Radius(ra), Size::Radius(rb)] => (
                one_each([e1, e2], size, Section::Circle),
                Size::Radius(mm(ra.mm().max(rb.mm()))),
            ),
            _ => unreachable!(),
        };
        let got = run_one_plane(&body, &asks).unwrap_or_else(|e| panic!("{label}: {e:?}"));
        sound(&got.done.body);
        assert!(!got.done.body.removed().is_empty(), "{label}");
        let twin = cut(prism(
            &[[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0]],
            5.0,
        ));
        let k = edge_at(&twin, Point3::new(10.0, 10.0, 2.0));
        let section = match twin_size {
            Size::Chamfer(_) => Section::Chord,
            _ => Section::Circle,
        };
        let sharp = run(
            &twin,
            &[BlendAsk {
                edges: vec![k],
                size: twin_size,
                section,
            }],
        )
        .unwrap();
        close(vol(&got.done.body), vol(&sharp.done.body));
    }
}

/// The C-shaped plate of a spike under an arm: an arm 30 x 5 at `y` 25..30, joined at
/// `x` 25..30 to the base `y` 0..`top - 6`, with a spike of apex angle `theta` rising from the
/// base to a flat `w` wide at `y = top`, centred at `x` 12; 5 thick; the flat's two edges and
/// the plate's section area.
fn spike_plate(theta: f64, w: f64, top: f64) -> (Brep, [EdgeId; 2], f64) {
    let t = fmath::tan(theta / 2.0);
    let half = |y: f64| w / 2.0 + (top - y) * t;
    let foot = top - 6.0;
    let poly = [
        [0.0, 0.0],
        [30.0, 0.0],
        [30.0, 30.0],
        [0.0, 30.0],
        [0.0, 25.0],
        [25.0, 25.0],
        [25.0, foot],
        [12.0 + half(foot), foot],
        [12.0 + w / 2.0, top],
        [12.0 - w / 2.0, top],
        [12.0 - half(foot), foot],
        [0.0, foot],
    ];
    let area = (0..poly.len())
        .map(|i| {
            let (a, b) = (poly[i], poly[(i + 1) % poly.len()]);
            a[0] * b[1] - a[1] * b[0]
        })
        .sum::<f64>()
        / 2.0;
    let body = prism(&poly, 5.0);
    let e1 = edge_at(&body, Point3::new(12.0 + w / 2.0, top, 2.5));
    let e2 = edge_at(&body, Point3::new(12.0 - w / 2.0, top, 2.5));
    (body, [e1, e2], area)
}

#[test]
fn a_corner_pointing_into_another_arm_is_rounded_short_of_it() {
    // row PF4058: a 45 degree spike's 0.7 flat, its virtual corner 0.845 past the flat. Under
    // an arm 1.0 away the corner is clear: one round across it, the plate plus the sliver
    // less 5 r² (cot(θ/2) - (π - θ)/2). Under an arm 0.3 away the corner lies inside the arm,
    // so the flat's deletion cannot close it: the round is cut out of the body as it was (row
    // PF7422), the same round, and the arm across the gap is not touched
    let theta = 45.0_f64.to_radians();
    let (body, [e1, e2], area) = spike_plate(theta, 0.7, 24.0);
    let got = run(&body, &r1(vec![e1, e2])).unwrap();
    sound(&got.done.body);
    assert!(rounded(&got));
    let depth = 0.35 / fmath::tan(theta / 2.0);
    let corner = 1.0 / fmath::tan(theta / 2.0) - (core::f64::consts::PI - theta) / 2.0;
    close(vol(&got.done.body), 5.0 * (area + 0.35 * depth - corner));
    let (body, [e1, e2], area) = spike_plate(theta, 0.7, 24.7);
    let got = run(&body, &r1(vec![e1, e2])).unwrap();
    sound(&got.done.body);
    assert!(rounded(&got));
    close(vol(&got.done.body), 5.0 * (area + 0.35 * depth - corner));
    // the corner one and two zones inside the arm: the arm's face reaches into the sliver no
    // deeper than the deletion's section tolerance (twice the resolution), which it closes
    // the corner over, so the corner builds as on main (fix round 4: two zones in at 90
    // degrees declined to TooLarge)
    for theta in [45.0_f64.to_radians(), 90.0_f64.to_radians()] {
        let depth = 0.35 / fmath::tan(theta / 2.0);
        let zone = Document::default().resolution().zone().mm();
        for inside in [zone, 2.0 * zone] {
            let (body, [e1, e2], area) = spike_plate(theta, 0.7, 25.0 - depth + inside);
            let got = run(&body, &r1(vec![e1, e2])).unwrap();
            sound(&got.done.body);
            assert!(rounded(&got));
            let corner = 1.0 / fmath::tan(theta / 2.0) - (core::f64::consts::PI - theta) / 2.0;
            close(vol(&got.done.body), 5.0 * (area + 0.35 * depth - corner));
        }
    }
}

/// `profile` extruded in `frame` from `z0` to `z1`.
fn prism_in(frame: &Frame, profile: &[[f64; 2]], z0: f64, z1: f64) -> Brep {
    let doc = Document::default();
    let n = profile.len();
    let segs = (0..n)
        .map(|i| {
            let (a, b) = (profile[i], profile[(i + 1) % n]);
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    made::extrude(&region, frame, Span::new(mm(z0), mm(z1)), &doc)
        .unwrap()
        .body
}

fn boolean(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean_with(a, b, op, MergeFaces::AcrossOperandEdges, &mut cx)
        .unwrap()
        .body
}

/// The 10 x 10 corner block cut back `c` (or sharp, `c` 0), up to `z` 5, standing on a
/// 20 x 20 slab whose top is the plane through (10, 10, 0) with upward normal `base`; its top
/// cut by the plane through (10, 10, 4) with normal (-0.15, -0.1, 1) where `down`.
fn on_base(c: f64, base: Vec3, down: bool) -> Brep {
    let profile: Vec<[f64; 2]> = if c > 0.0 {
        vec![
            [0.0, 0.0],
            [10.0, 0.0],
            [10.0, 10.0 - c],
            [10.0 - c, 10.0],
            [0.0, 10.0],
        ]
    } else {
        vec![[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0]]
    };
    let column = prism_in(&Frame::WORLD, &profile, -5.0, 5.0);
    let slab = prism_in(
        &Frame::WORLD,
        &[[-5.0, -5.0], [15.0, -5.0], [15.0, 15.0], [-5.0, 15.0]],
        -8.0,
        3.0,
    );
    let slab = cut_past(&slab, Point3::new(10.0, 10.0, 0.0), base);
    let body = boolean(&column, &slab, BooleanOp::Union);
    if down {
        cut_past(
            &body,
            Point3::new(10.0, 10.0, 4.0),
            Vec3::new(-0.15, -0.1, 1.0),
        )
    } else {
        body
    }
}

#[test]
fn a_corner_standing_on_a_base_is_rounded_as_its_pointed_twin() {
    // the flat's bottom end is the top of a base the column stands on (a concave end): the
    // sliver keeps the base's side of its plane, square to the edges or not. On a level base,
    // and on one sloping a little in any direction, the corner closes on it and builds the
    // pointed twin's body, square top or falling (fix round 4: a slope of 1e-5 rad sent
    // R1/1.5 down the normal path to a silent wrong body)
    let at = |body: &Brep, x: f64, y: f64| edge_at(body, Point3::new(x, y, 1.5));
    let level = Vec3::new(0.0, 0.0, 1.0);
    let tilt = |a: f64, d: [f64; 2]| {
        let (l, t) = (fmath::hypot(d[0], d[1]), fmath::tan(a));
        Vec3::new(t * d[0] / l, t * d[1] / l, 1.0)
    };
    let mut bases = vec![(level, false), (level, true)];
    for d in [[1.0, 1.0], [-1.0, -1.0], [1.0, -1.0], [1.0, 0.0]] {
        for a in [1e-5, 0.02] {
            bases.push((tilt(a, d), false));
        }
    }
    for (base, down) in bases {
        for [ra, rb] in [[1.0, 1.0], [1.0, 1.5]] {
            let body = on_base(0.3, base, down);
            let edges = [at(&body, 10.0, 9.7), at(&body, 9.7, 10.0)];
            let got = run(
                &body,
                &one_each(
                    edges,
                    [Size::Radius(mm(ra)), Size::Radius(mm(rb))],
                    Section::Circle,
                ),
            )
            .unwrap();
            sound(&got.done.body);
            assert!(rounded(&got), "base {base:?} r {ra}/{rb} down {down}");
            let twin = on_base(0.0, base, down);
            let k = at(&twin, 10.0, 10.0);
            let sharp = run(
                &twin,
                &[BlendAsk {
                    edges: vec![k],
                    size: Size::Radius(mm(ra.max(rb))),
                    section: Section::Circle,
                }],
            )
            .unwrap();
            close(vol(&got.done.body), vol(&sharp.done.body));
        }
    }
    // a steep base (0.18 rad): the corner closes on it, or the deletion's patches run into it
    // and it refuses by name (as main from about 0.1 rad where it reads the corner); never the
    // silent normal path
    for base in [Vec3::new(0.15, 0.1, 1.0), Vec3::new(-0.15, -0.1, 1.0)] {
        let body = on_base(0.3, base, false);
        let edges = [at(&body, 10.0, 9.7), at(&body, 9.7, 10.0)];
        let got = run(
            &body,
            &one_each(
                edges,
                [Size::Radius(mm(1.0)), Size::Radius(mm(1.0))],
                Section::Circle,
            ),
        );
        match got {
            Err(InsertError::FlatCorner { .. }) => {}
            Ok(got) => {
                sound(&got.done.body);
                assert!(rounded(&got), "base {base:?}");
                let twin = on_base(0.0, base, false);
                let k = at(&twin, 10.0, 10.0);
                let sharp = run(&twin, &r1(vec![k])).unwrap();
                close(vol(&got.done.body), vol(&sharp.done.body));
            }
            Err(e) => panic!("base {base:?}: {e:?}"),
        }
    }
}

/// The 10 x 10 corner block cut back `c` (or sharp, `c` 0), from `z` -5 to 5, standing on a
/// 20 x 20 slab (`z` -8 to 3) whose top is a cylinder of radius `r` about the line through
/// the corner square to its bisector: a hump (the slab within the cylinder below), or a trough
/// (the cylinder above taken out), its top or bottom at `z` 0 under the corner.
fn on_curve(c: f64, r: f64, hump: bool) -> Brep {
    let doc = Document::default();
    let profile: Vec<[f64; 2]> = if c > 0.0 {
        vec![
            [0.0, 0.0],
            [10.0, 0.0],
            [10.0, 10.0 - c],
            [10.0 - c, 10.0],
            [0.0, 10.0],
        ]
    } else {
        vec![[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0]]
    };
    let column = prism_in(&Frame::WORLD, &profile, -5.0, 5.0);
    let slab = prism_in(
        &Frame::WORLD,
        &[[-10.0, -10.0], [30.0, -10.0], [30.0, 30.0], [-10.0, 30.0]],
        -8.0,
        3.0,
    );
    let dir = Vec3::new(1.0, -1.0, 0.0) / 2.0_f64.sqrt();
    let z = if hump { -r } else { r };
    // the cylinder's seam away from the base's top (below a hump, above a trough)
    let axis = Frame::new(
        Point3::new(10.0, 10.0, z) - dir * 40.0,
        dir,
        Vec3::new(0.0, 0.0, if hump { -1.0 } else { 1.0 }),
    )
    .unwrap();
    let cyl = made::cylinder(&axis, mm(r), mm(80.0), &doc).unwrap().body;
    let slab = if hump {
        boolean(&slab, &cyl, BooleanOp::Intersect)
    } else {
        boolean(&slab, &cyl, BooleanOp::Subtract)
    };
    boolean(&column, &slab, BooleanOp::Union)
}

#[test]
fn a_corner_on_a_hump_is_rounded_and_one_in_a_trough_answers_as_before() {
    // a curved base the column stands on: on a hump the corner closes on it as on a level
    // base (the pointed twin's body); in a trough bending up toward the flat the deletion's
    // patches would run into the base it rises to (`PatchIntersectsFace` at R 8 to 25), so the
    // read declines and the picks are answered as on main, never a FlatCorner refusal
    let at = |body: &Brep, x: f64, y: f64| edge_at(body, Point3::new(x, y, 1.5));
    let body = on_curve(0.3, 20.0, true);
    let edges = [at(&body, 10.0, 9.7), at(&body, 9.7, 10.0)];
    let asks = one_each(
        edges,
        [Size::Radius(mm(1.0)), Size::Radius(mm(1.0))],
        Section::Circle,
    );
    let got = run(&body, &asks).map_err(|e| format!("{e:?}")).unwrap();
    sound(&got.done.body);
    assert!(rounded(&got));
    let twin = on_curve(0.0, 20.0, true);
    let k = at(&twin, 10.0, 10.0);
    let sharp = run(&twin, &r1(vec![k])).unwrap();
    close(vol(&got.done.body), vol(&sharp.done.body));
    let body = on_curve(0.3, 10.0, false);
    let edges = [at(&body, 10.0, 9.7), at(&body, 9.7, 10.0)];
    let got = run(
        &body,
        &one_each(
            edges,
            [Size::Radius(mm(1.0)), Size::Radius(mm(1.5))],
            Section::Circle,
        ),
    );
    assert!(
        !matches!(got, Err(InsertError::FlatCorner { .. })),
        "{got:?}"
    );
    assert!(got.as_ref().map_or(true, |g| !rounded(g)), "{got:?}");
}

#[test]
fn a_hole_inside_the_round_reads_alike_in_any_frame() {
    // a vertical hole r 0.1 inside the round's region (0.42 in from the corner along the
    // bisector, past the flat, short of the arc), clear of the sliver: the read sees it clear
    // wherever the part stands, so the corner builds the same body in the world frame and far
    // out turned; the hole is taken with the round, so the body is the unholed block's
    let far = Frame::new(
        Point3::new(5.0e3, -8.0e3, 3.0e3),
        Vec3::new(0.3, -0.5, 0.81),
        Vec3::new(0.7, 0.6, 0.1),
    )
    .unwrap();
    let doc = Document::default();
    let profile = [
        [0.0, 0.0],
        [10.0, 0.0],
        [10.0, 9.7],
        [9.7, 10.0],
        [0.0, 10.0],
    ];
    let hole_at = 10.0 - 0.42 / 2.0_f64.sqrt();
    let mut vols = Vec::new();
    for (frame, holed) in [(Frame::WORLD, false), (Frame::WORLD, true), (far, true)] {
        let mut body = prism_in(&frame, &profile, 0.0, 6.0);
        if holed {
            let axis = Frame::new(
                frame.to_world(Point3::new(hole_at, hole_at, -1.0)),
                frame.dir_to_world(Vec3::new(0.0, 0.0, 1.0)),
                frame.dir_to_world(Vec3::new(1.0, 0.0, 0.0)),
            )
            .unwrap();
            let cyl = made::cylinder(&axis, mm(0.1), mm(8.0), &doc).unwrap().body;
            body = boolean(&body, &cyl, BooleanOp::Subtract);
        }
        let at = |x: f64, y: f64| edge_at(&body, frame.to_world(Point3::new(x, y, 3.0)));
        let got = run(&body, &r1_5(vec![at(10.0, 9.7), at(9.7, 10.0)])).unwrap();
        sound(&got.done.body);
        assert!(rounded(&got), "holed {holed}");
        vols.push(vol(&got.done.body));
    }
    close(vols[1], vols[0]);
    close(vols[2], vols[0]);
}

fn r1_5(edges: Vec<EdgeId>) -> [BlendAsk; 1] {
    [BlendAsk {
        edges,
        size: Size::Radius(mm(1.5)),
        section: Section::Circle,
    }]
}

/// The 10 x 10 corner block cut back `c` (or sharp, `c` 0) from `z` 0, its top a dome over
/// the corner: a cylinder of radius `r` about a level line through the corner along `dir`, or
/// (`dir` `None`) a sphere of radius `r` centred over `centre`; the dome's top at `z` 5 over
/// its axis or centre.
fn domed(c: f64, r: f64, dir: Option<Vec3>, centre: [f64; 2]) -> Brep {
    let doc = Document::default();
    let profile: Vec<[f64; 2]> = if c > 0.0 {
        vec![
            [0.0, 0.0],
            [10.0, 0.0],
            [10.0, 10.0 - c],
            [10.0 - c, 10.0],
            [0.0, 10.0],
        ]
    } else {
        vec![[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0]]
    };
    let column = prism_in(&Frame::WORLD, &profile, 0.0, 8.0);
    let o = Point3::new(centre[0], centre[1], 5.0 - r);
    let dome = if let Some(dir) = dir {
        let axis = Frame::new(o - dir * 40.0, dir, Vec3::new(0.0, 0.0, -1.0)).unwrap();
        made::cylinder(&axis, mm(r), mm(80.0), &doc).unwrap().body
    } else {
        let frame = Frame::new(o, Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap();
        made::sphere(&frame, mm(r), &doc).unwrap().body
    };
    boolean(&column, &dome, BooleanOp::Intersect)
}

/// [`on_curve`]'s hump with its cylinder's axis along `dir`.
fn on_hump_along(c: f64, r: f64, dir: Vec3) -> Brep {
    let doc = Document::default();
    let profile: Vec<[f64; 2]> = if c > 0.0 {
        vec![
            [0.0, 0.0],
            [10.0, 0.0],
            [10.0, 10.0 - c],
            [10.0 - c, 10.0],
            [0.0, 10.0],
        ]
    } else {
        vec![[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0]]
    };
    let column = prism_in(&Frame::WORLD, &profile, -5.0, 5.0);
    let slab = prism_in(
        &Frame::WORLD,
        &[[-10.0, -10.0], [30.0, -10.0], [30.0, 30.0], [-10.0, 30.0]],
        -8.0,
        3.0,
    );
    let axis = Frame::new(
        Point3::new(10.0, 10.0, -r) - dir * 40.0,
        dir,
        Vec3::new(0.0, 0.0, -1.0),
    )
    .unwrap();
    let cyl = made::cylinder(&axis, mm(r), mm(80.0), &doc).unwrap().body;
    boolean(
        &column,
        &boolean(&slab, &cyl, BooleanOp::Intersect),
        BooleanOp::Union,
    )
}

#[test]
fn a_corner_whose_flat_ends_on_curves_is_rounded_as_its_pointed_twin() {
    // row PF4148: a flat whose end edges are curves, under a dome (a cylinder about a line
    // across the flat, a sphere off the corner) or on a hump whose axis does not run along
    // the flat. The sliver's end reaches the curved edge's farthest point; the deletion closes
    // the corner over the curved face as over a straight end, and the corner builds the
    // pointed twin's body. Main declined such a flat (curved end edges were not read): the
    // dome refused (TooLarge), and the hump R1/1.5 went down the normal path to a Full-clean
    // wrong body with no warning (rel 3.2e-3)
    let x = Vec3::new(1.0, 0.0, 0.0);
    let flat_dir = Vec3::new(1.0, -1.0, 0.0) / 2.0_f64.sqrt();
    // the domes' picks at z 2.5, the humps' at 1.5 (their bases' tops at 0)
    let make = |top: &str, c: f64| match top {
        "dome along x" => domed(c, 20.0, Some(x), [10.0, 10.0]),
        "sphere off the corner" => domed(c, 20.0, None, [10.37, 9.79]),
        "hump along x" => on_hump_along(c, 20.0, x),
        // a hump along the flat at R 60: the slab's side walls 20 mm off, turned 45 degrees
        // to the sliver, have boxes over it; a plane face is read by its plane (main: Unrolled)
        _ => on_hump_along(c, 60.0, flat_dir),
    };
    let cases = [
        ("dome along x", 2.5),
        ("sphere off the corner", 2.5),
        ("hump along x", 1.5),
        ("hump R60 along the flat", 1.5),
    ];
    for (name, z) in cases {
        let at = |body: &Brep, x: f64, y: f64| edge_at(body, Point3::new(x, y, z));
        for [ra, rb] in [[1.0, 1.0], [1.0, 1.5]] {
            let body = make(name, 0.3);
            let edges = [at(&body, 10.0, 9.7), at(&body, 9.7, 10.0)];
            let got = run(
                &body,
                &one_each(
                    edges,
                    [Size::Radius(mm(ra)), Size::Radius(mm(rb))],
                    Section::Circle,
                ),
            )
            .map_err(|e| format!("{name} r {ra}/{rb}: {e:?}"))
            .unwrap();
            sound(&got.done.body);
            assert!(rounded(&got), "{name} r {ra}/{rb}");
            let twin = make(name, 0.0);
            let k = at(&twin, 10.0, 10.0);
            let sharp = run(
                &twin,
                &[BlendAsk {
                    edges: vec![k],
                    size: Size::Radius(mm(ra.max(rb))),
                    section: Section::Circle,
                }],
            )
            .unwrap();
            close(vol(&got.done.body), vol(&sharp.done.body));
        }
    }
}

/// `body` within the block's 10 x 10 corner rounded 1 with no flat, extruded by itself: what a
/// round of 1 across the flat leaves, by no blend.
fn within_the_round(body: &Brep) -> Brep {
    let doc = Document::default();
    let p = Point2::new;
    let outline = vec![
        Segment::line(p(0.0, 0.0), p(10.0, 0.0)),
        Segment::line(p(10.0, 0.0), p(10.0, 9.0)),
        Segment::Arc {
            centre: p(9.0, 9.0),
            start: p(10.0, 9.0),
            end: p(9.0, 10.0),
            sense: Sense::Forward,
        },
        Segment::line(p(9.0, 10.0), p(0.0, 10.0)),
        Segment::line(p(0.0, 10.0), p(0.0, 0.0)),
    ];
    let region = Region::new(outline, vec![], doc.resolution()).unwrap();
    let column = made::extrude(&region, &Frame::WORLD, Span::new(mm(-1.0), mm(9.0)), &doc)
        .unwrap()
        .body;
    boolean(body, &column, BooleanOp::Intersect)
}

/// The record of the flat 0.3 back at the corner (10, 10) of `body`, standing on `z` 0: an upper
/// bound on its area, so at least the rectangle under the chord of its top edge and `above` over it,
/// and no more than a tenth past the rectangle.
fn flat_record_holds(body: &Brep, got: &scx_blend::Blended, above: f64) {
    let [removed] = got.done.body.removed() else {
        panic!("{:?}", got.done.body.removed());
    };
    let picked = edge_at(body, Point3::new(10.0, 9.7, 2.5));
    let picked = body.edge(picked).unwrap();
    let ends = [picked.start(), picked.end()].map(|v| v.point().z);
    let rectangle = 0.3 * 2.0_f64.sqrt() * (ends[0] - ends[1]).abs();
    assert!(
        removed.area >= rectangle + above && removed.area < 1.1 * rectangle,
        "{} for a rectangle of {rectangle}",
        removed.area
    );
    assert!(removed.bound == 0.0, "{removed:?}");
}

#[test]
fn a_dome_whose_pole_stands_over_the_corner_is_rounded() {
    // a sphere dome whose pole stands over the virtual corner: the deletion's face carried
    // over the sliver would run through the pole, which it cannot bound (a PoleNeedsEdge
    // defect), so the read declines (row PF4148) and the round is cut out of the body as it
    // was (row PF7422)
    let body = domed(0.3, 20.0, None, [10.0, 10.0]);
    let at = |x: f64, y: f64| edge_at(&body, Point3::new(x, y, 2.5));
    let got = run(
        &body,
        &one_each(
            [at(10.0, 9.7), at(9.7, 10.0)],
            [Size::Radius(mm(1.0)), Size::Radius(mm(1.0))],
            Section::Circle,
        ),
    );
    let got = got.unwrap();
    sound(&got.done.body);
    assert!(rounded(&got));
    close(vol(&got.done.body), vol(&within_the_round(&body)));
    // over the middle half of the flat's width the sphere stands above the chord: at its ends
    // sqrt(400 - 0.09), there sqrt(400 - 0.05625) or more, both less 15
    let above = (400.0_f64 - 0.05625).sqrt() - (400.0_f64 - 0.09).sqrt();
    let above = 0.15 * 2.0_f64.sqrt() * above;
    assert!(above > 1.7e-4, "{above}");
    flat_record_holds(&body, &got, above);
}

/// The 10 x 10 corner block cut back 0.3, up to `z` 8, with a coin of radius `rho` and
/// thickness `depth` behind the flat: a disk in the flat's plane, centred over the flat's
/// middle at the top, run into the body. Merged with the flat, the disk's half above the top
/// is the flat's top end, an arc bulging out across the edges past the strip between them.
fn coined(rho: f64, depth: f64) -> Brep {
    let doc = Document::default();
    let column = prism(
        &[
            [0.0, 0.0],
            [10.0, 0.0],
            [10.0, 9.7],
            [9.7, 10.0],
            [0.0, 10.0],
        ],
        8.0,
    );
    let inward = Vec3::new(-1.0, -1.0, 0.0) / 2.0_f64.sqrt();
    let frame = Frame::new(
        Point3::new(9.85, 9.85, 8.0),
        inward,
        Vec3::new(0.0, 0.0, 1.0),
    )
    .unwrap();
    let p = |x: f64, y: f64| Point2::new(x, y);
    // the sense that makes the disk a region (its volume the disk's)
    let coin = [Sense::Forward, Sense::Reversed]
        .into_iter()
        .find_map(|sense| {
            let segs = vec![
                Segment::arc(p(0.0, 0.0), p(rho, 0.0), p(-rho, 0.0), sense),
                Segment::arc(p(0.0, 0.0), p(-rho, 0.0), p(rho, 0.0), sense),
            ];
            let region = Region::new(segs, vec![], doc.resolution()).ok()?;
            let m = made::extrude(&region, &frame, Span::new(mm(0.0), mm(depth)), &doc).ok()?;
            let disk = core::f64::consts::PI * rho * rho * depth;
            ((vol(&m.body) - disk).abs() <= 1e-9 * disk).then_some(m.body)
        })
        .unwrap();
    boolean(&column, &coin, BooleanOp::Union)
}

#[test]
fn a_flat_whose_curved_end_bulges_past_its_edges_answers_as_before() {
    // row PF4237: a coin standing in the flat's plane over its top, so the flat's top end is
    // an arc reaching across the edges past the strip between them. The read's bound (the
    // width times the reach along the edges) and its sliver hold only a flat in the strip
    // (rho 1: true area 6.11 against a bound of 3.8), so the read declines at the flat's span
    // and the picks are answered as before, never a FlatCorner refusal (PF4148's tip took it
    // and the deletion refused it by name, or failed on it at an acute corner)
    for (rho, depth) in [(0.5, 0.5), (1.0, 0.5), (1.0, 3.0)] {
        let body = coined(rho, depth);
        let at = |x: f64, y: f64| edge_at(&body, Point3::new(x, y, 4.0));
        let got = run(
            &body,
            &one_each(
                [at(10.0, 9.7), at(9.7, 10.0)],
                [Size::Radius(mm(1.0)), Size::Radius(mm(1.0))],
                Section::Circle,
            ),
        );
        assert!(
            !matches!(got, Err(InsertError::FlatCorner { .. })),
            "rho {rho} depth {depth}: {got:?}"
        );
        assert!(
            got.as_ref().map_or(true, |g| !rounded(g)),
            "rho {rho} depth {depth}: {got:?}"
        );
    }
}

/// The 10 x 10 corner block cut back 0.3, up to `z` 8, under a revolved dome (a procedural
/// revolution of a Bezier profile, radius 20, height 6) whose pole stands at (10, 10, 5), over
/// the corner.
fn rev_domed() -> Brep {
    let doc = Document::default();
    let column = prism(
        &[
            [0.0, 0.0],
            [10.0, 0.0],
            [10.0, 9.7],
            [9.7, 10.0],
            [0.0, 10.0],
        ],
        8.0,
    );
    let (a, b) = (20.0, 6.0);
    let p = |x: f64, y: f64| Point2::new(x, y);
    let segs = vec![
        Segment::line(p(0.0, 0.0), p(a, 0.0)),
        Segment::bezier(&[
            p(a, 0.0),
            p(a, 0.55 * b),
            p(0.7 * a, b),
            p(0.3 * a, b),
            p(0.0, b),
        ])
        .unwrap(),
        Segment::line(p(0.0, b), p(0.0, 0.0)),
    ];
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    // the profile's y the axis, up
    let frame = Frame::new(
        Point3::new(10.0, 10.0, 5.0 - b),
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let dome = scx_make::revolve(&region, &frame, scx_make::Turn::Full, &mut cx)
        .unwrap()
        .body;
    boolean(&column, &dome, BooleanOp::Intersect)
}

#[test]
fn a_revolved_dome_whose_pole_stands_over_the_corner_is_rounded() {
    // row PF4237: a procedural revolution's pole (its generator's end on the axis) over the
    // virtual corner is a pole as a sphere's is (`Surface::pole_lines`): the deletion's face
    // carried over the sliver would run through it, so the read declines and the round is
    // cut out of the body as it was (row PF7422). Today the end-face read
    // declines it first (a curved end face not read in closed form is taken as a trough), so
    // this guards the class for when that read learns procedural faces
    let body = rev_domed();
    let top = body
        .faces()
        .find(|f| matches!(f.surface(), scx_surface::Surface::Procedural(_)))
        .unwrap();
    assert!(top.surface().pole_lines().iter().any(Option::is_some));
    let at = |x: f64, y: f64| edge_at(&body, Point3::new(x, y, 2.5));
    let got = run(
        &body,
        &one_each(
            [at(10.0, 9.7), at(9.7, 10.0)],
            [Size::Radius(mm(1.0)), Size::Radius(mm(1.0))],
            Section::Circle,
        ),
    );
    let got = got.unwrap();
    sound(&got.done.body);
    assert!(rounded(&got));
    close(vol(&got.done.body), vol(&within_the_round(&body)));
    // the dome falls away from its pole on every side: its top edge is over the chord
    flat_record_holds(&body, &got, 0.0);
}
