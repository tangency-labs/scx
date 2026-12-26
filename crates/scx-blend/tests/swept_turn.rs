// Written for solidcorex. Apache-2.0.
//! The swept turn (row `PT8b`, the pin's BL15 turn option): a 10 x 10 x 5 boss on a
//! 40 x 30 x 10 plate, its base loop rounded at `r = 1`, each of the four turns swept round
//! the boss's convex upright edge by a horn torus (`R = r`). With the round's section area
//! `A = r^2 (1 - pi / 4)` and the mitre's corner `M = r^3 (5 / 6 - pi / 4)`, the body is
//! `12500 + 40 A + 2 pi M` (each torus a quarter turn of the section about the edge, against
//! the mitre's `8 M` for four), the pin's closed form. The pocket floor's concave rounds meet
//! concave upright edges, where no ball passes: the swept turn is refused, naming the radius
//! the edge must first be rounded at, and the mitre builds `11000 + 60 A - 8 M`; `Auto`
//! sweeps the boss and mitres the pocket.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;

use scx_blend::{
    BlendAsk, BlendOptions, Blended, InsertError, Size, SweptRefusal, TurnChoice, blend_with,
};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Contacts, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_surface::Surface;
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

pub(crate) fn bx(lo: [f64; 3], size: [f64; 3]) -> Brep {
    let doc = Document::default();
    let [x, y, z] = lo;
    let [a, b, c] = size;
    let pts = [[x, y], [x + a, y], [x + a, y + b], [x, y + b]];
    let segs = (0..4)
        .map(|i| {
            let (p, q) = (pts[i], pts[(i + 1) % 4]);
            Segment::line(Point2::new(p[0], p[1]), Point2::new(q[0], q[1]))
        })
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    made::extrude(&region, &Frame::WORLD, Span::new(mm(z), mm(z + c)), &doc)
        .unwrap()
        .body
}

pub(crate) fn op(a: &Brep, b: &Brep, o: BooleanOp) -> Brep {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, o, &mut cx).unwrap().body
}

pub(crate) fn boss() -> Brep {
    op(
        &bx([0.0; 3], [40.0, 30.0, 10.0]),
        &bx([15.0, 10.0, 10.0], [10.0, 10.0, 5.0]),
        BooleanOp::Union,
    )
}

fn pocket() -> Brep {
    op(
        &bx([0.0; 3], [40.0, 30.0, 10.0]),
        &bx([10.0, 10.0, 5.0], [20.0, 10.0, 6.0]),
        BooleanOp::Subtract,
    )
}

/// The edges of `body` whose middles are at the points `at`.
fn edges_at(body: &Brep, at: &[[f64; 3]]) -> Vec<EdgeId> {
    at.iter()
        .map(|p| {
            let p = Point3::new(p[0], p[1], p[2]);
            body.edges()
                .find(|e| match e.shape() {
                    EdgeShape::Curve { curve, interval } => {
                        (curve.point(interval.mid()) - p).length() < 1e-9
                    }
                    EdgeShape::Collapsed => false,
                })
                .map(scx_brep::Edge::id)
                .unwrap()
        })
        .collect()
}

pub(crate) const BASE: [[f64; 3]; 4] = [
    [20.0, 10.0, 10.0],
    [25.0, 15.0, 10.0],
    [20.0, 20.0, 10.0],
    [15.0, 15.0, 10.0],
];
const FLOOR: [[f64; 3]; 4] = [
    [20.0, 10.0, 5.0],
    [30.0, 15.0, 5.0],
    [20.0, 20.0, 5.0],
    [10.0, 15.0, 5.0],
];

fn round(edges: Vec<EdgeId>, r: f64) -> [BlendAsk; 1] {
    [BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    }]
}

fn run(body: &Brep, at: &[[f64; 3]], turn: TurnChoice) -> Result<Blended, InsertError> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let opts = BlendOptions {
        turn,
        ..BlendOptions::default()
    };
    blend_with(body, &round(edges_at(body, at), 1.0), &opts, &mut cx)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn sound(b: &Brep) {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(b, &mut cx, Scope::Import).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    scx_check::contract(b, &mut cx, Contacts::Refused).unwrap();
}

fn rel(a: f64, b: f64) -> f64 {
    (a - b).abs() / b.abs()
}

const A: f64 = 1.0 - PI / 4.0;
const M: f64 = 5.0 / 6.0 - PI / 4.0;

/// The horn tori of `b`, as `(R, r)`.
fn tori(b: &Brep) -> Vec<(f64, f64)> {
    b.faces()
        .filter_map(|f| match f.surface() {
            Surface::Torus(t) => Some((t.major().mm(), t.minor().mm())),
            _ => None,
        })
        .collect()
}

#[test]
fn a_boss_base_swept_is_four_horn_tori_and_the_closed_form() {
    for turn in [TurnChoice::Swept, TurnChoice::Auto] {
        let b = run(&boss(), &BASE, turn).unwrap().done.body;
        sound(&b);
        assert_eq!(b.faces().count(), 19, "{turn:?}");
        assert_eq!(tori(&b), vec![(1.0, 1.0); 4], "{turn:?}");
        let v = vol(&b);
        assert!(
            rel(v, 12500.0 + 40.0 * A + 2.0 * PI * M) < 1e-9,
            "{turn:?}: {v}"
        );
    }
    // the mitre, asked (the default is Auto, row PF505)
    let b = run(&boss(), &BASE, TurnChoice::Mitre).unwrap().done.body;
    assert_eq!(b.faces().count(), 15);
    assert!(rel(vol(&b), 12500.0 + 40.0 * A + 8.0 * M) < 1e-9);
}

/// The pin's "Swept is for rounds only" (`blend_dropping(.., Blend::Chamfer, Turn::Swept,
/// ..)` is `Error::Argument`; row PF1376): a swept turn asked with a chamfer, or with a
/// round of another section, is refused by name before anything is built.
#[test]
fn a_swept_turn_is_for_rounds_only() {
    let body = boss();
    let edges = edges_at(&body, &BASE);
    let opts = BlendOptions {
        turn: TurnChoice::Swept,
        ..BlendOptions::default()
    };
    for (size, section) in [
        (
            Size::Chamfer(scx_blend::Chamfer::Equal(mm(1.0))),
            Section::Chord,
        ),
        (Size::Radius(mm(1.0)), Section::Chord),
    ] {
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let asks = [BlendAsk {
            edges: edges.clone(),
            size,
            section,
        }];
        let got = blend_with(&body, &asks, &opts, &mut cx);
        assert!(
            matches!(
                got,
                Err(InsertError::Plan(scx_blend::PlanError::SweptNotRound {
                    ask: 0
                }))
            ),
            "{:?}",
            got.err()
        );
    }
}

#[test]
fn a_pocket_floor_swept_is_refused_naming_the_edge_radius() {
    let p = pocket();
    let e = run(&p, &FLOOR, TurnChoice::Swept).unwrap_err();
    let InsertError::TurnRefused {
        why: why @ SweptRefusal::NoRoom { concave: true, .. },
        ..
    } = &e
    else {
        panic!("{e:?}");
    };
    assert!(
        why.to_string()
            .contains("round that edge at a radius of at least 1 first"),
        "{why}"
    );
    assert_eq!(e.kind(), scx_num::error::ErrorKind::Refused);
    // Auto mitres where the swept turn is refused
    let b = run(&p, &FLOOR, TurnChoice::Auto).unwrap().done.body;
    sound(&b);
    assert!(tori(&b).is_empty());
    assert!(rel(vol(&b), 11000.0 + 60.0 * A - 8.0 * M) < 1e-9);
}

#[test]
fn unequal_rounds_swept_are_not_built_yet() {
    let b = boss();
    let es = edges_at(&b, &BASE);
    let asks: Vec<BlendAsk> = es
        .iter()
        .zip([1.0, 1.5, 1.0, 1.5])
        .map(|(&e, r)| round(vec![e], r).into_iter().next().unwrap())
        .collect();
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let opts = BlendOptions {
        turn: TurnChoice::Swept,
        ..BlendOptions::default()
    };
    let e = blend_with(&b, &asks, &opts, &mut cx).unwrap_err();
    assert!(
        matches!(
            e,
            InsertError::TurnRefused {
                why: SweptRefusal::NotEqualConstant,
                ..
            }
        ),
        "{e:?}"
    );
    assert_eq!(e.row(), Some("PT8b"));
}

/// A D boss on a 40 x 40 x 10 plate: the cylinder of radius 10 about (20, 20), 5 high, cut
/// flat at x = 25, so its base is an arc of 240 degrees and a line `2 sqrt 75` long meeting at
/// two convex upright edges, each turning 60 degrees.
fn d_boss() -> Brep {
    let doc = Document::default();
    let h = 75.0_f64.sqrt();
    let q = Point2::new;
    let segs = vec![
        Segment::line(q(25.0, 20.0 - h), q(25.0, 20.0 + h)),
        Segment::arc(
            q(20.0, 20.0),
            q(25.0, 20.0 + h),
            q(25.0, 20.0 - h),
            scx_num::frame::Sense::Forward,
        ),
    ];
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let d = made::extrude(&region, &Frame::WORLD, Span::new(mm(10.0), mm(15.0)), &doc)
        .unwrap()
        .body;
    op(&bx([0.0; 3], [40.0, 40.0, 10.0]), &d, BooleanOp::Union)
}

/// The pin's swept turn where one round is a torus (row `PT8b`'s Open; the pin's
/// `classify_swept` asks only that the side edge be a line square to both rounded edges on a
/// plane shared face): the D boss's base rounded `r = 1`, the arc's round a torus about the
/// boss's axis and the line's a cylinder, each upright edge swept by a horn torus (`R = r`)
/// over its 60 degree turn. Truth by Pappus: the plate and the D, the line's round `A`
/// over `2 sqrt 75`, the arc's round `A` over 240 degrees about the axis at its centroid
/// (`(10 + x) A` with `x A = M`), and the two corners `M` over 60 degrees each: in all
/// `16000 + 5 (200 pi / 3 + 5 sqrt 75) + 2 sqrt 75 A + 40 pi / 3 A + 2 pi M`.
#[test]
fn a_d_boss_base_swept_turns_a_torus_round_into_a_cylinder_round() {
    let h = 75.0_f64.sqrt();
    let at = [[10.0, 20.0, 10.0], [25.0, 20.0, 10.0]];
    let want = 16000.0
        + 5.0 * (200.0 * PI / 3.0 + 5.0 * h)
        + 2.0 * h * A
        + 40.0 * PI / 3.0 * A
        + 2.0 * PI * M;
    for turn in [TurnChoice::Swept, TurnChoice::Auto] {
        let b = run(&d_boss(), &at, turn).unwrap().done.body;
        sound(&b);
        let horns = tori(&b).iter().filter(|t| **t == (1.0, 1.0)).count();
        assert_eq!(horns, 2, "{turn:?}: {:?}", tori(&b));
        let v = vol(&b);
        assert!(rel(v, want) < 1e-9, "{turn:?}: {v}, want {want}");
    }
}

/// The stress corpus's notched loop (`s3267-round-notched-top-loop-auto-turn`): a 60 x 40
/// x 25 block, a 4.8 x 4.8 notch 12.5 deep centred on its top's +y edge, the top's outer loop
/// rounded `r = 2.8`. The notch's side edges are 2.4 long, shorter than the radius, so a
/// swept turn at the notch's inner upright edges leaves their rounds no room beside the
/// mitre at the rim. Auto refuses that turn up front (`SweptRefusal::ShortRound`) and takes
/// the mitre at every corner, the pin's answer and the case's closed form
/// `59856 - 204.8 r^2 (1 - pi/4) + 8 r^3 (5/6 - pi/4)`. Without that refusal the swept
/// build fails at the notch (`blend_corner_solve`); no blend is tried twice.
#[test]
fn a_turn_beside_a_round_shorter_than_its_radius_is_mitred_by_auto() {
    let b = op(
        &bx([-30.0, -20.0, 0.0], [60.0, 40.0, 25.0]),
        &bx([-2.4, 17.6, 12.5], [4.8, 4.8, 13.0]),
        BooleanOp::Subtract,
    );
    let at = [
        [0.0, -20.0, 25.0],
        [30.0, 0.0, 25.0],
        [-30.0, 0.0, 25.0],
        [-16.2, 20.0, 25.0],
        [16.2, 20.0, 25.0],
        [0.0, 17.6, 25.0],
        [-2.4, 18.8, 25.0],
        [2.4, 18.8, 25.0],
    ];
    let r = 2.8;
    let blend = |turn| {
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let opts = BlendOptions {
            turn,
            ..BlendOptions::default()
        };
        blend_with(&b, &round(edges_at(&b, &at), r), &opts, &mut cx)
    };
    // swept asked: the block's own corners, convex rounds at convex upright edges, have no
    // room for a ball
    let e = blend(TurnChoice::Swept).unwrap_err();
    assert!(
        matches!(
            e,
            InsertError::TurnRefused {
                why: SweptRefusal::NoRoom { concave: false, .. },
                ..
            }
        ),
        "{e:?}"
    );
    let done = blend(TurnChoice::Auto).unwrap().done.body;
    sound(&done);
    assert!(tori(&done).is_empty());
    assert_eq!(done.faces().count(), 18);
    let want = 59856.0 - 204.8 * r * r * A + 8.0 * r * r * r * M;
    assert!(rel(vol(&done), want) < 1e-9, "{}", vol(&done));
    assert!(rel(want, 59519.84660669563) < 1e-12);
}

/// Simpson's rule for `f` over `[a, b]` on 20000 panels: the integrands below are smooth,
/// so its error is far under the volumes' rounding.
fn simpson(a: f64, b: f64, f: impl Fn(f64) -> f64) -> f64 {
    let n = 20_000;
    let h = (b - a) / f64::from(n);
    let mut sum = f(a) + f(b);
    for i in 1..n {
        sum += f(a + f64::from(i) * h) * if i % 2 == 1 { 4.0 } else { 2.0 };
    }
    sum * h / 3.0
}

/// A D boss on a 40 x 40 x 10 plate, 5 high: the line `x = 25` from `y = 20 - S` to
/// `20 + S` (`S = 6 sin 60`) closed by `far`, whose wall is an extrusion of a curve that is
/// not a circle (a net round's wall). Its two upright edges are convex and square to the
/// plate.
fn far_d_boss(far: Segment) -> Brep {
    let doc = Document::default();
    let q = Point2::new;
    let segs = vec![Segment::line(q(25.0, 20.0 - S), q(25.0, 20.0 + S)), far];
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let d = scx_make::extrude(
        &region,
        &Frame::WORLD,
        scx_make::Span::new(mm(10.0), mm(15.0)),
        &mut scx_brep::op::PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    op(&bx([0.0; 3], [40.0, 40.0, 10.0]), &d, BooleanOp::Union)
}

/// Half the boss's line: `6 sin 60`.
const S: f64 = 5.196_152_422_706_632;

/// The swept turn beside walls of other extrusions (row `PT8b`; the pin's `classify_swept`
/// asks only for a straight side edge square to both rounded edges on a plane): the base of
/// a D boss whose far wall is an ellipse's extrusion (semi-axes 10 along x and 6 along y
/// about (20, 20), from 60 to 300 degrees of its parameter) or a cubic Bézier's (from (25, 20 + S) by (14, 19 + S) and (14, 21 - S)), rounded
/// `r = 1`. The far round is a net, the line's a cylinder, and each upright edge is swept by
/// a horn torus (`R = r`). Truth: the section `A` along its centroid's path (the edge's
/// offset by the centroid's distance `M / A`, whose length is the edge's plus that distance
/// times its turn) and the two tori `M` times their turns, the loop's turns summing to a
/// whole turn: the plate and the D, then `A (2 S + L) + 2 pi M` with `L` the far edge's
/// length. The pin builds both at 16768.415359956380 and 16333.520288381000 (13 faces).
#[test]
fn a_d_boss_base_beside_an_elliptic_or_spline_wall_is_swept() {
    let q = Point2::new;
    let ellipse = Segment::ellipse(
        q(20.0, 20.0),
        scx_num::vector2d::Vec2::new(10.0, 0.0),
        0.6,
        [q(25.0, 20.0 + S), q(25.0, 20.0 - S)],
        scx_num::frame::Sense::Forward,
    );
    let (a, b) = (10.0, 6.0);
    let speed = |p: f64| fmath::hypot(a * fmath::sin(p), b * fmath::cos(p));
    let arc = simpson(PI / 3.0, 5.0 * PI / 3.0, speed);
    // the sector about the centre, a b / 2 per radian, and the triangle to the line
    let ellipse_area = 0.5 * a * b * (4.0 * PI / 3.0) + 5.0 * S;
    let c = [
        q(25.0, 20.0 + S),
        q(14.0, 19.0 + S),
        q(14.0, 21.0 - S),
        q(25.0, 20.0 - S),
    ];
    let cubic = Segment::cubic(c[0], c[1], c[2], c[3]);
    let at = |t: f64, k: usize| {
        let u = 1.0 - t;
        let w = [u * u * u, 3.0 * u * u * t, 3.0 * u * t * t, t * t * t];
        (0..4)
            .map(|i| w[i] * if k == 0 { c[i].x } else { c[i].y })
            .sum::<f64>()
    };
    let der = |t: f64, k: usize| {
        let u = 1.0 - t;
        let w = [
            -3.0 * u * u,
            3.0 * u * (u - 2.0 * t),
            3.0 * t * (2.0 * u - t),
            3.0 * t * t,
        ];
        (0..4)
            .map(|i| w[i] * if k == 0 { c[i].x } else { c[i].y })
            .sum::<f64>()
    };
    let cubic_length = simpson(0.0, 1.0, |t| fmath::hypot(der(t, 0), der(t, 1)));
    // Green's area: the cubic, then the line x = 25 up
    let cubic_area =
        0.5 * simpson(0.0, 1.0, |t| at(t, 0) * der(t, 1) - at(t, 1) * der(t, 0)) + 25.0 * S;
    // the swept turn asked of the ellipse's, Auto's choice of the cubic's
    for (far, area, length, mid, turn) in [
        (
            ellipse,
            ellipse_area,
            arc,
            [10.0, 20.0, 10.0],
            TurnChoice::Swept,
        ),
        (
            cubic,
            cubic_area,
            cubic_length,
            [16.75, 20.0, 10.0],
            TurnChoice::Auto,
        ),
    ] {
        let body = far_d_boss(far);
        let want = 16000.0 + 5.0 * area + A * (2.0 * S + length) + 2.0 * PI * M;
        {
            let b = run(&body, &[mid, [25.0, 20.0, 10.0]], turn)
                .unwrap()
                .done
                .body;
            sound(&b);
            assert_eq!(b.faces().count(), 13, "{turn:?}");
            let horns = tori(&b).iter().filter(|t| **t == (1.0, 1.0)).count();
            assert_eq!(horns, 2, "{turn:?}: {:?}", tori(&b));
            let v = vol(&b);
            assert!(rel(v, want) < 1e-9, "{turn:?}: {v}, want {want}");
        }
    }
}

/// The D bosses of `a_d_boss_base_beside_an_elliptic_or_spline_wall_is_swept` blended with
/// the mitre asked: the line's cylinder round and the far wall's net round meet in one rib
/// on the plate (blend-corners5 slice 2; the pin's `calc_nx2_vert_fillet_x_fillet`). Before,
/// both were refused `BL14g` (a round not between two planes). Like the pin, each builds 11
/// faces; the volumes are the pin's within 1e-7 relative (the rib is a fit on both rounds:
/// ellipse pin 16768.433235707122, cubic pin 16333.570966346220), and above the swept turn's.
#[test]
fn a_d_boss_base_beside_an_elliptic_or_spline_wall_mitres() {
    let q = Point2::new;
    let c = [
        q(25.0, 20.0 + S),
        q(14.0, 19.0 + S),
        q(14.0, 21.0 - S),
        q(25.0, 20.0 - S),
    ];
    let ellipse = Segment::ellipse(
        q(20.0, 20.0),
        scx_num::vector2d::Vec2::new(10.0, 0.0),
        0.6,
        [q(25.0, 20.0 + S), q(25.0, 20.0 - S)],
        scx_num::frame::Sense::Forward,
    );
    for (far, mid, pin, swept) in [
        (
            ellipse,
            [10.0, 20.0, 10.0],
            16768.433235707122,
            16768.41535995638,
        ),
        (
            Segment::cubic(c[0], c[1], c[2], c[3]),
            [16.75, 20.0, 10.0],
            16333.570966346220,
            16333.520288381002,
        ),
    ] {
        let body = far_d_boss(far);
        let x = run(&body, &[mid, [25.0, 20.0, 10.0]], TurnChoice::Mitre);
        let b = x
            .unwrap_or_else(|e| panic!("the mitre builds: {e}"))
            .done
            .body;
        sound(&b);
        assert_eq!(b.faces().count(), 11);
        let v = vol(&b);
        assert!(((v - pin) / pin).abs() < 1e-7, "{v} vs the pin's {pin}");
        assert!(v > swept, "{v} above the swept turn's {swept}");
        // the rib is the march's, closing on the shared rails' crossing as a tangent end,
        // taken after the intersector declined: scx's own retry, recorded on the result
        // owing ScxRetry (RD48, PF1205)
        let owed: Vec<String> = scx_brep::op::sampled_warnings(&b)
            .iter()
            .map(|w| format!("{w:?}"))
            .collect();
        // which ball a run ends on is owed where it was grown from the edge (row PF7410)
        for w in &owed {
            let known = ["RibTangentEnd", "ScxRetry", "EndBallGrown"];
            assert!(known.iter().any(|k| w.contains(k)), "{w}");
        }
        assert!(owed.iter().any(|w| w.contains("ScxRetry")), "{owed:?}");
    }
}

/// The pin's `mitre_first_turns_are_the_mitre_where_it_builds` (#27140, row `PF2086`):
/// [`TurnChoice::MitreFirst`] on the boss base and the pocket floor is the mitre, as the
/// mitre builds on both. The boss base's rounds meet in mitres round its convex upright
/// edges, `12500 + 40 A + 8 M` with 15 faces and no torus, where Auto sweeps them; the
/// pocket floor `11000 + 60 A - 8 M`, as Auto. Each is the body [`TurnChoice::Mitre`]
/// builds, to the last bit of its volume, and owes nothing: no retry was taken.
#[test]
fn mitre_first_turns_are_the_mitre_where_it_builds() {
    for (body, at, want, faces) in [
        (boss(), &BASE, 12500.0 + 40.0 * A + 8.0 * M, Some(15)),
        (pocket(), &FLOOR, 11000.0 + 60.0 * A - 8.0 * M, None),
    ] {
        let first = run(&body, at, TurnChoice::MitreFirst).unwrap().done;
        sound(&first.body);
        assert!(tori(&first.body).is_empty());
        let v = vol(&first.body);
        assert!(rel(v, want) < 1e-9, "{v} against {want}");
        if let Some(faces) = faces {
            assert_eq!(first.body.faces().count(), faces);
        }
        let mitre = run(&body, at, TurnChoice::Mitre).unwrap().done;
        assert_eq!(first.report.warnings, mitre.report.warnings);
        let mitre = mitre.body;
        assert_eq!(
            (v.to_bits(), first.body.faces().count()),
            (vol(&mitre).to_bits(), mitre.faces().count())
        );
    }
}

/// [`TurnChoice::MitreFirst`] where the mitre is refused and Auto's turns are too (row
/// `PF2086`): the pocket floor rounded at `r = 6`, past the 5 mm pocket's room. The blend is
/// run again with Auto's turns (the pin's retry, RD77), refused alike, and the answer is the
/// size refusal with the larger fit, here the two's one fit.
#[test]
fn mitre_first_refused_both_ways_reports_the_size_refusal() {
    let p = pocket();
    let go = |turn| {
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let opts = BlendOptions {
            turn,
            ..BlendOptions::default()
        };
        blend_with(&p, &round(edges_at(&p, &FLOOR), 6.0), &opts, &mut cx).unwrap_err()
    };
    let first = go(TurnChoice::MitreFirst);
    assert!(
        matches!(first, InsertError::TooLarge { fits, .. } if fits > 4.9 && fits < 5.0),
        "{first:?}"
    );
    assert_eq!(first, go(TurnChoice::Mitre));
    assert_eq!(first, go(TurnChoice::Auto));
}

/// Row `PF2130`: the 60 x 40 x 25 block less a notch `w` wide and `d` deep through its top's
/// `+y` edge (12.5 deep), the top's outer loop rounded `r`, where the notch's sides are
/// exactly `r` long (`d = r`). The pin's Auto falls back to the mitre where its swept turns
/// do not build, so its answer is the mitre's; scx's Auto now mitres those turns up front
/// ([`scx_blend::SweptRefusal::ShortRound`] takes a round exactly its radius long), where
/// it refused `CornerSolve` at the notch. Truth, every corner mitred (as the notched loop
/// above, with the outline `200 + 2 d` long: six convex corners and two reflex ones keep
/// the inward offset's perimeter `L0 - 8 t`):
/// `60000 - 12.5 w d - (200 + 2 d) r^2 (1 - pi/4) + 8 r^3 (5/6 - pi/4)`.
#[test]
fn auto_mitres_a_turn_beside_a_round_exactly_its_radius_long() {
    for (w, d, r) in [(8.0, 1.0, 1.0), (12.0, 6.0, 6.0)] {
        let h: f64 = w / 2.0;
        let b = op(
            &bx([-30.0, -20.0, 0.0], [60.0, 40.0, 25.0]),
            &bx([-h, 20.0 - d, 12.5], [w, d + 1.0, 13.0]),
            BooleanOp::Subtract,
        );
        let at = [
            [0.0, -20.0, 25.0],
            [30.0, 0.0, 25.0],
            [-30.0, 0.0, 25.0],
            [-(30.0 + h) / 2.0, 20.0, 25.0],
            [(30.0 + h) / 2.0, 20.0, 25.0],
            [0.0, 20.0 - d, 25.0],
            [-h, 20.0 - d / 2.0, 25.0],
            [h, 20.0 - d / 2.0, 25.0],
        ];
        let blend = |turn| {
            let doc = Document::default();
            let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let opts = BlendOptions {
                turn,
                ..BlendOptions::default()
            };
            blend_with(&b, &round(edges_at(&b, &at), r), &opts, &mut cx)
        };
        let want = 60000.0 - 12.5 * w * d - (200.0 + 2.0 * d) * r * r * A + 8.0 * r * r * r * M;
        let auto = blend(TurnChoice::Auto)
            .unwrap_or_else(|e| panic!("w {w} r {r}: {e:?}"))
            .done
            .body;
        sound(&auto);
        assert!(tori(&auto).is_empty(), "w {w} r {r}");
        let v = vol(&auto);
        assert!(rel(v, want) < 1e-9, "w {w} r {r}: {v} against {want}");
        let mitre = blend(TurnChoice::Mitre).unwrap().done.body;
        assert!(
            rel(vol(&mitre), want) < 1e-9,
            "w {w} r {r}: mitre {}",
            vol(&mitre)
        );
        // swept asked at those notch corners: refused by name
        let e = blend(TurnChoice::Swept).unwrap_err();
        assert!(
            matches!(e, InsertError::TurnRefused { .. }),
            "w {w} r {r}: {e:?}"
        );
    }
}

/// SolidCraft's `the_default_sweeps_a_turn_the_mitre_cannot_build` (row `PF2594`): the boss
/// with a 5 x 5 x 3 notch cut into the plate at `(8.4, 3.4, 8)`, its corner 1.6 from the boss's
/// corner at `(15, 10)` along each axis, the base loop rounded at `r = 2`. The mitre's foot at
/// that corner is the 2 x 2 square beside it, which the notch's corner reaches into: the plan
/// reads rail 0 of the `y = 10` round leaving the plate at `x = 13.4`, past the vertex, and the
/// mitre is refused there as the pin refuses it. The swept turn's foot is the quarter disc of
/// radius 2, 2.263 from the notch: its rails end on the sections through the vertex, so that
/// leave is none of its blend (`swept_short`), and Swept, Auto and `MitreFirst` (the mitre, then
/// Auto's turns on the untouched body, owing `PinRetry`) build the plate and boss less the notch
/// (5 x 5 x 2 of the plate), `12500 - 50 + 40 A + 2 pi M` at `r = 2`: SolidCraft's closed
/// form, the three one body to the last bit.
#[test]
fn a_notch_beside_the_boss_corner_refuses_the_mitre_and_the_swept_turn_builds() {
    let b = op(
        &boss(),
        &bx([8.4, 3.4, 8.0], [5.0, 5.0, 3.0]),
        BooleanOp::Subtract,
    );
    let blend = |turn| {
        let doc = Document::default();
        let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let opts = BlendOptions {
            turn,
            ..BlendOptions::default()
        };
        blend_with(&b, &round(edges_at(&b, &BASE), 2.0), &opts, &mut cx)
    };
    let e = blend(TurnChoice::Mitre).unwrap_err();
    assert!(
        matches!(
            e,
            InsertError::Unrolled {
                why: scx_blend::RollWhy::Concave,
                ..
            }
        ),
        "{e:?}"
    );
    // r = 2: the round's section 4 A and the corner's 8 M
    let want = 12500.0 - 50.0 + 40.0 * 4.0 * A + 2.0 * PI * 8.0 * M;
    let mut bits = Vec::new();
    for turn in [TurnChoice::Swept, TurnChoice::Auto, TurnChoice::MitreFirst] {
        let done = blend(turn).unwrap().done;
        sound(&done.body);
        assert_eq!(tori(&done.body), vec![(2.0, 2.0); 4], "{turn:?}");
        let v = vol(&done.body);
        assert!(rel(v, want) < 1e-9, "{turn:?}: {v} against {want}");
        bits.push(v.to_bits());
    }
    assert!(bits.windows(2).all(|w| w[0] == w[1]), "{bits:?}");
}

/// `b` passes the Full check with no finding.
fn full(b: &Brep) {
    let d = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&d, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(b, &mut cx, Scope::Full).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    assert!(report.list.is_empty(), "{:?}", report.list);
}

/// The boss's base loop rounded `r` with `turn` and `setbacks`.
fn boss_set_back(
    body: &Brep,
    r: f64,
    turn: TurnChoice,
    setbacks: Vec<scx_blend::SetBack>,
) -> Result<Blended, InsertError> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let opts = BlendOptions {
        turn,
        setbacks,
        ..BlendOptions::default()
    };
    blend_with(body, &round(edges_at(body, &BASE), r), &opts, &mut cx)
}

/// The picks `b` names as not honoured, with their entities.
fn not_honoured(b: &Blended) -> Vec<(scx_brep::Entity, scx_brep::op::NotHonoured)> {
    b.done
        .report
        .warnings
        .iter()
        .filter_map(|w| match w.kind {
            scx_brep::op::WarningKind::PickNotHonoured { why } => Some((w.entity, why)),
            _ => None,
        })
        .collect()
}

/// The boss's base edge at (20, 10, 10) and its upright edge at (15, 10, 12.5), with their
/// shared vertex (15, 10, 10).
fn base_upright_vertex(body: &Brep) -> ([EdgeId; 2], scx_brep::VertexId) {
    let edges = edges_at(body, &BASE);
    let [upright] = edges_at(body, &[[15.0, 10.0, 12.5]])[..] else {
        panic!("no upright");
    };
    let v = body
        .vertices()
        .find(|v| (v.point() - Point3::new(15.0, 10.0, 10.0)).length() < 1e-9)
        .unwrap()
        .id();
    ([edges[0], upright], v)
}

/// A setback at a turn of the boss's base (row PF3149, 07 §12 rule 4): the base loop rounded
/// `r = 1`, a setback of 2 asked along the base edge at (20, 10, 10) (or along the upright
/// edge at (15, 10, 12.5)) at the vertex (15, 10, 10). Asked swept, the turn sweeps one ball
/// about the upright edge and reads no setback: the setback is named and the body is the
/// swept one (before: the same body, not named; the pin refuses the blend, `CornerRefused`).
/// Under the default (`Auto`) the setback can be honoured, so it is: that turn is not swept
/// but goes to the setback fill, as the asked mitre's does (row PF933), the other three swept.
#[test]
fn a_setback_at_a_swept_turn_is_named_and_honoured_by_auto() {
    use scx_blend::SetBack;
    use scx_brep::op::NotHonoured;
    let body = boss();
    let (pair, v) = base_upright_vertex(&body);
    let blend = |turn, setbacks| boss_set_back(&body, 1.0, turn, setbacks);
    let swept = vol(&blend(TurnChoice::Swept, Vec::new()).unwrap().done.body);
    for edge in pair {
        let at = vec![SetBack {
            edge,
            vertex: Some(v),
            distance: mm(2.0),
        }];
        let out = blend(TurnChoice::Swept, at.clone()).unwrap();
        assert_eq!(
            not_honoured(&out),
            [(
                scx_brep::Entity::Edge(edge),
                NotHonoured::SetbackAtSweptTurn { vertex: v }
            )]
        );
        full(&out.done.body);
        let w = vol(&out.done.body);
        assert!(rel(w, swept) < 1e-12, "{w} vs {swept}");
        // Auto: the setback fill at that turn, as the mitre's with the same setback
        let auto = blend(TurnChoice::Auto, at.clone()).unwrap();
        assert!(not_honoured(&auto).is_empty());
        full(&auto.done.body);
        assert_eq!(tori(&auto.done.body).len(), 3);
        let mitre = blend(TurnChoice::Mitre, at).unwrap();
        let (a, m) = (vol(&auto.done.body), vol(&mitre.done.body));
        assert!((a - swept).abs() > 1e-6, "{a} vs {swept}");
        // the three other turns: swept under Auto, mitred under Mitre (each 2 pi M / 4 against
        // 2 M)
        let others = 3.0 * (2.0 * M - PI * M / 2.0);
        assert!(rel(a - m, -others) < 1e-5, "{a} vs {m}");
    }
}

/// A setback the turn cannot honour under Auto (row PF3149, ruled 12-13): the boss's base
/// rounded `r = 1`, a setback of 0.6 asked at (15, 10, 10) along the base edge or the
/// upright, under the least of 1 the rounds' rails meet the sharp edge at. The asked mitre
/// refuses it as too short, naming the least (as before and as the pin, `CornerRefused`).
/// Auto does not take the setback fill there (its hole is not laid out): the turn is swept
/// as without the setback, the body the swept one, and the setback named
/// (`SetbackAtSweptTurn`); before, the same body with the setback dropped unnamed.
/// `MitreFirst` gives the same: its mitre run is refused, and Auto's run (the pin's retry)
/// sweeps the turn and names the setback.
#[test]
fn a_setback_a_turn_cannot_honour_is_named_by_auto_and_swept() {
    use scx_blend::{FillError, HoleError, SetBack, SetbackError};
    use scx_brep::op::NotHonoured;
    let body = boss();
    let (pair, v) = base_upright_vertex(&body);
    let blend = |turn, setbacks| boss_set_back(&body, 1.0, turn, setbacks);
    let swept = vol(&blend(TurnChoice::Swept, Vec::new()).unwrap().done.body);
    for edge in pair {
        let at = vec![SetBack {
            edge,
            vertex: Some(v),
            distance: mm(0.6),
        }];
        match blend(TurnChoice::Mitre, at.clone()) {
            Err(InsertError::Fill {
                vertex,
                cause: FillError::Hole(HoleError::Setback(SetbackError::TooShort { least, .. })),
            }) => {
                assert_eq!(vertex, v);
                assert!((least.mm() - 1.0).abs() < 1e-9, "{least:?}");
            }
            other => panic!("{:?}", other.map(|b| not_honoured(&b))),
        }
        for turn in [TurnChoice::Auto, TurnChoice::MitreFirst] {
            let out = blend(turn, at.clone()).unwrap();
            assert_eq!(
                not_honoured(&out),
                [(
                    scx_brep::Entity::Edge(edge),
                    NotHonoured::SetbackAtSweptTurn { vertex: v }
                )],
                "{turn:?}"
            );
            full(&out.done.body);
            assert_eq!(tori(&out.done.body).len(), 4, "{turn:?}");
            let w = vol(&out.done.body);
            assert!(rel(w, swept) < 1e-12, "{turn:?}: {w} vs {swept}");
        }
    }
}
