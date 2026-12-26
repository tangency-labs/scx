// Written for solidcorex. Apache-2.0.
//! Blends of two edges whose rails cross on a face they share (row `PF711`): each takes a
//! part of the face the other keeps, so there is no body to build, and they are refused
//! before anything is written. Blends whose rails come close, or only touch, build.
//!
//! The pin's tests of its band check (`FilletSession::geometry_bands_clear_other_rails`,
//! `NoRoomReason::BandsOverlap`) are ported here: WR-542, tangency-labs/solidcore#1073 and
//! tangency-labs/solidcraft#18178.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use core::f64::consts::PI;
use scx_blend::{
    BlendAsk, BlendOptions, Chamfer, EdgeLaw, InsertError, Size, TurnChoice, blend, blend_with,
};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Contacts, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::{LawRound, Measure, Section};
use scx_testkit::bodies::made::{self, Region, Segment, Span};

use crate::x;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn at(p: [f64; 3]) -> Point3 {
    Point3::new(p[0], p[1], p[2])
}

fn upright(o: [f64; 3]) -> Frame {
    Frame::new(at(o), Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap()
}

fn boxed(lo: [f64; 3], size: [f64; 3]) -> Brep {
    let doc = Document::default();
    made::block(&upright(lo), size.map(mm), &doc).unwrap().body
}

fn rod(o: [f64; 3], r: f64, h: f64) -> Brep {
    let doc = Document::default();
    made::cylinder(&upright(o), mm(r), mm(h), &doc)
        .unwrap()
        .body
}

fn join(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    let doc = Document::default();
    boolean(a, b, op, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

/// The prism of the polygon `p`, from `z0` to `z1`.
fn prism(p: &[[f64; 2]], z0: f64, z1: f64) -> Brep {
    let doc = Document::default();
    let q = |i: usize| Point2::new(p[i % p.len()][0], p[i % p.len()][1]);
    let sides = (0..p.len())
        .map(|i| Segment::line(q(i), q(i + 1)))
        .collect();
    let region = Region::new(sides, vec![], doc.resolution()).unwrap();
    made::extrude(&region, &Frame::WORLD, Span::new(mm(z0), mm(z1)), &doc)
        .unwrap()
        .body
}

/// The edge through `p`.
fn edge_at(b: &Brep, p: [f64; 3]) -> EdgeId {
    let near = |e: &scx_brep::Edge<'_>| {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            return f64::INFINITY;
        };
        (0..=480)
            .map(|i| {
                let t = interval.min() + interval.length() * f64::from(i) / 480.0;
                (curve.point(t) - at(p)).length()
            })
            .fold(f64::INFINITY, f64::min)
    };
    let (d, e) = b
        .edges()
        .map(|e| (near(&e), e.id()))
        .min_by(|a, b| a.0.total_cmp(&b.0))
        .unwrap();
    assert!(d < 0.1, "no edge at {p:?}: {d}");
    e
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// What an edge is asked.
#[derive(Clone, Debug)]
enum Ask {
    Round(f64),
    Chamfer(f64),
    /// A radius law through these radii, evenly spaced along the edge, with its section.
    Law([f64; 3], Section),
}

const ROUND: Section = Section::Circle;
const CHORD: Section = Section::Chord;

fn asks(b: &Brep, of: &[([f64; 3], Ask)]) -> Vec<BlendAsk> {
    of.iter()
        .map(|(p, ask)| {
            let e = edge_at(b, *p);
            let (size, section) = match ask {
                Ask::Round(r) => (Size::Radius(mm(*r)), ROUND),
                Ask::Chamfer(d) => (Size::Chamfer(Chamfer::Equal(mm(*d))), CHORD),
                Ask::Law(r, section) => {
                    // every law here reads the same from both ends
                    let start = b.edge(e).unwrap().start().id();
                    let law =
                        EdgeLaw::new(Measure::Radius, LawRound::CrossSection, &r.map(mm), start);
                    (Size::law(law.unwrap()), *section)
                }
            };
            BlendAsk {
                edges: vec![e],
                size,
                section,
            }
        })
        .collect()
}

fn run(b: &Brep, of: &[([f64; 3], Ask)]) -> Result<Brep, InsertError> {
    let doc = Document::default();
    blend(b, &asks(b, of), &mut PlainCx::new().cx(&doc)).map(|x| x.done.body)
}

/// [`run`] with the turn `turn` asked.
fn run_turned(b: &Brep, of: &[([f64; 3], Ask)], turn: TurnChoice) -> Result<Brep, InsertError> {
    let doc = Document::default();
    let opts = BlendOptions {
        turn,
        ..BlendOptions::default()
    };
    blend_with(b, &asks(b, of), &opts, &mut PlainCx::new().cx(&doc)).map(|x| x.done.body)
}

/// `of` builds a solid that removes what each of its asks does alone, to `within`.
fn builds(case: &str, b: &Brep, of: &[([f64; 3], Ask)], within: f64) -> Brep {
    let whole = vol(b);
    let alone: f64 = of
        .iter()
        .map(|x| whole - vol(&run(b, core::slice::from_ref(x)).unwrap()))
        .sum();
    let out = run(b, of).unwrap_or_else(|e| panic!("{case}: {e}"));
    let removed = whole - vol(&out);
    assert!(
        (removed - alone).abs() <= within,
        "{case}: removes {removed}, each alone {alone}"
    );
    sound(case, &out);
    out
}

/// `out` is a solid whose faces and contacts check clean.
fn sound(case: &str, out: &Brep) {
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let report = scx_check::check(out, &mut plain.cx(&doc), Scope::Full).unwrap();
    assert_eq!(report.class, Class::Solid, "{case}");
    scx_check::contract(out, &mut plain.cx(&doc), Contacts::Refused)
        .unwrap_or_else(|e| panic!("{case}: {e:?}"));
}

/// The integral of `f` from `a` to `b`, by Simpson's rule.
fn simpson(f: impl Fn(f64) -> f64, a: f64, b: f64) -> f64 {
    const N: u32 = 2000;
    let h = (b - a) / f64::from(N);
    let inner: f64 = (1..N)
        .map(|i| f64::from(2 + 2 * (i % 2)) * f(a + f64::from(i) * h))
        .sum();
    (f(a) + inner + f(b)) * h / 3.0
}

/// `of` is refused as too large, the largest size fitting `fits` to the search's own margin.
fn too_large(case: &str, b: &Brep, of: &[([f64; 3], Ask)], fits: f64) {
    match run(b, of) {
        Err(InsertError::TooLarge { fits: got, .. }) => assert!(
            got <= fits + 1e-9 && got > fits - 2e-4 * fits.max(1.0),
            "{case}: fits {got}, exactly {fits}"
        ),
        other => panic!("{case}: {:?}", other.map(|b| vol(&b))),
    }
}

/// `of` is refused by its two bands, whose rails cross at one of `points`.
fn crosses(case: &str, b: &Brep, of: &[([f64; 3], Ask)], points: &[[f64; 3]]) {
    let edges: Vec<EdgeId> = of.iter().map(|x| edge_at(b, x.0)).collect();
    match run(b, of) {
        Err(e @ InsertError::BandsCross { .. }) => {
            assert_eq!(e.name(), "blend_bands_cross");
            let InsertError::BandsCross {
                edges: got, at: p, ..
            } = e
            else {
                return;
            };
            assert!(
                got.iter().all(|e| edges.contains(e)) && got[0] != got[1],
                "{case}: {got:?} of {edges:?}"
            );
            let d = points
                .iter()
                .map(|q| (p - at(*q)).length())
                .fold(f64::INFINITY, f64::min);
            assert!(points.is_empty() || d < 1e-6, "{case}: {p:?}");
        }
        other => panic!("{case}: {:?}", other.map(|b| vol(&b))),
    }
}

// ------------------------------------------------------------------------------ the cases

/// A 30 x 20 x 10 block with two through holes of radius 3, their axes `d` apart, and a point
/// on each top rim.
fn two_holes(d: f64) -> (Brep, [[f64; 3]; 2]) {
    let xs = [15.0 - 0.5 * d, 15.0 + 0.5 * d];
    let mut b = boxed([0.0; 3], [30.0, 20.0, 10.0]);
    for x in xs {
        b = join(&b, &rod([x, 10.0, -1.0], 3.0, 12.0), BooleanOp::Subtract);
    }
    (b, xs.map(|x| [x, 13.0, 10.0]))
}

/// The same block with a boss of radius 3 on its top, its axis `d` from the front, and a
/// point on the boss's foot and on the top's front edge.
fn boss_by_edge(d: f64) -> (Brep, [[f64; 3]; 2]) {
    let b = join(
        &boxed([0.0; 3], [30.0, 20.0, 10.0]),
        &rod([15.0, d, 5.0], 3.0, 10.0),
        BooleanOp::Union,
    );
    (b, [[15.0, d + 3.0, 10.0], [15.0, 0.0, 10.0]])
}

/// A cube of side 10's front and back top edges, 10 apart.
const FRONT_BACK: [[f64; 3]; 2] = [[5.0, 0.0, 10.0], [5.0, 10.0, 10.0]];

fn cube() -> Brep {
    boxed([0.0; 3], [10.0; 3])
}

fn both(p: [[f64; 3]; 2], ask: &Ask) -> [([f64; 3], Ask); 2] {
    p.map(|p| (p, ask.clone()))
}

/// What a convex rim of radius `rim` loses to a round of `r`, by Pappus.
fn rim_round(rim: f64, r: f64) -> f64 {
    2.0 * PI * (rim * r * r * (1.0 - PI / 4.0) + r * r * r * (5.0 / 6.0 - PI / 4.0))
}

/// What both rounds of 2 on two rims of 3, axes `d` apart, would remove twice: the shallower of
/// the two depths over the lens where their bands overlap. Beside the holes' middle plane that is
/// the round about the farther axis, `2 - sqrt(4 - (5 - q)^2)` deep at `q` from it, over the arc
/// of the circle of radius `q` past the plane.
fn rounds_overlap(d: f64) -> f64 {
    let c = 0.5 * d;
    // q = c + s^2: the arc's half angle goes as the root of q - c
    let part = |s: f64| {
        let q = c + s * s;
        let depth = 2.0 - (4.0 - (5.0 - q) * (5.0 - q)).sqrt();
        depth * 2.0 * q * fmath::acos((c / q).min(1.0)) * 2.0 * s
    };
    2.0 * simpson(part, 0.0, (5.0 - c).sqrt())
}

/// Plain rounds and chamfers on two hole rims: the bands take `3 + 2` each from the axes, so
/// they touch at 10 apart. Rounds that overlap there build what is inside both, a crease between
/// the holes (rule B, docs/12 `equal-crossing-rounds-built-a-and-b`; the pin refuses them, and
/// so did scx where the walk along the crease ended right beside the walls' seams, or a rail's
/// touch on the other round's side was dropped by rounding, as at 9.38 and 8.49, row PF7507).
/// At 9.99 the crease lies 6e-6 under the top. Chamfers that overlap are refused.
#[test]
fn rounds_of_two_hole_rims_cross_in_a_crease_and_chamfers_are_refused() {
    for d in [12.0, 10.1] {
        let (b, p) = two_holes(d);
        let out = builds(&format!("{d} apart"), &b, &both(p, &Ask::Round(2.0)), 1e-9);
        let removed = vol(&b) - vol(&out);
        assert!(
            (removed - 2.0 * rim_round(3.0, 2.0)).abs() < 1e-7,
            "{removed}"
        );
    }
    let (b, p) = two_holes(10.1);
    builds(
        "chamfers 10.1 apart",
        &b,
        &both(p, &Ask::Chamfer(2.0)),
        1e-9,
    );
    for d in [9.99, 9.985, 9.5, 9.38, 9.0, 8.49, 8.1] {
        let (b, p) = two_holes(d);
        let out = run(&b, &both(p, &Ask::Round(2.0))).unwrap_or_else(|e| panic!("{d}: {e}"));
        let want = 2.0 * rim_round(3.0, 2.0) - rounds_overlap(d);
        let removed = vol(&b) - vol(&out);
        assert!((removed - want).abs() < 1e-7, "{d}: {removed}, {want}");
        sound(&format!("{d} apart"), &out);
    }
    let (b, p) = two_holes(9.5);
    too_large("chamfers 9.5 apart", &b, &both(p, &Ask::Chamfer(2.0)), 1.75);
}

/// What the rounds of `r` on two rims of radius 3, `d` apart, both take: at the depth
/// `r (1 - cos t)` each takes the disc of radius `3 + r (1 - sin t)`, and two of them share a
/// lens. `t` runs to where they part, as `e (1 - w^2)`, which leaves no root at that end.
fn shared_by_rims(d: f64, r: f64) -> f64 {
    let e = fmath::asin((3.0 + r - 0.5 * d) / r);
    let lens = |rho: f64| {
        let half = (0.5 * d / rho).min(1.0);
        2.0 * rho * rho * (fmath::acos(half) - half * (1.0 - half * half).sqrt())
    };
    let at = |w: f64| {
        let t = e * (1.0 - w * w);
        lens(3.0 + r - r * fmath::sin(t)) * r * fmath::sin(t) * 2.0 * w * e
    };
    simpson(at, 0.0, 1.0)
}

/// Rounds of two hole rims 9.5 apart either side of 1.75, where their bands touch. Past it the
/// bands cross on the top, each tangent to it there, and trim each other along a ridge under it:
/// one solid, clean in both modes, that has lost what each round takes, the part both take once.
/// The pin refuses these, and they were refused here while the two tori were (row `PF7255`).
#[test]
fn rounds_of_two_hole_rims_that_overlap_trim_each_other() {
    let (b, p) = two_holes(9.5);
    let whole = 6000.0 - 180.0 * PI;
    for r in [1.7, 1.8, 2.0, 2.5] {
        let both_take = if r > 1.75 {
            shared_by_rims(9.5, r)
        } else {
            0.0
        };
        let truth = whole - 2.0 * rim_round(3.0, r) + both_take;
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let case = format!("round {r} {proofs:?}");
            let (doc, stop) = (Document::default(), Stop::new());
            let (settings, mut scratch) = (Settings::new().with_proofs(proofs), Scratch::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let made = blend(&b, &asks(&b, &both(p, &Ask::Round(r))), &mut cx);
            let out = made.unwrap_or_else(|e| panic!("{case}: {e}")).done.body;
            let v = vol(&out);
            assert!((v - truth).abs() < 1e-6, "{case}: {v}, not {truth}");
            // the block's six, two holes and two bands
            assert_eq!(out.faces().count(), 10, "{case}");
            sound(&case, &out);
        }
    }
}

/// The foot of a boss and an edge of the face it stands on: the bands touch at `3 + 2 + 2`
/// from the edge to the axis.
#[test]
fn the_blends_of_a_boss_foot_and_an_edge_are_refused_where_their_bands_overlap() {
    let law = Ask::Law([1.0, 8.0 / 3.0, 1.0], ROUND);
    for d in [8.0, 7.1] {
        let (b, p) = boss_by_edge(d);
        builds(&format!("{d} from"), &b, &both(p, &Ask::Round(2.0)), 1e-9);
    }
    let (b, p) = boss_by_edge(7.1);
    builds("chamfers", &b, &both(p, &Ask::Chamfer(2.0)), 1e-9);
    let with_law = |p: [[f64; 3]; 2]| [(p[0], Ask::Round(2.0)), (p[1], law.clone())];
    builds("a law", &b, &with_law(p), 1e-6);
    for d in [6.99, 6.0] {
        let (b, p) = boss_by_edge(d);
        let fits = 0.5 * (d - 3.0);
        too_large(&format!("{d} from"), &b, &both(p, &Ask::Round(2.0)), fits);
    }
    let (b, p) = boss_by_edge(6.0);
    too_large("chamfers", &b, &both(p, &Ask::Chamfer(2.0)), 1.5);
    crosses("a law", &b, &with_law(p), &[]);
}

/// Rounds whose bands meet on the face they share name the radius where the bands touch, in
/// closed form: `(d - 3) / 2` for a boss foot `d` from an edge, to the bisection's last step and never past it (the pin's `bands_meet_at`,
/// searched to twice the radius: `bug:bands-meet-between-stations`). The radius named
/// builds.
#[test]
fn rounds_whose_bands_meet_name_the_radius_where_they_touch() {
    let (b, p) = boss_by_edge(6.0);
    let fits = match run(&b, &both(p, &Ask::Round(2.0))) {
        Err(InsertError::TooLarge { fits, .. }) => fits,
        other => panic!("{:?}", other.map(|b| vol(&b))),
    };
    assert!(fits <= 1.5 && fits > 1.5 - 1e-9, "{fits}");
    builds("boss by an edge", &b, &both(p, &Ask::Round(fits)), 1e-7);
}

/// A law `[a, m, a]` is the parabola with those Bezier points: `a + 2 (m - a) s (1 - s)`.
/// The integral of its square over a unit edge.
fn squared(a: f64, m: f64) -> f64 {
    let k = m - a;
    a * a + 2.0 * a * k / 3.0 + 2.0 * k * k / 15.0
}

/// Laws on two edges 10 apart: `[3, m, 3]` on both are 5 wide at `s (1 - s) = 1 / (m - 3)`,
/// so they touch at `m = 7` and cross twice past it.
#[test]
fn laws_on_two_edges_of_one_face_are_refused_where_their_bands_overlap() {
    let b = cube();
    let law = |m, s| both(FRONT_BACK, &Ask::Law([3.0, m, 3.0], s));
    let cross = |m: f64| {
        let off = 10.0 * f64::sqrt(0.25 - 1.0 / (m - 3.0));
        [[5.0 - off, 5.0, 10.0], [5.0 + off, 5.0, 10.0]]
    };
    for (m, section, a) in [
        (6.9, ROUND, 1.0 - PI / 4.0),
        (6.999, ROUND, 1.0 - PI / 4.0),
        (6.9, CHORD, 0.5),
    ] {
        let out = builds(&format!("{m}"), &b, &law(m, section), 1e-6);
        let (removed, want) = (1000.0 - vol(&out), 20.0 * a * squared(3.0, m));
        assert!((removed - want).abs() < 1e-5, "{m}: {removed}, {want}");
    }
    for m in [7.001, 7.1, 9.0] {
        crosses(&format!("{m}"), &b, &law(m, ROUND), &cross(m));
    }
    crosses("chords", &b, &law(9.0, CHORD), &cross(9.0));

    // a law with a constant: the law is 6 wide in the middle
    let with = |r| {
        [
            (FRONT_BACK[0], Ask::Law([3.0, 9.0, 3.0], ROUND)),
            (FRONT_BACK[1], Ask::Round(r)),
        ]
    };
    let out = builds("with 3.5", &b, &with(3.5), 1e-6);
    let want = 10.0 * (1.0 - PI / 4.0) * (squared(3.0, 9.0) + 3.5 * 3.5);
    assert!((1000.0 - vol(&out) - want).abs() < 1e-5);
    // and 5.5 where `s (1 - s) = 2.5 / 12`
    let off = 10.0 * f64::sqrt(0.25 - 2.5 / 12.0);
    let points = [[5.0 - off, 5.5, 10.0], [5.0 + off, 5.5, 10.0]];
    crosses("with 4.5", &b, &with(4.5), &points);
}

/// Laws on two edges of a face they do not run parallel on, and on a cylinder.
#[test]
fn laws_on_a_tapered_face_and_on_a_cylinder_are_refused_where_their_bands_overlap() {
    let b = prism(
        &[[0.0, 0.0], [20.0, 0.0], [20.0, 6.0], [0.0, 14.0]],
        0.0,
        10.0,
    );
    let edges = [[10.0, 0.0, 10.0], [10.0, 10.0, 10.0]];
    let law = |m| both(edges, &Ask::Law([2.0, m, 2.0], ROUND));
    builds("tapered", &b, &law(5.0), 1e-6);
    crosses("tapered", &b, &law(10.0), &[]);

    // 10 wide between two upright edges of a cylinder of radius 10: 5 from each is its middle,
    // where `[1, m, 1]` touch at `m = 9`; `[1, 10, 1]` cross a third along each way
    let y = f64::sqrt(75.0);
    let b = join(
        &boxed([-5.0, 0.0, 0.0], [10.0, 20.0, 20.0]),
        &rod([0.0; 3], 10.0, 20.0),
        BooleanOp::Intersect,
    );
    let law = |m| {
        both(
            [[5.0, y, 10.0], [-5.0, y, 10.0]],
            &Ask::Law([1.0, m, 1.0], ROUND),
        )
    };
    for m in [4.0, 6.0, 8.0] {
        builds(&format!("cylinder {m}"), &b, &law(m), 1e-5);
    }
    let points = [20.0 / 3.0, 40.0 / 3.0].map(|z| [0.0, 10.0, z]);
    crosses("cylinder", &b, &law(10.0), &points);
}

/// Either side of the touch, by shares of the distance that makes two points one vertex:
/// bands that overlap by more are refused, bands that clear each other by more build, and
/// between the two each is refused or is the body its blends make alone. So are the rounds of
/// two hole rims at any such overlap: their crease, where it is built, takes under 1e-12 from
/// what each removes.
#[test]
fn blends_within_a_few_reaches_of_touching_build_right_or_are_refused() {
    const REACH: f64 = 4e-5;
    for k in [-5.0, -2.0, -1.0, -0.5, 0.5, 1.0, 2.0, 5.0] {
        let off = k * REACH;
        let b = two_holes(10.0 + off);
        let c = boss_by_edge(7.0 + off);
        let law = both(FRONT_BACK, &Ask::Law([3.0, 7.0 - off, 3.0], ROUND));
        for (name, b, of) in [
            ("holes", &b.0, both(b.1, &Ask::Round(2.0))),
            ("boss", &c.0, both(c.1, &Ask::Round(2.0))),
            ("laws", &cube(), law),
        ] {
            let case = format!("{name} {k}");
            let built = run(b, &of).is_ok();
            if k >= 2.0 || (k <= -2.0 && name != "holes") {
                assert_eq!(built, k > 0.0, "{case}");
            }
            if built {
                builds(&case, b, &of, 1e-6);
            }
        }
    }
}

// ----------------------------------------------------------------------- the pin's tests

/// `wr_542_rounds_wider_than_half_the_end_are_refused`: both upright edges at one end of a
/// box 10 wide. (Their rails are parallel, so they overlap without crossing.) The pin refuses
/// 6 naming 5 (`TooLarge`); rule B (rows `PF3326`, re-truthed on purpose 12-14, docs/12
/// `equal-crossing-rounds-built-a-and-b`) builds the two rounds' `A ∩ B`, a crease along the
/// end's middle: the box less the union of the two corner sections, 7692.089143.
#[test]
fn wr_542_rounds_wider_than_half_the_end_build_a_and_b() {
    let b = boxed([0.0; 3], [40.0, 10.0, 20.0]);
    let of = |r| both([[40.0, 0.0, 10.0], [40.0, 10.0, 10.0]], &Ask::Round(r));
    let out = run(&b, &of(6.0)).unwrap_or_else(|e| panic!("6: {e}"));
    sound("6", &out);
    let want = 8000.0 - 20.0 * x::crossing_corners(6.0, 10.0);
    assert!(
        (vol(&out) - want).abs() < 1e-8,
        "6: {} vs {want}",
        vol(&out)
    );
    let out = builds("4", &b, &of(4.0), 1e-9);
    let want = 2.0 * 20.0 * 16.0 * (1.0 - PI / 4.0);
    assert!((8000.0 - vol(&out) - want).abs() < 1e-8);
}

/// `hole_rims_far_apart_are_not_sampled_in_pairs`' body: four rims chamfered in one call. (The
/// pin counts the pairs it samples; a pair here costs one distance search, no sample of
/// either support.)
#[test]
fn hole_rims_far_apart_are_chamfered_in_one_call() {
    let mut b = boxed([0.0; 3], [39.0, 39.0, 10.0]);
    let mut of = Vec::new();
    for (x, y) in [(13.0, 13.0), (26.0, 13.0), (13.0, 26.0), (26.0, 26.0)] {
        b = join(&b, &rod([x, y, -1.0], 2.0, 12.0), BooleanOp::Subtract);
        of.push(([x, y + 2.0, 10.0], Ask::Chamfer(0.5)));
    }
    let v = vol(&run(&b, &of).unwrap());
    let want = 15210.0 - 160.0 * PI - 4.0 * 0.125 * 2.0 * PI * (2.0 + 0.5 / 3.0);
    assert!((v - want).abs() <= 1e-9 * want, "{v} vs {want}");
}

/// `hole_rims_whose_bands_overlap_are_sampled_and_refused`: a strip 0.6 wide between two rims
/// chamfered 0.5.
#[test]
fn hole_rims_whose_bands_overlap_are_refused() {
    let mut b = boxed([0.0; 3], [20.0, 12.0, 10.0]);
    for x in [7.7, 12.3] {
        b = join(&b, &rod([x, 6.0, -1.0], 2.0, 12.0), BooleanOp::Subtract);
    }
    let of = both([[7.7, 8.0, 10.0], [12.3, 8.0, 10.0]], &Ask::Chamfer(0.5));
    too_large("0.5", &b, &of, 0.3);
}

/// The post of #1073, 14 x 6 x 10, and its four upright edges.
fn post() -> (Brep, [[f64; 3]; 4]) {
    let edges = [(0.0, 0.0), (14.0, 0.0), (14.0, 6.0), (0.0, 6.0)].map(|(x, y)| [x, y, 5.0]);
    (boxed([0.0; 3], [14.0, 6.0, 10.0]), edges)
}

/// #1073's `rounds_that_fit_are_kept`, `rounds_past_the_face_are_refused` and
/// `the_default_kernels_overlapping_bands_are_refused`: 3 is half the post's end. The pin
/// refuses past 3 naming 3 (`TooLarge`); rule B (row `PF3326`, re-truthed on purpose 12-14,
/// docs/12 `equal-crossing-rounds-built-a-and-b`) builds each end's two rounds' `A ∩ B`, a
/// crease along the end's middle: the post less the union of the corner sections.
#[test]
fn issue_1073_rounds_past_half_the_posts_end_build_a_and_b() {
    let (b, edges) = post();
    for r in [2.9, 3.0] {
        let v = vol(&run(&b, &edges.map(|p| (p, Ask::Round(r)))).unwrap());
        let want = 840.0 - 4.0 * 10.0 * r * r * (1.0 - PI / 4.0);
        assert!((v - want).abs() < 1e-7, "{r}: {v} vs {want}");
    }
    let a_and_b = |case: &str, of: &[([f64; 3], Ask)], r: f64| {
        let out = run(&b, of).unwrap_or_else(|e| panic!("{case}: {e}"));
        sound(case, &out);
        let want = 840.0 - 2.0 * 10.0 * x::crossing_corners(r, 6.0);
        assert!(
            (vol(&out) - want).abs() < 1e-8,
            "{case}: {} vs {want}",
            vol(&out)
        );
    };
    for r in [3.03, 3.0625, 3.5, 4.0] {
        a_and_b(&format!("{r}"), &edges.map(|p| (p, Ask::Round(r))), r);
    }
    // `the_default_kernels_radius_law_notes_the_overlap`: a law of 3.5 all along does not
    // vary, so it is the radius 3.5 (`Size::law`, row PF1244), built as above
    a_and_b(
        "law 3.5",
        &edges.map(|p| (p, Ask::Law([3.5; 3], ROUND))),
        3.5,
    );
}

/// #1073's `all_edges_that_fit_are_kept`.
#[test]
fn issue_1073_all_twelve_edges_that_fit_are_kept() {
    let (b, _) = post();
    let doc = Document::default();
    let ask = BlendAsk {
        edges: b.edges().map(scx_brep::Edge::id).collect(),
        size: Size::Radius(mm(2.5)),
        section: ROUND,
    };
    let out = blend(&b, &[ask], &mut PlainCx::new().cx(&doc)).unwrap();
    // the post shrunk by the radius, grown by the ball
    let [x, y, z] = [9.0, 1.0, 5.0];
    let want = x * y * z
        + 2.0 * 2.5 * (x * y + y * z + z * x)
        + PI * 6.25 * (x + y + z)
        + 4.0 / 3.0 * PI * 15.625;
    let v = vol(&out.done.body);
    assert!((v - want).abs() < 1e-7, "{v} vs {want}");
}

/// tangency-labs/solidcraft#18178, the pin's
/// `chamfers_crossing_at_a_ring_corner_are_refused_and_apart_build`: a disc less a triangle.
/// The triangle's chamfers of `d` meet `2 d` out from each 60 degree corner, `12.124 + 2 d`
/// from the axis, past the rim chamfer's rail at `14.5 - d` from `d = 0.792`. The pin refuses
/// 0.8. Here the crease trim takes the chamfers off one after another, so what lies in both
/// goes once and they meet in a mitre: the body is right, held to its sections' areas.
#[test]
fn chamfers_crossing_at_a_ring_corner_are_mitred_and_apart_build() {
    let c = 7.0 * f64::sqrt(3.0);
    let tri = [[c, 0.0], [-0.5 * c, 10.5], [-0.5 * c, -10.5]];
    let ring = join(
        &rod([0.0; 3], 14.5, 40.0),
        &prism(&tri, -1.0, 41.0),
        BooleanOp::Subtract,
    );
    let edges = [
        [-14.5, 0.0, 40.0],
        [0.25 * c, 5.25, 40.0],
        [-0.5 * c, 0.0, 40.0],
        [0.25 * c, -5.25, 40.0],
    ];
    let of = |d| edges.map(|p| (p, Ask::Chamfer(d)));
    // what a section takes off, its chamfers `g` in: the rim's ring and the triangle's border,
    // less three corners that lie in both, each twice a triangle less a sector
    let both = |g: f64| {
        let (rail, tip) = (14.5 - g, c + 2.0 * g);
        if tip <= rail {
            return 0.0;
        }
        // where the border's side, 30 degrees off the axis, meets the rail
        let along = tip * f64::sqrt(0.75) - f64::sqrt(rail * rail - 0.25 * tip * tip);
        let (x, y) = (tip - along * f64::sqrt(0.75), 0.5 * along);
        3.0 * (tip * y - rail * rail * fmath::atan2(y, x))
    };
    let taken = |g: f64| {
        PI * (14.5 * 14.5 - (14.5 - g) * (14.5 - g)) + 63.0 * g + 27f64.sqrt() * g * g - both(g)
    };
    let whole = vol(&ring);
    let cross = (14.5 - c) / 3.0;
    for d in [0.5, 0.8] {
        let out = run(&ring, &of(d)).unwrap();
        sound(&format!("{d}"), &out);
        let near = cross.min(d);
        let want = whole - simpson(taken, 0.0, near) - simpson(taken, near, d);
        let v = vol(&out);
        assert!((v - want).abs() < 1e-8, "{d}: {v} vs {want}");
    }
}

/// The pin's `overlapping_rounds_are_refused_and_rounds_that_fit_close` (#871): both ends of a
/// stepped block with a window, all round: the wall between them is 1.26 thick. The pin
/// refuses radius 1; here the crease trim mitres the rounds along the wall, as above. The
/// closed form is the mitre's, asked as such. The default (`Auto`) sweeps the window's turns
/// as the pin's `Turn::Auto` does: at 0.5 and 0.62 the pin builds 3874.379319077074 and
/// 3868.200395165884 (row `PF2594`, measured on the pin; its mitre gives the closed form).
#[test]
fn issue_871_rounds_wider_than_half_the_wall_are_mitred() {
    const A: f64 = 12.744_373_655_385_26;
    const B: f64 = 22.692_759_633_669_36;
    let b = join(
        &join(
            &boxed([9.5, 8.0, 0.0], [14.0, 21.5, 10.0]),
            &boxed([9.5, A, 10.0], [14.0, B - A, 10.0]),
            BooleanOp::Union,
        ),
        &boxed([9.5, 14.0, 7.0], [14.0, 5.2, 7.1]),
        BooleanOp::Subtract,
    );
    let yz = [
        (A, 15.0),
        (0.5 * (8.0 + A), 10.0),
        (8.0, 5.0),
        (18.75, 0.0),
        (29.5, 5.0),
        (0.5 * (B + 29.5), 10.0),
        (B, 15.0),
        (0.5 * (A + B), 20.0),
        (16.6, 7.0),
        (14.0, 10.55),
        (16.6, 14.1),
        (19.2, 10.55),
    ];
    let of = |r: f64| -> Vec<_> {
        [23.5, 9.5]
            .iter()
            .flat_map(|&x| yz.map(|(y, z)| ([x, y, z], Ask::Round(r))))
            .collect()
    };
    let whole = vol(&b);
    let wall = 14.0 - A;
    for (r, pin) in [(0.5, 3_874.379_319_077_074), (0.62, 3_868.200_395_165_884)] {
        let out = run_turned(&b, &of(r), TurnChoice::Auto).unwrap();
        sound(&format!("auto {r}"), &out);
        let v = vol(&out);
        assert!((v - pin).abs() < 1e-8, "auto {r}: {v} vs the pin's {pin}");
    }
    for r in [0.5, 0.62, 1.0] {
        let out = run_turned(&b, &of(r), TurnChoice::Mitre).unwrap();
        sound(&format!("{r}"), &out);
        // a section the rounds are `g` in from: 107.6 of outline and window, their mitred
        // corners cancelling, less the strip of the wall in both
        let taken = |t: f64| {
            let g = r * (1.0 - fmath::cos(t));
            let both = (2.0 * g - wall).max(0.0) * (4.1 + 2.0 * g);
            (107.6 * g - both) * r * fmath::cos(t)
        };
        let meet = fmath::acos((1.0 - 0.5 * wall / r).max(0.0));
        let want = 2.0 * (simpson(taken, 0.0, meet) + simpson(taken, meet, 0.5 * PI));
        let v = vol(&out);
        assert!((whole - v - want).abs() < 1e-8, "{r}: {} {want}", whole - v);
    }
}

/// A slab with a slot and a trench, the land between them 1 wide at `y = 2` and `1 + skew` at
/// `y = 11`, the trench's wall turned by `tilt`; and the land's two edges.
fn land(skew: f64, tilt: f64) -> (Brep, [[f64; 3]; 2]) {
    let slab = boxed([0.0; 3], [230.0, 96.0, 18.0]);
    let slot = [
        [55.0, 2.0],
        [225.0, 2.0],
        [225.0, 11.0],
        [55.0 + skew, 11.0],
    ];
    let wall = |y: f64| 54.0 + y * tilt;
    let trench = [
        [34.0, 0.75],
        [wall(0.75), 0.75],
        [wall(12.25), 12.25],
        [34.0, 12.25],
    ];
    let b = join(&slab, &prism(&slot, 5.0, 19.0), BooleanOp::Subtract);
    let b = join(&b, &prism(&trench, 11.25, 19.0), BooleanOp::Subtract);
    (b, [[55.0 + 0.5 * skew, 6.5, 18.0], [wall(6.5), 6.5, 18.0]])
}

/// tangency-labs/solidcraft#21417, the pin's `chamfers_consuming_a_skewed_land_are_refused_with_fit`
/// and `chamfers_on_a_land_with_tilted_trench_plane_or_hole_are_refused_with_fit`. A land as good
/// as parallel is refused by the walls the chamfers break through, without the pin's fit.
#[test]
fn chamfers_wider_than_half_a_land_are_refused() {
    let of = |p, d: f64| both(p, &Ask::Chamfer(d));
    for skew in [0.0, 1.4e-14, 1e-10, 1e-6, 1e-5, 1e-4, 1e-3, -1e-6, 1.0] {
        let (b, p) = land(skew, 0.0);
        for d in [0.49, 0.498] {
            builds(&format!("skew {skew:e}, {d}"), &b, &of(p, d), 1e-8);
        }
        for d in [0.502, 0.9, 1.0] {
            assert!(run(&b, &of(p, d)).is_err(), "skew {skew:e}, {d}");
        }
    }
    // the land narrowest at the slot's corner, the slot's side leaning `atan(1 / 9)`
    let (b, p) = land(1.0, 0.0);
    let cos = 9.0 / f64::sqrt(82.0);
    for d in [0.502, 0.9] {
        too_large(&format!("{d}"), &b, &of(p, d), cos / (1.0 + cos));
    }
    for tilt in [1e-15, 1e-12, 1e-10] {
        let (b, p) = land(0.0, tilt);
        builds(&format!("tilt {tilt:e}"), &b, &of(p, 0.49), 1e-8);
        assert!(run(&b, &of(p, 1.0)).is_err(), "tilt {tilt:e}");
    }
    // a hole in the land, and one over its narrow end
    let holed = |skew: f64, y: f64, r: f64| {
        let (b, p) = land(skew, 0.0);
        (
            join(&b, &rod([54.5, y, 5.0], r, 14.0), BooleanOp::Subtract),
            p,
        )
    };
    let (b, p) = holed(1e-6, 6.5, 0.25);
    builds("hole", &b, &of(p, 0.2), 1e-8);
    assert!(run(&b, &of(p, 1.0)).is_err(), "hole");
    let (b, p) = holed(1.0, 2.0, 0.5);
    assert!(run(&b, &of(p, 1.0)).is_err(), "hole over the end");
}

/// Chamfers on a land name the scale where their bands touch on the top face, in closed form
/// (the pin's `planar_bands` contact): the slot's side leaning `atan(1 / 9)` meets the trench
/// wall's band on their weighted bisector at `cos / (1 + cos)`, and the size named builds. (A
/// land as good as parallel is refused first by the walls the chamfers break through.)
#[test]
fn chamfers_on_a_skewed_land_name_where_their_bands_touch() {
    let of = |p, d: f64| both(p, &Ask::Chamfer(d));
    let (b, p) = land(1.0, 0.0);
    let cos = 9.0 / f64::sqrt(82.0);
    let exact = cos / (1.0 + cos);
    for d in [0.502, 0.9] {
        match run(&b, &of(p, d)) {
            Err(InsertError::TooLarge { fits, .. }) => {
                assert!(
                    (fits - exact).abs() <= 1e-9 * exact,
                    "{d}: {fits}, exactly {exact}"
                );
                builds(&format!("{d} at the fit"), &b, &of(p, fits), 1e-8);
            }
            other => panic!("{d}: {:?}", other.map(|b| vol(&b))),
        }
    }
}

/// Equal chamfers whose bands meet on a face that is not a plane's band pair (a hole rim's
/// band is bounded by a cylinder) name the size where the bands touch as the rounds of the
/// same offset do (the pin's `bands_meet_at` on the chamfers' ball): two hole rims 9.5 apart
/// at 1.75 and a boss foot 6 from an edge at 1.5, to 1e-9, and the size named builds.
#[test]
fn chamfers_whose_bands_meet_off_a_plane_name_where_they_touch() {
    for (case, (b, p), exact) in [
        ("two holes", two_holes(9.5), 1.75),
        ("boss by an edge", boss_by_edge(6.0), 1.5),
    ] {
        let fits = match run(&b, &both(p, &Ask::Chamfer(2.0))) {
            Err(InsertError::TooLarge { fits, .. }) => fits,
            other => panic!("{case}: {:?}", other.map(|b| vol(&b))),
        };
        // the radius found is read back through the offset at the measured wedge: a rounding
        assert!((fits - exact).abs() < 1e-9, "{case}: {fits}");
        builds(case, &b, &both(p, &Ask::Chamfer(fits)), 1e-7);
    }
}

/// Row `PF776`, kept as a record: the body the blends of two hole rims would build with their
/// bands' refusal off, rounds of 2 on rims of 3, 9.99 apart (taken by hand with the refusal
/// disabled, as no build path makes it now). Each round's band reaches 2 past its rim, so the
/// two bands' edges on the top are circles of radius 5 about axes 9.99 apart: they cross on
/// the plane between the axes, at `sqrt(25 - 4.995^2)` either side of the holes' line. The
/// loops rule alone (`scx_check::loops_cross`) finds exactly those two crossings of the top
/// face, nothing undecided, and `check` under `Scope::Full` reports them.
#[test]
fn the_body_of_rounds_on_two_hole_rims_whose_bands_cross_has_loops_that_cross() {
    let b = scx_record::read_text(
        include_str!("data/wrong_rim_bands_cross_9_99.txt"),
        &Document::default(),
        scx_record::Limits::default(),
    )
    .unwrap();
    let doc = Document::default();
    let mut plain = PlainCx::new();
    let found = scx_check::loops_cross(&b, &mut plain.cx(&doc)).unwrap();
    assert!(found.undecided.is_empty(), "{:?}", found.undecided);
    let half = (25.0_f64 - 4.995 * 4.995).sqrt();
    let mut ys: Vec<f64> = found
        .list
        .iter()
        .map(|x| match x {
            scx_check::Finding::LoopsCross {
                witness,
                depth,
                allowed,
                ..
            } => {
                assert!(depth.lower() > allowed.mm(), "{x:?}");
                assert!((witness.x - 15.0).abs() < 1e-9 && (witness.z - 10.0).abs() < 1e-9);
                witness.y
            }
            _ => panic!("{x:?}"),
        })
        .collect();
    ys.sort_by(f64::total_cmp);
    assert_eq!(ys.len(), 2, "{ys:?}");
    assert!((ys[0] - (10.0 - half)).abs() < 1e-6, "{ys:?}");
    assert!((ys[1] - (10.0 + half)).abs() < 1e-6, "{ys:?}");
    let full = scx_check::check(&b, &mut plain.cx(&doc), Scope::Full).unwrap();
    let n = full
        .list
        .iter()
        .filter(|x| matches!(x, scx_check::Finding::LoopsCross { .. }))
        .count();
    assert_eq!(n, 2, "{:?}", full.list);
}

/// The pin's `boss_on_disc` (`blend_crossing.rs`, #20532): a disc r 20, 10 high, with a boss
/// r 10, 1 high, on its top and a bore r 6 through both; the boss's bottom and top rim edges,
/// at the near side of the wall.
fn boss_on_disc() -> (Brep, [[f64; 3]; 2]) {
    let disc = rod([0.0; 3], 20.0, 10.0);
    let boss = rod([0.0, 0.0, 10.0], 10.0, 1.0);
    let joined = join(&disc, &boss, BooleanOp::Union);
    let bore = rod([0.0; 3], 6.0, 11.0);
    let part = join(&joined, &bore, BooleanOp::Subtract);
    (part, [[0.0, -10.0, 10.0], [0.0, -10.0, 11.0]])
}

/// The pin's `rounds_as_high_as_a_boss_wall_on_both_its_edges_are_refused` (#20532): both
/// rounds of the 1 high boss wall at once. Truth: the concave round of radius `r` at the wall's
/// foot runs up the wall to height `r`, the convex one at its top down to `1 - r`, so their
/// bands meet on the wall at r 0.5. Below that they build; from there to the wall's height
/// they are refused naming 0.5 (at 0.999 99 each rail runs 1e-5 short of the other's edge,
/// wholly inside the other's band, and is found so before the build, `touch::rail_in_band`;
/// main built a body there whose volume could not be read). At the wall's height each rail
/// lies on the other round's edge; past it the foot round's rail leaves the wall. Both are
/// refused naming 0.5 too, as the pin's test refuses 1 (`TooLarge` 0.5): its bands meet on the
/// wall below the asked size (row `PF4208`; before it, scx refused them unported, BL16).
#[test]
fn rounds_as_high_as_a_boss_wall_on_both_its_edges_are_refused() {
    let (part, pts) = boss_on_disc();
    let out = run(&part, &both(pts, &Ask::Round(0.5))).unwrap();
    sound("r 0.5", &out);
    for r in [0.6, 0.99, 0.999_99] {
        too_large(&format!("r {r}"), &part, &both(pts, &Ask::Round(r)), 0.5);
    }
    for r in [1.0, 1.000_01] {
        too_large(&format!("r {r}"), &part, &both(pts, &Ask::Round(r)), 0.5);
    }
}
