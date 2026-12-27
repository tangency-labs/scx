// Written for solidcorex. Apache-2.0.
//! A round or chamfer that reaches a closed cavity opens into it (row `PF7217`,
//! solidcraft#34666, the pin's #34856): the blend of the part before the cavity was cut, less
//! the cavity. Every volume is that set's in closed form, or by Simpson's rule on sections in
//! closed form. The pin's tests: `blend.rs::a_round_reaching_into_a_void_opens_into_it`,
//! `blend_hollow.rs::a_round_into_an_internal_void_sphere_opens_into_it`,
//! `a_round_into_a_void_beside_a_hollow_holding_a_ball_keeps_the_ball`,
//! `a_stopped_round_into_a_void_is_a_stop`, `past_voids.rs::a_void_s_walls_keep_their_attributes`,
//! and SolidCraft's two of `issue_1080_tests`.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use std::collections::BTreeSet;
use std::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_4, PI};

use scx_blend::{BlendAsk, BlendOptions, Chamfer, InsertError, Size, Voids, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::bodies::made;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn frame(o: [f64; 3]) -> Frame {
    Frame::new(Point3::new(o[0], o[1], o[2]), Vec3::Z, Vec3::X).unwrap()
}

fn bx(lo: [f64; 3], hi: [f64; 3]) -> Brep {
    let d = [0, 1, 2].map(|i| mm(hi[i] - lo[i]));
    made::block(&frame(lo), d, &Document::default())
        .unwrap()
        .body
}

fn ball(centre: [f64; 3], r: f64) -> Brep {
    made::sphere(&frame(centre), mm(r), &Document::default())
        .unwrap()
        .body
}

fn op(a: &Brep, b: &Brep, how: BooleanOp) -> Brep {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, how, &mut cx).unwrap().body
}

fn minus(a: &Brep, b: &Brep) -> Brep {
    op(a, b, BooleanOp::Subtract)
}

fn edge_at(body: &Brep, q: [f64; 3]) -> EdgeId {
    let q = Point3::new(q[0], q[1], q[2]);
    body.edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => curve.point(interval.mid()).distance(q) < 1e-6,
            EdgeShape::Collapsed => false,
        })
        .unwrap_or_else(|| panic!("no edge at {q:?}"))
        .id()
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-13).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The solid regions and the closed cavities.
fn regions(b: &Brep) -> [usize; 2] {
    let solid = b.regions().filter(|r| r.is_solid()).count();
    [solid, b.regions().len() - solid - 1]
}

fn round(edges: Vec<EdgeId>, r: f64) -> BlendAsk {
    BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    }
}

fn chamfer(edge: EdgeId, d: f64) -> BlendAsk {
    BlendAsk {
        edges: vec![edge],
        size: Size::Chamfer(Chamfer::Equal(mm(d))),
        section: Section::Chord,
    }
}

fn with(
    b: &Brep,
    ask: BlendAsk,
    voids: Voids,
    proofs: Proofs,
    stop: &Stop,
) -> Result<scx_blend::Blended, InsertError> {
    let opts = BlendOptions {
        voids,
        ..BlendOptions::default()
    };
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let mut scratch = Scratch::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, stop, &NoTrace);
    blend_with(b, &[ask], &opts, &mut cx)
}

/// `b` with `ask`, Full clean with nothing undecided.
fn built(b: &Brep, ask: BlendAsk) -> scx_blend::Blended {
    let done = with(b, ask, Voids::Open, Proofs::Prove, &Stop::new()).unwrap();
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(&done.done.body, &mut cx, Scope::Full).unwrap();
    assert_eq!(report.class, Class::Solid);
    assert!(report.is_clean(), "{report:?}");
    done
}

fn close(got: f64, want: f64, by: f64, what: &str) {
    assert!((got - want).abs() < by, "{what}: {got} against {want}");
}

/// 40 x 20 x 20 with the closed cavity 30..38, 2..18, 10..18: 2 mm walls at the edge x = 40,
/// z = 20, which is 20 long.
fn walled() -> (Brep, EdgeId) {
    let b = minus(
        &bx([0.0; 3], [40.0, 20.0, 20.0]),
        &bx([30.0, 2.0, 10.0], [38.0, 18.0, 18.0]),
    );
    let e = edge_at(&b, [40.0, 10.0, 20.0]);
    (b, e)
}

const WALLED: f64 = 16_000.0 - 1_024.0;

/// With `u`, `v` the distances in from the edge's faces, the cavity is `u, v >= 2` there and its
/// corner is `2 sqrt 2` from the edge. A round of 5 passes `5 (sqrt 2 - 1) = 2.07` from the edge
/// and clears it; one of 7 passes at 2.90 and takes, of the cavity's section, the part of the
/// square `x, y <= 5` past the circle `x^2 + y^2 = 49`: the integral of `5 - sqrt(49 - x^2)` from
/// `sqrt 24` to 5. A chamfer of 3 clears the corner at `u + v = 4`; one of 6 passes it by a
/// triangle of `(6 - 4)^2 / 2`. The cavity is 16 long. Where it stays closed the body has it as a
/// region; opened, its walls bound the outside. Each wall is still named by what it was.
#[test]
fn a_blend_through_the_wall_opens_the_cavity_and_a_smaller_one_leaves_it() {
    let (b, e) = walled();
    let in_cavity = |p: Point3| p.x > 29.0 && p.x < 39.0;
    let cavity: Vec<FaceId> = b
        .faces()
        .filter(|f| f.uses().all(|u| in_cavity(u.start().point())))
        .map(scx_brep::Face::id)
        .collect();
    assert_eq!(cavity.len(), 6);
    let root = 24.0_f64.sqrt();
    let past = 5.0 * (5.0 - root) - 24.5 * (fmath::asin(5.0 / 7.0) - fmath::asin(root / 7.0));
    let area = |r: f64| (1.0 - FRAC_PI_4) * r * r;
    for (what, ask, taken, closed) in [
        ("round 5", round(vec![e], 5.0), area(5.0) * 20.0, 1),
        (
            "round 7",
            round(vec![e], 7.0),
            area(7.0) * 20.0 - past * 16.0,
            0,
        ),
        ("chamfer 3", chamfer(e, 3.0), 4.5 * 20.0, 1),
        ("chamfer 6", chamfer(e, 6.0), 18.0 * 20.0 - 2.0 * 16.0, 0),
    ] {
        let made = built(&b, ask);
        let body = &made.done.body;
        close(vol(body), WALLED - taken, 1e-8, what);
        assert_eq!(regions(body), [1, closed], "{what}");
        assert_eq!(body.faces().count(), 13, "{what}");
        assert_eq!(made.made.len(), 1, "{what}");
        assert!(body.face(made.made[0].face()).is_some(), "{what}");
        for &wall in &cavity {
            let now = made.done.changes.faces.kept(wall);
            assert_eq!(now.len(), 1, "{what}: {wall:?} went to {now:?}");
            assert!(body.face(now[0]).is_some(), "{what}");
        }
        if closed == 1 {
            in_its_place(&b, (body, &made.done.changes), &cavity, what);
        }
    }
}

/// The cut runs the full 20 mm. Only 16 mm of it can overlap the cavity, where
/// the material was already missing (#287). The opening is a hole in the blend face.
fn opens(b: &Brep, ask: BlendAsk, area: f64, overlap: f64, what: &str) {
    use crate::sc::with_cx;

    let made = with_cx(|cx| scx_blend::blend(b, &[ask], cx))
        .unwrap_or_else(|err| panic!("{what}: {err:?}"));
    let body = &made.done.body;
    let report = with_cx(|cx| scx_check::check(body, cx, Scope::Full)).unwrap();
    assert_eq!(report.class, Class::Solid, "{what}");
    assert!(report.is_proved(), "{what}: {report:?}");
    close(vol(body), WALLED - 20.0 * area + 16.0 * overlap, 1e-8, what);
    assert_eq!(regions(body), [1, 0], "{what}");
    let solid = body.regions().find(|r| r.is_solid()).unwrap();
    assert_eq!(solid.shells().count(), 1, "{what}");
    assert_eq!(made.made.len(), 1, "{what}");
    let face = body.face(made.made[0].face()).unwrap();
    assert_eq!(face.loops().len(), 2, "{what}");
}

/// At distances `u, v` from the two faces, the cut `u/7 + v/d <= 1` overlaps the cavity
/// `u, v >= 2` in a similar triangle with side lengths scaled by `1 - 2/7 - 2/d`.
/// At 30 degrees the second setback is `7 tan(π/6) = 7 / sqrt(3)`.
#[test]
fn chamfers_by_two_distances_or_an_angle_open_the_cavity() {
    use std::f64::consts::FRAC_PI_6;

    let (b, e) = walled();
    let along = b.edge(e).unwrap().fins().next().unwrap().face;
    let distances = Chamfer::Distances {
        first: mm(7.0),
        second: mm(4.0),
        along,
    };
    let angle = Chamfer::DistanceAngle {
        distance: mm(7.0),
        angle: FRAC_PI_6,
        along,
    };
    for (what, kind, d) in [
        ("7 x 4", distances, 4.0),
        ("7 at 30 degrees", angle, 7.0 / 3.0_f64.sqrt()),
    ] {
        let ask = BlendAsk {
            edges: vec![e],
            size: Size::Chamfer(kind),
            section: Section::Chord,
        };
        let area = 7.0 * d / 2.0;
        let scale = 1.0 - 2.0 / 7.0 - 2.0 / d;
        opens(&b, ask, area, area * scale * scale, what);
    }
}

/// A right-angle chord spans `r sqrt(2)`. From the round's centre the cavity reaches
/// `s = r - 2` on both axes. Its part outside the circle is the integral of
/// `s - sqrt(r² - x²)` from `sqrt(r² - s²)` to `s`.
#[test]
fn rounds_by_chord_or_radius_law_open_the_cavity() {
    use scx_blend::EdgeLaw;
    use scx_surface::blend::{LawRound, Measure};

    let (b, e) = walled();
    let from = b.edge(e).unwrap().ends()[0];
    let law = EdgeLaw::new(Measure::Radius, LawRound::RollingBall, &[mm(8.0); 2], from).unwrap();
    for (what, size, r) in [
        ("chord 10", Size::ChordWidth(mm(10.0)), 10.0 * FRAC_1_SQRT_2),
        // Size::law reduces equal radii to one radius. Exercise the law itself too.
        ("radius 8 to 8", Size::law(law.clone()), 8.0),
        ("explicit law 8 to 8", Size::Law(law.into()), 8.0),
    ] {
        let ask = BlendAsk {
            edges: vec![e],
            size,
            section: Section::Circle,
        };
        let s = r - 2.0;
        let root = (r * r - s * s).sqrt();
        let overlap = s * (s - root) - r * r * (fmath::asin(s / r) - FRAC_PI_4);
        opens(&b, ask, (1.0 - FRAC_PI_4) * r * r, overlap, what);
    }
}

/// Each of the `walls` of `b`, their edges and corners, went to one of its kind where it was.
fn in_its_place(b: &Brep, (now, c): (&Brep, &scx_brep::Changes), walls: &[FaceId], what: &str) {
    let one = |n: usize, id: &dyn std::fmt::Debug| assert_eq!(n, 1, "{what}: {id:?}");
    let same = |p: Point3, q: Point3| assert!(p.distance(q) < 1e-12, "{what}: {p:?} {q:?}");
    let corners = |f: scx_brep::Face<'_>| {
        let mut all: Vec<[f64; 3]> = f.uses().map(|u| u.start().point().to_array()).collect();
        all.sort_by(|a, b| a.partial_cmp(b).unwrap());
        all
    };
    let (mut edges, mut vertices) = (BTreeSet::new(), BTreeSet::new());
    for &w in walls {
        let to = c.faces.kept(w);
        one(to.len(), &w);
        let (was, is) = (b.face(w).unwrap(), now.face(to[0]).unwrap());
        let (was_at, is_at) = (corners(was), corners(is));
        assert_eq!(was_at.len(), is_at.len(), "{what}: {w:?}");
        for (p, q) in was_at.iter().zip(&is_at) {
            same(Point3::new(p[0], p[1], p[2]), Point3::new(q[0], q[1], q[2]));
        }
        for u in was.uses() {
            edges.insert(u.edge().id());
            vertices.insert(u.start().id());
        }
    }
    assert_eq!([edges.len(), vertices.len()], [12, 8], "{what}");
    let middle = |e: scx_brep::Edge<'_>| match e.shape() {
        EdgeShape::Curve { curve, interval } => curve.point(interval.mid()),
        EdgeShape::Collapsed => panic!("{what}: collapsed"),
    };
    for e in edges {
        let to = c.edges.kept(e);
        one(to.len(), &e);
        same(middle(b.edge(e).unwrap()), middle(now.edge(to[0]).unwrap()));
    }
    for v in vertices {
        let to = c.vertices.kept(v);
        one(to.len(), &v);
        same(
            b.vertex(v).unwrap().point(),
            now.vertex(to[0]).unwrap().point(),
        );
    }
}

/// The same under `Proofs::Sample`.
#[test]
fn a_round_opens_the_cavity_under_sample_too() {
    let (b, e) = walled();
    let ask = chamfer(e, 6.0);
    let made = with(&b, ask, Voids::Open, Proofs::Sample, &Stop::new()).unwrap();
    close(vol(&made.done.body), WALLED - 328.0, 1e-8, "chamfer 6");
}

/// Asked to keep cavities, the round is refused by name with its fit under the `4 + 2 sqrt 2`
/// the wall opens at, and the smaller round builds with its cavity as it was.
#[test]
fn a_cavity_kept_refuses_the_round_and_names_its_fit() {
    let (b, e) = walled();
    let ask = |r| round(vec![e], r);
    let keep = |r| with(&b, ask(r), Voids::Keep, Proofs::Prove, &Stop::new());
    let Err(InsertError::BreaksThrough(why)) = keep(7.0) else {
        panic!("a round of 7 opened a cavity asked to be kept");
    };
    let fit = why.fit().unwrap().mm();
    let opens = 4.0 + 2.0 * 2.0_f64.sqrt();
    // the pin's fit margin: a thousand of the edge's accuracy, the zone of 1e-5 here
    assert!((fit - (opens - 1e-2)).abs() < 1e-9, "{fit}");
    assert_eq!(regions(&keep(5.0).unwrap().done.body), [1, 1]);
}

/// A cavity wholly in what the round takes: 0.4 x 2 x 0.4, 0.4 in from both faces
/// of a 10 cube's edge, it ends 0.8 in, `6.2 sqrt 2 = 8.77` from the axis of a round of 7. The round's body is the
/// one without it. (Kept, it is refused: `swallowed_shells.rs`.)
#[test]
fn a_cavity_wholly_taken_by_the_round_goes_with_it() {
    let b = minus(
        &bx([0.0; 3], [10.0; 3]),
        &bx([9.2, 4.0, 9.2], [9.6, 6.0, 9.6]),
    );
    let e = edge_at(&b, [10.0, 5.0, 10.0]);
    let body = built(&b, round(vec![e], 7.0)).done.body;
    close(vol(&body), CUBE_R7, 1e-9, "round 7");
    assert_eq!(regions(&body), [1, 0]);
    assert_eq!(body.faces().count(), 7);
}

/// The 10 cube with one edge rounded 7.
const CUBE_R7: f64 = 1000.0 - (1.0 - FRAC_PI_4) * 490.0;

/// 40 x 30 x 20 with its upright edges rounded 5, less `voids`; the top rim's eight edges.
fn rounded(voids: &[Brep]) -> (Brep, Vec<EdgeId>) {
    let b = bx([0.0; 3], [40.0, 30.0, 20.0]);
    let uprights = [[0.0, 0.0], [40.0, 0.0], [40.0, 30.0], [0.0, 30.0]]
        .map(|[x, y]| edge_at(&b, [x, y, 10.0]))
        .to_vec();
    let mut b = built(&b, round(uprights, 5.0)).done.body;
    for v in voids {
        b = minus(&b, v);
    }
    let c = 5.0 - 5.0 * FRAC_1_SQRT_2;
    let rim = [
        [20.0, 0.0],
        [20.0, 30.0],
        [0.0, 15.0],
        [40.0, 15.0],
        [c, c],
        [40.0 - c, c],
        [40.0 - c, 30.0 - c],
        [c, 30.0 - c],
    ]
    .map(|[x, y]| edge_at(&b, [x, y, 20.0]))
    .to_vec();
    (b, rim)
}

/// What a round of `r` takes off the top rim with no cavity: the section over the straight runs,
/// 100 long, and by Pappus round the four corners.
fn rim_taken(r: f64) -> f64 {
    let q = 1.0 - FRAC_PI_4;
    q * r * r * 100.0 + 2.0 * PI * r * r * (5.0 * q - (5.0 / 6.0 - FRAC_PI_4) * r)
}

/// The part of a ball of radius `big` past a straight round of radius `r` whose axis is `d` from
/// the ball's centre, all of it in the round's corner: across the axis at `s` from the centre a
/// disc of radius `sqrt(big^2 - s^2)`, less the two circles' overlap, by Simpson's rule.
fn beyond(r: f64, d: f64, big: f64) -> f64 {
    let outside = |rho: f64| {
        if d + rho <= r {
            return 0.0;
        }
        let a = ((d * d + rho * rho - r * r) / (2.0 * d * rho)).clamp(-1.0, 1.0);
        let b = ((d * d + r * r - rho * rho) / (2.0 * d * r)).clamp(-1.0, 1.0);
        let k = (-d + rho + r) * (d + rho - r) * (d - rho + r) * (d + rho + r);
        let overlap = rho * rho * fmath::acos(a) + r * r * fmath::acos(b) - 0.5 * k.max(0.0).sqrt();
        PI * rho * rho - overlap
    };
    let end = (big * big - (r - d) * (r - d)).sqrt();
    let n = 20_000;
    let h = 2.0 * end / f64::from(n);
    let sum: f64 = (0..=n)
        .map(|i| {
            let s = f64::from(i) * h - end;
            let w = match i {
                0 => 1.0,
                i if i == n => 1.0,
                i if i % 2 == 1 => 4.0,
                _ => 2.0,
            };
            w * outside((big * big - s * s).max(0.0).sqrt())
        })
        .sum();
    sum * h / 3.0
}

/// The balls of solidcraft#34666, 0.01 under the faces of a rounded box, its rim rounded 2: one by
/// the run along x, a smaller one there, one by the run along y. The last ball, clear of the
/// round, keeps its cavity.
#[test]
fn a_rim_round_opens_into_a_ball_behind_it() {
    for (centre, big, off) in [
        ([20.0, 1.91, 18.09], 1.9, 0.09),
        ([20.0, 1.52, 18.48], 1.5, 0.48),
        ([1.91, 15.0, 18.09], 1.9, 0.09),
        ([20.0, 6.0, 14.0], 1.9, 0.0),
    ] {
        let (b, rim) = rounded(&[ball(centre, big)]);
        let before = vol(&b);
        let body = built(&b, round(rim, 2.0)).done.body;
        let (lens, closed) = if off > 0.0 {
            (beyond(2.0, off * 2.0_f64.sqrt(), big), 0)
        } else {
            (0.0, 1)
        };
        assert!(off <= 0.0 || lens > 1e-3, "{centre:?}: {lens}");
        let what = format!("{centre:?}");
        close(before - vol(&body), rim_taken(2.0) - lens, 1e-6, &what);
        assert_eq!(regions(&body), [1, closed], "{what}");
    }
}

/// A round of 2 on one corner arc of that rim reaches a ball behind it. Beside it a hollow of
/// radius 4 holds a loose ball of radius 2: the round leaves both, where the pin refuses any
/// blend into a cavity of a part with material in another. What the round takes is measured on
/// the part without cavities, and its share of the ball by a Boolean of the two.
#[test]
fn a_corner_round_opens_into_a_ball_and_leaves_a_hollow_with_a_loose_ball() {
    let at = 5.0 - 3.09 * FRAC_1_SQRT_2;
    let behind = ball([at, at, 18.09], 1.9);
    let hollow = minus(
        &ball([20.0, 15.0, 10.0], 4.0),
        &ball([20.0, 15.0, 10.0], 2.0),
    );
    let (clear, rim) = rounded(&[]);
    let done = built(&clear, round(vec![rim[4]], 2.0)).done.body;
    let taken = vol(&clear) - vol(&done);
    let share = vol(&op(&minus(&clear, &done), &behind, BooleanOp::Intersect));
    assert!(share > 1e-4, "{share}");

    let (b, rim) = rounded(&[behind, hollow]);
    assert_eq!(regions(&b), [2, 2]);
    let before = vol(&b);
    let body = built(&b, round(vec![rim[4]], 2.0)).done.body;
    close(before - vol(&body), taken - share, 1e-6, "corner");
    assert_eq!(regions(&body), [2, 1]);
}

/// A cavity with a loose block in it is no closed cavity here: a round that reaches it is refused
/// as breaking through, the block neither lost nor moved.
#[test]
fn a_round_into_a_hollow_with_a_loose_block_is_refused() {
    let (b, e) = walled();
    let b = op(
        &b,
        &bx([32.0, 5.0, 12.0], [34.0, 9.0, 14.0]),
        BooleanOp::Union,
    );
    assert_eq!(regions(&b), [2, 1]);
    let done = with(
        &b,
        round(vec![e], 7.0),
        Voids::Open,
        Proofs::Prove,
        &Stop::new(),
    );
    assert!(
        matches!(done, Err(InsertError::BreaksThrough(_))),
        "{done:?}"
    );
}

/// A stop raised before the round is a stop, not a refusal.
#[test]
fn a_stopped_round_into_a_cavity_is_a_stop() {
    let (b, e) = walled();
    let stop = Stop::new();
    stop.set();
    let done = with(&b, round(vec![e], 7.0), Voids::Open, Proofs::Prove, &stop);
    assert_eq!(
        done.unwrap_err().kind(),
        scx_num::error::ErrorKind::Cancelled
    );
}
