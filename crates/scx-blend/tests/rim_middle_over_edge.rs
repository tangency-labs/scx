// Written for solidcorex. Apache-2.0.
//! A bore's rim whose blend runs out over a sharp edge beside it part way round (issue 3605): the
//! rim is one closed edge, traced from half round its seam. Wherever the seam lies, so also where
//! that place is off the flat, the body is the same, and so is the size named where it is refused.

#![allow(
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::panic,
    clippy::float_cmp
)]

use core::f64::consts::PI;
use std::sync::Arc;

use scx_blend::{BlendAsk, Chamfer, InsertError, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_curve::Curve;
use scx_make::{block, cylinder};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;

/// The height of every body here.
const HIGH: f64 = 5.0;
/// Seams, in degrees: beside, opposite and square to the thin wall, and between.
const SEAMS: [f64; 6] = [0.0, 37.0, 90.0, 135.0, 180.0, 270.0];

const fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// An upright cylinder of radius `r` about `(x, 0)` from `z` up, `high` high, its seam `seam`
/// degrees from `+x`.
fn post(x: f64, r: f64, [z, high]: [f64; 2], seam: f64) -> Brep {
    let (s, c) = fmath::sin_cos(seam.to_radians());
    let at = Frame::new(Point3::new(x, 0.0, z), Vec3::Z, Vec3::new(c, s, 0.0)).unwrap();
    let doc = Document::default();
    cylinder(&at, mm(r), mm(high), &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

/// A round hole: where its axis is on `x`, its radius and its seam.
#[derive(Clone, Copy)]
struct Hole {
    x: f64,
    r: f64,
    seam: f64,
}

/// The upper rim of radius `r` about `(x, 0)`.
fn top_rim(body: &Brep, x: f64, r: f64) -> EdgeId {
    let on = |e: &scx_brep::Edge<'_>| match e.shape() {
        EdgeShape::Curve {
            curve: Curve::Circle(c),
            ..
        } => {
            c.frame().origin().distance(Point3::new(x, 0.0, HIGH)) < 1e-9
                && (c.radius().mm() - r).abs() < 1e-9
        }
        _ => false,
    };
    body.edges().find(on).unwrap().id()
}

/// `body` with the `holes` through it, and their upper rims.
fn drilled(mut body: Brep, holes: &[Hole]) -> (Brep, Vec<EdgeId>) {
    let doc = Document::default();
    for h in holes {
        let drill = post(h.x, h.r, [-1.0, HIGH + 2.0], h.seam);
        let cut = boolean(
            &body,
            &drill,
            BooleanOp::Subtract,
            &mut PlainCx::new().cx(&doc),
        );
        body = cut.unwrap().body;
    }
    let rims = holes.iter().map(|h| top_rim(&body, h.x, h.r)).collect();
    (body, rims)
}

/// The disc of the issue, its seam at `disc`, a bore beside its side and a hole beside the bore.
fn issue(disc: f64, bore: f64, hole: f64) -> (Brep, Vec<EdgeId>) {
    let holes = [
        Hole {
            x: 9.9,
            r: 5.0,
            seam: bore,
        },
        Hole {
            x: 3.2,
            r: 1.0,
            seam: hole,
        },
    ];
    drilled(post(0.0, 15.0, [0.0, HIGH], disc), &holes)
}

fn chamfer(edges: &[EdgeId], d: f64) -> BlendAsk {
    BlendAsk {
        edges: edges.to_vec(),
        size: Size::Chamfer(Chamfer::Equal(mm(d))),
        section: Section::Chord,
    }
}

fn round(edges: &[EdgeId], r: f64) -> BlendAsk {
    BlendAsk {
        edges: edges.to_vec(),
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    }
}

/// `body` blended, checked in full.
fn run(body: &Brep, asks: &[BlendAsk], proofs: Proofs) -> Result<Brep, InsertError> {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let out = blend(body, asks, &mut cx)?.done.body;
    let report = scx_check::check(&out, &mut cx, Scope::Full).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    assert!(report.list.is_empty(), "{report:?}");
    Ok(out)
}

fn vol(body: &Brep) -> f64 {
    let accuracy = RelAccuracy::new(1e-11).unwrap();
    let mut budget = Budget::unlimited();
    volume(
        body,
        accuracy,
        &mut Scratch::new(),
        &mut budget,
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The integral of `f` over `[a, b]`, `f` with a root of the way from `a` at most: Simpson's rule
/// over the square of an even parameter.
fn integral(f: impl Fn(f64) -> f64, [a, b]: [f64; 2]) -> f64 {
    const N: u32 = 2000;
    let at = |k: u32| {
        let u = f64::from(k) / f64::from(N);
        let weight = match k {
            0 | N => 1.0,
            _ if k % 2 == 1 => 4.0,
            _ => 2.0,
        };
        weight * f(a + (b - a) * u * u) * 2.0 * u * (b - a)
    };
    (0..=N).map(at).sum::<f64>() / f64::from(3 * N)
}

/// The part of a circle of radius `r` about `x > 0` that a circle of radius `big` about 0 holds.
fn held(big: f64, x: f64, r: f64) -> f64 {
    if x >= big + r {
        return 0.0;
    }
    if x + r <= big {
        return PI * r * r;
    }
    // the common chord stands at `p` from the large circle's centre
    let p = (x * x + big * big - r * r) / (2.0 * x);
    let cap = |r: f64, d: f64| r * r * fmath::acos(d / r) - d * (r * r - d * d).sqrt();
    cap(big, p) + cap(r, x - p)
}

/// The part of a circle of radius `r` on the middle of a strip `wide` wide.
fn in_strip(wide: f64, r: f64) -> f64 {
    let h = 0.5 * wide;
    if r <= h {
        return PI * r * r;
    }
    let cap = r * r * fmath::acos(h / r) - h * (r * r - h * h).sqrt();
    PI * r * r - 2.0 * cap
}

/// What a chamfer of `d` takes off round a hole of `r` where `area` is the part of a circle on
/// the flat: the wider circles from the hole's own up, less the hole. At each of `edges` past the
/// hole they meet another edge of the flat.
fn off(area: impl Fn(f64) -> f64, r: f64, d: f64, edges: &[f64]) -> f64 {
    let ring = |h: f64| area(r + h) - PI * r * r;
    let mut from = 0.0;
    let mut sum = 0.0;
    for to in edges.iter().copied().filter(|&e| e < d).chain([d]) {
        sum += integral(ring, [from, to]);
        from = to;
    }
    sum
}

/// The issue's disc with its two holes chamfered by `bore` and `hole`, by the areas alone. The
/// bore's chamfer meets the disc's side from 0.1 on, and from 0.7 on the hole, left sharp there.
fn issue_volume(bore: f64, hole: f64) -> f64 {
    let sharp = PI * (225.0 - 25.0 - 1.0) * HIGH;
    let flat = |r: f64| held(15.0, 9.9, r) - held(r, 9.9 - 3.2, 1.0);
    let beside = off(flat, 5.0, bore, &[0.1, 0.7]);
    let alone = off(|r| PI * r * r, 1.0, hole, &[]);
    sharp - beside - alone
}

fn close(got: f64, want: f64, what: &str) {
    assert!((got - want).abs() <= 1e-9 * want, "{what}: {got} {want}");
}

/// The issue's table: the bore's and the hole's rims in one ask, the seams in several places. Up
/// to half the wall between the holes both chamfers build, wider ones are refused with that half.
#[test]
fn two_chamfers_wherever_the_seams_lie() {
    let mut seams: Vec<[f64; 3]> = SEAMS.iter().map(|&s| [s, s, 180.0]).collect();
    seams.extend([[0.0, 180.0, 0.0], [90.0, 180.0, 90.0]]);
    for [disc, bore, hole] in seams {
        let (body, rims) = issue(disc, bore, hole);
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let what = format!("{disc} {bore} {hole} {proofs:?}");
            for d in [0.05, 0.3, 0.35] {
                let out = run(&body, &[chamfer(&rims, d)], proofs)
                    .unwrap_or_else(|e| panic!("{what} {d}: {e:?}"));
                close(vol(&out), issue_volume(d, d), &what);
            }
            match run(&body, &[chamfer(&rims, 0.5)], proofs) {
                Err(InsertError::TooLarge { fits, .. }) => {
                    assert!((fits - 0.35).abs() < 1e-12, "{what}: {fits}");
                }
                other => panic!("{what}: {other:?}"),
            }
        }
    }
}

/// The bore's rim alone, up to a chamfer that takes some of the hole's side too, and both rims with
/// a size each.
#[test]
fn one_chamfer_and_unlike_ones_wherever_the_seam_lies() {
    for seam in SEAMS {
        let (body, rims) = issue(0.0, seam, 180.0);
        for d in [0.3, 0.5, 1.0] {
            let what = format!("alone, {seam} {d}");
            let out = run(&body, &[chamfer(&rims[..1], d)], Proofs::Prove)
                .unwrap_or_else(|e| panic!("{what}: {e:?}"));
            close(vol(&out), issue_volume(d, 0.0), &what);
        }
        let what = format!("unlike, {seam}");
        let asks = [chamfer(&rims[..1], 0.5), chamfer(&rims[1..], 0.15)];
        let out = run(&body, &asks, Proofs::Prove).unwrap_or_else(|e| panic!("{what}: {e:?}"));
        close(vol(&out), issue_volume(0.5, 0.15), &what);
    }
}

/// The disc and its bore with a third hole, of radius 2, as near the disc's side opposite: chamfers of
/// 0.5 on two of the three rims, `[disc, bore, third]`, by the areas alone. Two cuts beside each other
/// meet from 0.05 on, one meets an edge left sharp from 0.1 on.
fn beside_a_third(cut: [bool; 3]) -> f64 {
    let left = |h: f64| {
        let [disc, bore, third] = cut.map(|c| if c { h } else { 0.0 });
        let big = 15.0 - disc;
        PI * big * big - held(big, 9.9, 5.0 + bore) - held(big, 12.9, 2.0 + third)
    };
    let cuts = [[0.0, 0.05], [0.05, 0.1], [0.1, 0.5]].map(|h| integral(left, h));
    left(0.0) * (HIGH - 0.5) + cuts.iter().sum::<f64>()
}

/// Two of three rims, each beside another at a wall of 0.1: where the seams put one middle past a rim
/// that is cut too and the other past the one left sharp, or both, the chamfers cross all the same.
#[test]
fn two_chamfers_beside_a_third_rim_left_sharp() {
    for (disc, bore) in [(0.0, 0.0), (180.0, 0.0), (0.0, 180.0), (180.0, 180.0)] {
        let hole = |x: f64, r: f64, seam: f64| Hole { x, r, seam };
        let holes = [hole(9.9, 5.0, bore), hole(-12.9, 2.0, 0.0)];
        let (body, mut rims) = drilled(post(0.0, 15.0, [0.0, HIGH], disc), &holes);
        rims.insert(0, top_rim(&body, 0.0, 15.0));
        for pick in [[0, 1], [0, 2], [1, 2]] {
            let want = beside_a_third([0, 1, 2].map(|k| pick.contains(&k)));
            let [a, b] = pick.map(|k| rims[k]);
            let own = [chamfer(&[a], 0.5), chamfer(&[b], 0.5)];
            let one = [chamfer(&[a, b], 0.5)];
            for (asks, proofs) in [(&own[..], Proofs::Sample), (&one[..], Proofs::Prove)] {
                let what = format!("{pick:?} in {} asks, {disc} {bore}", asks.len());
                let out = run(&body, asks, proofs).unwrap_or_else(|e| panic!("{what}: {e:?}"));
                close(vol(&out), want, &what);
            }
        }
    }
}

/// Rounds in place of the chamfers build one body, whatever the seams.
#[test]
fn two_rounds_wherever_the_seams_lie() {
    let mut first = None;
    for seam in SEAMS {
        let (body, rims) = issue(seam, seam, 180.0);
        let out = run(&body, &[round(&rims, 0.3)], Proofs::Prove)
            .unwrap_or_else(|e| panic!("{seam}: {e:?}"));
        let got = vol(&out);
        close(got, *first.get_or_insert(got), &format!("{seam}"));
    }
}

/// A bar `wide` wide with a bore of `r` in its middle and a hole of `beside[1]` on its length at
/// `beside[0]`, their upper rims, and the bar's volume with them.
fn drilled_bar(wide: f64, r: f64, beside: [f64; 2], seam: f64) -> (Brep, Vec<EdgeId>, f64) {
    let doc = Document::default();
    let corner = Point3::new(-20.0, -0.5 * wide, 0.0);
    let corner = Frame::new(corner, Vec3::Z, Vec3::X).unwrap();
    let size = [mm(60.0), mm(wide), mm(HIGH)];
    let bar = block(&corner, size, &mut PlainCx::new().cx(&doc)).unwrap();
    let [x, hole] = beside;
    let holes = [
        Hole { x: 0.0, r, seam },
        Hole {
            x,
            r: hole,
            seam: 180.0,
        },
    ];
    let (body, rims) = drilled(bar.body, &holes);
    let sharp = (60.0 * wide - PI * (r * r + hole * hole)) * HIGH;
    (body, rims, sharp)
}

/// A bore in the middle of a bar little wider than it, a hole beside it along the bar: the bore's
/// chamfer runs out over both sides. With the seam between the bar's length and its width the
/// rim is off the flat at the middle and at both quarters.
#[test]
fn a_bar_little_wider_than_its_bore() {
    for seam in [0.0, 30.0, 45.0, 60.0, 90.0, 135.0, 180.0, 225.0] {
        let (body, rims, sharp) = drilled_bar(10.2, 5.0, [12.2, 1.0], seam);
        for d in [0.5, 2.5, 3.0] {
            let what = format!("{seam} {d}");
            let out = run(&body, &[chamfer(&rims, d)], Proofs::Prove)
                .unwrap_or_else(|e| panic!("{what}: {e:?}"));
            let taken =
                off(|r| in_strip(10.2, r), 5.0, d, &[0.1]) + off(|r| PI * r * r, 1.0, d, &[]);
            close(vol(&out), sharp - taken, &what);
        }
    }
}

/// The same with the chamfer as wide as the flat is there, or a little to either side of that: the ring
/// touches the bar's sides, where the rim's middle reads on the flat or off it by a rounding.
#[test]
fn a_chamfer_that_touches_the_sides_of_its_bar() {
    for seam in SEAMS {
        let (body, rims, sharp) = drilled_bar(12.0, 5.0, [13.0, 1.0], seam);
        for d in [1.0 - 2e-5, 1.0 - 9e-6, 1.0, 1.0 + 9e-6, 1.0 + 2e-5, 1.01] {
            let what = format!("{seam} {d}");
            let asks = [chamfer(&rims[..1], d), chamfer(&rims[1..], 1.0)];
            for asks in [&asks[..], &asks[..1]] {
                let out =
                    run(&body, asks, Proofs::Prove).unwrap_or_else(|e| panic!("{what}: {e:?}"));
                let mut taken = off(|r| in_strip(12.0, r), 5.0, d, &[1.0]);
                if asks.len() > 1 {
                    taken += off(|r| PI * r * r, 1.0, 1.0, &[]);
                }
                // a ring told on the sides from 9e-6 past them lies there
                let gap = vol(&out) - (sharp - taken);
                assert!(gap.abs() < 1e-6, "{what}: volume off by {gap:e}");
            }
        }
    }
}

/// The foot of a boss on such a bar, its chamfer wider than the bar and a hole's rim chamfered with it.
/// With the boss's seam on either side of the bar the foot is told off the top and goes first, and the
/// two are built. Anywhere else they may be refused, but by name.
#[test]
fn a_boss_s_foot_wider_than_its_bar_beside_a_hole() {
    for seam in [90.0, 270.0, 0.0, 37.0, 180.0] {
        let doc = Document::default();
        let corner = Frame::new(Point3::new(-20.0, -12.0, 0.0), Vec3::Z, Vec3::X).unwrap();
        let size = [mm(60.0), mm(24.0), mm(HIGH)];
        let bar = block(&corner, size, &mut PlainCx::new().cx(&doc)).unwrap();
        let boss = post(0.0, 10.0, [HIGH, 4.0], seam);
        let body = boolean(
            &bar.body,
            &boss,
            BooleanOp::Union,
            &mut PlainCx::new().cx(&doc),
        )
        .unwrap()
        .body;
        let hole = Hole {
            x: 20.0,
            r: 1.0,
            seam: 0.0,
        };
        let (body, rims) = drilled(body, &[hole]);
        let asks = [
            chamfer(&[top_rim(&body, 0.0, 10.0)], 2.01),
            chamfer(&rims, 0.5),
        ];
        match run(&body, &asks, Proofs::Prove) {
            Ok(out) => {
                let sharp = 60.0 * 24.0 * HIGH + PI * (100.0 * 4.0 - HIGH);
                let filled = off(|r| in_strip(24.0, r), 10.0, 2.01, &[2.0]);
                let cut = off(|r| PI * r * r, 1.0, 0.5, &[]);
                close(vol(&out), sharp + filled - cut, &format!("{seam}"));
            }
            Err(InsertError::Unrolled { .. }) if seam != 90.0 && seam != 270.0 => {}
            Err(e) => panic!("{seam}: {e:?}"),
        }
    }
}

/// A chamfer of eight radii in a narrow bar: the bore's is on the flat for 15 degrees of the turn
/// on either side, less than the sixteenth it is looked for at. It builds where a station meets
/// those, and is refused by name where none does, never built as another body.
#[test]
fn a_blend_on_its_flat_for_less_than_a_sixteenth_is_built_or_refused_by_name() {
    for (seam, meets) in [
        (0.0, true),
        (11.0, true),
        (45.0, true),
        (90.0, true),
        (101.0, false),
    ] {
        let (body, rims, sharp) = drilled_bar(1.2, 0.5, [12.0, 0.3], seam);
        match run(&body, &[chamfer(&rims, 4.0)], Proofs::Prove) {
            Ok(out) => {
                let taken = off(|r| in_strip(1.2, r), 0.5, 4.0, &[0.1])
                    + off(|r| in_strip(1.2, r), 0.3, 4.0, &[0.3]);
                close(vol(&out), sharp - taken, &format!("{seam}"));
            }
            Err(InsertError::Unrolled { .. }) if !meets => {}
            Err(e) => panic!("{seam}: {e:?}"),
        }
    }
}

/// The size named is the most that builds: it does, and 2e-5 more is refused with the same size, the rims
/// in either order and in one ask or in two, with the bore's seam where a design's holes have theirs and a
/// hair beside the thin wall.
#[test]
fn the_size_named_is_the_most_that_builds() {
    for seam in [35.128, 70.244, 90.0, 108.862, 179.99, 180.0] {
        let (body, rims) = issue(0.0, seam, 90.0);
        let [bore, hole] = [rims[0], rims[1]];
        let asks = |d: f64| {
            [
                vec![chamfer(&[bore, hole], d)],
                vec![chamfer(&[hole, bore], d)],
                vec![chamfer(&[hole], d), chamfer(&[bore], d)],
            ]
        };
        for k in 0..3 {
            let what = format!("{seam}, order {k}");
            let fits = |d: f64| match run(&body, &asks(d)[k], Proofs::Sample) {
                Err(InsertError::TooLarge { fits, .. }) => fits,
                other => panic!("{what} {d}: {other:?}"),
            };
            let most = fits(0.5);
            assert!((most - 0.35).abs() < 1e-12, "{what}: {most}");
            let out = run(&body, &asks(most)[k], Proofs::Sample);
            let out = out.unwrap_or_else(|e| panic!("{what}: {e:?}"));
            close(vol(&out), issue_volume(most, most), &what);
            let past = fits(most + 2e-5);
            assert!((past - most).abs() < 1e-12, "{what}: {past}");
        }
    }
}

/// `b` with those of its faces that `pick` names each a spline image of itself.
fn on_splines(b: &Brep, pick: impl Fn(&Surface) -> bool) -> Brep {
    let mut draft = b.clone().into_draft();
    for f in b.faces().filter(|f| pick(f.surface())) {
        let image = f.surface().to_nurbs(&f.uv_box().unwrap()).unwrap();
        draft.face_mut(f.id()).unwrap().surface = Surface::Nurbs(Arc::new(image));
    }
    let done = draft.finish(&Document::default());
    done.map_err(|u| u.cause).unwrap().0
}

/// Beside a spline a rim told off its flat goes first by itself, and the hole's after it: with the bore's
/// seam at the thin wall the two chamfers are built so, every face a spline or the hole's wall alone.
#[test]
fn beside_a_spline_the_bore_s_rim_off_its_flat_goes_first() {
    let hole = |s: &Surface| matches!(s, Surface::Cylinder(c) if c.radius().mm() < 2.0);
    let picks: [&dyn Fn(&Surface) -> bool; 2] = [&|_| true, &hole];
    for (k, pick) in picks.into_iter().enumerate() {
        for seam in [179.99, 180.0] {
            let (body, rims) = issue(seam, seam, 180.0);
            let body = on_splines(&body, pick);
            for proofs in [Proofs::Prove, Proofs::Sample] {
                for d in [0.3, 0.35] {
                    let what = format!("{k} {seam} {d} {proofs:?}");
                    let asks = [chamfer(&rims[1..], d), chamfer(&rims[..1], d)];
                    let out = run(&body, &asks, proofs).unwrap_or_else(|e| panic!("{what}: {e:?}"));
                    close(vol(&out), issue_volume(d, d), &what);
                }
            }
        }
    }
}
