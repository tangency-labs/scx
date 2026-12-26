// Written for solidcorex. Apache-2.0.
//! A strip or a short edge narrower than the blends beside it is taken whole (row `PF7422`,
//! solidcore's `plan_past_swallowed_edges`), and the blends stop at the end of the spans picked.
//! Its tests in `blend.rs` and `blend_room.rs`; every volume is a closed form.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::{FRAC_1_SQRT_2, PI, SQRT_2};

use scx_blend::{
    BlendAsk, BlendOptions, Chamfer, ChamfersMeet, EdgeOverflow, InsertError, Size, blend_with,
};
use scx_brep::Brep;
use scx_brep::op::WarningKind;
use scx_num::fmath;
use scx_surface::blend::Section;

use crate::sc::{
    Where, block, classify, common, cut, edge_at, extrude_in, extrude_xy, frame, mm, polygon,
    round, sound, union, vol, with_cx,
};

/// Every case of a test that went wrong, said together.
#[derive(Default)]
struct Wrong(Vec<String>);

impl Wrong {
    fn say(&mut self, what: String) {
        self.0.push(what);
    }

    /// `r` built and sound; what it is.
    fn built(&mut self, what: &str, r: Result<Brep, InsertError>) -> Option<Brep> {
        match r {
            Err(e) => {
                self.say(format!("{what}: refused: {e:.300}"));
                None
            }
            Ok(o) => {
                sound(what, &o);
                Some(o)
            }
        }
    }

    /// Each point of `at` in `b` is where it should be.
    fn hold(&mut self, what: &str, b: &Brep, at: &[([f64; 3], Where)]) {
        for &(p, want) in at {
            let got = classify(b, p);
            if got != want {
                self.say(format!("{what}: {p:?} is {got:?}, not {want:?}"));
            }
        }
    }

    fn close(&mut self, what: &str, got: f64, want: f64, by: f64) {
        if (got - want).abs() > by {
            self.say(format!("{what}: took {got}, not {want}"));
        }
    }

    fn done(self) {
        assert!(self.0.is_empty(), "{:#?}", self.0);
    }
}

use Where::{Inside, On, Outside};

/// Rounds of the edges at `at`, each its own radius, in one call.
fn rounds(b: &Brep, at: &[([f64; 3], f64)], overflow: EdgeOverflow) -> Result<Brep, InsertError> {
    let asks: Vec<BlendAsk> = at
        .iter()
        .map(|&(p, r)| BlendAsk {
            edges: vec![edge_at(b, p)],
            size: Size::Radius(mm(r)),
            section: Section::Circle,
        })
        .collect();
    let options = BlendOptions {
        edge_overflow: overflow,
        ..BlendOptions::default()
    };
    with_cx(|cx| blend_with(b, &asks, &options, cx).map(|d| d.done.body))
}

fn round_at(b: &Brep, at: &[[f64; 3]], r: f64) -> Result<Brep, InsertError> {
    let edges: Vec<_> = at.iter().map(|&p| edge_at(b, p)).collect();
    round(b, &edges, r)
}
/// A bore of radius 3 along (1/2, 0, -cos 30) that meets the plane z = `z` in an ellipse about
/// (`x`, `y`), of half axes `3 / cos 30` along x and 3 along y.
fn bore(x: f64, y: f64, z: f64) -> Brep {
    let (s, c) = (0.5, 0.75_f64.sqrt());
    let base = [x - (36.0 - z) * s / c, y, 36.0];
    let f = frame(base, [s, 0.0, -c], [-c, 0.0, -s]);
    with_cx(|cx| scx_make::cylinder(&f, mm(3.0), mm(75.0), cx).unwrap().body)
}

/// How far the ellipse's centre is behind the foot it reaches 1.35 past.
fn behind() -> f64 {
    3.0 / 0.75_f64.sqrt() - 1.35
}

/// Half the bore's chord on the foot, x = 25.
fn half_crossing() -> f64 {
    let u = 1.0 - 0.45 * 0.75_f64.sqrt();
    3.0 * (1.0 - u * u).sqrt()
}

/// The block of side 20, `h` long, its corner (0, 20) cut off 0.2 back along both sides: a strip
/// narrower than the rounds asked of its two edges.
fn strip(h: f64) -> Brep {
    let p = [
        [0.0, 0.0],
        [20.0, 0.0],
        [20.0, 20.0],
        [0.2, 20.0],
        [0.0, 19.8],
    ];
    extrude_xy(polygon(&p), Vec::new(), 0.0, h)
}

/// The section the round of 1 takes at that corner: the square corner's less the strip's.
const STRIP: f64 = 1.0 - PI / 4.0 - 0.02;

/// The strip's two edges at `z`.
fn strip_edges(z: f64) -> [[f64; 3]; 2] {
    [[0.2, 20.0, z], [0.0, 19.8, z]]
}

/// The pin's `a_loose_copy_does_not_change_a_round_swallowing_a_strip` and
/// `a_strip_past_a_slot_does_not_refuse_the_round`: a notch across one edge near the end of the
/// strip, wholly in what the round takes (`(0.3 x 0.09 - 0.04^2 / 2) x 0.5`).
#[test]
fn a_round_swallowing_a_strip_reads_only_its_own_strip() {
    let mut wrong = Wrong::default();
    let notch = block([0.16, 19.91, 19.5], [0.3, 0.2, 1.0]);
    let copy = {
        let p = [
            [0.0, 0.0],
            [20.0, 0.0],
            [20.0, 20.0],
            [0.2, 20.0],
            [0.0, 19.8],
        ];
        extrude_xy(polygon(&p), Vec::new(), 30.0, 50.0)
    };
    let near = cut(&strip(20.0), &notch);
    let slotted = cut(
        &cut(&strip(50.0), &notch),
        &block([-1.0, 15.0, 20.0], [6.0, 6.0, 10.0]),
    );
    for (what, b) in [
        ("alone", near.clone()),
        ("a loose copy", union(&near, &copy)),
        ("past a slot", slotted),
    ] {
        if let Some(o) = wrong.built(what, round_at(&b, &strip_edges(5.0), 1.0)) {
            wrong.close(what, vol(&b) - vol(&o), 20.0 * STRIP - 0.0131, 1e-6);
            if what != "alone" {
                wrong.hold(what, &o, &[([0.11, 19.89, 40.0], Inside)]);
            }
        }
    }
    wrong.done();
}

/// The pin's `a_round_swallowing_a_strip_keeps_a_corner_starting_beside_it`: the strip ends in a
/// notch, and past it the corner is square. The picks end at 8.2 and 8.0 (`t` 1); the corner past
/// them starts at 8.1.
#[test]
fn a_round_swallowing_a_strip_keeps_a_corner_starting_beside_it() {
    let mut wrong = Wrong::default();
    // a section in (x, z), swept back from y = `top` by `depth`
    let across = |p: &[[f64; 2]], top: f64, depth: f64| {
        let f = frame([0.0, top, 0.0], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
        let q: Vec<[f64; 2]> = p.iter().map(|a| [a[0], a[1]]).collect();
        extrude_in(&f, polygon(&q), Vec::new(), 0.0, depth)
    };
    for t in [0.0, 1.0] {
        let tri = extrude_xy(
            polygon(&[[-0.1, 19.7], [0.3, 20.1], [-0.1, 20.1]]),
            Vec::new(),
            0.0,
            10.0,
        );
        let below = across(
            &[
                [-0.5, -1.0],
                [0.5, -1.0],
                [0.5, 8.05 + 0.5 * t],
                [-0.5, 8.05 - 0.5 * t],
            ],
            20.5,
            1.0,
        );
        let notch = across(
            &[
                [-0.25, 8.0 - 0.25 * t],
                [0.25, 8.0 + 0.25 * t],
                [0.25, 8.1 + 0.25 * t],
                [-0.25, 8.1 - 0.25 * t],
            ],
            20.25,
            0.5,
        );
        let b = cut(
            &block([0.0, 0.0, 1.0], [20.0, 20.0, 19.0]),
            &common(&tri, &below),
        );
        let b = cut(&b, &notch);
        let far = [0.05, 19.95, 15.0];
        for reverse in [false, true] {
            let what = format!("t {t} reverse {reverse}");
            let mut picks = strip_edges(5.0);
            if reverse {
                picks.reverse();
            }
            match round_at(&b, &picks, 1.0) {
                Ok(o) => {
                    sound(&what, &o);
                    wrong.hold(&what, &o, &[(far, Inside)]);
                }
                // refusing the overlapping cut is right too
                Err(e) if t > 0.0 => println!("FIG {what}: {e:.300}"),
                Err(e) => wrong.say(format!("{what}: refused: {e:.300}")),
            }
        }
    }
    wrong.done();
}

/// The strip with a shallow notch across each edge from z = 8 to 12, or as `top` and `side` say:
/// the strip goes on below the notches.
fn split_strip(top: [f64; 2], side: [f64; 2]) -> Brep {
    let b = cut(
        &strip(20.0),
        &block([0.16, 19.91, top[0]], [0.3, 0.2, top[1] - top[0]]),
    );
    cut(
        &b,
        &block([-0.08, 19.70, side[0]], [0.16, 0.2, side[1] - side[0]]),
    )
}

/// The pin's `a_round_swallowing_a_split_strip_stops_at_the_picked_spans` and
/// `a_round_swallowing_a_strip_notched_unevenly_takes_the_longer_pick`: eight times the section,
/// and along the longer pick's 0.2 more, the section less what the other notch took of it.
#[test]
fn a_round_swallowing_a_split_strip_stops_at_the_picked_spans() {
    let mut wrong = Wrong::default();
    let chips = union(
        &block([0.2, 19.98, 9.0], [0.02, 0.02, 2.0]),
        &block([0.0, 19.78, 9.0], [0.02, 0.02, 2.0]),
    );
    let mut cases = Vec::new();
    for pick in [5.0, 15.0] {
        let even = split_strip([8.0, 12.0], [8.0, 12.0]);
        cases.push((format!("even, {pick}"), even.clone(), pick, 8.0 * STRIP));
        let b = union(&even, &chips);
        cases.push((format!("even, chips, {pick}"), b, pick, 8.0 * STRIP));
        for (longer, notched) in [(0, 0.0112), (1, 0.0262)] {
            let mut z = [[8.0, 12.0]; 2];
            if pick > 10.0 {
                z[longer][1] -= 0.2;
            } else {
                z[longer][0] += 0.2;
            }
            cases.push((
                format!("longer {longer}, {pick}"),
                split_strip(z[0], z[1]),
                pick,
                8.0 * STRIP + 0.2 * (STRIP - notched),
            ));
        }
    }
    for (what, b, pick, takes) in cases {
        for reverse in [false, true] {
            let what = format!("{what}, reverse {reverse}");
            let mut picks = strip_edges(pick);
            if reverse {
                picks.reverse();
            }
            if let Some(o) = wrong.built(&what, round_at(&b, &picks, 1.0)) {
                wrong.close(&what, vol(&b) - vol(&o), takes, 1e-6);
                let at = |z| [0.2, 19.8, z];
                wrong.hold(&what, &o, &[(at(pick), Outside), (at(20.0 - pick), Inside)]);
            }
        }
    }
    wrong.done();
}

/// What a split strip's blend says of itself: one face, the round of the faces past the strip; the
/// strip reported gone only where nothing of it is left; the smaller pick named.
#[test]
fn a_swallowed_strip_s_report_names_what_was_built() {
    let picks = strip_edges(5.0);
    let near = cut(&strip(20.0), &block([0.16, 19.91, 19.5], [0.3, 0.2, 1.0]));
    let split = split_strip([8.0, 12.0], [8.0, 12.0]);
    for (what, b, gone) in [("near an end", &near, 1), ("split", &split, 0)] {
        let asks = [(picks[0], 0.8), (picks[1], 1.0)].map(|(p, r)| BlendAsk {
            edges: vec![edge_at(b, p)],
            size: Size::Radius(mm(r)),
            section: Section::Circle,
        });
        let options = BlendOptions::default();
        let d = with_cx(|cx| blend_with(b, &asks, &options, cx)).unwrap();
        let [made] = d.made.as_slice() else {
            panic!("{what}: {} faces", d.made.len());
        };
        assert_eq!((made.edge(), made.ask()), (asks[1].edges[0], 1), "{what}");
        let exact = made.blend().exact().expect("a cylinder");
        let built = d.done.body.face(made.face()).unwrap();
        let scx_surface::Surface::Cylinder(c) = built.surface() else {
            panic!("{what}: {:?}", built.surface());
        };
        assert!((c.radius().mm() - 1.0).abs() < 1e-9, "{what}");
        // the definition's surface is the face's: its axis at (1, 19)
        let rolled = made.blend().rolled().expect("between two faces");
        assert_eq!(rolled.size().length(), mm(1.0), "{what}: {exact:?}");
        let at = c.frame().origin();
        assert!(
            (at.x - 1.0).abs() + (at.y - 19.0).abs() < 1e-9,
            "{what}: {at:?}"
        );
        let said = &d.done.report.warnings;
        let removed = said
            .iter()
            .filter(|w| matches!(w.kind, WarningKind::FeatureRemoved { .. }))
            .count();
        let unmet: Vec<_> = said
            .iter()
            .filter(|w| matches!(w.kind, WarningKind::PickNotHonoured { .. }))
            .map(|w| w.entity)
            .collect();
        assert_eq!(removed, gone, "{what}: {said:?}");
        assert_eq!(d.done.body.removed().len(), gone, "{what}");
        assert_eq!(unmet, [scx_brep::Entity::Edge(asks[0].edges[0])], "{what}");
    }
}

/// On nets the picks are read as on planes.
#[test]
fn a_swallowed_edge_is_read_on_nets_as_on_planes() {
    let mut wrong = Wrong::default();
    let on_nets = |b: &Brep| {
        let all: Vec<_> = b.faces().map(scx_brep::Face::id).collect();
        scx_bodyq::nurbs_twin_of(b, &all).unwrap().body
    };
    let b = on_nets(&split_strip([8.0, 12.0], [8.0, 12.0]));
    if let Some(o) = wrong.built("strip", round_at(&b, &strip_edges(5.0), 1.0)) {
        wrong.close("strip", vol(&b) - vol(&o), 8.0 * STRIP, 1e-6);
    }
    let b = on_nets(&cut_cube(0.2).0);
    let at = [[10.0, 0.0, 20.0], [19.9, 0.1, 20.0], [20.0, 10.0, 20.0]];
    if let Some(o) = wrong.built("chain", round_at(&b, &at, 1.0)) {
        wrong.close(
            "chain",
            vol(&b) - vol(&o),
            mitred_chain_taken(20.0, 0.2, 1.0, false),
            1e-6,
        );
    }
    wrong.done();
}

/// The pin's `a_strip_with_opposite_spans_picked_is_refused_whole`: one cut over both picks takes
/// both unpicked spans too.
#[test]
fn a_strip_with_opposite_spans_picked_is_refused() {
    let b = split_strip([8.0, 12.0], [8.0, 12.0]);
    let mut picks = [[0.2, 20.0, 5.0], [0.0, 19.8, 15.0]];
    for _ in 0..2 {
        let refused = round_at(&b, &picks, 1.0);
        assert!(
            refused.is_err(),
            "built, took {}",
            vol(&b) - vol(&refused.unwrap())
        );
        picks.reverse();
    }
}

/// What rounds (or with `chamfer`, chamfers) of `r` mitred round the top's front, cut and right
/// edges take off a cube of side `l` whose front right upright is cut `c` back along both sides:
/// the top's outline moved in by `d(u)` at the height `l - r + u`, the cut's side gone once `d`
/// is past `c / (2 - sqrt 2)`. Each term of the integral over `u` in closed form.
fn mitred_chain_taken(l: f64, c: f64, r: f64, chamfer: bool) -> f64 {
    let k = 2.0 - 2.0_f64.sqrt();
    let gone = c / k;
    // the antiderivatives of d and of d^2
    let arc = |u: f64| 0.5 * (u * (r * r - u * u).max(0.0).sqrt() + r * r * fmath::asin(u / r));
    let one = |u: f64| if chamfer { 0.5 * u * u } else { r * u - arc(u) };
    let two = |u: f64| {
        let cube = u * u * u / 3.0;
        if chamfer {
            cube
        } else {
            2.0 * r * r * u - 2.0 * r * arc(u) - cube
        }
    };
    let at = if gone >= r {
        r
    } else if chamfer {
        gone
    } else {
        (r * r - (r - gone) * (r - gone)).sqrt()
    };
    (2.0 * l - c * k) * one(at) + (0.5 * k * k - 1.0) * two(at) + 2.0 * l * (one(r) - one(at))
        - (two(r) - two(at))
        - 0.5 * c * c * (r - at)
}

/// A cube of side 20, its front right upright cut `c` back, and its top's front, cut and right
/// edges.
fn cut_cube(c: f64) -> (Brep, [scx_brep::EdgeId; 3]) {
    let l = 20.0;
    let p = [[0.0, 0.0], [l - c, 0.0], [l, c], [l, l], [0.0, l]];
    let b = extrude_xy(polygon(&p), Vec::new(), 0.0, l);
    let at = [
        [0.5 * l, 0.0, l],
        [l - 0.5 * c, 0.5 * c, l],
        [l, 0.5 * l, l],
    ];
    let edges = at.map(|p| edge_at(&b, p));
    (b, edges)
}

fn counts(b: &Brep) -> [usize; 3] {
    [b.faces().count(), b.edges().count(), b.vertices().count()]
}

/// The pin's `a_short_edge_between_two_mitred_blends_is_swallowed_by_their_bands`.
#[test]
fn a_short_edge_between_two_mitred_blends_is_swallowed_by_their_bands() {
    let mut wrong = Wrong::default();
    for (c, r) in [(0.2, 1.0), (0.5, 2.0), (2.0, 1.0)] {
        for chamfer in [false, true] {
            let what = format!("chamfer {chamfer}, {r} on a cut of {c}");
            let (b, edges) = cut_cube(c);
            let done = if chamfer {
                crate::sc::chamfer(&b, &edges, r)
            } else {
                round(&b, &edges, r)
            };
            if let Some(o) = wrong.built(&what, done) {
                wrong.close(
                    &what,
                    vol(&b) - vol(&o),
                    mitred_chain_taken(20.0, c, r, chamfer),
                    1e-6,
                );
                if counts(&o) != [10, 22, 14] {
                    wrong.say(format!("{what}: {:?}", counts(&o)));
                }
            }
        }
    }
    wrong.done();
}

/// The pin's `a_swallowed_chain_asked_with_swept_turns_is_not_built_as_the_mitre`.
#[test]
fn a_swallowed_chain_asked_with_swept_turns_is_not_the_mitre() {
    let (b, edges) = cut_cube(0.2);
    let asks = [BlendAsk {
        edges: edges.to_vec(),
        size: Size::Radius(mm(1.0)),
        section: Section::Circle,
    }];
    let options = BlendOptions {
        turn: scx_blend::TurnChoice::Swept,
        ..BlendOptions::default()
    };
    if let Ok(o) = with_cx(|cx| blend_with(&b, &asks, &options, cx).map(|d| d.done.body)) {
        let mitre = mitred_chain_taken(20.0, 0.2, 1.0, false);
        assert!((vol(&b) - vol(&o) - mitre).abs() > 1e-3, "the mitre");
    }
}

/// A strip split by notches is rounded and chamfered as a whole one is: unequal rounds are one
/// round of the larger, and two chamfers a ridge, or one plane set back from the strip's own edges
/// where that is asked for (rows `PF4027`, `PF4028`, `PF8849`).
#[test]
fn a_split_strip_is_one_corner_as_a_whole_one_is() {
    let mut wrong = Wrong::default();
    for (what, b, long) in [
        ("whole", strip(20.0), 20.0),
        ("split", split_strip([8.0, 12.0], [8.0, 12.0]), 8.0),
    ] {
        let [p, q] = strip_edges(5.0);
        for at in [[(p, 1.0), (q, 0.8)], [(p, 0.8), (q, 1.0)]] {
            let what = format!("{what}, {at:?}");
            if let Some(o) = wrong.built(&what, rounds(&b, &at, EdgeOverflow::default())) {
                wrong.close(&what, vol(&b) - vol(&o), long * STRIP, 1e-6);
            }
        }
        // two triangles 1 by 1 at 135 degrees, less the one over the overlap of their bands on the
        // strip, its sides at 22.5 degrees
        let over = 2.0 - 0.2 * SQRT_2;
        let ridge = FRAC_1_SQRT_2 - over * over * fmath::tan(PI / 8.0) / 4.0;
        let plane = 0.5 * 1.2 * 1.2 - 0.02;
        for (meet, section) in [
            (ChamfersMeet::Ridge, ridge),
            (ChamfersMeet::OnePlane, plane),
        ] {
            let what = format!("{what}, chamfers, {meet:?}");
            let ask = BlendAsk {
                edges: vec![edge_at(&b, p), edge_at(&b, q)],
                size: Size::Chamfer(Chamfer::Equal(mm(1.0))),
                section: Section::Chord,
            };
            let opts = BlendOptions {
                chamfers_meet: meet,
                ..BlendOptions::default()
            };
            let made = with_cx(|cx| blend_with(&b, &[ask], &opts, cx).map(|d| d.done.body));
            if let Some(o) = wrong.built(&what, made) {
                wrong.close(&what, vol(&b) - vol(&o), long * section, 1e-6);
            }
        }
    }
    wrong.done();
}

/// The pin's `a_swallowed_chain_stops_at_the_bore_in_either_order`: a block's top, its corner cut
/// off 0.2 back, a bore across one side. The span past the bore stays sharp or takes its own
/// radius; at the common radius the round runs through.
#[test]
fn a_swallowed_chain_stops_at_the_bore_in_either_order() {
    let mut wrong = Wrong::default();
    let p = [
        [0.0, 0.0],
        [60.0, 0.0],
        [60.0, 40.0],
        [0.2, 40.0],
        [0.0, 39.8],
    ];
    let whole = extrude_xy(polygon(&p), Vec::new(), 0.0, 30.0);
    let b = cut(&whole, &bore(-behind(), 20.0, 30.0));
    let chain = [
        [0.0, 34.0, 30.0],
        [0.1, 39.9, 30.0],
        [30.0, 40.0, 30.0],
        [60.0, 20.0, 30.0],
        [30.0, 0.0, 30.0],
    ];
    let stop = 20.0 + half_crossing();
    for (other, lower, before) in [
        (None, [Inside, Inside], Inside),
        (Some(1.0), [On, Inside], Inside),
        (Some(1.5), [Outside, On], Outside),
    ] {
        for reverse in [false, true] {
            let what = format!("other {other:?} reverse {reverse}");
            let mut at: Vec<([f64; 3], f64)> = chain.iter().map(|&p| (p, 1.5)).collect();
            at.extend(other.map(|r| ([0.0, 6.0, 30.0], r)));
            if reverse {
                at.reverse();
            }
            let done = rounds(&b, &at, EdgeOverflow::default());
            if let Some(o) = wrong.built(&what, done) {
                let band = |y, r: f64| {
                    let d = r * (1.0 - FRAC_1_SQRT_2);
                    [d, y, 30.0 - d]
                };
                let line = |y| [0.2, y, 29.8];
                wrong.hold(
                    &what,
                    &o,
                    &[
                        (band(34.0, 1.5), On),
                        (band(6.0, 1.0), lower[0]),
                        (band(6.0, 1.5), lower[1]),
                        (line(stop - 0.001), before),
                        (line(stop + 0.001), Outside),
                    ],
                );
            }
        }
    }
    wrong.done();
}
