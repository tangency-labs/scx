// Written for solidcorex. Apache-2.0.
//! A low step's own top edge blended with the edge of the slab in front of it (row `PF6819`).
//!
//! A slab 60 x 30 x 10 (`z` -10..0) and a step `h` high standing `g` back from its front edge.
//! The slab's edge blended by more than `g` reaches the step's foot. By default the foot stays
//! (row `PF7858`): the blend ends there, and so does the top edge's where the riser is lower than
//! it, in a request of both edges as alone. Rolled past the foot
//! ([`EdgeOverflow::RollPast`](scx_blend::EdgeOverflow)) the front one
//! ([`WallFoot::Stop`](scx_blend::WallFoot)) stops on the riser's plane; the step's top edge
//! stands so low over it that its own blend uses up the riser. Each picked edge is cut as it is
//! alone, the front one on the riser's plane as the part was drawn, whatever the top one took
//! of it. The two cuts lie either side of the slab's top, so what both take is the sum.
//!
//! Closed forms, by the length, size 1: the front chamfer over `y` in 0..g is `1 - y` deep,
//! `g - g^2 / 2`; the top one `1 / 2`, or on a riser lower than 1 the part of its triangle above
//! the slab, `h - h^2 / 2`. With the foot kept, `g / 2` and `min(h, 1) / 2`. A round's depth at `y` is `1 - sqrt(1 - (1 - y)^2)`.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]
use core::f64::consts::PI;

use scx_blend::{BlendAsk, BlendOptions, Chamfer, Size, blend_with};
use scx_brep::{Brep, Document, EdgeShape};
use scx_num::frame::Frame;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;

use crate::sc::{
    blended_past, block, chamfer, chamfer_cut_under, cylinder, edge_at, face_area, frame, mm,
    round, sound, union, vol, with_cx,
};

const L: f64 = 60.0;

fn step(g: f64, h: f64) -> Brep {
    union(
        &block([0.0, 0.0, -10.0], [L, 30.0, 10.0]),
        &block([0.0, g, 0.0], [L, 30.0 - g, h]),
    )
}

fn keeping() -> BlendOptions {
    BlendOptions {
        edge_overflow: scx_blend::EdgeOverflow::KeepEdges,
        ..BlendOptions::default()
    }
}

/// Chamfers of 1 rolled past the foot, stopped on the wall.
fn chamfer_past(b: &Brep, edges: &[scx_brep::EdgeId]) -> Result<Brep, scx_blend::InsertError> {
    let size = Size::Chamfer(Chamfer::Equal(mm(1.0)));
    blended_past(b, edges, size, Section::Chord)
}

/// The front and the top edge picked in both orders, blended by `blend`: clean, and `takes`
/// less than `body`.
fn both_take(
    what: &str,
    body: &Brep,
    at: [[f64; 3]; 2],
    takes: f64,
    blend: impl Fn(&Brep, &[scx_brep::EdgeId]) -> Result<Brep, scx_blend::InsertError>,
) {
    let [a, b] = at.map(|p| edge_at(body, p));
    for edges in [[a, b], [b, a]] {
        let out = blend(body, &edges).unwrap_or_else(|e| panic!("{what} {edges:?}: {e:?}"));
        sound(what, &out);
        let took = vol(body) - vol(&out);
        assert!((took - takes).abs() < 1e-7, "{what}: {took}, not {takes}");
    }
}

#[test]
fn a_low_step_s_edge_and_the_slab_s_before_it_are_each_chamfered_as_alone() {
    for g in [0.2, 0.5, 0.9] {
        for h in [0.8, 1.0, 1.2, 1.5, 2.0, 2.5, 10.0] {
            let body = step(g, h);
            let at = [[L / 2.0, 0.0, 0.0], [L / 2.0, g, h]];
            let top = if h < 1.0 { h - h * h / 2.0 } else { 0.5 };
            let front = g - g * g / 2.0;
            let what = format!("g {g} h {h}");
            both_take(&what, &body, at, L * (front + top), chamfer_past);
            let kept = L * (g + h.min(1.0)) / 2.0;
            both_take(&format!("{what} kept"), &body, at, kept, |b, e| {
                chamfer(b, e, 1.0)
            });
            // cut under, each takes its whole triangle, the top one's past the riser's foot
            // too: of its tip `1 - h` high under the slab's top (`y < g + 1 - h + z`), the front
            // one takes what has `y < 1 + z`, a triangle of that or `1 - g`
            let tip = (1.0 - h).max(0.0).min(1.0 - g);
            let shared = tip * tip / 2.0;
            let what = format!("{what} cut under");
            both_take(&what, &body, at, L * (1.0 - shared), |b, e| {
                chamfer_cut_under(b, e, 1.0)
            });
        }
    }
}

/// The same on the part's net twin: both feet kept, the front one `g / 2`, the top one
/// `min(h, 1) / 2`.
#[test]
fn a_low_step_on_nets_is_chamfered_the_same() {
    for h in [1.0, 2.0, 0.8] {
        let body = scx_bodyq::nurbs_twin(&step(0.5, h), &[]).unwrap().body;
        let at = [[L / 2.0, 0.0, 0.0], [L / 2.0, 0.5, h]];
        let front = edge_at(&body, at[0]);
        let alone = chamfer(&body, &[front], 1.0).unwrap_or_else(|e| panic!("net h {h}: {e:?}"));
        let took = vol(&body) - vol(&alone);
        assert!(
            (took - L * 0.25).abs() < 1e-7,
            "net h {h}, front alone: {took}"
        );
        let top = h.min(1.0) / 2.0;
        both_take(
            &format!("net h {h}"),
            &body,
            at,
            L * (0.25 + top),
            |b, e| chamfer(b, e, 1.0),
        );
    }
}

/// What a round of 1 takes over the first `g` from its edge, by the length.
fn round_over(g: f64) -> f64 {
    let c = 1.0 - g;
    let circle = |t: f64| 0.5 * (t * (1.0 - t * t).sqrt() + scx_num::fmath::asin(t));
    g - (circle(1.0) - circle(c))
}

/// Rounds of 1 on both, and a chamfer in front of a round: the rule is not the chamfer's.
#[test]
fn a_low_step_s_rounds_and_mixed_blends_follow_the_same_rule() {
    let quarter = 1.0 - PI / 4.0;
    for h in [1.2, 2.0] {
        let body = step(0.5, h);
        let at = [[L / 2.0, 0.0, 0.0], [L / 2.0, 0.5, h]];
        let takes = L * (round_over(0.5) + quarter);
        both_take(&format!("rounds h {h}"), &body, at, takes, |b, e| {
            blended_past(b, e, Size::Radius(mm(1.0)), Section::Circle)
        });
        // the front ball, tangent to the slab's front, passes through the foot, so it stands
        // `1 - sqrt(3) / 2` lower
        let kept = takes - L * 0.5 * (1.0 - 0.75_f64.sqrt());
        both_take(&format!("rounds h {h} kept"), &body, at, kept, |b, e| {
            round(b, e, 1.0)
        });
        let front = edge_at(&body, at[0]);
        let mixed = |b: &Brep, edges: &[scx_brep::EdgeId]| {
            let asks: Vec<BlendAsk> = edges
                .iter()
                .map(|&e| BlendAsk {
                    edges: vec![e],
                    size: if e == front {
                        Size::Chamfer(Chamfer::Equal(mm(1.0)))
                    } else {
                        Size::Radius(mm(1.0))
                    },
                    section: if e == front {
                        Section::Chord
                    } else {
                        Section::Circle
                    },
                })
                .collect();
            with_cx(|cx| blend_with(b, &asks, &keeping(), cx).map(|d| d.done.body))
        };
        both_take(
            &format!("mixed h {h}"),
            &body,
            at,
            L * (0.25 + quarter),
            mixed,
        );
    }
}

/// A disc of radius 20 with a boss of 19.5 only 1 high on it, both rims chamfered 1: the wall a
/// cylinder. The disc's takes `2 pi rho (rho - 19)` over `rho` in 19.5..20, the boss's
/// `2 pi rho (rho - 18.5)` over 18.5..19.5.
#[test]
fn a_low_boss_s_rim_and_the_disc_s_are_each_chamfered_as_alone() {
    let body = union(
        &cylinder([0.0, 0.0, -10.0], [0.0, 0.0, 1.0], 20.0, 10.0),
        &cylinder([0.0; 3], [0.0, 0.0, 1.0], 19.5, 1.0),
    );
    let ring = |from: f64, lo: f64, hi: f64| {
        let at = |x: f64| x * x * x / 3.0 - from * x * x / 2.0;
        2.0 * PI * (at(hi) - at(lo))
    };
    let takes = ring(19.0, 19.5, 20.0) + ring(18.5, 18.5, 19.5);
    let at = [[-20.0, 0.0, 0.0], [-19.5, 0.0, 1.0]];
    both_take("boss", &body, at, takes, chamfer_past);
    // the boss's foot kept: the disc's takes `2 pi rho 2 (rho - 19.5)`
    let kept = 2.0 * ring(19.5, 19.5, 20.0) + ring(18.5, 18.5, 19.5);
    both_take("boss kept", &body, at, kept, |b, e| chamfer(b, e, 1.0));
    // the same with either rim cut in two at a vertex: past the foot where the disc's is, and
    // by default, the boss's foot kept, where the boss's is
    for (p, takes, keeps) in [(at[0], takes, false), (at[1], kept, true)] {
        let rim = edge_at(&body, p);
        let EdgeShape::Curve { interval, .. } = body.edge(rim).unwrap().shape() else {
            panic!("the rim has no curve");
        };
        let mut draft = body.edit();
        draft.split_edge(rim, interval.mid()).unwrap();
        let split = draft.finish(&Document::default()).unwrap().0;
        both_take("split", &split, at, takes, |b, e| {
            let halves = [p[0], -p[0]].map(|y| edge_at(b, [0.0, y, p[2]]));
            assert_ne!(halves[0], halves[1], "the rim is one edge");
            let mut all = e.to_vec();
            all.extend(halves.into_iter().filter(|h| !e.contains(h)));
            if keeps {
                chamfer(b, &all, 1.0)
            } else {
                chamfer_past(b, &all)
            }
        });
    }
}

/// The step turned so that its long edges, and both ways across them, run aslant the axes: the
/// boxes of the front edge, the foot and the top edge overlap. A point is given as on [`step`].
struct Turned {
    body: Brep,
    axes: [Vec3; 3],
}

impl Turned {
    fn new(g: f64, h: f64) -> Self {
        let r = core::f64::consts::FRAC_1_SQRT_2;
        let (x, z) = (Vec3::new(r, r, 0.0), Vec3::new(0.5, -0.5, r));
        let axes = [x, z.cross(x), z];
        let block = |at: [f64; 3], size: [f64; 3]| {
            let at = Self::place(&axes, at);
            block_in(
                &frame([at.x, at.y, at.z], [z.x, z.y, z.z], [x.x, x.y, x.z]),
                size,
            )
        };
        let body = union(
            &block([0.0, 0.0, -10.0], [L, 30.0, 10.0]),
            &block([0.0, g, 0.0], [L, 30.0 - g, h]),
        );
        Self { body, axes }
    }

    fn place([x, y, z]: &[Vec3; 3], p: [f64; 3]) -> Point3 {
        Point3::ORIGIN + *x * p[0] + *y * p[1] + *z * p[2]
    }

    fn edge(&self, body: &Brep, p: [f64; 3]) -> scx_brep::EdgeId {
        let p = Self::place(&self.axes, p);
        edge_at(body, [p.x, p.y, p.z])
    }
}

fn block_in(at: &Frame, size: [f64; 3]) -> Brep {
    with_cx(|cx| scx_make::block(at, size.map(mm), cx).unwrap().body)
}

/// t2's review 1222zB: on the turned step the foot stands in two columns, under the riser for the
/// front edge and under the slab's top for the step's, and their boxes tell no distance. At one
/// `g` and `h`, and at two, with every pair of asks (the front reaching the riser, the top
/// one the slab, both: at one size and one `g` and `h` the two cuts lie in one plane), either pick first gives one part: what each takes alone, a face for each
/// ask on its own edge with its own size, and the same of every face of the part kept.
#[test]
fn a_turned_step_is_cut_the_same_whichever_edge_is_picked_first() {
    // the foot kept (row PF7858): a triangle up to it
    let takes = |s: f64, over: f64| s * s.min(over) / 2.0;
    for (g, h) in [(0.5, 0.5), (0.5, 0.7), (0.8, 0.5)] {
        let at = Turned::new(g, h);
        let [front, top] = [[L / 2.0, 0.0, 0.0], [L / 2.0, g, h]].map(|p| at.edge(&at.body, p));
        for (a, b) in [(1.0, 1.0), (1.0, 0.4), (0.4, 1.0)] {
            let mut kept: Vec<Vec<f64>> = Vec::new();
            for asked in [[(front, a), (top, b)], [(top, b), (front, a)]] {
                let what = format!("g {g} h {h}, {a} and {b}, {asked:?}");
                let asks = asked.map(|(e, s)| BlendAsk {
                    edges: vec![e],
                    size: Size::Chamfer(Chamfer::Equal(mm(s))),
                    section: Section::Chord,
                });
                let got = with_cx(|cx| blend_with(&at.body, &asks, &keeping(), cx));
                let got = got.unwrap_or_else(|e| panic!("{what}: {e:?}"));
                let out = &got.done.body;
                sound(&what, out);
                let took = vol(&at.body) - vol(out);
                let truth = L * (takes(a, g) + takes(b, h));
                assert!((took - truth).abs() < 1e-7, "{what}: {took}, not {truth}");

                assert_eq!(got.made.len(), 2, "{what}");
                for (i, (e, s)) in asked.into_iter().enumerate() {
                    let made = got.made.iter().find(|m| m.ask() == i).unwrap();
                    assert_eq!(made.edge(), e, "{what}");
                    // where the cut leaves the face it runs whole across
                    // (on the kept face, where the size is as asked)
                    let end = if e == front {
                        [L / 2.0, 0.0, -s]
                    } else {
                        [L / 2.0, g + s, h]
                    };
                    let end = at.edge(out, end);
                    let on = out.edge(end).unwrap().fins().any(|f| f.face == made.face());
                    let by: Vec<_> = got.made.iter().map(|m| (m.face(), m.ask())).collect();
                    assert!(on, "{what}: ask {i} is not beside {end:?}, {by:?}");
                }
                let changes = &got.done.changes;
                let areas = at.body.faces().map(|f| {
                    let of = changes.faces.kept(f.id());
                    of.into_iter()
                        .filter_map(|f| out.face(f))
                        .map(face_area)
                        .sum()
                });
                kept.push(areas.collect());
            }
            for (x, y) in kept[0].iter().zip(&kept[1]) {
                assert!((x - y).abs() < 1e-7, "g {g} h {h}, {a} and {b}: {kept:?}");
            }
        }
    }
}
