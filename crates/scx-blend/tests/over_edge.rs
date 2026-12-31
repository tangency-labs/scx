// Written for solidcorex. Apache-2.0.

//! Row `PF11098`: the outline of a flat top rounded or chamfered wider than one of its sides is
//! long. The part is a block 20 x 20 x 10 with a blind half bore of radius 1.5, 4 deep, in its top
//! front edge, `clear` of the side x 0 (the notch of the case lab's `acid_3_padded_block`).
//!
//! Truth: every wall is upright, so a level cut of the blended body is the outline drawn in by one
//! distance `e`: the square `[e, 20 - e]^2` less the disc `1.5 + e` about the bore's axis. Its
//! area is in closed form, and the volume its integral over the blend's height by Gauss's rule.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::FRAC_PI_2;

use scx_blend::{BlendAsk, Blended, InsertError, RollWhy, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, FaceSide};
use scx_check::{Class, Scope};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;

use crate::arcs_used_up::{chamfer, mm, round, under, vol};
use crate::sc::{extrude_in, polygon};

const L: f64 = 20.0;
const H: f64 = 10.0;
const R: f64 = 1.5;
const DEEP: f64 = 4.0;

/// Where the part stands: turned about its own upright axis and leant, `away` from the origin.
#[derive(Clone, Copy)]
struct Place {
    turn: f64,
    away: f64,
}

const HERE: Place = Place {
    turn: 0.0,
    away: 0.0,
};

impl Place {
    fn axes(self) -> [Vec3; 3] {
        let (s, c) = fmath::sin_cos(self.turn);
        [
            Vec3::new(c, s, 0.0),
            Vec3::new(-s * c, c * c, s),
            Vec3::new(s * s, -c * s, c),
        ]
    }

    fn at(self, p: [f64; 3]) -> Frame {
        let [x, y, z] = self.axes();
        let o = Point3::new(self.away, 0.5 * self.away, self.away);
        Frame::new(o + x * p[0] + y * p[1] + z * p[2], z, x).unwrap()
    }

    fn up(self) -> Vec3 {
        self.axes()[2]
    }
}

fn block(on: Place, from: [f64; 3], size: [f64; 3]) -> Brep {
    under(Proofs::Prove, |cx| {
        scx_make::block(&on.at(from), size.map(mm), cx)
            .unwrap()
            .body
    })
}

fn less(a: &Brep, b: &Brep) -> Brep {
    under(Proofs::Prove, |cx| {
        boolean(a, b, BooleanOp::Subtract, cx).unwrap().body
    })
}

/// `body` less a half bore of radius `R`, `DEEP` down from `H`, about `(x, y)`.
fn bored(on: Place, body: &Brep, x: f64, y: f64) -> Brep {
    let bore = under(Proofs::Prove, |cx| {
        scx_make::cylinder(&on.at([x, y, H - DEEP]), mm(R), mm(DEEP + 1.0), cx)
            .unwrap()
            .body
    });
    less(body, &bore)
}

fn part(on: Place, clear: f64) -> Brep {
    bored(on, &block(on, [0.0; 3], [L, L, H]), R + clear, 0.0)
}

/// The edges of the top.
fn top(on: Place, b: &Brep) -> Vec<EdgeId> {
    level(on, b, 1.0)
}

/// The edges of the face on the plane at height `H` that looks up out of the solid, or down where
/// `looks` is negative.
fn level(on: Place, b: &Brep, looks: f64) -> Vec<EdgeId> {
    let at = on.at([0.0, 0.0, H]).origin();
    let f = b
        .faces()
        .find(|f| {
            let Surface::Plane(p) = f.surface() else {
                return false;
            };
            let n = Vec3::from(p.frame().z());
            let out = if f.shell(FaceSide::Front).region().is_solid() {
                -n
            } else {
                n
            };
            out.dot(on.up()) * looks > 0.999_999
                && (p.frame().origin() - at).dot(on.up()).abs() < 1e-3
        })
        .unwrap();
    f.uses().map(|u| u.edge().id()).collect()
}

/// The integral of `f` over `[a, b]`, by Gauss's rule of five points on 400 parts.
fn integral(f: impl Fn(f64) -> f64, a: f64, b: f64) -> f64 {
    const AT: [(f64, f64); 3] = [
        (0.0, 0.568_888_888_888_888_9),
        (0.538_469_310_105_683_1, 0.478_628_670_499_366_5),
        (0.906_179_845_938_664, 0.236_926_885_056_189_1),
    ];
    let h = 0.5 * (b - a) / 400.0;
    (0..400)
        .map(|i| {
            let m = a + h * (2.0 * f64::from(i) + 1.0);
            let pair = |(x, w): (f64, f64)| {
                w * if x == 0.0 {
                    f(m)
                } else {
                    f(m - h * x) + f(m + h * x)
                }
            };
            h * AT.into_iter().map(pair).sum::<f64>()
        })
        .sum()
}

/// The area of the outline drawn in by `e`.
fn area(clear: f64, e: f64) -> f64 {
    let (q, x) = (R + e, R + clear);
    let under = |t: f64| {
        let t = t.clamp(-q, q);
        0.5 * (t * (q * q - t * t).max(0.0).sqrt() + q * q * fmath::asin(t / q))
    };
    let half = (q * q - e * e).sqrt();
    let from = (e - x).max(-half);
    (L - 2.0 * e) * (L - 2.0 * e) - (under(half) - under(from) - e * (half - from))
}

/// The part's volume, its top outline blended `s` in and down.
fn truth(clear: f64, s: f64, is_round: bool) -> f64 {
    let flat = area(clear, 0.0);
    let whole = L * L * H - (L * L - flat) * DEEP;
    whole
        - if is_round {
            let down = |t: f64| (flat - area(clear, s * (1.0 - fmath::cos(t)))) * s * fmath::cos(t);
            integral(down, 0.0, FRAC_PI_2)
        } else {
            integral(|e| flat - area(clear, e), 0.0, s)
        }
}

fn built(b: &Brep, ask: BlendAsk, proofs: Proofs) -> Result<Blended, InsertError> {
    under(proofs, |cx| blend(b, &[ask], cx))
}

/// `got` is one clean solid of volume `want` with `faces` faces.
fn holds(got: &Blended, want: f64, faces: usize, what: &str) {
    let out = &got.done.body;
    let v = vol(out);
    assert!((v - want).abs() <= 1e-7, "{what}: {v} against {want}");
    let full = under(Proofs::Prove, |cx| {
        scx_check::check(out, cx, Scope::Full).unwrap()
    });
    assert_eq!(full.class, Class::Solid, "{what}");
    assert!(full.list.is_empty(), "{what}: {:?}", full.list);
    assert_eq!(out.faces().count(), faces, "{what}");
}

/// The rounds of the notch and of the side beside it cross over the short piece of front edge
/// between them, its own round a triangle under their crossing.
#[test]
fn the_rounds_beside_a_short_edge_meet_over_it() {
    for clear in [2.1e-5, 1e-3, 0.1, 0.4, 0.9] {
        let b = part(HERE, clear);
        let picks = top(HERE, &b);
        assert_eq!(picks.len(), 6);
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let what = format!("{clear} {proofs:?}");
            let got = built(&b, round(picks.clone(), 0.5), proofs)
                .unwrap_or_else(|e| panic!("{what}: {e:?}"));
            holds(&got, truth(clear, 0.5, true), 14, &what);
        }
    }
}

/// So do chamfers.
#[test]
fn chamfers_beside_a_short_edge_meet_over_it() {
    for clear in [2.1e-5, 1e-3, 0.4] {
        let b = part(HERE, clear);
        let got = built(&b, chamfer(top(HERE, &b), 0.5), Proofs::Prove)
            .unwrap_or_else(|e| panic!("{clear}: {e:?}"));
        holds(&got, truth(clear, 0.5, false), 14, &format!("{clear}"));
    }
}

/// Turned and far out.
#[test]
fn a_short_edge_is_taken_wherever_the_part_stands() {
    for (turn, away) in [(0.7, 0.0), (2.5, 300.0)] {
        let on = Place { turn, away };
        let b = part(on, 0.1);
        let got = built(&b, round(top(on, &b), 0.5), Proofs::Prove)
            .unwrap_or_else(|e| panic!("{turn}: {e:?}"));
        let v = vol(&got.done.body);
        let want = truth(0.1, 0.5, true);
        assert!((v - want).abs() <= 1e-7, "{turn}: {v} against {want}");
    }
}

/// The notch 1e-5 clear of the side: the Boolean leaves the short side out, and the corner it closes up to
/// stands that far off the arc. The two come back along each other there.
#[test]
fn the_rounds_cross_over_a_cusp_whose_corner_stands_off() {
    let turned = Place {
        turn: 2.5,
        away: 300.0,
    };
    for on in [HERE, turned] {
        let b = part(on, 1e-5);
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let what = format!("{} {proofs:?}", on.turn);
            let got = built(&b, round(top(on, &b), 0.5), proofs)
                .unwrap_or_else(|e| panic!("{what}: {e:?}"));
            holds(&got, truth(1e-5, 0.5, true), 13, &what);
        }
    }
}

/// Over such a corner rounds larger than the notch, and rounds far smaller, are left to the insert, which
/// refuses them: cut this way the edge the two rounds cross in was flawed or took minutes, by where the
/// part stood.
#[test]
fn rounds_that_do_not_fit_the_notch_are_not_cut_over_a_cusp() {
    let turned = Place {
        turn: 0.7,
        away: 0.0,
    };
    let b = part(turned, 1e-5);
    for r in [0.05, 1.6] {
        let e = built(&b, round(top(turned, &b), r), Proofs::Sample).unwrap_err();
        assert!(!matches!(e, InsertError::Crease { .. }), "{r}: {e:?}");
    }
    // the notch's own radius fits, wherever the part stands
    for on in [HERE, turned] {
        let b = part(on, 1e-5);
        let got = built(&b, round(top(on, &b), R), Proofs::Sample).unwrap();
        holds(&got, truth(1e-5, R, true), 13, &format!("{} {R}", on.turn));
    }
}

/// The notch 1e-5 into the side on a turned part: the two curves cross, and the insert's chamfers, right
/// before, stay.
#[test]
fn chamfers_where_the_arc_cuts_the_side_stay_the_inserts() {
    for (turn, away) in [(0.7, 0.0), (1.1, 2000.0)] {
        let on = Place { turn, away };
        let b = part(on, -1e-5);
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let what = format!("{turn} {proofs:?}");
            let got = built(&b, chamfer(top(on, &b), 0.5), proofs)
                .unwrap_or_else(|e| panic!("{what}: {e:?}"));
            let v = vol(&got.done.body);
            let want = truth(-1e-5, 0.5, false);
            assert!((v - want).abs() <= 1e-6, "{what}: {v} against {want}");
        }
    }
}

/// A short side whose own round would go no deeper than the resolution is refused by name, in
/// either proof mode: at twice the resolution too, where one of them built it.
#[test]
fn a_side_too_short_for_a_round_of_its_own_is_named() {
    for (clear, proofs) in [
        (1.5e-5, Proofs::Prove),
        (2e-5, Proofs::Prove),
        (2e-5, Proofs::Sample),
    ] {
        let b = part(HERE, clear);
        let picks = top(HERE, &b);
        assert_eq!(picks.len(), 6, "the side stays");
        let got = built(&b, round(picks.clone(), 0.5), proofs).unwrap_err();
        let InsertError::Unrolled {
            why: RollWhy::Short { edge },
            ..
        } = got
        else {
            panic!("{got:?}");
        };
        let e = b.edge(edge).unwrap();
        assert!(
            picks.contains(&edge) && (e.end().point() - e.start().point()).length() < clear + 1e-7
        );
    }
}

/// The prism over `points` from the height `z[0]` to `z[1]`.
fn prism(on: Place, points: &[[f64; 2]], z: [f64; 2]) -> Brep {
    extrude_in(&on.at([0.0; 3]), polygon(points), Vec::new(), z[0], z[1])
}

/// The square with its corner at the origin clipped at 0.2.
const CLIPPED: [[f64; 2]; 5] = [[0.2, 0.0], [L, 0.0], [L, L], [0.0, L], [0.0, 0.2]];

/// What a blend of 0.5 takes from the top of a prism over [`CLIPPED`]: the clip's side is gone once
/// the two beside it, drawn in, meet before it.
fn clipped_loses(is_round: bool) -> f64 {
    let area = |e: f64| {
        let d = (0.2 - (2.0 - 2.0_f64.sqrt()) * e).max(0.0);
        (L - 2.0 * e) * (L - 2.0 * e) - 0.5 * d * d
    };
    let flat = area(0.0);
    if is_round {
        let down = |t: f64| (flat - area(0.5 * (1.0 - fmath::cos(t)))) * 0.5 * fmath::cos(t);
        integral(down, 0.0, FRAC_PI_2)
    } else {
        integral(|e| flat - area(e), 0.0, 0.5)
    }
}

/// Both pick orders of `edges`, blends and proof modes of `b`'s outline build the volume `want`. On a
/// ceiling the insert refuses the picks taken backwards by name (`Concave`), and is let.
fn every_way(b: &Brep, edges: &[EdgeId], on_ceiling: bool, want: impl Fn(bool) -> f64, what: &str) {
    let mut back = edges.to_vec();
    back.reverse();
    for picks in [edges.to_vec(), back] {
        for (is_round, ask) in [(true, round as fn(_, _) -> _), (false, chamfer)] {
            for proofs in [Proofs::Prove, Proofs::Sample] {
                let what = format!("{what} {is_round} {proofs:?} from {:?}", picks[0]);
                let got = match built(b, ask(picks.clone(), 0.5), proofs) {
                    Err(InsertError::Unrolled {
                        why: RollWhy::Concave,
                        ..
                    }) if on_ceiling && picks[0] != edges[0] => continue,
                    got => got.unwrap_or_else(|e| panic!("{what}: {e:?}")),
                };
                let (v, want) = (vol(&got.done.body), want(is_round));
                assert!((v - want).abs() <= 1e-6, "{what}: {v} against {want}");
                let full = under(Proofs::Prove, |cx| {
                    scx_check::check(&got.done.body, cx, Scope::Full).unwrap()
                });
                assert!(full.list.is_empty(), "{what}: {:?}", full.list);
            }
        }
    }
}

/// A clipped corner of straight sides alone, whose blends meet over the clip: taken away from the top
/// of a block, added under the ceiling of a pocket or a cavity of the same outline.
#[test]
fn a_clipped_corner_loses_on_top_and_gains_under_a_ceiling() {
    let t = prism(HERE, &CLIPPED, [0.0, H]);
    let flat = L * L - 0.02;
    every_way(
        &t,
        &level(HERE, &t, 1.0),
        false,
        |k| flat * H - clipped_loses(k),
        "top",
    );
    for (what, z) in [("pocket", [1.0, 14.0]), ("cavity", [-2.0, 14.0])] {
        let b = less(
            &block(HERE, [-2.0, -2.0, z[0]], [24.0, 24.0, z[1] - z[0]]),
            &t,
        );
        let whole = 576.0 * (z[1] - z[0]) - flat * (H - z[0].max(0.0));
        every_way(
            &b,
            &level(HERE, &b, -1.0),
            true,
            |k| whole + clipped_loses(k),
            what,
        );
    }
}

/// The notch's top cut to its height, so that the face looks against its plane's own normal.
#[test]
fn a_top_of_the_other_sense_is_read_by_the_side_the_solid_lies_on() {
    let tall = block(HERE, [0.0; 3], [L, L, H + 2.0]);
    let slab = block(HERE, [-1.0, -1.0, H], [L + 2.0, L + 2.0, 3.0]);
    let b = bored(HERE, &less(&tall, &slab), R + 0.4, 0.0);
    every_way(
        &b,
        &top(HERE, &b),
        false,
        |k| truth(0.4, 0.5, k),
        "cut to height",
    );
}

/// The ceiling of a cavity of the notch's outline is not taken here: its blend adds.
#[test]
fn a_cavity_of_the_notch_is_left_to_the_other_routes() {
    let b = less(
        &block(HERE, [-2.0; 3], [24.0, 24.0, 16.0]),
        &part(HERE, 0.4),
    );
    let whole = 576.0 * 16.0 - (L * L * H - (L * L - area(0.4, 0.0)) * DEEP);
    let picks = level(HERE, &b, -1.0);
    for proofs in [Proofs::Prove, Proofs::Sample] {
        if let Ok(got) = built(&b, round(picks.clone(), 0.5), proofs) {
            assert!(vol(&got.done.body) > whole, "{proofs:?}");
        }
    }
}

/// A pocket beside a far side of the outline, inside the blend's band: the clipped corner still
/// builds by the other routes, and the notch names the face in the way.
#[test]
fn a_pocket_by_a_far_side() {
    let pocket = block(HERE, [8.0, 0.25, 6.0], [2.0, 3.0, 5.0]);
    let b = less(&prism(HERE, &CLIPPED, [0.0, H]), &pocket);
    let picks: Vec<EdgeId> = level(HERE, &b, 1.0)
        .into_iter()
        .filter(|e| {
            let e = b.edge(*e).unwrap();
            let m = e.start().point().lerp(e.end().point(), 0.5);
            m.x < 0.15 || m.y < 0.15
        })
        .collect();
    assert_eq!(picks.len(), 3);
    let got = built(&b, round(picks, 0.5), Proofs::Prove).unwrap();
    let full = under(Proofs::Prove, |cx| {
        scx_check::check(&got.done.body, cx, Scope::Full).unwrap()
    });
    assert!(full.list.is_empty(), "{:?}", full.list);

    let b = less(&part(HERE, 0.4), &pocket);
    let walls = |e: &EdgeId| {
        let e = b.edge(*e).unwrap();
        let (p, q) = (e.start().point(), e.end().point());
        !(p.x.min(q.x) > 7.0 && p.x.max(q.x) < 11.0)
    };
    let picks: Vec<EdgeId> = level(HERE, &b, 1.0).into_iter().filter(walls).collect();
    assert_eq!(picks.len(), 6);
    let got = built(&b, round(picks, 0.5), Proofs::Prove).unwrap_err();
    assert!(
        matches!(
            got,
            InsertError::Unrolled {
                why: RollWhy::Blocked { .. },
                ..
            }
        ),
        "{got:?}"
    );
}

/// A top of straight sides that widens from a side about as long as the resolution is the insert's.
#[test]
fn a_straight_top_as_narrow_as_the_resolution_builds() {
    for (w, want) in [
        (1.95e-5, 198.012_749_626_8),
        (2e-5, 198.012_849_062_9),
        (2.07e-5, 198.012_988_273_3),
    ] {
        let b = prism(
            HERE,
            &[[0.0, 0.0], [w, 0.0], [w + 1.0, L], [-1.0, L]],
            [0.0, H],
        );
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let got = built(&b, round(level(HERE, &b, 1.0), 0.5), proofs)
                .unwrap_or_else(|e| panic!("{w} {proofs:?}: {e:?}"));
            let v = vol(&got.done.body);
            assert!((v - want).abs() <= 1e-8, "{w} {proofs:?}: {v}");
        }
    }
}

/// Two half bores 0.3 apart: the short side between two hollow arcs.
#[test]
fn a_side_between_two_notches_is_taken_whole() {
    let b = bored(
        HERE,
        &bored(HERE, &block(HERE, [0.0; 3], [L, L, H]), 8.0, 0.0),
        11.3,
        0.0,
    );
    let want = |is_round| {
        if is_round {
            3_967.313_115_533_5
        } else {
            3_961.524_084_663_7
        }
    };
    every_way(&b, &top(HERE, &b), false, want, "two notches");
}

/// A budget that runs out anywhere on the way is said as that, on this route and on the ordinary one.
#[test]
fn a_short_budget_is_never_a_refusal() {
    for b in [part(HERE, 0.4), prism(HERE, &CLIPPED, [0.0, H])] {
        let ask = [round(top(HERE, &b), 0.5)];
        let doc = Document::default();
        let settings = Settings::new();
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let work = blend(&b, &ask, &mut cx).unwrap().done.report.work;
        for i in 0..12 {
            let short = settings.with_budget(work * i / 12);
            let mut scratch = Scratch::new();
            let mut cx = Cx::new(&doc, &short, &mut scratch, &stop, &NoTrace);
            let e = blend(&b, &ask, &mut cx).expect_err("a short budget is noticed");
            assert_eq!(e.kind(), ErrorKind::Exhausted, "{i} of 12: {e:?}");
        }
        let set = Stop::new();
        set.set();
        let mut scratch = Scratch::new();
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &set, &NoTrace);
        let e = blend(&b, &ask, &mut cx).expect_err("the stop is seen");
        assert_eq!(e.kind(), ErrorKind::Cancelled, "{e:?}");
    }
}

/// What two notches at opposite corners leave, the one `a` clear of the side x 0, the other `b` clear
/// of the side x 20, the top blended `s`: each takes what it takes alone.
fn truth_of_two(a: f64, b: f64, s: f64, is_round: bool) -> f64 {
    let gone = |e: f64| L * L - (L - 2.0 * e) * (L - 2.0 * e);
    let plain = if is_round {
        let down = |t: f64| gone(s * (1.0 - fmath::cos(t))) * s * fmath::cos(t);
        integral(down, 0.0, FRAC_PI_2)
    } else {
        integral(gone, 0.0, s)
    };
    truth(a, s, is_round) + truth(b, s, is_round) - (L * L * H - plain)
}

/// A short side at one notch, and a second notch at the opposite corner. 1e-5 clear of its side it comes
/// along. 1e-5 into it the two curves cross: the outline is refused, as the edge there came out with a flaw
/// (`CurveShape`, `InnerPoles`) when it was cut this way. Whichever notch is made first. Under a round of 3,
/// larger than the notch, the one 1e-5 clear rules it out too: cut this way, such an edge turned too tight
/// (`CurveShape`, `Radius`) or not by where the part stood.
#[test]
fn a_second_notch_that_cuts_its_side_rules_the_outline_out() {
    let uncut = block(HERE, [0.0; 3], [L, L, H]);
    let two = |b: f64, swapped: bool| {
        let (one, other) = ((R + 0.2, 0.0), (L - R - b, L));
        let (one, other) = if swapped { (other, one) } else { (one, other) };
        bored(HERE, &bored(HERE, &uncut, one.0, one.1), other.0, other.1)
    };
    for swapped in [false, true] {
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let b = two(1e-5, swapped);
            let picks = top(HERE, &b);
            assert_eq!(picks.len(), 7);
            let what = format!("{swapped} {proofs:?}");
            let got = built(&b, round(picks.clone(), 1.0), proofs)
                .unwrap_or_else(|e| panic!("{what}: {e:?}"));
            holds(&got, truth_of_two(0.2, 1e-5, 1.0, true), 17, &what);
            let e = built(&b, round(picks, 3.0), proofs).unwrap_err();
            // the insert's own refusal: no tool was cut
            assert!(!matches!(e, InsertError::Crease { .. }), "{what}: {e:?}");

            let b = two(-1e-5, swapped);
            let picks = top(HERE, &b);
            assert_eq!(picks.len(), 7);
            let e = built(&b, round(picks, 3.0), proofs).unwrap_err();
            assert!(
                matches!(&e, InsertError::Unrolled { overflow, .. } if matches!(**overflow, scx_blend::Overflow::Leaves { .. })),
                "{what}: {e:?}"
            );
        }
    }
}

/// Two cusps and no short side, on a part turned and moved away: the first notch is 1e-5 clear of its
/// side, the second cuts its own by as much. Refused, though the first cusp alone is built.
#[test]
fn a_cusp_that_cuts_its_side_rules_out_one_that_keeps_clear() {
    let on = Place {
        turn: 0.7,
        away: 300.0,
    };
    let one = part(on, 1e-5);
    let b = bored(on, &one, L - R + 1e-5, L);
    for proofs in [Proofs::Prove, Proofs::Sample] {
        built(&one, round(top(on, &one), 0.5), proofs).unwrap();
        let picks = top(on, &b);
        assert_eq!(picks.len(), 6);
        let e = built(&b, round(picks, 0.5), proofs);
        // the insert's own refusal: no tool was cut
        assert!(
            matches!(&e, Err(e) if !matches!(e, InsertError::Crease { .. })),
            "{proofs:?}: {:?}",
            e.map(|d| vol(&d.done.body))
        );
    }
}
