// Written for solidcorex. Apache-2.0.
//! Both ends of a short bar blended in one call, one of them under a boss that hangs over the blend
//! (issue #4102). What stands under the boss is put back by a column of its foot. On a short bar the
//! column runs through the other end's blend too, and must leave that one as it is.
//!
//! The bar of radius 12 and height `h` has a boss of radius 7 on its upper end, 3 high above it and its
//! axis at `x = -2`: its foot reaches to 9 from the bar's axis. The volumes are integrated by hand: what
//! a blend takes of a rim, less what of it stays under the boss.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use std::f64::consts::{FRAC_1_SQRT_2, PI};

use scx_blend::{BlendAsk, Chamfer, InsertError, KeepError, Size, blend};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, Entity, Located, Locus};
use scx_num::budget::Stop;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::vector3d::{UnitVec3, Vec3};
use scx_surface::blend::Section;

use crate::between_lids::moved;
use crate::sc::{
    block, cut, edges_at, extrude_in, frame, mm, p3, polygon, sound, union, vol, with_cx,
};

/// The bar's radius, the boss's, and how far apart their axes are.
const BAR: f64 = 12.0;
const BOSS: f64 = 7.0;
const OFF: f64 = 2.0;

/// The integral of `f` over `[a, b]`, smooth but for square roots at its ends.
fn integral(a: f64, b: f64, f: impl Fn(f64) -> f64) -> f64 {
    let n = 200_000_u32;
    let step = PI / f64::from(n);
    let at = |i: u32| {
        let t = (f64::from(i) + 0.5) * step;
        f(0.5 * (a + b) - 0.5 * (b - a) * fmath::cos(t)) * fmath::sin(t)
    };
    (0..n).map(at).sum::<f64>() * 0.5 * (b - a) * step
}

/// What a blend of `r` takes of a rim of the bar, under a boss (`held`) what does not stay there.
fn taken(r: f64, bevel: bool, held: bool) -> f64 {
    let contact = BAR - r;
    let down = |rho: f64| {
        let t = rho - contact;
        if bevel {
            t
        } else {
            r - (r * r - t * t).max(0.0).sqrt()
        }
    };
    let whole = integral(contact, BAR, |rho| 2.0 * PI * rho * down(rho));
    if !held || contact >= BOSS + OFF {
        return whole;
    }
    // the arc of the circle of `rho` inside the boss's foot
    let arc = |rho: f64| {
        let c = (rho * rho + OFF * OFF - BOSS * BOSS) / (2.0 * rho * OFF);
        2.0 * fmath::acos(c.clamp(-1.0, 1.0)) * rho
    };
    whole
        - integral(contact.max(BOSS - OFF), BOSS + OFF, |rho| {
            arc(rho) * down(rho)
        })
}

/// Where a bar stands: `frame`'s z along its axis, its boss towards `frame`'s -x, and its seam `seam`
/// degrees from `frame`'s x.
struct Placed {
    frame: Frame,
    seam: f64,
}

impl Placed {
    fn upright(seam: f64) -> Self {
        let frame = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        Self { frame, seam }
    }

    /// Along no axis of the world.
    fn askew(seam: f64) -> Self {
        let s = FRAC_1_SQRT_2;
        let frame = frame([3.0, -4.0, 5.0], [0.6 * s, s, 0.8 * s], [0.8, 0.0, -0.6]);
        Self { frame, seam }
    }

    /// The point `x`, `y`, `z` in the frame.
    fn at(&self, [x, y, z]: [f64; 3]) -> [f64; 3] {
        let f = &self.frame;
        let along = |a: UnitVec3, by: f64| Vec3::from(a) * by;
        let p = f.origin() + along(f.x(), x) + along(f.y(), y) + along(f.z(), z);
        [p.x, p.y, p.z]
    }

    fn cylinder(&self, base: [f64; 3], r: f64, h: f64) -> Brep {
        let [o, z, x] = {
            let a = self.seam.to_radians();
            let [bx, by, bz] = base;
            let seam = self.at([bx + fmath::cos(a), by + fmath::sin(a), bz]);
            let o = self.at(base);
            let z = Vec3::from(self.frame.z());
            [o, [z.x, z.y, z.z], [0, 1, 2].map(|i| seam[i] - o[i])]
        };
        with_cx(|cx| {
            scx_make::cylinder(&frame(o, z, x), mm(r), mm(h), cx)
                .unwrap()
                .body
        })
    }

    /// The bar `h` high with its boss on the upper end, and one on the lower end where `both`.
    fn bar(&self, h: f64, both: bool) -> Brep {
        let bar = self.cylinder([0.0; 3], BAR, h);
        let one = union(&bar, &self.cylinder([-OFF, 0.0, h - 3.0], BOSS, 6.0));
        if both {
            union(&one, &self.cylinder([-OFF, 0.0, -3.0], BOSS, 6.0))
        } else {
            one
        }
    }

    /// A point of the upper rim of a bar `h` high, and one of its lower rim.
    fn rims(&self, h: f64) -> [[f64; 3]; 2] {
        [h, 0.0].map(|z| self.at([0.0, BAR, z]))
    }
}

/// The volume of the bar `h` high with its boss, and one on the lower end where `both`, its rims blended.
fn volume(h: f64, [up, low]: [f64; 2], bevel: bool, both: bool) -> f64 {
    let bosses = if both { 2.0 } else { 1.0 };
    PI * (BAR * BAR * h + 3.0 * BOSS * BOSS * bosses)
        - taken(up, bevel, true)
        - taken(low, bevel, both)
}

/// `sizes` of the edges through each point, in one call, all in one ask where `together`.
fn asked(
    b: &Brep,
    sizes: &[([f64; 3], f64)],
    (bevel, together): (bool, bool),
    proofs: Proofs,
) -> Result<Brep, InsertError> {
    let ask = |ps: &[[f64; 3]], r: f64| BlendAsk {
        edges: edges_at(b, ps),
        size: if bevel {
            Size::Chamfer(Chamfer::Equal(mm(r)))
        } else {
            Size::Radius(mm(r))
        },
        section: if bevel {
            Section::Chord
        } else {
            Section::Circle
        },
    };
    let asks: Vec<BlendAsk> = if together {
        let ps: Vec<_> = sizes.iter().map(|s| s.0).collect();
        vec![ask(&ps, sizes[0].1)]
    } else {
        sizes.iter().map(|&(p, r)| ask(&[p], r)).collect()
    };
    let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend(b, &asks, cx).map(|d| d.done.body)
}

fn is(what: &str, got: Result<Brep, InsertError>, want: f64) {
    let body = got.unwrap_or_else(|e| panic!("{what}: {e:?}"));
    sound(what, &body);
    let got = vol(&body);
    assert!((got - want).abs() < 1e-6, "{what}: {got} for {want}");
}

/// The issue's table: the bar's height, both sizes and the chamfered volume. With the bar 60 high, or the
/// upper blend clear of the boss, both ends were built in one call before.
#[test]
fn both_ends_of_a_bar_are_blended_in_one_call() {
    for (h, up, low, chamfered) in [
        (24.0, 5.0, 5.0, 9_718.774_722),
        (24.0, 5.0, 1.0, 10_493.700_910),
        (24.0, 5.0, 0.1, 10_529.976_880),
        (24.0, 4.0, 4.0, 10_250.955_647),
        (24.0, 2.0, 5.0, 10_365.161_362),
        (60.0, 5.0, 5.0, 26_004.791_038),
    ] {
        let place = Placed::upright(0.0);
        let b = place.bar(h, false);
        let [t, l] = place.rims(h);
        assert!((volume(h, [up, low], true, false) - chamfered).abs() < 1e-5);
        for (bevel, proofs) in [
            (true, Proofs::Prove),
            (true, Proofs::Sample),
            (false, Proofs::Prove),
            (false, Proofs::Sample),
        ] {
            let what = format!("h {h}, {up} and {low}, bevel {bevel}, {proofs:?}");
            let want = volume(h, [up, low], bevel, false);
            let sizes = [(t, up), (l, low)];
            is(&what, asked(&b, &sizes, (bevel, false), proofs), want);
            if up == low {
                let one = asked(&b, &sizes, (bevel, true), proofs);
                is(&format!("{what}, one ask"), one, want);
            }
            let in_turn = asked(&b, &sizes[..1], (bevel, false), proofs)
                .and_then(|b| asked(&b, &sizes[1..], (bevel, false), proofs));
            is(&format!("{what}, in turn"), in_turn, want);
        }
    }
}

/// The seam in three places, on planes and on nets, and the bar along no axis of the world: there the
/// boxes of the two ends' blends met on the bar 60 high too, and it was refused.
#[test]
fn wherever_the_seam_is_and_however_the_bar_stands() {
    for (h, place) in [
        (24.0, Placed::upright(90.0)),
        (24.0, Placed::upright(180.0)),
        (24.0, Placed::askew(0.0)),
        (24.0, Placed::askew(90.0)),
        (60.0, Placed::askew(180.0)),
    ] {
        let b = place.bar(h, false);
        let sizes = place.rims(h).map(|p| (p, 5.0));
        for bevel in [true, false] {
            let what = format!("h {h}, seam {}, bevel {bevel}", place.seam);
            let want = volume(h, [5.0; 2], bevel, false);
            is(
                &what,
                asked(&b, &sizes, (bevel, false), Proofs::Sample),
                want,
            );
        }
    }
    for seam in [90.0, 180.0] {
        let place = Placed::upright(seam);
        let net = scx_bodyq::nurbs_twin(&place.bar(24.0, false), &[]).unwrap();
        let sizes = place.rims(24.0).map(|p| (p, 5.0));
        let made = asked(&net.body, &sizes, (true, false), Proofs::Sample);
        let want = volume(24.0, [5.0; 2], true, false);
        is(&format!("nets, seam {seam}"), made, want);
    }
}

/// A boss on each end, each kept beside the other's blend; and bars so short that little or nothing of
/// the wall is left between the two blends.
#[test]
fn a_boss_on_each_end_and_a_bar_with_no_wall_left() {
    let place = Placed::upright(0.0);
    for (h, both) in [
        (24.0, true),
        (10.5, false),
        (10.5, true),
        (10.0, false),
        (10.0, true),
    ] {
        let b = place.bar(h, both);
        let sizes = place.rims(h).map(|p| (p, 5.0));
        for bevel in [true, false] {
            let what = format!("h {h}, two bosses {both}, bevel {bevel}");
            let want = volume(h, [5.0; 2], bevel, both);
            is(
                &what,
                asked(&b, &sizes, (bevel, false), Proofs::Sample),
                want,
            );
        }
    }
}

/// The edge of a step in a bore from below, chamfered up into the heights the upper rim's chamfer is at,
/// right under the boss: what the two take stays apart.
#[test]
fn a_step_under_the_boss_is_chamfered_beside_the_rim() {
    let place = Placed::upright(0.0);
    let bored = cut(
        &place.bar(24.0, false),
        &place.cylinder([0.0, 0.0, -1.0], 6.0, 19.0),
    );
    let b = cut(&bored, &place.cylinder([0.0, 0.0, 17.0], 2.0, 5.0));
    let bar = PI * (144.0 * 24.0 + 147.0 - 36.0 * 18.0 - 4.0 * 4.0) - taken(5.0, true, true);
    for d in [0.5_f64, 3.0] {
        let sizes = [([0.0, BAR, 24.0], 5.0), ([0.0, 2.0, 18.0], d)];
        // the frustum about the bore, less the bore
        let step = PI * d * ((2.0 + d) * (2.0 + d) + 2.0 * (2.0 + d) + 4.0) / 3.0 - PI * 4.0 * d;
        let made = asked(&b, &sizes, (true, false), Proofs::Sample);
        is(&format!("step {d}"), made, bar - step);
    }
}

/// A block's top edge rounded 2 under a boss and its upright edge beside it rounded 5. Where the boss
/// stands over what the upright edge's round takes, which runs on into what the top edge's does, a
/// column would fill both down to the block's foot: that round is in the way, and is named. Further
/// along the edge the boss is kept, and without it both are rounded.
#[test]
fn a_round_that_runs_on_under_the_boss_is_in_the_way() {
    let plain = block([0.0; 3], [20.0; 3]);
    let sizes = [([10.0, 0.0, 20.0], 2.0), ([0.0, 0.0, 10.0], 5.0)];
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let rounds = vol(&asked(&plain, &sizes, (false, false), proofs).unwrap());
        // between y = 0.8 and the contact line at y = 2, what the top edge's round takes of a section
        let u: f64 = 1.2;
        let under = 2.0 * u - 0.5 * (u * (4.0 - u * u).sqrt() + 4.0 * fmath::asin(u / 2.0));
        for (x, clear) in [(0.8, false), (8.0, true)] {
            let boss = block([x, 0.8, 19.0], [5.0, 5.0, 4.0]);
            let made = asked(&union(&plain, &boss), &sizes, (false, false), proofs);
            if clear {
                let want = rounds + 5.0 * 5.0 * 3.0 + 5.0 * under;
                is(&format!("boss at {x}, {proofs:?}"), made, want);
            } else {
                assert!(
                    matches!(
                        &made,
                        Err(InsertError::Kept {
                            cause: KeepError::OtherRound { .. },
                            ..
                        })
                    ),
                    "{proofs:?}: {made:?}"
                );
            }
        }
    }
}

/// The front edges of a slab 40 by 24 and `h` high blended by `r`, above and below.
fn front(h: f64, r: f64) -> [([f64; 3], f64); 2] {
    [h, 0.0].map(|z| ([30.0, 0.0, z], r))
}

/// Such a slab with blocks 3 high on it, each over `x` and `y`.
fn slab(h: f64, bosses: &[[[f64; 2]; 2]]) -> Brep {
    bosses
        .iter()
        .fold(block([0.0; 3], [40.0, 24.0, h]), |b, [x, y]| {
            let size = [x[1] - x[0], y[1] - y[0], 4.0];
            union(&b, &block([x[0], y[0], h - 1.0], size))
        })
}

/// A slab's two front edges under one block or two that touch, down to where the two blends of 4 meet at half
/// its height. Either edge first, on planes and on nets, each made face is in the body, once, and names its
/// edge. By hand: what a blend takes of a section 4 deep, and what of it stays under a block from `y = a` on.
#[test]
fn a_slab_s_front_edges_are_blended_under_one_block_or_two_in_either_order() {
    let r: f64 = 4.0;
    // what the blend takes of a section from its contact out to `t` from there
    let taken = |bevel: bool, t: f64| {
        if bevel {
            0.5 * t * t
        } else {
            r * t - 0.5 * (t * (r * r - t * t).max(0.0).sqrt() + r * r * fmath::asin(t / r))
        }
    };
    let one = [[[10.0, 20.0], [1.0, 9.0]]];
    let two = [[[4.0, 12.0], [1.0, 9.0]], [[12.0, 22.0], [2.0, 9.0]]];
    for (h, bosses) in [(20.0, &one[..]), (8.0, &one), (20.0, &two), (8.0, &two)] {
        let b = slab(h, bosses);
        let net = scx_bodyq::nurbs_twin(&b, &[]).unwrap().body;
        for bevel in [true, false] {
            let kept = bosses
                .iter()
                .map(|[x, y]| (x[1] - x[0]) * (3.0 * (y[1] - y[0]) + taken(bevel, r - y[0])));
            let want = 40.0 * 24.0 * h - 2.0 * 40.0 * taken(bevel, r) + kept.sum::<f64>();
            let [up, low] = front(h, r);
            for (on, b, proofs) in [
                ("planes", &b, Proofs::Prove),
                ("planes", &b, Proofs::Sample),
                ("nets", &net, Proofs::Sample),
            ] {
                for sizes in [[up, low], [low, up]] {
                    let what = format!(
                        "h {h}, {} blocks, {on}, bevel {bevel}, {proofs:?}",
                        bosses.len()
                    );
                    let made = whole(
                        b,
                        &sizes,
                        bevel,
                        &Settings::new().with_proofs(proofs),
                        &Stop::new(),
                    );
                    let made = made.0.unwrap_or_else(|e| panic!("{what}: {e:?}"));
                    let faces: Vec<_> = made.made.iter().map(scx_blend::MadeFace::face).collect();
                    for (p, _) in sizes {
                        let edge = edges_at(b, &[p])[0];
                        let of = made.made.iter().filter(|m| m.edge() == edge);
                        let of: Vec<_> = of.map(scx_blend::MadeFace::face).collect();
                        assert!(!of.is_empty(), "{what}: {faces:?}");
                        for f in of {
                            assert_eq!(faces.iter().filter(|&&g| g == f).count(), 1, "{what}");
                            let on = made.done.body.face(f).unwrap().bounding_box().unwrap();
                            let near = (on.min().z + on.max().z) / 2.0 - p[2];
                            assert!(near.abs() < 3.0, "{what}: {near}");
                        }
                    }
                    is(&what, Ok(made.done.body), want);
                }
            }
        }
    }
}

/// [`blend`] of `sizes`, each an ask, and the work it charged.
fn whole(
    b: &Brep,
    sizes: &[([f64; 3], f64)],
    bevel: bool,
    settings: &Settings,
    stop: &Stop,
) -> (Result<scx_blend::Blended, InsertError>, u64) {
    let asks: Vec<BlendAsk> = sizes
        .iter()
        .map(|&(p, r)| BlendAsk {
            edges: edges_at(b, &[p]),
            size: if bevel {
                Size::Chamfer(Chamfer::Equal(mm(r)))
            } else {
                Size::Radius(mm(r))
            },
            section: if bevel {
                Section::Chord
            } else {
                Section::Circle
            },
        })
        .collect();
    let (doc, mut scratch) = (Document::default(), Scratch::new());
    let made = blend(
        b,
        &asks,
        &mut Cx::new(&doc, settings, &mut scratch, stop, &NoTrace),
    );
    (made, scratch.charged())
}

/// The part as it stands, turned by 40, 45 and 50 degrees about Z, and turned about no axis of the world.
fn turns() -> [Affine; 5] {
    let about = |[x, y, z]: [f64; 3], d: f64| {
        Affine::rotation(p3([0.0; 3]), Vec3::new(x, y, z), d.to_radians()).unwrap()
    };
    let up = [0.0, 0.0, 1.0];
    [
        about(up, 0.0),
        about(up, 40.0),
        about(up, 45.0),
        about(up, 50.0),
        about([0.6, 0.48, 0.64], 63.0),
    ]
}

/// A block 40 x 24 x 20, on a foot 5 high that goes on past it by 10 all round where `footed`, with bosses of
/// 0.7 x 0.7 on it, 3 high and 0.2 from the front, each from its `x` on.
fn small(footed: bool, xs: &[f64]) -> Brep {
    let mut part = block([0.0; 3], [40.0, 24.0, 20.0]);
    if footed {
        part = union(&part, &block([-10.0, -10.0, -5.0], [60.0, 44.0, 5.0]));
    }
    xs.iter().fold(part, |b, x| {
        union(&b, &block([*x, 0.2, 19.0], [0.7, 0.7, 4.0]))
    })
}

/// The front top edge by 2 and the upright edge at the corner by 5.
const TOP_AND_UPRIGHT: [([f64; 3], f64); 2] = [([20.0, 0.0, 20.0], 2.0), ([0.0, 0.0, 10.0], 5.0)];

fn turned(sizes: &[([f64; 3], f64)], map: &Affine) -> Vec<([f64; 3], f64)> {
    let at = |&(p, r): &([f64; 3], f64)| {
        let q = map.apply(p3(p));
        ([q.x, q.y, q.z], r)
    };
    sizes.iter().map(at).collect()
}

/// A small boss near the upright edge of a block that stands on a wider foot. All of its column is in what the
/// upright edge's round of 5 takes and never comes to that round's face: no blend's face would end a pillar
/// 0.7 x 0.7 x 20 down to the foot. The round is in the way, whichever edge is first and however the part is
/// turned: at 45 degrees the boxes of the round's face and of the column are clear of each other. The stock
/// comes to no face of it, so the refusal names the boss's face and the one other edge that was picked. So it
/// is where another boss, clear of the round, is put back too. Without the foot, and on nets, some step
/// refuses it.
#[test]
fn a_boss_all_inside_what_an_upright_round_takes_is_no_pillar() {
    let footed = small(true, &[0.2]);
    let net = scx_bodyq::nurbs_twin(&footed, &[]).unwrap().body;
    for (k, map) in turns().iter().enumerate() {
        let [first, second] = [0, 1].map(|i| turned(&TOP_AND_UPRIGHT, map)[i]);
        for (on, b) in [
            ("planes", &footed),
            ("two bosses", &small(true, &[0.2, 12.0])),
            ("two, the other first", &small(true, &[12.0, 0.2])),
        ] {
            let b = moved(b, map);
            for (bevel, proofs) in [
                (true, Proofs::Prove),
                (true, Proofs::Sample),
                (false, Proofs::Prove),
                (false, Proofs::Sample),
            ] {
                for sizes in [[first, second], [second, first]] {
                    let made = asked(&b, &sizes, (bevel, false), proofs);
                    let what = format!("turn {k}, {on}, bevel {bevel}, {proofs:?}");
                    among(&what, &b, made, map, &[second.0]);
                }
            }
        }
        for (on, b) in [("no foot", &small(false, &[0.2])), ("nets", &net)] {
            let b = moved(b, map);
            for (bevel, proofs) in [
                (true, Proofs::Prove),
                (true, Proofs::Sample),
                (false, Proofs::Prove),
                (false, Proofs::Sample),
            ] {
                let made = asked(&b, &[first, second], (bevel, false), proofs);
                assert!(
                    made.is_err(),
                    "turn {k}, {on}, bevel {bevel}, {proofs:?}: {:?}",
                    made.map(|b| vol(&b))
                );
            }
        }
    }
}

/// `made` is refused for a round that is not told: it names the top of [`small`], moved by `map`, as the boss's
/// face, and the edges of `b` through `picks` as those that may be in the way, no more and no fewer, in what it
/// says and in the places it shows.
fn among(what: &str, b: &Brep, made: Result<Brep, InsertError>, map: &Affine, picks: &[[f64; 3]]) {
    let on = made.as_ref().err().map(Located::loci);
    let (face, support, edges) = match made {
        Err(InsertError::Kept {
            face,
            cause: KeepError::OneOfRounds { support, edges },
        }) => (face, support, edges),
        made => panic!("{what}: {:?}", made.map(|b| vol(&b))),
    };
    assert_eq!(face, support, "{what}");
    let top = b.face(support).unwrap();
    for u in top.uses() {
        let z = map.inverse().unwrap().apply(u.start().point()).z;
        assert!((z - 20.0).abs() < 1e-9, "{what}: {z}");
    }
    let mut want = edges_at(b, picks);
    want.sort();
    assert_eq!(edges, want, "{what}");
    // and so do the places it gives to be shown
    let shown = [face, support].map(Entity::Face).into_iter();
    let shown = shown.chain(want.into_iter().map(Entity::Edge));
    assert_eq!(on, Some(shown.map(Locus::Entity).collect()), "{what}");
}

/// Both front uprights are rounded beside the top edge, and the boss stands in what one of them takes: at the
/// left end or at the right. The comparison with the top edge's round alone says that one of the two is in the
/// way and not which, so both are named, whichever end the boss is at and whichever edge is first, and none is
/// blamed. Without the boss all three are built.
#[test]
fn where_either_upright_may_be_in_the_way_both_are_named() {
    let [top, left] = TOP_AND_UPRIGHT;
    let right = ([40.0, 0.0, 10.0], 5.0);
    for (k, map) in turns().iter().enumerate() {
        let sizes = turned(&[top, left, right], map);
        let back: Vec<_> = sizes.iter().rev().copied().collect();
        for bevel in [true, false] {
            let bare = moved(&small(true, &[]), map);
            sound(
                "bare",
                &asked(&bare, &sizes, (bevel, false), Proofs::Sample).unwrap(),
            );
            for xs in [&[39.1][..], &[0.2], &[0.2, 39.1], &[39.1, 0.2]] {
                let b = moved(&small(true, xs), map);
                for proofs in [Proofs::Prove, Proofs::Sample] {
                    for picked in [&sizes, &back] {
                        let what = format!("turn {k}, boss at {xs:?}, bevel {bevel}, {proofs:?}");
                        let made = asked(&b, picked, (bevel, false), proofs);
                        among(&what, &b, made, map, &[sizes[1].0, sizes[2].0]);
                    }
                }
            }
        }
    }
}

/// The wider foot carries an L far from the boss, and its inner upright edge is rounded with the two edges beside
/// it, one of them hollow. The round that wraps round the hollow one rounds an arc of a body in between, which the
/// part asked does not have: the refusal names the edges that were picked and not that arc, whichever end the boss
/// is at, in either order, each edge in an ask of its own or the equal ones in one. Without the boss all is built.
#[test]
fn only_picked_edges_are_named_where_a_round_wraps_round_another() {
    let [top, left] = TOP_AND_UPRIGHT;
    let right = ([40.0, 0.0, 10.0], 5.0);
    let bent = [[10.0, 29.0, 6.0], [10.0, 26.0, 10.0], [17.0, 26.0, 6.0]];
    let l = union(
        &block([4.0, 26.0, -1.0], [20.0, 6.0, 7.0]),
        &block([4.0, 26.0, -1.0], [6.0, 6.0, 15.0]),
    );
    let single: Vec<(Vec<[f64; 3]>, f64)> = [left, top, right]
        .into_iter()
        .chain(bent.map(|p| (p, 1.0)))
        .map(|(p, r)| (vec![p], r))
        .collect();
    let grouped = vec![
        (vec![left.0, right.0], 5.0),
        (vec![top.0], 2.0),
        (bent.to_vec(), 1.0),
    ];
    let ask = |b: &Brep, picks: &[(Vec<[f64; 3]>, f64)], proofs: Proofs| {
        let asks: Vec<BlendAsk> = picks
            .iter()
            .map(|(ps, r)| BlendAsk {
                edges: edges_at(b, ps),
                size: Size::Radius(mm(*r)),
                section: Section::Circle,
            })
            .collect();
        let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        blend(
            b,
            &asks,
            &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace),
        )
    };
    let bare = union(&small(true, &[]), &l);
    let still = Affine::rotation(p3([0.0; 3]), Vec3::Z, 0.0).unwrap();
    for picks in [&single, &grouped] {
        let back: Vec<_> = picks.iter().rev().cloned().collect();
        for picks in [picks, &back] {
            let made = ask(&bare, picks, Proofs::Sample).unwrap();
            sound("bare", &made.done.body);
            // the arc is there: a made face is of an edge that the part does not have
            assert!(made.made.iter().any(|m| bare.edge(m.edge()).is_none()));
            for x in [0.2, 39.1] {
                let b = union(&small(true, &[x]), &l);
                for proofs in [Proofs::Prove, Proofs::Sample] {
                    let what = format!("boss at {x}, {proofs:?}, {} asks", picks.len());
                    let made = ask(&b, picks, proofs).map(|d| d.done.body);
                    let others = [left.0, right.0, bent[0], bent[1], bent[2]];
                    among(&what, &b, made, &still, &others);
                }
            }
        }
    }
}

/// The block's far corner is cut off by a sliver 0.2 wide. The round of 0.02 along the sliver's top goes whole into
/// the rounds of 2 on either side of it, so that pick has no face of its own. It is on the boss's own face all the
/// same: it is no candidate where the boss stands in what the near upright's round takes, and where the boss stands
/// clear it is built. By hand: what the front's round takes under the boss.
#[test]
fn a_pick_on_the_boss_s_face_that_left_no_face_is_no_candidate() {
    let outline = [
        [0.0, 0.0],
        [39.8, 0.0],
        [40.0, 0.2],
        [40.0, 24.0],
        [0.0, 24.0],
    ];
    let at = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let body = extrude_in(&at, polygon(&outline), vec![], 0.0, 20.0);
    let bare = union(&body, &block([-10.0, -10.0, -5.0], [60.0, 44.0, 5.0]));
    let sizes = [
        ([0.0, 0.0, 10.0], 5.0),
        ([40.0, 12.0, 20.0], 2.0),
        ([39.9, 0.1, 20.0], 0.02),
        ([20.0, 0.0, 20.0], 2.0),
    ];
    let back: Vec<_> = sizes.iter().rev().copied().collect();
    let still = Affine::rotation(p3([0.0; 3]), Vec3::Z, 0.0).unwrap();
    let down = |y: f64| 2.0 - (4.0 - (2.0 - y) * (2.0 - y)).sqrt();
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let without = vol(&asked(&bare, &sizes, (false, false), proofs).unwrap());
        let want = without + 0.7 * (0.7 * 3.0 + integral(0.2, 0.9, down));
        for sizes in [&sizes[..], &back] {
            let what = format!("{proofs:?}, {:?} first", sizes[0].0);
            let with = |x: f64| union(&bare, &block([x, 0.2, 19.0], [0.7, 0.7, 4.0]));
            let b = with(18.0);
            let settings = Settings::new().with_proofs(proofs);
            let (made, _) = whole(&b, sizes, false, &settings, &Stop::new());
            let made = made.unwrap_or_else(|e| panic!("{what}: {e:?}"));
            let sliver = edges_at(&b, &[[39.9, 0.1, 20.0]])[0];
            assert!(made.made.iter().all(|m| m.edge() != sliver), "{what}");
            is(&what, Ok(made.done.body), want);

            let b = with(0.2);
            let made = asked(&b, sizes, (false, false), proofs);
            among(&what, &b, made, &still, &[[0.0, 0.0, 10.0]]);
        }
    }
}

/// A boss of 5 x 5 whose stock ends on the face of the round of one upright, at the left end of the block or at
/// the right, with both uprights rounded. That round is seen in the way, so its face is the one named, never the
/// other's, whichever edge is first.
#[test]
fn the_upright_whose_face_the_stock_ends_on_is_named() {
    let [top, left] = TOP_AND_UPRIGHT;
    let right = ([40.0, 0.0, 10.0], 5.0);
    for footed in [false, true] {
        for (x, near) in [(0.8, [0.0, 5.0]), (34.2, [35.0, 40.0])] {
            let b = union(&small(footed, &[]), &block([x, 0.8, 19.0], [5.0, 5.0, 4.0]));
            // the boss's faces: those with a corner above the block
            let boss: Vec<_> = (b.faces())
                .filter(|f| f.uses().any(|u| u.start().point().z > 20.5))
                .map(scx_brep::Face::id)
                .collect();
            let bare = with_cx(|cx| scx_local::delete_picks_alone(&b, &boss, cx)).unwrap();
            for sizes in [[top, left, right], [right, left, top]] {
                for (bevel, proofs) in [(true, Proofs::Prove), (false, Proofs::Sample)] {
                    let what = format!("foot {footed}, boss at {x}, bevel {bevel}, {proofs:?}");
                    let face = match asked(&b, &sizes, (bevel, false), proofs) {
                        Err(InsertError::Kept {
                            cause: KeepError::OtherRound { face },
                            ..
                        }) => face,
                        made => panic!("{what}: {:?}", made.map(|b| vol(&b))),
                    };
                    // the face is one of the blend of the part without the boss
                    let round = asked(&bare.body, &sizes, (bevel, false), proofs).unwrap();
                    let on = round.face(face).unwrap().bounding_box().unwrap();
                    assert!(
                        on.min().x > near[0] - 0.01 && on.max().x < near[1] + 0.01,
                        "{what}: {on:?}"
                    );
                    assert!(on.min().z < 0.01 && on.max().z > 15.0, "{what}: {on:?}");
                }
            }
        }
    }
}

/// The same boss 8 along the edge is clear of what the upright's round takes, and is built however the part is
/// turned: the part blended without it, the boss, and by hand what the top edge's blend takes under it.
#[test]
fn a_boss_clear_of_an_upright_round_is_put_back_however_the_part_is_turned() {
    let (b, bare) = (small(true, &[8.0]), small(true, &[]));
    let net = scx_bodyq::nurbs_twin(&b, &[]).unwrap().body;
    for (k, map) in turns().iter().enumerate() {
        let sizes = turned(&TOP_AND_UPRIGHT, map);
        for bevel in [true, false] {
            let down = |y: f64| {
                if bevel {
                    2.0 - y
                } else {
                    2.0 - (4.0 - (2.0 - y) * (2.0 - y)).sqrt()
                }
            };
            let without = asked(&bare, &TOP_AND_UPRIGHT, (bevel, false), Proofs::Sample).unwrap();
            let want = vol(&without) + 0.7 * (0.7 * 3.0 + integral(0.2, 0.9, down));
            for (on, b, proofs) in [
                ("planes", &b, Proofs::Prove),
                ("planes", &b, Proofs::Sample),
                ("nets", &net, Proofs::Sample),
            ] {
                for sizes in [[sizes[0], sizes[1]], [sizes[1], sizes[0]]] {
                    let made = asked(&moved(b, map), &sizes, (bevel, false), proofs);
                    is(
                        &format!("turn {k}, {on}, bevel {bevel}, {proofs:?}"),
                        made,
                        want,
                    );
                }
            }
        }
    }
}

/// The picked top edge runs into a taller block whose side leans away from the boss. That side goes on down in
/// what the edge's own blend takes, and the stock under the boss ends on it as well as on the blend. An edge far
/// off is blended in the same call, so the two are told apart by the own blend alone: the boss is built. By
/// hand: under the foot the stock is as deep as the nearer of the blend and the leaning side.
#[test]
fn a_boss_s_stock_that_ends_on_a_leaning_side_is_the_boss_s() {
    let front = frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    let outline = [
        [0.0, 0.0],
        [80.0, 0.0],
        [80.0, 40.0],
        [60.0, 40.0],
        [40.0, 20.0],
        [0.0, 20.0],
    ];
    let bare = extrude_in(&front, polygon(&outline), vec![], -24.0, 0.0);
    let b = union(&bare, &block([39.0, 0.4, 19.5], [0.6, 1.0, 3.5]));
    let sizes = [([20.0, 0.0, 20.0], 2.0), ([80.0, 24.0, 20.0], 2.0)];
    for bevel in [true, false] {
        let blend = |y: f64| {
            if bevel {
                2.0 - y
            } else {
                2.0 - (4.0 - (2.0 - y) * (2.0 - y)).sqrt()
            }
        };
        // over x from 39 to 39.6 the side is 40 - x deep: the integral of the lesser of that and `d`
        let across = |d: f64| {
            let d = d.clamp(0.4, 1.0);
            d * (1.0 - d) + 0.5 * (d * d - 0.16)
        };
        let deep = integral(0.4, 1.4, |y| {
            let d = blend(y);
            if d <= 0.4 { 0.6 * d } else { across(d) }
        });
        let without = asked(&bare, &sizes, (bevel, false), Proofs::Sample).unwrap();
        let want = vol(&without) + 0.6 * 3.0 + deep;
        for (k, map) in turns().iter().enumerate() {
            let [first, second] = [0, 1].map(|i| turned(&sizes, map)[i]);
            for proofs in [Proofs::Prove, Proofs::Sample] {
                for sizes in [[first, second], [second, first]] {
                    let made = asked(&moved(&b, map), &sizes, (bevel, false), proofs);
                    is(&format!("turn {k}, bevel {bevel}, {proofs:?}"), made, want);
                }
            }
        }
    }
}

/// Three rounds of 3 meet at a block's corner in a ball, beside an 8 x 8 boss 3 high that starts 1.2 or 2.5
/// from both sides. The ball is a corner of the top edges' rounds, so the stock under the boss stays down to it.
/// The upright's round takes nothing under the boss, though it is a round of another edge. By hand: the bare
/// block loses 75 of a round's section and the corner's cube less an eighth of the ball; under the boss the
/// stock is as deep as the ball and the two rounds are below the top. However the part is turned, with the
/// block on a wider foot too.
#[test]
fn a_boss_over_a_ball_corner_keeps_its_stock_down_to_the_ball() {
    let r: f64 = 3.0;
    let picks = [
        ([20.0, 0.0, 20.0], r),
        ([0.0, 12.0, 20.0], r),
        ([0.0, 0.0, 10.0], r),
    ];
    let plate = block([-10.0, -10.0, -5.0], [60.0, 44.0, 5.0]);
    for from in [1.2, 2.5] {
        let deep = |x: f64, y: f64| {
            let [dx, dy] = [x, y].map(|t| (r - t).max(0.0));
            r - (r * r - dx * dx - dy * dy).max(0.0).sqrt()
        };
        // over the square where both count, and the two strips where one does
        let n = 400_u32;
        let step = (r - from) / f64::from(n);
        let mid = |i: u32| from + (f64::from(i) + 0.5) * step;
        let square: f64 = (0..n)
            .flat_map(|i| (0..n).map(move |j| (i, j)))
            .map(|(i, j)| deep(mid(i), mid(j)))
            .sum::<f64>()
            * step
            * step;
        let strip = (from + 8.0 - r) * integral(from, r, |t| deep(t, r));
        let lost = 75.0 * r * r * (1.0 - PI / 4.0) + r * r * r * (1.0 - PI / 6.0);
        let want = 40.0 * 24.0 * 20.0 - lost + 192.0 + square + 2.0 * strip;
        let b = union(
            &block([0.0; 3], [40.0, 24.0, 20.0]),
            &block([from, from, 19.0], [8.0, 8.0, 4.0]),
        );
        let net = scx_bodyq::nurbs_twin(&b, &[]).unwrap().body;
        let footed = union(&b, &plate);
        let foot = 60.0 * 44.0 * 5.0;
        for (on, b, want, proofs) in [
            ("planes", &b, want, Proofs::Prove),
            ("planes", &b, want, Proofs::Sample),
            ("nets", &net, want, Proofs::Sample),
            ("a wider foot", &footed, want + foot, Proofs::Sample),
        ] {
            for (k, map) in turns().iter().enumerate() {
                let sizes = turned(&picks, map);
                let back: Vec<_> = sizes.iter().rev().copied().collect();
                for sizes in [&sizes, &back] {
                    let made = asked(&moved(b, map), sizes, (false, false), proofs);
                    let what = format!("from {from}, turn {k}, {on}, {proofs:?}");
                    let body = made.unwrap_or_else(|e| panic!("{what}: {e:?}"));
                    sound(&what, &body);
                    let got = vol(&body);
                    // the sum over the square is good to 4e-6
                    assert!((got - want).abs() < 1e-5, "{what}: {got} for {want}");
                }
            }
        }
    }
}

/// The whole of it on the work it charges, on less, and stopped: what parts the column is counted, and a
/// spent budget and a stop are said as that.
#[test]
fn a_bar_s_two_ends_on_a_short_budget_or_stopped_say_so() {
    let b = slab(8.0, &[[[10.0, 20.0], [1.0, 9.0]]]);
    let sizes = front(8.0, 4.0);
    let run = |limit: Option<u64>, stop: &Stop| {
        let settings = Settings::new().with_proofs(Proofs::Sample);
        let settings = match limit {
            Some(limit) => settings.with_budget(limit),
            None => settings,
        };
        whole(&b, &sizes, true, &settings, stop)
    };
    let (made, work) = run(None, &Stop::new());
    assert!(made.is_ok());
    assert!(run(Some(work), &Stop::new()).0.is_ok());
    for limit in (0..16).map(|k| work * k / 16).chain([work - 1]) {
        let (made, _) = run(Some(limit), &Stop::new());
        let e = made.map(|d| d.done.report.work).unwrap_err();
        assert_eq!(
            e.kind(),
            scx_num::error::ErrorKind::Exhausted,
            "{limit} of {work}: {e:?}"
        );
    }
    let stop = Stop::new();
    stop.set();
    let (made, _) = run(None, &stop);
    assert!(
        matches!(made, Err(InsertError::Stopped)),
        "{:?}",
        made.map(|d| d.made)
    );
}

/// The same for a boss whose stock has to be compared with the top edge's blend alone: on the least
/// budget that is enough it is refused for one of the other rounds, and on less, one unit short too, or stopped,
/// it says that and blames none.
#[test]
fn the_comparison_on_a_short_budget_or_stopped_says_so() {
    let [top, left] = TOP_AND_UPRIGHT;
    let b = small(true, &[39.1]);
    let sizes = [top, left, ([40.0, 0.0, 10.0], 5.0)];
    for bevel in [true, false] {
        let run = |limit: Option<u64>, stop: &Stop| {
            let settings = Settings::new().with_proofs(Proofs::Sample);
            let settings = match limit {
                Some(limit) => settings.with_budget(limit),
                None => settings,
            };
            whole(&b, &sizes, bevel, &settings, stop)
        };
        let among = |made: &Result<scx_blend::Blended, InsertError>| {
            matches!(
                made,
                Err(InsertError::Kept {
                    cause: KeepError::OneOfRounds { .. },
                    ..
                })
            )
        };
        let (made, work) = run(None, &Stop::new());
        assert!(among(&made));
        // what a refused call says it charged is not all it asked of its budget, so the least is searched
        let (mut short, mut least) = (0, 8 * work);
        assert!(among(&run(Some(least), &Stop::new()).0));
        while least - short > 1 {
            let mid = short.midpoint(least);
            if among(&run(Some(mid), &Stop::new()).0) {
                least = mid;
            } else {
                short = mid;
            }
        }
        println!("bevel {bevel}: {least} is enough, {work} said");
        for limit in (0..64).map(|k| least * k / 64).chain([short]) {
            let e = run(Some(limit), &Stop::new())
                .0
                .map(|d| d.made)
                .unwrap_err();
            assert_eq!(
                e.kind(),
                scx_num::error::ErrorKind::Exhausted,
                "{limit} of {least}: {e:?}"
            );
        }
        let stop = Stop::new();
        stop.set();
        let (made, _) = run(None, &stop);
        assert!(matches!(made, Err(InsertError::Stopped)));
    }
}
