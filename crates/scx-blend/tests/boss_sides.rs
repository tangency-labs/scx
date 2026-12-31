// Written for solidcorex. Apache-2.0.
//! Row `PF7036` (Brett, D113): under a blend stopped on the walls, a boss's curved sides go on below
//! its foot, each on its own surface: a ball's, a ring torus's, a net's, and past a net's end along
//! its end tangents. What stays under the boss is what lies inside them. Every volume here is
//! against the integral of the boss's section over the depth, written from the drawing; each body is
//! blended in both modes, at the origin and 2000 along the edge.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;

use scx_blend::{
    BlendAsk, BlendOptions, Chamfer, InsertError, KeepError, Size, WallFoot, blend_with,
};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, Origin};
use scx_make::loft::{Loft, LoftRules, Section as LoftSection, loft};
use scx_num::budget::Stop;
use scx_planar::Segment;
use scx_surface::Surface;
use scx_surface::blend::Section;

use crate::sc::{
    Where, arc, block, classify, common, cut, cylinder, edge_at, ellipse_within, extrude_in, frame,
    kept_below, line, mm, p2, polygon, revolve_in, sound, union, vol, with_cx,
};

/// The block the bosses stand on, 40 along the edge at y 0, z 14, from `x`.
fn base(x: f64) -> Brep {
    block([x, 0.0, 0.0], [40.0, 30.0, 14.0])
}

/// The part of `tool` from the block's top up to `h` over it.
fn above(tool: &Brep, x: f64, h: f64) -> Brep {
    common(tool, &block([x, -20.0, 14.0], [40.0, 60.0, h]))
}

/// The front top edge of `b` blended by `d`, stopped on the walls.
fn stopped(b: &Brep, x: f64, size: (f64, bool), settings: Settings) -> Result<Brep, InsertError> {
    blended(b, [x + 2.0, 0.0, 14.0], size, WallFoot::Stop, settings)
}

fn blended(
    b: &Brep,
    edge: [f64; 3],
    (d, rolled): (f64, bool),
    wall_foot: WallFoot,
    settings: Settings,
) -> Result<Brep, InsertError> {
    let (size, section) = if rolled {
        (Size::Radius(mm(d)), Section::Circle)
    } else {
        (Size::Chamfer(Chamfer::Equal(mm(d))), Section::Chord)
    };
    let ask = BlendAsk {
        edges: vec![edge_at(b, edge)],
        size,
        section,
    };
    let opts = BlendOptions {
        wall_foot,
        ..BlendOptions::default()
    };
    let (doc, mut scratch, stop) = (Document::default(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend_with(b, &[ask], &opts, &mut cx).map(|x| x.done.body)
}

/// Both modes, nets read as the surfaces they are proved to be, and as nets alone.
fn modes() -> [Settings; 3] {
    let of = |p| Settings::new().with_proofs(p);
    [
        of(Proofs::Sample),
        of(Proofs::Prove),
        of(Proofs::Sample).with_geometry_promotion_disabled(true),
    ]
}

/// Each blend of `sizes` (size, whether a round) of the boss `made(x)` builds and leaves under it
/// what `within(t, y)` holds, its section `t` below the foot cut at `y`, to `tol`.
fn leaves(
    what: &str,
    made: impl Fn(f64) -> Brep,
    sizes: &[(f64, bool)],
    tol: f64,
    within: impl Fn(f64, f64) -> f64 + Copy,
) {
    for x in [0.0, 2000.0] {
        let b = union(&base(x), &made(x));
        for &(d, rolled) in sizes {
            let whole = if rolled {
                40.0 * d * d * (1.0 - PI / 4.0)
            } else {
                20.0 * d * d
            };
            let want = kept_below(rolled, d, within);
            assert!(want > 1e-3, "{what} {d}: nothing to keep");
            for (k, settings) in modes().into_iter().enumerate() {
                let name = format!("{what} at {x}, {d}, round {rolled}, mode {k}");
                let got = stopped(&b, x, (d, rolled), settings)
                    .unwrap_or_else(|e| panic!("{name}: {e:?}"));
                sound(&name, &got);
                let left = whole - (vol(&b) - vol(&got));
                assert!((left - want).abs() < tol, "{name}: {left} against {want}");
            }
        }
    }
}

/// Each blend of `sizes` is refused by the boss's sides, never cut under it.
fn refused(what: &str, made: impl Fn(f64) -> Brep, sizes: &[(f64, bool)]) {
    for x in [0.0, 2000.0] {
        let b = union(&base(x), &made(x));
        for &(d, rolled) in sizes {
            for settings in modes() {
                match stopped(&b, x, (d, rolled), settings) {
                    Err(InsertError::Kept {
                        cause:
                            KeepError::SidesDoNotClose { sides, .. }
                            | KeepError::SidesNotTold { sides, .. },
                        ..
                    }) => assert!(!sides.is_empty()),
                    other => panic!("{what} at {x}, {d}: {:?}", other.map(|b| vol(&b))),
                }
            }
        }
    }
}

/// The area over `xs` of what lies in `y` from `0` to `to` and in `span(x)`.
fn strips(xs: [f64; 2], to: f64, span: impl Fn(f64) -> [f64; 2]) -> f64 {
    let n = 400;
    let (c, h) = (0.5 * (xs[0] + xs[1]), 0.5 * (xs[1] - xs[0]));
    let w = PI / f64::from(n);
    (0..n)
        .map(|i| {
            let s = w * (f64::from(i) + 0.5);
            let [a, b] = span(c - h * scx_num::fmath::cos(s));
            (b.min(to) - a.max(0.0)).max(0.0) * h * scx_num::fmath::sin(s) * w
        })
        .sum()
}

/// A solid turned about the upright axis over (20, 6), its drawing's height 0 at `h` over the top and
/// its heights running down.
fn turned(x: f64, h: f64, outline: Vec<Segment>) -> Brep {
    let f = frame([x + 20.0, 6.0, 14.0 + h], [0.0, 1.0, 0.0], [1.0, 0.0, 0.0]);
    above(&revolve_in(&f, outline), x, 20.0)
}

fn ball(x: f64, h: f64) -> Brep {
    let half = arc([0.0, 0.0], 4.0, -PI / 2.0, PI);
    turned(x, h, vec![half, line([0.0, 4.0], [0.0, -4.0])])
}

/// A disc rounded by a ring torus, its tube r 2.5 at 3 from the axis, or with a groove of it, its
/// tube at 5.
fn ring(x: f64, h: f64, groove: bool) -> Brep {
    let (big, sweep) = if groove { (5.0, -PI) } else { (3.0, PI) };
    turned(
        x,
        h,
        vec![
            line([0.0, -2.5], [big, -2.5]),
            arc([big, 0.0], 2.5, -PI / 2.0, sweep),
            line([big, 2.5], [0.0, 2.5]),
            line([0.0, 2.5], [0.0, -2.5]),
        ],
    )
}

/// A ball's side goes on to its lowest point, above the foot's plane or below it, and a ring torus's
/// to where its tube turns up.
#[test]
fn a_ball_s_and_a_ring_s_sides_go_on_below_the_foot() {
    for (h, sizes) in [
        (2.0, &[(5.0, false), (5.0, true), (10.0, true)][..]),
        (-2.0, &[(5.0, true), (10.0, false)]),
    ] {
        let disc = move |t: f64, y: f64| {
            let r2 = (16.0 - (h + t) * (h + t)).max(1e-18);
            ellipse_within(6.0, [r2.sqrt(); 2], y)
        };
        leaves("ball", |x| ball(x, h), sizes, 1e-5, disc);
    }
    let disc = |t: f64, y: f64| {
        let r2 = (6.25 - (t - 1.5) * (t - 1.5)).max(0.0);
        ellipse_within(6.0, [3.0 + r2.sqrt(); 2], y)
    };
    let sizes = [(4.0, false), (8.0, true)];
    leaves("ring", |x| ring(x, -1.5, false), &sizes, 1e-5, disc);
    let waist = |t: f64, y: f64| {
        let r2 = (6.25 - (t - 1.5) * (t - 1.5)).max(0.0);
        ellipse_within(6.0, [5.0 - r2.sqrt(); 2], y)
    };
    let sizes = [(5.0, false), (5.0, true)];
    leaves("groove", |x| ring(x, -1.5, true), &sizes, 1e-5, waist);
}

/// A side whose surface ends above the blend is no side to stop on there: a ball whose lowest point,
/// and a ring whose lowest circle, the chamfer reaches.
#[test]
fn a_side_that_ends_before_the_blend_is_refused() {
    refused("ball", |x| ball(x, 2.0), &[(8.0, false)]);
    refused("ring", |x| ring(x, 1.5, false), &[(4.0, false)]);
}

/// The cylinder r 5 whose axis leans `s` in `y` for each 1 up, over `y` `at` at the foot.
fn leaning(x: f64, at: f64, s: f64) -> Brep {
    let l = (1.0 + s * s).sqrt();
    cylinder(
        [x + 20.0, at - 4.0 * s, 10.0],
        [0.0, s / l, 1.0 / l],
        5.0,
        16.0 * l,
    )
}

/// How far the section of [`leaning`] runs in `y` from its middle, `u` along the edge from it.
fn half_width(u: f64) -> f64 {
    ((25.0 - u * u).max(0.0) * 1.25).sqrt()
}

/// A lens of two cylinders that lean apart by 1 in 2 each, its foot two arcs of ellipses each of
/// which runs past the edge if drawn whole. It closes 4.18 below its foot, clear of the blend. Before,
/// nothing was left under it.
#[test]
fn a_lens_of_two_leaning_cylinders_keeps_what_lies_under_it() {
    let made = |x| {
        above(
            &common(&leaning(x, 7.5, -0.5), &leaning(x, 0.5, 0.5)),
            x,
            4.0,
        )
    };
    let within = |t: f64, y: f64| {
        strips([-5.0, 5.0], y, |u| {
            [7.5 + 0.5 * t - half_width(u), 0.5 - 0.5 * t + half_width(u)]
        })
    };
    let sizes = [(5.0, false), (6.0, false), (5.0, true), (6.0, true)];
    leaves("lens", made, &sizes, 1e-4, within);
}

/// A leaning cylinder with a flat upright back closes 7.18 below its foot, clear of the blend.
#[test]
fn a_half_round_boss_that_closes_clear_of_the_blend_keeps_what_lies_under_it() {
    let back = |x| block([x, -20.0, 14.0], [40.0, 25.5, 4.0]);
    let made = |x| common(&leaning(x, 7.5, -0.5), &back(x));
    let within = |t: f64, y: f64| strips([-5.0, 5.0], y, |u| [7.5 + 0.5 * t - half_width(u), 5.5]);
    leaves(
        "half round",
        made,
        &[(5.0, false), (7.0, false), (9.0, true)],
        1e-4,
        within,
    );
}

/// A lug whose front is a spline wall, swept straight along an axis leaning `lean` back for each 1 up.
fn wavy(x: f64, lean: f64) -> Brep {
    let l = (1.0 + lean * lean).sqrt();
    let f = frame(
        [x + 20.0, 5.5 - 6.0 * lean, 8.0],
        [0.0, lean / l, 1.0 / l],
        [1.0, 0.0, 0.0],
    );
    let outline = vec![
        Segment::cubic(p2(-4.0, -2.0), p2(-2.0, -5.0), p2(2.0, 0.0), p2(4.0, -2.0)),
        line([4.0, -2.0], [4.0, 2.5]),
        line([4.0, 2.5], [-4.0, 2.5]),
        line([-4.0, 2.5], [-4.0, -2.0]),
    ];
    above(&extrude_in(&f, outline, vec![], 0.0, 20.0), x, 4.0)
}

/// Before, the whole strip under the lug's width stayed: 100 under a chamfer of 5, where 21.55 lie
/// inside the lug.
#[test]
fn a_leaning_spline_wall_goes_on_below_the_foot() {
    for lean in [0.3, -0.3_f64] {
        let l = (1.0 + lean * lean).sqrt();
        let within = move |t: f64, y: f64| {
            let n = 2000;
            let mid = 5.5 - lean * t;
            (0..n)
                .map(|i| {
                    let u = (f64::from(i) + 0.5) / f64::from(n);
                    let w = 1.0 - u;
                    let dx = 6.0 * w * w + 24.0 * u * w + 6.0 * u * u;
                    let v = -2.0 * w * w * w - 15.0 * u * w * w - 2.0 * u * u * u;
                    (y.min(mid + 2.5 * l) - (mid + v * l).max(0.0)).max(0.0) * dx / f64::from(n)
                })
                .sum()
        };
        let sizes = [(5.0, false), (5.0, true), (9.0, false), (9.0, true)];
        leaves("wavy", |x| wavy(x, lean), &sizes, 2e-4, within);
    }
}

/// A lug 10 along the edge, `y` 7 at its back, its front the cubic of heights `z0` to 18 with the
/// controls `c` for `y`, evenly spaced, so `y` is a cubic of the height.
fn bowed(x: f64, z0: f64, c: [f64; 4]) -> Brep {
    let f = frame([x, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    let up = (18.0 - z0) / 3.0;
    let outline = vec![
        Segment::cubic(
            p2(c[0], z0),
            p2(c[1], z0 + up),
            p2(c[2], z0 + 2.0 * up),
            p2(c[3], 18.0),
        ),
        line([c[3], 18.0], [7.0, 18.0]),
        line([7.0, 18.0], [7.0, z0]),
        line([7.0, z0], [c[0], z0]),
    ];
    above(&extrude_in(&f, outline, vec![], 15.0, 25.0), x, 4.0)
}

/// A front that bows on the way up and is no plane, cylinder, cone, ball or torus. Where its net ends
/// at the foot it goes on along its end tangent; where the net was cut in its middle, by the block's
/// top, it goes on on the net first, and along the end tangent only past its end 6 down.
#[test]
fn a_bowed_wall_goes_on_its_own_net_and_then_along_its_end_tangent() {
    let sizes = [(5.0, false), (5.0, true), (9.0, false), (9.0, true)];
    let slab = |y: f64, front: f64| 10.0 * (y.min(7.0) - front.max(0.0)).max(0.0);

    let c = [3.0, 3.5, 3.2, 2.5];
    let made = |x| bowed(x, 14.0, c);
    let end = |t: f64, y: f64| slab(y, 3.0 - 0.375 * t);
    leaves("bowed from the foot", made, &sizes, 1e-6, end);

    let c = [1.0, 2.0, 4.0, 3.0];
    let made = |x| bowed(x, 8.0, c);
    let front = move |t: f64| {
        let u = (6.0 - t) / 10.0;
        let w = 1.0 - u;
        if u < 0.0 {
            1.0 + 3.0 * u
        } else {
            w * w * w + 6.0 * u * w * w + 12.0 * u * u * w + 3.0 * u * u * u
        }
    };
    leaves("bowed and cut", made, &sizes, 1e-6, |t, y| {
        slab(y, front(t))
    });
}

/// A boss whose closed spline outline about (20, 5) is `1 + 4 g` as large 4 up as at its foot, ruled
/// between the two, drawn from one end of its long axis or, `moved`, from inside one of its curves.
fn fan(x: f64, g: f64, moved: bool) -> Brep {
    let at = |z: f64| frame([x, 0.0, z], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let ring = |k: f64| {
        let q = |p: [f64; 2]| p2(20.0 + k * p[0], 5.0 + k * p[1]);
        let mut parts: Vec<[[f64; 2]; 4]> = OUTLINE.to_vec();
        if moved {
            let [first, rest] = split(OUTLINE[0], 0.3);
            parts = vec![rest, OUTLINE[1], first];
        }
        parts
            .into_iter()
            .map(|c| Segment::cubic(q(c[0]), q(c[1]), q(c[2]), q(c[3])))
            .collect::<Vec<_>>()
    };
    let sections = [
        LoftSection::new(at(14.0), ring(1.0)),
        LoftSection::new(at(18.0), ring(1.0 + 4.0 * g)),
    ];
    with_cx(|cx| {
        loft(&sections, &Loft::new(LoftRules::as_saved()), cx)
            .unwrap()
            .body
    })
}

const OUTLINE: [[[f64; 2]; 4]; 2] = [
    [[3.0, 0.0], [3.0, 2.5], [-3.0, 3.5], [-3.0, 0.0]],
    [[-3.0, 0.0], [-3.0, -3.0], [3.0, -2.0], [3.0, 0.0]],
];

/// The Bezier cubic `c` cut at `t`.
fn split(c: [[f64; 2]; 4], t: f64) -> [[[f64; 2]; 4]; 2] {
    let mix = |a: [f64; 2], b: [f64; 2]| [0, 1].map(|i| a[i] + t * (b[i] - a[i]));
    let (a, b, d) = (mix(c[0], c[1]), mix(c[1], c[2]), mix(c[2], c[3]));
    let (e, f) = (mix(a, b), mix(b, d));
    let m = mix(e, f);
    [[c[0], a, e, m], [m, f, d, c[3]]]
}

/// The area of the outline of [`fan`], `k` times as large, below `y`.
fn outline_below(k: f64, y: f64) -> f64 {
    let bez = |c: &[[f64; 2]; 4], i: usize, u: f64| {
        let w = 1.0 - u;
        c[0][i] * w * w * w
            + 3.0 * c[1][i] * u * w * w
            + 3.0 * c[2][i] * u * u * w
            + c[3][i] * u * u * u
    };
    let (n, top) = (2000, (y - 5.0) / k);
    let mut area = 0.0;
    for c in &OUTLINE {
        for i in 0..n {
            let (u, v) = (f64::from(i) / f64::from(n), f64::from(i + 1) / f64::from(n));
            let (y0, y1) = (bez(c, 1, u).min(top), bez(c, 1, v).min(top));
            area -= 0.5 * (y0 + y1) * (bez(c, 0, v) - bez(c, 0, u));
        }
    }
    area * k * k
}

/// The end tangents of a boss that narrows to its foot run together. Those that meet 6.67 down, past
/// the 5.6 a round of 5 is carried, carry it, wherever the outline starts (row `PF7357`: a start inside
/// one of its curves makes three walls, two of them on one surface); those that meet 3.33 down, above
/// the blend, are refused.
#[test]
fn end_tangents_that_run_together_carry_a_boss_until_they_meet() {
    let within = |t: f64, y: f64| outline_below(1.0 - 0.15 * t, y);
    // A chamfer of 5 runs through the outline's joints (row `PF7358`).
    let sizes = [(4.0, false), (5.0, false), (5.0, true)];
    for moved in [false, true] {
        leaves("fan", |x| fan(x, 0.15, moved), &sizes, 1e-5, within);
    }
    refused(
        "fan that meets",
        |x| fan(x, 0.3, false),
        &[(5.0, false), (6.0, true)],
    );
}

/// The same outline drawn straight up stands on its own column, wherever the drawing cut it. A
/// chamfer of 5 runs through its joints at the foot, (17, 5) and (23, 5), and dips between them on
/// the wall's carried part (row `PF7358`).
#[test]
fn an_upright_spline_boss_keeps_what_lies_under_it() {
    let sizes = [(4.0, false), (5.0, false), (5.0, true), (9.0, true)];
    for moved in [false, true] {
        leaves(
            "upright fan",
            |x| fan(x, 0.0, moved),
            &sizes,
            1e-5,
            |_, y| outline_below(1.0, y),
        );
    }
}

/// A round boss of radius 3 about (20, 5) whose section, drawn as four conic arcs, shrinks on the way
/// down to a point `apex` below its foot.
fn shrinking(x: f64, apex: f64) -> Brep {
    let at = |z: f64| frame([x, 0.0, z], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let ring = |r: f64| {
        let q = |a: f64, b: f64| p2(20.0 + r * a, 5.0 + r * b);
        let half = 0.5_f64.sqrt();
        [[1.0, 0.0], [0.0, 1.0], [-1.0, 0.0], [0.0, -1.0]]
            .map(|[a, b]| Segment::rational(q(a, b), q(a - b, a + b), q(-b, a), half).unwrap())
            .to_vec()
    };
    let sections = [
        LoftSection::new(at(14.0), ring(3.0)),
        LoftSection::new(at(18.0), ring(3.0 * (1.0 + 4.0 / apex))),
    ];
    with_cx(|cx| {
        loft(&sections, &Loft::new(LoftRules::as_saved()), cx)
            .unwrap()
            .body
    })
}

/// Its sides close at the apex. 5.7 down, a hair under the 5.625 a blend of 5 carries them, where the
/// section is 0.04 in radius, they are kept, as nets too. 4 down, in the part and clear of the
/// blend, they are kept where the cone they are is read, and refused by name as nets. 2 down, over
/// the blend, they are refused.
#[test]
fn a_shrinking_round_section_is_carried_almost_to_its_apex() {
    let under = |apex: f64| {
        move |t: f64, y: f64| {
            let r = 3.0 * (1.0 - t / apex);
            if r > 0.0 {
                ellipse_within(5.0, [r, r], y)
            } else {
                0.0
            }
        }
    };
    for apex in [5.7, 6.5] {
        let sizes = [(4.0, false), (5.0, true)];
        leaves(
            "shrinking",
            |x| shrinking(x, apex),
            &sizes,
            1e-5,
            under(apex),
        );
    }
    let b = union(&base(0.0), &shrinking(0.0, 4.0));
    let want = kept_below(true, 5.0, under(4.0));
    for (k, settings) in modes().into_iter().enumerate() {
        match stopped(&b, 0.0, (5.0, true), settings) {
            Ok(got) => {
                sound("closed in the part", &got);
                let left = 1000.0 * (1.0 - PI / 4.0) - (vol(&b) - vol(&got));
                assert!(
                    (left - want).abs() < 1e-5,
                    "mode {k}: {left} against {want}"
                );
            }
            Err(InsertError::Kept {
                cause: KeepError::SidesDoNotClose { .. } | KeepError::SidesNotTold { .. },
                ..
            }) if k == 2 => {}
            Err(e) => panic!("mode {k}: {e:?}"),
        }
    }
    refused(
        "shrinking to a point over the blend",
        |x| shrinking(x, 2.0),
        &[(8.5, false)],
    );
}

/// What the Boolean does not join yet: the same boss with its joints on the chamfer's own line. Each is
/// refused by name or built right.
#[test]
fn a_boss_the_boolean_does_not_join_is_never_cut_under() {
    for (g, moved, size) in [
        (0.15, false, (5.0, false)),
        (0.15, true, (5.0, false)),
        (0.0, false, (5.0, false)),
        (0.0, true, (5.0, false)),
    ] {
        let b = union(&base(0.0), &fan(0.0, g, moved));
        let want = kept_below(size.1, size.0, |t, y| outline_below(1.0 - g * t, y));
        let whole = if size.1 {
            40.0 * size.0 * size.0 * (1.0 - PI / 4.0)
        } else {
            20.0 * size.0 * size.0
        };
        for settings in modes() {
            match stopped(&b, 0.0, size, settings) {
                Err(InsertError::Kept {
                    cause: KeepError::Boolean(_),
                    ..
                }) => {}
                Ok(got) => {
                    sound("joined", &got);
                    let left = whole - (vol(&b) - vol(&got));
                    assert!((left - want).abs() < 1e-5, "{left} against {want}");
                }
                Err(e) => panic!("{g} {moved} {size:?}: {e:?}"),
            }
        }
    }
}

/// A turned spline kept as its definition ends where it was drawn. Its side goes on below the foot
/// along its end tangent, 0.4 in for each 1.4 down (row `PF12664`; refused by name before).
#[test]
fn a_turned_spline_side_goes_on_along_its_end_tangent() {
    let made = |x| {
        turned(
            x,
            0.0,
            vec![
                line([0.0, 0.0], [3.0, 0.0]),
                Segment::cubic(p2(3.0, 0.0), p2(3.4, -1.4), p2(2.6, -2.7), p2(2.0, -4.0)),
                line([2.0, -4.0], [0.0, -4.0]),
                line([0.0, -4.0], [0.0, 0.0]),
            ],
        )
    };
    let procedural = made(0.0)
        .faces()
        .any(|f| matches!(f.surface(), Surface::Procedural(_)));
    assert!(procedural, "no turned spline in this case");
    let disc = |t: f64, y: f64| ellipse_within(6.0, [3.0 - t * 0.4 / 1.4; 2], y);
    leaves("vase", made, &[(5.0, false), (5.0, true)], 1e-5, disc);
}

/// A post 40 high between two walls 1 in 100 to each side of its middle, each leaning 2e-7 out for
/// each 1 up: 8e-6 over the post, under the zone, so each passes for upright. Their common edge leans
/// a hundred times as far, 8e-4 over the post. The tip at the top stays, and below the foot the post
/// ends where the walls meet.
#[test]
fn a_thin_tip_between_two_nearly_upright_walls_is_not_cut_off() {
    let tilt = 2e-7;
    // the wall y = 3 -+ (0.01 u + tilt h), u from x 20, h from the foot: the prism of its material side
    let side = |x: f64, s: f64| {
        let (along, up) = ([1.0, 0.01 * s, 0.0], [0.0, tilt * s, 1.0]);
        let out = [
            along[1] * up[2] - along[2] * up[1],
            along[2] * up[0] - along[0] * up[2],
            along[0] * up[1] - along[1] * up[0],
        ];
        let f = frame([x + 20.0, 3.0, 14.0], out, along);
        let sheet = polygon(&[[-30.0, -30.0], [30.0, -30.0], [30.0, 60.0], [-30.0, 60.0]]);
        let (lo, hi) = if s > 0.0 { (-9.0, 0.0) } else { (0.0, 9.0) };
        let near = extrude_in(&f, sheet.clone(), vec![], lo, hi);
        // the side that holds the line behind the tip
        if classify(&near, [x + 28.0, 3.0, 20.0]) == Where::Inside {
            near
        } else {
            extrude_in(&f, sheet, vec![], -hi, -lo)
        }
    };
    for x in [0.0, 2000.0] {
        let wedge = common(
            &common(&side(x, 1.0), &side(x, -1.0)),
            &block([x + 5.0, 0.0, 14.0], [25.0, 10.0, 40.0]),
        );
        let b = union(&base(x), &wedge);
        let tip = |b: &Brep, z: f64| {
            b.vertices()
                .map(scx_brep::Vertex::point)
                .filter(|p| (p.z - z).abs() < 1e-6 && (p.y - 3.0).abs() < 1e-4)
                .map(|p| p.x - x - 20.0)
                .reduce(f64::min)
        };
        let was = tip(&b, 54.0).expect("a tip at the top");
        assert!((was + 8e-4).abs() < 1e-6, "{was}");
        for settings in modes() {
            let got = stopped(&b, x, (6.0, false), settings).unwrap();
            sound("thin tip", &got);
            assert_eq!(tip(&got, 54.0), Some(was));
            // the chamfer's plane is 3 below the top where the walls' middle is
            let low = tip(&got, 11.0).expect("a tip on the chamfer");
            assert!((low - 6e-5).abs() < 2e-6, "{low}");
        }
    }
}

/// A boss 100 tall whose lean is under the resolution over its foot and over it at its top stands as
/// the upright one does where the blend cuts under it, and in a concave round's fill.
#[test]
fn a_tall_boss_that_leans_by_a_hair_stands_as_the_upright_one() {
    let hair = Document::default().resolution().zone().mm() / 20.0;
    let lug = |y: f64, lean: f64| {
        let l = (1.0 + lean * lean).sqrt();
        let f = frame([20.0, y, 14.0], [0.0, lean / l, 1.0 / l], [1.0, 0.0, 0.0]);
        let square = polygon(&[[-2.0, -2.0], [2.0, -2.0], [2.0, 2.0], [-2.0, 2.0]]);
        above(&extrude_in(&f, square, vec![], -1.0, 101.0), 0.0, 100.0)
    };
    let step = union(&base(0.0), &block([0.0, 20.0, 14.0], [40.0, 10.0, 16.0]));
    for (on, y, edge, size) in [
        (base(0.0), 3.0, [2.0, 0.0, 14.0], (6.0, false)),
        (base(0.0), 3.0, [2.0, 0.0, 14.0], (6.0, true)),
        (step, 16.0, [2.0, 20.0, 14.0], (8.0, true)),
    ] {
        for settings in modes() {
            let [upright, leaning] = [0.0, hair].map(|lean| {
                let b = union(&on, &lug(y, lean));
                let got = blended(&b, edge, size, WallFoot::CutUnder, settings).unwrap();
                sound("tall", &got);
                vol(&got)
            });
            assert!((upright - leaning).abs() < 1e-4, "{upright} {leaning}");
        }
    }
}

/// A blind bore in the blend's band beside a leaning spline boss: the boss is carried down as it is
/// alone, the bore stays, and neither takes from the other.
#[test]
fn a_spline_boss_beside_a_bore_keeps_what_lies_under_it() {
    let bore = |x: f64| cylinder([x + 32.0, 3.0, 6.0], [0.0, 0.0, 1.0], 1.5, 10.0);
    let within = |t: f64, y: f64| outline_below(1.0 - 0.05 * t, y);
    for x in [0.0, 2000.0] {
        let plain = union(&base(x), &fan(x, 0.05, true));
        let bored = cut(&plain, &bore(x));
        for settings in modes() {
            let got = stopped(&bored, x, (4.0, false), settings).unwrap();
            sound("boss and bore", &got);
            // the bore's own column is gone from under the chamfer too
            let hole = kept_below(false, 4.0, |_, y| ellipse_within(3.0, [1.5; 2], y));
            let lost = vol(&bored) - vol(&got);
            let want = 320.0 - kept_below(false, 4.0, within) - hole;
            assert!((lost - want).abs() < 1e-5, "{lost} against {want}");
        }
    }
}

/// A bore down the boss that ends on the block's top stays open, and what lies under its floor stays.
#[test]
fn a_leaning_spline_boss_with_a_bore_to_its_foot_keeps_the_bore() {
    let within = |t: f64, y: f64| outline_below(1.0 - 0.05 * t, y);
    let want = 320.0 - kept_below(false, 4.0, within);
    let bore = cylinder([20.0, 5.0, 14.0], [0.0, 0.0, 1.0], 1.0, 10.0);
    for moved in [false, true] {
        let b = union(&base(0.0), &cut(&fan(0.0, 0.05, moved), &bore));
        for settings in modes() {
            let got = stopped(&b, 0.0, (4.0, false), settings).unwrap();
            sound("bored boss", &got);
            let lost = vol(&b) - vol(&got);
            assert!((lost - want).abs() < 1e-5, "{lost} against {want}");
        }
    }
}

/// Whether two surfaces are one, a cylinder's seam wherever it was put.
fn same_place(a: &Surface, b: &Surface) -> bool {
    match (a, b) {
        (Surface::Cylinder(a), Surface::Cylinder(b)) => {
            let (f, g) = (a.frame(), b.frame());
            a.radius() == b.radius() && f.origin() == g.origin() && f.z() == g.z()
        }
        _ => a == b,
    }
}

/// Each face of the result named after one of the part's lies on that face's surface, the part's own
/// faces and the bore are still there, and the chamfer is named after its edge: what a boss is put
/// back with has ids of its own, and none is taken for the part's.
#[test]
fn a_boss_put_back_takes_no_name_that_is_not_its_own() {
    let bore = cylinder([32.0, 3.0, 6.0], [0.0, 0.0, 1.0], 1.5, 10.0);
    for moved in [false, true] {
        let plain = union(&base(0.0), &fan(0.0, 0.05, moved));
        for b in [cut(&plain, &bore), plain] {
            let edge = edge_at(&b, [2.0, 0.0, 14.0]);
            let ask = BlendAsk {
                edges: vec![edge],
                size: Size::Chamfer(Chamfer::Equal(mm(4.0))),
                section: Section::Chord,
            };
            let opts = BlendOptions {
                wall_foot: WallFoot::Stop,
                ..BlendOptions::default()
            };
            let done = with_cx(|cx| blend_with(&b, &[ask], &opts, cx).unwrap().done);
            let names = &done.changes.faces;
            let mut blends = 0;
            for f in done.body.faces() {
                let from: Vec<Origin> = match names.origins(f.id()) {
                    Some(os) => os.as_slice().to_vec(),
                    None => vec![Origin::Face(f.id())],
                };
                for o in from {
                    match o {
                        Origin::Face(x) => {
                            let was = b.face(x).unwrap();
                            assert!(same_place(was.surface(), f.surface()), "{x:?}");
                        }
                        Origin::Edge(e) => {
                            assert_eq!(e, edge);
                            blends += 1;
                        }
                        _ => {}
                    }
                }
            }
            assert_eq!(blends, 1);
            let flat_or_bore = |f: &scx_brep::Face<'_>| match f.surface() {
                Surface::Cylinder(_) => true,
                Surface::Plane(_) => f.bounding_box().unwrap().max().z < 17.0,
                _ => false,
            };
            for f in b.faces().filter(flat_or_bore) {
                assert!(!names.kept(f.id()).is_empty(), "{:?}", f.id());
            }
        }
    }
}
