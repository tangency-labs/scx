// Written for solidcorex. Apache-2.0.
//! Issue #649: a disc with an eccentric bore, both its upper rims blended together with rims below, or
//! with the rim of a second hole.
//!
//! The wall between the two is 0.1 thick at its thinnest, so the cuts of the upper rims cross there
//! and leave flat between them at the wide end. The rims below are clear of them. At the depth `z`
//! each cut takes a band along its rim, so what is left of a section is a disc less its lenses with
//! the holes, all by the bands' widths: closed form, and one integral over the depth.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use std::f64::consts::PI;

use scx_blend::{BlendAsk, Chamfer, InsertError, Size};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Finding, Scope};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;

use crate::sc::{cut, mm, sound, vol, with_cx};

const BOTH: [Proofs; 2] = [Proofs::Sample, Proofs::Prove];

/// The seams of the disc and of the bore, in degrees.
const SEAMS: [(f64, f64); 7] = [
    (180.0, 180.0),
    (180.0, 0.0),
    (0.0, 180.0),
    (0.0, 0.0),
    (37.0, 37.0),
    (90.0, 90.0),
    (0.0, 90.0),
];

/// How far the bore's axis is from the disc's.
const OFF: f64 = 9.9;

/// The disc's rim above, the bore's above, the disc's below and the bore's below.
type Rims<T> = [T; 4];

/// A post of the radius `r` about `(x, 0)` in `place`, its seam at `seam` degrees.
fn post(place: &Frame, [x, r]: [f64; 2], [low, high]: [f64; 2], seam: f64) -> Brep {
    let (s, c) = fmath::sin_cos(seam.to_radians());
    let (ex, ey, z) = (*place.x(), *place.y(), *place.z());
    let at = place.origin() + ex * x + z * low;
    let f = Frame::new(at, z, ex * c + ey * s).unwrap();
    with_cx(|cx| {
        scx_make::cylinder(&f, mm(r), mm(high - low), cx)
            .unwrap()
            .body
    })
}

fn bored(place: &Frame, high: f64, (outer, inner): (f64, f64)) -> Brep {
    cut(
        &post(place, [0.0, 15.0], [0.0, high], outer),
        &post(place, [OFF, 5.0], [-1.0, high + 1.0], inner),
    )
}

/// The rim of the radius `r` at the height `at`.
fn rim(b: &Brep, place: &Frame, r: f64, at: f64) -> EdgeId {
    let z = Vec3::from(place.z());
    let mut found = b.edges().filter(|e| {
        matches!(e.shape(), EdgeShape::Curve { curve: scx_curve::Curve::Circle(c), .. }
            if (c.radius().mm() - r).abs() < 1e-9
                && ((c.frame().origin() - place.origin()).dot(z) - at).abs() < 1e-9)
    });
    let e = found.next().unwrap();
    assert!(found.next().is_none());
    e.id()
}

fn rims(b: &Brep, place: &Frame, high: f64) -> Rims<EdgeId> {
    [(15.0, high), (5.0, high), (15.0, 0.0), (5.0, 0.0)].map(|(r, at)| rim(b, place, r, at))
}

fn ask(edges: Vec<EdgeId>, size: f64, round: bool) -> BlendAsk {
    let (size, section) = if round {
        (Size::Radius(mm(size)), Section::Circle)
    } else {
        (Size::Chamfer(Chamfer::Equal(mm(size))), Section::Chord)
    };
    BlendAsk {
        edges,
        size,
        section,
    }
}

fn with_mode<T>(proofs: Proofs, run: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    run(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn blended(proofs: Proofs, b: &Brep, asks: &[BlendAsk]) -> Result<Brep, InsertError> {
    with_mode(proofs, |cx| scx_blend::blend(b, asks, cx)).map(|b| b.done.body)
}

/// Of a disc of the radius `r`, the part past a line `d` from its centre.
fn past(r: f64, d: f64) -> f64 {
    // (where two circles touch, the line does too, to the last digits)
    let d = d.clamp(-r, r);
    r * r * fmath::acos(d / r) - d * (r * r - d * d).sqrt()
}

/// What two circles of the radii `a` and `b` have in common, their centres `d` apart.
fn lens(a: f64, b: f64, d: f64) -> f64 {
    if d >= a + b {
        return 0.0;
    }
    if d <= (a - b).abs() {
        return PI * a.min(b) * a.min(b);
    }
    let x = (d * d + a * a - b * b) / (2.0 * d);
    past(a, x) + past(b, d - x)
}

/// What is left of a section of the disc, `outer` in, less the bore, `inner` out.
fn left([outer, inner]: [f64; 2]) -> f64 {
    let (a, b) = (15.0 - outer, 5.0 + inner);
    PI * a * a - lens(a, b, OFF)
}

/// How wide the cut of the size `s` is `z` under its rim's end.
fn wide(s: f64, z: f64, round: bool) -> f64 {
    if z >= s {
        0.0
    } else if round {
        // `s - sqrt(s^2 - (s - z)^2)`, without the difference of near numbers
        (s - z) * (s - z) / (s + (z * (2.0 * s - z)).sqrt())
    } else {
        s - z
    }
}

/// The volume left by cuts of `sizes`: on a wall whose cuts above and below overlap the wider one counts,
/// and they are of one size.
fn volume(high: f64, sizes: Rims<f64>, round: bool) -> f64 {
    let [a, b, c, d] = sizes;
    let section = |z: f64| {
        let of = |[up, down]: [f64; 2]| wide(up, z, round).max(wide(down, high - z, round));
        left([of([a, c]), of([b, d])])
    };
    over_depth(high, &[a, b, high - c, high - d, 0.5 * high], section)
}

/// `section` over the depth, by Simpson's rule between the depths `ends`.
fn over_depth(high: f64, ends: &[f64], section: impl Fn(f64) -> f64) -> f64 {
    let ends = ends.iter().copied();
    let mut knots: Vec<f64> = ends.filter(|z| *z > 0.0 && *z < high).collect();
    knots.extend([0.0, high]);
    knots.sort_by(f64::total_cmp);
    let n = 2000_u32;
    let panel = |low: f64, up: f64| -> f64 {
        let term = |i: u32| {
            // slow at both ends, where a round is square to the end face
            let (s, c) = fmath::sin_cos(PI * f64::from(i) / f64::from(n));
            let z = low + 0.5 * (up - low) * (1.0 - c);
            let k = match i {
                0 => 1.0,
                i if i == n => 1.0,
                i if i % 2 == 1 => 4.0,
                _ => 2.0,
            };
            k * s * section(z)
        };
        (0..=n).map(term).sum::<f64>() * 0.5 * (up - low) * PI / (3.0 * f64::from(n))
    };
    knots.windows(2).map(|w| panel(w[0], w[1])).sum()
}

fn check(case: &str, out: Result<Brep, InsertError>, want: f64) {
    let out = out.unwrap_or_else(|e| panic!("{case}: {e:?}"));
    sound(case, &out);
    let got = vol(&out);
    assert!((got - want).abs() < 1e-5, "{case}: {got} {want}");
}

/// The rims picked below, and the volumes worked out in another program to twelve digits, with rounds
/// and with chamfers of 0.5.
const BELOW: [([f64; 2], f64, f64); 3] = [
    ([0.5, 0.0], 3_130.120_364_306, 3_115.250_645_883),
    ([0.0, 0.5], 3_133.418_232_552, 3_122.853_571_506),
    ([0.5, 0.5], 3_128.581_518_865, 3_111.795_836_789),
];

fn with_rims_below(round: bool) {
    let place = Frame::WORLD;
    for ([c, d], rounds, chamfers) in BELOW {
        let sizes = [0.5, 0.5, c, d];
        let want = volume(5.0, sizes, round);
        let told = if round { rounds } else { chamfers };
        assert!((want - told).abs() < 1e-7, "{sizes:?}: {want} {told}");
        for seams in SEAMS {
            let b = bored(&place, 5.0, seams);
            let all = rims(&b, &place, 5.0);
            let picked = |s: &Rims<f64>| {
                let on = all.iter().zip(s).filter(|(_, s)| **s > 0.0);
                on.map(|(e, _)| *e).collect::<Vec<_>>()
            };
            for proofs in BOTH {
                let case = format!("{sizes:?}, round {round}, seams {seams:?}, {proofs:?}");
                let asks = [ask(picked(&sizes), 0.5, round)];
                check(&case, blended(proofs, &b, &asks), want);
            }
        }
    }
}

/// #649. The two upper rims with the disc's below, with the bore's and with both.
#[test]
fn the_rounds_of_the_two_upper_rims_with_rims_below() {
    with_rims_below(true);
}

/// The same with equal chamfers.
#[test]
fn the_chamfers_of_the_two_upper_rims_with_rims_below() {
    with_rims_below(false);
}

/// Each rim in an ask of its own, first the ones whose rail starts off the flat and last: at these seams
/// one of the two above, and one of the two below, starts on it.
#[test]
fn a_rim_in_an_ask_of_its_own_is_cut_with_the_others() {
    let place = Frame::WORLD;
    let b = bored(&place, 5.0, (180.0, 0.0));
    let all = rims(&b, &place, 5.0);
    for (sizes, round) in [
        ([0.5, 0.5, 0.5, 0.0], true),
        ([0.5, 0.5, 0.5, 0.5], true),
        ([0.5, 0.5, 0.5, 0.0], false),
        ([0.5, 0.5, 0.5, 0.5], false),
        // sizes of their own, the deeper cut on the disc above and on the bore below
        ([0.8, 0.2, 0.2, 0.8], true),
        ([0.2, 0.8, 0.8, 0.2], true),
    ] {
        let want = volume(5.0, sizes, round);
        for order in [[0, 1, 2, 3], [3, 2, 1, 0], [2, 0, 3, 1]] {
            let asks: Vec<_> = order
                .iter()
                .filter(|&&i| sizes[i] > 0.0)
                .map(|&i| ask(vec![all[i]], sizes[i], round))
                .collect();
            for proofs in BOTH {
                let case = format!("{sizes:?}, round {round}, {order:?}, {proofs:?}");
                check(&case, blended(proofs, &b, &asks), want);
            }
        }
    }
}

/// A disc of 0.9, or of 0.95, has no room for a cut of 0.5 above and one below it on the same wall: the two
/// cross on it in a ridge, as they do where neither of the upper rims' cuts reaches the other. The volumes
/// are worked out in another program, for rounds at 0.9 and for chamfers at 0.95 (at 0.9 the chamfer of the
/// disc above and that of the bore below would touch along a line). At 1.01 the ends are clear of one
/// another.
#[test]
fn the_cuts_of_both_ends_of_a_low_disc_meet_in_a_ridge() {
    let place = Frame::WORLD;
    let low = [
        ([0.5, 0.0], 554.022_253_773, 570.619_468_613),
        ([0.0, 0.5], 557.314_878_938, 578.183_189_778),
        ([0.5, 0.5], 552.486_030_661, 567.184_327_197),
    ];
    for (round, ([c, d], rounds, chamfers)) in
        [true, false].into_iter().flat_map(|x| low.map(|l| (x, l)))
    {
        let sizes = [0.5, 0.5, c, d];
        let ridged = SEAMS.map(|s| (if round { 0.9 } else { 0.95 }, s));
        for (high, seams) in ridged.into_iter().chain([(1.01, (180.0, 0.0))]) {
            let b = bored(&place, high, seams);
            let want = volume(high, sizes, round);
            let told = if round { rounds } else { chamfers };
            assert!(high > 1.0 || (want - told).abs() < 1e-7, "{want} {told}");
            let on = rims(&b, &place, high).into_iter().zip(sizes);
            let picked = on.filter(|(_, s)| *s > 0.0).map(|(e, _)| e).collect();
            let asks = [ask(picked, 0.5, round)];
            for proofs in BOTH {
                let case = format!("{sizes:?}, round {round}, {high}, {seams:?}, {proofs:?}");
                check(&case, blended(proofs, &b, &asks), want);
            }
        }
    }
}

/// At 0.9 the two ridges of the chamfers of all four rims, `0.05` in from each wall, touch at one point of
/// the thin wall: the ring is open there but for that point. Built, and said.
#[test]
fn the_ridges_of_four_chamfers_that_touch_at_a_point_are_said() {
    let (place, sizes) = (Frame::WORLD, [0.5; 4]);
    let want = volume(0.9, sizes, false);
    for seams in SEAMS {
        let b = bored(&place, 0.9, seams);
        let asks = [ask(rims(&b, &place, 0.9).to_vec(), 0.5, false)];
        for proofs in BOTH {
            let case = format!("{seams:?}, {proofs:?}");
            let made = with_mode(proofs, |cx| scx_blend::blend(&b, &asks, cx));
            let done = made.unwrap_or_else(|e| panic!("{case}: {e:?}")).done;
            let got = vol(&done.body);
            assert!((got - want).abs() < 1e-5, "{case}: {got} {want}");
            let said = |w: &scx_brep::op::Warning| matches!(w.kind, WarningKind::Pinched { .. });
            let said = done.report.warnings.iter().filter(|w| said(w)).count();
            assert_eq!(said, 1, "{case}: {:?}", done.report.warnings);
            // the full check names that vertex and nothing else
            let report = with_cx(|cx| scx_check::check(&done.body, cx, Scope::Full).unwrap());
            assert!(
                matches!(report.list[..], [Finding::VertexNotManifold { .. }])
                    && report.undecided.is_empty(),
                "{case}: {report:?}"
            );
        }
    }
}

/// On a disc of 0.45 the cuts of 0.5 run off the wall: refused, naming a size that builds.
#[test]
fn a_disc_lower_than_the_cuts_names_a_size() {
    let place = Frame::WORLD;
    for round in [true, false] {
        for seams in SEAMS {
            let b = bored(&place, 0.45, seams);
            let [outer, inner, below, _] = rims(&b, &place, 0.45);
            for proofs in BOTH {
                let case = format!("round {round}, {seams:?}, {proofs:?}");
                let made =
                    |size| blended(proofs, &b, &[ask(vec![outer, inner, below], size, round)]);
                let e = made(0.5).map(|b| vol(&b)).expect_err(&case);
                assert_eq!(e.kind(), ErrorKind::Refused, "{case}: {e}");
                let InsertError::TooLarge { fits, .. } = e else {
                    panic!("{case}: {e}")
                };
                assert!(fits > 0.01 && fits < 0.45, "{case}: {fits}");
                check(
                    &case,
                    made(0.95 * fits),
                    volume(0.45, [0.95 * fits, 0.95 * fits, 0.95 * fits, 0.0], round),
                );
            }
        }
    }
}

/// The disc leans and stands far off, its bore pair below and the one rim above.
#[test]
fn a_leaning_disc_with_the_crossing_pair_below() {
    let (at, z) = (Point3::new(120.0, -45.0, 33.0), Vec3::new(0.3, -0.5, 0.8));
    let place = Frame::new(at, z, Vec3::new(1.0, 0.2, 0.1)).unwrap();
    for round in [true, false] {
        for sizes in [[0.5, 0.0, 0.5, 0.5], [0.0, 0.5, 0.5, 0.5]] {
            let want = volume(5.0, sizes, round);
            for seams in [(180.0, 0.0), (0.0, 0.0), (123.4, 200.0)] {
                let b = bored(&place, 5.0, seams);
                let all = rims(&b, &place, 5.0);
                let on = all.iter().zip(sizes).filter(|(_, s)| *s > 0.0);
                let asks = [ask(on.map(|(e, _)| *e).collect(), 0.5, round)];
                for proofs in BOTH {
                    let case = format!("{sizes:?}, round {round}, seams {seams:?}, {proofs:?}");
                    check(&case, blended(proofs, &b, &asks), want);
                }
            }
        }
    }
}

/// The disc with its bore and a hole of the radius `r` about `(x, 0)`, its seam at `seam`, and the three
/// upper rims: the disc's, the bore's and the hole's.
fn drilled(place: &Frame, seams: (f64, f64), [x, r]: [f64; 2], seam: f64) -> (Brep, [EdgeId; 3]) {
    let b = cut(
        &bored(place, 5.0, seams),
        &post(place, [x, r], [-1.0, 6.0], seam),
    );
    let edges = [15.0, 5.0, r].map(|r| rim(&b, place, r, 5.0));
    (b, edges)
}

/// #649. The rounds of both rims above cross, and a chamfer is cut from a rim below in the same call,
/// asked before them or after: one body, wherever the seams are.
#[test]
fn a_chamfer_below_goes_with_the_rounds_that_cross_above() {
    let place = Frame::WORLD;
    let (up, down) = (0.5, 0.3);
    for (high, low) in [(5.0, 2), (5.0, 3), (1.0, 2), (1.0, 3)] {
        let section = |z: f64| {
            let round = wide(up, z, true);
            let chamfer = |rim: usize| {
                if rim == low {
                    wide(down, high - z, false)
                } else {
                    0.0
                }
            };
            left([round + chamfer(2), round + chamfer(3)])
        };
        let want = over_depth(high, &[up, high - down], section);
        for (i, seams) in SEAMS.into_iter().enumerate() {
            let b = bored(&place, high, seams);
            let all = rims(&b, &place, high);
            let mut asks = [
                ask(vec![all[0], all[1]], up, true),
                ask(vec![all[low]], down, false),
            ];
            if i % 2 == 1 {
                asks.reverse();
            }
            for proofs in BOTH {
                let case = format!("high {high}, rim {low}, seams {seams:?}, {proofs:?}");
                check(&case, blended(proofs, &b, &asks), want);
            }
        }
    }
}

/// The volume left by cuts of `sizes` of the disc's upper rim, the bore's and that of the hole `[x, r]`, each
/// clear of the third where two cross.
fn volume_with([x, r]: [f64; 2], sizes: [f64; 3], round: bool) -> f64 {
    let section = |z: f64| {
        let [a, b, c] = sizes.map(|s| wide(s, z, round));
        let (disc, bore, hole) = (15.0 - a, 5.0 + b, r + c);
        PI * disc * disc - lens(disc, bore, OFF) - lens(disc, hole, x.abs())
            + lens(bore, hole, OFF - x)
    };
    over_depth(5.0, &sizes, section)
}

/// #649. A third rim clear of the two whose chamfers cross: all three in one ask, and in asks of their own
/// in every order.
#[test]
fn a_third_chamfer_goes_with_the_two_that_cross() {
    let (place, hole) = (Frame::WORLD, [-8.0, 2.0]);
    let want = volume_with(hole, [0.5; 3], false);
    assert!((want - 3_062.160_696_097).abs() < 1e-7, "{want}");
    for seams in SEAMS {
        let (b, edges) = drilled(&place, seams, hole, 0.0);
        for proofs in BOTH {
            let case = format!("one ask, seams {seams:?}, {proofs:?}");
            let one = [ask(edges.to_vec(), 0.5, false)];
            check(&case, blended(proofs, &b, &one), want);
        }
        for order in [
            [0, 1, 2],
            [0, 2, 1],
            [1, 0, 2],
            [1, 2, 0],
            [2, 0, 1],
            [2, 1, 0],
        ] {
            let case = format!("{order:?}, seams {seams:?}");
            let own = order.map(|i: usize| ask(vec![edges[i]], 0.5, false));
            check(&case, blended(Proofs::Prove, &b, &own), want);
        }
    }
}

/// #649. A second hole whose cut crosses the bore's or the disc's, beside the thin wall where those two cross:
/// one body, wherever the three seams are. The volumes are worked out in another program.
#[test]
fn a_third_rim_whose_cut_meets_one_of_the_two_is_cut_with_them() {
    let place = Frame::WORLD;
    for (x, rounds, chamfers) in [
        // beside the bore, the wall 0.7 and 0.3 thick
        (3.2, 3_119.006_075_451, 3_110.089_634_275),
        (3.6, 3_119.037_657_540, 3_110.227_035_917),
        // beside the disc's rim, the same
        (-13.3, 3_119.006_366_866, 3_110.092_994_654),
        (-13.7, 3_119.042_500_191, 3_110.249_613_437),
    ] {
        for (round, told) in [(true, rounds), (false, chamfers)] {
            let want = volume_with([x, 1.0], [0.5; 3], round);
            assert!((want - told).abs() < 1e-7, "{x}: {want} {told}");
            for (i, seams) in SEAMS.into_iter().enumerate() {
                // toward the wall the cuts cross in, and away from it
                for seam in if i % 2 == 0 {
                    [0.0, 180.0]
                } else {
                    [180.0, 37.0]
                } {
                    let (b, edges) = drilled(&place, seams, [x, 1.0], seam);
                    let one = [ask(edges.to_vec(), 0.5, round)];
                    for proofs in BOTH {
                        let case = format!("{x}, round {round}, {seams:?}, {seam}, {proofs:?}");
                        check(&case, blended(proofs, &b, &one), want);
                    }
                }
            }
        }
    }
}

/// The cuts of the two holes alone, the disc's rim left sharp: the bore's runs out over it at the thin
/// wall. The wall between the holes is thicker than one round, as thick, and thinner.
#[test]
fn the_cuts_of_two_holes_side_by_side_beside_a_sharp_rim() {
    let place = Frame::WORLD;
    for (x, told) in [
        (3.2, 3_123.842_789_138),
        (3.35, 3_123.848_092_114),
        (3.4, 3_123.851_221_239),
        (3.6, 3_123.874_371_227),
    ] {
        let want = volume_with([x, 1.0], [0.0, 0.5, 0.5], true);
        assert!((want - told).abs() < 1e-7, "{x}: {want} {told}");
    }
    // and with cuts of 0.3, which are clear of each other between the holes
    let cuts = [(3.2, 0.5), (3.35, 0.5), (3.4, 0.5), (3.6, 0.5), (3.2, 0.3)];
    for (x, size, round) in (cuts.map(|(x, s)| (x, s, true)).into_iter()).chain([(3.2, 0.3, false)])
    {
        let want = volume_with([x, 1.0], [0.0, size, size], round);
        for seams in SEAMS {
            let (b, [_, bore, hole]) = drilled(&place, seams, [x, 1.0], 0.0);
            let one = [ask(vec![bore, hole], size, round)];
            for proofs in BOTH {
                let case = format!("{x}, {size}, round {round}, seams {seams:?}, {proofs:?}");
                check(&case, blended(proofs, &b, &one), want);
            }
        }
    }
}
