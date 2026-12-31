// Written for solidcorex. Apache-2.0.
//! The foot of a wall whose top is dished, blended higher than the lowest of the top:
//! the rail on the wall leaves over the top and may come back (row `PF7802`, solidcore #37816).
//! What the blend adds stays under the top, carried on over it.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::cast_precision_loss
)]

use scx_blend::InsertError;
use scx_brep::Brep;
use scx_num::fmath;
use scx_planar::Segment;

use crate::sc::{
    arc, block, chamfer, cut, cylinder, edge_at, extrude_in, frame, p2, polygon, round, sound,
    union, vol,
};

/// The profile, as `(y, z)`, extruded along x from `x0` to 0.
fn wall(profile: Vec<Segment>, x0: f64) -> Brep {
    let f = frame([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    extrude_in(&f, profile, vec![], x0, 0.0)
}

/// Simpson's rule for `f` over `y0` to `y1`.
fn across(y0: f64, y1: f64, f: impl Fn(f64) -> f64) -> f64 {
    let n = 20_000_u32;
    let h = (y1 - y0) / f64::from(n);
    let at = |i: u32| f(y0 + f64::from(i) * h);
    let inner: f64 = (1..n)
        .map(|i| if i % 2 == 1 { 4.0 } else { 2.0 } * at(i))
        .sum();
    (at(0) + inner + at(n)) * h / 3.0
}

/// How the foot is blended.
#[derive(Clone, Copy, Debug)]
enum Cut {
    Chamfer(f64),
    Round(f64),
}

impl Cut {
    fn on(self, b: &Brep, at: [f64; 3]) -> Result<Brep, InsertError> {
        let edges = [edge_at(b, at)];
        match self {
            Self::Chamfer(c) => chamfer(b, &edges, c),
            Self::Round(r) => round(b, &edges, r),
        }
    }

    /// The area it adds under the height `h` at a square foot.
    fn under(self, h: f64) -> f64 {
        match self {
            Self::Chamfer(c) => {
                let above = (c - h).max(0.0);
                0.5 * (c * c - above * above)
            }
            // the square less the disc about (r, r), up to `h`
            Self::Round(r) => {
                let part = |u: f64| {
                    0.5 * (u * (r * r - u * u).max(0.0).sqrt() + r * r * fmath::asin(u / r))
                };
                let h = h.min(r);
                r * h - (part(r) - part(r - h))
            }
        }
    }
}

/// `b`'s foot at `at` cut every way: each builds sound and adds `want` within `slack` of it.
fn all_hold(
    name: &str,
    b: &Brep,
    at: [f64; 3],
    cuts: &[Cut],
    want: impl Fn(Cut) -> f64,
    slack: impl Fn(f64) -> f64,
) {
    let mut bad = Vec::new();
    for &c in cuts {
        match c.on(b, at) {
            Ok(got) => {
                let (added, want) = (vol(&got) - vol(b), want(c));
                if (added - want).abs() > slack(want) {
                    bad.push(format!("{c:?}: {added}, want {want}"));
                } else {
                    sound(&format!("{name} {c:?}"), &got);
                }
            }
            Err(e) => bad.push(format!("{c:?}: {e:?}")),
        }
    }
    assert!(bad.is_empty(), "{name}: {bad:#?}");
}

/// solidcore's own part, `half` the half width of the wall's top, the plate 26.0169266: at
/// 26.017 the wall is 1.5e-4 wider there than the plate it stands on. The integral leaves its
/// slanted sides out, which add up to `7.4e-5 c^2 / 2` to a chamfer.
fn hair_wide(half: f64) -> (Brep, impl Fn(f64) -> f64) {
    let (profile, [width, thick, length], height) = hair_wide_parts(half);
    let b = union(
        &block([-thick, -0.5 * width, -2.0], [length, width, 2.0]),
        &wall(profile, -thick),
    );
    (b, height)
}

/// The dished part's profile, the other's width, the thickness of the dished one and the
/// other's length, and the height of the dish.
fn hair_wide_parts(half: f64) -> (Vec<Segment>, [f64; 3], impl Fn(f64) -> f64) {
    let (width, thick, length) = (
        52.033_853_178_689_526,
        3.554_358_502_794_128,
        24.318_358_502_794_126,
    );
    let (end, dip) = (12.733_f64, 8.036_f64);
    let rise = end - dip;
    let radius = (half * half + rise * rise) / (2.0 * rise);
    let below = fmath::asin((dip + radius - end) / radius);
    let bow = arc(
        [0.0, dip + radius],
        radius,
        -below,
        2.0 * below - core::f64::consts::PI,
    );
    let (right, left) = (bow.start(), bow.end());
    let feet = [p2(-0.5 * width, -1.0), p2(0.5 * width, -1.0)];
    let profile = vec![
        Segment::line(feet[0], feet[1]),
        Segment::line(feet[1], right),
        bow,
        Segment::line(left, feet[0]),
    ];
    let height = move |y: f64| dip + radius - (radius * radius - y * y).sqrt();
    (profile, [width, thick, length], height)
}

/// The wall as wide a hair at its top as solidcore's, and as narrow a hair.
#[test]
fn a_chamfer_at_the_foot_of_a_wall_builds_past_the_dip_of_its_top() {
    for half in [26.017, 26.016_85] {
        let (b, height) = hair_wide(half);
        let cuts = [7.712, 9.158, 9.64, 11.568].map(Cut::Chamfer);
        all_hold(
            &format!("top half as wide as {half}"),
            &b,
            [0.0; 3],
            &cuts,
            |c| across(-26.016_926_6, 26.016_926_6, |y| c.under(height(y))),
            |_| 5e-3,
        );
    }
}

/// A top 10 high with a half circle of 4 taken out of its middle, down to 6: the rail passes
/// over the half circle alone.
#[test]
fn a_blend_past_a_scallop_in_a_flat_top_stays_under_it() {
    let flat = wall(
        polygon(&[[-20.0, -1.0], [20.0, -1.0], [20.0, 10.0], [-20.0, 10.0]]),
        -3.0,
    );
    let b = cut(
        &union(&block([-3.0, -20.0, -2.0], [43.0, 40.0, 2.0]), &flat),
        &cylinder([-5.0, 0.0, 10.0], [1.0, 0.0, 0.0], 4.0, 7.0),
    );
    let cuts = [5.0, 6.5, 8.0, 9.5];
    let cuts = [cuts.map(Cut::Chamfer), cuts.map(Cut::Round)].concat();
    all_hold(
        "scallop",
        &b,
        [0.0; 3],
        &cuts,
        |c| {
            let under = |y: f64| c.under(10.0 - (16.0 - y * y).max(0.0).sqrt());
            32.0 * c.under(10.0) + across(-4.0, 4.0, under)
        },
        |want| 1e-6 * want,
    );
}

/// The parts written as nets: a blend past the top is refused by name, or right.
#[test]
fn a_blend_past_a_dished_top_on_nets_is_refused_or_right() {
    let (b, height) = dished(0.0);
    let twin = scx_bodyq::nurbs_twin(&b, &[]).unwrap().body;
    for c in SIZES {
        match c.on(&twin, [0.0; 3]) {
            Ok(got) => {
                let want = across(-20.0, 20.0, |y| c.under(height(y)));
                let added = vol(&got) - vol(&twin);
                assert!(
                    (added - want).abs() < 1e-6 * want,
                    "{c:?}: {added}, want {want}"
                );
                sound(&format!("net {c:?}"), &got);
            }
            Err(e) => assert!(
                matches!(
                    e,
                    InsertError::Unrolled { .. }
                        | InsertError::TooLarge { .. }
                        | InsertError::Geom { .. }
                ),
                "{c:?}: {e:?}"
            ),
        }
    }
}

/// A wall 40 long between the plate's own ends, its top a circle of 50 about `y = mid`, 6 high
/// at its lowest.
fn dished(mid: f64) -> (Brep, impl Fn(f64) -> f64) {
    let height = move |y: f64| 56.0 - (2500.0 - (y - mid) * (y - mid)).sqrt();
    let angle = |y: f64| fmath::atan2(height(y) - 56.0, y - mid);
    let bow = arc([mid, 56.0], 50.0, angle(20.0), angle(-20.0) - angle(20.0));
    let (right, left) = (bow.start(), bow.end());
    let feet = [p2(-20.0, -1.0), p2(20.0, -1.0)];
    let b = union(
        &block([-3.0, -20.0, -2.0], [43.0, 40.0, 2.0]),
        &wall(
            vec![
                Segment::line(feet[0], feet[1]),
                Segment::line(feet[1], right),
                bow,
                Segment::line(left, feet[0]),
            ],
            -3.0,
        ),
    );
    (b, height)
}

const SIZES: [Cut; 10] = [
    Cut::Chamfer(5.0),
    Cut::Chamfer(6.5),
    Cut::Chamfer(8.0),
    Cut::Chamfer(10.0),
    Cut::Chamfer(12.0),
    Cut::Round(5.0),
    Cut::Round(6.5),
    Cut::Round(8.0),
    Cut::Round(10.0),
    Cut::Round(12.0),
];

/// The top is 10.17 high at both ends about `y = 0`; about `y = 8` it is 7.0 and 14.4 high, so
/// the rail lies past it at one end, or at both.
#[test]
fn a_blend_past_a_dished_top_stays_under_it() {
    for mid in [0.0, 8.0] {
        let (b, height) = dished(mid);
        all_hold(
            &format!("dished about {mid}"),
            &b,
            [0.0; 3],
            &SIZES,
            |c| across(-20.0, 20.0, |y| c.under(height(y))),
            |want| 1e-6 * want,
        );
    }
}

/// A plate 20 x 20 x 2 with a wall 2 thick on it whose top dips in an arc from 12 at both ends to
/// `low` in the middle (scx issue 1189), and the wall's height over the plate by `y`.
fn dipped(low: f64) -> (Brep, impl Fn(f64) -> f64) {
    let rise = 12.0 - low;
    let radius = (100.0 + rise * rise) / (2.0 * rise);
    let mid = low + radius;
    let half = fmath::asin(10.0 / radius);
    let bow = arc(
        [10.0, mid],
        radius,
        half - core::f64::consts::FRAC_PI_2,
        -2.0 * half,
    );
    let (right, left) = (bow.start(), bow.end());
    let feet = [p2(0.0, 0.0), p2(20.0, 0.0)];
    let part = union(
        &extrude_in(
            &frame([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
            vec![
                Segment::line(feet[0], feet[1]),
                Segment::line(feet[1], right),
                bow,
                Segment::line(left, feet[0]),
            ],
            vec![],
            0.0,
            2.0,
        ),
        &block([0.0; 3], [20.0, 20.0, 2.0]),
    );
    (part, move |y: f64| {
        mid - (radius * radius - (y - 10.0) * (y - 10.0)).sqrt() - 2.0
    })
}

/// A blend at the foot of a [`dipped`] wall asked with proofs and sampled: the two agree with each other
/// and with the sum over sections, where the rail leaves over the top for part of its way too.
#[test]
fn a_blend_past_a_dipped_top_builds_sampled_as_proved() {
    use crate::sc::b5::{blend, blend_sampled, chamfer_ask, full_clean_sampled, round_ask};
    let mut bad = Vec::new();
    for low in [10.0, 11.0, 8.0] {
        let (b, height) = dipped(low);
        let at = [edge_at(&b, [2.0, 10.0, 2.0])];
        for size in [5.9, 7.9, 8.1, 8.5, 9.0, 9.5, 9.9, 10.5, 11.0, 17.9] {
            for cut in [Cut::Chamfer(size), Cut::Round(size)] {
                let ask = match cut {
                    Cut::Chamfer(c) => chamfer_ask(at.to_vec(), c),
                    Cut::Round(r) => round_ask(at.to_vec(), r),
                };
                let want = across(0.0, 20.0, |y| cut.under(height(y)));
                for (mode, made) in [
                    ("proved", blend(&b, std::slice::from_ref(&ask))),
                    ("sampled", blend_sampled(&b, std::slice::from_ref(&ask))),
                ] {
                    let what = format!("low {low}, {cut:?}, {mode}");
                    match made {
                        Ok(made) => {
                            let added = vol(&made) - vol(&b);
                            if (added - want).abs() > 1e-6 * want {
                                bad.push(format!("{what}: {added}, want {want}"));
                            } else {
                                full_clean_sampled(&made, &what);
                                sound(&what, &made);
                            }
                        }
                        Err(e) => bad.push(format!("{what}: {e}")),
                    }
                }
            }
        }
    }
    assert!(bad.is_empty(), "{bad:#?}");
}

/// The plate is 18 wide beside the wall: a blend wider than that has no foot on it, and is refused by
/// name under a [`dipped`] top too, asked with proofs and sampled.
#[test]
fn a_blend_wider_than_its_plate_is_refused_past_a_dipped_top() {
    use crate::sc::b5::{blend, blend_sampled, chamfer_ask, round_ask};
    let mut built = Vec::new();
    for low in [10.0, 11.0, 8.0] {
        let (b, _) = dipped(low);
        let at = [edge_at(&b, [2.0, 10.0, 2.0])];
        for size in [18.1, 19.0, 25.0] {
            for ask in [chamfer_ask(at.to_vec(), size), round_ask(at.to_vec(), size)] {
                for (mode, made) in [
                    ("proved", blend(&b, std::slice::from_ref(&ask))),
                    ("sampled", blend_sampled(&b, std::slice::from_ref(&ask))),
                ] {
                    match made {
                        Ok(m) => built.push(format!(
                            "low {low}, {:?}, {mode}: {}",
                            ask.size,
                            vol(&m) - vol(&b)
                        )),
                        Err(e) => assert_eq!(e.kind(), scx_num::error::ErrorKind::Refused, "{e}"),
                    }
                }
            }
        }
    }
    assert!(built.is_empty(), "{built:#?}");
}

/// Blends of one or more feet, each asked at its size, with proofs and sampled: each builds sound and
/// adds `want`.
fn both_ways(what: &str, b: &Brep, asks: &[scx_blend::BlendAsk], want: f64) {
    use crate::sc::b5::{blend, blend_sampled, full_clean_sampled};
    for (mode, made) in [
        ("proved", blend(b, asks)),
        ("sampled", blend_sampled(b, asks)),
    ] {
        let what = format!("{what}, {mode}");
        let made = made.unwrap_or_else(|e| panic!("{what}: {e:?}"));
        let added = vol(&made) - vol(b);
        assert!(
            (added - want).abs() < 1e-5 * want,
            "{what}: {added}, want {want}"
        );
        full_clean_sampled(&made, &what);
        sound(&what, &made);
    }
}

/// A hole through the wall beside or under the dip runs on through the blend, as it does through a
/// blend below a straight top.
#[test]
fn a_hole_in_a_dipped_wall_stays_open_through_the_blend() {
    use crate::sc::b5::chamfer_ask;
    let (whole, height) = dipped(10.0);
    for y in [16.0, 10.0] {
        let b = cut(&whole, &cylinder([-1.0, y, 5.0], [1.0, 0.0, 0.0], 1.5, 4.0));
        let at = vec![edge_at(&b, [2.0, 10.0, 2.0])];
        for c in [7.0, 9.0] {
            // the hole's middle is 3 over the plate, where the chamfer is c - 3 deep
            let hole = core::f64::consts::PI * 2.25 * (c - 3.0);
            let want = across(0.0, 20.0, |y| Cut::Chamfer(c).under(height(y))) - hole;
            let what = format!("hole at {y}, chamfer {c}");
            both_ways(&what, &b, &[chamfer_ask(at.clone(), c)], want);
        }
    }
}

/// Two walls on one plate, 46 apart, in one call: one dips to 8 over the plate, the other is `top`
/// high all along. Each foot is blended as it would be alone, in either order: the round past the
/// straight top keeps that top's edge, its ball touching it.
#[test]
fn a_dipped_wall_and_a_low_one_blend_in_one_call() {
    use crate::sc::b5::round_ask;
    let (dip, height) = dipped(10.0);
    let b = union(
        &union(&dip, &block([0.0; 3], [50.0, 20.0, 2.0])),
        &block([48.0, 0.0, 0.0], [2.0, 20.0, 9.0]),
    );
    let r = 9.0;
    // under the ball that touches the floor and the edge 7 over it
    let c = (r * r - 4.0_f64).sqrt();
    let low = r * c - 0.5 * (c * 2.0 + r * r * fmath::asin(c / r));
    let want = across(0.0, 20.0, |y| Cut::Round(r).under(height(y))) + 20.0 * low;
    let mut asks =
        [[2.0, 10.0, 2.0], [48.0, 10.0, 2.0]].map(|p| round_ask(vec![edge_at(&b, p)], r));
    both_ways("dip first", &b, &asks, want);
    asks.reverse();
    both_ways("dip last", &b, &asks, want);
}

/// A notch in the top beside the dip is no dip: a blend past both is refused, naming a size that builds.
/// So is one past the dip alone that the trim does not take, here for a second foot in the same call.
#[test]
fn a_blend_past_a_dipped_top_that_is_not_built_names_a_size_that_is() {
    use crate::sc::b5::{blend_sampled, chamfer_ask};
    let (whole, _) = dipped(10.0);
    let notched = cut(&whole, &block([-1.0, 14.0, 8.0], [4.0, 3.0, 6.0]));
    let walled = union(&whole, &block([18.0, 0.0, 0.0], [2.0, 20.0, 14.0]));
    let near = [2.0, 5.0, 2.0];
    for (what, b, at) in [
        ("notch", &notched, vec![(near, 1.0)]),
        (
            "second foot",
            &walled,
            vec![(near, 1.0), ([18.0, 5.0, 2.0], 0.3)],
        ),
    ] {
        let asks = |c: f64| -> Vec<_> {
            at.iter()
                .map(|&(p, k)| chamfer_ask(vec![edge_at(b, p)], k * c))
                .collect()
        };
        match blend_sampled(b, &asks(9.0)) {
            Err(InsertError::TooLarge { fits, .. }) => {
                let made =
                    blend_sampled(b, &asks(fits)).unwrap_or_else(|e| panic!("{what}: {e:?}"));
                sound(what, &made);
                assert!(fits > 5.9, "{what}: {fits}");
            }
            other => panic!("{what}: {:?}", other.map(|b| vol(&b))),
        }
    }
}

/// solidcore's part with the plate and the wall changed over: the plate's end is dished and a
/// hair wider than the wall, so the rail on the wall is the one that meets both side planes at
/// one place.
#[test]
fn a_chamfer_at_a_foot_builds_past_the_dip_of_a_plates_end() {
    let f = frame([0.0; 3], [0.0, 0.0, -1.0], [0.0, 1.0, 0.0]);
    for half in [26.017, 26.016_85] {
        let (profile, [width, thick, length], height) = hair_wide_parts(half);
        let b = union(
            &block([-2.0, -0.5 * width, -thick], [2.0, width, length]),
            &extrude_in(&f, profile, vec![], 0.0, thick),
        );
        all_hold(
            &format!("end half as wide as {half}"),
            &b,
            [0.0; 3],
            &[7.712, 9.158, 9.64, 11.568].map(Cut::Chamfer),
            |c| across(-26.016_926_6, 26.016_926_6, |y| c.under(height(y))),
            |_| 5e-3,
        );
    }
}

/// A wall whose top leans down to the foot's end, on the plate's end or a hair above it, so
/// the corner lies off one of its faces' planes (review 1264A). At a lean of 0.5 every size
/// is right. At 0.1 a hair of height is ten along the edge, and a blend whose rails do not
/// show one place on both planes is refused by name, or right.
#[test]
fn a_foot_ending_under_a_leaning_top_is_right_or_refused_at_a_tolerant_corner() {
    let f = frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    for (lean, off) in [(0.1, 0.0), (0.1, 4e-6), (0.5, 0.0), (0.5, 8e-6)] {
        let far = 40.0 * lean + off;
        let profile = polygon(&[[-40.0, -1.0], [0.0, -1.0], [0.0, off], [-40.0, far]]);
        let b = union(
            &block([-40.0, -3.0, -2.0], [40.0, 23.0, 2.0]),
            &extrude_in(&f, profile, vec![], 0.0, 3.0),
        );
        for c in [Cut::Chamfer(1.0), Cut::Round(1.0), Cut::Chamfer(3.0)] {
            let want = across(-40.0, 0.0, |x| c.under(off - lean * x));
            match c.on(&b, [-20.0, 0.0, 0.0]) {
                Ok(got) => {
                    let added = vol(&got) - vol(&b);
                    assert!(
                        (added - want).abs() < 1e-6 * want,
                        "{lean} {off} {c:?}: {added}, want {want}"
                    );
                    sound(&format!("{lean} {off} {c:?}"), &got);
                }
                Err(e) => assert!(
                    lean < 0.2
                        && matches!(
                            e,
                            InsertError::Unrolled { .. } | InsertError::EndFaces { .. }
                        ),
                    "{lean} {off} {c:?}: {e:?}"
                ),
            }
        }
    }
}
