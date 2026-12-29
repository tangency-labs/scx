// Written for solidcorex. Apache-2.0.
//! [`flush_contact`] of two parts of one sphere about different axes (rows PF11751, PF11752).
//! No chart takes the edges of both to lines. The pair is flush over the whole of a part that is
//! proved to lie inside the other, and unsettled otherwise: never flush over another area.
#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    missing_docs
)]

use core::f64::consts::PI;

use scx_bodyq::{BodyqError, FlushContact, FlushDoubt, flush_contact};
use scx_boolean::{Contact, Interference, interference};
use scx_brep::{Brep, Face};
use scx_make::{Turn, revolve};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath::{acos, cosd, sind};
use scx_num::frame::Sense;
use scx_planar::Segment;
use scx_surface::Surface;

use crate::sc_b26::{cut, frame, p2, region, with_cx};

const R: f64 = 5.0;

/// The part between the latitudes `lat` (degrees) and the radii `r` of a ball about the axis
/// that leans from the world's z by `lean` degrees toward its x, turned about that axis through
/// `turn`, counted from the meridian on the world's x side.
fn part(lean: f64, lat: [f64; 2], r: [f64; 2], turn: Turn) -> Brep {
    let (s, c) = (sind(lean), cosd(lean));
    // The half plane's x runs out from the axis and its y up it.
    let half_plane = frame([0.0; 3], [0.0, -1.0, 0.0], [c, 0.0, -s]);
    let on = |r: f64, lat: f64| p2(r * cosd(lat), r * sind(lat));
    let o = p2(0.0, 0.0);
    let mut outline = vec![Segment::arc(
        o,
        on(r[1], lat[0]),
        on(r[1], lat[1]),
        Sense::Forward,
    )];
    if r[0] > 0.0 {
        outline.extend([
            Segment::line(on(r[1], lat[1]), on(r[0], lat[1])),
            Segment::arc(o, on(r[0], lat[1]), on(r[0], lat[0]), Sense::Reversed),
            Segment::line(on(r[0], lat[0]), on(r[1], lat[0])),
        ]);
    } else {
        // A ball cut off flat above.
        let top = on(r[1], lat[1]);
        if top.x > 0.0 {
            outline.push(Segment::line(top, p2(0.0, top.y)));
        }
        outline.push(Segment::line(p2(0.0, top.y), on(r[1], lat[0])));
    }
    with_cx(|cx| revolve(&region(outline, Vec::new()), &half_plane, turn, cx))
        .unwrap()
        .body
}

fn contact(a: &Brep, b: &Brep) -> FlushContact {
    flush_contact(a, b, &mut Budget::new(1 << 22), &Stop::new()).unwrap()
}

/// `a` and `b`, in both orders, are one unsettled pair, with no flush area given.
fn unsettled(a: &Brep, b: &Brep, what: &str) {
    for got in [contact(a, b), contact(b, a)] {
        assert!(got.flush.is_empty(), "{what}: {got:?}");
        let why: Vec<_> = got.unsettled.iter().map(|u| u.why).collect();
        assert_eq!(why, [FlushDoubt::Edge], "{what}");
    }
}

/// `a` and `b`, in both orders, are flush over `area`, and it lies on the sphere.
fn flush(a: &Brep, b: &Brep, area: f64, what: &str) {
    for got in [contact(a, b), contact(b, a)] {
        assert!(got.unsettled.is_empty(), "{what}: {got:?}");
        assert_eq!(got.flush.len(), 1, "{what}: {got:?}");
        let f = &got.flush[0];
        assert!(
            (f.area - area).abs() < 1e-5,
            "{what}: {} is not {area}",
            f.area
        );
    }
}

/// The lower half of the wall of a hollow of radius 5.
fn seat() -> Brep {
    part(0.0, [-90.0, 0.0], [R, 6.0], Turn::Full)
}

/// A ball with an opening 0.02 wide and 0.01 high cut 0.1 deep into it, `turned` radians from its
/// seam. The point of the ball's equator on its seam lies at the latitude `up` in the world.
fn opened(up: f64, turned: f64) -> Brep {
    let (d, e) = (0.01 / R, (0.005 / R).to_degrees());
    let ball = part(-up, [-90.0, 90.0], [0.0, R], Turn::Full);
    let turn = Turn::Partial {
        from: turned - d,
        to: turned + d,
    };
    cut(&ball, &part(-up, [-e, e], [R - 0.1, R + 0.1], turn))
}

/// The loops of the ball's own face and how many edge uses the first has.
fn loops(b: &Brep) -> [usize; 2] {
    let own = |f: &Face<'_>| matches!(f.surface(), Surface::Sphere(s) if s.radius().mm() == R);
    let faces: Vec<_> = b.faces().filter(own).collect();
    assert_eq!(faces.len(), 1);
    let n: Vec<_> = faces[0].loops().map(scx_brep::Loop::len).collect();
    [n.len(), n[0]]
}

/// A small opening is no less an opening for its area: a ball with one is not a whole sphere,
/// on its seam (where its face still has one loop) no more than off it. The half seat was given
/// 157.0795 for 157.0796 with the opening on the seam and clear of it, half of it taken off.
#[test]
fn a_ball_with_a_small_opening_is_no_whole_sphere() {
    let seat = seat();
    for up in [60.0, -60.0, 20.0] {
        let on = opened(up, 0.0);
        assert_eq!(loops(&on)[0], 1, "the opening lies on the seam");
        assert!(loops(&on)[1] > 4);
        unsettled(&seat, &on, &format!("on the seam at {up}"));
        let off = opened(up, 0.7);
        assert_eq!(loops(&off)[0], 2, "the opening lies off the seam");
        unsettled(&seat, &off, &format!("off the seam at {up}"));
    }
}

/// A ball cut off flat 1.4e-5 from its pole, and a whole one. The whole one is flush over the
/// seat however it leans. So is the cut one where the cut is clear of the seat; where it is over
/// the seat the overlap lacks it, and the pair is unsettled.
#[test]
fn a_ball_without_a_cap_is_flush_only_clear_of_the_cut() {
    let (seat, half) = (seat(), 2.0 * PI * R * R);
    let north = 90.0 - (1.4e-5 / R).to_degrees();
    for lean in [30.0, 75.0, 120.0, 160.0] {
        let whole = part(lean, [-90.0, 90.0], [0.0, R], Turn::Full);
        flush(&seat, &whole, half, &format!("whole, leaning {lean}"));
        let cut = part(lean, [-90.0, north], [0.0, R], Turn::Full);
        let what = format!("cut, leaning {lean}");
        if lean < 90.0 {
            flush(&seat, &cut, half, &what);
        } else {
            unsettled(&seat, &cut, &what);
        }
    }
}

/// The least and the greatest angle, in degrees, from the seat's axis to a point of a band about an
/// axis leaning by `lean`, by walking round the band's edges and over its nearest points.
fn reach(lean: f64, lat: [f64; 2]) -> [f64; 2] {
    let (mut lo, mut hi) = (180.0_f64, 0.0_f64);
    for i in 0..=400 {
        let l = lat[0] + (lat[1] - lat[0]) * f64::from(i) / 400.0;
        for j in 0..=180 {
            let z = sind(l) * cosd(lean) + cosd(l) * sind(lean) * cosd(f64::from(j));
            let a = acos(z.clamp(-1.0, 1.0)).to_degrees();
            (lo, hi) = (lo.min(a), hi.max(a));
        }
    }
    [lo, hi]
}

/// Bands and caps leaning in rings and bowls that go the whole way round: flush over the band
/// wherever all of it lies in the ring, by every lean, and unsettled where only some of it does.
/// A part of a turn of a band that lies in the ring is flush over all of itself too.
#[test]
fn a_band_inside_a_leaning_ring_is_flush_over_all_of_it() {
    let (mut inside, mut across) = (0, 0);
    for ring in [[-90.0, 0.0], [-60.0, 60.0], [-90.0, 40.0]] {
        let seat = part(0.0, ring, [R, 6.0], Turn::Full);
        for band in [[-5.0, 5.0], [-90.0, -70.0], [30.0, 45.0]] {
            for lean in [3.0, 17.0, 38.0, 52.0, 77.0, 103.0, 141.0, 171.0] {
                let what = format!("{band:?} leaning {lean} in {ring:?}");
                let [lo, hi] = reach(lean, band);
                let clear = (ring[1] == 90.0 || lo > 90.0 - ring[1] + 0.1)
                    && (ring[0] == -90.0 || hi < 90.0 - ring[0] - 0.1);
                let area = 2.0 * PI * R * R * (sind(band[1]) - sind(band[0]));
                let full = part(lean, band, [4.0, R], Turn::Full);
                if clear {
                    inside += 1;
                    flush(&seat, &full, area, &what);
                    let turn = Turn::Partial { from: 0.4, to: 1.6 };
                    let some = part(lean, band, [4.0, R], turn);
                    flush(&seat, &some, area * 1.2 / (2.0 * PI), &what);
                } else if lo < 90.0 - ring[0] && hi > 90.0 - ring[1] {
                    across += 1;
                    unsettled(&seat, &full, &what);
                } else {
                    assert!(contact(&seat, &full).flush.is_empty(), "{what}");
                }
            }
        }
    }
    assert_eq!((inside, across), (27, 38), "how many of each");
}

/// The interference of a band in a ring it leans in is their contact over the whole band, as it
/// is where the two stand upright.
#[test]
fn a_leaning_band_touches_its_ring_over_all_of_it() {
    let seat = part(0.0, [-60.0, 60.0], [R, 6.0], Turn::Full);
    let want = 4.0 * PI * R * R * sind(5.0);
    for lean in [0.0, 17.0] {
        let band = part(lean, [-5.0, 5.0], [4.0, R], Turn::Full);
        for (a, b) in [(&seat, &band), (&band, &seat)] {
            let met = with_cx(|cx| interference(a, b, cx)).unwrap();
            let Interference::Touch { at } = &met else {
                panic!("leaning {lean}: {met:?}");
            };
            let [Contact::Flush(f)] = at.as_slice() else {
                panic!("leaning {lean}: {at:?}");
            };
            assert!((f.area - want).abs() < 1e-5, "leaning {lean}: {}", f.area);
        }
    }
}

/// A band standing on its head across the edge of a seat is flush over the half in the seat. The
/// overlay left that half's lower edge a few last places off level, and the area came out 0.
#[test]
fn a_band_on_its_head_across_an_edge_has_its_half() {
    let seat = seat();
    for (band, share) in [([-5.0, 5.0], sind(5.0)), ([-30.0, 45.0], sind(45.0))] {
        let area = 2.0 * PI * R * R * share;
        let turned = part(180.0, band, [4.0, R], Turn::Full);
        flush(&seat, &turned, area, &format!("{band:?}"));
    }
}

/// A cap a hundredth of a millimetre high on a ball a kilometre in radius is flush over its own
/// area, `4 pi R^2 sin^2(h / 2R)`, at both poles, leaning or not. Its area was rounded away: it was the
/// difference of two areas down to the equator, 7e12 each.
#[test]
fn a_low_cap_on_a_large_ball_keeps_its_area() {
    for radius in [4096.0_f64, 1_048_576.0] {
        for h in [0.01, 0.02] {
            let high = (h / radius).to_degrees();
            let half = sind(0.5 * high);
            let want = 4.0 * PI * radius * radius * half * half;
            for (seat, cap) in [
                ([-90.0, 0.0], [-90.0, high - 90.0]),
                ([0.0, 90.0], [90.0 - high, 90.0]),
            ] {
                let seat = part(0.0, seat, [radius, radius + 10.0], Turn::Full);
                for lean in [0.0, 10.0] {
                    let cap = part(lean, cap, [radius - 10.0, radius], Turn::Full);
                    for got in [contact(&seat, &cap), contact(&cap, &seat)] {
                        let what = format!("{h} on {radius} leaning {lean}: {got:?}");
                        assert!(got.unsettled.is_empty(), "{what}");
                        assert_eq!(got.flush.len(), 1, "{what}");
                        let area = got.flush[0].area;
                        assert!(
                            (area - want).abs() < 1e-4 * want,
                            "{area} not {want}, {what}"
                        );
                    }
                }
            }
        }
    }
}

/// Whether a band lies in a ring is asked in the band's own terms, whichever of the two comes
/// first: with radii 2e-6 to either side of 5, and the ring's edge clear of the band by the margin
/// asked, a hair less and a hair more, the two orders give one answer.
#[test]
fn the_order_does_not_decide_what_lies_inside() {
    let band = part(10.0, [-5.0, 5.0], [4.0, R - 2e-6], Turn::Full);
    for (clear, inside) in [(7.99999e-6, false), (8e-6, false), (8.00001e-6, true)] {
        let top = 15.0 + f64::to_degrees(clear);
        let ring = part(0.0, [-60.0, top], [R + 2e-6, 6.0], Turn::Full);
        let (a, b) = (contact(&ring, &band), contact(&band, &ring));
        let n = |f: &FlushContact| [f.flush.len(), f.unsettled.len()];
        let want = if inside { [1, 0] } else { [0, 1] };
        assert_eq!([n(&a), n(&b)], [want, want], "clear by {clear}");
        if inside {
            let (a, b) = (&a.flush[0], &b.flush[0]);
            assert_eq!(a.area.to_bits(), b.area.to_bits());
            assert_eq!(a.chart, b.chart, "the band's own");
        }
    }
}

/// Any grant short of what a query took ends it as exhausted, never with another answer: where a
/// part lies inside the other and where, after both walks, neither does.
#[test]
fn a_short_grant_is_never_another_answer() {
    let ring = part(0.0, [-60.0, 60.0], [R, 6.0], Turn::Full);
    for (lean, flush) in [(17.0, 1), (77.0, 0)] {
        let band = part(lean, [-5.0, 5.0], [4.0, R], Turn::Full);
        let ask = |grant: u64| {
            let mut budget = Budget::new(grant);
            let got = flush_contact(&ring, &band, &mut budget, &Stop::new());
            (got, budget.used())
        };
        let (full, _) = ask(1 << 22);
        assert_eq!(full.unwrap().flush.len(), flush);
        for grant in 0..60 {
            match ask(grant).0 {
                Ok(got) => assert_eq!(got.flush.len(), flush, "{grant}"),
                Err(e) => assert!(matches!(e, BodyqError::Exhausted { .. }), "{grant}: {e}"),
            }
        }
        assert!(ask(5).0.is_err(), "less than the walks alone");
    }
}
