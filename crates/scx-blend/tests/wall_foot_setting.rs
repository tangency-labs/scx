// Written for solidcorex. Apache-2.0.
//! Row `PF5612` (Brett D69, 12-18; t2's review 1218zz91): one wall-foot setting for rounds and
//! chamfers. By default ([`WallFoot::Stop`]) a convex blend whose band reaches the foot of a
//! wall standing on a face it rolls on stops on the wall carried on down through the face, the
//! material under the foot kept; cut under the foot ([`WallFoot::CutUnder`]) its exact section
//! is cut under the foot too, the wall standing whole over it (the owner's ruling d7 of
//! 2026-10-30, the pin's chamfers). Each case is a plain solid, asserted against its section
//! integral, one sound solid.
//!
//! Where the foot runs along the whole of a lone picked edge, a blend wider than the face
//! between them keeps that foot by default (row `PF7858`, the owner's D134 of 12-24): it is
//! fitted to the foot and has not reached the wall. The figures of a blend stopped on such a
//! wall are asked for with [`EdgeOverflow::RollPast`](scx_blend::EdgeOverflow::RollPast).
//!
//! - The pin's WR-631 stepped bar (the profile (0,0) (10,0) (10,5) (7,5) (7,10) (0,10) swept 20
//!   along z), the convex edge at (10, 5) between the 5 high side and the 3 wide step: an equal
//!   chamfer of `d` past the step's foot takes `20 d^2 / 2` cut under, and `20 (d - 3)^2 / 2`
//!   less stopped (the triangle past x = 7 under the riser; t2's `20 b max(a - 3, 0)^2 / (2a)`
//!   at a = b = d): 1580 / 1550 / 1490 at d 3.5 / 4 / 5 against 1577.5 / 1540 / 1450. The round
//!   of 4 there cut under takes its whole corner region, `20 r^2 (1 - pi / 4)`.
//! - A plate 60 x 40 x 10 with a pocket 30 x 20 x 5 (the rig's d7 case), its four rim edges
//!   chamfered 5.5, the legs 0.5 past the floor: cut under, `21000 - (50 d^2 + 4 d^3 / 3)`
//!   (19265.667); stopped (not built yet, see the test) `21000 - int_{0.5}^{5.5} (100 s + 4 s^2)
//!   ds` (19278.333).
//! - Slice 2 (row PF5612, t2's 1218zz91): every other convex section follows the setting the
//!   same way, through the same round into the walls, each ask keeping its own section and
//!   size. On the bar, a two-distance chamfer of `a` along the step's top and `b` down the side
//!   stopped returns `20 b max(a - 3, 0)^2 / (2a)` (5 at a 4, b 2; 0 swapped); an angle chamfer
//!   of the same setbacks the same; a chord-width round of the round's setbacks the round's
//!   figures.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]
use core::f64::consts::PI;

use scx_blend::{
    BlendAsk, BlendOptions, Chamfer, InsertError, KeepError, Size, Voids, WallFoot, blend_with,
};
use scx_brep::{Brep, EdgeId, FaceId};
use scx_num::vector3d::Vec3;
use scx_surface::blend::Section;

use crate::sc::{
    Where, arc, blended, blended_cut_under, blended_keeping, blended_past, block, chamfer,
    chamfer_cut_under, classify, common, cut, edge_at, ellipse_within, extrude_in, extrude_xy,
    frame, kept_below, kept_to, line, mm, polygon, rect, rel, round, round_cut_under, sound, union,
    vol, with_cx,
};

/// Chamfers rolled past a foot, so stopped on the wall: kept, a foot leaves no cut in the wall's
/// column to give back (row PF7858).
fn chamfer_past(b: &Brep, edges: &[EdgeId], d: f64) -> Result<Brep, InsertError> {
    let size = Size::Chamfer(Chamfer::Equal(mm(d)));
    blended_past(b, edges, size, Section::Chord)
}

/// WR-631's stepped bar, swept 20 along z.
fn stepped_bar() -> Brep {
    extrude_xy(
        polygon(&[
            [0.0, 0.0],
            [10.0, 0.0],
            [10.0, 5.0],
            [7.0, 5.0],
            [7.0, 10.0],
            [0.0, 10.0],
        ]),
        vec![],
        0.0,
        20.0,
    )
}

#[test]
fn the_stepped_bar_s_chamfer_stops_on_the_riser_or_cuts_under_it() {
    let bar = stepped_bar();
    let whole = 1700.0;
    // by default the foot, 3 from the edge all along it, is kept (row PF7858): `20 * 3 d / 2` goes
    for (d, kept, stopped, under) in [
        (3.5, 1595.0, 1580.0, 1577.5),
        (4.0, 1580.0, 1550.0, 1540.0),
        (5.0, 1550.0, 1490.0, 1450.0),
    ] {
        let o: f64 = d - 3.0;
        assert!(rel(whole - 30.0 * d, kept) < 1e-15);
        assert!(rel(whole - 10.0 * d * d + 10.0 * o * o, stopped) < 1e-15);
        assert!(rel(whole - 10.0 * d * d, under) < 1e-15);
        let e = edge_at(&bar, [10.0, 5.0, 10.0]);
        let got = chamfer(&bar, &[e], d).unwrap_or_else(|err| panic!("d {d}: {err:?}"));
        sound(&format!("bar chamfer {d}"), &got);
        let v = vol(&got);
        assert!(rel(v, kept) < 1e-9, "d {d}: volume {v} against {kept}");
        let size = Size::Chamfer(Chamfer::Equal(mm(d)));
        let got = blended_past(&bar, &[e], size, Section::Chord)
            .unwrap_or_else(|err| panic!("d {d} rolled past: {err:?}"));
        sound(&format!("bar chamfer {d} rolled past"), &got);
        let v = vol(&got);
        assert!(
            rel(v, stopped) < 1e-9,
            "d {d}: volume {v} against {stopped}"
        );
        let got = chamfer_cut_under(&bar, &[e], d)
            .unwrap_or_else(|err| panic!("d {d} cut under: {err:?}"));
        sound(&format!("bar chamfer {d} cut under"), &got);
        let v = vol(&got);
        assert!(
            rel(v, under) < 1e-9,
            "d {d} cut under: volume {v} against {under}"
        );
    }
}

#[test]
fn the_stepped_bar_s_round_cut_under_takes_its_whole_corner() {
    let bar = stepped_bar();
    let r = 4.0;
    let want = 1700.0 - 20.0 * r * r * (1.0 - PI / 4.0);
    let e = edge_at(&bar, [10.0, 5.0, 10.0]);
    let got = round_cut_under(&bar, &[e], r).unwrap_or_else(|err| panic!("{err:?}"));
    sound("bar round cut under", &got);
    let v = vol(&got);
    assert!(rel(v, want) < 1e-9, "volume {v} against {want}");
}

/// The pocket's rim chamfered all round, past its floor (the rig's
/// `every-chamfer-pocket-rim-5-5-past-the-floor`): cut under it takes each side's whole prism
/// (the rig's d7 truth, `21000 - (50 d^2 + 4 d^3 / 3)`); stopped on the floor carried on under
/// the sides it keeps what lies below the floor's plane, the ring of width `s` taken only for
/// `s` from 0.5 to 5.5 (`int (100 s + 4 s^2) ds`, t2's 1218zz91 figure 19278.333). Each side's
/// column is bounded by its floor run, so the other sides' rims are blended, not given back
/// (row PF5612).
#[test]
fn a_pocket_s_rim_chamfer_past_its_floor_follows_the_setting() {
    let plate = cut(
        &block([0.0; 3], [60.0, 40.0, 10.0]),
        &block([15.0, 10.0, 5.0], [30.0, 20.0, 5.0]),
    );
    let d: f64 = 5.5;
    let under = 21000.0 - (50.0 * d * d + 4.0 * d * d * d / 3.0);
    // int_{0.5}^{5.5} (100 s + 4 s^2) ds
    let stopped = 21000.0 - (50.0 * (d * d - 0.25) + 4.0 * (d * d * d - 0.125) / 3.0);
    assert!(rel(under, 19_265.666_666_666_668) < 1e-12, "{under}");
    assert!(rel(stopped, 19_278.333_333_333_332) < 1e-12, "{stopped}");
    let rims = [
        [30.0, 10.0, 10.0],
        [30.0, 30.0, 10.0],
        [15.0, 20.0, 10.0],
        [45.0, 20.0, 10.0],
    ]
    .map(|p| edge_at(&plate, p));
    for (what, got, want) in [
        ("stop", chamfer(&plate, &rims, d), stopped),
        ("cut under", chamfer_cut_under(&plate, &rims, d), under),
    ] {
        let got = got.unwrap_or_else(|err| panic!("{what}: {err:?}"));
        sound(&format!("pocket rim {what}"), &got);
        let v = vol(&got);
        assert!(rel(v, want) < 1e-9, "{what}: volume {v} against {want}");
    }
}

/// The bar's face through `e` whose outward normal is `n`.
fn face_of(b: &Brep, e: EdgeId, n: [f64; 3]) -> FaceId {
    let edge = b.edge(e).unwrap();
    edge.fins()
        .map(|f| f.face)
        .find(|&f| {
            scx_bodyq::outward_plane(b, f).is_ok_and(|p| {
                (p.outward.x - n[0]).abs() + (p.outward.y - n[1]).abs() + (p.outward.z - n[2]).abs()
                    < 1e-9
            })
        })
        .unwrap()
}

/// A two-distance chamfer of the bar: `a` along the step's top, `b` down the side. By default the
/// step's foot is kept, `20 * 3 b / 2` taken where `a` is longer than 3 (row PF7858). Stopped,
/// the riser keeps the triangle past x = 7, `20 b max(a - 3, 0)^2 / (2a)` (t2's figure); cut
/// under, the whole wedge goes. Swapped (a 2, b 4) the top's leg ends short of the riser and
/// both settings agree.
#[test]
fn the_stepped_bar_s_two_distance_chamfer_follows_the_setting() {
    let bar = stepped_bar();
    let e = edge_at(&bar, [10.0, 5.0, 10.0]);
    let top = face_of(&bar, e, [0.0, 1.0, 0.0]);
    for (a, b, kept, stopped, under) in [
        (4.0, 2.0, 1640.0, 1625.0, 1620.0),
        (2.0, 4.0, 1620.0, 1620.0, 1620.0),
    ] {
        let back = 20.0 * b * scx_num::fmath::powi(f64::max(a - 3.0, 0.0), 2) / (2.0 * a);
        assert!(rel(1700.0 - 10.0 * a * b + back, stopped) < 1e-15);
        assert!(rel(1700.0 - 10.0 * a * b, under) < 1e-15);
        assert!(rel(1700.0 - 10.0 * a.min(3.0) * b, kept) < 1e-15);
        let size = Size::Chamfer(Chamfer::Distances {
            first: mm(a),
            second: mm(b),
            along: top,
        });
        for (what, got, want) in [
            (
                "keep",
                blended_keeping(&bar, &[e], size.clone(), Section::Chord),
                kept,
            ),
            (
                "stop",
                blended_past(&bar, &[e], size.clone(), Section::Chord),
                stopped,
            ),
            (
                "cut under",
                blended_cut_under(&bar, &[e], size.clone(), Section::Chord),
                under,
            ),
        ] {
            let got = got.unwrap_or_else(|err| panic!("a {a} b {b} {what}: {err:?}"));
            sound(&format!("bar chamfer {a} x {b} {what}"), &got);
            let v = vol(&got);
            assert!(
                rel(v, want) < 1e-9,
                "a {a} b {b} {what}: volume {v} against {want}"
            );
        }
    }
}

/// An angle chamfer of the bar, 2 down the side at atan 2 to it: the top's setback is 4, the
/// two-distance chamfer's (4, 2) above, and it stops or cuts under the same way.
#[test]
fn the_stepped_bar_s_angle_chamfer_follows_the_setting() {
    let bar = stepped_bar();
    let e = edge_at(&bar, [10.0, 5.0, 10.0]);
    let side = face_of(&bar, e, [1.0, 0.0, 0.0]);
    let size = Size::Chamfer(Chamfer::DistanceAngle {
        distance: mm(2.0),
        angle: scx_num::fmath::atan(2.0),
        along: side,
    });
    for (what, got, want) in [
        (
            "stop",
            blended_keeping(&bar, &[e], size.clone(), Section::Chord),
            1625.0,
        ),
        (
            "cut under",
            blended_cut_under(&bar, &[e], size.clone(), Section::Chord),
            1620.0,
        ),
    ] {
        let got = got.unwrap_or_else(|err| panic!("{what}: {err:?}"));
        sound(&format!("bar angle chamfer {what}"), &got);
        let v = vol(&got);
        assert!(rel(v, want) < 1e-9, "{what}: volume {v} against {want}");
    }
}

/// The lens a round of `r` on the bar's edge stopped on the riser keeps under it, per unit
/// length: its circle about (10 - r, 5 - r) under the top for x in [10 - r, 7].
fn kept_lens(r: f64) -> f64 {
    let u = r - 3.0;
    if u <= 0.0 {
        return 0.0;
    }
    let primitive = 0.5 * u * (r * r - u * u).sqrt() + 0.5 * r * r * scx_num::fmath::asin(u / r);
    r * u - primitive
}

/// A chord-width round of the bar of width `4 sqrt 2` across the right angle is the round of 4
/// (setbacks 4): stopped it keeps the lens under the riser, cut under it takes the whole
/// corner, as the round of 4 does rolled past. By default the round of 4 keeps the riser's foot (row
/// PF7858): its ball, tangent to the side, passes through the foot, so by the length it
/// takes `3 sqrt 15` less the circle's area over 1 to 4. The width `w` typed keeps the foot and the
/// width: tangent `sqrt(w^2 - 9)` down the side, its ball has `r = w^2 / 6`.
#[test]
fn the_stepped_bar_s_chord_width_round_follows_the_setting() {
    let bar = stepped_bar();
    let e = edge_at(&bar, [10.0, 5.0, 10.0]);
    let r = 4.0;
    let corner = 20.0 * r * r * (1.0 - PI / 4.0);
    let stopped = 1700.0 - corner + 20.0 * kept_lens(r);
    let under = 1700.0 - corner;
    let size = Size::ChordWidth(mm(r * 2.0_f64.sqrt()));
    let radius = blended_past(&bar, &[e], Size::Radius(mm(r)), Section::Circle)
        .unwrap_or_else(|err| panic!("round: {err:?}"));
    assert!(rel(vol(&radius), stopped) < 1e-9, "round {}", vol(&radius));
    let under_arc =
        |h: f64| 0.5 * (h * (r * r - h * h).sqrt() + r * r * scx_num::fmath::asin(h / r));
    let kept = 1700.0 - 20.0 * (3.0 * 15.0_f64.sqrt() - (under_arc(r) - under_arc(1.0)));
    // `w^2 / 6` with `w^2 = 32`: down to `sqrt 23`, over `r - 3` to `r`
    let (wide, down) = (16.0 / 3.0, 23.0_f64.sqrt());
    let arc = |h: f64| {
        0.5 * (h * (wide * wide - h * h).sqrt() + wide * wide * scx_num::fmath::asin(h / wide))
    };
    let width_kept = 1700.0 - 20.0 * (3.0 * down - (arc(wide) - arc(wide - 3.0)));
    let radius = round(&bar, &[e], r).unwrap_or_else(|err| panic!("round kept: {err:?}"));
    sound("bar round kept", &radius);
    assert!(rel(vol(&radius), kept) < 1e-9, "kept {}", vol(&radius));
    for (what, got, want) in [
        (
            "keep",
            blended(&bar, &[e], size.clone(), Section::Circle),
            width_kept,
        ),
        (
            "stop",
            blended_past(&bar, &[e], size.clone(), Section::Circle),
            stopped,
        ),
        (
            "cut under",
            blended_cut_under(&bar, &[e], size.clone(), Section::Circle),
            under,
        ),
    ] {
        let got = got.unwrap_or_else(|err| panic!("{what}: {err:?}"));
        sound(&format!("bar chord-width round {what}"), &got);
        let v = vol(&got);
        assert!(rel(v, want) < 1e-9, "{what}: volume {v} against {want}");
    }
}

/// t2's 1218zz91: one reached footprint whether the wall touches the band's edge, stands a
/// little past it, or a boss crosses the edge's middle. On the bar, the chamfer of 3 meets the
/// riser at its foot (x = 7) and the chamfer of 2.99 stops 0.01 short: neither cuts under, and
/// both settings give the plain wedge. A boss 1.5 x 3 x 2 on the step (x 7.5 to 9), astride the
/// chamfer of 2's contact line (x = 8), at z 8 to 10, 9 to 11 and 10 to 12 across the edge's
/// middle: stopped it stands whole on its column, keeping the wedge's 1 under its foot
/// (`2 int_8^9 (x - 8) dx`), 1670 every time; cut under it overhangs the full wedge, 1669.
#[test]
fn a_touching_wall_a_small_gap_and_a_boss_across_the_middle_reach_one_footprint() {
    let bar = stepped_bar();
    let e = edge_at(&bar, [10.0, 5.0, 10.0]);
    for d in [3.0, 2.99] {
        let want = 1700.0 - 10.0 * d * d;
        for (what, got) in [
            ("stop", chamfer(&bar, &[e], d)),
            ("cut under", chamfer_cut_under(&bar, &[e], d)),
        ] {
            let got = got.unwrap_or_else(|err| panic!("d {d} {what}: {err:?}"));
            sound(&format!("bar chamfer {d} {what}"), &got);
            let v = vol(&got);
            assert!(
                rel(v, want) < 1e-9,
                "d {d} {what}: volume {v} against {want}"
            );
        }
    }
    for z in [8.0, 9.0, 10.0] {
        let part = union(&bar, &block([7.5, 5.0, z], [1.5, 3.0, 2.0]));
        let e = edge_at(&part, [10.0, 5.0, 1.0]);
        for (what, got, want) in [
            ("stop", chamfer(&part, &[e], 2.0), 1670.0),
            ("cut under", chamfer_cut_under(&part, &[e], 2.0), 1669.0),
        ] {
            let got = got.unwrap_or_else(|err| panic!("boss at z {z} {what}: {err:?}"));
            sound(&format!("bar boss at z {z} {what}"), &got);
            let v = vol(&got);
            assert!(
                rel(v, want) < 1e-9,
                "boss at z {z} {what}: volume {v} against {want}"
            );
        }
    }
}

/// A radius law on the bar's edge, 3.5 at z 0 to 4.5 at z 20 (cross-section circles of the
/// law's radius square to the edge): its band passes the step's 3 everywhere, so the riser's
/// foot is in it all along. Stopped it keeps the lens under the riser at each section, cut
/// under it takes each section's whole corner: `1700 - (1 - pi / 4) int r^2 dz` (1630.9697)
/// and that plus `int lens(r) dz` (1631.9751), by Simpson's rule over the edge. Never less
/// than the cut under figure: below it the round cuts into the riser.
#[test]
fn the_stepped_bar_s_radius_law_follows_the_setting() {
    use scx_blend::EdgeLaw;
    use scx_surface::blend::{LawRound, Measure};
    let bar = stepped_bar();
    let e = edge_at(&bar, [10.0, 5.0, 10.0]);
    let from = crate::sc::vertex_at(&bar, [10.0, 5.0, 0.0]);
    let r = |z: f64| 3.5 + z / 20.0;
    let simpson = |f: &dyn Fn(f64) -> f64| {
        let n = 2000;
        let h = 20.0 / f64::from(n);
        let mut s = f(0.0) + f(20.0);
        for i in 1..n {
            let w = if i % 2 == 1 { 4.0 } else { 2.0 };
            s += w * f(h * f64::from(i));
        }
        s * h / 3.0
    };
    let under = 1700.0 - (1.0 - PI / 4.0) * simpson(&|z| r(z) * r(z));
    let stopped = under + simpson(&|z| kept_lens(r(z)));
    assert!((under - 1630.9697).abs() < 1e-4, "{under}");
    assert!((stopped - 1631.9751).abs() < 1e-4, "{stopped}");
    let law = || {
        Size::law(
            EdgeLaw::new(
                Measure::Radius,
                LawRound::CrossSection,
                &[mm(3.5), mm(4.5)],
                from,
            )
            .unwrap(),
        )
    };
    for (what, got, want) in [
        ("stop", blended(&bar, &[e], law(), Section::Circle), stopped),
        (
            "cut under",
            blended_cut_under(&bar, &[e], law(), Section::Circle),
            under,
        ),
    ] {
        let got = got.unwrap_or_else(|err| panic!("{what}: {err:?}"));
        sound(&format!("bar radius law {what}"), &got);
        let v = vol(&got);
        assert!(rel(v, want) < 1e-6, "{what}: volume {v} against {want}");
    }
}

/// The case `20515-chamfer-bore-edge-under-a-square-pocket-d2` #7 (t2's 1218zzAE acceptance:
/// both controls): the 40 x 40 x 6 plate less the 8 x 8 x 2 pocket about (20, 20) and the bore
/// r 2.5 through its floor (z = 4), `9472 - 25 pi`; the bore's floor edge chamfered 2 takes
/// the ring of the cone out to `R = 4.5`, `2 pi (R^3 / 6 - 3.125 R + 2.5^3 / 3)`. Cut under the
/// pocket's sides it takes the whole ring (9353.666676715, the case's own); stopped on the
/// sides carried down it keeps the ring past the half width 4 under them, `8 int_4^R (R - rho)
/// rho acos(4 / rho) drho` = 1.099434423 (9354.766111138, the pin's figure).
#[test]
fn a_bore_s_chamfer_under_a_square_pocket_follows_the_setting() {
    let plate = cut(
        &cut(
            &block([0.0; 3], [40.0, 40.0, 6.0]),
            &block([16.0, 16.0, 4.0], [8.0, 8.0, 2.0]),
        ),
        &crate::sc::cylinder([20.0, 20.0, -1.0], [0.0, 0.0, 1.0], 2.5, 8.0),
    );
    let base = 9472.0 - 25.0 * PI;
    assert!(rel(vol(&plate), base) < 1e-9, "plate {}", vol(&plate));
    let big_r: f64 = 4.5;
    let ring = 2.0 * PI * (big_r * big_r * big_r / 6.0 - 3.125 * big_r + 2.5 * 2.5 * 2.5 / 3.0);
    let under = base - ring;
    let stopped = under + 1.099_434_423;
    assert!(rel(under, 9_353.666_676_715) < 1e-12, "{under}");
    assert!(rel(stopped, 9_354.766_111_138) < 1e-11, "{stopped}");
    let e = edge_at(&plate, [22.5, 20.0, 4.0]);
    for (what, got, want) in [
        ("stop", chamfer(&plate, &[e], 2.0), stopped),
        ("cut under", chamfer_cut_under(&plate, &[e], 2.0), under),
    ] {
        let got = got.unwrap_or_else(|err| panic!("{what}: {err:?}"));
        sound(&format!("bore under a pocket {what}"), &got);
        let v = vol(&got);
        assert!(rel(v, want) < 1e-9, "{what}: volume {v} against {want}");
    }
}

/// t2's 1218zzCB reproducer: the stepped bar with its riser `h` high, one equal chamfer of 4
/// on the step's edge A (10, 5) and another edge in the same ask, B (7, h) on the riser
/// (the wall A's band reaches carries a pick of its own, far up) or C (3.5, h) at the end cap
/// z = 0 (a pick over the wall's region past the foot). Stopped, A takes 150 (`20 * 4^2 / 2`
/// less the triangle under the riser, `20 * 1^2 / 2`), B 160 (`20 * 4^2 / 2`), C 56
/// (`7 * 4^2 / 2`, its own prism along the 7 of the riser's top); neither meets A's. The
/// triangle under the riser is kept: (6.75, 4.875, 10) lies in it. Cut under, A takes 160.
#[test]
fn a_grouped_chamfer_stops_on_a_wall_another_pick_stands_on() {
    for h in [20.0, 40.0] {
        let bar = extrude_xy(
            polygon(&[
                [0.0, 0.0],
                [10.0, 0.0],
                [10.0, 5.0],
                [7.0, 5.0],
                [7.0, h],
                [0.0, h],
            ]),
            vec![],
            0.0,
            20.0,
        );
        let whole = 20.0 * (50.0 + 7.0 * (h - 5.0));
        let a = edge_at(&bar, [10.0, 5.0, 10.0]);
        let b = edge_at(&bar, [7.0, h, 10.0]);
        let c = edge_at(&bar, [3.5, h, 0.0]);
        for (name, other, taken) in [("A+B", b, 160.0), ("A+C", c, 56.0)] {
            for edges in [[a, other], [other, a]] {
                let at = format!("h {h} {name} {edges:?}");
                // unasked, a foot 3 from the edge is kept: `20 * 3 * 4 / 2`
                let got = chamfer(&bar, &edges, 4.0).unwrap_or_else(|e| panic!("{at} kept: {e:?}"));
                sound(&format!("{at} kept"), &got);
                let (v, kept) = (vol(&got), whole - 120.0 - taken);
                assert!(rel(v, kept) < 1e-9, "{at} kept: volume {v} against {kept}");
                let got = chamfer_past(&bar, &edges, 4.0).unwrap_or_else(|e| panic!("{at}: {e:?}"));
                sound(&at, &got);
                let stopped = whole - 150.0 - taken;
                let v = vol(&got);
                assert!(rel(v, stopped) < 1e-9, "{at}: volume {v} against {stopped}");
                assert_eq!(
                    classify(&got, [6.75, 4.875, 10.0]),
                    Where::Inside,
                    "{at}: the triangle under the riser is kept"
                );
                let got = chamfer_cut_under(&bar, &edges, 4.0)
                    .unwrap_or_else(|e| panic!("{at} cut under: {e:?}"));
                sound(&format!("{at} cut under"), &got);
                let under = whole - 160.0 - taken;
                let v = vol(&got);
                assert!(
                    rel(v, under) < 1e-9,
                    "{at} cut under: volume {v} against {under}"
                );
            }
        }
    }
}

/// t2's 1218zzCP: the bar of profile (X, 0) (10, 0) (10, 5) (7, 5) (7, 20) (X, 20) swept 20
/// along z, the step's edge A (10, 5) and the far bottom edge D (X, 0) chamfered 4 together.
/// The cuts are disjoint: A takes 150 stopped (`20 * 4^2 / 2` less the triangle under the
/// riser, `20 * 1^2 / 2`), D its whole 160, 310 in all, in both orders. The riser's column
/// past x = 7 reaches four sizes back to x = -9, over D's cut at X = -10 or -8: it must not
/// give D's cut back (it gave the triangle of legs 3 over 20, 90, back at X = -10: 6880 for
/// 6790). (-8, 1, 10) lies in D's cut, (6.75, 4.875, 10) in the triangle under the riser.
/// X = -14 puts D past the column, the control. Cut under, A takes its whole 160.
#[test]
fn a_column_under_a_wall_gives_back_no_other_pick_s_cut() {
    for x in [-10.0, -8.0, -14.0] {
        let bar = extrude_xy(
            polygon(&[
                [x, 0.0],
                [10.0, 0.0],
                [10.0, 5.0],
                [7.0, 5.0],
                [7.0, 20.0],
                [x, 20.0],
            ]),
            vec![],
            0.0,
            20.0,
        );
        let whole = 20.0 * (5.0 * (10.0 - x) + 15.0 * (7.0 - x));
        let a = edge_at(&bar, [10.0, 5.0, 10.0]);
        let d = edge_at(&bar, [x, 0.0, 10.0]);
        for edges in [[a, d], [d, a]] {
            let at = format!("X {x} {edges:?}");
            // unasked, a foot 3 from the edge is kept: `20 * 3 * 4 / 2`
            let got = chamfer(&bar, &edges, 4.0).unwrap_or_else(|e| panic!("{at} kept: {e:?}"));
            sound(&format!("{at} kept"), &got);
            let (v, kept) = (vol(&got), whole - 120.0 - 160.0);
            assert!(rel(v, kept) < 1e-9, "{at} kept: volume {v} against {kept}");
            let got = chamfer_past(&bar, &edges, 4.0).unwrap_or_else(|e| panic!("{at}: {e:?}"));
            sound(&at, &got);
            let stopped = whole - 310.0;
            let v = vol(&got);
            assert!(rel(v, stopped) < 1e-9, "{at}: volume {v} against {stopped}");
            assert_eq!(
                classify(&got, [x + 2.0, 1.0, 10.0]),
                Where::Outside,
                "{at}: D's cut is not given back"
            );
            assert_eq!(
                classify(&got, [6.75, 4.875, 10.0]),
                Where::Inside,
                "{at}: the triangle under the riser is kept"
            );
            let got = chamfer_cut_under(&bar, &edges, 4.0)
                .unwrap_or_else(|e| panic!("{at} cut under: {e:?}"));
            sound(&format!("{at} cut under"), &got);
            let under = whole - 320.0;
            let v = vol(&got);
            assert!(
                rel(v, under) < 1e-9,
                "{at} cut under: volume {v} against {under}"
            );
        }
    }
}

/// t2's 1218zzDN (1): the bar of [`a_column_under_a_wall_gives_back_no_other_pick_s_cut`] in
/// a frame turned off the world's axes (z along (1, 1, 1), x along (1, -1, 0)), the picks and
/// points taken through it. The cuts are disjoint, so the figures are the axis-aligned bar's:
/// A 150, D 160, 310 in both orders at X = -10 and -8. The world boxes of the 20-long edges
/// span 11.55 on each axis, so a band read as a world box met the riser's wall and foot boxes,
/// and D's cut was given back as A's (A+D removed 150, (-8, 1, 10) Inside); the band in its
/// edge's own frame holds only its cut.
#[test]
fn a_turned_bar_s_column_gives_back_no_other_pick_s_cut() {
    let f = frame([0.0; 3], [1.0, 1.0, 1.0], [1.0, -1.0, 0.0]);
    let at = |p: [f64; 3]| {
        let w = f.to_world(scx_num::vector3d::Point3::new(p[0], p[1], p[2]));
        [w.x, w.y, w.z]
    };
    for x in [-10.0, -8.0] {
        let bar = extrude_in(
            &f,
            polygon(&[
                [x, 0.0],
                [10.0, 0.0],
                [10.0, 5.0],
                [7.0, 5.0],
                [7.0, 20.0],
                [x, 20.0],
            ]),
            vec![],
            0.0,
            20.0,
        );
        let whole = 20.0 * (5.0 * (10.0 - x) + 15.0 * (7.0 - x));
        let a = edge_at(&bar, at([10.0, 5.0, 10.0]));
        let d = edge_at(&bar, at([x, 0.0, 10.0]));
        for edges in [[a, d], [d, a]] {
            let case = format!("turned X {x} {edges:?}");
            // unasked, a foot 3 from the edge is kept: `20 * 3 * 4 / 2`
            let got = chamfer(&bar, &edges, 4.0).unwrap_or_else(|e| panic!("{case} kept: {e:?}"));
            sound(&format!("{case} kept"), &got);
            let (v, kept) = (vol(&got), whole - 120.0 - 160.0);
            assert!(
                rel(v, kept) < 1e-9,
                "{case} kept: volume {v} against {kept}"
            );
            let got = chamfer_past(&bar, &edges, 4.0).unwrap_or_else(|e| panic!("{case}: {e:?}"));
            sound(&case, &got);
            let stopped = whole - 310.0;
            let v = vol(&got);
            assert!(
                rel(v, stopped) < 1e-9,
                "{case}: volume {v} against {stopped}"
            );
            assert_eq!(
                classify(&got, at([x + 2.0, 1.0, 10.0])),
                Where::Outside,
                "{case}: D's cut is not given back"
            );
            assert_eq!(
                classify(&got, at([6.75, 4.875, 10.0])),
                Where::Inside,
                "{case}: the triangle under the riser is kept"
            );
        }
    }
}

/// t2's 1218zzDN (2): two distinct walls. The profile (X,0) (10,0) (10,5) (7,5) (7,20)
/// (X-10,20) (X-10,3) (X,3) over z 0..20: A at (10, 5) runs into the riser x = 7 three past
/// it, D at (X, 0) into the overhang's underside y = 3 three above it. Each, chamfered 4 and
/// stopped, removes `20 (4^2 - 1^2) / 2` = 150, 300 together in both orders at X = -10, -8 and
/// -14 (the area is `325 - 20 X`). Each column's return must give back only its own pick's cut:
/// at X = -10 A's column (reaching four sizes back to x = -9) gave back D's triangle of legs 3
/// (90: 210 removed), at -8 all of D's cut (150), because D, stopped on a wall of its own, was
/// read as stopped on A's. (X+2, 1, 10) lies in D's cut; (6.75, 4.875, 10) under the riser and
/// (X+0.125, 3.25, 10) under the overhang are kept.
#[test]
fn two_picks_stopped_on_two_walls_each_keep_their_own_cut() {
    for x in [-10.0, -8.0, -14.0] {
        let bar = extrude_xy(
            polygon(&[
                [x, 0.0],
                [10.0, 0.0],
                [10.0, 5.0],
                [7.0, 5.0],
                [7.0, 20.0],
                [x - 10.0, 20.0],
                [x - 10.0, 3.0],
                [x, 3.0],
            ]),
            vec![],
            0.0,
            20.0,
        );
        let whole = 20.0 * (325.0 - 20.0 * x);
        let v0 = vol(&bar);
        assert!(
            rel(v0, whole) < 1e-12,
            "X {x}: the part {v0} against {whole}"
        );
        let a = edge_at(&bar, [10.0, 5.0, 10.0]);
        let d = edge_at(&bar, [x, 0.0, 10.0]);
        for edges in [[a, d], [d, a]] {
            let case = format!("two walls X {x} {edges:?}");
            // unasked, a foot 3 from the edge is kept: `20 * 3 * 4 / 2`
            let got = chamfer(&bar, &edges, 4.0).unwrap_or_else(|e| panic!("{case} kept: {e:?}"));
            sound(&format!("{case} kept"), &got);
            let (v, kept) = (vol(&got), whole - 120.0 - 120.0);
            assert!(
                rel(v, kept) < 1e-9,
                "{case} kept: volume {v} against {kept}"
            );
            let got = chamfer_past(&bar, &edges, 4.0).unwrap_or_else(|e| panic!("{case}: {e:?}"));
            sound(&case, &got);
            let stopped = whole - 300.0;
            let v = vol(&got);
            assert!(
                rel(v, stopped) < 1e-9,
                "{case}: volume {v} against {stopped}"
            );
            for (p, want, what) in [
                (
                    [x + 2.0, 1.0, 10.0],
                    Where::Outside,
                    "D's cut is not given back",
                ),
                (
                    [6.75, 4.875, 10.0],
                    Where::Inside,
                    "the triangle under the riser is kept",
                ),
                (
                    [x + 0.125, 3.25, 10.0],
                    Where::Inside,
                    "the triangle under the overhang is kept",
                ),
            ] {
                assert_eq!(classify(&got, p), want, "{case}: {what}");
            }
        }
    }
}

/// t2's 1218zzEQ: an oblique end carries D's cut past its edge. The bar of
/// [`a_column_under_a_wall_gives_back_no_other_pick_s_cut`] clipped to `z <= 8 + s (x - X)`
/// (a prism in the frame z -Y, x X, subtracted): D at (X, 0) now ends at z = 8, but its cut,
/// with u = x - X, takes `0 <= u <= 4, 0 <= y <= 4 - u, 0 <= z <= 8 + s u`, so
/// `int_0^4 (4 - u)(8 + s u) du = 64 + 32 s / 3` (256/3 at s 2), up to z = 8 + 4 s. A takes
/// 150 as before; the cuts are disjoint. Before, D's band ended a band's width past the
/// edge's end (z 12) and A's column, reaching back over D's cut, gave back the cut past it,
/// (8 - 4)^3 / 24 at s 2 ((X+3, 0.5, 13) Inside). Both singles, both orders, X -8 and -10 at
/// slope 2, X -6 at 1.5 (230). A alone keeps the riser's foot, 3 in (row PF7858), so it takes
/// `20 * 3 * 4 / 2`, and the same beside D, whose corners it does not share.
#[test]
fn an_oblique_end_s_cut_past_its_edge_is_not_given_back() {
    for (x, s) in [(-8.0, 2.0), (-10.0, 2.0), (-6.0, 1.5)] {
        let bar = extrude_xy(
            polygon(&[
                [x, 0.0],
                [10.0, 0.0],
                [10.0, 5.0],
                [7.0, 5.0],
                [7.0, 20.0],
                [x, 20.0],
            ]),
            vec![],
            0.0,
            20.0,
        );
        let f = frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
        let clip = extrude_in(
            &f,
            polygon(&[
                [x - 3.0, 8.0 - 3.0 * s],
                [x + 20.0, 8.0 + 20.0 * s],
                [x + 20.0, 100.0],
                [x - 3.0, 100.0],
            ]),
            vec![],
            -25.0,
            5.0,
        );
        let part = cut(&bar, &clip);
        let whole = vol(&part);
        let a = edge_at(&part, [10.0, 5.0, 10.0]);
        let d = edge_at(&part, [x, 0.0, 4.0]);
        let takes_d = 64.0 + 32.0 * s / 3.0;
        for (edges, takes) in [
            (vec![a], 120.0),
            (vec![d], takes_d),
            (vec![a, d], 120.0 + takes_d),
            (vec![d, a], 120.0 + takes_d),
        ] {
            let case = format!("oblique X {x} slope {s} {edges:?}");
            let got = chamfer(&part, &edges, 4.0).unwrap_or_else(|e| panic!("{case}: {e:?}"));
            sound(&case, &got);
            let v = whole - vol(&got);
            assert!(rel(v, takes) < 1e-9, "{case}: removes {v} against {takes}");
            if edges.contains(&d) {
                assert_eq!(
                    classify(&got, [x + 3.0, 0.5, 13.0 - 2.0 * (2.0 - s)]),
                    Where::Outside,
                    "{case}: D's cut past its edge is not given back"
                );
            }
        }
    }
}

/// Row `PF6714`: what a round stopped on a wall gives back under it does not depend on a second
/// wall beside it, square to the face or leaning: with and without the wall the takes differ by
/// the wall's width times `r t - (t sqrt(r^2 - t^2) + r^2 asin(t / r)) / 2`, `t` the round's
/// contact past the wall's foot; and the second wall alone gives back what lies inside its own
/// leaning front (row `PF6778`). solidcore cuts under the first wall where the second leans
/// (`bug:round-cuts-under-a-square-wall-beside-a-leaning-one`).
#[test]
fn a_wall_is_stopped_on_whatever_stands_beside_it() {
    let base = block([0.0; 3], [40.0, 30.0, 10.0]);
    let wall = block([5.0, 1.5, 10.0], [10.0, 8.5, 4.0]);
    // a wall over x 17..22 from the same line, its front's top at y = `top`
    let second = |top: f64| {
        let f = frame([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
        let side = polygon(&[[1.5, 10.0], [10.0, 10.0], [10.0, 14.0], [top, 14.0]]);
        extrude_in(&f, side, vec![], 17.0, 22.0)
    };
    for r in [2.0_f64, 3.0] {
        let t = r - 1.5;
        let chord = t * (r * r - t * t).sqrt();
        let back = 10.0 * (r * t - 0.5 * (chord + r * r * scx_num::fmath::asin(t / r)));
        for top in [1.5, 2.5, 0.8] {
            let what = format!("round {r} beside a wall to {top}");
            let one = union(&base, &second(top));
            let takes = |b: &Brep| {
                let got = round(b, &[edge_at(b, [16.0, 0.0, 10.0])], r).expect(&what);
                sound(&what, &got);
                vol(b) - vol(&got)
            };
            let (with, without) = (takes(&union(&one, &wall)), takes(&one));
            // the second wall's front carried on down, `slope` nearer the edge for each 1
            let slope = (top - 1.5) / 4.0;
            let under = kept_below(true, r, |t, y| {
                5.0 * (y - (1.5 - slope * t).max(0.0)).max(0.0)
            });
            let want = 40.0 * r * r * (1.0 - PI / 4.0) - under;
            assert!(
                (without - want).abs() < 1e-6,
                "{what}: {without} against {want}"
            );
            assert!(
                (without - with - back).abs() < 1e-8,
                "{what}: {without} less {with} against {back}"
            );
        }
    }
}

/// Row `PF6714`: the picked edge ends at x 20 on a wall B standing on it, and a wall A stands
/// 1.5 back from it. The blend ends on B in both settings, whether B runs on to the block's end
/// or is 3 long with the block's edge going on past it, which was not picked. Cut under A it
/// takes 20 of its section, `d^2 / 2` or `r^2 (1 - pi / 4)`; stopped on A, that less 10 of what
/// lies past A's foot. B leaning along the edge by 1 in 2 is met on its own plane: `d^3 / 12`
/// less of the chamfer. A free or run to the block's back, and the part turned in its plane.
/// (The box that took A away took B's foot with it: 46 and 121.5 for 40 and 90 beside the long
/// wall, 80 and 180 beside the short one, the edge past it chamfered too; and stopped, with A
/// run to the back, 44.75 and 110.25 for 38.75 and 78.75.)
#[test]
fn a_blend_beside_a_wall_ends_on_the_wall_its_edge_ends_on() {
    for turn in [0.0_f64, 0.4] {
        let (c, s) = (scx_num::fmath::cos(turn), scx_num::fmath::sin(turn));
        let at = |x: f64, y: f64, z: f64| [c * x - s * y, s * x + c * y, z];
        let slab = |x: [f64; 2], y: [f64; 2], z: [f64; 2]| {
            let f = frame([0.0; 3], [0.0, 0.0, 1.0], [c, s, 0.0]);
            let p = polygon(&[[x[0], y[0]], [x[1], y[0]], [x[1], y[1]], [x[0], y[1]]]);
            extrude_in(&f, p, vec![], z[0], z[1])
        };
        let base = slab([0.0, 40.0], [0.0, 30.0], [0.0, 10.0]);
        let leaning = {
            let f = frame([0.0; 3], [s, -c, 0.0], [c, s, 0.0]);
            let side = polygon(&[[20.0, 10.0], [40.0, 10.0], [40.0, 14.0], [22.0, 14.0]]);
            extrude_in(&f, side, vec![], -10.0, 0.0)
        };
        let ends = [
            ("long", slab([20.0, 40.0], [0.0, 10.0], [10.0, 14.0]), 0.0),
            ("short", slab([20.0, 23.0], [0.0, 10.0], [10.0, 14.0]), 0.0),
            ("leaning", leaning, 1.0),
        ];
        for (name, end, lean) in ends {
            for back in [10.0, 30.0] {
                let a = slab([5.0, 15.0], [1.5, back], [10.0, 14.0]);
                let b = union(&union(&base, &end), &a);
                let e = edge_at(&b, at(16.0, 0.0, 10.0));
                for d in [2.0_f64, 3.0] {
                    let t = d - 1.5;
                    let arc =
                        0.5 * (t * (d * d - t * t).sqrt() + d * d * scx_num::fmath::asin(t / d));
                    let chamfered = 10.0 * d * d - lean * d * d * d / 12.0;
                    let rounded = 20.0 * d * d * (1.0 - PI / 4.0);
                    let mut cases = vec![
                        ("chamfer under", chamfer_cut_under(&b, &[e], d), chamfered),
                        (
                            "chamfer stop",
                            chamfer(&b, &[e], d),
                            chamfered - 5.0 * t * t,
                        ),
                    ];
                    if lean == 0.0 {
                        let past = 10.0 * (d * t - arc);
                        cases.push(("round under", round_cut_under(&b, &[e], d), rounded));
                        cases.push(("round stop", round(&b, &[e], d), rounded - past));
                    }
                    for (how, got, want) in cases {
                        let what = format!("{how} {d}, {name}, A to {back}, turned {turn}");
                        let got = got.expect(&what);
                        sound(&what, &got);
                        let takes = vol(&b) - vol(&got);
                        assert!(
                            (takes - want).abs() < 1e-7,
                            "{what}: {takes} against {want}"
                        );
                    }
                }
            }
        }
    }
}

/// Row `PF6714`: as above with B's foot meeting the edge at an acute angle, 0.4 back along it for
/// each 1 in from it, so the face closes to a point there, and its far end on a wall C whose front
/// leans. That far end leaves B no column of its own, so A's box must still leave it standing:
/// the blend ends on B, `0.4 d^3 / 6` less of the chamfer and `0.4 r^3 (5 / 6 - pi / 4)` less of
/// the round. A free, or run to the block's back.
#[test]
fn a_blend_ends_on_a_leaning_foot_that_gets_no_column() {
    let base = block([0.0; 3], [40.0, 30.0, 10.0]);
    let top = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let end = polygon(&[[20.0, 0.0], [40.0, 0.0], [40.0, 11.0], [15.6, 11.0]]);
    let end = extrude_in(&top, end, vec![], 10.0, 14.0);
    let far = {
        let f = frame([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
        let side = polygon(&[[10.0, 10.0], [20.0, 10.0], [20.0, 14.0], [12.0, 14.0]]);
        extrude_in(&f, side, vec![], 14.0, 40.0)
    };
    let ends = union(&union(&base, &end), &far);
    for back in [8.0, 30.0] {
        let a = block([3.0, 1.5, 10.0], [10.0, back - 1.5, 4.0]);
        let b = union(&ends, &a);
        let e = edge_at(&b, [16.0, 0.0, 10.0]);
        for d in [2.0_f64, 3.0] {
            let t = d - 1.5;
            let arc = 0.5 * (t * (d * d - t * t).sqrt() + d * d * scx_num::fmath::asin(t / d));
            let chamfered = 10.0 * d * d - 0.4 * d * d * d / 6.0;
            let rounded =
                20.0 * d * d * (1.0 - PI / 4.0) - 0.4 * d * d * d * (5.0 / 6.0 - PI / 4.0);
            for (how, got, want) in [
                ("chamfer under", chamfer_cut_under(&b, &[e], d), chamfered),
                (
                    "chamfer stop",
                    chamfer(&b, &[e], d),
                    chamfered - 5.0 * t * t,
                ),
                ("round under", round_cut_under(&b, &[e], d), rounded),
                (
                    "round stop",
                    round(&b, &[e], d),
                    rounded - 10.0 * (d * t - arc),
                ),
            ] {
                let what = format!("{how} {d}, A to {back}");
                let got = got.expect(&what);
                sound(&what, &got);
                let takes = vol(&b) - vol(&got);
                assert!(
                    (takes - want).abs() < 1e-7,
                    "{what}: {takes} against {want}"
                );
            }
        }
    }
}

/// Rows `PF6714` and `PF6516`: as above with A's front leaning, `m` back for each 1 up, so A gets the
/// column of a leaning wall. Its box too leaves B standing: the blend ends on B. Stopped on A it
/// takes the chamfer's section less, over A's 10, the part of it past A's plane carried down,
/// `t^2 / (2 (1 - m))` with `t = d - 1.5`, free on the face as where it runs on to the block's
/// back (row `PF6778`, Brett D113).
#[test]
fn a_blend_beside_a_leaning_wall_ends_on_the_wall_its_edge_ends_on() {
    let base = union(
        &block([0.0; 3], [40.0, 30.0, 10.0]),
        &block([20.0, 0.0, 10.0], [20.0, 10.0, 4.0]),
    );
    let f = frame([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    let mut wrong = Vec::new();
    for m in [0.25, -0.25] {
        for back in [10.0, 30.0] {
            let side = polygon(&[
                [1.5, 10.0],
                [back, 10.0],
                [back, 14.0],
                [1.5 + 4.0 * m, 14.0],
            ]);
            let b = union(&base, &extrude_in(&f, side, vec![], 5.0, 15.0));
            let e = edge_at(&b, [16.0, 0.0, 10.0]);
            for d in [2.0_f64, 3.0] {
                let t = d - 1.5;
                let whole = 10.0 * d * d;
                for (how, got, want) in [
                    ("under", chamfer_cut_under(&b, &[e], d), whole),
                    (
                        "stop",
                        chamfer(&b, &[e], d),
                        whole - 5.0 * t * t / (1.0 - m),
                    ),
                ] {
                    let what = format!("{how} {d}, leaning {m}, A to {back}");
                    match got {
                        Err(why) => wrong.push(format!("{what}: {why:?}")),
                        Ok(got) => {
                            sound(&what, &got);
                            let takes = vol(&b) - vol(&got);
                            if (takes - want).abs() >= 1e-7 {
                                wrong.push(format!("{what}: {takes} against {want}"));
                            }
                        }
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// Rows `PF6714` and `PF6516`: a wall that leans along the picked edge, by 1 in 2 either way, and
/// ends it at x 20 ends the blend on its own plane in either setting, with no other wall beside:
/// the chamfer takes `10 d^2`, less `d^3 / 12` where the plane carried down comes in over it, that
/// much more where it goes away.
#[test]
fn a_leaning_wall_that_ends_the_edge_ends_the_blend_in_either_setting() {
    let base = block([0.0; 3], [40.0, 30.0, 10.0]);
    let f = frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    let mut wrong = Vec::new();
    for (lean, back) in [(1.0, 10.0), (1.0, 30.0), (-1.0, 10.0), (-1.0, 30.0)] {
        let side = polygon(&[
            [20.0, 10.0],
            [40.0, 10.0],
            [40.0, 14.0],
            [20.0 + 2.0 * lean, 14.0],
        ]);
        let b = union(&base, &extrude_in(&f, side, vec![], -back, 0.0));
        let e = edge_at(&b, [10.0, 0.0, 10.0]);
        for d in [2.0_f64, 3.0] {
            let want = 10.0 * d * d - lean * d * d * d / 12.0;
            for (how, got) in [
                ("under", chamfer_cut_under(&b, &[e], d)),
                ("stop", chamfer(&b, &[e], d)),
            ] {
                let what = format!("{how} {d}, leaning {lean}, {back} deep");
                match got {
                    Err(why) => wrong.push(format!("{what}: {why:?}")),
                    Ok(got) => {
                        sound(&what, &got);
                        let takes = vol(&b) - vol(&got);
                        if (takes - want).abs() >= 1e-7 {
                            wrong.push(format!("{what}: {takes} against {want}"));
                        }
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// Row `PF6714`: a leaning wall over x 20..30 ends the picked edge at x 20 and stops 1, 5 or 20
/// sizes short of the part's end, with the wall A over x 5..15 beside the edge: what the blend
/// would run on over past the wall is given back to the part's own end, however far that is (a box
/// 4 sizes past the wall's foot left the edge beyond it blended, which was not picked). The same
/// with the part the other way round, and at x 2000.
#[test]
fn a_leaning_end_wall_short_of_the_part_s_end_gives_back_all_past_it() {
    let f = frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    let mut wrong = Vec::new();
    for (sizes, lean, back, way, at) in [
        (1.0, 1.0, 30.0, 1.0, 0.0),
        (5.0, 1.0, 30.0, 1.0, 0.0),
        (5.0, 1.0, 10.0, 1.0, 0.0),
        (5.0, -1.0, 30.0, -1.0, 0.0),
        (20.0, -1.0, 30.0, 1.0, 0.0),
        (20.0, 1.0, 30.0, -1.0, 0.0),
        (20.0, 1.0, 30.0, 1.0, 2000.0),
    ] {
        for d in [2.0_f64, 3.0] {
            let long = 30.0 + sizes * d;
            // a box over x `a` to `b`, the part's own way along x
            let over = |a: f64, b: f64, y: [f64; 2], z: [f64; 2]| {
                let x = (at + way * a).min(at + way * b);
                block([x, y[0], z[0]], [b - a, y[1] - y[0], z[1] - z[0]])
            };
            let mut side = [
                [20.0, 10.0],
                [30.0, 10.0],
                [30.0, 14.0],
                [20.0 + 2.0 * lean, 14.0],
            ]
            .map(|[x, z]| [at + way * x, z]);
            if way < 0.0 {
                side.reverse();
            }
            let base = over(0.0, long, [0.0, 30.0], [0.0, 10.0]);
            let b = union(&base, &extrude_in(&f, polygon(&side), vec![], -10.0, 0.0));
            let b = union(&b, &over(5.0, 15.0, [1.5, back], [10.0, 14.0]));
            let e = edge_at(&b, [at + way * 16.0, 0.0, 10.0]);
            let t = d - 1.5;
            // the volumes are read about the origin, so more coarsely far from it
            let tol = f64::max(1e-7, 1e-9 * at);
            // over the 20 of the edge, less the end wall's lean, less A's 10 where it stops on A
            let flat = 10.0 * d * d - lean * d * d * d / 12.0;
            let rolled =
                20.0 * d * d * (1.0 - PI / 4.0) - 0.5 * lean * d * d * d * (5.0 / 6.0 - PI / 4.0);
            let chord = t * (d * d - t * t).sqrt();
            let on_a = 10.0 * (d * t - 0.5 * (chord + d * d * scx_num::fmath::asin(t / d)));
            for (how, got, want) in [
                ("chamfer under", chamfer_cut_under(&b, &[e], d), flat),
                ("chamfer stop", chamfer(&b, &[e], d), flat - 5.0 * t * t),
                ("round under", round_cut_under(&b, &[e], d), rolled),
                ("round stop", round(&b, &[e], d), rolled - on_a),
            ] {
                let what = format!(
                    "{how} {d}, {sizes} sizes short, leaning {lean}, A to {back}, way {way}, at {at}"
                );
                match got {
                    Err(why) => wrong.push(format!("{what}: {why:?}")),
                    Ok(got) => {
                        sound(&what, &got);
                        let takes = vol(&b) - vol(&got);
                        if (takes - want).abs() >= tol {
                            wrong.push(format!("{what}: {takes} against {want}"));
                        }
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// Row `PF6714`: as above with the end wall a ridge across the whole part, over x 20..26, so that its
/// far side stands on another face and its near side's foot is alone in its run. The box that takes
/// it away takes all of it, and the blend runs on over the edge past it: that is given back to
/// the part's end, 14 or 100 past the ridge. The near side leaning either way or square, the part
/// either way round. With the far edge picked too, the closed form or a refusal, never another body.
#[test]
fn a_ridge_across_the_part_that_ends_the_edge_keeps_the_edge_past_it() {
    let f = frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    let mut wrong = Vec::new();
    for (long, lean, back, way) in [
        (40.0, 1.0, 10.0, 1.0),
        (40.0, 1.0, 30.0, 1.0),
        (126.0, 1.0, 10.0, 1.0),
        (126.0, 1.0, 10.0, -1.0),
        (40.0, -1.0, 10.0, 1.0),
        (40.0, 0.0, 10.0, 1.0),
        (40.0, 0.0, 30.0, 1.0),
    ] {
        let over = |a: f64, b: f64, y: [f64; 2], z: [f64; 2]| {
            let x = (way * a).min(way * b);
            block([x, y[0], z[0]], [b - a, y[1] - y[0], z[1] - z[0]])
        };
        let mut side = [
            [20.0, 10.0],
            [26.0, 10.0],
            [26.0, 14.0],
            [20.0 + 2.0 * lean, 14.0],
        ]
        .map(|[x, z]| [way * x, z]);
        if way < 0.0 {
            side.reverse();
        }
        let base = over(0.0, long, [0.0, 30.0], [0.0, 10.0]);
        let b = union(&base, &extrude_in(&f, polygon(&side), vec![], -30.0, 0.0));
        let b = union(&b, &over(5.0, 15.0, [1.5, back], [10.0, 14.0]));
        let [near, far] = [16.0, 35.0].map(|x| edge_at(&b, [way * x, 0.0, 10.0]));
        for d in [2.0_f64, 3.0] {
            let t = d - 1.5;
            let flat = 10.0 * d * d - lean * d * d * d / 12.0;
            let rolled =
                20.0 * d * d * (1.0 - PI / 4.0) - 0.5 * lean * d * d * d * (5.0 / 6.0 - PI / 4.0);
            let chord = t * (d * d - t * t).sqrt();
            let on_a = 10.0 * (d * t - 0.5 * (chord + d * d * scx_num::fmath::asin(t / d)));
            for picks in [vec![near], vec![near, far], vec![far, near]] {
                let past = if picks.len() == 2 { long - 26.0 } else { 0.0 };
                let (cut, arc) = (past * d * d / 2.0, past * d * d * (1.0 - PI / 4.0));
                for (how, got, want) in [
                    (
                        "chamfer under",
                        chamfer_cut_under(&b, &picks, d),
                        flat + cut,
                    ),
                    (
                        "chamfer stop",
                        chamfer(&b, &picks, d),
                        flat - 5.0 * t * t + cut,
                    ),
                    ("round under", round_cut_under(&b, &picks, d), rolled + arc),
                    ("round stop", round(&b, &picks, d), rolled - on_a + arc),
                ] {
                    let what = format!(
                        "{how} {d}, {long} long, leaning {lean}, A to {back}, way {way}, {} picked",
                        picks.len()
                    );
                    match got {
                        // the far edge's own band lies in the box that takes the ridge away
                        Err(why)
                            if picks.len() == 2
                                && matches!(
                                    why,
                                    InsertError::TooLarge { .. } | InsertError::IntoMaterial { .. }
                                ) => {}
                        Err(why) => wrong.push(format!("{what}: {why:?}")),
                        Ok(got) => {
                            sound(&what, &got);
                            let takes = vol(&b) - vol(&got);
                            if (takes - want).abs() >= 1e-7 {
                                wrong.push(format!("{what}: {takes} against {want}"));
                            }
                        }
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// Row `PF4948`: the ridge square across the part and a wall standing 1.5 in from the edge, the
/// edges either side of the ridge chamfered together under the wall. It is not built, and names
/// the size whose rail stops short of the wall, which is built and takes both prisms.
#[test]
fn a_chamfer_not_cut_under_a_wall_names_the_size_short_of_it() {
    let b = union(
        &block([0.0; 3], [40.0, 30.0, 10.0]),
        &block([20.0, 0.0, 10.0], [6.0, 30.0, 4.0]),
    );
    let b = union(&b, &block([5.0, 1.5, 10.0], [10.0, 8.5, 4.0]));
    let picks = [16.0, 35.0].map(|x| edge_at(&b, [x, 0.0, 10.0]));
    for d in [2.0, 3.0] {
        let fits = match chamfer_cut_under(&b, &picks, d) {
            Err(InsertError::TooLarge { fits, .. }) => fits,
            got => panic!("{d}: {:?}", got.err()),
        };
        assert!((fits - 1.49).abs() < 1e-6, "{d}: {fits}");
        let done = chamfer_cut_under(&b, &picks, fits).unwrap();
        sound("short of the wall", &done);
        let takes = vol(&b) - vol(&done);
        assert!((takes - 34.0 * fits * fits / 2.0).abs() < 1e-7, "{takes}");
    }
}

/// Row `PF4948`: a chamfer cut under a wall 1.5 in from its edge, beside another edge that cannot
/// take the size: the rim of a rod of radius 1.8, or an edge with a closed bore just inside it.
/// Asked in either order the refusal is at that other edge, and never names the wall's 1.49. The
/// bore is refused where cavities are kept; by default the chamfer opens it (row `PF7217`), and
/// takes the bore's part before its face less.
#[test]
fn a_chamfer_cut_under_a_wall_takes_no_blame_for_another_edge() {
    let base = union(
        &block([0.0; 3], [100.0, 30.0, 10.0]),
        &block([5.0, 1.5, 10.0], [10.0, 8.5, 4.0]),
    );
    let rod = |o: [f64; 3], z: [f64; 3], x: [f64; 3], r: f64, h: f64| {
        let f = frame(o, z, x);
        with_cx(|cx| scx_make::cylinder(&f, mm(r), mm(h), cx).unwrap().body)
    };
    let (ex, ey, ez) = ([1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]);
    let standing = union(&base, &rod([60.0, 15.0, 10.0], ez, ex, 1.8, 5.0));
    let bored = cut(&base, &rod([40.0, 28.8, 8.8], ex, ey, 0.8, 20.0));
    let d = 3.0;
    for (b, at) in [
        (&standing, [61.8, 15.0, 15.0]),
        (&bored, [30.0, 30.0, 10.0]),
    ] {
        let (under, other) = (edge_at(b, [30.0, 0.0, 10.0]), edge_at(b, at));
        let alone = chamfer_cut_under(b, &[under], d).unwrap();
        assert!((vol(b) - vol(&alone) - 50.0 * d * d).abs() < 1e-7);
        for picks in [[under, other], [other, under]] {
            let ask = BlendAsk {
                edges: picks.to_vec(),
                size: Size::Chamfer(Chamfer::Equal(mm(d))),
                section: Section::Chord,
            };
            let opts = BlendOptions {
                wall_foot: WallFoot::CutUnder,
                voids: Voids::Keep,
                ..BlendOptions::default()
            };
            let why = with_cx(|cx| blend_with(b, &[ask], &opts, cx).map(drop)).unwrap_err();
            assert!(!matches!(why, InsertError::TooLarge { .. }), "{why:?}");
            let said = format!("{why:?}");
            assert!(said.contains(&format!("{other:?}")), "{said}");
            assert!(!said.contains(&format!("{under:?}")), "{said}");
        }
    }
    let picks = [[30.0, 0.0, 10.0], [30.0, 30.0, 10.0]].map(|p| edge_at(&bored, p));
    let open = chamfer_cut_under(&bored, &picks, d).unwrap();
    sound("the bore opened", &open);
    // the bore's axis is 1.2 in from both faces, this far before the chamfer's
    let (r, before): (f64, f64) = (0.8, (d - 2.4) / 2.0_f64.sqrt());
    let past = r * r * scx_num::fmath::acos(before / r) - before * (r * r - before * before).sqrt();
    let want = 100.0 * d * d - 20.0 * (PI * r * r - past);
    let took = vol(&bored) - vol(&open);
    assert!((took - want).abs() < 1e-6, "{took} vs {want}");
}

/// Row `PF6714`: a wall 3 long and 10 deep, square or its near side leaning, stands on the edge of a
/// block, the edge picked on both sides of it. Each blend ends on it, in either setting and pick
/// order: neither is run on under it, nor given back by the other's.
#[test]
fn an_edge_picked_on_both_sides_of_a_wall_is_blended_up_to_it() {
    let base = block([0.0; 3], [40.0, 30.0, 10.0]);
    let f = frame([0.0; 3], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    let mut wrong = Vec::new();
    for lean in [0.0, 1.0] {
        let side = polygon(&[
            [20.0, 10.0],
            [23.0, 10.0],
            [23.0, 14.0],
            [20.0 + 2.0 * lean, 14.0],
        ]);
        let b = union(&base, &extrude_in(&f, side, vec![], -10.0, 0.0));
        let [near, far] = [10.0, 30.0].map(|x| edge_at(&b, [x, 0.0, 10.0]));
        for d in [2.0_f64, 3.0] {
            let near_takes = 10.0 * d * d - lean * d * d * d / 12.0;
            for (picks, want) in [
                (vec![near], near_takes),
                (vec![near, far], near_takes + 8.5 * d * d),
                (vec![far, near], near_takes + 8.5 * d * d),
            ] {
                for (how, got) in [
                    ("under", chamfer_cut_under(&b, &picks, d)),
                    ("stop", chamfer(&b, &picks, d)),
                ] {
                    let what = format!("{how} {d}, leaning {lean}, {} picked", picks.len());
                    match got {
                        Err(why) => wrong.push(format!("{what}: {why:?}")),
                        Ok(got) => {
                            sound(&what, &got);
                            let takes = vol(&b) - vol(&got);
                            if (takes - want).abs() >= 1e-7 {
                                wrong.push(format!("{what}: {takes} against {want}"));
                            }
                        }
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// Row `PF7002`: a cylinder of radius 2.4 leaning 3 in 4 out of a block's top, its foot an ellipse
/// that starts 1.5 back from the edge. Its face's box dips
/// below the top, though the face does not, and the boss was passed over: the chamfer cut under it
/// with [`WallFoot::Stop`] asked. Stopped, the blend leaves what lies inside the cylinder carried
/// on below its foot (row `PF6778`, Brett D113): at each depth its section, the foot's ellipse
/// moved along the axis. Leaning back, chamfers 2 and 3 leave 0.725655 and 8.238269; its near side
/// touches the round of 3 at depth 1.2 and parts from it again, so rounds just either side of 3
/// are asked too: up to 3 what the sides hold below that is joined to the boss nowhere and goes, past
/// it the boss stands in one piece down to the round's end (row `PF9565`). Leaning back, out over the edge and along it, at the
/// edge's middle and off it, on a block square to the axes and turned in space. Cut under, a chamfer
/// takes all.
#[test]
fn a_blend_stops_under_a_leaning_cylinder() {
    let turned = frame([3.0, -2.0, 5.0], [0.36, 0.48, 0.8], [0.8, -0.6, 0.0]);
    let square = frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let mut wrong = Vec::new();
    for (place, f) in [("square", square), ("turned", turned)] {
        let [x, y, z]: [Vec3; 3] = [f.x().into(), f.y().into(), f.z().into()];
        let dir = |v: [f64; 3]| {
            let d = x * v[0] + y * v[1] + z * v[2];
            [d.x, d.y, d.z]
        };
        let at = |p: [f64; 3]| {
            let q = f.origin() + x * p[0] + y * p[1] + z * p[2];
            [q.x, q.y, q.z]
        };
        let base = extrude_in(&f, rect([0.0, 0.0], [40.0, 30.0]), vec![], 0.0, 10.0);
        // the axis's lean, the foot's middle, and its half widths along the edge and across it
        for (lean, [mx, my], [a, b]) in [
            ([0.0, 0.6], [20.0, 4.5], [2.4, 3.0]),
            ([0.0, 0.6], [11.0, 4.5], [2.4, 3.0]),
            ([0.0, -0.6], [20.0, 4.5], [2.4, 3.0]),
            ([0.6, 0.0], [20.0, 3.9], [3.0, 2.4]),
        ] {
            // turned in space, the one off the middle alone
            if place == "turned" && (mx, my) != (11.0, 4.5) {
                continue;
            }
            let axis = [lean[0], lean[1], 0.8];
            let from = at([mx - 3.0 * axis[0], my - 3.0 * axis[1], 10.0 - 3.0 * 0.8]);
            let boss = crate::sc::cylinder(from, dir(axis), 2.4, 11.0);
            let body = union(&base, &boss);
            let e = edge_at(&body, at([2.0, 0.0, 10.0]));
            for d in [2.0_f64, 2.9, 3.0, 3.1] {
                let within = |t: f64, y: f64| ellipse_within(my - t * lean[1] / 0.8, [a, b], y);
                let flat = kept_below(false, d, within);
                // the near side touches the round of 3 at 1.2 alone
                let rolled = if (lean, d) == ([0.0, 0.6], 3.0) {
                    kept_to(true, d, 1.2, within)
                } else {
                    kept_below(true, d, within)
                };
                if (lean, d) == ([0.0, 0.6], 3.0) {
                    assert!((flat - 8.238269).abs() < 1e-6, "{flat}");
                }
                let (chamfered, rounded) = (20.0 * d * d, 40.0 * d * d * (1.0 - PI / 4.0));
                let mut cases = vec![
                    ("chamfer stop", chamfer(&body, &[e], d), chamfered - flat),
                    ("round stop", round(&body, &[e], d), rounded - rolled),
                ];
                if place == "square" {
                    let under = chamfer_cut_under(&body, &[e], d);
                    cases.push(("chamfer under", under, chamfered));
                }
                for (how, got, want) in cases {
                    let what = format!("{how} {d}, leaning {lean:?} at {mx}, {place}");
                    match got {
                        Err(why) => wrong.push(format!("{what}: {why:?}")),
                        Ok(got) => {
                            sound(&what, &got);
                            let takes = vol(&body) - vol(&got);
                            if (takes - want).abs() >= 1e-6 {
                                wrong.push(format!("{what}: {takes} against {want}"));
                            }
                        }
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// Row `PF7002`: a post 6 square, 1.5 back from a block's edge, with an arm out over
/// the edge whose end hangs down to 1 below the block's top or 1 above it, its underside 6 wide.
/// The footprint's box, turned with the part, reaches 3 below that top. Stopped, a chamfer keeps the
/// same prism under the post in every case.
#[test]
fn a_boss_whose_arm_hangs_below_its_support_is_read_alike_however_the_part_is_turned() {
    let h = 0.5_f64.sqrt();
    let mut wrong = Vec::new();
    for hangs in [-1.0, 1.0] {
        for d in [2.0_f64, 3.0] {
            // the prism under the post, 6 long and past its side by `d - 1.5`, kept
            let want = 20.0 * d * d - 3.0 * (d - 1.5) * (d - 1.5);
            for (place, f) in [
                ("square", frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0])),
                ("turned", frame([0.0; 3], [h, 0.0, h], [0.0, -1.0, 0.0])),
            ] {
                let [x, y, z]: [Vec3; 3] = [f.x().into(), f.y().into(), f.z().into()];
                let at = |p: [f64; 3]| {
                    let q = f.origin() + x * p[0] + y * p[1] + z * p[2];
                    [q.x, q.y, q.z]
                };
                let base = extrude_in(&f, rect([0.0, 0.0], [40.0, 30.0]), vec![], 0.0, 10.0);
                let side = frame(at([17.0, 0.0, 10.0]), [x.x, x.y, x.z], [y.x, y.y, y.z]);
                let arm = polygon(&[
                    [1.5, -3.0],
                    [7.5, -3.0],
                    [7.5, 8.0],
                    [-9.0, 8.0],
                    [-9.0, hangs],
                    [-3.0, hangs],
                    [-3.0, 4.0],
                    [1.5, 4.0],
                ]);
                let body = union(&base, &extrude_in(&side, arm, vec![], 0.0, 6.0));
                let e = edge_at(&body, at([2.0, 0.0, 10.0]));
                let what = format!("chamfer {d}, the arm to {hangs}, {place}");
                match chamfer(&body, &[e], d) {
                    Err(why) => wrong.push(format!("{what}: {why:?}")),
                    Ok(got) => {
                        sound(&what, &got);
                        let takes = vol(&body) - vol(&got);
                        if (takes - want).abs() >= 1e-6 {
                            wrong.push(format!("{what}: {takes} against {want}"));
                        }
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// A boss 10 long over x 15..25 and `y` from `foot[0]` to `foot[1]` on the block 40 x 30 x 10, 4
/// high, its front and back leaning by `lean` for each 1 up.
fn leaning_lug(foot: [f64; 2], [front, back]: [f64; 2]) -> Brep {
    let f = frame([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    let side = polygon(&[
        [foot[0], 10.0],
        [foot[1], 10.0],
        [foot[1] + 4.0 * back, 14.0],
        [foot[0] + 4.0 * front, 14.0],
    ]);
    extrude_in(&f, side, vec![], 15.0, 25.0)
}

/// Row `PF6778` (Brett, D113): a lug's leaning sides go on below its foot on their own planes, for
/// rounds and chamfers, whether the blend's line on the top runs into the foot (4) or passes behind
/// it (5, 8). solidcore changes there from the lug's own sides to straight down
/// (at a lean of 1 in 10 a round just past the foot's back keeps 10.8 for 11.5). A lug leaning 3 in
/// 4 out over the edge leaves 6.428571 of a chamfer 3 over a foot from 1.5 to 7.5. Cut under, a
/// chamfer whose line runs into the foot takes all.
#[test]
fn a_leaning_lug_s_sides_go_on_below_its_foot() {
    let base = block([0.0; 3], [40.0, 30.0, 10.0]);
    let mut wrong = Vec::new();
    for (foot, lean, sizes) in [
        ([1.5, 4.5], [0.1, 0.1], &[3.0, 4.4, 4.6, 8.0][..]),
        ([1.5, 4.5], [-0.1, -0.1], &[3.0, 4.4, 4.6, 8.0][..]),
        ([1.5, 7.5], [-0.75, -0.75], &[3.0][..]),
        ([1.5, 4.5], [0.75, 0.75], &[3.0, 8.0][..]),
        // both sides drawn in towards the top, as a drafted lug's
        ([1.5, 4.5], [0.1, -0.1], &[3.0, 8.0][..]),
        // and widening towards it, the sides meeting 15 below the foot
        ([1.5, 4.5], [-0.1, 0.1], &[3.0, 8.0][..]),
    ] {
        let b = union(&base, &leaning_lug(foot, lean));
        let e = edge_at(&b, [20.0, 0.0, 10.0]);
        for &d in sizes {
            let within = |t: f64, y: f64| {
                let (near, far) = (foot[0] - lean[0] * t, foot[1] - lean[1] * t);
                10.0 * (y.min(far) - near.max(0.0)).max(0.0)
            };
            for (how, got, whole, rolled) in [
                ("chamfer", chamfer(&b, &[e], d), 20.0 * d * d, false),
                (
                    "round",
                    round(&b, &[e], d),
                    40.0 * d * d * (1.0 - PI / 4.0),
                    true,
                ),
            ] {
                let what = format!("{how} {d}, a lug on {foot:?} leaning {lean:?}");
                match got {
                    // `4.5 - 0.75 t` is out of the block's front 6 down, and the chamfer 8: nothing
                    // is left that the lug stands on (row PF8065)
                    Err(InsertError::Kept {
                        cause: KeepError::SupportTaken { .. },
                        ..
                    }) if !rolled && (lean, d) == ([0.75, 0.75], 8.0) => {}
                    Err(why) => wrong.push(format!("{what}: {why:?}")),
                    Ok(_) if !rolled && (lean, d) == ([0.75, 0.75], 8.0) => {
                        wrong.push(format!("{what}: built, the lug loose"));
                    }
                    Ok(got) => {
                        sound(&what, &got);
                        // the lug's near side touches the round of 3 along a line, 1.2 down: what
                        // it holds below is joined to the lug nowhere (row PF9565)
                        let kept = if rolled && (lean[0], d) == (0.75, 3.0) {
                            kept_to(true, d, 1.2, within)
                        } else {
                            kept_below(rolled, d, within)
                        };
                        let (takes, want) = (vol(&b) - vol(&got), whole - kept);
                        if (takes - want).abs() >= 1e-5 {
                            wrong.push(format!("{what}: {takes} against {want}"));
                        }
                    }
                }
            }
        }
        let got = chamfer_cut_under(&b, &[e], 3.0).unwrap();
        assert!((vol(&b) - vol(&got) - 180.0).abs() < 1e-7);
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// Row `PF6778`: a boss drawn in 1 in 4 on all four sides keeps the frustum its sides bound below
/// it, and a cone widening upwards whose sides meet at their apex within the round's cut is refused,
/// naming its side.
#[test]
fn a_drafted_boss_s_sides_go_on_and_sides_that_meet_first_are_refused() {
    let base = block([0.0; 3], [40.0, 30.0, 20.0]);
    // x along the edge and y up, so z towards it
    let across = frame([20.0, 4.0, 20.0], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0]);
    let trapeze = || polygon(&[[-3.0, -1.0], [3.0, -1.0], [2.0, 3.0], [-2.0, 3.0]]);
    let turned = frame([0.0, 4.0, 20.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    let one = extrude_in(&across, trapeze(), vec![], -5.0, 5.0);
    let two = extrude_in(&turned, trapeze(), vec![], 10.0, 30.0);
    let boss = common(&one, &two);
    let b = union(&base, &boss);
    let e = edge_at(&b, [20.0, 0.0, 20.0]);
    // half widths 2.75 at the top, a quarter more for each 1 down
    let within = |t: f64, y: f64| {
        let half = 2.75 + 0.25 * t;
        2.0 * half * (y.min(4.0 + half) - (4.0 - half).max(0.0)).max(0.0)
    };
    for (rolled, got, whole) in [
        (true, round(&b, &[e], 7.5), 40.0 * 56.25 * (1.0 - PI / 4.0)),
        (false, chamfer(&b, &[e], 7.5), 20.0 * 56.25),
    ] {
        let got = got.unwrap();
        sound("drafted", &got);
        let (takes, want) = (vol(&b) - vol(&got), whole - kept_below(rolled, 7.5, within));
        assert!((takes - want).abs() < 1e-5, "{takes} against {want}");
    }

    // 2 at its foot, 6 at its top 1 up
    let up = frame([20.0, 4.0, 20.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let cone = with_cx(|cx| {
        scx_make::cone(&up, [mm(2.0), mm(6.0)], mm(1.0), cx)
            .unwrap()
            .body
    });
    // the apex 0.5 down, where the round of 8 is 1.07 deep
    let b = union(&base, &cone);
    match round(&b, &[edge_at(&b, [20.0, 0.0, 20.0])], 8.0) {
        Err(InsertError::Kept {
            cause: KeepError::SidesDoNotClose { sides, why, .. },
            ..
        }) => assert_eq!((sides.len(), why), (1, None)),
        other => panic!("{:?}", other.map(|b| vol(&b))),
    }
}

/// Row `PF6778`: a boss with flat sides and round ends, tangent to each other, leaning 3 in 4 back
/// or out over the edge, goes on below its foot on all four.
#[test]
fn a_leaning_boss_with_round_ends_goes_on_below_its_foot() {
    let base = block([0.0; 3], [40.0, 30.0, 10.0]);
    for lean in [0.6, -0.6] {
        let axis = [0.0, lean, 0.8];
        let from = [20.0, 4.5 - 3.0 * lean, 10.0 - 3.0 * 0.8];
        let outline = vec![
            line([-3.0, -2.4], [3.0, -2.4]),
            arc([3.0, 0.0], 2.4, -PI / 2.0, PI),
            line([3.0, 2.4], [-3.0, 2.4]),
            arc([-3.0, 0.0], 2.4, PI / 2.0, PI),
        ];
        let boss = extrude_in(
            &frame(from, axis, [1.0, 0.0, 0.0]),
            outline,
            vec![],
            0.0,
            11.0,
        );
        let b = union(&base, &boss);
        let e = edge_at(&b, [20.0, 0.0, 10.0]);
        let within = |t: f64, y: f64| {
            let c = 4.5 - t * lean / 0.8;
            let flat = 6.0 * (y.min(c + 3.0) - (c - 3.0).max(0.0)).max(0.0);
            ellipse_within(c, [2.4, 3.0], y) + flat
        };
        for (rolled, got, whole) in [
            (false, chamfer(&b, &[e], 3.0), 180.0),
            (true, round(&b, &[e], 2.5), 250.0 * (1.0 - PI / 4.0)),
        ] {
            let got = got.unwrap();
            sound("round ends", &got);
            let d = if rolled { 2.5 } else { 3.0 };
            let (takes, want) = (vol(&b) - vol(&got), whole - kept_below(rolled, d, within));
            assert!(
                (takes - want).abs() < 1e-5,
                "{lean} {d}: {takes} against {want}"
            );
        }
    }
}

/// Row `PF6778`: a post 2 deep and 40 high whose front or back leans 4e-6 for each 1 up, four zones
/// over the 10 a chamfer of 12 runs below it and sixteen over its height, on a block away from the
/// origin. Read over the foot's own depth it passed for upright, and the prism on its foot shaved
/// up to 0.032 off it. It keeps its whole material above the top, and below it what lies inside its
/// sides carried on.
#[test]
fn a_tall_post_that_leans_a_little_loses_nothing() {
    let at = [300.0, -200.0, 100.0];
    let base = block(at, [40.0, 30.0, 14.0]);
    let above = block([0.0, -500.0, 114.0], [900.0, 900.0, 100.0]);
    let mut wrong = Vec::new();
    for lean in [
        [4e-6, 0.0],
        [-4e-6, 0.0],
        [0.0, 4e-6],
        [0.0, -4e-6],
        [4e-6, 4e-6],
        [-4e-6, -4e-6],
    ] {
        let f = frame([at[0], at[1], 114.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
        let side = polygon(&[
            [1.5, 0.0],
            [3.5, 0.0],
            [3.5 + 40.0 * lean[1], 40.0],
            [1.5 + 40.0 * lean[0], 40.0],
        ]);
        let b = union(&base, &extrude_in(&f, side, vec![], 15.0, 25.0));
        let e = edge_at(&b, [at[0] + 2.0, at[1], 114.0]);
        let within = |t: f64, y: f64| {
            let (near, far) = (1.5 - lean[0] * t, 3.5 - lean[1] * t);
            10.0 * (y.min(far) - near).max(0.0)
        };
        for (what, got, whole, rolled) in [
            ("chamfer", chamfer(&b, &[e], 12.0), 20.0 * 144.0, false),
            (
                "round",
                round(&b, &[e], 12.0),
                40.0 * 144.0 * (1.0 - PI / 4.0),
                true,
            ),
        ] {
            let got = match got {
                Ok(got) => got,
                Err(why) => {
                    wrong.push(format!("{what}, leaning {lean:?}: {why:?}"));
                    continue;
                }
            };
            sound(what, &got);
            let (stands, stood) = (vol(&common(&got, &above)), vol(&common(&b, &above)));
            if (stands - stood).abs() >= 1e-6 {
                wrong.push(format!("{what}, leaning {lean:?}: {stands} of {stood}"));
            }
            let (takes, want) = (
                vol(&b) - vol(&got),
                whole - kept_below(rolled, 12.0, within),
            );
            if (takes - want).abs() >= 1e-5 {
                wrong.push(format!("{what}, leaning {lean:?}: {takes} against {want}"));
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// Row `PF6778`: a lug leaning back 45 degrees, its foot 5 to 8 behind the edge, so its sides carried
/// on run forward and out of the block's front under a chamfer of 7. A slot in the top in front of
/// it, 2.5 to 3.5 behind the edge and deeper than the chamfer, crosses what lies between them. Where
/// it is wider than the lug it parts that: the piece the lug stands on stays, the one past the slot
/// goes as it does anywhere else along the edge. Where a web 4 wide is left in the slot's middle the
/// two are one piece and both stay. A chamfer of 9 passes behind the foot and leaves the lug nothing to
/// stand on: refused (row `PF8065`).
#[test]
fn a_slot_before_a_boss_parts_what_stays_from_what_goes() {
    let f = frame([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
    let side = polygon(&[[5.0, 14.0], [8.0, 14.0], [12.0, 18.0], [9.0, 18.0]]);
    let lug = extrude_in(&f, side, vec![], 15.0, 25.0);
    let slot = |from: f64, to: f64| block([from, 2.5, 6.0], [to - from, 1.0, 8.0]);
    let whole = block([0.0; 3], [40.0, 30.0, 14.0]);
    // the chamfer takes `y + t < 7` at depth t, the slots 4 of that for each 1 along the edge
    let parted = cut(&whole, &slot(10.0, 30.0));
    let webbed = cut(&cut(&whole, &slot(10.0, 18.0)), &slot(22.0, 30.0));
    // of that inside the lug's sides, `5 - t < y < 8 - t`: 5 behind the slot, 2 across it, 5 before it
    for (part, slotted, stays, past) in [
        (parted, 20.0, 50.0, Where::Outside),
        (webbed, 16.0, 50.0 + 4.0 * 2.0 + 50.0, Where::Inside),
    ] {
        let b = union(&part, &lug);
        let edge = edge_at(&b, [2.0, 0.0, 14.0]);
        let loose = chamfer(&b, &[edge], 9.0);
        assert!(
            matches!(
                loose,
                Err(InsertError::Kept {
                    cause: KeepError::SupportTaken { .. },
                    ..
                })
            ),
            "{:?}",
            loose.map(|b| b.lumps().count())
        );
        let got = chamfer(&b, &[edge], 7.0).unwrap();
        assert_eq!(got.lumps().count(), 1);
        sound("slotted", &got);
        let (takes, want) = (vol(&b) - vol(&got), 20.0 * 49.0 - 4.0 * slotted - stays);
        assert!((takes - want).abs() < 1e-6, "{takes} against {want}");
        // behind the slot, and before it
        assert_eq!(classify(&got, [20.5, 4.5, 12.0]), Where::Inside);
        assert_eq!(classify(&got, [20.5, 1.0, 9.0]), past);
    }
}

/// Row `PF6778`: a leaning tube whose bore ends on the block's top keeps what lies under the bore
/// too, as an upright one does: its bore's wall is no side to carry on below its floor.
#[test]
fn a_leaning_tube_keeps_what_lies_under_its_bore() {
    let base = block([0.0; 3], [40.0, 30.0, 14.0]);
    let above = block([0.0, -20.0, 14.0], [40.0, 60.0, 4.0]);
    for lean in [0.0, 0.1, -0.1] {
        let l = (1.0_f64 + lean * lean).sqrt();
        let rod = |r: f64| {
            let from = [20.0, 5.0 - 6.0 * lean, 8.0];
            let rod = crate::sc::cylinder(from, [0.0, lean / l, 1.0 / l], r, 16.0);
            common(&rod, &above)
        };
        let b = union(&base, &cut(&rod(3.0), &rod(2.0)));
        let e = edge_at(&b, [2.0, 0.0, 14.0]);
        for d in [5.0, 9.0] {
            let within = |t: f64, y: f64| ellipse_within(5.0 - lean * t, [3.0, 3.0 * l], y);
            for (got, whole, rolled) in [
                (chamfer(&b, &[e], d), 20.0 * d * d, false),
                (round(&b, &[e], d), 40.0 * d * d * (1.0 - PI / 4.0), true),
            ] {
                let got = got.unwrap();
                sound("tube", &got);
                let (takes, want) = (vol(&b) - vol(&got), whole - kept_below(rolled, d, within));
                assert!(
                    (takes - want).abs() < 1e-5,
                    "{lean} {d} {rolled}: {takes} against {want}"
                );
            }
        }
    }
}

/// Rows `PF6593`, `PF6714`: a wall A beside the edge, and the edge ending at x 20 on a wall B whose
/// foot meets it at an acute angle (0.4 back for each 1 in), so B has its own column and the box
/// that takes B away runs on to the block's far end. A third wall C stands in that far stretch,
/// 30 past B or near it, back from the block's edge or flush with it: it is neither the blend's nor in
/// its way, so the take is what it is without C, and the block under C, the edge past B (not
/// picked) and C stay. Alone and with the far edge picked too, in either order.
#[test]
fn a_wall_past_the_one_the_edge_ends_on_is_left_as_it_is() {
    let base = block([0.0; 3], [80.0, 30.0, 10.0]);
    let end = extrude_xy(
        polygon(&[[20.0, 0.0], [23.0, 0.0], [24.0, 10.0], [16.0, 10.0]]),
        vec![],
        10.0,
        14.0,
    );
    let mut wrong = Vec::new();
    let past = [
        ("none", None),
        ("back", Some(block([50.0, 1.5, 10.0], [4.0, 8.5, 4.0]))),
        ("flush", Some(block([50.0, 0.0, 10.0], [4.0, 10.0, 4.0]))),
        ("near", Some(block([26.0, 1.5, 10.0], [4.0, 8.5, 4.0]))),
        (
            "leaning",
            Some({
                let f = frame([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]);
                let side = polygon(&[[1.5, 10.0], [10.0, 10.0], [10.0, 14.0], [2.5, 14.0]]);
                extrude_in(&f, side, vec![], 50.0, 54.0)
            }),
        ),
    ];
    for back in [8.0, 30.0] {
        let a = block([5.0, 1.5, 10.0], [10.0, back - 1.5, 4.0]);
        let beside = union(&union(&base, &end), &a);
        for (name, c) in &past {
            let b = c
                .as_ref()
                .map_or_else(|| beside.clone(), |c| union(&beside, c));
            let e = edge_at(&b, [16.0, 0.0, 10.0]);
            let mut asked = vec![(vec![e], 0.0)];
            if back < 30.0 {
                let far = edge_at(&b, [40.0, 30.0, 10.0]);
                asked.push((vec![e, far], 80.0));
                asked.push((vec![far, e], 80.0));
            }
            for (picks, more) in asked {
                for d in [2.0_f64, 3.0] {
                    let t = d - 1.5;
                    let arc =
                        0.5 * (t * (d * d - t * t).sqrt() + d * d * scx_num::fmath::asin(t / d));
                    let corner = d * d * (1.0 - PI / 4.0);
                    let chamfered = (20.0 + more) * d * d / 2.0 - 0.4 * d * d * d / 6.0;
                    let rounded = (20.0 + more) * corner - 0.4 * d * d * d * (5.0 / 6.0 - PI / 4.0);
                    for (how, got, want) in [
                        ("chamfer under", chamfer_cut_under(&b, &picks, d), chamfered),
                        (
                            "chamfer stop",
                            chamfer(&b, &picks, d),
                            chamfered - 5.0 * t * t,
                        ),
                        ("round under", round_cut_under(&b, &picks, d), rounded),
                        (
                            "round stop",
                            round(&b, &picks, d),
                            rounded - 10.0 * (d * t - arc),
                        ),
                    ] {
                        let what =
                            format!("{how} {d}, {} picked, A to {back}, C {name}", picks.len());
                        let got = match got {
                            Ok(got) => got,
                            Err(why) => {
                                wrong.push(format!("{what}: {why:?}"));
                                continue;
                            }
                        };
                        sound(&what, &got);
                        let takes = vol(&b) - vol(&got);
                        if (takes - want).abs() >= 1e-7 {
                            wrong.push(format!("{what}: {takes} against {want}"));
                            continue;
                        }
                        for p in [[52.0, 0.1, 9.9], [28.0, 0.1, 9.9], [40.0, 0.1, 9.9]] {
                            assert_ne!(classify(&got, p), Where::Outside, "{what}: {p:?}");
                        }
                        if c.is_some() && *name != "near" {
                            assert_ne!(classify(&got, [52.0, 5.0, 13.0]), Where::Outside, "{what}");
                        }
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{} wrong: {wrong:#?}", wrong.len());
}
