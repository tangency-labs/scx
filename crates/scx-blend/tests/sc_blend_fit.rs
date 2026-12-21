// Written for solidcorex. Apache-2.0.
//! SolidCraft's blend-fit tests (`crates/engine/src/tests/blend_fit.rs`, row PF3018) as scx
//! library tests: a round or chamfer too large for its faces is refused naming the largest
//! size that fits, and the edge-contact and ordinary rounds of a rib take their closed-form
//! sections. Each test names its SolidCraft test; the app's sessions become the same bodies
//! built with scx's makers and Booleans, its picks the edges through the same points.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::cast_precision_loss
)]

use core::f64::consts::PI;

use scx_blend::fit_search::{FIT_CANDIDATES, FitRefusal, fit_step, largest_that_fits};
use scx_blend::{BlendAsk, BlendOptions, Chamfer, InsertError, NamedFit, Size, blend_with};
use scx_brep::{Brep, EdgeId};
use scx_num::fmath;
use scx_planar::{Segment, Sense};
use scx_surface::blend::Section;

use crate::sc::{
    block, chain, chamfer, circle, cut, edge_at, edges_at, extrude_in, extrude_xy, frame, mm, p2,
    polygon, rect, refused, revolve_in, round, round_chain, sound, union, vol, with_cx,
};

/// The size a too-large refusal names.
fn fits(e: &InsertError) -> f64 {
    match e {
        InsertError::TooLarge { fits, .. } => *fits,
        other => panic!("not refused as too large: {other:?}"),
    }
}

/// A 20 x 20 plate, 2 thick (z from -2 to 0), with a rib 2 wide (x) and `h` high across it,
/// its ends flush with the plate's (SolidCraft's `rib_on_plate`, a join).
fn rib_on_plate(h: f64) -> Brep {
    let plate = extrude_xy(rect([-10.0, -10.0], [10.0, 10.0]), vec![], -2.0, 0.0);
    let rib = extrude_xy(rect([-1.0, -10.0], [1.0, 10.0]), vec![], 0.0, h);
    union(&plate, &rib)
}

/// What the edge-contact round adds per edge and mm of a wall `h` high at radius `r`: the
/// section between the wall, the floor and the circle of radius r tangent to the floor through
/// the wall's top edge (SolidCraft's `edge_contact_section`, the issue's closed form).
fn edge_contact_section(r: f64, h: f64) -> f64 {
    let c = (r * r - (r - h) * (r - h)).sqrt();
    r * c - (c * (r - h) + r * r * fmath::asin(c / r)) / 2.0
}

/// The round's section over x in `[x0, x1]` from the wall (SolidCraft's `section_between`).
fn section_between(r: f64, h: f64, x0: f64, x1: f64) -> f64 {
    let c = (r * r - (r - h) * (r - h)).sqrt();
    let n = 200_000;
    (0..n)
        .map(|i| {
            let x = x0 + (x1 - x0) * (f64::from(i) + 0.5) / f64::from(n);
            if x >= c {
                0.0
            } else {
                r - (r * r - (c - x) * (c - x)).sqrt()
            }
        })
        .sum::<f64>()
        * (x1 - x0)
        / f64::from(n)
}

/// What the ordinary round adds per mm where the faces meet at `alpha` (radians, in the air).
fn ordinary_section(r: f64, alpha: f64) -> f64 {
    r * r * (1.0 / fmath::tan(alpha / 2.0) - (PI - alpha) / 2.0)
}

/// The rib's picked foot edges rounded at `r`, the picks alone (SolidCraft's `concave_round`).
fn concave_round(b: &Brep, picks: &[[f64; 3]], r: f64) -> Brep {
    round(b, &edges_at(b, picks), r).unwrap_or_else(|e| panic!("R {r}: {e:?}"))
}

/// The frame of a sketch on the plane through `(0, 10, 0)` with x along world x and y along
/// world z: its extrusion runs along -y.
fn side_frame() -> scx_num::frame::Frame {
    frame([0.0, 10.0, 0.0], [0.0, -1.0, 0.0], [1.0, 0.0, 0.0])
}

/// `blend_fit.rs::a_round_past_a_full_round_is_refused_naming_the_largest_that_fits_and_its_edge`:
/// #199's bar, 14 x 6 x 10, its four upright edges rounded past a full round of its 6 mm ends.
/// SolidCraft expected a refusal naming 3 mm and the edge; rule B (row `PF3326`, the owner's
/// ruling 12-14, re-truthed on purpose, docs/12 `equal-crossing-rounds-built-a-and-b`) builds
/// each end's `A ∩ B`, a pointed arch, Full-clean.
#[test]
fn a_round_past_a_full_round_builds_a_and_b() {
    let bar = block([14.0, 0.0, 0.0], [14.0, 6.0, 10.0]);
    let uprights = edges_at(
        &bar,
        &[
            [14.0, 0.0, 5.0],
            [28.0, 0.0, 5.0],
            [14.0, 6.0, 5.0],
            [28.0, 6.0, 5.0],
        ],
    );
    for r in [3.001, 3.5] {
        let b = round(&bar, &uprights, r).unwrap_or_else(|e| panic!("{r}: {e:?}"));
        sound("past a full round", &b);
        let want = 840.0 - 2.0 * 10.0 * crate::x::crossing_corners(r, 6.0);
        assert!((vol(&b) - want).abs() < 1e-8, "{r}: {} vs {want}", vol(&b));
    }
}

/// `blend_fit.rs::a_wall_as_high_as_the_radius_gets_the_round_tangent_to_both_faces`: a wall
/// as high as the radius is rounded tangent to both faces, adding `(1 - pi/4) r^2` per mm.
#[test]
fn a_wall_as_high_as_the_radius_gets_the_round_tangent_to_both_faces() {
    let b = concave_round(
        &rib_on_plate(1.0),
        &[[1.0, 0.0, 0.0], [-1.0, 0.0, 0.0]],
        1.0,
    );
    let want = 840.0 + 40.0 * (1.0 - PI / 4.0);
    assert!((vol(&b) - want).abs() < 1e-6, "{} vs {want}", vol(&b));
}

/// `blend_fit.rs::an_equal_chamfer_wider_than_its_wall_is_refused_naming_the_largest_that_fits`
/// (#12906): a window 30 wide cut through a wall 3 thick; the chamfer of the window's top edge
/// runs across the window's top face, as wide as the wall, so 3 mm fits and more is refused
/// naming it. The size it names builds. SolidCraft names a size in `[3, 3.01)`: its kernel
/// refuses the chamfer with no size, and the application's search (the pin's
/// `fit_search::largest_that_fits`, building candidates on a grid of three significant
/// digits) climbs to 3. scx refuses naming the faces' fit (row PF3024, the pin's
/// `largest_size_on_its_faces`): the wall's 3, the window's top face used up exactly (row
/// PF6138: no fit margin off a bound that builds); the search over built candidates (row
/// PF4351) is the next test's.
#[test]
fn an_equal_chamfer_wider_than_its_wall_is_refused_naming_the_largest_that_fits() {
    let wall = block([0.0; 3], [100.0, 3.0, 180.0]);
    let b = cut(&wall, &block([35.0, -1.0, 15.0], [30.0, 5.0, 150.0]));
    assert!((vol(&b) - 40500.0).abs() < 1e-6, "{}", vol(&b));
    let edge = [edge_at(&b, [50.0, 0.0, 165.0])];
    let mut named = 0.0;
    for d in [4.0, 8.0] {
        named = fits(&refused(chamfer(&b, &edge, d)));
        assert!((named - 3.0).abs() < 1e-9, "{d}: {named}");
    }
    let c = chamfer(&b, &edge, named).unwrap_or_else(|e| panic!("{named}: {e:?}"));
    sound("fits", &c);
}

/// The same window chamfer reduced to fit as SolidCraft reduces it (row PF4351, the pin's
/// `fit_search::largest_that_fits` from `kernel-solidcore`'s `chamfer_max_why`): the search
/// over built chamfers, led by the refusal's 2.99, ends on a size in SolidCraft's `[3, 3.01)`,
/// the next size of its grid refused.
#[test]
fn an_equal_chamfer_wider_than_its_wall_reduced_to_fit_builds_in_the_app_s_range() {
    let wall = block([0.0; 3], [100.0, 3.0, 180.0]);
    let b = cut(&wall, &block([35.0, -1.0, 15.0], [30.0, 5.0, 150.0]));
    let edge = [edge_at(&b, [50.0, 0.0, 165.0])];
    let asked = 8.0;
    let ask = |edges: &[EdgeId], d: f64| BlendAsk {
        edges: edges.to_vec(),
        size: Size::Chamfer(Chamfer::Equal(mm(d))),
        section: Section::Chord,
    };
    let hint = fits(&refused(chamfer(&b, &edge, asked)));
    let opts = BlendOptions {
        named_fit: NamedFit::Estimated,
        ..BlendOptions::default()
    };
    let search = largest_that_fits(
        asked,
        Some(hint),
        FIT_CANDIDATES,
        |d| with_cx(|cx| blend_with(&b, &[ask(&edge, d)], &opts, cx)).map(|m| m.done.body),
        FitRefusal::of,
    )
    .unwrap();
    let (d, c) = search.found.unwrap();
    assert!((3.0..3.01).contains(&d), "{d} in {} tries", search.tried);
    sound("reduced", &c);
    let past = with_cx(|cx| blend_with(&b, &[ask(&edge, d + fit_step(asked))], &opts, cx));
    assert!(past.is_err(), "{d} + a step builds");
}

/// `blend_fit.rs::blends_crossing_each_other_are_refused_naming_the_largest_that_fits`: a rib
/// 4 wide; blends of its two top edges meet in its top's middle at 2 mm. SolidCraft expected a
/// refusal past that naming 2 mm; rule B (rows `PF3326` rounds, `PF3953` chamfers, re-truthed
/// on purpose 12-14, docs/12 `equal-crossing-rounds-built-a-and-b`) builds the two blends'
/// `A ∩ B` at 3: a ridge (chamfers) or a crease (rounds) along the top's middle, Full-clean.
#[test]
fn blends_crossing_each_other_build_a_and_b() {
    let b = block([0.0; 3], [40.0, 4.0, 20.0]);
    let edges = edges_at(&b, &[[20.0, 0.0, 20.0], [20.0, 4.0, 20.0]]);
    let c = chamfer(&b, &edges, 3.0).unwrap_or_else(|e| panic!("chamfer: {e:?}"));
    sound("chamfer 3", &c);
    let want = 3200.0 - 40.0 * crate::x::crossing_chamfers(3.0, 4.0);
    assert!(
        (vol(&c) - want).abs() < 1e-8,
        "chamfer: {} vs {want}",
        vol(&c)
    );
    let r = round(&b, &edges, 3.0).unwrap_or_else(|e| panic!("round: {e:?}"));
    sound("round 3", &r);
    let want = 3200.0 - 40.0 * crate::x::crossing_corners(3.0, 4.0);
    assert!(
        (vol(&r) - want).abs() < 1e-8,
        "round: {} vs {want}",
        vol(&r)
    );
}

/// The volume both chamfers of size `d` would take at the plate's corner by the hole at
/// (-17, -11): the integral over the top face of the lesser of the two depths, the outline's
/// `d` less the distance in from the outline and the hole's mitred `d` less the hole's L-inf
/// distance (midpoint rule, 400 x 400 over the corner square; within 2e-7 of the limit).
fn corner_overlap(d: f64) -> f64 {
    let (cx, cy, r) = (-17.1, -11.1, 4.0);
    let (x0, x1, y0, y1) = (-21.1, -18.6, -15.1, -12.6);
    let n = 400;
    let (dx, dy) = ((x1 - x0) / f64::from(n), (y1 - y0) / f64::from(n));
    let mut sum = 0.0;
    for i in 0..n {
        let x = x0 + (f64::from(i) + 0.5) * dx;
        for j in 0..n {
            let y = y0 + (f64::from(j) + 0.5) * dy;
            let rr = fmath::hypot(x - cx, y - cy);
            if x < cx && y < cy && rr > r {
                continue;
            }
            let outline = if x < cx && y < cy {
                r - rr
            } else {
                (x + 21.1).min(y + 15.1)
            };
            let hole = (-18.6 - x).max(-12.6 - y);
            sum += (d - outline).min(d - hole).max(0.0);
        }
    }
    sum * dx * dy
}

/// `blend_fit.rs::chamfering_a_plate_and_a_hole_by_its_round_corner_too_far_names_the_largest_that_fits`
/// (#15984): a 42.2 x 30.2 plate 4 thick with R4 corners and two 3.2 mm square holes, one by
/// a corner, its outline and both holes' top edges chamfered together. The corner hole's
/// mitred chamfer and the outline's meet at `d = (4 - 1.5 sqrt 2) / (1 + sqrt 2) = 0.77818`.
/// SolidCraft refuses 0.8 naming that; scx builds it with the two meeting in a ridge (truth:
/// the closed form plus the material both take, integrated). 0.778 takes the closed form off.
#[test]
fn chamfering_a_plate_and_a_hole_by_its_round_corner_too_far_names_the_largest_that_fits() {
    let (hx, hy, r) = (21.1, 15.1, 4.0);
    let corner = |cx: f64, cy: f64, a0: f64| {
        let (s, e) = (a0, a0 + PI / 2.0);
        Segment::arc(
            p2(cx, cy),
            p2(cx + r * fmath::cos(s), cy + r * fmath::sin(s)),
            p2(cx + r * fmath::cos(e), cy + r * fmath::sin(e)),
            Sense::Forward,
        )
    };
    let (ix, iy) = (hx - r, hy - r);
    let outline = vec![
        Segment::line(p2(-ix, -hy), p2(ix, -hy)),
        corner(ix, -iy, -PI / 2.0),
        Segment::line(p2(hx, -iy), p2(hx, iy)),
        corner(ix, iy, 0.0),
        Segment::line(p2(ix, hy), p2(-ix, hy)),
        corner(-ix, iy, PI / 2.0),
        Segment::line(p2(-hx, iy), p2(-hx, -iy)),
        corner(-ix, -iy, PI),
    ];
    for neighbour in [[-8.5, -11.0], [-17.0, -5.5]] {
        let mut picks = vec![
            [0.0, -hy, 4.0],
            [hx, 0.0, 4.0],
            [0.0, hy, 4.0],
            [-hx, 0.0, 4.0],
        ];
        let c = 19.928_427;
        picks.extend(
            [[c, -c + 6.0], [c, c - 6.0], [-c, c - 6.0], [-c, -c + 6.0]].map(|[x, y]| [x, y, 4.0]),
        );
        let mut holes = Vec::new();
        for [x, y] in [[-17.0, -11.0], neighbour] {
            holes.push(rect([x - 1.6, y - 1.6], [x + 1.6, y + 1.6]));
            picks.extend(
                [[x, y - 1.6], [x - 1.6, y], [x, y + 1.6], [x + 1.6, y]].map(|[x, y]| [x, y, 4.0]),
            );
        }
        let b = extrude_xy(outline.clone(), holes, 0.0, 4.0);
        let plate = (42.2 * 30.2 - (4.0 - PI) * 16.0 - 2.0 * 3.2 * 3.2) * 4.0;
        assert!((vol(&b) - plate).abs() < 1e-6, "{neighbour:?}: {}", vol(&b));
        let limit = (4.0 - 1.5 * 2.0f64.sqrt()) / (1.0 + 2.0f64.sqrt());
        let perimeter = 2.0 * (42.2 + 30.2) - 32.0 + 8.0 * PI;
        let edges = edges_at(&b, &picks);
        // SolidCraft refuses 0.8 naming 0.7781. scx builds it: the two chamfers meet in a
        // ridge, the body sound, and only the material both would take is taken once.
        let d = 0.8;
        let over = chamfer(&b, &edges, d).unwrap_or_else(|e| panic!("{neighbour:?}: {e:?}"));
        sound("past the meeting", &over);
        let naive = plate
            - (perimeter * d * d / 2.0 - PI * d * d * d / 3.0)
            - 2.0 * (12.8 * d * d / 2.0 + 4.0 * d * d * d / 3.0);
        let extra = vol(&over) - naive;
        let both = corner_overlap(d);
        assert!(
            both > 1e-5 && (extra - both).abs() < 2e-6,
            "{neighbour:?}: {extra} vs {both}"
        );
        assert!(limit < d);
        let d = 0.778;
        let done = chamfer(&b, &edges, d).unwrap_or_else(|e| panic!("{neighbour:?}: {e:?}"));
        let outline_off = perimeter * d * d / 2.0 - PI * d * d * d / 3.0;
        let hole_off = 12.8 * d * d / 2.0 + 4.0 * d * d * d / 3.0;
        let want = plate - outline_off - 2.0 * hole_off;
        assert!(
            (vol(&done) - want).abs() < 1e-6 * want,
            "{neighbour:?}: {} vs {want}",
            vol(&done)
        );
    }
}

/// `blend_fit.rs::edge_contact_round_between_curved_ends`: a ring (radius 13 to 14, 2 thick)
/// with a tab 1 high over 0.8 rad across it, radial side walls, its ends on the ring's own
/// cylinders. The edge-contact round on one wall is cut by those cylinders: the integral over
/// its section of the ring's length at each distance from the wall's plane.
#[test]
fn edge_contact_round_between_curved_ends() {
    let (r, h) = (1.02_f64, 1.0_f64);
    let ring = extrude_xy(
        vec![Segment::circle(p2(0.0, 0.0), 14.0, Sense::Forward)],
        vec![vec![Segment::circle(p2(0.0, 0.0), 13.0, Sense::Reversed)]],
        -2.0,
        0.0,
    );
    let (c4, s4) = (fmath::cos(0.4), fmath::sin(0.4));
    let at = |rho: f64, s: f64| p2(rho * c4, s * rho * s4);
    let tab = vec![
        Segment::arc(p2(0.0, 0.0), at(13.0, 1.0), at(13.0, -1.0), Sense::Reversed),
        Segment::line(at(13.0, -1.0), at(14.0, -1.0)),
        Segment::arc(p2(0.0, 0.0), at(14.0, -1.0), at(14.0, 1.0), Sense::Forward),
        Segment::line(at(14.0, 1.0), at(13.0, 1.0)),
    ];
    let joined = union(&ring, &extrude_xy(tab, vec![], 0.0, h));
    let before = vol(&joined);
    let b = concave_round(&joined, &[[13.5 * c4, 13.5 * s4, 0.0]], r);
    let c = (r * r - (r - h) * (r - h)).sqrt();
    let prim = |rho: f64, x: f64| {
        0.5 * (x * (rho * rho - x * x).sqrt() + rho * rho * fmath::asin(x / rho))
    };
    let n = 20000;
    let added: f64 = (0..n)
        .map(|i| {
            let z = h * (f64::from(i) + 0.5) / f64::from(n);
            let w = c - (r * r - (r - z) * (r - z)).sqrt();
            prim(14.0, w) - prim(13.0, w)
        })
        .sum::<f64>()
        * h
        / f64::from(n);
    let got = vol(&b) - before;
    assert!((got - added).abs() < 1e-5, "{got} vs {added}");
    sound("round", &b);
}

/// The rib on the plate with a slot cut through the plate (SolidCraft's `cut_through`).
fn rib_with_slot(h: f64, a: [f64; 2], b: [f64; 2]) -> Brep {
    cut(&rib_on_plate(h), &extrude_xy(rect(a, b), vec![], -5.0, 0.0))
}

/// `blend_fit.rs::edge_contact_round_is_cut_by_a_slot_and_a_partial_hole`: a slot through the
/// plate across the round's reach removes the round's section beyond the slot's near side
/// over the slot's 2 mm.
#[test]
fn edge_contact_round_is_cut_by_a_slot_and_a_partial_hole() {
    let (r, h) = (1.25_f64, 1.0_f64);
    let c = (r * r - (r - h) * (r - h)).sqrt();
    for (a, b, near) in [
        ([1.2, 5.0], [3.0, 7.0], 0.2),
        ([1.5, -3.0], [4.0, -1.0], 0.5),
    ] {
        let s = rib_with_slot(h, a, b);
        let before = vol(&s);
        let done = concave_round(&s, &[[1.0, 0.0, 0.0]], r);
        let want = 20.0 * edge_contact_section(r, h) - 2.0 * section_between(r, h, near, c);
        assert!(
            (vol(&done) - before - want).abs() < 2e-3,
            "{near}: {} vs {want}",
            vol(&done) - before
        );
    }
}

/// `blend_fit.rs::edge_contact_round_on_a_single_wall_adds_the_circle_section`: a single wall,
/// the radius just over its height and well over it.
#[test]
fn edge_contact_round_on_a_single_wall_adds_the_circle_section() {
    for r in [1.02, 1.25, 2.0, 5.0] {
        let b = concave_round(&rib_on_plate(1.0), &[[1.0, 0.0, 0.0]], r);
        let want = 840.0 + 20.0 * edge_contact_section(r, 1.0);
        assert!(
            (vol(&b) - want).abs() < 1e-6,
            "R {r}: {} vs {want}",
            vol(&b)
        );
        sound(&format!("R {r}"), &b);
    }
}

/// `blend_fit.rs::edge_contact_round_on_both_edges_of_a_rib`: both edges of a rib in one
/// fillet are `840 + 2 * 20 * 0.3079642 = 852.3185690`, with or without the tangent chain.
#[test]
fn edge_contact_round_on_both_edges_of_a_rib() {
    let rib = rib_on_plate(1.0);
    let picks = [[1.0, 0.0, 0.0], [-1.0, 0.0, 0.0]];
    let got = vol(&concave_round(&rib, &picks, 1.25));
    assert!((got - 852.318_569_0).abs() < 1e-6, "{got}");
    assert!((got - (840.0 + 40.0 * edge_contact_section(1.25, 1.0))).abs() < 1e-9);
    let chained = round_chain(&rib, &picks, 1.25).unwrap();
    assert!((vol(&chained) - got).abs() < 1e-9, "{}", vol(&chained));
}

/// `blend_fit.rs::edge_contact_round_under_a_curved_top_face`: a rib whose top is a cylinder
/// about its length, bulging 0.2 over the chord of 2, its top edges straight: the round meets
/// the top edge, so the section is the same circle's.
#[test]
fn edge_contact_round_under_a_curved_top_face() {
    let (h, sag, r) = (1.0_f64, 0.2_f64, 1.25_f64);
    let plate = extrude_xy(rect([-10.0, -10.0], [10.0, 10.0]), vec![], -2.0, 0.0);
    let rc = (1.0 + sag * sag) / (2.0 * sag);
    let zc = h + sag - rc;
    let section = vec![
        Segment::line(p2(-1.0, 0.0), p2(1.0, 0.0)),
        Segment::line(p2(1.0, 0.0), p2(1.0, h)),
        Segment::arc(p2(0.0, zc), p2(1.0, h), p2(-1.0, h), Sense::Forward),
        Segment::line(p2(-1.0, h), p2(-1.0, 0.0)),
    ];
    let joined = union(
        &plate,
        &extrude_in(&side_frame(), section, vec![], 0.0, 20.0),
    );
    let segment = rc * rc * fmath::acos((rc - sag) / rc) - (rc - sag);
    let rib = (2.0 * h + segment) * 20.0;
    assert!(
        (vol(&joined) - (800.0 + rib)).abs() < 1e-6,
        "{} vs {}",
        vol(&joined),
        800.0 + rib
    );
    let b = concave_round(&joined, &[[1.0, 0.0, 0.0], [-1.0, 0.0, 0.0]], r);
    let want = vol(&joined) + 40.0 * edge_contact_section(r, h);
    assert!((vol(&b) - want).abs() < 1e-6, "{} vs {want}", vol(&b));
}

/// `blend_fit.rs::oversized_fillet_reports_smlib_fit_size_that_applies_cleanly` (#10849): an
/// oversized round named its largest fitting radius in the refusal, and that radius builds.
/// The 14 x 6 x 10 bar's four uprights fit 3 (the full round); the 80 x 15 x 20 bar's two
/// uprights on its 15 mm end fit just below 7.5. Rule B (row `PF3326`, the owner's ruling
/// 12-14, re-truthed on purpose, docs/12 `equal-crossing-rounds-built-a-and-b`) builds the
/// oversized asks (3.5, 10) as each end's `A ∩ B` instead, Full-clean; the old fits still
/// build as before.
#[test]
fn oversized_rounds_past_half_an_end_build_a_and_b_and_the_old_fits_build() {
    let bar = block([14.0, 0.0, 0.0], [14.0, 6.0, 10.0]);
    let uprights = edges_at(
        &bar,
        &[
            [14.0, 0.0, 5.0],
            [28.0, 0.0, 5.0],
            [14.0, 6.0, 5.0],
            [28.0, 6.0, 5.0],
        ],
    );
    let over = round(&bar, &uprights, 3.5).unwrap_or_else(|e| panic!("3.5: {e:?}"));
    sound("3.5", &over);
    let want = 840.0 - 2.0 * 10.0 * crate::x::crossing_corners(3.5, 6.0);
    assert!(
        (vol(&over) - want).abs() < 1e-8,
        "3.5: {} vs {want}",
        vol(&over)
    );
    let fit = 3.0;
    let full = round(&bar, &uprights, fit).unwrap_or_else(|e| panic!("{fit}: {e:?}"));
    let want = 840.0 - (4.0 - PI) * 9.0 * 10.0;
    assert!(
        (vol(&full) - want).abs() / want < 2e-4,
        "{} vs {want}",
        vol(&full)
    );

    let bar = block([0.0; 3], [80.0, 15.0, 20.0]);
    let ends = edges_at(&bar, &[[80.0, 0.0, 10.0], [80.0, 15.0, 10.0]]);
    let over = round(&bar, &ends, 10.0).unwrap_or_else(|e| panic!("10: {e:?}"));
    sound("10", &over);
    let want = 24000.0 - 20.0 * crate::x::crossing_corners(10.0, 15.0);
    assert!(
        (vol(&over) - want).abs() < 1e-7,
        "10: {} vs {want}",
        vol(&over)
    );
    let fit = 7.5;
    let done = round(&bar, &ends, fit).unwrap_or_else(|e| panic!("{fit}: {e:?}"));
    // the two quarter rounds' corners off the end: (4 - pi) fit^2 / 4 each, over 20
    let want = 24000.0 - 2.0 * (4.0 - PI) / 4.0 * fit * fit * 20.0;
    assert!(
        (vol(&done) - want).abs() < 1e-6 * want,
        "{} vs {want}",
        vol(&done)
    );
}

/// A shaft along x (radius 4 for x in [0, 6], radius 2 for x in [-8, 0]) with a flat cutting
/// away everything below y = -d (SolidCraft's `flatted_shaft`). The revolve's seam is at +z.
fn flatted_shaft(d: Option<f64>) -> Brep {
    // the profile in (radius along world z, axis along world x); the frame's y is world x
    let f = frame([0.0; 3], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]);
    let shaft = revolve_in(
        &f,
        polygon(&[
            [0.0, 6.0],
            [4.0, 6.0],
            [4.0, 0.0],
            [2.0, 0.0],
            [2.0, -8.0],
            [0.0, -8.0],
        ]),
    );
    match d {
        Some(d) => cut(&shaft, &block([-9.0, -5.0, -5.0], [16.0, 5.0 - d, 10.0])),
        None => shaft,
    }
}

/// `blend_fit.rs::the_default_round_on_a_circle_split_by_a_flat_matches_the_closed_form_table`:
/// the round of the shoulder's inside corner circle (radius 2, opened by the flat) at 0.6,
/// with the tangent chain, matches the issue's closed-form table in every row.
#[test]
fn the_default_round_on_a_circle_split_by_a_flat_matches_the_closed_form_table() {
    let rows = [
        (None, 403.159_751_6),
        (Some(1.0), 279.847_524_5),
        (Some(1.5), 315.124_776_1),
        (Some(1.8), 333.687_001_2),
        (Some(1.88), 338.122_500_4),
        (Some(1.9), 339.184_922_1),
        (Some(1.95), 341.740_333_7),
    ];
    for (d, want) in rows {
        let b = flatted_shaft(d);
        for pick in [[0.0, 2.0, 0.0], [0.0, 0.0, 2.0]] {
            let done = round_chain(&b, &[pick], 0.6)
                .unwrap_or_else(|e| panic!("d {d:?} pick {pick:?}: {e:?}"));
            let got = vol(&done);
            assert!(
                (got - want).abs() < 1e-6,
                "d {d:?} pick {pick:?}: {got} vs {want}"
            );
        }
    }
}

/// `blend_fit.rs::the_default_round_without_the_chain_rounds_the_whole_circle_that_the_seam_alone_splits`:
/// without the tangent chain, a pick on either piece of the opened circle rounds the whole
/// circle: the seam alone splits it (the d = 1.9 row of the closed-form table above).
#[test]
fn the_default_round_without_the_chain_rounds_the_whole_circle_that_the_seam_alone_splits() {
    let b = flatted_shaft(Some(1.9));
    for pick in [[0.0, 2.0, 0.0], [0.0, -1.0, 1.732_050_8]] {
        let done =
            round(&b, &[edge_at(&b, pick)], 0.6).unwrap_or_else(|e| panic!("{pick:?}: {e:?}"));
        let got = vol(&done);
        assert!(
            (got - 339.184_922_1).abs() < 1e-6,
            "pick {pick:?}: {got} vs 339.1849221"
        );
    }
}

/// A plate with a rib whose right wall leans back at `theta` degrees to the floor (inside the
/// rib), `h` high, 20 long, the right wall's foot edge at (1.5, 0, 0) (SolidCraft's
/// `leaning_rib`).
fn leaning_rib(theta: f64, h: f64) -> Brep {
    let plate = extrude_xy(rect([-10.0, -10.0], [10.0, 10.0]), vec![], -2.0, 0.0);
    let d = h / fmath::tan(theta.to_radians());
    let section = polygon(&[[-1.5, 0.0], [1.5, 0.0], [1.5 - d, h], [-1.5 + d, h]]);
    union(
        &plate,
        &extrude_in(&side_frame(), section, vec![], 0.0, 20.0),
    )
}

/// `blend_fit.rs::the_round_is_the_ordinary_round_where_that_fits`: where the ordinary round's
/// contact line is on the wall, the round is the ordinary round's closed form. The last case
/// has the contact line at the top edge itself.
#[test]
fn the_round_is_the_ordinary_round_where_that_fits() {
    let r = 2.0;
    let cases = [
        (45.0_f64, 1.0),
        (80.0, 1.8),
        (85.0, 1.9),
        (80.0, 2.0 * (1.0 + fmath::cos(100f64.to_radians()))),
    ];
    for (theta, h) in cases {
        let alpha = (180.0 - theta).to_radians();
        let base = leaning_rib(theta, h);
        let done = concave_round(&base, &[[1.5, 0.0, 0.0]], r);
        let want = vol(&base) + 20.0 * ordinary_section(r, alpha);
        assert!(
            (vol(&done) - want).abs() < 1e-6 * want,
            "{theta} deg: {} vs {want}",
            vol(&done)
        );
    }
}

/// The chain helper is SolidCraft's: on the rib, each foot edge is its own chain.
#[test]
fn the_rib_s_foot_edges_are_chains_of_their_own() {
    let rib = rib_on_plate(1.0);
    let e = edge_at(&rib, [1.0, 0.0, 0.0]);
    assert_eq!(chain(&rib, &[e]), vec![e]);
}

/// What the round of radius `r` adds at the foot of a round boss of radius `boss` and height
/// `h`: [`edge_contact_section`]'s section (or the ordinary round's, `r <= h`) revolved about
/// the boss's axis, by the midpoint rule in `x` from the wall.
fn boss_foot_round_added(r: f64, h: f64, boss: f64) -> f64 {
    let c = if r > h {
        (r * r - (r - h) * (r - h)).sqrt()
    } else {
        r
    };
    let n = 400_000;
    (0..n)
        .map(|i| {
            let x = c * (f64::from(i) + 0.5) / f64::from(n);
            2.0 * PI * (boss + x) * (r - (r * r - (c - x) * (c - x)).sqrt())
        })
        .sum::<f64>()
        * c
        / f64::from(n)
}

/// `blend_fit.rs::shallow_circle_boss_refuses_a_round_above_its_height` (SolidCraft gate 911
/// G1, row `PF4599`): a boss of radius 4 and 0.3 high on a 20 x 20 x 2 plate, its foot rounded
/// with its tangent chain. The pin refuses 0.6 naming 0.29. scx builds it as the rib's
/// edge-contact round above (the circle tangent to the floor through the wall's top edge),
/// revolved round the boss: a valid solid at that volume, continuous with the ordinary round at
/// 0.29 and 0.3. SolidCraft's expectation of a refusal is the test's, not scx's.
#[test]
fn a_round_boss_foot_round_above_its_height_is_the_edge_contact_round() {
    let plate = extrude_xy(rect([-10.0, -10.0], [10.0, 10.0]), vec![], 0.0, 2.0);
    let boss = extrude_xy(circle([0.0, 0.0], 4.0), vec![], 2.0, 2.3);
    let b = union(&plate, &boss);
    let before = vol(&b);
    for r in [0.29, 0.3, 0.6] {
        let out = round_chain(&b, &[[4.0, 0.0, 2.0]], r).unwrap_or_else(|e| panic!("{r}: {e:?}"));
        sound(&format!("boss foot {r}"), &out);
        let want = boss_foot_round_added(r, 0.3, 4.0);
        let added = vol(&out) - before;
        assert!((added - want).abs() < 1e-7, "{r}: added {added} vs {want}");
    }
}
