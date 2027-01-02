// Written for solidcorex. Apache-2.0.
//! SolidCraft's kernel chamfer tests (`crates/kernel-solidcore/src/tests.rs` and
//! `crates/kernel-solidcore/tests/chamfer_curved_holder.rs`, row PF3018) as scx library
//! tests: a box's top loop, a square-to-circle loft, a sloped basin's rim (as wide as the rim
//! and wider), a cylinder joined on a chamfered top, a tube's rim under a joined bar, a curved
//! holder's lip and a stadium boss's rim, each against its closed form. Each test names its
//! SolidCraft test.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::cast_precision_loss
)]

use core::f64::consts::{FRAC_PI_2, PI, SQRT_2};

use scx_blend::{BlendAsk, Chamfer, Size, blend};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_make::loft::{Loft, LoftRules, Section, loft};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::fmath;
use scx_num::units::Length;
use scx_num::vector2d::Vec2;
use scx_planar::{Segment, Sense};
use scx_surface::blend::Section::Chord;

use crate::sc::{
    Where, arc, block, chain, chamfer, chamfer_chain, classify, cut, cylinder, edges_at,
    extrude_in, extrude_xy, frame, line, p2, rect, rel, sound, stated, union, vol, with_cx,
};

/// The plane z = `z` with the world's x and y.
fn at(z: f64) -> scx_num::frame::Frame {
    frame([0.0, 0.0, z], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0])
}

/// The loft through `sections`, each an outline in the plane z = its height.
fn lofted(sections: Vec<(f64, Vec<Segment>)>) -> Brep {
    let s: Vec<Section> = sections
        .into_iter()
        .map(|(z, outline)| Section::new(at(z), outline))
        .collect();
    with_cx(|cx| {
        loft(&s, &Loft::new(LoftRules::as_saved()), cx)
            .unwrap()
            .body
    })
}

/// `tests.rs::chamfer_top_loop_mitres`: the top loop of a 40 x 30 x 20 box chamfered 2: each
/// edge's prism `d²/2` along its length, less the overlap `d³/3` of the two prisms at each of
/// the four mitred corners: 23730.666... (the SolidCraft literal); 10 faces.
#[test]
fn chamfer_top_loop_mitres() {
    let b = block([0.0; 3], [40.0, 30.0, 20.0]);
    let loop_ = edges_at(
        &b,
        &[
            [0.0, 15.0, 20.0],
            [20.0, 0.0, 20.0],
            [40.0, 15.0, 20.0],
            [20.0, 30.0, 20.0],
        ],
    );
    let c = chamfer(&b, &loop_, 2.0).unwrap();
    sound("top loop", &c);
    let d: f64 = 2.0;
    let want = 24000.0 - d * d / 2.0 * 140.0 + 4.0 * d * d * d / 3.0;
    assert!(rel(want, 23_730.666_667) < 1e-9, "{want}");
    assert!(rel(vol(&c), want) < 1e-9, "{} vs {want}", vol(&c));
    assert_eq!(c.faces().count(), 10);
}

/// SolidCraft's square-to-circle loft: the 40 mm square at z = 0 to the circle of radius 10
/// at z = 40.
fn square_to_circle() -> Brep {
    lofted(vec![
        (0.0, rect([-20.0, -20.0], [20.0, 20.0])),
        (
            40.0,
            vec![Segment::circle(p2(0.0, 0.0), 10.0, Sense::Forward)],
        ),
    ])
}

/// The middle of the crease from the square's corner `(x, y)` up to the circle.
fn crease_mid(x: f64, y: f64) -> [f64; 3] {
    let on_circle = 5.0 * SQRT_2;
    [
        (x + x.signum() * on_circle) * 0.5,
        (y + y.signum() * on_circle) * 0.5,
        20.0,
    ]
}

/// A volume of a body with loft walls good to a part in 10^10, 4e-6 of the loft's 38,000: enough
/// to hold what a chamfer takes to 2e-5, a 12-digit one costs far more on spline walls.
fn loft_vol(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        scx_mass::RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut scx_num::budget::Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// `tests.rs::chamfer_square_to_circle_loft` (#655): each edge of the loft chamfered alone at
/// SolidCraft's action-matrix distance (a tenth of the shortest edge at its ends, as its
/// display polyline measures it: 4 for a bottom edge, 1.568 for a top quarter circle and a
/// crease) builds one sound solid below the loft's volume. (`chamfer_square_to_circle_loft_creases_together`,
/// the four creases at once, is `chamfer_loft_seam::every_crease_of_a_square_to_circle_loft_chamfers_alike`.)
#[test]
fn chamfer_square_to_circle_loft() {
    let body = square_to_circle();
    sound("loft", &body);
    let loft_volume = loft_vol(&body);
    // the matrix's distances: a tenth of the side, and of the quarter circle's eight chords
    let round3 = |x: f64| (x * 1000.0).round() / 1000.0;
    let side = 40.0;
    let inset = 20.0 - 5.0 * SQRT_2;
    let crease_len = (2.0 * inset * inset + side * side).sqrt();
    let quarter = 10.0 * FRAC_PI_2;
    let chords = 8.0 * 20.0 * fmath::sin(PI / 32.0);
    assert!(crease_len > side && side > quarter && quarter > chords);
    let (bottom_d, top_d) = (round3(side * 0.1), round3(chords * 0.1));
    assert!(
        (bottom_d - 4.0).abs() < 1e-12 && (top_d - 1.568).abs() < 1e-12,
        "{bottom_d} {top_d}"
    );
    let edges = [
        ([0.0, -20.0, 0.0], bottom_d),
        ([20.0, 0.0, 0.0], bottom_d),
        ([0.0, 20.0, 0.0], bottom_d),
        ([-20.0, 0.0, 0.0], bottom_d),
        ([10.0, 0.0, 40.0], top_d),
        ([0.0, 10.0, 40.0], top_d),
        ([-10.0, 0.0, 40.0], top_d),
        ([0.0, -10.0, 40.0], top_d),
        (crease_mid(-20.0, 20.0), top_d),
        (crease_mid(20.0, 20.0), top_d),
        (crease_mid(20.0, -20.0), top_d),
        (crease_mid(-20.0, -20.0), top_d),
    ];
    for (i, (point, d)) in edges.into_iter().enumerate() {
        let made = chamfer(&body, &edges_at(&body, &[point]), d)
            .unwrap_or_else(|e| panic!("{point:?} at {d}: {e:?}"));
        // what each kind of edge loses, its distance along each face in the plane square to the
        // edge (D59), integrated apart from both kernels: a quarter circle's chamfer ends square
        // at the creases; the crease's integral is steady to 5e-5
        let want = match i {
            0..4 => 302.342_888,
            4..8 => 17.705_014,
            _ => 43.503_37,
        };
        let removed = loft_volume - loft_vol(&made);
        // no farther off than the body itself says, but for the crease's integral
        let (miss, says) = (removed - want, stated(&body, &made));
        let truth = if i < 8 { 1e-6 } else { 5e-5 };
        assert!(
            miss.abs() <= says + truth,
            "{point:?} at {d}: removed {removed}, off {miss:e}, stated {says:e}"
        );
        if i < 8 {
            sound(&format!("{point:?} at {d}"), &made);
        } else {
            // a crease's chamfer is held to the full check in `chamfer_loft_seam` (about 12 s
            // each); here the import check
            let report =
                with_cx(|cx| scx_check::check(&made, cx, scx_check::Scope::Import).unwrap());
            assert!(
                report.is_clean() && report.class == scx_check::Class::Solid,
                "{point:?} at {d}: {report:?}"
            );
        }
        let v = loft_vol(&made);
        assert!(
            v < loft_volume,
            "{point:?} at {d}: {v} is not below {loft_volume}"
        );
    }
}

/// Row `PF8829`: the whole rim of a loft whose walls meet in creases, chamfered. At a crease the
/// two chamfers end on one section, where the general intersector had to prove every crossing
/// beside it: 2.5 and 0.7 million steps of work, for 0.011 and 0.028 marched. Under Prove 0.084 and 0.190
/// are told since the work of the operations inside is (PF13345), 0.046 and 0.086 before for the same
/// steps. The work is held under a limit between the two. Volumes by quadrature outside the kernel: the distance along
/// the wall and the cap in every plane square to the rim, the walls ruled between their two curves
/// at equal parameters.
#[test]
fn a_loft_s_whole_rim_is_chamfered_at_its_integral_and_within_its_work() {
    let hexagon: Vec<[f64; 2]> = (0..6)
        .map(|i| {
            let a = f64::from(i) * PI / 3.0;
            [10.0 * fmath::cos(a), 10.0 * fmath::sin(a)]
        })
        .collect();
    let sides = (0..6).map(|i| line(hexagon[i], hexagon[(i + 1) % 6]));
    let round_to_hexagon = lofted(vec![
        (
            0.0,
            vec![Segment::circle(p2(0.0, 0.0), 20.0, Sense::Forward)],
        ),
        (30.0, sides.collect()),
    ]);
    // a rim: its radius, its height, how many arcs, the first arc's middle
    let (top, foot) = ((10.0, 40.0, 4, 0.0), (20.0, 0.0, 6, PI / 6.0));
    let square = square_to_circle();
    for (body, whole, (r, z, arcs, first), left, most) in [
        (&square, 35_080.725_116, top, 35_073.340_607, 100_000),
        (
            &round_to_hexagon,
            20_889.030_226,
            foot,
            20_874.430_588,
            220_000,
        ),
    ] {
        assert!((loft_vol(body) - whole).abs() < 1e-5, "{}", loft_vol(body));
        let step = 2.0 * PI / f64::from(arcs);
        let picks: Vec<[f64; 3]> = (0..arcs)
            .map(|i| first + step * f64::from(i))
            .map(|a| [r * fmath::cos(a), r * fmath::sin(a), z])
            .collect();
        let edges = edges_at(body, &picks);
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let ask = BlendAsk {
                edges: edges.clone(),
                size: Size::Chamfer(Chamfer::Equal(Length::from_mm(0.5))),
                section: Chord,
            };
            let (doc, stop) = (Document::default(), Stop::new());
            let (settings, mut scratch) = (Settings::new().with_proofs(proofs), Scratch::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let made = blend(body, &[ask], &mut cx)
                .unwrap_or_else(|e| panic!("{arcs} arcs, {proofs:?}: {e:?}"))
                .done;
            let case = format!("{arcs} arcs, {proofs:?}");
            let v = loft_vol(&made.body);
            assert!(
                (v - left).abs() <= stated(body, &made.body) + 2e-10 * whole,
                "{case}: {v}, off {:e}, stated {:e}",
                v - left,
                stated(body, &made.body)
            );
            assert!(
                made.report.work <= most,
                "{case}: work {}",
                made.report.work
            );
            if proofs == Proofs::Prove {
                sound(&case, &made.body);
            }
        }
    }
}

/// SolidCraft's `sloped_basin`: a 100 x 60 x 30 slab less the loft from the rectangle
/// (20, margin)-(80, 50) at z = 30 down to (30, 20)-(70, 40) at z = 10.
fn sloped_basin(margin: f64) -> Brep {
    let slab = block([0.0; 3], [100.0, 60.0, 30.0]);
    let pocket = lofted(vec![
        (30.0, rect([20.0, margin], [80.0, 50.0])),
        (10.0, rect([30.0, 20.0], [70.0, 40.0])),
    ]);
    cut(&slab, &pocket)
}

/// What an equal chamfer `d` of [`sloped_basin`]'s rim edge at y = `margin` takes, built as if
/// the top went on past the slab's front face y = 0 and then cut by it (SolidCraft's
/// `sloped_basin_rim_chamfer_removed`): its section in (y, z) is the triangle of the edge, the
/// top's contact and the wall's contact `d` down the wall, clipped to y >= 0; at height z it
/// runs between the sloped end walls, `30 + z` long, so it takes `∬ (30 + z)` over the section
/// by the shoelace sums.
fn sloped_basin_rim_chamfer_removed(margin: f64, d: f64) -> f64 {
    let len = ((20.0 - margin) * (20.0 - margin) + 400.0).sqrt();
    let (e, t) = ((margin, 30.0), (margin - d, 30.0));
    let w = (margin + d * (20.0 - margin) / len, 30.0 - d * 20.0 / len);
    let poly = if t.0 >= 0.0 {
        vec![e, t, w]
    } else {
        let s = -t.0 / (w.0 - t.0);
        vec![e, (0.0, 30.0), (0.0, t.1 + s * (w.1 - t.1)), w]
    };
    let (mut area, mut moment) = (0.0, 0.0);
    for i in 0..poly.len() {
        let ((y0, z0), (y1, z1)) = (poly[i], poly[(i + 1) % poly.len()]);
        let c = y0 * z1 - y1 * z0;
        area += c / 2.0;
        moment += (z0 + z1) * c / 6.0;
    }
    area.abs() * 30.0 + moment.abs()
}

/// `tests.rs::chamfer_sloped_basin_rim`: the 4 mm rim chamfered 2 takes the triangle whose
/// depth down the wall is `2 / √(1 + 0.8²)`, along its mean length `60 - drop/3`; one face
/// more; the old corner is gone and what lies under the bevel stays.
#[test]
fn chamfer_sloped_basin_rim() {
    let basin = sloped_basin(4.0);
    let made = chamfer(&basin, &edges_at(&basin, &[[50.0, 4.0, 30.0]]), 2.0).unwrap();
    sound("basin rim", &made);
    let drop = 2.0 / (1.0 + 0.8f64 * 0.8).sqrt();
    let removed = drop * (60.0 - drop / 3.0);
    assert!(rel(sloped_basin_rim_chamfer_removed(4.0, 2.0), removed) < 1e-12);
    let want = vol(&basin) - removed;
    assert!(rel(vol(&made), want) < 1e-8, "{} vs {want}", vol(&made));
    assert_eq!(made.faces().count(), basin.faces().count() + 1);
    assert_eq!(classify(&made, [50.0, 3.5, 29.9]), Where::Outside);
    assert_eq!(classify(&made, [50.0, 3.5, 28.0]), Where::Inside);
}

/// `tests.rs::chamfer_as_wide_as_sloped_basin_rim_builds`: a chamfer as wide as the basin's
/// thin rim (1 at 1 mm, 0.5 at 0.5 mm) uses the rim's top up and builds, taking the whole
/// triangle (SolidCraft's owner's ruling d7, 2026-10-30).
#[test]
fn chamfer_as_wide_as_sloped_basin_rim_builds() {
    for margin in [0.5, 1.0] {
        let b = sloped_basin(margin);
        let made = chamfer(&b, &edges_at(&b, &[[50.0, margin, 30.0]]), margin)
            .unwrap_or_else(|e| panic!("{margin}: {e:?}"));
        sound("basin rim as wide", &made);
        let want = vol(&b) - sloped_basin_rim_chamfer_removed(margin, margin);
        assert!(
            rel(vol(&made), want) < 1e-8,
            "{margin}: {} vs {want}",
            vol(&made)
        );
    }
}

/// `tests.rs::chamfer_wider_than_sloped_basin_rim_builds`: a chamfer wider than the thin rim
/// runs its leg off the rim's top over the slab's front edge (a cliff) and builds as if the top
/// went on, cut by the front face: 73.450475 for 2 and 142.112912 for 3 on the 1 mm rim,
/// 184.526613 for 4 on the 0.5 mm one.
#[test]
fn chamfer_wider_than_sloped_basin_rim_builds() {
    for (margin, d, literal) in [
        (1.0, 2.0, 73.450_475),
        (1.0, 3.0, 142.112_912),
        (0.5, 4.0, 184.526_613),
    ] {
        let removed = sloped_basin_rim_chamfer_removed(margin, d);
        assert!((removed - literal).abs() < 1e-6, "{removed} vs {literal}");
        let b = sloped_basin(margin);
        let made = chamfer(&b, &edges_at(&b, &[[50.0, margin, 30.0]]), d)
            .unwrap_or_else(|e| panic!("{margin}, {d}: {e:?}"));
        sound("basin rim wider", &made);
        let want = vol(&b) - removed;
        assert!(
            rel(vol(&made), want) < 1e-8,
            "{margin}, {d}: {} vs {want}",
            vol(&made)
        );
    }
}

/// `tests.rs::join_a_cylinder_on_its_chamfered_top`: a cylinder of radius 10, 20 high (its
/// circle seamed at 0 and at SolidCraft's seam angle), its top rim chamfered 2, joined with a
/// cylinder of radius 8 standing on the chamfer's top face (as SolidCraft's sketch puts it,
/// 7e-15 above and 3.8e-15 off): the join adds `64 π 5` and is one solid.
#[test]
fn join_a_cylinder_on_its_chamfered_top() {
    for seam in [0.0, crate::sc::SEAM_ANGLE] {
        let dir = Vec2::new(fmath::cos(seam), fmath::sin(seam))
            .normalized()
            .unwrap();
        let base = extrude_xy(
            vec![Segment::circle_from(
                p2(0.0, 0.0),
                10.0,
                dir,
                Sense::Forward,
            )],
            vec![],
            0.0,
            20.0,
        );
        let base = chamfer(&base, &edges_at(&base, &[[10.0, 0.0, 20.0]]), 2.0).unwrap();
        let tool = extrude_in(
            &at(20.000_000_000_000_007),
            vec![Segment::circle_from(
                p2(0.0, -3.774_758_283_725_534e-15),
                8.0,
                dir,
                Sense::Forward,
            )],
            vec![],
            0.0,
            5.0,
        );
        let want = vol(&base) + PI * 64.0 * 5.0;
        let joined = union(&base, &tool);
        sound("joined", &joined);
        assert!(
            rel(vol(&joined), want) < 1e-9,
            "seam {seam}: {} vs {want}",
            vol(&joined)
        );
    }
}

/// SolidCraft's `tube_with_a_bar_on_top`: a tube (walls 4 to 5, 10 high) with a bar joined
/// across its top, resting on the rim.
fn tube_with_a_bar_on_top() -> Brep {
    let outer = cylinder([0.0; 3], [0.0, 0.0, 1.0], 5.0, 10.0);
    let bore = cylinder([0.0, 0.0, -1.0], [0.0, 0.0, 1.0], 4.0, 12.0);
    let tube = cut(&outer, &bore);
    let bar = block([-4.3, -2.4, 10.0], [8.6, 1.6, 4.0]);
    union(&tube, &bar)
}

/// `tests.rs::chamfer_never_removes_a_joined_bar` (T-5609): a chamfer of the tube's outer top
/// rim narrower than the wall builds with the bar kept (its top still at 14, a point in it
/// inside) and takes less than the triangle `d²/2` round the whole rim; one as wide as the
/// wall or wider stops on the bar's walls carried down by default (row PF5612), never built
/// with the bar taken away.
#[test]
fn chamfer_never_removes_a_joined_bar() {
    let body = tube_with_a_bar_on_top();
    let before = vol(&body);
    let rim = [[0.0, 5.0, 10.0]];
    for d in [0.5, 0.99] {
        let b = chamfer(&body, &edges_at(&body, &rim), d).unwrap_or_else(|e| panic!("{d}: {e:?}"));
        sound("tube rim", &b);
        let top = b.bounding_box().unwrap().max().z;
        // the box is the body's, loose by up to its resolution
        assert!((top - 14.0).abs() < 1e-4, "{d}: the bar is gone: {top}");
        assert_eq!(
            classify(&b, [0.0, -1.6, 12.0]),
            Where::Inside,
            "{d}: the bar is gone"
        );
        let most = 0.5 * d * d * 2.0 * PI * 5.0;
        let v = vol(&b);
        assert!(v < before && v > before - most, "{d}: {v} of {before}");
    }
    // as wide as the wall or wider: stopped on the bar's walls carried down (row PF5612, the
    // default), the bar kept; cut under its feet, refused (`probe3_chamfer_bar`)
    for (d, want) in [(1.0, 323.822_259_653), (1.2, 318.595_604_049)] {
        let b = chamfer(&body, &edges_at(&body, &rim), d).unwrap_or_else(|e| panic!("{d}: {e:?}"));
        sound("tube rim", &b);
        let v = vol(&b);
        assert!(rel(v, want) < 1e-8, "{d}: volume {v} against {want}");
    }
}

/// SolidCraft's holder (#2408): a capsule (two half discs of radius 10, centres 60 apart)
/// extruded 60, cut by a cylinder of radius 60 along x whose axis is at y = 70, z = 60.
fn holder() -> Brep {
    let bar = extrude_xy(
        vec![
            line([0.0, 10.0], [0.0, 70.0]),
            arc([10.0, 70.0], 10.0, PI, -PI),
            line([20.0, 70.0], [20.0, 10.0]),
            arc([10.0, 10.0], 10.0, 0.0, -PI),
        ],
        vec![],
        0.0,
        60.0,
    );
    let tool = cylinder([-1.0, 70.0, 60.0], [1.0, 0.0, 0.0], 60.0, 22.0);
    cut(&bar, &tool)
}

/// SolidCraft's `expected_removed`: the removed strips integrated across the capsule's width
/// in closed form, then by Simpson in height. The chamfer is the straight line between its
/// feet: `distance` along the top from the edge (at y = 10) and `distance` round the cutter's
/// circle of radius 60, a turn `distance / 60` (ruling D59, row `PF5783`; SolidCraft's and the
/// pin's take the chord, a turn `2 asin(distance / 120)`).
fn expected_removed(distance: f64) -> f64 {
    let turn = distance / 60.0;
    let center_y = 10.0 - distance;
    let contact_y = 70.0 - 60.0 * fmath::cos(turn);
    let depth = 60.0 * fmath::sin(turn);
    let area = |y: f64| {
        let u = (y - 10.0).clamp(-10.0, 0.0);
        u * (100.0 - u * u).sqrt() + 100.0 * fmath::asin(u / 10.0) + 20.0 * (y - 10.0).max(0.0)
    };
    let n = 4000;
    let h = depth / f64::from(n);
    (0..=n)
        .map(|i| {
            let z = f64::from(i) * h;
            let cut = 70.0 - (3600.0 - z * z).sqrt();
            let bevel = center_y + (contact_y - center_y) * z / depth;
            let weight = if i == 0 || i == n {
                1.0
            } else if i % 2 == 0 {
                2.0
            } else {
                4.0
            };
            weight * (area(cut) - area(bevel))
        })
        .sum::<f64>()
        * h
        / 3.0
}

/// `chamfer_curved_holder.rs::chamfer_the_top_lip_at_a_tangent_wall_junction` (#2408): the
/// holder's top lip, chamfered 2 along its tangent chain, trims against the round wall: it
/// takes [`expected_removed`] (its foot round the cutter measured along it, ruling D59; the pin
/// removes 39.640543764 by its volume, its chord setback: docs/12
/// `chamfer-section-chord-setback`; the test's comment of 37.76 is an old mesh figure), the old corner is gone and the material
/// behind and below the bevel stays. The cut it chamfers is two solids: the cutter also
/// touches the floor along y = 70, which stays an edge of four fins (PF3057), as the pin
/// keeps it (9 faces, 12 edges).
#[test]
fn chamfer_the_top_lip_at_a_tangent_wall_junction() {
    let body = holder();
    let made = chamfer_chain(&body, &[[10.0, 10.0, 60.0]], 2.0).unwrap_or_else(|e| panic!("{e:?}"));
    sound("holder lip", &made);
    let removed = vol(&body) - vol(&made);
    let want = expected_removed(2.0);
    assert!(
        rel(removed, want) < 1e-6,
        "removed {removed}, expected {want}"
    );
    assert_eq!(
        classify(&made, [10.0, 9.5, 59.5]),
        Where::Outside,
        "the old corner"
    );
    assert_eq!(
        classify(&made, [10.0, 7.0, 59.5]),
        Where::Inside,
        "behind the bevel"
    );
    assert_eq!(
        classify(&made, [10.0, 10.0, 55.0]),
        Where::Inside,
        "below the bevel"
    );
}

/// SolidCraft's `plate_with_stadium`: a plate of side `plate`, 10 thick, with a 50 x 10
/// stadium boss 10 tall joined on top.
fn plate_with_stadium(plate: f64) -> Brep {
    let h = plate / 2.0;
    let base = block([-h, -h, 0.0], [plate, plate, 10.0]);
    let boss = extrude_xy(
        vec![
            line([-20.0, -5.0], [20.0, -5.0]),
            arc([20.0, 0.0], 5.0, -FRAC_PI_2, PI),
            line([20.0, 5.0], [-20.0, 5.0]),
            arc([-20.0, 0.0], 5.0, FRAC_PI_2, PI),
        ],
        vec![],
        10.0,
        20.0,
    );
    union(&base, &boss)
}

/// `chamfer_curved_holder.rs::one_chamfer_pick_follows_the_tangent_chain_at_any_part_size`
/// (#2672): one pick on a straight edge of the stadium's top rim chamfers the whole tangent
/// chain at any plate size: the two straight edges take `c²/2 * 40` each and the two end arcs,
/// by Pappus, `c²/2 * 2π (R - c/3)` together; one face per rim edge.
#[test]
fn one_chamfer_pick_follows_the_tangent_chain_at_any_part_size() {
    for plate in [140.0, 145.0, 250.0] {
        let body = plate_with_stadium(plate);
        let edges = chain(&body, &edges_at(&body, &[[0.0, 5.0, 20.0]]));
        assert_eq!(edges.len(), 4, "plate {plate}: the whole rim");
        let made = chamfer(&body, &edges, 1.0).unwrap();
        sound("stadium rim", &made);
        let want = 40.0 + 0.5 * 2.0 * PI * (5.0 - 1.0 / 3.0);
        let removed = vol(&body) - vol(&made);
        assert!(
            rel(removed, want) < 1e-9,
            "plate {plate}: removed {removed}, expected {want}"
        );
        assert_eq!(made.faces().count(), body.faces().count() + 4);
    }
}
