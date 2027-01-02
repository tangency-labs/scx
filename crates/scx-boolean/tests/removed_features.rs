// Written for solidcorex. Apache-2.0.
//! Features thinner than the resolution that a Boolean leaves out are named and recorded
//! (PF2783; the 12-10 sub-resolution ruling (a), (d)): each face left out carries a
//! [`WarningKind::FeatureRemoved`] warning, and the result records the feature's area and the
//! bound `area x resolution` it puts on the volume ([`Brep::removed`]). Every volume is judged
//! against a closed form, never the pin.
//!
//! - Two blocks a hair apart, united: the gap between them is closed (`Closed`), the result
//!   one block; its volume stands off the exact two blocks' by the gap's volume, within the
//!   bound. Overlapping by a hair, or apart past the resolution, nothing is left out.
//! - A block less a smaller block whose top lies a hair under the block's top (`PF1647`): the
//!   film over the tool is opened (`Opened`), the pocket open at the top.
//! - A plate less a block whose top is tilted a hair under the plate's top, within the zone
//!   everywhere (`PF2740`'s film): opened too.
//! - `boolean_all` over blocks a hair apart warns every gap its steps close, as the chain of
//!   single unions does (`PF3563`).
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]
// The operands' geometry and the closed forms the test checks against, not code under test.
#![allow(clippy::disallowed_methods)]

use scx_boolean::{BooleanOp, NoItems, boolean, boolean_all};
use scx_brep::op::{Cx, Done, NoTrace, Removal, Removed, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document};
use scx_check::Contacts;
use scx_mass::{Mass, MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Owed};
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_testkit::bodies::made::{Region, Segment, Span, block, cone, extrude, sphere_cap, torus};

fn at(c: [f64; 3]) -> Frame {
    Frame::new(Point3::new(c[0], c[1], c[2]), Vec3::Z, Vec3::X).unwrap()
}

fn boxed(c: [f64; 3], size: [f64; 3]) -> Brep {
    block(&at(c), size.map(Length::from_mm), &Document::default())
        .unwrap()
        .body
}

fn volume(b: &Brep) -> f64 {
    scx_mass::volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// `a op b` where nothing is left: no body to hold to the contract.
fn nothing_left(a: &Brep, b: &Brep, op: BooleanOp) -> Done<NoItems> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let done = boolean(a, b, op, &mut cx).unwrap_or_else(|e| panic!("{op:?}: {e:?}"));
    assert_eq!(done.body.faces().count(), 0, "{op:?}");
    done
}

/// `a op b`, held to the contract.
fn run(a: &Brep, b: &Brep, op: BooleanOp) -> Done<NoItems> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let done = boolean(a, b, op, &mut cx).unwrap_or_else(|e| panic!("{op:?}: {e:?}"));
    scx_check::contract(&done.body, &mut cx, Contacts::Refused)
        .unwrap_or_else(|e| panic!("{op:?}: contract {e:?}"));
    done
}

/// The faces named left out, each with how.
fn named(done: &Done<NoItems>) -> Vec<Removal> {
    done.report
        .warnings
        .iter()
        .filter_map(|w| match w.kind {
            WarningKind::FeatureRemoved { how } => Some(how),
            _ => None,
        })
        .collect()
}

/// The one feature recorded, of `how`, over an area within rounding of `area`; its bound
/// covers how far `volume` stands from `exact`.
fn one(done: &Done<NoItems>, how: Removal, area: f64, volume: f64, exact: f64, tag: &str) {
    let zone = Document::default().resolution().zone().mm();
    let [r] = done.body.removed() else {
        panic!("{tag}: removed {:?}", done.body.removed());
    };
    assert_eq!(r.how, how, "{tag}");
    assert!(
        r.area >= area && r.area <= area * (1.0 + 1e-9),
        "{tag}: area {} against {area}",
        r.area
    );
    // The area times the zone, and what a wall leaning by a film's own tilt adds (PF7541).
    let least = r.area * zone;
    assert!(
        r.bound >= least && r.bound <= least * (1.0 + 1e-9),
        "{tag}: bound {} against {least}",
        r.bound
    );
    assert!(
        (volume - exact).abs() <= r.bound,
        "{tag}: volume {volume} against {exact}, bound {}",
        r.bound
    );
    let names = named(done);
    assert!(
        !names.is_empty() && names.iter().all(|&h| h == how),
        "{tag}: {names:?}"
    );
}

#[test]
fn blocks_a_hair_apart_united_close_the_gap_and_record_it() {
    for g in [1e-6, 5e-6] {
        let a = boxed([0.0; 3], [5.0; 3]);
        let b = boxed([5.0 + g, 0.0, 0.0], [5.0; 3]);
        let done = run(&a, &b, BooleanOp::Union);
        let v = volume(&done.body);
        assert_eq!(done.body.faces().count(), 6, "{g}");
        one(&done, Removal::Closed, 25.0, v, 250.0, &format!("gap {g}"));
        // Moved by 2 in y, the faces share a 5 x 3 patch.
        let c = boxed([5.0 + g, 2.0, 0.0], [5.0; 3]);
        let done = run(&a, &c, BooleanOp::Union);
        let v = volume(&done.body);
        one(
            &done,
            Removal::Closed,
            15.0,
            v,
            250.0,
            &format!("offset gap {g}"),
        );
    }
}

#[test]
fn blocks_overlapping_or_apart_past_the_resolution_leave_nothing_out() {
    for g in [-1e-6, 2e-5] {
        let a = boxed([0.0; 3], [5.0; 3]);
        let b = boxed([5.0 + g, 0.0, 0.0], [5.0; 3]);
        let done = run(&a, &b, BooleanOp::Union);
        assert!(
            done.body.removed().is_empty(),
            "{g}: {:?}",
            done.body.removed()
        );
        assert!(named(&done).is_empty(), "{g}");
    }
}

#[test]
fn a_tool_top_a_hair_under_the_blocks_opens_the_film_and_records_it() {
    let (outer, w, depth) = (10.0, 4.0, 5.0);
    let a = boxed([0.0; 3], [outer; 3]);
    for gap in [-2e-10, -1e-9, -5e-6] {
        let (lo, hi) = (outer - depth, outer + gap);
        let b = boxed([3.0, 3.0, lo], [w, w, hi - lo]);
        let done = run(&a, &b, BooleanOp::Subtract);
        let v = volume(&done.body);
        let exact = outer.powi(3) - w * w * (hi - lo);
        one(
            &done,
            Removal::Opened,
            w * w,
            v,
            exact,
            &format!("gap {gap}"),
        );
    }
    // A top a hair above crosses the block's: no film.
    let b = boxed([3.0, 3.0, outer - depth], [w, w, depth + 2e-10]);
    let done = run(&a, &b, BooleanOp::Subtract);
    assert!(done.body.removed().is_empty(), "{:?}", done.body.removed());
}

fn prism(profile: &[[f64; 2]], frame: &Frame, span: [f64; 2]) -> Brep {
    let doc = Document::default();
    let segs = profile
        .iter()
        .zip(profile.iter().cycle().skip(1))
        .map(|(a, b)| Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1])))
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let span = Span::new(Length::from_mm(span[0]), Length::from_mm(span[1]));
    extrude(&region, frame, span, &doc).unwrap().body
}

#[test]
fn a_tilted_top_within_the_zone_opens_the_film_and_records_it() {
    let plate = prism(
        &[[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0]],
        &Frame::WORLD,
        [0.0, 5.0],
    );
    let side = Frame::new(
        Point3::new(0.0, 7.0, 0.0),
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    for [t0, t1] in [[2e-6, 8e-6], [5e-6, 5e-6]] {
        let tool = prism(
            &[
                [3.0, 2.0 - t0],
                [7.0, 2.0 - t1],
                [7.0, 5.0 - t1],
                [3.0, 5.0 - t0],
            ],
            &side,
            [0.0, 4.0],
        );
        let done = run(&plate, &tool, BooleanOp::Subtract);
        let v = volume(&done.body);
        one(
            &done,
            Removal::Opened,
            16.0,
            v,
            500.0 - 48.0,
            &format!("{t0} {t1}"),
        );
    }
}

/// What the last record of `done` owes.
fn debt(done: &Done<NoItems>) -> Option<Owed> {
    done.body.removed().last().and_then(|r| r.owed)
}

/// The one record of `done` covers `gone`, an upper bound on what was left out, and says no
/// more than `most` times it.
#[track_caller]
fn covers(done: &Done<NoItems>, how: Removal, gone: f64, most: f64, tag: &str) {
    covers_after(done, &[], how, gone, most, tag);
}

/// [`covers`], where the operands' own records, `before`, come first and are carried as they are.
fn covers_after(
    done: &Done<NoItems>,
    before: &[Removed],
    how: Removal,
    gone: f64,
    most: f64,
    tag: &str,
) {
    let removed = done.body.removed();
    let Some((r, carried)) = removed.split_last() else {
        panic!("{tag}: removed {removed:?}");
    };
    assert_eq!(carried, before, "{tag}");
    assert_eq!(r.how, how, "{tag}");
    assert!(
        r.bound >= gone && r.bound <= gone * most,
        "{tag}: bound {} against {gone}",
        r.bound
    );
}

/// The thicknesses asked below: half the resolution, one unit under it, itself and one over.
fn thin() -> [f64; 4] {
    let zone = Document::default().resolution().zone().mm();
    [0.5 * zone, zone.next_down(), zone, zone.next_up()]
}

/// The same for a web a cut leaves: one of the resolution, to the rounding of the places, stays
/// (#3964), so the thickest that goes is a millionth of it thinner.
fn thin_web() -> [f64; 2] {
    let [half, _, zone, _] = thin();
    [half, zone * (1.0 - 1e-6)]
}

/// A web of the resolution, or a rounding off it, stays: nothing is recorded as gone, and the volume is the
/// `plate`'s less the whole of the pocket's, `pocket(g)`.
#[track_caller]
fn stays(plate: &Brep, tool: impl Fn(f64) -> Brep, pocket: impl Fn(f64) -> f64) {
    let [_, under, zone, over] = thin();
    for g in [under, zone, over] {
        let done = run(plate, &tool(g), BooleanOp::Subtract);
        assert!(
            done.body.removed().is_empty(),
            "{g}: {:?}",
            done.body.removed()
        );
        let (v, exact) = (volume(&done.body), volume(plate) - pocket(g));
        assert!((v - exact).abs() < 1e-6, "{g}: {v} against {exact}");
    }
}

/// PF7541: the walls beside a film lean, so it is wider on one side than on the other, and the
/// record covers the whole of it whichever side its area is read on. A pocket 10 deep whose
/// sides lean by `lean` each, its floor `g` over a plate's underside: the web is 40 wide at the
/// floor and `40 + 2 lean g` at the underside, so it holds less than ten times the wider of
/// them times `g`.
#[test]
fn a_film_between_leaning_walls_is_bounded_over_its_whole_footprint() {
    let plate = boxed([0.0; 3], [60.0, 50.0, 20.0]);
    let side = Frame::new(
        Point3::new(0.0, 30.0, 0.0),
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::X,
    )
    .unwrap();
    let tool = |g: f64, lean: f64| {
        let up = 20.0 - g;
        let wall = [
            [10.0, g],
            [50.0, g],
            [50.0 - lean * up, 20.0],
            [10.0 + lean * up, 20.0],
        ];
        prism(&wall, &side, [0.0, 10.0])
    };
    for lean in [-0.25, 0.0, 0.25, 0.4] {
        let pocket = |g: f64| 10.0 * (20.0 - g) * (40.0 - lean * (20.0 - g));
        stays(&plate, |g| tool(g, lean), pocket);
        for g in thin_web() {
            let tool = tool(g, lean);
            let done = run(&plate, &tool, BooleanOp::Subtract);
            let tag = format!("web {g} lean {lean}");
            let wide = (40.0 + 2.0 * f64::max(lean, 0.0) * g).next_up();
            let gone = ((10.0 * wide).next_up() * g).next_up();
            let zone = thin()[2];
            covers(
                &done,
                Removal::Opened,
                gone,
                (zone / g).max(1.0) * (1.0 + 1e-5),
                &tag,
            );
        }
    }
}

/// PF7541: a leaning wall that meets an upright one at a tenth of a radian moves the corner ten
/// times as far as itself. The pocket is a triangle, its tip at y 25 on the floor and
/// `lean d / tan` before that `d` under it, its base on y 30.
#[test]
fn a_film_that_ends_in_an_acute_corner_is_bounded_over_its_whole_footprint() {
    let plate = boxed([0.0; 3], [60.0, 50.0, 20.0]);
    let side = Frame::new(
        Point3::new(0.0, 30.0, 0.0),
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::X,
    )
    .unwrap();
    let (turn, lean) = (0.1_f64, 0.25);
    let along = Vec3::new(turn.sin(), turn.cos(), 0.0);
    let corner = Frame::new(
        Point3::new(10.0, 25.0, -50.0) - along * 50.0,
        Vec3::Z,
        along,
    )
    .unwrap();
    let half = block(
        &corner,
        [100.0; 3].map(Length::from_mm),
        &Document::default(),
    )
    .unwrap()
    .body;
    let tool = |g: f64| {
        let up = 20.0 - g;
        let wall = [[10.0, g], [50.0, g], [50.0, 20.0], [10.0 + lean * up, 20.0]];
        let whole = prism(&wall, &side, [0.0, 10.0]);
        run(&whole, &half, BooleanOp::Intersect).body
    };
    // The tip draws back by `lean / tan` a height, and is at the base under the pocket's top.
    let pocket = |_| 125.0 * turn.tan().powi(2) / (6.0 * lean);
    stays(&plate, tool, pocket);
    for g in thin_web() {
        let done = run(&plate, &tool(g), BooleanOp::Subtract);
        // The sections' integral: tan / 2 (5 + lean d / tan)^2 over the depth d.
        let tan = turn.tan();
        let gone = tan / 2.0 * 25.0 * g + 2.5 * lean * g * g;
        let zone = thin()[2];
        // The triangle's area is read as its box's, `25 tan`, twice its own. Its leaning wall is
        // read over all the film can reach, the box of the plate: two zones to each side of the
        // face, `lean` aside a height, along the box's diagonal.
        let walls = 4.0 * zone * lean * (60.0_f64 * 60.0 + 50.0 * 50.0 + 20.0 * 20.0).sqrt();
        covers(
            &done,
            Removal::Opened,
            gone * (1.0 - 1e-9),
            2.0 * (zone / g).max(1.0) * (1.0 + walls / (25.0 * tan)) * (1.0 + 1e-5),
            &format!("wedge {g}"),
        );
    }
}

/// PF7541: the same for a gap closed under a post, and for walls that are round: a cone's, and
/// a ball's, which leans less the farther it goes.
#[test]
fn a_film_between_round_walls_is_bounded_over_its_whole_footprint() {
    use core::f64::consts::PI;
    let doc = Document::default();
    let mm = Length::from_mm;
    let base = boxed([-20.0, -20.0, -10.0], [40.0, 40.0, 10.0]);
    let zone = thin()[2];
    for g in thin() {
        let most = (zone / g).max(1.0) * (1.0 + 1e-4);
        for [low, high] in [[5.0, 3.0], [3.0, 5.0], [4.0, 4.0]] {
            let post = cone(&at([0.0, 0.0, g]), [mm(low), mm(high)], mm(8.0), &doc)
                .unwrap()
                .body;
            let done = run(&base, &post, BooleanOp::Union);
            // The post's wall carried down to the base: a frustum no wider than its wider end.
            let foot = low + (low - high) / 8.0 * g;
            let wide = f64::max(low, foot) * (1.0 + 1e-15);
            let tag = format!("gap {g} post {low} {high}");
            covers(
                &done,
                Removal::Closed,
                PI * wide * wide * g * (1.0 + 1e-15),
                most * 4.0 / PI,
                &tag,
            );
        }
        // A ball of 5 cut 3 over its centre: 4 across there, and wider toward the centre.
        let up = Frame::new(Point3::new(0.0, 0.0, g - 3.0), Vec3::X, Vec3::Y).unwrap();
        let dome = sphere_cap(&up, mm(5.0), mm(3.0), &doc).unwrap().body;
        let done = run(&base, &dome, BooleanOp::Union);
        let wide = 25.0 - (3.0 - g) * (3.0 - g);
        let gone = PI * wide * g * (1.0 + 1e-15);
        covers(
            &done,
            Removal::Closed,
            gone,
            most * 4.0 / PI,
            &format!("gap {g} dome"),
        );
    }
}

/// PF7541 (t2 1238D) in the whole operation: a post whose side flares toward the plate it stands
/// just over, trimmed 4e-5 high. Run on to the plate that side takes the gap `lean g` farther,
/// up to 0.009. The records hold the gap under the foot and that wedge, and what
/// the result gained, whichever operand comes first.
#[test]
fn a_gap_under_a_flaring_post_is_recorded_past_its_wall() {
    let (g, wide, rise) = (9e-6, 0.1, 4e-5);
    let side = Frame::new(
        Point3::new(0.0, wide, 0.0),
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::X,
    )
    .unwrap();
    let plate = boxed([-1.0, -1.0, -5.0], [2.0, 2.0, 5.0]);
    for lean in [1.0, 100.0, 1000.0] {
        let post = prism(
            &[
                [0.0, g],
                [wide, g],
                [wide, 5.0],
                [lean * rise, 5.0],
                [lean * rise, g + rise],
            ],
            &side,
            [0.0, wide],
        );
        let gone = wide * wide * g + 0.5 * lean * g * g * wide;
        let apart = volume(&plate) + volume(&post);
        for (what, a, b) in [("plate", &plate, &post), ("post", &post, &plate)] {
            let done = run(a, b, BooleanOp::Union);
            let removed = done.body.removed();
            let bound: f64 = removed.iter().map(|r| r.bound).sum();
            let gained = volume(&done.body) - apart;
            assert!(
                bound >= gone && bound >= gained,
                "{lean} {what}: {bound} {gone} {gained}"
            );
            assert!(
                removed.iter().all(|r| r.how == Removal::Closed),
                "{lean} {what}"
            );
        }
    }
}

/// PF7597: a film on a cone. A plug stands `g` off the side of the conical hole it fills, so the
/// gap is a frustum's side, its two level ends leaning over it by the cone's angle. Between the
/// radii `r` and `r - d` at each height, `d = g / cos(half)`, it holds `pi h d (r1 + r2 - d)`.
#[test]
fn a_film_on_a_cone_is_bounded_over_its_whole_footprint() {
    use core::f64::consts::{PI, SQRT_2};
    let doc = Document::default();
    let mm = Length::from_mm;
    let zone = thin()[2];
    // From 0.9 of the resolution on this Boolean records no film (its rims are then over the resolution
    // apart); whether that is right is open.
    for g in [0.5 * zone] {
        for (h, most) in [(3.0, 2.5), (0.25, 6.0)] {
            let base = boxed([-20.0, -20.0, 0.0], [40.0, 40.0, h]);
            let hole = cone(&at([0.0; 3]), [mm(5.0), mm(5.0 + h)], mm(h), &doc).unwrap();
            let base = run(&base, &hole.body, BooleanOp::Subtract).body;
            let d = g * SQRT_2;
            let plug = cone(&at([0.0; 3]), [mm(5.0 - d), mm(5.0 + h - d)], mm(h), &doc).unwrap();
            let gone = PI * h * d * (10.0 + h - d);
            for (a, b) in [(&base, &plug.body), (&plug.body, &base)] {
                let done = run(a, b, BooleanOp::Union);
                covers(
                    &done,
                    Removal::Closed,
                    gone * (1.0 - 1e-9),
                    // The ends are cells of a plate 40 wide, coarse beside a low cone.
                    most * zone / g,
                    &format!("gap {g} cone {h}"),
                );
            }
        }
    }
}

/// PF7597: a film on a torus. The half ring that fills a round groove `r` deep stands `g` off its
/// bottom, so the gap is `pi^2 R (r^2 - (r - g)^2)`.
#[test]
fn a_film_on_a_torus_is_bounded_over_its_whole_footprint() {
    use core::f64::consts::PI;
    let doc = Document::default();
    let mm = Length::from_mm;
    let zone = thin()[2];
    let base = boxed([-20.0, -20.0, -10.0], [40.0, 40.0, 10.0]);
    let ring = |r: f64| torus(&at([0.0; 3]), mm(8.0), mm(r), &doc).unwrap().body;
    let groove = run(&base, &ring(2.0), BooleanOp::Subtract).body;
    for g in [0.5 * zone, zone] {
        let fill = run(&ring(2.0 - g), &base, BooleanOp::Intersect).body;
        let gone = PI * PI * 8.0 * g * (4.0 - g);
        for (a, b) in [(&groove, &fill), (&fill, &groove)] {
            let done = run(a, b, BooleanOp::Union);
            assert_eq!(debt(&done), None, "gap {g} ring");
            covers(
                &done,
                Removal::Closed,
                gone * (1.0 - 1e-9),
                3.0 * (zone / g).max(1.0),
                &format!("gap {g} ring"),
            );
        }
    }
}

/// PF7597: the same groove with its bottom stored as a net, whichever comes first: how far the two part
/// is not read, nor a sum on a net. Whichever comes first, the sum on the ring is stated as an estimate.
#[test]
fn a_film_between_a_net_and_a_torus_is_bounded_over_its_whole_footprint() {
    use core::f64::consts::PI;
    let doc = Document::default();
    let mm = Length::from_mm;
    let g = thin()[2];
    let base = boxed([-20.0, -20.0, -10.0], [40.0, 40.0, 10.0]);
    let ring = |r: f64| torus(&at([0.0; 3]), mm(8.0), mm(r), &doc).unwrap().body;
    let groove = run(&base, &ring(2.0), BooleanOp::Subtract).body;
    let bent: Vec<_> = groove
        .faces()
        .filter(|f| !matches!(f.surface(), Surface::Plane(_)))
        .map(scx_brep::Face::id)
        .collect();
    let groove = scx_bodyq::nurbs_twin_of(&groove, &bent).unwrap().body;
    let fill = run(&ring(2.0 - g), &base, BooleanOp::Intersect).body;
    for (what, a, b) in [("net", &groove, &fill), ("ring", &fill, &groove)] {
        let done = run(a, b, BooleanOp::Union);
        assert_eq!(debt(&done), Some(Owed::FilmLocal), "{what} first");
        covers(
            &done,
            Removal::Closed,
            PI * PI * 8.0 * g * (4.0 - g) * (1.0 - 1e-9),
            3.0,
            &format!("{what} first"),
        );
    }
}

/// PF7598: a mouth whose ends lean. A hole of radius 2 lies half the resolution under a block's top and
/// runs out of both its ends, which lean out by `lean` for each unit down (in, where it is below 0).
/// What is gone is counted by columns between the lines where the hole is the resolution deep.
///
/// The film is between a plane and a rod, in both orders (bored out of a slab, and that cut by the
/// block): how far they part under the ends is not proved, so the amount is an estimate, and says so on
/// the record, on the body and in its mass, saved and reloaded too, beside a lens's debt or alone.
#[test]
fn a_mouth_between_leaning_ends_is_bounded_with_them() {
    use scx_testkit::bodies::made::cylinder;
    let doc = Document::default();
    let mm = Length::from_mm;
    let zone = thin()[2];
    let (r, g, long, high) = (2.0_f64, 0.5 * zone, 10.0, 8.0);
    let side = Frame::new(
        Point3::new(0.0, 5.0, 0.0),
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::X,
    )
    .unwrap();
    for lean in [-0.5_f64, 0.5] {
        let block = prism(
            &[
                [-lean * high, -high],
                [long + lean * high, -high],
                [long, 0.0],
                [0.0, 0.0],
            ],
            &side,
            [0.0, 10.0],
        );
        let axis = Frame::new(Point3::new(-10.0, 0.0, -r - g), Vec3::X, Vec3::Y).unwrap();
        let hole = cylinder(&axis, mm(r), mm(30.0), &doc).unwrap().body;
        let half = (r * r - (r + g - zone) * (r + g - zone)).sqrt();
        let n = 10_000_u32;
        let step = 2.0 * half / f64::from(n);
        let gone: f64 = (0..n)
            .map(|i| {
                let x = (f64::from(i) + 0.5) * step - half;
                let h = g + x * x / (r + (r * r - x * x).sqrt());
                (long + lean * h) * h * step
            })
            .sum();
        let slab = boxed([-5.0, -6.0, -20.0], [25.0, 12.0, 30.0]);
        let bored = run(&slab, &hole, BooleanOp::Subtract).body;
        let pi = std::f64::consts::PI;
        let truth = 10.0 * high * (long + lean * high) - pi * r * r * (long + 2.0 * lean * (r + g));
        // An intersection records the web over all of the top, and then the rod's touch line, which it
        // opens too: the material is joined under the hole (row PF8542).
        let top = long * long * zone / gone;
        for (what, a, b, op, most) in [
            ("cut", &block, &hole, BooleanOp::Subtract, 2.0),
            (
                "plane first",
                &block,
                &bored,
                BooleanOp::Intersect,
                1.01 * top,
            ),
            ("rod first", &bored, &block, BooleanOp::Intersect, 5.0 * top),
        ] {
            let tag = format!("lean {lean} {what}");
            let done = run(a, b, op);
            assert!(done.body.edges().all(|e| e.fins().len() == 2), "{tag}");
            let all = done.body.removed();
            let web = all[0];
            assert_eq!(
                (web.how, web.owed),
                (Removal::Opened, Some(Owed::FilmLocal))
            );
            assert!(
                web.bound >= gone && web.bound <= gone * most,
                "{tag}: {web:?} for {gone}"
            );
            if op == BooleanOp::Intersect {
                covers_after(&done, &[web], Removal::Opened, gone, 3.1, &tag);
                assert_eq!(debt(&done), None, "{tag}");
            } else {
                assert_eq!(all.len(), 1, "{tag}");
            }
            // what the last record says was taken holds what was
            let taken = truth - volume(&done.body);
            assert!(
                taken > 0.5 * gone && taken <= all[all.len() - 1].bound,
                "{tag}: {taken} of {all:?}"
            );
            let film = Basis::Sampled {
                owed: Owed::FilmLocal,
            };
            let lens = Basis::Sampled {
                owed: Owed::LensBound,
            };
            assert!(done.body.noted().contains(&film), "{tag}");
            let mut both = done.body.edit();
            both.note(lens);
            let both = both.finish(&doc).unwrap().0;
            for (body, owed) in [(&done.body, Owed::FilmLocal), (&both, Owed::LensBound)] {
                let saved = scx_record::encode(body).unwrap();
                let back = scx_record::decode(&saved, &doc, scx_record::Limits::default());
                for body in [body, &back.unwrap()] {
                    assert_eq!(body.removed(), done.body.removed(), "{tag}");
                    assert!(body.noted().contains(&film), "{tag}");
                    assert_eq!(report(body).removed_owed, Some(owed), "{tag}");
                }
            }
        }
    }
}

/// PF7598: a mouth under the second operand's face. A pocket's floor stands half the resolution over a
/// hole of radius 2, its sides leaning by `lean` for each unit up. Its two sides square to the pocket's
/// length pass the hole 3 off it, so they show the film nothing. What is gone holds what lies over the floor's own length, or, where the
/// sides lean in, over what is left of it at the resolution's height below.
#[test]
fn a_mouth_under_a_pockets_floor_is_bounded_with_its_leaning_sides() {
    use scx_testkit::bodies::made::cylinder;
    let doc = Document::default();
    let mm = Length::from_mm;
    let zone = thin()[2];
    let (r, g, long, high) = (2.0_f64, 0.5 * zone, 10.0, 15.0);
    let side = Frame::new(
        Point3::new(0.0, 5.0, 0.0),
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::X,
    )
    .unwrap();
    let axis = Frame::new(Point3::new(-10.0, 0.0, -r - g), Vec3::X, Vec3::Y).unwrap();
    let hole = cylinder(&axis, mm(r), mm(30.0), &doc).unwrap().body;
    let slab = boxed([-15.0, -16.0, -20.0], [45.0, 32.0, 30.0]);
    let bored = run(&slab, &hole, BooleanOp::Subtract).body;
    let half = (r * r - (r + g - zone) * (r + g - zone)).sqrt();
    let n = 10_000_u32;
    let step = 2.0 * half / f64::from(n);
    let web: f64 = (0..n)
        .map(|i| {
            let x = (f64::from(i) + 0.5) * step - half;
            (g + x * x / (r + (r * r - x * x).sqrt())) * step
        })
        .sum();
    for lean in [-0.2_f64, 0.0, 0.2] {
        let tool = prism(
            &[
                [0.0, 0.0],
                [long, 0.0],
                [long + lean * high, high],
                [-lean * high, high],
            ],
            &side,
            [0.0, 10.0],
        );
        let done = run(&bored, &tool, BooleanOp::Subtract);
        let gone = web * (long - 2.0 * lean.abs() * zone);
        covers(
            &done,
            Removal::Opened,
            gone,
            2.0,
            &format!("tool leaning {lean}"),
        );
        let owed = (lean != 0.0).then_some(Owed::FilmLocal);
        assert_eq!(debt(&done), owed, "tool leaning {lean}");
    }
}

/// PF7597: a traced strip in a file of version 33, which names no debt, in both encodings: its figures are
/// kept and its mass says they are no bound, edited, saved and reloaded too.
#[test]
fn a_strip_saved_before_debts_were_stays_unproved() {
    let doc = Document::default();
    let limits = scx_record::Limits::default();
    let strip = Removed {
        how: Removal::Opened,
        area: 0.5,
        bound: 5e-6,
        owed: Some(Owed::RimStripWidth),
    };
    let mut d = boxed([0.0; 3], [5.0; 3]).edit();
    d.note_removed(strip);
    d.note(Basis::Sampled {
        owed: Owed::RimStripWidth,
    });
    let b = d.finish(&doc).unwrap().0;
    let mut bytes = scx_record::encode(&b).unwrap();
    // Version 38 added the empty list of crossings' runs.
    assert_eq!(bytes.split_off(bytes.len() - 4), [0; 4]);
    // The debt, before the note, the flag and the empty list of contacts.
    let at = bytes.len() - 4 - 1 - (4 + 3) - 3;
    let gone: Vec<u8> = bytes.drain(at..at + 3).collect();
    assert_eq!(gone, [1, 192, 0]);
    // The note's code took one byte until version 42.
    let high = bytes.len() - 4 - 1 - 1;
    assert_eq!((bytes[high - 1], bytes.remove(high)), (192, 0));
    bytes[4..6].copy_from_slice(&33_u16.to_le_bytes());
    let text = scx_record::write_text(&b).unwrap();
    let now = format!("SCXB {} ", scx_record::FORMAT_VERSION);
    let old = text.strip_suffix("0\n").unwrap();
    let old = old.replacen(&now, "SCXB 33 ", 1);
    let old = old.replacen(" true rim_strip_width\n", "\n", 1);
    assert_eq!(old.len() + " true rim_strip_width0\n".len(), text.len());
    let want = Removed {
        owed: Some(Owed::LegacyRemoved),
        ..strip
    };
    for back in [
        scx_record::decode(&bytes, &doc, limits).unwrap(),
        scx_record::read_text(&old, &doc, limits).unwrap(),
    ] {
        let edited = back.edit().finish(&doc).unwrap().0;
        let saved = scx_record::encode(&edited).unwrap();
        let again = scx_record::decode(&saved, &doc, limits).unwrap();
        let text = scx_record::write_text(&edited).unwrap();
        let again_text = scx_record::read_text(&text, &doc, limits).unwrap();
        for b in [&back, &edited, &again, &again_text] {
            assert_eq!(b.removed(), [want]);
            let m = report(b);
            assert_eq!(m.removed_owed, Some(Owed::LegacyRemoved));
            assert!(m.removed >= strip.bound);
        }
    }
}

/// PF8400: a post stands 8e-5 over a plate, its corners recorded to 1e-4. The record is an
/// allowance for the corners, not a contact: the two planes are 8e-5 apart, eight times the
/// resolution, so the union is the two bodies as they are, in either order, and nothing is closed or
/// recorded. Until PF8400 the plate first was united with the post, the gap closed and 8.0e-3
/// (100 mm² by 8e-5) stated for it (PF7597), and the post first was refused `NonManifold`.
#[test]
fn a_gap_past_the_resolution_is_not_closed_at_a_corners_own_record() {
    use scx_num::cert::Recorded;
    use scx_num::units::Accuracy;
    let doc = Document::default();
    let plate = boxed([-20.0, -20.0, -3.0], [40.0, 40.0, 3.0]);
    for (g, held) in [(8e-5, 1e-4), (2.5e-5, 3e-5)] {
        let mut post = boxed([-5.0, -5.0, g], [10.0, 10.0, 3.0]).edit();
        let corners: Vec<_> = post.vertices().map(scx_brep::Vertex::id).collect();
        for v in corners {
            post.vertex_mut(v).unwrap().accuracy = Some(std::sync::Arc::new(Recorded {
                acc: Accuracy::new(Length::from_mm(held)).unwrap(),
                basis: Basis::Measured,
            }));
        }
        let post = post.finish(&doc).map_err(|u| u.cause).unwrap().0;
        for (a, b) in [(&plate, &post), (&post, &plate)] {
            let done = run(a, b, BooleanOp::Union);
            assert_eq!(done.body.lumps().count(), 2, "gap {g} held to {held}");
            assert_eq!(done.body.removed(), [], "gap {g} held to {held}");
            assert!((volume(&done.body) - 5100.0).abs() < 1e-7);
        }
    }
}

/// The records survive a save and reload (PF2820): the united blocks read back from their
/// binary and text records with the gap they closed, the same record to the bit.
#[test]
fn the_records_survive_a_save_and_reload() {
    let a = boxed([0.0; 3], [5.0; 3]);
    let b = boxed([5.0 + 1e-6, 0.0, 0.0], [5.0; 3]);
    let done = run(&a, &b, BooleanOp::Union);
    let [r] = done.body.removed() else {
        panic!("{:?}", done.body.removed());
    };
    assert_eq!(r.how, Removal::Closed);
    let (doc, limits) = (Document::default(), scx_record::Limits::default());
    let bytes = scx_record::encode(&done.body).unwrap();
    let back = scx_record::decode(&bytes, &doc, limits).unwrap();
    assert_eq!(back.removed(), done.body.removed());
    assert_eq!(scx_record::encode(&back).unwrap(), bytes);
    let text = scx_record::write_text(&done.body).unwrap();
    let back = scx_record::read_text(&text, &doc, limits).unwrap();
    assert_eq!(back.removed(), done.body.removed());
}

/// The body's mass report at 1e-12.
fn report(b: &Brep) -> Mass {
    mass(
        b,
        &MassSpec::new(RelAccuracy::new(1e-12).unwrap()),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
}

/// The mass report carries the bound the removed features put on the volume (PF2791): the
/// sum of the recorded bounds, and it covers the volume's distance from the exact one.
#[test]
fn the_mass_report_carries_the_removed_volume_bound() {
    let zone = Document::default().resolution().zone().mm();
    // Two blocks a hair apart, united: the closed gap holds 25 x g.
    for g in [1e-6, 5e-6] {
        let a = boxed([0.0; 3], [5.0; 3]);
        let b = boxed([5.0 + g, 0.0, 0.0], [5.0; 3]);
        let done = run(&a, &b, BooleanOp::Union);
        let m = report(&done.body);
        let sum: f64 = done.body.removed().iter().map(|r| r.bound).sum();
        assert!(m.removed > 0.0, "{g}");
        assert!(
            (m.removed - sum).abs() <= 1e-15 * sum,
            "{g}: {} {sum}",
            m.removed
        );
        // The closed form: 25 g of volume stands between the blocks and the result.
        assert!(
            25.0 * g <= m.removed,
            "{g}: {} against {}",
            25.0 * g,
            m.removed
        );
        assert!((m.removed - 25.0 * zone).abs() <= 1e-12 * m.removed, "{g}");
        // The exact volume (250 + 25 g, or 250 where the gap is closed) is within it.
        let exact = 250.0 + 25.0 * g;
        assert!(
            (m.volume - exact).abs() <= m.error.volume + m.removed,
            "{g}: {} against {exact}",
            m.volume
        );
    }
    // A film opened: the pocket tool's top a hair under the block's top.
    let (outer, w, depth, gap) = (10.0, 4.0, 5.0, -1e-9);
    let a = boxed([0.0; 3], [outer; 3]);
    let (lo, hi) = (outer - depth, outer + gap);
    let b = boxed([3.0, 3.0, lo], [w, w, hi - lo]);
    let done = run(&a, &b, BooleanOp::Subtract);
    let m = report(&done.body);
    assert!(
        m.removed > 0.0 && m.removed <= w * w * zone * (1.0 + 1e-9),
        "{}",
        m.removed
    );
    let exact = outer.powi(3) - w * w * (hi - lo);
    assert!((m.volume - exact).abs() <= m.error.volume + m.removed);
    // Nothing left out: nothing reported.
    let b = boxed([5.0 + 2e-5, 0.0, 0.0], [5.0; 3]);
    let a = boxed([0.0; 3], [5.0; 3]);
    let done = run(&a, &b, BooleanOp::Union);
    assert_eq!(report(&done.body).removed, 0.0);
    assert_eq!(report(&a).removed, 0.0);
}

/// `boolean_all(first; rest)` as a union, held to the contract.
fn run_all(first: &Brep, rest: &[&Brep]) -> Done<NoItems> {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let done = boolean_all(first, rest, BooleanOp::Union, &mut cx).unwrap();
    scx_check::contract(&done.body, &mut cx, Contacts::Refused).unwrap();
    done
}

/// The areas and bounds of a body's records, in order.
fn records(b: &Brep) -> Vec<(f64, f64)> {
    let mut out: Vec<(f64, f64)> = b.removed().iter().map(|r| (r.area, r.bound)).collect();
    out.sort_by(|x, y| x.0.total_cmp(&y.0).then(x.1.total_cmp(&y.1)));
    out
}

/// `boolean_all` closes the gaps its steps close and warns each, as the chain of single
/// unions does (`PF3563`; main returned no warning, the steps' reports dropped).
///
/// - Fold: `a`, `b` a hair past `a` in `x`, `c` overlapping `b` (the tools' boxes meet, so the
///   operands fold as `(a u b) u c`): the warnings are the chain's, step for step (the gap
///   `a u b` closes).
/// - Composed: `b` a hair past `a` in `x`, `c` a hair before it (the tools' boxes apart, so
///   they are composed and joined to `a` in one step): both gaps warn, as `(a u b) u c` does.
#[test]
fn boolean_all_warns_every_gap_its_steps_close() {
    for g in [1e-6, 5e-6] {
        let a = boxed([0.0; 3], [5.0; 3]);
        let b = boxed([5.0 + g, 0.0, 0.0], [5.0; 3]);
        let c = boxed([5.0 + g, 2.0, 0.0], [5.0; 3]);
        let ab = run(&a, &b, BooleanOp::Union);
        let chain = run(&ab.body, &c, BooleanOp::Union);
        let all = run_all(&a, &[&b, &c]);
        let mut want = ab.report.warnings.clone();
        want.extend(chain.report.warnings.iter().copied());
        want.sort();
        want.dedup();
        let names = named(&all);
        assert!(
            !names.is_empty() && names.iter().all(|&h| h == Removal::Closed),
            "fold {g}: {names:?}"
        );
        assert_eq!(all.report.warnings, want, "fold {g}");
        assert_eq!(records(&all.body), records(&chain.body), "fold {g}");
        assert_eq!(volume(&all.body), volume(&chain.body), "fold {g}");

        let c = boxed([-5.0 - g, 0.0, 0.0], [5.0; 3]);
        let ab = run(&a, &b, BooleanOp::Union);
        let chain = run(&ab.body, &c, BooleanOp::Union);
        let all = run_all(&a, &[&b, &c]);
        let mut want = named(&ab);
        want.extend(named(&chain));
        assert!(
            !named(&ab).is_empty() && !named(&chain).is_empty(),
            "composed {g}: {want:?}"
        );
        assert_eq!(named(&all), want, "composed {g}");
        assert_eq!(records(&all.body), records(&chain.body), "composed {g}");
        let (v, exact) = (volume(&all.body), volume(&chain.body));
        assert!(
            (v - exact).abs() <= 1e-9 * exact,
            "composed {g}: {v} against {exact}"
        );
    }
}

/// t2's rod (1234X) in the whole operation: a unit rod that rises 1e-7 for each unit of its
/// length, under zero only up to x = 0.1, and a plate whose top is at 9e-6. What they share is
/// under the resolution all along, and lies under the rod up to x = 90. It goes, and the record
/// holds all of it, counted by columns between the rod's bottom and the plate's top.
#[test]
fn a_rod_that_gains_length_across_a_film_is_recorded_whole() {
    let (a, top): (f64, f64) = (1e-7, 9e-6);
    let up = (1.0 + a * a).sqrt();
    let axis = Frame::new(
        Point3::new(0.0, 0.0, up - 0.1 * a),
        Vec3::new(1.0 / up, 0.0, a / up),
        Vec3::Y,
    )
    .unwrap();
    let mm = Length::from_mm;
    let rod = cone(&axis, [mm(1.0); 2], mm(100.0), &Document::default())
        .unwrap()
        .body;
    let (nx, ny, wide) = (1000_u32, 400_u32, 0.005);
    let (dx, dy) = (100.0 / f64::from(nx), 2.0 * wide / f64::from(ny));
    let mut counted = 0.0;
    for i in 0..nx {
        for j in 0..ny {
            let x = (f64::from(i) + 0.5) * dx;
            let y = (f64::from(j) + 0.5) * dy - wide;
            let bottom = a * (x - 0.1) + up * (1.0 - (1.0 - y * y).sqrt());
            counted += (top - bottom).max(0.0) * dx * dy;
        }
    }
    assert!(counted > 2.925e-7, "{counted}");
    let below = boxed([-10.0, -10.0, -5.0], [120.0, 20.0, 5.0]);
    let plate = boxed([-10.0, -10.0, -5.0], [120.0, 20.0, 5.0 + top]);
    // First a trim at zero. The rod's foot below it, 1e-8 deep at x = 0 and gone at x = 0.1, is
    // thinner than the resolution: it stays on the rod, a void filled, and the trimmed rod's own
    // record says so (PF7624). At depth `d` a unit rod is `2 (2 d)^(1/2)` wide and
    // `(4 / 3) 2^(1/2) d^(3/2)` in section, to parts in 1e-8; both are integrated here over the
    // foot's length `l`, with `d = a (l - x)`. The record may take the deepest width over the
    // whole rod, and the resolution for the depth.
    let trimmed = run(&rod, &below, BooleanOp::Subtract);
    assert_eq!(trimmed.body.faces().count(), 3, "the foot stays");
    let (l, zone) = (0.1_f64, Document::default().resolution().zone().mm());
    let shadow = 4.0 / 3.0 * (2.0 * a).sqrt() * l.powf(1.5);
    let foot = 8.0 / 15.0 * 2.0_f64.sqrt() * a.powf(1.5) * l.powf(2.5);
    let widest = 2.0 * (2.0 * a * l).sqrt() * 100.0;
    let [own] = trimmed.body.removed() else {
        panic!("foot: removed {:?}", trimmed.body.removed());
    };
    assert_eq!(own.how, Removal::Closed, "foot");
    assert!(
        own.area >= shadow && own.area <= widest * 1.001,
        "foot: area {} against {shadow} to {widest}",
        own.area
    );
    assert!(
        own.bound >= foot && own.bound <= widest * zone * 1.001,
        "foot: bound {} against {foot}",
        own.bound
    );
    // Then the film, from each: its own record once, after what the operand already carries.
    let trims: [(_, &[Removed], _); 2] =
        [(&rod, &[], "whole"), (&trimmed.body, &[*own], "trimmed")];
    for (body, before, tag) in trims {
        let gone = nothing_left(body, &plate, BooleanOp::Intersect);
        covers_after(&gone, before, Removal::Opened, counted, 40.0, tag);
        let left = run(body, &plate, BooleanOp::Subtract);
        assert_eq!(left.body.faces().count(), 3, "{tag}");
        covers_after(&left, before, Removal::Closed, counted, 40.0, tag);
    }
}
