// Written for solidcorex. Apache-2.0.
//! A size too large or too small is refused naming the size that fits (rows `BL42`, `BL43`):
//!
//! - a 30 x 2 x 10 wall with both top edges chamfered or rounded 1.5: the two bands meet on
//!   the 2-wide top at 1 each. The pin refuses naming 1; rule B (rows `PF3326`, `PF3953`)
//!   builds the two blends' `A ∩ B` (a crease or a ridge along the top's middle). Chamfered
//!   at 1, each edge loses the prism of the right triangle of side 1 along the wall's 30
//!   (`30 d²` in all);
//! - the corner of a 40 x 30 x 20 block chamfered 1, 1, 3: the mitre point of the three planes
//!   is inside the corner while the third chamfer is under `1 + 1`, so the fit is 2 (open);
//!   chamfered 1, 2, 3 the third is as wide as the other two together, so the fit is 3 (open);
//! - a crease turning 5 degrees, rounded 1e-4: within the edge's tolerance, refused naming a
//!   size above it that builds, where 0.5 builds.
//!
//! - a 10 x 10 post on a 50 x 50 x 4 plate, a 5 x 5 opening through the plate at the post's
//!   corner, both foot edges rounded 6 (row `BL38c`, the pin's `post_foot` test): each round
//!   ends on its own cap, and the opening's rim, 5 long, is the room for the plate's foot,
//!   so the fit is 5; at 5 the foot is the rim's far vertex, and the body is the plate and
//!   post with the fillet section `25 (1 - pi/4)` along the two 10-long foot edges.
//!
//! Each fit is then built, and the bodies stay as they came in on the refusal.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, BlendOptions, Chamfer, ChamferCorner, FitSite, InsertError, Size};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;
use scx_testkit::bodies::made::{self, Region, Segment, Span};

use crate::x;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn block(size: [f64; 3]) -> Brep {
    made::block(&Frame::WORLD, size.map(mm), &Document::default())
        .unwrap()
        .body
}

fn edge_at(body: &Brep, q: [f64; 3]) -> EdgeId {
    let q = Point3::new(q[0], q[1], q[2]);
    let mut best = (f64::INFINITY, None);
    for e in body.edges() {
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            let d = (curve.point(interval.mid()) - q).length();
            if d < best.0 {
                best = (d, Some(e.id()));
            }
        }
    }
    assert!(best.0 < 1e-6, "no edge at {q:?}");
    best.1.unwrap()
}

fn ask(edges: &[EdgeId], size: &Size, section: Section) -> BlendAsk {
    BlendAsk {
        edges: edges.to_vec(),
        size: size.clone(),
        section,
    }
}

fn chamfer(edges: &[EdgeId], d: f64) -> BlendAsk {
    ask(edges, &Size::Chamfer(Chamfer::Equal(mm(d))), Section::Chord)
}

/// A chamfer whose two setbacks are given each (`d` both), on `body`: read as one of unequal
/// chamfers, which are not made to meet in a ridge as equal ones are (row `PF8849`).
fn both_ways(body: &Brep, edges: &[EdgeId], d: f64) -> BlendAsk {
    let along = body.edge(edges[0]).unwrap().fins().next().unwrap().face;
    let size = Size::Chamfer(Chamfer::Distances {
        first: mm(d),
        second: mm(d),
        along,
    });
    ask(edges, &size, Section::Chord)
}

fn round(edges: &[EdgeId], r: f64) -> BlendAsk {
    ask(edges, &Size::Radius(mm(r)), Section::Circle)
}

fn run(body: &Brep, asks: &[BlendAsk], opts: &BlendOptions) -> Result<Brep, InsertError> {
    let doc = Document::default();
    let settings = Settings::new().with_budget(1_000_000_000);
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    scx_blend::blend_with(body, asks, opts, &mut cx).map(|b| b.done.body)
}

fn vol(b: &Brep) -> f64 {
    let acc = RelAccuracy::new(1e-10).unwrap();
    volume(
        b,
        acc,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn too_large(e: &InsertError) -> (EdgeId, f64) {
    assert_eq!(e.kind(), ErrorKind::Refused, "{e}");
    match e {
        InsertError::TooLarge { edge, fits, .. } => (*edge, *fits),
        other => panic!("{other}"),
    }
}

fn wall() -> (Brep, [EdgeId; 2]) {
    let b = block([30.0, 2.0, 10.0]);
    let es = [
        edge_at(&b, [15.0, 0.0, 10.0]),
        edge_at(&b, [15.0, 2.0, 10.0]),
    ];
    (b, es)
}

/// The wall's two top edges chamfered 1.5 each, past half its 2-wide top. The pin refuses
/// naming 1 (`TooLarge`); rule B for chamfers (row `PF3953`, ruled by the owner 12-14,
/// re-truthed on purpose, docs/12 `equal-crossing-rounds-built-a-and-b`) builds the two
/// chamfers' `A ∩ B`, a sharp ridge along the top's middle: the wall less the union of the two
/// triangles, `30 (1.5² − 1² / 4)` = 60 (`x::crossing_chamfers`). At the old fit, 1, the two
/// chamfers meet at one line and take `30 d²`, as before.
#[test]
fn a_chamfer_past_half_a_wall_builds_a_ridge() {
    let (b, es) = wall();
    let built = run(&b, &[chamfer(&es, 1.5)], &BlendOptions::default()).unwrap();
    full_clean(&built);
    let want = 600.0 - 30.0 * x::crossing_chamfers(1.5, 2.0);
    assert!(
        (vol(&built) - want).abs() < 1e-8,
        "{} vs {want}",
        vol(&built)
    );
    let built = run(&b, &[chamfer(&es, 1.0)], &BlendOptions::default()).unwrap();
    let removed = vol(&b) - vol(&built);
    assert!((removed - 30.0).abs() <= 1e-8 * removed, "{removed}");
}

/// The wall's two top edges rounded 1.5 each, past half its 2-wide top: the pin's
/// `a_round_larger_than_its_faces_is_refused_with_the_size_that_fits` (`pt-bd0da9f55677d1b6`).
/// The pin refuses naming 1 (`TooLarge`); rule B (row `PF3326`, ruled by the owner 12-13,
/// re-truthed on purpose, docs/12 `equal-crossing-rounds-built-a-and-b`) builds the two rounds'
/// `A ∩ B`, a crease along the top's middle: 571.876557235 (`x::crossing_corners`, as `t_fillets`
/// `TRUTHS`). The old fit, 1, builds too.
#[test]
fn a_round_past_half_a_wall_builds_a_and_b() {
    let (b, es) = wall();
    let built = run(&b, &[round(&es, 1.5)], &BlendOptions::default()).unwrap();
    full_clean(&built);
    let want = 600.0 - 30.0 * x::crossing_corners(1.5, 2.0);
    assert!(
        (vol(&built) - want).abs() < 1e-8,
        "{} vs {want}",
        vol(&built)
    );
    assert!((want - 571.876_557_235).abs() < 1e-8, "{want}");
    run(&b, &[round(&es, 1.0)], &BlendOptions::default()).unwrap();
}

/// The wall's two top edges rounded 1.5 and 1.2, and 1.5 and 1.5001, two asks: the bands cross
/// on the 2-wide top and the smaller ball, past half the top (`2r > 2`), has no room beside
/// the larger round's cylinder, so no one-after-the-other body exists (row `PF3281`'s gate).
/// Main refused both `BandsCross`; the larger-first passes refused them `Unrolled` with no
/// site. Rule B (the owner's 12-13 ruling, restated 12-14) builds the two rounds' `A ∩ B`, a
/// crease where their arcs meet: the wall less the union of the two corner sections
/// (`x::crossing_corners_unequal`), in either order of the asks.
#[test]
fn unequal_rounds_past_half_a_wall_build_a_and_b() {
    let (b, es) = wall();
    for (r0, r1) in [(1.5, 1.2), (1.2, 1.5), (1.5, 1.5001)] {
        let asks = [round(&es[..1], r0), round(&es[1..], r1)];
        let built =
            run(&b, &asks, &BlendOptions::default()).unwrap_or_else(|e| panic!("{r0} {r1}: {e:?}"));
        full_clean(&built);
        let want = 600.0 - 30.0 * x::crossing_corners_unequal(r0.max(r1), r0.min(r1), 2.0);
        assert!(
            (vol(&built) - want).abs() < 1e-8,
            "{r0} {r1}: {} vs {want}",
            vol(&built)
        );
    }
}

/// A 30-long T: a 20 x 12 base with a 2-wide, 8-high wall on its middle. The wall's two top
/// edges chamfered 1.5 tie (rule B, row `PF3953`, `A ∩ B`); the base's two floor edges
/// chamfered 10.5 and 10, each by two distances, still overlap on the 20-wide floor. The refusal names the floor
/// pair's own fit (a floor edge, the floor), not the tied pair's smaller one on the wall's
/// top: the overlap is read again without the carried edge, and its fit too.
#[test]
fn a_tie_beside_overlapping_chamfers_names_the_pair_that_still_overlaps() {
    let doc = Document::default();
    let pts = [
        (0.0, 0.0),
        (20.0, 0.0),
        (20.0, 12.0),
        (11.0, 12.0),
        (11.0, 20.0),
        (9.0, 20.0),
        (9.0, 12.0),
        (0.0, 12.0),
    ];
    let segs = (0..pts.len())
        .map(|i| {
            let (a, b) = (pts[i], pts[(i + 1) % pts.len()]);
            Segment::line(Point2::new(a.0, a.1), Point2::new(b.0, b.1))
        })
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let b = made::extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(30.0)), &doc)
        .unwrap()
        .body;
    let wall = [
        edge_at(&b, [9.0, 20.0, 15.0]),
        edge_at(&b, [11.0, 20.0, 15.0]),
    ];
    let floor = [
        edge_at(&b, [0.0, 0.0, 15.0]),
        edge_at(&b, [20.0, 0.0, 15.0]),
    ];
    // the wall's tie alone builds
    run(&b, &[chamfer(&wall, 1.5)], &BlendOptions::default()).unwrap();
    let asks = [
        chamfer(&wall, 1.5),
        both_ways(&b, &floor[..1], 10.5),
        both_ways(&b, &floor[1..], 10.0),
    ];
    let err = run(&b, &asks, &BlendOptions::default()).unwrap_err();
    let (edge, fits) = too_large(&err);
    assert!(floor.contains(&edge), "{err:?}");
    assert!(fits > 1.5, "{err:?}");
    let fa: Vec<FaceId> = b.edge(floor[0]).unwrap().fins().map(|f| f.face).collect();
    let shared = b
        .edge(floor[1])
        .unwrap()
        .fins()
        .map(|f| f.face)
        .find(|f| fa.contains(f));
    assert_eq!(Some(site(&err).face), shared, "{err:?}");
    // equal chamfers of those sizes meet in a ridge too (row PF8849): each pair takes its two
    // triangles less the one they share
    let asks = [
        chamfer(&wall, 1.5),
        chamfer(&floor[..1], 10.5),
        chamfer(&floor[1..], 10.0),
    ];
    let got = run(&b, &asks, &BlendOptions::default()).unwrap();
    let floors = (10.5 * 10.5 + 10.0 * 10.0) / 2.0 - 0.5 * 0.5 / 4.0;
    let want = 30.0 * (256.0 - x::crossing_chamfers(1.5, 2.0) - floors);
    assert!((vol(&got) - want).abs() < 1e-6, "{} {want}", vol(&got));
}

/// `b` checks Full-clean.
fn full_clean(b: &Brep) {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let found = scx_check::check(b, &mut cx, scx_check::Scope::Full).unwrap();
    assert!(found.list.is_empty(), "{:?}", found.list);
}

/// Where a refusal's fit is bound (#24997).
fn site(e: &InsertError) -> FitSite {
    match e {
        InsertError::TooLarge { site: Some(s), .. } => *s,
        other => panic!("no site: {other}"),
    }
}

/// The wall's top face (z = 10), the face its two top edges share.
fn top(b: &Brep, es: [EdgeId; 2]) -> FaceId {
    let fa: Vec<FaceId> = b.edge(es[0]).unwrap().fins().map(|f| f.face).collect();
    b.edge(es[1])
        .unwrap()
        .fins()
        .map(|f| f.face)
        .find(|f| fa.contains(f))
        .unwrap()
}

/// The refusals name where the bound is (the pin's `BandFit`): the bands of two chamfers of
/// different setbacks (1.5 and 1.2, each given as two distances) meet on the wall's top, at a point between the edges; a
/// round's band and a chamfer's (1.5 each) meet on it, found by a search of sizes, which names
/// no point. (Equal chamfers or equal rounds there build `A ∩ B` under rule B, rows `PF3326`,
/// `PF3953`, [`a_chamfer_past_half_a_wall_builds_a_ridge`]; a rail off its face, the pin's
/// `FaceFit`, is `fit::tests`.)
#[test]
fn a_fit_names_the_face_and_point_where_the_bands_meet() {
    let (b, es) = wall();
    let face = top(&b, es);
    let on_top = |p: Point3| p.y > 0.0 && p.y < 2.0 && (p.z - 10.0).abs() < 1e-6;
    let asks = [both_ways(&b, &es[..1], 1.5), both_ways(&b, &es[1..], 1.2)];
    let s = site(&run(&b, &asks, &BlendOptions::default()).unwrap_err());
    assert_eq!(s.face, face);
    let at = s.at.unwrap();
    assert!(on_top(at) && at.x > 0.0 && at.x < 30.0, "{at:?}");
    let asks = [round(&es[..1], 1.5), chamfer(&es[1..], 1.5)];
    let s = site(&run(&b, &asks, &BlendOptions::default()).unwrap_err());
    assert_eq!((s.face, s.at), (face, None));
}

#[test]
fn a_chamfer_past_its_neighbours_at_a_corner_names_the_size_that_closes_it() {
    let b = block([40.0, 30.0, 20.0]);
    let es = [
        edge_at(&b, [20.0, 30.0, 20.0]),
        edge_at(&b, [40.0, 15.0, 20.0]),
        edge_at(&b, [40.0, 30.0, 10.0]),
    ];
    for (sizes, open) in [([1.0, 1.0, 3.0], 2.0), ([1.0, 2.0, 3.0], 3.0)] {
        for corner in [ChamferCorner::Mitre, ChamferCorner::Facet] {
            let opts = BlendOptions {
                chamfer_corner: corner,
                ..BlendOptions::default()
            };
            let asks: Vec<BlendAsk> = es
                .iter()
                .zip(sizes)
                .map(|(e, d)| chamfer(&[*e], d))
                .collect();
            let (edge, fits) = too_large(&run(&b, &asks, &opts).unwrap_err());
            assert_eq!(edge, es[2], "{sizes:?} {corner:?}");
            assert!(
                fits < open && fits > open - 1e-3,
                "{sizes:?} {corner:?}: {fits}"
            );
            // the fit builds
            let mut at = asks.clone();
            at[2] = chamfer(&[es[2]], fits);
            run(&b, &at, &opts).unwrap();
        }
    }
}

#[test]
fn a_round_within_the_tolerance_of_a_crease_names_the_least_that_changes_the_part() {
    let doc = Document::default();
    let pts = [
        (0.0, 0.0),
        (10.0, 0.0),
        (20.0, 0.875),
        (20.0, 10.0),
        (0.0, 10.0),
    ];
    let segs = (0..pts.len())
        .map(|i| {
            let (a, b) = (pts[i], pts[(i + 1) % pts.len()]);
            Segment::line(Point2::new(a.0, a.1), Point2::new(b.0, b.1))
        })
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let b = made::extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(5.0)), &doc)
        .unwrap()
        .body;
    let e = edge_at(&b, [10.0, 0.0, 2.5]);
    let err = run(&b, &[round(&[e], 1e-4)], &BlendOptions::default()).unwrap_err();
    assert_eq!(err.kind(), ErrorKind::Refused, "{err}");
    let InsertError::TooSmall { edge, fits } = err else {
        panic!("{err}");
    };
    assert_eq!(edge, e);
    // the least radius that moves the part past its zone at the crease's middle and spans
    // eight zones across it (the faces turn by the slope of (10, 0.875))
    let zone = doc.resolution().zone().mm();
    let turn = fmath::atan(0.875 / 10.0);
    let least = (zone / (1.0 / fmath::cos(0.5 * turn) - 1.0))
        .max(8.0 * zone / (2.0 * fmath::sin(0.5 * turn)) * (1.0 + 1e-6));
    assert!((fits - least).abs() <= 1e-9 * least, "{fits} != {least}");
    run(&b, &[round(&[e], fits)], &BlendOptions::default()).unwrap();
    run(&b, &[round(&[e], 0.5)], &BlendOptions::default()).unwrap();
}

fn moved_block(lo: [f64; 3], size: [f64; 3]) -> Brep {
    let frame = Frame::new(
        Point3::new(lo[0], lo[1], lo[2]),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    made::block(&frame, size.map(mm), &Document::default())
        .unwrap()
        .body
}

fn combine(a: &Brep, b: &Brep, op: BooleanOp) -> Brep {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, op, &mut cx).unwrap().body
}

#[test]
fn rounds_ending_apart_past_an_openings_rim_name_its_length_and_build_at_it() {
    let plate = moved_block([0.0; 3], [50.0, 50.0, 4.0]);
    let post = moved_block([0.0, 0.0, 4.0], [10.0, 10.0, 30.0]);
    let opening = moved_block([10.0, 10.0, -1.0], [5.0, 5.0, 6.0]);
    let b = combine(
        &combine(&plate, &post, BooleanOp::Union),
        &opening,
        BooleanOp::Subtract,
    );
    let es = [edge_at(&b, [10.0, 5.0, 4.0]), edge_at(&b, [5.0, 10.0, 4.0])];
    let err = run(&b, &[round(&es, 6.0)], &BlendOptions::default()).unwrap_err();
    let (edge, fits) = too_large(&err);
    assert!(es.contains(&edge), "{edge:?}");
    assert!((fits - 5.0).abs() <= 1e-9, "{fits}");
    let built = run(&b, &[round(&es, fits)], &BlendOptions::default()).unwrap();
    let want = 12_900.0 + 20.0 * 25.0 * (1.0 - std::f64::consts::PI / 4.0);
    let got = vol(&built);
    assert!((got - want).abs() <= 1e-9 * want, "{got} {want}");
}

/// The pin's `a_round_running_into_a_boss_is_cut_off_by_its_wall` (#24997, PF1375; since the
/// pin's #3466, row `PF5313`): a 40 x 20 x 10 block with a boss R2, 3 tall, about (8, 2.7) on
/// its top, whose foot comes within 0.7 of the front face at (8, 0.7, 10). The front top edge
/// rounded 1: its rail on the top runs 1 in from the edge, so it would leave the top across
/// the boss's foot into the boss's material. This was refused naming the largest radius that
/// fits (0.7, open); the round now keeps its radius and the boss's wall, carried on down into
/// the block, cuts it off: the boss stays whole.
///
/// The volume: the round takes off `(1 - pi/4) r^2` along the 40-long edge, less what lies in
/// the boss's column, where at the distance `y` from the front face (`y < r`) it takes the
/// height `r - sqrt(r^2 - (r - y)^2)` over the boss's chord there, `2 sqrt(4 - (y - 2.7)^2)`.
/// With `y = 2.7 - 2 cos(phi)` (no endpoint singularity at the circle's nearest point) that is
/// an integral over `phi` in `[0, acos(1.7 / 2)]`, Simpson on 2000 intervals.
#[test]
fn a_round_running_into_a_boss_is_cut_off_by_its_wall() {
    use std::f64::consts::PI;
    let doc = Document::default();
    let block = block([40.0, 20.0, 10.0]);
    let foot = Frame::new(
        Point3::new(8.0, 2.7, 10.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let boss = made::cylinder(&foot, mm(2.0), mm(3.0), &doc).unwrap().body;
    let b = combine(&block, &boss, BooleanOp::Union);
    let e = edge_at(&b, [20.0, 0.0, 10.0]);
    let before = 8_000.0 + PI * 4.0 * 3.0;
    assert!((vol(&b) - before).abs() <= 1e-9 * before);
    let r = 1.0_f64;
    let built = run(&b, &[round(&[e], r)], &BlendOptions::default()).unwrap();
    full_clean(&built);
    let top = fmath::acos(1.7_f64 / 2.0);
    let n = 2000_u32;
    let mut sum = 0.0;
    for i in 0..=n {
        let phi = top * f64::from(i) / f64::from(n);
        let y = 2.7 - 2.0 * fmath::cos(phi);
        let height = r - (r * r - (r - y) * (r - y)).max(0.0).sqrt();
        let f = height * 4.0 * fmath::sin(phi) * 2.0 * fmath::sin(phi);
        let w = if i == 0 || i == n {
            1.0
        } else if i % 2 == 1 {
            4.0
        } else {
            2.0
        };
        sum += w * f;
    }
    let kept = sum * top / f64::from(n) / 3.0;
    let want = before - 40.0 * (1.0 - PI / 4.0) * r * r + kept;
    let got = vol(&built);
    assert!((got - want).abs() <= 1e-7 * want, "{got} {want}");
}

/// Asks of several sizes hold their ratios at the size named (row `PF7080`). The wall's two top
/// edges chamfered 1.5 and 1.2, each given as two distances, meet where the smaller is `2 * 1.2 / 2.7`, 0.889, which is named
/// less the fit's margin, and every ask in that ratio builds. With the two bottom edges
/// chamfered 5 and 4.9 as well, that ratio leaves them 3.7 and 3.6 on a face 2 wide: refused at
/// it, so no size is named.
#[test]
fn a_size_named_for_asks_of_several_sizes_builds_in_their_ratio() {
    let (b, es) = wall();
    let run = |asks: &[BlendAsk]| run(&b, asks, &BlendOptions::default());
    let two = |k: f64| {
        [
            both_ways(&b, &es[..1], 1.5 * k),
            both_ways(&b, &es[1..], 1.2 * k),
        ]
    };
    let (edge, fits) = too_large(&run(&two(1.0)).unwrap_err());
    assert_eq!(edge, es[1]);
    assert!(fits < 2.0 * 1.2 / 2.7 && fits > 0.88, "{fits}");
    run(&two(fits / 1.2)).unwrap();
    let foot = [edge_at(&b, [15.0, 0.0, 0.0]), edge_at(&b, [15.0, 2.0, 0.0])];
    let mut four = two(1.0).to_vec();
    four.extend([
        both_ways(&b, &foot[..1], 5.0),
        both_ways(&b, &foot[1..], 4.9),
    ]);
    let (_, fits) = too_large(&run(&four).unwrap_err());
    assert_eq!(fits.to_bits(), 0.0_f64.to_bits(), "{fits}");
    // equal chamfers of 1.5 and 1.2 build as asked, a ridge (row PF8849)
    let ridge = run(&[chamfer(&es[..1], 1.5), chamfer(&es[1..], 1.2)]).unwrap();
    let want = 600.0 - 30.0 * ((1.5 * 1.5 + 1.2 * 1.2) / 2.0 - 0.7 * 0.7 / 4.0);
    assert!((vol(&ridge) - want).abs() < 1e-6, "{} {want}", vol(&ridge));
}

/// A plate 3 wide along its edge `b`, whose edges `a` and `b` would meet square but for a corner
/// cut 2 off each; `c` runs along `b` on the strip's other side. Rounded 1.5, `a` and `b` cross
/// past both edges' ends, 1.5 from where they would meet; `b`'s 1.5 and `c`'s 1.9 on the strip 3
/// wide cross all along it, which no order of turns builds. In every order of the asks (row
/// PF7080, t2 1230J: the crossing of `a` and `b` is passed over in the search, not its end).
#[test]
fn a_crossing_past_ends_does_not_hide_one_in_the_middle() {
    let doc = Document::default();
    let ends = [
        (0.0, 2.0),
        (2.0, 0.0),
        (40.0, 0.0),
        (40.0, 3.0),
        (12.0, 3.0),
        (12.0, 20.0),
        (0.0, 20.0),
    ]
    .map(|(x, y)| Point2::new(x, y));
    let next = |i: usize| ends[(i + 1) % ends.len()];
    let segs = (0..ends.len())
        .map(|i| Segment::line(ends[i], next(i)))
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let span = Span::new(mm(0.0), mm(10.0));
    let b = made::extrude(&region, &Frame::WORLD, span, &doc)
        .unwrap()
        .body;
    let edge = |i: usize| {
        let (p, q) = (ends[i], next(i));
        edge_at(&b, [0.5 * (p.x + q.x), 0.5 * (p.y + q.y), 10.0])
    };
    let [a, long, c] = [edge(6), edge(1), edge(3)];
    let asks = [round(&[a], 1.5), round(&[long], 1.5), round(&[c], 1.9)];
    let opts = BlendOptions::default();
    // alone, the two that cross past their ends are built in turns
    full_clean(&run(&b, &asks[..2], &opts).unwrap());
    for order in [
        [0, 1, 2],
        [0, 2, 1],
        [1, 0, 2],
        [1, 2, 0],
        [2, 0, 1],
        [2, 1, 0],
    ] {
        let got = run(&b, &order.map(|i| asks[i].clone()), &opts).unwrap_err();
        let InsertError::BandsCross {
            edges,
            past_ends,
            near_ends,
            ..
        } = &got
        else {
            panic!("{order:?}: {got:?}");
        };
        assert!(edges.contains(&long) && edges.contains(&c), "{got:?}");
        assert!(past_ends.is_empty() && near_ends.is_empty(), "{got:?}");
    }
}

/// Two rounds that cross past both their edges' ends and again along them, and a third across
/// the middle of one, which build in every order (row PF7080, t2 1230J): on top of a plate 3
/// thick, `b` is an arc of radius 100 over the straight edge `a`. Rounded 1.5, their rails cross
/// at `x = -24`, past the left ends of both, and at `24`, short of the right ones by 4.5, where
/// the arc comes down to 1.82 over `a`; `c`, the edge under `a`, rounded 1.7 crosses `a`'s on the
/// side 3 high. Each round takes what its own ball leaves, and the body is what none takes:
/// 670.476418 by quadrature of the plate's height over its outline, outside the kernel.
#[test]
fn a_pair_that_crosses_past_its_ends_and_inside_builds_beside_a_third() {
    let doc = Document::default();
    // the rails, of radius 98.5 and at 1.5, meet at 24 either side
    let centre = Point2::new(0.0, 1.5 - (98.5_f64 * 98.5 - 576.0).sqrt());
    let on = |x: f64| Point2::new(x, (10_000.0 - x * x).sqrt() + centre.y);
    let (left, right) = (on(-24.3), on(28.5));
    let (from, to) = (Point2::new(-23.9, 0.0), Point2::new(28.5, 0.0));
    let segs = vec![
        Segment::line(left, from),
        Segment::line(from, to),
        Segment::line(to, right),
        Segment::arc(centre, right, left, Sense::Forward),
    ];
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let span = Span::new(mm(0.0), mm(3.0));
    let body = made::extrude(&region, &Frame::WORLD, span, &doc)
        .unwrap()
        .body;
    let a = edge_at(&body, [2.3, 0.0, 3.0]);
    // the arc's middle is square to its chord
    let (dx, dy) = (right.x - left.x, right.y - left.y);
    let by = 100.0 / fmath::hypot(dx, dy);
    let b = edge_at(&body, [-dy * by, dx * by + centre.y, 3.0]);
    let c = edge_at(&body, [2.3, 0.0, 0.0]);
    let asks = [round(&[a], 1.5), round(&[b], 1.5), round(&[c], 1.7)];
    for order in [
        [0, 1, 2],
        [0, 2, 1],
        [1, 0, 2],
        [1, 2, 0],
        [2, 0, 1],
        [2, 1, 0],
    ] {
        let these = order.map(|i| asks[i].clone());
        let got = run(&body, &these, &BlendOptions::default())
            .unwrap_or_else(|e| panic!("{order:?}: {e:?}"));
        full_clean(&got);
        let v = vol(&got);
        assert!((v - 670.476_418_2).abs() < 1e-5, "{order:?}: {v}");
    }
}
