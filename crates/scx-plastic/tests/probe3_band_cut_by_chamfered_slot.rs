// Written for solidcorex. Apache-2.0.
//! A revolved band cut by a cylinder whose debossed slot's floor chamfer is as deep as the
//! slot, so the chamfer meets the rim (pin #28779 and #29445), as scx tests.
//!
//! - #28779, pin test `crates/engine/tests/unit/boolean_regression_tests.rs::
//!   cutting_revolved_band_with_debossed_pocket_chamfer_meeting_rim`: a sleeve (r 22, 20 high)
//!   with a stadium slot (lines at x = +-0.5, z 6..8, half circles about (0, 6) and (0, 8)) debossed 0.2 and its floor chamfered by
//!   0.2 and by `0.2 - 1e-12`; a band (r 21 to 22, z 4 to 10) cut by the sleeve, the sleeve
//!   kept. The pin's asserts: no validity message, one shell, 11 to 12 merged faces, volume
//!   in (0.42, 0.425) (the chamfered pocket 0.4226, a little less for the curvature), the
//!   centroid at x = 0 and z = 7 within 1e-6.
//! - #29445, pin test `crates/engine/tests/unit/boolean_regression_tests.rs::
//!   a_band_cut_by_a_cylinder_with_a_full_depth_chamfered_pocket_split_at_an_arc_builds`: a
//!   sleeve (r 30, 40 high) with a slot 6 x 1.5 with half-round ends (z 14.25 to 15.75)
//!   debossed 0.3, its floor chamfered 0.3 (the full depth), a band (r 29 to 30, z 11 to 19)
//!   cut by it, the sleeve kept; the right end drawn as one arc or as two quarter arcs. The
//!   pin's asserts: every body valid, band and sleeve volumes equal to 1e-6 between the two
//!   drawings, band + sleeve = the cylinder to 1e-6 relative, and the band inside
//!   `(pocket - fill, pocket)` with `pocket = area / R * (R^2 - (R - 0.3)^2) / 2` and
//!   `fill = 0.3^2 / 2 * (2 length + pi width)`.
//!
//! The pin's sleeve has the sketch at the tangent plane y = R (x along -x, y along +z).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use core::f64::consts::PI;
use std::collections::BTreeMap;

use scx_blend::{BlendAsk, Chamfer, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, Face};
use scx_check::{Class, Scope, Undecided, Why, check};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Owed, Proofs};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_plastic::emboss::{CylinderEmboss, emboss_cylinder};
use scx_surface::blend::Section;
use scx_surface::{Definition, Surface};
use scx_testkit::bodies::made::cylinder;

fn with_cx<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    with_proofs(Proofs::Prove, f)
}

fn with_proofs<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

fn frame(o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    Frame::new(
        Point3::new(o[0], o[1], o[2]),
        Vec3::new(z[0], z[1], z[2]),
        Vec3::new(x[0], x[1], x[2]),
    )
    .unwrap()
}

/// The volume and the centroid.
fn props(b: &Brep) -> (f64, Point3) {
    let spec = MassSpec::new(RelAccuracy::new(1e-12).unwrap()).with_about(Point3::ORIGIN);
    let m = mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    let c = m.centroid().unwrap();
    (m.volume, c)
}

fn upright(r: f64, z0: f64, h: f64) -> Brep {
    cylinder(
        &frame([0.0, 0.0, z0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        Length::from_mm(r),
        Length::from_mm(h),
        &Document::default(),
    )
    .unwrap()
    .body
}

/// The band `r - 1 .. r` over `z0 .. z1`.
fn band(proofs: Proofs, r: f64, z0: f64, z1: f64) -> Brep {
    let outer = upright(r, z0, z1 - z0);
    let inner = upright(r - 1.0, z0 - 1.0, z1 - z0 + 2.0);
    with_proofs(proofs, |cx| {
        boolean(&outer, &inner, BooleanOp::Subtract, cx)
    })
    .unwrap()
    .body
}

/// The edges of `b` lying at radius `r` about the z axis, on the slot's side (y > 0).
fn floor_edges(b: &Brep, r: f64) -> Vec<EdgeId> {
    b.edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            (0..=8).all(|k| {
                let t = interval.min() + (interval.max() - interval.min()) * f64::from(k) / 8.0;
                let q = curve.point(t);
                ((q.x * q.x + q.y * q.y).sqrt() - r).abs() < 1e-5 && q.y > 0.0
            })
        })
        .map(scx_brep::Edge::id)
        .collect()
}

/// `sleeve` with the `region` sunk `depth` into its wall at the plane y = r, the floor edges
/// then chamfered by `chamfer` (a chord section).
fn slotted(proofs: Proofs, r: f64, height: f64, region: Region, depth: f64, chamfer: f64) -> Brep {
    let base = upright(r, 0.0, height);
    let plane = frame([0.0, r, 0.0], [0.0, 1.0, 0.0], [-1.0, 0.0, 0.0]);
    let e = CylinderEmboss {
        regions: &[region],
        plane,
        at: None,
        depth: -depth,
    };
    let pocket = with_proofs(proofs, |cx| emboss_cylinder(&base, &e, cx))
        .unwrap()
        .body
        .body()
        .clone();
    let edges = floor_edges(&pocket, r - depth);
    assert!(!edges.is_empty());
    let ask = BlendAsk {
        edges,
        size: Size::Chamfer(Chamfer::Equal(Length::from_mm(chamfer))),
        section: Section::Chord,
    };
    with_proofs(proofs, |cx| blend(&pocket, &[ask], cx))
        .unwrap()
        .done
        .body
        .clone()
}

fn solid_shells(b: &Brep) -> Vec<usize> {
    b.regions()
        .filter(|r| r.is_solid())
        .map(|r| r.shells().count())
        .collect()
}

/// What the Full check leaves undecided on the slot of #29445, its round end drawn as one arc,
/// before the cut and after it.
const SLOT_WHOLE: &[(&str, usize)] = &[
    ("crossing chamfer wall", 2),
    ("crossing cylinder wall", 2),
    ("crossing other wall", 4),
    ("order chamfer wall", 2),
    ("order cylinder wall", 2),
];
/// The same with the round end drawn as two quarter arcs.
const SLOT_SPLIT: &[(&str, usize)] = &[
    ("crossing chamfer wall", 5),
    ("crossing cylinder wall", 3),
    ("crossing other wall", 4),
    ("crossing wall wall", 1),
    ("order chamfer wall", 3),
    ("order cylinder wall", 3),
    ("order wall wall", 1),
];
/// The same for #29753's round pocket chamfered as deep as it is, in the wider band.
const ROUND: &[(&str, usize)] = &[
    ("crossing chamfer wall", 8),
    ("crossing cylinder wall", 4),
    ("crossing wall wall", 2),
    ("order chamfer wall", 4),
    ("order cylinder wall", 4),
    ("order wall wall", 2),
];

/// The Full check has no finding and calls `b` a solid. Two things it does not decide on a
/// procedural face (the wrapped walls and the traced chamfer), as on the chamfered pocket
/// before any cut (`emboss_round_chamfer.rs`): the face's crossing with another, and the order
/// of the faces round an edge of it over a piece it cannot enclose. Nothing else may stay
/// undecided, and of these no more than `open` lists: each kind of pair or edge by its faces'
/// kinds, with how many there may be. One list serves both proof modes: a body built under
/// [`Proofs::Sample`] may leave fewer, never more nor another kind.
fn sound(b: &Brep, what: &str, open: &[(&str, usize)]) {
    let report = with_cx(|cx| check(b, cx, Scope::Full).unwrap());
    assert!(
        report.list.is_empty() && report.class == Class::Solid,
        "{what}: {report:?}"
    );
    let procedural = |f: Face<'_>| matches!(f.surface(), Surface::Procedural(_));
    let kind = |f: Face<'_>| match f.surface() {
        Surface::Procedural(p) => match p.definition() {
            Definition::Blend(_) => "chamfer",
            _ => "wall",
        },
        Surface::Plane(_) => "plane",
        Surface::Cylinder(_) => "cylinder",
        Surface::Nurbs(_) => "net",
        // a cone, a sphere or a torus
        _ => "other",
    };
    let named = |of: &str, mut kinds: Vec<&str>| {
        kinds.sort_unstable();
        format!("{of} {}", kinds.join(" "))
    };
    let mut found: BTreeMap<String, usize> = BTreeMap::new();
    let of = |f| procedural(b.face(f).unwrap());
    let beside = |e| {
        b.faces()
            .filter(|f| f.uses().any(|u| u.edge().id() == e))
            .any(procedural)
    };
    for u in &report.undecided {
        let known = match u {
            Undecided::SsiRefused { a, b, cause } => {
                cause.name() == "ssi_procedural" && (of(*a) || of(*b))
            }
            Undecided::RadialOrder { edge, why, .. } => {
                matches!(why, Why::Enclosure) && beside(*edge)
            }
            _ => false,
        };
        assert!(known, "{what}: {u:?}");
        let name = match u {
            Undecided::SsiRefused { a, b: other, .. } => named(
                "crossing",
                vec![kind(b.face(*a).unwrap()), kind(b.face(*other).unwrap())],
            ),
            Undecided::RadialOrder { edge, .. } => named(
                "order",
                b.edge(*edge)
                    .unwrap()
                    .uses()
                    .map(|u| kind(u.lp().face()))
                    .collect(),
            ),
            _ => String::new(),
        };
        *found.entry(name).or_default() += 1;
    }
    for (kind, n) in &found {
        let most = open.iter().find(|(k, _)| k == kind).map_or(0, |x| x.1);
        assert!(
            *n <= most,
            "{what}: the check leaves {n} of {kind} undecided, {most} allowed: {found:?}"
        );
    }
}

/// Pin #28779, `cutting_revolved_band_with_debossed_pocket_chamfer_meeting_rim`: the slot's
/// floor chamfer as deep as the slot (0.2, and a hair under it) meets the rim at each round
/// end's apex; the band cut by the sleeve is the chamfered pocket's cast, one shell, volume
/// 0.42 to 0.425, centroid (0, y, 7) with x within 1e-6 of 0 and z of 7. The pin counts 11 or
/// 12 merged faces; scx counts its own faces, so the count is asserted loosely (9 to 16).
#[test]
#[ignore = "PF5043 #28779 the sense of a loop of the band does not show (LoopSense, face 0)"]
fn probe3_band_cut_by_chamfer_meeting_the_rim() {
    let p = Point2::new;
    let slot = || {
        Region::new(
            vec![
                Segment::line(p(-0.5, 6.0), p(-0.5, 8.0)),
                Segment::arc(p(0.0, 8.0), p(-0.5, 8.0), p(0.5, 8.0), Sense::Reversed),
                Segment::line(p(0.5, 8.0), p(0.5, 6.0)),
                Segment::arc(p(0.0, 6.0), p(0.5, 6.0), p(-0.5, 6.0), Sense::Reversed),
            ],
            vec![],
            Document::default().resolution(),
        )
        .unwrap()
    };
    for chamfer in [0.2_f64, 0.2_f64 - 1e-12] {
        let sleeve = slotted(Proofs::Prove, 22.0, 20.0, slot(), 0.2, chamfer);
        let band = band(Proofs::Prove, 22.0, 4.0, 10.0);
        let cut = with_cx(|cx| boolean(&band, &sleeve, BooleanOp::Subtract, cx))
            .unwrap_or_else(|e| panic!("chamfer {chamfer}: {e:?}"))
            .body;
        sound(&cut, &format!("chamfer {chamfer}"), &[]);
        assert_eq!(solid_shells(&cut), vec![1], "chamfer {chamfer}");
        let faces = cut.faces().len();
        assert!(
            (9..=16).contains(&faces),
            "chamfer {chamfer}: {faces} faces"
        );
        let (volume, c) = props(&cut);
        assert!(
            volume > 0.42 && volume < 0.425,
            "chamfer {chamfer}: volume {volume}"
        );
        assert!(c.x.abs() < 1e-6, "chamfer {chamfer}: centroid {c:?}");
        assert!(
            (c.z - 7.0).abs() < 1e-6,
            "chamfer {chamfer}: centroid {c:?}"
        );
    }
}

/// Pin #29445, `a_band_cut_by_a_cylinder_with_a_full_depth_chamfered_pocket_split_at_an_arc_builds`:
/// the same cut with the slot's right half round drawn as one arc or as two quarter arcs;
/// the pin's cut with two quarter arcs failed in the merge ("the radial sector search at a
/// common edge found no face use of the other operand").
#[test]
fn probe3_band_cut_by_full_depth_chamfered_slot_split_at_an_arc() {
    slot_split_at_an_arc(Proofs::Prove);
}

/// The same with every body built under [`Proofs::Sample`], and held to the same.
#[test]
fn a_band_cut_by_a_full_depth_chamfered_slot_is_sound_built_under_sample() {
    slot_split_at_an_arc(Proofs::Sample);
}

fn slot_split_at_an_arc(proofs: Proofs) {
    const R: f64 = 30.0;
    const HEIGHT: f64 = 40.0;
    const DEPTH: f64 = 0.3;
    const HALF: f64 = 3.0;
    const ZLO: f64 = 14.25;
    const ZHI: f64 = 15.75;
    let p = Point2::new;
    let (end, zc) = ((ZHI - ZLO) / 2.0, (ZHI + ZLO) / 2.0);
    let region = |split_end: bool| {
        let mut segs = vec![Segment::line(p(-HALF, ZLO), p(HALF, ZLO))];
        if split_end {
            segs.push(Segment::arc(
                p(HALF, zc),
                p(HALF, ZLO),
                p(HALF + end, zc),
                Sense::Forward,
            ));
            segs.push(Segment::arc(
                p(HALF, zc),
                p(HALF + end, zc),
                p(HALF, ZHI),
                Sense::Forward,
            ));
        } else {
            segs.push(Segment::arc(
                p(HALF, zc),
                p(HALF, ZLO),
                p(HALF, ZHI),
                Sense::Forward,
            ));
        }
        segs.push(Segment::line(p(HALF, ZHI), p(-HALF, ZHI)));
        segs.push(Segment::arc(
            p(-HALF, zc),
            p(-HALF, ZHI),
            p(-HALF, ZLO),
            Sense::Forward,
        ));
        Region::new(segs, vec![], Document::default().resolution()).unwrap()
    };
    let run = |split_end: bool| {
        let sleeve = slotted(proofs, R, HEIGHT, region(split_end), DEPTH, DEPTH);
        let open = if split_end { SLOT_SPLIT } else { SLOT_WHOLE };
        sound(&sleeve, &format!("split end {split_end}: sleeve"), open);
        let band = band(proofs, R, 11.0, 19.0);
        let cut = with_proofs(proofs, |cx| {
            boolean(&band, &sleeve, BooleanOp::Subtract, cx)
        })
        .unwrap_or_else(|e| panic!("split end {split_end}: {e:?}"))
        .body;
        sound(&cut, &format!("split end {split_end}: band"), open);
        (props(&cut).0, props(&sleeve).0)
    };
    let (band, sleeve) = run(true);
    let (band_whole, sleeve_whole) = run(false);
    // Drawing a half-round end as two quarter arcs changes no geometry.
    assert!((band - band_whole).abs() < 1e-6, "{band} vs {band_whole}");
    assert!(
        (sleeve - sleeve_whole).abs() < 1e-6,
        "{sleeve} vs {sleeve_whole}"
    );
    // The band keeps exactly the pocket, which the cylinder (kept) lost.
    let cylinder = PI * R * R * HEIGHT;
    assert!(
        (band + sleeve - cylinder).abs() < 1e-6 * cylinder,
        "band {band} + sleeve {sleeve} vs cylinder {cylinder}"
    );
    // The slot wrapped onto the cylinder, DEPTH deep with radial walls; the chamfer on its
    // floor edges fills in less than DEPTH^2 / 2 times the outline's length at the rim.
    let (length, width) = (2.0 * HALF, ZHI - ZLO);
    let area = length * width + PI * (width / 2.0) * (width / 2.0);
    let pocket = area / R * (R * R - (R - DEPTH) * (R - DEPTH)) / 2.0;
    let fill_bound = DEPTH * DEPTH / 2.0 * (2.0 * length + PI * width);
    assert!(
        band < pocket && band > pocket - fill_bound,
        "band {band} outside ({}, {pocket})",
        pocket - fill_bound
    );
}

/// A round pocket (radius 0.36 about z = 15) debossed 0.2 into a cylinder of radius 30, its
/// floor edge chamfered by `chamfer`, and the band `z_lo .. z_hi` (radii 29 to 30) cut by it:
/// the band's volume and centroid, its face count, and the sleeve's volume. Both bodies are
/// sound and the cut band is one solid of one shell.
fn round_pocket(proofs: Proofs, z_lo: f64, z_hi: f64, chamfer: f64) -> (f64, Point3, usize, f64) {
    drawn_pocket(proofs, z_lo, z_hi, chamfer, &[0.0, PI])
}

/// [`round_pocket`] with its outline drawn as arcs that meet at the angles `at`: the same circle.
fn drawn_pocket(
    proofs: Proofs,
    z_lo: f64,
    z_hi: f64,
    chamfer: f64,
    at: &[f64],
) -> (f64, Point3, usize, f64) {
    let tag = format!("z {z_lo}..{z_hi} chamfer {chamfer} arcs {at:?}");
    let (c, r) = (Point2::new(0.0, ZC), RADIUS);
    let on = |a: f64| {
        let (sin, cos) = fmath::sin_cos(a);
        Point2::new(r * cos, ZC + r * sin)
    };
    let next = at.iter().skip(1).chain(at.first());
    let arcs = at.iter().zip(next);
    let region = Region::new(
        arcs.map(|(&a, &b)| Segment::arc(c, on(a), on(b), Sense::Forward))
            .collect(),
        vec![],
        Document::default().resolution(),
    )
    .unwrap();
    let sleeve = slotted(proofs, 30.0, 40.0, region, POCKET, chamfer);
    // the ignored cases (chamfer 0.1, touching ends) have no list of their own yet
    let open = ROUND;
    sound(&sleeve, &format!("{tag}: sleeve"), open);
    let band = band(proofs, 30.0, z_lo, z_hi);
    let cut = with_proofs(proofs, |cx| {
        boolean(&band, &sleeve, BooleanOp::Subtract, cx)
    })
    .unwrap_or_else(|e| panic!("{tag}: {e:?}"))
    .body;
    sound(&cut, &format!("{tag}: band"), open);
    assert_eq!(solid_shells(&cut), vec![1], "{tag}");
    let (volume, centroid) = props(&cut);
    (volume, centroid, cut.faces().len(), props(&sleeve).0)
}

/// The round pocket's middle height, radius and depth.
const ZC: f64 = 15.0;
const RADIUS: f64 = 0.36;
const POCKET: f64 = 0.2;

/// What the cut band must hold: with the sleeve it fills the whole cylinder, and it is the
/// pocket less at most its chamfer's fill, symmetric about x = 0 and z = 15.
fn holds_the_pocket(tag: &str, band: f64, sleeve: f64, c: Point3) {
    let cylinder = PI * 30.0 * 30.0 * 40.0;
    assert!(
        (band + sleeve - cylinder).abs() < 1e-6 * cylinder,
        "{tag}: band {band} + sleeve {sleeve} vs cylinder {cylinder}"
    );
    let area = PI * RADIUS * RADIUS;
    let pocket = area / 30.0 * (900.0 - (30.0 - POCKET) * (30.0 - POCKET)) / 2.0;
    let fill = POCKET * POCKET / 2.0 * (2.0 * PI * RADIUS);
    assert!(
        band < pocket && band > pocket - fill,
        "{tag}: band {band} outside ({}, {pocket})",
        pocket - fill
    );
    assert!(
        c.x.abs() < 1e-5 && (c.z - ZC).abs() < 1e-5,
        "{tag}: centroid {c:?}"
    );
}

/// Pin #29753, `a_band_cut_by_a_cylinder_with_a_full_depth_chamfered_round_pocket_builds`: the
/// band's flat ends touch the pocket's rim at its lowest and highest points.
#[test]
#[ignore = "PF5098 #29753 an edge touching the chamfer is not decided (Unsupported Nurbs, EdgeSurface)"]
fn a_band_whose_ends_touch_a_full_depth_chamfered_round_pocket_is_cut() {
    let (band, c, _, sleeve) = round_pocket(Proofs::Prove, ZC - RADIUS, ZC + RADIUS, POCKET);
    holds_the_pocket("touching", band, sleeve, c);
}

/// The same pocket in a band wider than it: the same solid.
#[test]
fn a_wider_band_keeps_the_same_full_depth_chamfered_round_pocket() {
    let (band, c, _, sleeve) = round_pocket(Proofs::Prove, 14.5, 15.5, POCKET);
    holds_the_pocket("wide", band, sleeve, c);
}

/// Row PF8010: the same pocket with its outline's arcs meeting a hundredth of a radian off the
/// middle height, so that nothing is even about the rim's lowest and highest points.
#[test]
fn a_full_depth_chamfered_round_pocket_drawn_from_beside_its_middle_is_cut() {
    let at = [0.01, 3.15];
    let (band, c, _, sleeve) = drawn_pocket(Proofs::Prove, 14.5, 15.5, POCKET, &at);
    holds_the_pocket(&format!("arcs {at:?}"), band, sleeve, c);
}

/// The pocket is one circle wherever its arcs meet, so each drawing gives the same band. Its walls
/// run along the cylinder's radii and are all as high as the chamfer is deep, so the chamfer takes
/// them off all round: the band has 4 faces, two of them the chamfer's.
///
/// `POCKET_CHAMFERED` is the integral of `rho^2 / 2` over the pocket's rim, floor and chamfer, each
/// foot 0.2 along the floor and the wall in the section square to the edge (no kernel in it; 400
/// stations round, 12 across). The pin holds the 0.2 at one station only and leaves slivers of the
/// wall, `0.0445716` (`bug:equal-chamfer-distance-held-at-one-station`); so did scx before `PF1992`.
#[test]
fn a_full_depth_chamfered_round_pocket_is_the_same_wherever_its_arcs_meet() {
    the_same_pocket(Proofs::Prove, &[0.0, 0.001, 0.0492]);
}

/// The same under [`Proofs::Sample`].
#[test]
fn a_sampled_chamfered_round_pocket_is_the_same_wherever_its_arcs_meet() {
    the_same_pocket(Proofs::Sample, &[0.0, 0.02, 1.5]);
}

const POCKET_CHAMFERED: f64 = 0.044_416_222;

fn the_same_pocket(proofs: Proofs, at: &[f64]) {
    let mut wrong = Vec::new();
    for &a in at {
        let what = format!("{proofs:?}, arcs from {a}");
        let (band, c, faces, sleeve) = drawn_pocket(proofs, 14.5, 15.5, POCKET, &[a, a + PI]);
        holds_the_pocket(&what, band, sleeve, c);
        if faces != 4 || (band - POCKET_CHAMFERED).abs() > 1e-6 {
            wrong.push(format!("{what}: {faces} faces, {band}"));
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// A cylinder of radius `rod` with a round pocket of radius `r` sunk into its side at z 15 down to
/// the flat floor y = `floor`, the pocket's one seam at the angle `a` from the x axis. Its wall is
/// lowest at x = -`r` and `r`, and the floor's edge is chamfered by just that height: the chamfer's
/// rail touches the wall's rim at those two points. Returned with the volume the pocket has left:
/// the disc under the cylinder, less the chamfer's ring, no kernel in it.
fn flat_floored(proofs: Proofs, [rod, r, floor]: [f64; 3], a: f64) -> (Brep, f64) {
    let (sin, cos) = fmath::sin_cos(a);
    let tool = cylinder(
        &frame([0.0, floor, ZC], [0.0, 1.0, 0.0], [cos, 0.0, sin]),
        Length::from_mm(r),
        Length::from_mm(rod - floor + 1.0),
        &Document::default(),
    )
    .unwrap()
    .body;
    let base = upright(rod, 0.0, 40.0);
    let pocket = with_proofs(proofs, |cx| boolean(&base, &tool, BooleanOp::Subtract, cx))
        .unwrap()
        .body;
    let edges = pocket
        .edges()
        .filter(|e| {
            let EdgeShape::Curve { curve, interval } = e.shape() else {
                return false;
            };
            (0..=4).all(|k| {
                let t = interval.min() + (interval.max() - interval.min()) * f64::from(k) / 4.0;
                (curve.point(t).y - floor).abs() < 1e-6
            })
        })
        .map(scx_brep::Edge::id)
        .collect();
    let low = (rod * rod - r * r).sqrt() - floor;
    let ask = BlendAsk {
        edges,
        size: Size::Chamfer(Chamfer::Equal(Length::from_mm(low))),
        section: Section::Chord,
    };
    let sleeve = with_proofs(proofs, |cx| blend(&pocket, &[ask], cx))
        .unwrap()
        .done
        .body
        .clone();
    // with x = r sin q the integrand is smooth and periodic, so the midpoint rule converges to
    // rounding
    let steps = 200_u32;
    let step = PI / f64::from(steps);
    let under: f64 = (0..steps)
        .map(|i| {
            let (sin, cos) = fmath::sin_cos(step * (f64::from(i) + 0.5));
            // the angle runs from 0 to pi, so x = r cos q
            2.0 * r * r * sin * sin * (rod * rod - r * r * cos * cos).sqrt() * step
        })
        .sum();
    let inner = r - low;
    let left = under - PI * r * r * (floor + low) + PI / 3.0 * (r * r * r - inner * inner * inner);
    (sleeve, left)
}

/// That the check finds nothing wrong with `sleeve` and that it is its cylinder less `left`.
fn right(sleeve: &Brep, rod: f64, left: f64, what: &str) {
    let report = with_cx(|cx| check(sleeve, cx, Scope::Full).unwrap());
    assert!(
        report.list.is_empty() && report.class == Class::Solid,
        "{what}: {report:?}"
    );
    let gone = PI * rod * rod * 40.0 - props(sleeve).0;
    assert!((gone - left).abs() < 1e-7, "{what}: {gone} for {left}");
}

/// Row PF8450: about each touch the rail and the rim are read as running together. The touch is
/// placed where the rail turns and gets its corner, so a band is cut by the sleeve; without the
/// corner the band's cylinder was refused at the rail's edge (`Nurbs`).
#[test]
fn a_flat_floored_pocket_chamfered_to_its_lowest_wall_cuts_a_band() {
    let shape = [30.0, 0.36, 29.8];
    for a in [0.3, PI / 2.0] {
        let what = format!("seam at {a}");
        let (sleeve, left) = flat_floored(Proofs::Prove, shape, a);
        right(&sleeve, 30.0, left, &what);
        let band = band(Proofs::Prove, 30.0, 14.5, 15.5);
        let cut = with_cx(|cx| boolean(&band, &sleeve, BooleanOp::Subtract, cx))
            .unwrap_or_else(|e| panic!("{what}: {e:?}"))
            .body;
        let volume = props(&cut).0;
        assert!((volume - left).abs() < 1e-9, "{what}: {volume} for {left}");
    }
}

/// Row PF8450: the pocket's seam meets the rim just beside a touch. The rail and the rim are one
/// edge from the touch to the seam's end, so there is no corner at the touch: it would leave a piece
/// of each within the resolution of the other all along, which the check finds wrong. That is read
/// from samples, and the seam's end owes the proof.
#[test]
fn a_flat_floored_pockets_seam_beside_the_chamfers_touch_leaves_no_twin_edges() {
    for (proofs, shape, a) in [
        (Proofs::Prove, [10.0, 2.0, 8.8], 0.001),
        (Proofs::Sample, [30.0, 0.36, 29.8], 0.012),
    ] {
        let what = format!("{proofs:?}, {shape:?}, seam at {a}");
        let (sleeve, left) = flat_floored(proofs, shape, a);
        right(&sleeve, shape[0], left, &what);
        let owes = sleeve.vertices().any(|v| {
            let p = v.point();
            (p.x - shape[1]).abs() < 1e-3
                && (p.z - ZC).abs() < 1e-2
                && v.accuracy().and_then(|r| r.basis.owed()) == Some(Owed::RailMeetings)
        });
        assert!(owes, "{what}: the seam's end owes nothing");
    }
}

/// The wide band with every body built under [`Proofs::Sample`], and held to the same.
#[test]
fn a_wider_band_keeps_the_same_chamfered_round_pocket_built_under_sample() {
    let (band, c, _, sleeve) = round_pocket(Proofs::Sample, 14.5, 15.5, POCKET);
    holds_the_pocket("wide, sampled", band, sleeve, c);
}

/// The same pocket chamfered half its depth, so a strip of its wall stays at the rim, the
/// band's ends touching that wall along a line.
#[test]
#[ignore = "PF5098 #29753 an edge touching the pocket wall is not decided (Unsupported Nurbs, EdgeSurface)"]
fn a_band_whose_ends_touch_a_half_depth_chamfered_round_pocket_is_cut() {
    let (band, c, _, sleeve) = round_pocket(Proofs::Prove, ZC - RADIUS, ZC + RADIUS, POCKET / 2.0);
    holds_the_pocket("half", band, sleeve, c);
}
