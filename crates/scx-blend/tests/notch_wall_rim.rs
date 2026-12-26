// Written for solidcorex. Apache-2.0.
//! Row `PF5770` (user `case_33`, 12-19): a disc notched by a hexagon and grooved round its
//! axis, the notch wall's rim rounded where it meets the groove's upper cone. At the groove's
//! bottom the round's End is of mixed convexity: the wall's edge with the lower cone bends as
//! the round does, the groove's bottom circle the other way. The rail on the wall ends where
//! it crosses the lower cone's surface continued past the groove's bottom, short of the
//! vertex, and the cone is extended to it (the pin's `RailXExtendedEdgeuse`, `finish_nx1_end`).
//! Every value is the pin's at a04dce878a, built the same way.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, BlendOptions, Blended, Chamfer, InsertError, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings, WarningKind};
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_check::{Class, Scope};
use scx_make::{Path, PathFrame, Piece, Shape, Turn, sweep};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Owed, Proofs};
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Region, Segment};
use scx_surface::blend::Section;

use super::small_turn::named;

fn lines(points: &[(f64, f64)]) -> Vec<Segment> {
    points
        .iter()
        .zip(points.iter().cycle().skip(1))
        .map(|(a, b)| Segment::line(Point2::new(a.0, a.1), Point2::new(b.0, b.1)))
        .collect()
}

/// The disc r 12.5 less the hexagon centred (0, 15) (circumradius 6, a vertex at (0, 9)),
/// pushed from z 0 to 20, the groove cut.
fn part(twist: f64) -> Brep {
    let doc = Document::default();
    let s3 = 3.0_f64.sqrt();
    // where the hexagon's lower sides cross the circle: x^2 + (9 + x / sqrt 3)^2 = 12.5^2
    let (a, b, c) = (1.0 + 1.0 / 3.0, 18.0 / s3, 81.0 - 156.25);
    let x = (-b + (b * b - 4.0 * a * c).sqrt()) / (2.0 * a);
    let y = 9.0 + x / s3;
    let segs = vec![
        Segment::line(Point2::new(0.0, 9.0), Point2::new(x, y)),
        Segment::Arc {
            centre: Point2::new(0.0, 0.0),
            start: Point2::new(x, y),
            end: Point2::new(-x, y),
            sense: Sense::Reversed,
        },
        Segment::line(Point2::new(-x, y), Point2::new(0.0, 9.0)),
    ];
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let path = Path::new(
        &[Piece::Line {
            from: Point3::ORIGIN,
            to: Point3::new(0.0, 0.0, 20.0),
        }],
        doc.resolution(),
    )
    .unwrap();
    let frame = PathFrame::Shaped(Shape {
        twist: twist.to_radians(),
        ..Shape::PLAIN
    });
    let disc = sweep(
        &region,
        &Frame::WORLD,
        &path,
        &frame,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body;
    let h = 3.0_f64.sqrt() * 3.0;
    let groove = Region::new(
        lines(&[
            (10.0, 10.0),
            (13.0, 10.0 - h),
            (19.0, 10.0 - h),
            (22.0, 10.0),
            (19.0, 10.0 + h),
            (13.0, 10.0 + h),
        ]),
        vec![],
        doc.resolution(),
    )
    .unwrap();
    let frame = Frame::new(
        Point3::ORIGIN,
        Vec3::new(0.0, -1.0, 0.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    let ring = scx_make::revolve(&groove, &frame, Turn::Full, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    boolean(
        &disc,
        &ring,
        BooleanOp::Subtract,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

fn edge_near(body: &Brep, q: Point3) -> EdgeId {
    let mut best = (f64::INFINITY, None);
    for e in body.edges() {
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            for i in 0..=400 {
                let t = interval.min() + (interval.max() - interval.min()) * f64::from(i) / 400.0;
                let d = (curve.point(t) - q).length();
                if d < best.0 {
                    best = (d, Some(e.id()));
                }
            }
        }
    }
    assert!(best.0 < 1.5, "no edge at {q:?}: {}", best.0);
    best.1.unwrap()
}

fn round(b: &Brep, picks: &[Point3], r: f64) -> Result<Blended, InsertError> {
    let asks = vec![BlendAsk {
        edges: picks.iter().map(|&q| edge_near(b, q)).collect(),
        size: Size::Radius(Length::from_mm(r)),
        section: Section::Circle,
    }];
    let doc = Document::with_resolution(b.resolution());
    let settings = Settings::new();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend_with(b, &asks, &BlendOptions::default(), &mut cx)
}

fn sound_volume(b: &Brep) -> f64 {
    let doc = Document::with_resolution(b.resolution());
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(b, &mut cx, Scope::Full).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    let spec = MassSpec::new(RelAccuracy::new(1e-12).unwrap());
    mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .volume
}

/// The volume and face count of `b`, a valid solid on the full check.
fn sound(b: &Brep) -> (f64, usize) {
    (sound_volume(b), b.faces().count())
}

/// The notch wall's edge with the groove's upper cone rounded alone, r 1 and r 0.5, after the
/// notch's bottom edge is rounded r 2 (so the wall's rail stops on that round's seam past the
/// groove's bottom): its End at the groove's bottom is the mixed one, its other end at the
/// disc's rim one of three convex edges.
#[test]
fn the_wall_rail_ends_on_the_lower_cone_continued() {
    let b = part(0.0);
    let b = round(&b, &[Point3::new(0.0, 10.0, 10.0)], 2.0)
        .unwrap()
        .done
        .body;
    for (r, pin) in [(1.0, 8_760.804_802), (0.5, 8_760.976_822)] {
        let out = round(&b, &chain(&UPPER)[..1], r).unwrap().done.body;
        let (v, faces) = sound(&out);
        assert!((v - pin).abs() < 1e-6, "{r}: {v} {pin}");
        assert_eq!(faces, 10, "{r}");
    }
}

/// Row `PF5812`: the same edge rounded with the notch's bottom edge left sharp, so the wall's
/// rail runs out past the groove's bottom (a run-out end) rather than stopping on a round's
/// seam. The End is the same mixed one: the wall's rail ends on the lower cone continued.
/// Nine faces: the disc's top and bottom, the cylinder above and below the groove, the
/// groove's two cones, the two notch walls (the groove cuts each only past `rho = 10`) and the
/// round.
#[test]
fn the_run_out_wall_rail_ends_on_the_lower_cone_continued() {
    let b = part(0.0);
    for (r, pin) in [(1.0, 8_756.504_683), (0.5, 8_756.676_702)] {
        let out = round(&b, &chain(&UPPER)[..1], r);
        let out = out.unwrap_or_else(|e| panic!("{r}: {e:?}")).done.body;
        // the rib on the lower cone continued is marched, as the pin marches it
        // (`calc_end_edge_geom`): marked sampled, never refused
        for w in scx_brep::op::sampled_warnings(&out) {
            let WarningKind::Sampled { owed } = w.kind else {
                panic!("{r}: {w:?}");
            };
            assert!(matches!(owed, Owed::RibTrace | Owed::RailEnd), "{r}: {w:?}");
        }
        let (v, faces) = sound(&out);
        assert!((v - pin).abs() < 1e-6, "{r}: {v} {pin}");
        assert_eq!(faces, 9, "{r}");
    }
}

/// The user's case untwisted (row PF5770): the groove's bottom rounded r 2 and its rims r 3,
/// then the notch wall's rim chain r 1 (the wall's edges with the upper cone, the r 3 round
/// and the cylinder, tangent in turn).
#[test]
fn the_notch_wall_rim_chain_rounds_at_the_pin_volume() {
    let b = part(0.0);
    let b = round(&b, &[Point3::new(0.0, 10.0, 10.0)], 2.0)
        .unwrap()
        .done
        .body;
    assert!((sound_volume(&b) - 8_761.029_957).abs() < 1e-6);
    let q = 3.0_f64.sqrt() / 2.0 * 12.5;
    let rims = [
        Point3::new(-6.25, q, 5.669_872_981_077_808),
        Point3::new(-6.25, q, 14.330_127_018_922_191),
    ];
    let b = round(&b, &rims, 3.0).unwrap().done.body;
    assert!((sound_volume(&b) - 8_753.406_136).abs() < 1e-6);
    let out = round(&b, &chain(&UPPER), 1.0).unwrap().done.body;
    let (v, faces) = sound(&out);
    assert!((v - 8_752.993_835).abs() < 1e-6, "{v}");
    assert_eq!(faces, 14);
}

/// The user's part (row PF5769): twisted 60 degrees, the groove's bottom rounded r 2 and its
/// rims r 3; and points on the notch wall's whole rim chain, both sides of the groove, from
/// the top down.
fn twisted_rims() -> (Brep, Vec<Point3>) {
    let tw = 60.0_f64;
    let b = part(tw);
    let b = round(&b, &[Point3::new(0.0, 10.0, 10.0)], 2.0)
        .unwrap()
        .done
        .body;
    let rims = [
        Point3::new(
            -9.143_352_333_972_102,
            8.523_444_614_523_338,
            5.669_872_981_077_808,
        ),
        Point3::new(
            -11.953_195_730_912_926,
            3.656_653_089_709_908,
            14.330_127_018_922_191,
        ),
    ];
    let b = round(&b, &rims, 3.0).unwrap().done.body;
    let at = [
        (18.0, 12.5),
        (14.3, 12.45),
        (12.0, 11.155),
        (10.0, 10.3),
        (8.0, 11.155),
        (5.7, 12.45),
        (2.0, 12.5),
    ];
    let picks = chain(&at)
        .into_iter()
        .map(|q| {
            let a = (tw * q.z / 20.0).to_radians();
            Point3::new(
                q.x * fmath::cos(a) - q.y * fmath::sin(a),
                q.x * fmath::sin(a) + q.y * fmath::cos(a),
                q.z,
            )
        })
        .collect();
    (b, picks)
}

/// `edges` of `b` rounded `r` in one ask, in the order given.
fn round_edges(b: &Brep, edges: Vec<EdgeId>, r: f64) -> Result<Blended, InsertError> {
    let asks = vec![BlendAsk {
        edges,
        size: Size::Radius(Length::from_mm(r)),
        section: Section::Circle,
    }];
    let doc = Document::with_resolution(b.resolution());
    let settings = Settings::new();
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend_with(b, &asks, &BlendOptions::default(), &mut cx)
}

/// The rim chain's volume after r 1 (row PF5769): scx's, and the ideal geometry's by an
/// independent section integral (review 1218zzHS: the r 3 part 8762.13964620, less
/// 1.237763745 for the chain). The pin (6b3886e7c2) gives 8760.903405: its r 3 faces next to
/// the notch walls stand off their tori (docs/12 `twisted-groove-rim-round-off-its-torus`).
const CHAIN_VOLUME: f64 = 8_760.901_882;

/// The user's case (row PF5769): the part twisted 60 degrees, the groove's bottom rounded r 2
/// and its rims r 3, then the notch wall's whole rim chain r 1, both sides of the groove. The
/// chain's links on the r 3 rounds run on centre spines, and their rails cross smooth seams
/// before each join: the cylinder's and the cones' parallels onto the r 3 rounds, the rounds'
/// onto the cone and the cylinder. Each crossing's piece is refolded on its own pair and ends
/// on the next link's section at the join. scx builds 18 faces: the 11 of the part and one per
/// link. The two crossing pieces run on their edges' own curves (row PF5771), which carry them
/// since the r 3 rounds' ribs on the wall are cubics without corners (PF6100); while those ribs
/// were polylines they turned 7e-4 rad at a corner inside each piece and the pieces were
/// refolded, two faces more. The pin's 23 (SolidCraft's eval total 21) count its
/// periodic faces split at their seam (five more) and one face per link (two fewer).
#[test]
fn the_twisted_notch_wall_rim_chain_rounds() {
    let (b, picks) = twisted_rims();
    let out = round(&b, &picks, 1.0).unwrap().done.body;
    let (v, faces) = sound(&out);
    assert!((v - CHAIN_VOLUME).abs() < 1e-5, "{v}");
    assert_eq!(faces, 18);
}

/// Review 1218zzHS: the chain asked from the bottom up builds the same round: each link's
/// pieces and join sections do not depend on the order the links are asked in.
#[test]
fn the_twisted_notch_wall_rim_chain_asked_upward_rounds_the_same() {
    let (b, picks) = twisted_rims();
    let edges: Vec<EdgeId> = picks.iter().rev().map(|&q| edge_near(&b, q)).collect();
    let out = round_edges(&b, edges, 1.0).unwrap().done.body;
    let (v, faces) = sound(&out);
    assert!((v - CHAIN_VOLUME).abs() < 1e-5, "{v}");
    assert_eq!(faces, 18);
}

/// The twisted part with its rim chain's link `i` (in `twisted_rims`' order, from the top)
/// cut in two at its middle interior knot, and the chain's eight edges, sorted.
fn cut_at_knot(i: usize) -> (Brep, Vec<EdgeId>) {
    let (b, picks) = twisted_rims();
    let link = edge_near(&b, picks[i]);
    let EdgeShape::Curve {
        curve: scx_curve::Curve::Nurbs(n),
        interval,
    } = b.edge(link).unwrap().shape()
    else {
        panic!("link {i} is a spline");
    };
    let mut knots: Vec<f64> = n
        .knot_vector()
        .knots()
        .iter()
        .copied()
        .filter(|&k| k > interval.min() && k < interval.max())
        .collect();
    knots.dedup();
    assert!(!knots.is_empty());
    let t = knots[knots.len() / 2];
    let cut = scx_local::split_edge(
        &b,
        link,
        t,
        &mut PlainCx::new().cx(&Document::with_resolution(b.resolution())),
    )
    .unwrap()
    .done
    .body;
    let mut edges: Vec<EdgeId> = picks.iter().map(|&q| edge_near(&cut, q)).collect();
    edges.push(link);
    edges.extend(
        cut.edges()
            .map(scx_brep::Edge::id)
            .filter(|&e| b.edge(e).is_none()),
    );
    edges.sort_unstable();
    edges.dedup();
    assert_eq!(edges.len(), 8);
    (cut, edges)
}

/// Rows `PF5929`, `PF5928`: the chain's top link (the wall's edge with the cylinder) cut in
/// two at its middle knot rounds the same. Its two halves are one round on the same two
/// supports, which is one face (row PF5929), though the crossing piece of the link before
/// (wall|r 3 round) lies on the same pair and is traced on past its join: the group is marched
/// from it (row PF7073). 18 faces, as the uncut chain's.
#[test]
fn the_twisted_notch_wall_rim_chain_with_a_link_cut_at_a_knot_rounds_the_same() {
    let (cut, edges) = cut_at_knot(0);
    let out = round_edges(&cut, edges, 1.0).unwrap().done.body;
    let (v, faces) = sound(&out);
    assert!((v - CHAIN_VOLUME).abs() < 1e-5, "{v}");
    assert_eq!(faces, 18);
}

/// Row `PF5929`: a link cut at its middle knot, both halves asked, is one round face on the
/// same two supports (row PF2489: the halves' faces on one net merge across their Join), so
/// the chain has the same 18 faces as uncut: the upper cone's link and the bottom
/// cylinder's.
#[test]
fn a_rim_chain_link_cut_at_a_knot_is_one_face() {
    for i in [2, 6] {
        let (cut, edges) = cut_at_knot(i);
        let out = round_edges(&cut, edges, 1.0).unwrap().done.body;
        let (v, faces) = sound(&out);
        assert!((v - CHAIN_VOLUME).abs() < 1e-5, "{i}: {v}");
        assert_eq!(faces, 18, "{i}");
    }
}

/// A square of side 10 about the z axis, pushed from z 0 to 10 turning `twist` degrees.
fn twisted_square(twist: f64) -> Brep {
    let doc = Document::default();
    let sq = [(-5.0, -5.0), (5.0, -5.0), (5.0, 5.0), (-5.0, 5.0)];
    let region = Region::new(lines(&sq), vec![], doc.resolution()).unwrap();
    let path = Path::new(
        &[Piece::Line {
            from: Point3::ORIGIN,
            to: Point3::new(0.0, 0.0, 10.0),
        }],
        doc.resolution(),
    )
    .unwrap();
    let frame = PathFrame::Shaped(Shape {
        twist: twist.to_radians(),
        ..Shape::PLAIN
    });
    sweep(
        &region,
        &Frame::WORLD,
        &path,
        &frame,
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap()
    .body
}

/// The side edge of [`twisted_square`] from the corner (-5, -5): rounded r 1 whole, and cut in
/// two at z 5 with both halves rounded r 1: `(volume, faces)` each.
fn side_edge_rounded(twist: f64) -> [(f64, usize); 2] {
    let at = |z: f64| {
        let a = (twist * z / 10.0).to_radians();
        Point3::new(
            -5.0 * fmath::cos(a) + 5.0 * fmath::sin(a),
            -5.0 * fmath::sin(a) - 5.0 * fmath::cos(a),
            z,
        )
    };
    let b = twisted_square(twist);
    let e = edge_near(&b, at(3.3));
    let whole = sound(&round_edges(&b, vec![e], 1.0).unwrap().done.body);
    let EdgeShape::Curve { curve, interval } = b.edge(e).unwrap().shape() else {
        panic!("a curve");
    };
    // the cut's parameter: the edge's point nearest z 5's, to its sampling
    let t = (0..=20_000)
        .map(|i| interval.min() + (interval.max() - interval.min()) * f64::from(i) / 20_000.0)
        .min_by(|p, q| {
            (curve.point(*p) - at(5.0))
                .length()
                .total_cmp(&(curve.point(*q) - at(5.0)).length())
        })
        .unwrap();
    let cut = scx_local::split_edge(
        &b,
        e,
        t,
        &mut PlainCx::new().cx(&Document::with_resolution(b.resolution())),
    )
    .unwrap()
    .done
    .body;
    let halves = vec![edge_near(&cut, at(2.5)), edge_near(&cut, at(7.5))];
    let split = sound(&round_edges(&cut, halves, 1.0).unwrap().done.body);
    [whole, split]
}

/// Row `PF5929`: a square twisted 60 degrees, its side edge (a spline) cut in two at z 5 and
/// both halves rounded r 1: one round face for both halves (their faces on one shared net,
/// row PF2489), at the whole edge's volume. The pin gives the cut edge two faces (8; docs/12
/// `split-edge-round-two-faces`).
#[test]
fn a_twisted_edge_cut_in_two_rounds_as_one_face() {
    let [(v0, f0), (v1, f1)] = side_edge_rounded(60.0);
    assert!((v0 - v1).abs() < 1e-9, "{v0} {v1}");
    assert_eq!((f0, f1), (7, 7));
}

/// Row `PF7141`: the same edge cut in three and chamfered 1 is one face, at the whole edge's
/// volume, and it names all three pieces: a pick saved on an edge between two of them, by its two
/// faces, finds the one face by either name. In both modes, the pieces given either way.
#[test]
fn a_twisted_edge_cut_in_three_is_chamfered_as_one_face_that_names_each_piece() {
    let whole = twisted_square(60.0);
    let edge = whole
        .edges()
        .find(|e| {
            let ends = [e.start(), e.end()].map(|v| v.point().z);
            (ends[0] - ends[1]).abs() > 9.0
        })
        .unwrap();
    let EdgeShape::Curve { interval, .. } = edge.shape() else {
        panic!("a curve");
    };
    let at = |share: f64| interval.min() + share * (interval.max() - interval.min());
    let edge = edge.id();
    let mut draft = whole.edit();
    let (_, second) = draft.split_edge(edge, at(0.3)).unwrap();
    let (_, third) = draft.split_edge(second, at(0.7)).unwrap();
    let cut = draft.finish(&Document::default()).unwrap().0;
    for (proofs, order) in [
        (Proofs::Prove, [edge, second, third]),
        (Proofs::Sample, [third, second, edge]),
    ] {
        let chamfered = |body: &Brep, edges: Vec<EdgeId>| {
            let ask = BlendAsk {
                edges,
                size: Size::Chamfer(Chamfer::Equal(Length::from_mm(1.0))),
                section: Section::Chord,
            };
            let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
            let (mut scratch, stop) = (Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            blend_with(body, &[ask], &BlendOptions::default(), &mut cx).unwrap()
        };
        let (volume, faces) = sound(&chamfered(&whole, vec![edge]).done.body);
        assert_eq!(faces, 7);
        let what = format!("{proofs:?}");
        let out = chamfered(&cut, order.to_vec());
        let mut pieces = order.to_vec();
        pieces.sort_unstable();
        assert_eq!(named(&out, &what), [pieces], "{what}");
        let (v, faces) = sound(&out.done.body);
        assert_eq!(faces, 7, "{what}");
        assert!((v - volume).abs() < 1e-5, "{what}: {v} {volume}");
    }
}

/// Heights and distances from the axis of points on the notch wall's rim chain above the
/// groove's bottom: the upper cone, the r 3 round and the cylinder.
const UPPER: [(f64, f64); 3] = [(12.0, 11.155), (14.30, 12.45), (18.0, 12.5)];

/// Points near the wall through (0, 9) and (5.196, 12) at each (z, rho).
fn chain(at: &[(f64, f64)]) -> Vec<Point3> {
    at.iter()
        .map(|&(z, rho)| {
            let s = (-9.0 + (81.0 - 4.0 * (81.0 - rho * rho)).sqrt()) / 2.0;
            Point3::new(s * 3.0_f64.sqrt() / 2.0, 9.0 + s / 2.0, z)
        })
        .collect()
}
