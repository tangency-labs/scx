// Written for solidcorex. Apache-2.0.
//! Row `PF1011`: truths of a set-back G2 corner that need no kernel's answer. The pin's
//! order-2 fill (`order2_corner.rs`) is checked there against the pin's volumes only; here
//! the patch is held to what its shape must be whatever kernel built it:
//!
//! - every seam of the fill, with its neighbours and between its own pieces, every round's
//!   end at the fill and every round's rail is proved G2 by `scx_bodyq::continuity` (a
//!   micron, a micro-radian, a curvature jump of 1e-6 per mm), the case's own claim
//!   (`cov-fillet-g2-oblique-three-edge-corner`: "every seam of a round and of the corner
//!   patch with its neighbours G2"; since PF1674 that case runs open, so its fill is asked
//!   here);
//! - a corner with a symmetry keeps it: a cube's corner with equal rounds and setbacks is
//!   the same patch turned a third of a turn about its diagonal, and an oblique corner (a
//!   prism whose upright edge has a 105-degree wall angle, its two top edges square, the
//!   case's mix of angles) the same patch mirrored in the plane bisecting it. Each point
//!   of the fill, turned or mirrored, lies on the fill.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{
    BlendAsk, BlendOptions, Blended, FillError, InsertError, Order2Fill, PlanarFillRefusal,
    SetBack, Size, blend_with,
};
use scx_bodyq::{ContinuityTolerances, Order, continuity, face_surface, trimmed_face};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings, WarningKind, sampled_warnings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId, VertexId};
use scx_check::{Class, Contacts, Scope};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Owed;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_surface::Surface;
use scx_surface::blend::{Fullness, LeadIn, Section, SmoothOrder};
use scx_testkit::bodies::made::{self, Region, Segment, Span};

fn p(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

const G2: Section = Section::Smooth {
    order: SmoothOrder::G2,
    fullness: Fullness::EqualArea,
};

const G2_UNIMODAL: Section = Section::Smooth {
    order: SmoothOrder::G2,
    fullness: Fullness::Unimodal,
};

/// The block `[0, 10]^3`.
fn cube() -> Brep {
    let frame = Frame::new(
        p(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    made::block(&frame, [mm(10.0); 3], &Document::default())
        .unwrap()
        .body
}

/// The kite's two sides from its corner at the origin, at 45 degrees less and more half
/// of 105.
fn kite_sides() -> [Vec3; 2] {
    let half = 105.0_f64.to_radians() / 2.0;
    let quarter = 45.0_f64.to_radians();
    [quarter - half, quarter + half].map(|t| Vec3::new(fmath::cos(t), fmath::sin(t), 0.0))
}

/// A prism 10 high over a kite symmetric about `x = y`: its corner at the origin has a
/// wall angle of 105 degrees, its two top edges there are square to the top.
fn kite() -> Brep {
    let [da, db] = kite_sides();
    let a = Point2::new(16.0 * da.x, 16.0 * da.y);
    let b = Point2::new(16.0 * db.x, 16.0 * db.y);
    let far = Point2::new(22.0, 22.0);
    let c = [Point2::new(0.0, 0.0), a, far, b];
    let doc = Document::default();
    let segs = (0..4)
        .map(|i| Segment::line(c[i], c[(i + 1) % 4]))
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    made::extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(10.0)), &doc)
        .unwrap()
        .body
}

fn edge_at(body: &Brep, q: Point3) -> EdgeId {
    let mut best = (f64::INFINITY, None);
    for e in body.edges() {
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            let d = (curve.point(interval.mid()) - q).length();
            if d < best.0 {
                best = (d, Some(e.id()));
            }
        }
    }
    assert!(best.0 < 1e-9, "no edge at {q:?}");
    best.1.unwrap()
}

fn vertex_at(body: &Brep, q: Point3) -> VertexId {
    body.vertices()
        .find(|v| (v.point() - q).length() < 1e-9)
        .unwrap()
        .id()
}

/// G2 rounds of `r[i]` on the edges through `mids`, each set back `setback` at `corner`:
/// a sound solid of one fill.
fn run(body: &Brep, corner: Point3, mids: [Point3; 3], r: [f64; 3], setback: f64) -> Blended {
    run_section(body, corner, mids, r, setback, G2, Order2Fill::Planar)
}

/// [`run`] with rounds of `section`, the corner filled by `fill`.
fn run_section(
    body: &Brep,
    corner: Point3,
    mids: [Point3; 3],
    r: [f64; 3],
    setback: f64,
    section: Section,
    fill: Order2Fill,
) -> Blended {
    let doc = Document::with_resolution(body.resolution());
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let got = blend(body, corner, mids, r, setback, section, fill).unwrap();
    let b = &got.done.body;
    let report = scx_check::check(b, &mut cx, Scope::Import).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    scx_check::contract(b, &mut cx, Contacts::Refused).unwrap();
    assert_eq!(got.fills().len(), 1);
    got
}

/// The blend [`run_section`] checks.
fn blend(
    body: &Brep,
    corner: Point3,
    mids: [Point3; 3],
    r: [f64; 3],
    setback: f64,
    section: Section,
    fill: Order2Fill,
) -> Result<Blended, InsertError> {
    let v = vertex_at(body, corner);
    let edges = mids.map(|q| edge_at(body, q));
    let asks: Vec<BlendAsk> = edges
        .iter()
        .zip(r)
        .map(|(e, r)| BlendAsk {
            edges: vec![*e],
            size: Size::Radius(mm(r)),
            section,
        })
        .collect();
    let opts = BlendOptions {
        setbacks: edges
            .iter()
            .map(|e| SetBack {
                edge: *e,
                vertex: Some(v),
                distance: mm(setback),
            })
            .collect(),
        order2_fill: fill,
        ..BlendOptions::default()
    };
    let doc = Document::with_resolution(body.resolution());
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend_with(body, &asks, &opts, &mut cx)
}

/// The tolerances the seams are held to: a micron's gap, a micro-radian, a curvature jump of
/// 1e-6 per mm (the rounds' own curvature is 0.5 per mm).
const TOL: ContinuityTolerances = ContinuityTolerances {
    gap: Length::from_mm(1e-6),
    angle: 1e-6,
    curvature: 1e-6,
    curvature_rate: 1e-6,
    curvature_accel: 1e-6,
};

/// Every edge of the fill (its seams with the rounds' ends, with the faces and between
/// its own pieces) and every rail of the rounds is proved G2 or better, its measured
/// curvature jump under `TOL`'s; the number of such edges. The rounds' far ends, creases
/// where they run into the block's other faces (measured over a radian), are not seams.
pub(crate) fn all_seams_g2(got: &Blended) -> usize {
    let b = &got.done.body;
    let fill: Vec<FaceId> = got.fills()[0].faces().to_vec();
    let made: Vec<FaceId> = got.made.iter().map(scx_blend::MadeFace::face).collect();
    let mut n = 0;
    for e in b.edges() {
        if matches!(e.shape(), EdgeShape::Collapsed) {
            continue;
        }
        let on_fill = e.fins().any(|f| fill.contains(&f.face));
        if !on_fill && !e.fins().any(|f| made.contains(&f.face)) {
            continue;
        }
        let c = continuity(b, e.id(), &TOL, &mut Budget::new(10_000_000), &Stop::new()).unwrap();
        if !on_fill && c.measured[1].bracket.lo > 1.0 {
            continue;
        }
        assert!(c.proved >= Some(Order::G2), "{}: {c:?}", e.id());
        assert!(
            c.measured[2].bracket.hi <= TOL.curvature,
            "{}: {c:?}",
            e.id()
        );
        n += 1;
    }
    n
}

/// The largest distance from a point of the fill, moved by `a`, to the fill: points on a
/// 9 x 9 grid of each fill face's uv box.
fn off_symmetry(got: &Blended, a: &Affine) -> f64 {
    let b = &got.done.body;
    let fill: Vec<FaceId> = got.fills()[0].faces().to_vec();
    let mut worst = 0.0_f64;
    for &f in &fill {
        let t = trimmed_face(b, f).unwrap();
        let bx = t.uv_bounds();
        for i in 0..=8 {
            for j in 0..=8 {
                let uv = Point2::new(
                    bx.min().x + (bx.max().x - bx.min().x) * f64::from(i) / 8.0,
                    bx.min().y + (bx.max().y - bx.min().y) * f64::from(j) / 8.0,
                );
                let q = a.apply(t.sample(uv).unwrap().point);
                let d = fill
                    .iter()
                    .map(|&g| {
                        face_surface(b, g)
                            .unwrap()
                            .closest_point(q, None, &mut Budget::unlimited(), &Stop::new())
                            .map_or(f64::INFINITY, |c| c.distance.mm())
                    })
                    .fold(f64::INFINITY, f64::min);
                worst = worst.max(d);
            }
        }
    }
    worst
}

const CUBE_CORNER: Point3 = Point3::new(10.0, 10.0, 10.0);
const CUBE_MIDS: [Point3; 3] = [
    Point3::new(5.0, 10.0, 10.0),
    Point3::new(10.0, 5.0, 10.0),
    Point3::new(10.0, 10.0, 5.0),
];

/// A third of a turn about the cube's diagonal through the corner.
fn third_turn() -> Affine {
    Affine::rotation(
        CUBE_CORNER,
        Vec3::new(1.0, 1.0, 1.0),
        2.0 * core::f64::consts::PI / 3.0,
    )
    .unwrap()
}

/// A cube's corner, rounds r 2 set back 3 (the case's sizes): G2 at every seam, and the
/// fill turned a third of a turn about the diagonal is itself (to 1e-12; measured 1.9e-14).
#[test]
fn a_cube_s_g2_corner_is_g2_at_every_seam_and_turns_into_itself() {
    let got = run(&cube(), CUBE_CORNER, CUBE_MIDS, [2.0; 3], 3.0);
    // the fill's 18 edges and the rounds' 6 rails
    assert_eq!(all_seams_g2(&got), 24);
    let off = off_symmetry(&got, &third_turn());
    assert!(off < 1e-12, "{off}");
}

/// The control: radii 1.5, 2 and 2.5 make a corner with no such symmetry, and the same check
/// finds the turned fill off itself, while every seam stays G2.
#[test]
fn a_cube_s_corner_of_unequal_rounds_is_not_turned_into_itself() {
    let got = run(&cube(), CUBE_CORNER, CUBE_MIDS, [1.5, 2.0, 2.5], 3.0);
    // the fill's 18 edges and the rounds' 6 rails
    assert_eq!(all_seams_g2(&got), 24);
    let off = off_symmetry(&got, &third_turn());
    assert!(off > 1e-3, "{off}");
}

/// The kite prism's oblique corner (wall angle 105 degrees, top edges square, the case's
/// mix of angles), rounds r 2 set back 3: G2 at every seam, and the fill mirrored in the
/// plane `x = y` bisecting the corner is itself (to 1e-12; measured 3.6e-15).
#[test]
fn an_oblique_g2_corner_is_g2_at_every_seam_and_mirrors_into_itself() {
    let [da, db] = kite_sides();
    let (a, b) = (da * 8.0, db * 8.0);
    let mids = [p(a.x, a.y, 10.0), p(b.x, b.y, 10.0), p(0.0, 0.0, 5.0)];
    let got = run(&kite(), p(0.0, 0.0, 10.0), mids, [2.0; 3], 3.0);
    // the fill's 18 edges and the rounds' 6 rails
    assert_eq!(all_seams_g2(&got), 24);
    let mirror = Affine::reflection(p(0.0, 0.0, 0.0), Vec3::new(1.0, -1.0, 0.0)).unwrap();
    let off = off_symmetry(&got, &mirror);
    assert!(off < 1e-12, "{off}");
}

/// The block `[0, side]^3`.
fn block_of(side: f64) -> Brep {
    let frame = Frame::new(
        p(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    made::block(&frame, [mm(side); 3], &Document::default())
        .unwrap()
        .body
}

/// The proofs a fill owes: its Sampled records' tags.
fn owed_by(got: &Blended) -> Vec<Owed> {
    sampled_warnings(&got.done.body)
        .into_iter()
        .filter_map(|w| match w.kind {
            WarningKind::Sampled { owed } => Some(owed),
            _ => None,
        })
        .collect()
}

/// Row `PF911`: a corner fill at setbacks grown past the default, where its pick is certified
/// (the pin's `certified_scale` of the G2 fill, #13775; `order2_corner.rs` has the default
/// setbacks, where no degree certifies, in the pin as here, and the fill is the least that
/// built, owed [`Owed::ConvexFill`]). A cube corner of equal rounds r 2 on a block of side 40
/// (room for every setback): at the default setback 3 and at 6 the fill owes the certificate;
/// at 10.34765625, the setback the pin's own growth stops at for these rounds (its
/// `box_corner_g2_rounds`, found by bisection to a hundredth of the scale; run on the
/// pin, 12-07) it owes nothing: the pick is certified, so no sampled record is left. The
/// fill is a sound solid, G2 at all 24 seams and rails, and a third of a turn about the
/// diagonal maps it to itself, as at the default setback.
///
/// The pin certifies from a setback of 10.3 and the fill here from between 9 and 9.2: scx's
/// certificate is not the pin's (not asked here: only that scx certifies where the pin
/// does).
#[test]
fn a_g2_corner_set_back_past_the_default_is_a_certified_pick() {
    let body = block_of(40.0);
    let corner = p(40.0, 40.0, 40.0);
    let mids = [
        p(20.0, 40.0, 40.0),
        p(40.0, 20.0, 40.0),
        p(40.0, 40.0, 20.0),
    ];
    for sb in [3.0, 6.0] {
        let got = run(&body, corner, mids, [2.0; 3], sb);
        assert_eq!(owed_by(&got), [Owed::ConvexFill; 3], "setback {sb}");
    }
    let got = run(&body, corner, mids, [2.0; 3], 10.347_656_25);
    assert_eq!(owed_by(&got), Vec::<Owed>::new());
    // the fill's 18 edges and the rounds' 6 rails
    assert_eq!(all_seams_g2(&got), 24);
    let turn = Affine::rotation(
        corner,
        Vec3::new(1.0, 1.0, 1.0),
        2.0 * core::f64::consts::PI / 3.0,
    )
    .unwrap();
    let off = off_symmetry(&got, &turn);
    assert!(off < 1e-12, "{off}");
}

/// Unimodal G2 rounds (`Fullness::Unimodal`, `kappa''(1/2) = 0`) at a cube corner (`r = 2`,
/// `setback = 3`): sound solid, G2 at all 24 seams and rails, and 3-fold symmetric to `1e-12`.
#[test]
fn a_unimodal_g2_cube_corner_is_g2_at_every_seam_and_turns_into_itself() {
    let got = run_section(
        &cube(),
        CUBE_CORNER,
        CUBE_MIDS,
        [2.0; 3],
        3.0,
        G2_UNIMODAL,
        Order2Fill::Planar,
    );
    assert_eq!(all_seams_g2(&got), 24);
    let off = off_symmetry(&got, &third_turn());
    assert!(off < 1e-12, "{off}");
}

/// Row `PF2650` (contributed by `@AlexMitchellMus`, scx PR #3): the minimum-variation fill,
/// asked for ([`Order2Fill::MinimumVariation`]), at the cube corner of equal G2 rounds r 2
/// set back 3, is not certified to bend one way (the pin's planar fill is not either, and
/// owes the certificate): the corner refuses naming it, and no planar fill is put in its
/// place.
#[test]
fn an_uncertified_minimum_variation_fill_refuses_and_is_not_replaced() {
    let got = blend(
        &cube(),
        CUBE_CORNER,
        CUBE_MIDS,
        [2.0; 3],
        3.0,
        G2,
        Order2Fill::MinimumVariation,
    );
    let Err(InsertError::Fill { cause, .. }) = got else {
        panic!("{got:?}");
    };
    assert_eq!(
        cause,
        FillError::Planar(PlanarFillRefusal::MinimumVariationNotCertified)
    );
}

/// Row `PF2650`: the minimum-variation fill asked for at a cube corner of unimodal G2 rounds
/// r 2 set back 14 on a block of side 40, where it is certified: a sound solid that owes
/// nothing, G2 at all 24 seams and rails, and a third of a turn about the diagonal maps it
/// to itself.
#[test]
fn a_certified_minimum_variation_fill_is_g2_and_symmetric() {
    let s = 40.0;
    let corner = p(s, s, s);
    let mids = [p(s / 2.0, s, s), p(s, s / 2.0, s), p(s, s, s / 2.0)];
    let got = run_section(
        &block_of(s),
        corner,
        mids,
        [2.0; 3],
        14.0,
        G2_UNIMODAL,
        Order2Fill::MinimumVariation,
    );
    assert_eq!(owed_by(&got), Vec::<Owed>::new());
    assert_eq!(all_seams_g2(&got), 24);
    let turn = Affine::rotation(
        corner,
        Vec3::new(1.0, 1.0, 1.0),
        2.0 * core::f64::consts::PI / 3.0,
    )
    .unwrap();
    let off = off_symmetry(&got, &turn);
    assert!(off < 1e-12, "{off}");
}

/// The corner of the block of side 40 with a lead-in of `length` on its three edges, each touching
/// a circle of 1, set back `radii` of its ball, or as the blend chooses: a sound solid of one fill.
fn lead_in_corner(length: f64, radii: Option<f64>) -> Blended {
    let lead_in = LeadIn::new(length).unwrap();
    let body = block_of(40.0);
    let corner = vertex_at(&body, p(40.0, 40.0, 40.0));
    let mids = [
        p(20.0, 40.0, 40.0),
        p(40.0, 20.0, 40.0),
        p(40.0, 40.0, 20.0),
    ];
    let edges = mids.map(|q| edge_at(&body, q));
    let ask = BlendAsk {
        edges: edges.to_vec(),
        size: Size::Touches(mm(1.0)),
        section: Section::Smooth {
            order: SmoothOrder::G2,
            fullness: Fullness::LeadIn(lead_in),
        },
    };
    let opts = BlendOptions {
        setbacks: radii.map_or(vec![], |k| {
            edges
                .map(|edge| SetBack {
                    edge,
                    vertex: Some(corner),
                    distance: mm(k * (1.0 + 0.91 * length)),
                })
                .to_vec()
        }),
        ..BlendOptions::default()
    };
    let doc = Document::with_resolution(body.resolution());
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let got = blend_with(&body, &[ask], &opts, &mut cx).unwrap();
    let report = scx_check::check(&got.done.body, &mut cx, Scope::Import).unwrap();
    assert_eq!(report.class, Class::Solid, "{length}: {report:?}");
    assert_eq!(got.fills().len(), 1);
    got
}

/// A cube's corner of three rounds with a lead-in, short, usual and longest, set back as the blend
/// chooses: G2 at all 24 seams and rails, and 3-fold symmetric to `1e-12`.
#[test]
fn a_lead_in_corner_is_g2_at_every_seam_and_turns_into_itself() {
    let turn = Affine::rotation(
        p(40.0, 40.0, 40.0),
        Vec3::new(1.0, 1.0, 1.0),
        2.0 * core::f64::consts::PI / 3.0,
    )
    .unwrap();
    for length in [0.3, 1.0, 3.0] {
        let got = lead_in_corner(length, None);
        assert_eq!(all_seams_g2(&got), 24, "{length}");
        let off = off_symmetry(&got, &turn);
        assert!(off < 1e-12, "{length}: {off}");
    }
}

/// What `of` makes of each point of a 40 x 40 grid inside each of `faces`' uv boxes.
fn on_grid(got: &Blended, faces: &[FaceId], of: &mut dyn FnMut(&Surface, Point2)) {
    let b = &got.done.body;
    for &f in faces {
        let bx = trimmed_face(b, f).unwrap().uv_bounds();
        let surface = b.face(f).unwrap().surface();
        for (i, j) in (1..40).flat_map(|i| (1..40).map(move |j| (i, j))) {
            let at = |lo: f64, hi: f64, i: i32| lo + (hi - lo) * f64::from(i) / 40.0;
            let u = at(bx.min().x, bx.max().x, i);
            of(surface, Point2::new(u, at(bx.min().y, bx.max().y, j)));
        }
    }
}

/// The largest curvature on the grid, of either sign.
fn sharpest(got: &Blended, faces: &[FaceId]) -> f64 {
    let mut most = 0.0_f64;
    on_grid(got, faces, &mut |surface, uv| {
        let bends = surface.principal_curvatures(uv, [Approach::Above; 2]);
        most = bends.unwrap().iter().fold(most, |m, k| m.max(k.abs()));
    });
    most
}

/// How many times as sharply the fill bends as its three rounds, and its distance from the block's
/// own corner.
fn bend_and_depth(got: &Blended) -> [f64; 2] {
    let fill = got.fills()[0].faces().to_vec();
    let made = got.made.iter().map(scx_blend::MadeFace::face);
    let rounds: Vec<FaceId> = made.filter(|f| !fill.contains(f)).collect();
    assert_eq!(rounds.len(), 3);
    let mut depth = f64::INFINITY;
    on_grid(got, &fill, &mut |surface, uv| {
        depth = depth.min((surface.point(uv) - p(40.0, 40.0, 40.0)).length());
    });
    [sharpest(got, &fill) / sharpest(got, &rounds), depth]
}

/// The rounds of a square corner with alike lead-ins run on through it as one shape: it bends
/// hardly more sharply than they do, and it takes off as much of the corner as they take off the
/// edges. The ball of their size is `sqrt(3) - 1 = 0.732` from the corner, and a lead-in's corner
/// is a little deeper, as its outlines are rounded. A fill that only spans the gap between the
/// rounds lies 1.1 deep at the shortest of these lengths and 3.5 at the longest, and it bends
/// twice as sharply as the shortest's rounds do.
#[test]
fn a_lead_in_corner_is_one_shape_with_its_rounds() {
    let ball = 3.0_f64.sqrt() - 1.0;
    for length in [0.2, 0.5, 1.0, 2.0, 3.0] {
        for radii in [None, Some(1.5)] {
            let [bend, depth] = bend_and_depth(&lead_in_corner(length, radii));
            assert!(bend < 1.15, "{length} {radii:?}: {bend}");
            assert!(depth > ball && depth < 0.82, "{length} {radii:?}: {depth}");
        }
    }
}
