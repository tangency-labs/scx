// Written for solidcorex. Apache-2.0.
//! Row `PF6220`: the case lab's `wedge_dimple_notch` with the smaller dimple (R 9.2), every curve
//! where the dimple breaks into the notch rounded. The dimple's rim on the slope passes within
//! about 2.6 mm of the notch's corners, so from r 1.5 the rounds on the notch's side walls
//! roll their sphere rails across the rim onto the slope: the pin trims them there (its cliff
//! overflow, `trim_at_creases`), as the crease trim does here.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use scx_blend::{BlendAsk, BlendOptions, Blended, CornerError, InsertError, Size, blend_with};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId};
use scx_check::{Class, Scope, Undecided};
use scx_mass::{MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::Proofs;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::Surface;
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn frame(o: [f64; 3], z: Vec3, x: Vec3) -> Frame {
    Frame::new(Point3::new(o[0], o[1], o[2]), z, x).unwrap()
}

fn block(f: &Frame, s: [f64; 3]) -> Brep {
    scx_make::block(f, s.map(mm), &mut PlainCx::new().cx(&Document::default()))
        .unwrap()
        .body
}

fn op(a: &Brep, b: &Brep, o: BooleanOp) -> Brep {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    boolean(a, b, o, &mut cx).unwrap().body
}

/// The case lab's wedge with a dimple of radius `big` breaking into the notch.
fn body(big: f64) -> Brep {
    body_in(big, |v| v, [Vec3::Z, Vec3::X])
}

/// [`body`] moved by the rotation `rot` (every frame's origin and axes), its sphere's own frame
/// axes `pole` (z, x) before the rotation: the same sphere whatever its pole.
fn body_in(big: f64, rot: fn(Vec3) -> Vec3, pole: [Vec3; 2]) -> Brep {
    body_at(big, rot, pole, Vec3::new(0.0, 0.0, 0.0))
}

/// [`body_in`], moved by `by` after the rotation.
fn body_at(big: f64, rot: fn(Vec3) -> Vec3, pole: [Vec3; 2], by: Vec3) -> Brep {
    let at = |o: [f64; 3], z: Vec3, x: Vec3| {
        let o = rot(Vec3::new(o[0], o[1], o[2])) + by;
        frame([o.x, o.y, o.z], rot(z), rot(x))
    };
    let cube = block(&at([0.0; 3], Vec3::Z, Vec3::X), [20.0; 3]);
    let h = 20.0 * 2.0_f64.sqrt();
    let n = 0.5_f64.sqrt();
    let half = block(
        &at([-20.0, h, h], Vec3::new(0.0, n, -n), Vec3::X),
        [60.0, 80.0, 60.0],
    );
    let ball = scx_make::sphere(
        &at([10.0, 5.0, 15.0], pole[0], pole[1]),
        mm(big),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body;
    let notch = block(&at([5.0, 10.0, -1.0], Vec3::Z, Vec3::X), [10.0, 11.0, 11.0]);
    let wedge = op(&cube, &half, BooleanOp::Intersect);
    op(
        &op(&wedge, &ball, BooleanOp::Subtract),
        &notch,
        BooleanOp::Subtract,
    )
}

/// Every edge between the sphere and a face of the notch (an axis plane; the slope is not).
fn break_edges(b: &Brep) -> Vec<EdgeId> {
    b.edges()
        .filter(|e| {
            let kinds: Vec<_> = e
                .fins()
                .filter_map(|f| b.face(f.face).map(|f| f.surface().clone()))
                .collect();
            kinds.len() == 2
                && kinds.iter().any(|s| matches!(s, Surface::Sphere(_)))
                && kinds.iter().any(|s| match s {
                    Surface::Plane(p) => {
                        let n = p.normal(Point2::new(0.0, 0.0));
                        [n.x.abs(), n.y.abs(), n.z.abs()]
                            .iter()
                            .any(|c| (c - 1.0).abs() < 1e-12)
                    }
                    _ => false,
                })
        })
        .map(scx_brep::Edge::id)
        .collect()
}

fn blended(b: &Brep, edges: Vec<EdgeId>, r: f64, section: Section) -> Result<Blended, InsertError> {
    blended_in(Proofs::Prove, b, edges, r, section)
}

/// [`blended`] under `proofs`.
fn blended_in(
    proofs: Proofs,
    b: &Brep,
    edges: Vec<EdgeId>,
    r: f64,
    section: Section,
) -> Result<Blended, InsertError> {
    let size = match section {
        Section::Circle => Size::Radius(mm(r)),
        _ => Size::Chamfer(scx_blend::Chamfer::Equal(mm(r))),
    };
    let asks = vec![BlendAsk {
        edges,
        size,
        section,
    }];
    let doc = Document::with_resolution(b.resolution());
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend_with(b, &asks, &BlendOptions::default(), &mut cx)
}

fn clean_volume(b: &Brep) -> f64 {
    let (undecided, volume) = undecided_and_volume(b, &Settings::new());
    assert!(undecided.is_empty(), "{undecided:?}");
    volume
}

/// `b` a solid with no finding by the Full check: the pairs it leaves undecided, and the volume.
fn undecided_and_volume(b: &Brep, settings: &Settings) -> (Vec<Undecided>, f64) {
    let doc = Document::with_resolution(b.resolution());
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, settings, &mut scratch, &stop, &NoTrace);
    let report = scx_check::check(b, &mut cx, Scope::Full).unwrap();
    assert_eq!(report.class, Class::Solid, "{report:?}");
    assert!(report.list.is_empty(), "{:?}", report.list);
    let spec = MassSpec::new(RelAccuracy::new(1e-12).unwrap());
    let volume = mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .volume;
    (report.undecided, volume)
}

/// The rounds of every break curve of the R 9.2 dimple, `r`: built, Full clean, with `faces`
/// faces and the pin's volume, whatever the order the four edges are picked in (row `PF6256`:
/// the six orders of [`orders_of`]). Both kernels build the rounds as exact
/// tori trimmed by exact planes and the sphere, so the two volumes differ only by where each
/// puts its vertices, within the zone (1e-5 mm) over the blend faces' area (under 100 mm^2):
/// 1e-3 mm^3, far below the 13 mm^3 the rounds remove at r 1. The pin's volumes were checked
/// independently by grid quadrature of the turned-region model (the removed volume to ~1e-4 of
/// itself). Every order builds the same body: the same faces, the volume to the same 1e-9 of
/// the part's 2900 mm^3 the mass integration reaches.
fn rounds_match_the_pin(r: f64, faces: usize, pin: f64) {
    let b = body(9.2);
    let mut first: Option<f64> = None;
    rounds_of(&b, true, r, faces, pin, &mut first);
    // the same sphere with its pole along x, and along a slant (row `PF6220`, t2: the trim
    // follows the wall, not the frame it is stored in), and the whole part rigidly turned
    // (x to y, y to z, z to x) with its sphere's pole: the same body each time
    let n = 3.0_f64.sqrt().recip();
    let slant = Vec3::new(n, n, n);
    let m = 0.5_f64.sqrt();
    let bodies = [
        body_in(9.2, |v| v, [Vec3::X, Vec3::Y]),
        body_in(9.2, |v| v, [slant, Vec3::new(0.0, m, -m)]),
        body_in(9.2, |v| Vec3::new(v.z, v.x, v.y), [Vec3::Z, Vec3::X]),
    ];
    for b in &bodies {
        rounds_of(b, false, r, faces, pin, &mut first);
    }
}

/// [`rounds_match_the_pin`] on the part `b`, its volume the same as `first`'s: picked in the
/// body's order, and where `every`, reversed and with each edge first.
fn rounds_of(b: &Brep, every: bool, r: f64, faces: usize, pin: f64, first: &mut Option<f64>) {
    let edges = break_edges(b);
    assert_eq!(edges.len(), 4);
    let orders = if every {
        orders_of(&edges)
    } else {
        vec![edges.clone()]
    };
    for order in orders {
        let out = blended(b, order.clone(), r, Section::Circle)
            .unwrap_or_else(|e| panic!("r {r}, picks {order:?}: {e:?}"));
        assert_eq!(
            out.done.body.faces().count(),
            faces,
            "r {r}, picks {order:?}"
        );
        let v = clean_volume(&out.done.body);
        assert!(
            (v - pin).abs() <= 1e-3,
            "r {r}, picks {order:?}: {v} against the pin's {pin}"
        );
        let same = *first.get_or_insert(v);
        assert!(
            (v - same).abs() <= 1e-9 * pin,
            "r {r}, picks {order:?}: {v} against {same} in the body's order"
        );
    }
}

/// At r 1 the side rounds' sphere rails would leave the sphere across the rim only past the
/// notch's corners: the leave runs out at its end face (row PF1204), as on main, and the body is
/// the pin's 14 faces.
#[test]
fn rounds_of_1_run_out_before_the_rim() {
    rounds_match_the_pin(1.0, 14, 2_893.539_066_4);
}

/// At r 1.5 the side rounds' sphere rails cross the dimple's rim partway along the notch's
/// short side-wall arcs: the crease trim cuts the turned rounds at the slope, the sphere face
/// left in four pieces (17 faces), the pin's body (row PF6220).
#[test]
fn rounds_of_1_5_are_trimmed_at_the_slope() {
    rounds_match_the_pin(1.5, 17, 2_880.108_427_501_888);
}

/// Six orders of the picks `edges`: the body's, reversed, each other edge first (three
/// rotations) and the first two swapped (not a rotation).
fn orders_of(edges: &[EdgeId]) -> Vec<Vec<EdgeId>> {
    let mut orders = vec![edges.to_vec(), edges.iter().rev().copied().collect()];
    for k in 1..edges.len() {
        let mut turned = edges.to_vec();
        turned.rotate_left(k);
        orders.push(turned);
    }
    let mut swapped = edges.to_vec();
    swapped.swap(0, 1);
    orders.push(swapped);
    orders
}

/// At r 2, the case lab's report, under Sample (what SolidCraft runs) and Prove: the pin's 17 faces and
/// volume, Full clean, in every order of the picks (row `PF6256`: region by region, the first
/// picked round owned the corner piece, and one order was refused at its NURBS edge). Prove refused every order until row
/// `PF6816` (row `PF6279`; why that row's rule builds it was not traced).
#[test]
fn rounds_of_2_are_trimmed_at_the_slope_in_any_order() {
    let b = body(9.2);
    let edges = break_edges(&b);
    assert_eq!(edges.len(), 4);
    for proofs in [Proofs::Sample, Proofs::Prove] {
        let mut first: Option<f64> = None;
        for order in orders_of(&edges) {
            let what = format!("{proofs:?}, picks {order:?}");
            let out = blended_in(proofs, &b, order, 2.0, Section::Circle)
                .unwrap_or_else(|e| panic!("{what}: {e:?}"));
            assert_eq!(out.done.body.faces().count(), 17, "{what}");
            let v = clean_volume(&out.done.body);
            assert!(
                (v - 2_863.735_053_019_455).abs() <= 1e-3,
                "{what}: {v} against the pin's"
            );
            let same = *first.get_or_insert(v);
            assert!(
                (v - same).abs() <= 1e-9 * same,
                "{what}: {v} against {same}"
            );
        }
    }
}

/// The dimple's faces (spheres) in `b`.
fn spheres(b: &Brep) -> usize {
    b.faces()
        .filter(|f| matches!(f.surface(), Surface::Sphere(_)))
        .count()
}

/// The volume of the unblended R 9.2 part ([`chamfers_of`]).
const WHOLE: f64 = 2_906.582_345_293;

/// Every break curve of the R 9.2 dimple chamfered `r` (row PF6244, Brett's case-lab report):
/// wider than the 0.65 mm bridge of sphere left between the notch's window and the dimple's rim
/// past the short side-wall arcs, the side chamfers are off the sphere and the ceiling's and
/// front's leave across the rim; the crease trim takes all four, cut at the slope, and builds
/// the four turns where they meet. 15 faces as the pin's, the sphere left in two, Full clean,
/// under Sample and Prove, in every order of the picks.
///
/// Truth (D59, docs/12 `chamfer-section-chord-setback`): each chamfer is its section turned about
/// the line through the sphere's centre square to its wall, the wall foot `r` from the edge
/// along the wall, the sphere foot `r` round the sphere's meridian (`r / R` rad); the removed
/// volume is the union of the four turned wedges, each kept on the notch's side of its two
/// neighbours' walls, and past both walls of a corner the common part of its two wedges, cut by
/// the slope. Grid midpoint quadrature of that indicator (independent
/// of both kernels; the cells the slope `z = y` halves counted half) at h 0.0125 mm: `removed`.
/// Halving h from 0.025 moved it by 0.0023 (r 1.5) and 0.0019 (r 2): the allowance is 0.003. It
/// is taken from the unblended part's own volume, 4000 less the ball's cap below the slope and
/// the notch's 1000, with the part they share, by a one-dimensional integral: [`WHOLE`]. The
/// pin's body takes the chord (each foot the straight `r`, `2 asin(r / 2R)` rad): the same
/// quadrature with chord feet removes `chord_more` more (the halving moved it by 0.0017 and
/// 0.0014: 0.002 allowed), the pin's distance from scx.
fn chamfers_of(r: f64, removed: f64, pin: f64, chord_more: f64) {
    let b = body(9.2);
    let whole = clean_volume(&b);
    assert!((whole - WHOLE).abs() <= 1e-9 * WHOLE, "{whole}");
    let truth = WHOLE - removed;
    let edges = break_edges(&b);
    assert_eq!(edges.len(), 4);
    let mut first: Option<f64> = None;
    let runs = orders_of(&edges)
        .into_iter()
        .map(|o| (Proofs::Sample, o))
        .chain([(Proofs::Prove, edges.clone())]);
    for (proofs, order) in runs {
        let out = blended_in(proofs, &b, order.clone(), r, Section::Chord)
            .unwrap_or_else(|e| panic!("r {r} {proofs:?}, picks {order:?}: {e:?}"));
        let got = &out.done.body;
        assert_eq!(got.faces().count(), 15, "r {r} {proofs:?}, picks {order:?}");
        assert_eq!(spheres(got), 2, "r {r} {proofs:?}, picks {order:?}");
        let v = clean_volume(got);
        assert!(
            (v - truth).abs() <= 3e-3,
            "r {r} {proofs:?}, picks {order:?}: {v} against the truth {truth}"
        );
        assert!(
            ((v - pin) - chord_more).abs() <= 2e-3,
            "r {r} {proofs:?}, picks {order:?}: {v} against the pin's {pin} by the chord's law"
        );
        let same = *first.get_or_insert(v);
        assert!(
            (v - same).abs() <= 1e-9 * same,
            "r {r} {proofs:?}, picks {order:?}: {v} against {same}"
        );
    }
}

#[test]
fn chamfers_of_1_5_are_trimmed_at_the_slope() {
    chamfers_of(1.5, 26.915_332, 2_879.636_550_085_809, 0.029_566);
}

/// At r 2 each side arc (1.25 long) is shorter than its chamfer is wide: the mitres at its two
/// ends cross within the section all along it, and its region is the wedge between them.
#[test]
fn chamfers_of_2_are_trimmed_at_the_slope() {
    chamfers_of(2.0, 49.083_008, 2_857.404_669_165_269, 0.093_980);
}

/// Below the bridge (r 1) and on the larger dimple (R 10, r 2) the side chamfers' rails stay on
/// the sphere and reach the notch's corners apart from their neighbours': today both are refused
/// naming the gap, as the pin refuses them (row PF6244's controls). Joining the two rails at a
/// common sphere foot is ruled out (it falls outside the wedge); a corner carried out to the
/// slope, as the wider chamfers' is, stays open: a missing capability, not a geometric limit.
#[test]
fn chamfers_whose_rails_end_apart_are_refused() {
    for (big, r) in [(9.2, 1.0), (10.0, 2.0)] {
        let b = body(big);
        let got = blended_in(Proofs::Sample, &b, break_edges(&b), r, Section::Chord);
        assert!(
            matches!(
                got,
                Err(InsertError::CornerSolve {
                    cause: CornerError::Apart { .. },
                    ..
                })
            ),
            "R {big} r {r}: {got:?}"
        );
    }
}

/// The R 9.2 part with its left side cut away above `z = 10.3` up to `x = wall`: a ridge is left
/// along the slope over the wall, `(wall, s, s)` from the step up.
fn ridged(wall: f64) -> (Brep, Vec<EdgeId>) {
    let step = block(
        &frame([-1.0, -1.0, 10.3], Vec3::Z, Vec3::X),
        [wall + 1.0, 22.0, 12.0],
    );
    let b = op(&body(9.2), &step, BooleanOp::Subtract);
    let ridge: Vec<EdgeId> = b
        .edges()
        .filter(|e| {
            [e.start().point(), e.end().point()]
                .iter()
                .all(|p| (p.x - wall).abs() < 1e-6 && (p.y - p.z).abs() < 1e-6)
        })
        .map(scx_brep::Edge::id)
        .collect();
    assert_eq!(ridge.len(), 1);
    (b, ridge)
}

fn chamfered(b: &Brep, asks: &[(Vec<EdgeId>, f64)]) -> Result<Blended, InsertError> {
    let asks: Vec<BlendAsk> = asks
        .iter()
        .map(|(edges, r)| BlendAsk {
            edges: edges.clone(),
            size: Size::Chamfer(scx_blend::Chamfer::Equal(mm(*r))),
            section: Section::Chord,
        })
        .collect();
    let doc = Document::with_resolution(b.resolution());
    let settings = Settings::new().with_proofs(Proofs::Sample);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend_with(b, &asks, &BlendOptions::default(), &mut cx)
}

/// The break curves chamfered 1.5 together with a ridge beside them, 0.3 (row PF6244, t2). At
/// `x = 3.9`, over the step at `z = 10.3`, the ridge's region is clear of the side chamfer (all
/// under `z = 10`) and of the ceiling's (all past `x = 5`) but runs through the piece their
/// corner adds past both. The two asks share no corner, so each is built as its own trim, and
/// the part both take is taken once: Full clean, less removed than the two alone add up to, more
/// than the dimple's alone, the same whichever ask is first. At `x = 2` the ridge is clear of
/// all of them, and the removals add up. (Rounds of one trim are the clearance's own tests,
/// `crease::clear`.)
#[test]
fn a_ridge_through_the_corners_added_piece_is_taken_once() {
    for (wall, meets) in [(3.9, true), (2.0, false)] {
        let (b, ridge) = ridged(wall);
        let whole = clean_volume(&b);
        let removed = |asks: &[(Vec<EdgeId>, f64)]| {
            let out = chamfered(&b, asks).unwrap_or_else(|e| panic!("wall {wall}: {e:?}"));
            whole - clean_volume(&out.done.body)
        };
        let (dimple, ridge) = ((break_edges(&b), 1.5), (ridge, 0.3));
        let both = removed(&[dimple.clone(), ridge.clone()]);
        let swapped = removed(&[ridge.clone(), dimple.clone()]);
        let (one, two) = (removed(&[dimple]), removed(&[ridge]));
        let slack = 1e-8 * whole;
        let tag = format!("wall {wall}: {both} (swapped {swapped}) of {one} + {two}");
        assert!((both - swapped).abs() <= slack, "{tag}");
        assert!(two > 0.1 && both > one + 0.1, "{tag}");
        if meets {
            assert!(both < one + two - 1e-3, "{tag}");
        } else {
            assert!((both - one - two).abs() <= slack, "{tag}");
        }
    }
}

/// The case lab's wedge itself (R 10) rounded 0.5 on its NURBS twin with geometry promotion
/// disabled (row `PF6007`): each side round's end cap runs on past the notch wall's old edge, on
/// that wall's plane, and is the wall continued, as on the analytic body and as the pin merges
/// it on its own twin. The pin's 14 faces and volume (2812.454585731) in both modes, with no
/// finding by the Full check in the body's own mode, and nothing undecided in Sample. In Prove the
/// check leaves two pairs with the ball's net undecided, as before the merge (row `PF6007`'s
/// rest): the slope, which cuts the ball in the dimple's circle (its place the middle of the 10 mm
/// cell the intersector stopped at, on neither face's edges), and a side round, tangent to the ball
/// along its rail. Before: 18 faces, each of the four caps (0.23 mm wide) a face of its own.
#[test]
fn the_rounds_on_the_nurbs_twin_run_their_walls_on() {
    let b = body(10.0);
    let edges = break_edges(&b);
    assert_eq!(edges.len(), 4);
    let twin = scx_bodyq::nurbs_twin(&b, &[]).unwrap().body;
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let asks = vec![BlendAsk {
            edges: edges.clone(),
            size: Size::Radius(mm(0.5)),
            section: Section::Circle,
        }];
        let doc = Document::with_resolution(twin.resolution());
        let settings = Settings::new()
            .with_proofs(proofs)
            .with_geometry_promotion_disabled(true);
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let out = blend_with(&twin, &asks, &BlendOptions::default(), &mut cx)
            .unwrap_or_else(|e| panic!("{proofs:?}: {e:?}"))
            .done
            .body;
        assert_eq!(out.faces().count(), 14, "{proofs:?}");
        let (undecided, v) = undecided_and_volume(&out, &settings);
        // the two pairs row PF6007 leaves open under Prove, each by its place and cause
        let open = |u: &Undecided| {
            let Undecided::SsiRefused {
                cause: scx_ssi::SsiError::Unresolved { at, .. },
                ..
            } = u
            else {
                return false;
            };
            [
                Point3::new(15.0, 10.0, 10.0),
                Point3::new(14.041_979, 13.080_532, 10.714_278),
            ]
            .iter()
            .any(|p| (*at - *p).length() < 1e-3)
        };
        let known = matches!(proofs, Proofs::Prove);
        assert!(
            undecided.iter().all(|u| known && open(u)) && undecided.len() <= 2,
            "{proofs:?}: {undecided:?}"
        );
        assert!((v - 2_812.454_585_731).abs() <= 1e-3, "{proofs:?}: {v}");
    }
}

/// `edges` of `b`'s NURBS twin rounded `r` with geometry promotion disabled, under `proofs`.
fn rounded_on_nets(
    proofs: Proofs,
    b: &Brep,
    edges: Vec<EdgeId>,
    r: f64,
) -> (Settings, Result<Blended, InsertError>) {
    rounded_by(proofs, b, vec![(edges, r)])
}

/// [`rounded_on_nets`] with an ask for each of `asks`, its edges and radius.
fn rounded_by(
    proofs: Proofs,
    b: &Brep,
    asks: Vec<(Vec<EdgeId>, f64)>,
) -> (Settings, Result<Blended, InsertError>) {
    let twin = scx_bodyq::nurbs_twin(b, &[]).unwrap().body;
    let asks: Vec<BlendAsk> = (asks.into_iter())
        .map(|(edges, r)| BlendAsk {
            edges,
            size: Size::Radius(mm(r)),
            section: Section::Circle,
        })
        .collect();
    let doc = Document::with_resolution(twin.resolution());
    let settings = Settings::new()
        .with_proofs(proofs)
        .with_geometry_promotion_disabled(true);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let out = blend_with(&twin, &asks, &BlendOptions::default(), &mut cx);
    (settings, out)
}

/// The rounds of `edges`, a closed ring on the dimple, on `b`'s NURBS twin at `r`: as many faces
/// and edges as on `b` itself (`faces`), so no step beside a corner is left a face of its own,
/// the volume `volume`, and no finding by the Full check, in both modes, nothing undecided in
/// Sample. In Prove the check leaves one pair undecided, the dimple's net with a round tangent to
/// it along its rail, at a place on the net: the pair row `PF6007` leaves open where no rail
/// leaves the rim (`the_rounds_on_the_nurbs_twin_run_their_walls_on`). `ball` is the dimple's
/// centre and radius.
fn ring_on_nets(
    tag: &str,
    b: &Brep,
    edges: &[EdgeId],
    ball: (Point3, f64),
    (r, faces, volume): (f64, usize, f64),
) {
    let exact = blended(b, edges.to_vec(), r, Section::Circle)
        .unwrap_or_else(|e| panic!("{tag}, r {r}, analytic: {e:?}"))
        .done
        .body;
    assert_eq!(exact.faces().count(), faces, "{tag}, r {r}, analytic");
    for proofs in [Proofs::Prove, Proofs::Sample] {
        let tag = format!("{tag}, r {r}, {proofs:?}");
        let (settings, out) = rounded_on_nets(proofs, b, edges.to_vec(), r);
        let out = out.unwrap_or_else(|e| panic!("{tag}: {e:?}")).done.body;
        let (undecided, v) = undecided_and_volume(&out, &settings);
        assert_eq!(out.faces().count(), faces, "{tag}");
        assert_eq!(out.edges().count(), exact.edges().count(), "{tag}");
        assert!((v - volume).abs() <= 1e-3, "{tag}: {v} against {volume}");
        let tangent = |u: &Undecided| {
            let Undecided::SsiRefused {
                a,
                b,
                cause: scx_ssi::SsiError::Untraced { at, .. },
                ..
            } = u
            else {
                return false;
            };
            (at.distance(ball.0) - ball.1).abs() <= 1e-6
                && out.edges().any(|e| {
                    let on: Vec<_> = e.fins().map(|f| f.face).collect();
                    on.contains(a) && on.contains(b)
                })
        };
        let known = usize::from(matches!(proofs, Proofs::Prove));
        assert!(
            undecided.len() <= known && undecided.iter().all(tangent),
            "{tag}: {undecided:?}"
        );
    }
}

/// The volumes of the R 9.2 dimple's four rounds, by radius: the pin's, and an integral of the
/// turned region written for row `PF7501` agrees to 1e-8.
const WIDE: [(f64, f64); 2] = [(1.5, 2_880.108_427_503), (2.0, 2_863.735_053_023)];

/// Rounds wide enough that their rails leave the dimple across its rim, every face a net (row
/// `PF7501`): the sheet of the four rounds and their corners, traced past the rim, is trimmed by
/// the slope. The analytic body's 17 faces, in both modes.
#[test]
fn a_ring_of_rounds_on_nets_is_trimmed_at_the_slope() {
    let b = body(9.2);
    let edges = break_edges(&b);
    let ball = (Point3::new(10.0, 5.0, 15.0), 9.2);
    for (r, volume) in WIDE {
        ring_on_nets("as built", &b, &edges, ball, (r, 17, volume));
    }
}

/// The same part turned (x to y, y to z, z to x), and moved 2000 along x.
#[test]
fn a_ring_of_rounds_on_nets_is_the_same_turned_and_far_out() {
    let turned = body_in(9.2, |v| Vec3::new(v.z, v.x, v.y), [Vec3::Z, Vec3::X]);
    let far = body_at(9.2, |v| v, [Vec3::Z, Vec3::X], Vec3::new(2000.0, 0.0, 0.0));
    let at = [Point3::new(15.0, 10.0, 5.0), Point3::new(2010.0, 5.0, 15.0)];
    for ((tag, b), at) in [("turned", turned), ("far out", far)].into_iter().zip(at) {
        let (r, volume) = WIDE[0];
        ring_on_nets(tag, &b, &break_edges(&b), (at, 9.2), (r, 17, volume));
    }
}

/// The wedge with a notch open at the far side, clear of the slope: its two walls and its floor
/// meet the dimple in a ring of three edges.
fn three_sided() -> Brep {
    let at = |o: [f64; 3]| frame(o, Vec3::Z, Vec3::X);
    let whole = block(&at([0.0; 3]), [20.0; 3]);
    let h = 20.0 * 2.0_f64.sqrt();
    let n = 0.5_f64.sqrt();
    let slope = frame([-20.0, h, h], Vec3::new(0.0, n, -n), Vec3::X);
    let wedge = op(
        &whole,
        &block(&slope, [60.0, 80.0, 60.0]),
        BooleanOp::Intersect,
    );
    let ball = scx_make::sphere(
        &at([10.0, 5.0, 15.0]),
        mm(9.3),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
    .body;
    let notch = block(&at([6.0, 10.5, -1.0]), [20.0, 11.0, 10.5]);
    op(
        &op(&wedge, &ball, BooleanOp::Subtract),
        &notch,
        BooleanOp::Subtract,
    )
}

/// A ring of three rounds is taken as one of four is (row `PF7501`): the analytic body's faces
/// and volume.
#[test]
fn a_ring_of_three_rounds_on_nets_is_trimmed_at_the_slope() {
    let b = three_sided();
    let edges = break_edges(&b);
    assert_eq!(edges.len(), 3);
    let r = 1.5;
    let exact = blended(&b, edges.clone(), r, Section::Circle).unwrap();
    let faces = exact.done.body.faces().count();
    let volume = clean_volume(&exact.done.body);
    let ball = (Point3::new(10.0, 5.0, 15.0), 9.3);
    ring_on_nets("three", &b, &edges, ball, (r, faces, volume));
}

/// The ring asked for in two parts of one radius is the ring; of two radii it is not taken: it
/// stays refused by the net its rounds end on, as before row `PF7501`.
#[test]
fn a_ring_of_two_radii_on_nets_is_not_taken() {
    let b = body(9.2);
    let edges = break_edges(&b);
    let (one, rest) = edges.split_at(1);
    let of = |r: f64| {
        let asks = vec![(one.to_vec(), 1.5), (rest.to_vec(), r)];
        rounded_by(Proofs::Sample, &b, asks)
    };
    let (settings, out) = of(1.5);
    let out = out.unwrap().done.body;
    let (undecided, v) = undecided_and_volume(&out, &settings);
    assert!(undecided.is_empty(), "{undecided:?}");
    assert_eq!(out.faces().count(), 17);
    assert!((v - 2_880.108_427_503).abs() <= 1e-3, "{v}");
    let err = format!("{:?}", of(1.6).1.err().unwrap());
    assert!(err.contains("why: NotPlane"), "{err}");
}

/// One edge of the ring alone is no ring. On nets the two whose rails leave the dimple across its
/// rim stay refused, by the net their end is read from; the two between them, whose rails stay on
/// it, are built.
#[test]
fn one_edge_of_the_ring_alone_on_nets_is_no_ring() {
    let b = body(9.2);
    let mut refused = 0;
    for e in break_edges(&b) {
        let (_, out) = rounded_on_nets(Proofs::Prove, &b, vec![e], 1.5);
        if let Err(err) = out {
            let err = format!("{err:?}");
            assert!(err.contains("why: NotPlane"), "{e:?}: {err}");
            refused += 1;
        }
    }
    assert_eq!(refused, 2);
}
