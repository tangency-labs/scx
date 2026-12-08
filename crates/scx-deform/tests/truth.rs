// Written for solidcorex. Apache-2.0.
//! The deformations against their closed forms (the pin's bend and twist truths, judged
//! against geometry, never against pin output): a bent block is an annular sector and a bent
//! rod a torus sector, their volume and area in closed form through scx-mass; bend then
//! unbend is the identity; a coaxial cylinder's twist is itself as a surface and its seam's
//! helix is VM2's certified fit, and twisting back is the identity to the fit's bound; each domain refusal names the face and edge; and the contract
//! holds on every result. A wedge (slanted edges in the planes of constant `v`) bends
//! to its Pappus volume and area and back to itself, and one reaching the axis is refused.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use std::f64::consts::PI;
use std::sync::Arc;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, FaceId, UseGeom};
use scx_check::{Contacts, contract};
use scx_curve::{Curve, Curve2};
use scx_deform::{DeformError, DeformRefusal, DeformUnsupported, deform};
use scx_mass::{RelAccuracy, area, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Bend, Image, Twist, Uv, VolumeMap};
use scx_testkit::bodies::made::{self, Region, Segment, Span};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// The map's frame: leaning off every world axis, so no rule leans on world alignment.
fn skew() -> Frame {
    Frame::new(
        Point3::new(1.0, -2.0, 0.5),
        Vec3::new(1.0, 1.0, 2.0),
        Vec3::new(1.0, -1.0, 0.0),
    )
    .unwrap()
}

/// The point at the skew frame's local `(u, v, w)`.
fn local(c: [f64; 3]) -> Point3 {
    let f = skew();
    let [u, v, w] = c;
    f.origin() + *f.x() * u + *f.y() * v + *f.z() * w
}

/// The frame at local `c` with the skew frame's axes.
fn at(c: [f64; 3]) -> Frame {
    let f = skew();
    Frame::new(local(c), *f.z(), *f.x()).unwrap()
}

/// The frame at local `c`, its z along local y and its x along local x.
fn along_y(c: [f64; 3]) -> Frame {
    let f = skew();
    Frame::new(local(c), *f.y(), *f.x()).unwrap()
}

fn bend(d: f64) -> VolumeMap {
    VolumeMap::Bend(Bend::new(skew(), mm(d)).unwrap())
}

fn unbend(d: f64) -> VolumeMap {
    VolumeMap::Unbend(Bend::new(skew(), mm(d)).unwrap())
}

/// The block over local `[u0, u0 + du] x [v0, v0 + dv] x [w0, w0 + dw]`.
fn block(lo: [f64; 3], size: [f64; 3]) -> Brep {
    made::block(&at(lo), size.map(mm), &Document::default())
        .unwrap()
        .body
}

fn run(body: &Brep, map: &VolumeMap) -> Result<Brep, DeformError> {
    run_with(body, map, &Settings::new(), &Stop::new())
}

fn run_with(
    body: &Brep,
    map: &VolumeMap,
    settings: &Settings,
    stop: &Stop,
) -> Result<Brep, DeformError> {
    let doc = Document::default();
    let mut scratch = Scratch::new();
    let mut cx = Cx::new(&doc, settings, &mut scratch, stop, &NoTrace);
    let done = deform(body, map, &mut cx)?;
    contract(&done.body, &mut cx, Contacts::Refused).unwrap_or_else(|e| panic!("contract: {e:?}"));
    Ok(done.body)
}

fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn surface_area(b: &Brep) -> f64 {
    area(
        b,
        RelAccuracy::new(1e-12).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

#[track_caller]
fn close(got: f64, want: f64, what: &str) {
    assert!(
        (got - want).abs() <= 1e-9 * want.abs().max(1.0),
        "{what}: {got}, want {want}"
    );
}

fn counts(b: &Brep) -> [usize; 3] {
    [b.faces().count(), b.edges().count(), b.vertices().count()]
}

#[test]
fn a_bent_block_is_an_annular_sector() {
    // u in [8, 12], v in [-6, 6], w in [0, 3], bent at d = 10: 1.2 rad of the annulus.
    let body = block([8.0, -6.0, 0.0], [4.0, 12.0, 3.0]);
    let bent = run(&body, &bend(10.0)).unwrap();
    assert_eq!(counts(&bent), counts(&body));
    let sweep = 12.0 / 10.0;
    let (r0, r1, h) = (8.0_f64, 12.0_f64, 3.0);
    close(vol(&bent), (r1 * r1 - r0 * r0) / 2.0 * sweep * h, "volume");
    let caps = (r1 * r1 - r0 * r0) * sweep;
    let walls = (r0 + r1) * sweep * h;
    let ends = 2.0 * (r1 - r0) * h;
    close(surface_area(&bent), caps + walls + ends, "area");
    // Every vertex where the map takes it.
    for (v, w) in body.vertices().zip(bent.vertices()) {
        assert!(w.point().distance(bend(10.0).map(v.point())) <= 1e-12);
    }
}

#[test]
fn a_bent_block_past_half_a_turn_is_still_exact() {
    // 5 rad of the annulus, under the bend's whole range 2 pi.
    let body = block([3.0, -10.0, 0.0], [2.0, 20.0, 1.0]);
    let bent = run(&body, &bend(4.0)).unwrap();
    close(vol(&bent), (25.0 - 9.0) / 2.0 * 5.0, "volume");
}

#[test]
fn a_bent_rod_is_a_torus_sector() {
    // A rod of radius 1 along y, its axis at u = 10, v from -5 to 5, bent at d = 8: the
    // torus sector of major radius 10 through 10 / 8 rad (Pappus).
    let rod = made::cylinder(
        &along_y([10.0, -5.0, 2.0]),
        mm(1.0),
        mm(10.0),
        &Document::default(),
    )
    .unwrap()
    .body;
    let bent = run(&rod, &bend(8.0)).unwrap();
    let sweep = 10.0 / 8.0;
    close(vol(&bent), PI * 10.0 * sweep, "volume");
    close(
        surface_area(&bent),
        2.0 * PI * 10.0 * sweep + 2.0 * PI,
        "area",
    );
}

#[test]
fn bend_then_unbend_is_the_identity() {
    let body = block([8.0, -6.0, 0.0], [4.0, 12.0, 3.0]);
    let rod = made::cylinder(
        &along_y([10.0, -5.0, 2.0]),
        mm(1.0),
        mm(10.0),
        &Document::default(),
    )
    .unwrap()
    .body;
    for b in [body, rod] {
        let bent = run(&b, &bend(10.0)).unwrap();
        let back = run(&bent, &unbend(10.0)).unwrap();
        let chained = run(&b, &VolumeMap::Chain(Arc::from([bend(10.0), unbend(10.0)]))).unwrap();
        for out in [&back, &chained] {
            assert_eq!(counts(out), counts(&b));
            for (v, w) in b.vertices().zip(out.vertices()) {
                assert!(w.point().distance(v.point()) <= 1e-12, "{v:?} vs {w:?}");
            }
            close(vol(out), vol(&b), "volume");
            close(surface_area(out), surface_area(&b), "area");
        }
    }
}

/// The rod of radius 2 on the twist's axis, local `w` from -1 to 2: 0.6 of a turn at pitch 5.
fn coaxial_rod() -> made::Made<made::CylinderFaces> {
    made::cylinder(
        &at([0.0, 0.0, -1.0]),
        mm(2.0),
        mm(3.0),
        &Document::default(),
    )
    .unwrap()
}

fn twist() -> VolumeMap {
    VolumeMap::Twist(Twist::new(skew(), mm(5.0)).unwrap())
}

/// The edge's curve and interval.
fn curve_of(b: &Brep, e: EdgeId) -> (Curve, Extent1d) {
    match &b.edge(e).unwrap().geometry().shape {
        EdgeShape::Curve { curve, interval } => (curve.clone(), *interval),
        EdgeShape::Collapsed => panic!("collapsed"),
    }
}

/// The largest distance between `want` taken through `map` and `got`, at the same parameter,
/// over 257 points of the interval.
fn apart(want: &(Curve, Extent1d), map: &VolumeMap, got: &(Curve, Extent1d)) -> f64 {
    assert_eq!(want.1, got.1, "the fit keeps the parameter");
    (0..=256)
        .map(|i| {
            let t = want.1.min() + (want.1.max() - want.1.min()) * f64::from(i) / 256.0;
            map.map(want.0.point(t)).distance(got.0.point(t))
        })
        .fold(0.0, f64::max)
}

/// The seam: the wall's edge used twice by it.
fn seam(made: &made::Made<made::CylinderFaces>) -> EdgeId {
    let wall = made.body.face(made.faces.wall).unwrap();
    let mut ids: Vec<EdgeId> = wall.uses().map(|u| u.edge().id()).collect();
    ids.sort();
    ids.windows(2).find(|w| w[0] == w[1]).unwrap()[0]
}

#[test]
fn a_coaxial_cylinder_twisted_is_itself_and_its_seam_a_fitted_helix() {
    let made = coaxial_rod();
    let twist = twist();
    // Each face's surface is its own image: the wall itself, each cap turned in its plane.
    let wall = made.body.face(made.faces.wall).unwrap();
    assert_eq!(
        twist.image(wall.surface(), local([2.0, 0.0, 0.0])),
        Image::Exact {
            surface: wall.surface().clone(),
            uv: Uv::Moved
        }
    );
    // The seam, a ruling off the axis, twists to a helix: VM2's certified fit, its pcurves
    // on the wall written a period apart.
    let twisted = run(&made.body, &twist).unwrap();
    assert_eq!(counts(&twisted), counts(&made.body));
    let s = seam(&made);
    let helix = curve_of(&twisted, s);
    assert!(matches!(helix.0, Curve::Nurbs(_)), "{:?}", helix.0);
    let aim = Document::default().resolution().approx().mm();
    let gap = apart(&curve_of(&made.body, s), &twist, &helix);
    assert!(gap <= aim, "the helix is within the aim: {gap}");
    // The edge's reach: the zone the ruling stood within, stretched by the twist over its
    // box, plus the fit's bound.
    let grow = made.body.edge(s).unwrap().bounding_box();
    let grow = grow.and_then(|b| twist.stretch(&b)).unwrap();
    let zone = Document::default().resolution().zone().mm();
    let acc = twisted
        .edge(s)
        .unwrap()
        .accuracy()
        .unwrap()
        .acc
        .reveal_length()
        .mm();
    assert!(
        acc > gap && acc <= zone * grow + aim * (1.0 + 1e-9),
        "{acc} {grow}"
    );
    // Each use's pcurve, FT5's spline in the wall's uv, within that reach.
    for u in twisted.edge(s).unwrap().uses() {
        let UseGeom::Pcurve {
            curve: Curve2::Nurbs(n),
            ..
        } = u.geom()
        else {
            panic!("{:?}", u.geom());
        };
        assert_eq!(n.degree(), scx_surface::PCURVE_DEGREE);
        assert!(
            u.bound().unwrap().acc.reveal_length().mm() <= acc,
            "{:?}",
            u.bound()
        );
    }
    for (v, w) in made.body.vertices().zip(twisted.vertices()) {
        assert!(w.point().distance(twist.map(v.point())) <= 1e-12);
    }
    // A twist keeps volume and the wall's area: the rod's own, within the fit's reach.
    let (r, h) = (2.0_f64, 3.0);
    let near = |got: f64, want: f64, what: &str| {
        assert!(
            (got - want).abs() <= 2.0 * PI * r * h * aim,
            "{what}: {got}, want {want}"
        );
    };
    near(vol(&twisted), PI * r * r * h, "volume");
    near(
        surface_area(&twisted),
        2.0 * PI * r * h + 2.0 * PI * r * r,
        "area",
    );
}

#[test]
fn a_twisted_rod_untwisted_is_the_identity_to_the_bound() {
    let made = coaxial_rod();
    let twist = twist();
    let untwist = twist.inverted();
    let aim = Document::default().resolution().approx().mm();
    let s = seam(&made);
    let line = curve_of(&made.body, s);
    let twisted = run(&made.body, &twist).unwrap();
    let back = run(&twisted, &untwist).unwrap();
    let chained = run(
        &made.body,
        &VolumeMap::Chain(Arc::from([twist.clone(), untwist])),
    )
    .unwrap();
    let id = VolumeMap::Chain(Arc::from([]));
    // Twice the aim for the two fits back to back; once for the chain, fitted in one.
    for (out, bound) in [(&back, 2.0 * aim), (&chained, aim)] {
        assert_eq!(counts(out), counts(&made.body));
        for (v, w) in made.body.vertices().zip(out.vertices()) {
            assert!(w.point().distance(v.point()) <= 1e-12, "{v:?} vs {w:?}");
        }
        let gap = apart(&line, &id, &curve_of(out, s));
        assert!(gap <= bound, "the seam is back within {bound}: {gap}");
        let tol = 2.0 * PI * 2.0 * 3.0 * bound;
        assert!((vol(out) - vol(&made.body)).abs() <= tol);
        assert!((surface_area(out) - surface_area(&made.body)).abs() <= tol);
    }
}

/// The refusal's face and edge, which must be the body's and meet.
#[track_caller]
fn named(body: &Brep, face: FaceId, edge: Option<EdgeId>) {
    let f = body.face(face).unwrap();
    if let Some(e) = edge {
        assert!(f.uses().any(|u| u.edge().id() == e));
    }
}

#[test]
fn bending_through_the_axis_is_refused() {
    let body = block([-1.0, -1.0, 0.0], [3.0, 2.0, 1.0]);
    match run(&body, &bend(5.0)) {
        Err(DeformError::Refused(DeformRefusal::MeetsAxis { face, edge })) => {
            named(&body, face, edge);
        }
        other => panic!("{other:?}"),
    }
}

#[test]
fn bending_past_the_range_is_refused() {
    // v in [-4, 4] at d = 1: past pi.
    let body = block([2.0, -4.0, 0.0], [1.0, 8.0, 1.0]);
    match run(&body, &bend(1.0)) {
        Err(DeformError::Refused(DeformRefusal::OutsideDomain { face, edge })) => {
            named(&body, face, edge);
        }
        other => panic!("{other:?}"),
    }
}

#[test]
fn unbending_across_the_cut_is_refused() {
    // A block sitting across the negative u half-plane (the unbend's cut at pi).
    let body = block([-5.0, -1.0, 0.0], [2.0, 2.0, 1.0]);
    match run(&body, &unbend(2.0)) {
        // Its faces square to the axis have edges no unbend rule takes (lines off the
        // axis), and its end faces hold the cut: the first face met decides which.
        Err(DeformError::Refused(DeformRefusal::OnCut { face, edge })) => {
            named(&body, face, edge);
        }
        Err(DeformError::Unsupported(DeformUnsupported::Curve { face, edge })) => {
            named(&body, face, Some(edge));
        }
        other => panic!("{other:?}"),
    }
    // A bent sector that wraps past the cut once unbent from a rotated frame: the rim
    // circles cross it.
    let bent = run(&block([3.0, -10.0, 0.0], [2.0, 20.0, 1.0]), &bend(4.0)).unwrap();
    let turned = Frame::new(skew().origin(), *skew().z(), -*skew().x()).unwrap();
    let across = VolumeMap::Unbend(Bend::new(turned, mm(4.0)).unwrap());
    match run(&bent, &across) {
        Err(DeformError::Refused(DeformRefusal::OnCut { face, edge })) => {
            named(&bent, face, edge);
        }
        other => panic!("{other:?}"),
    }
}

#[test]
fn the_budget_and_the_stop_are_kept() {
    let body = block([8.0, -6.0, 0.0], [4.0, 12.0, 3.0]);
    let tight = Settings::new().with_budget(5);
    assert_eq!(
        run_with(&body, &bend(10.0), &tight, &Stop::new()).err(),
        Some(DeformError::Exhausted { limit: 5 })
    );
    let stop = Stop::new();
    stop.set();
    assert_eq!(
        run_with(&body, &bend(10.0), &Settings::new(), &stop).err(),
        Some(DeformError::Cancelled)
    );
}

/// The prism of the polygon `profile` in the local `(u, w)` plane, over `v` in `[-h, h]`.
fn prism(profile: &[[f64; 2]], h: f64) -> Brep {
    let doc = Document::default();
    // Its x along local u, its z along -v, so its y is local w.
    let f = skew();
    let frame = Frame::new(f.origin(), -*f.y(), *f.x()).unwrap();
    let n = profile.len();
    let segs = (0..n)
        .map(|i| {
            let (a, b) = (profile[i], profile[(i + 1) % n]);
            Segment::line(Point2::new(a[0], a[1]), Point2::new(b[0], b[1]))
        })
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    made::extrude(&region, &frame, Span::new(mm(-h), mm(h)), &doc)
        .unwrap()
        .body
}

/// A trapezoid in `(u, w)`: bottom `u in [8, 12]` at `w = 0`, top `[9, 11]` at `w = 3`.
const WEDGE: [[f64; 2]; 4] = [[8.0, 0.0], [12.0, 0.0], [11.0, 3.0], [9.0, 3.0]];

#[test]
fn a_bent_wedge_is_its_pappus_solid_and_unbends_to_itself() {
    // v in [-6, 6] at d = 10: 1.2 rad. Every cross-section turns about the axis, so the
    // volume is A u_bar theta and each wall's area is its side's length times its centroid's
    // u times theta (Pappus); the ends keep the trapezoid's area.
    let body = prism(&WEDGE, 6.0);
    let bent = run(&body, &bend(10.0)).unwrap();
    assert_eq!(counts(&bent), counts(&body));
    let theta = 1.2;
    let area_profile = (4.0 + 2.0) / 2.0 * 3.0;
    close(vol(&bent), area_profile * 10.0 * theta, "volume");
    let slant = 10.0_f64.sqrt();
    let walls = (4.0 * 10.0 + 2.0 * 10.0 + slant * 11.5 + slant * 8.5) * theta;
    close(surface_area(&bent), 2.0 * area_profile + walls, "area");
    for (v, w) in body.vertices().zip(bent.vertices()) {
        assert!(w.point().distance(bend(10.0).map(v.point())) <= 1e-12);
    }
    // Back by the unbend, as two calls and as a chain.
    let back = run(&bent, &unbend(10.0)).unwrap();
    let chained = run(
        &body,
        &VolumeMap::Chain(Arc::from([bend(10.0), unbend(10.0)])),
    )
    .unwrap();
    for out in [&back, &chained] {
        assert_eq!(counts(out), counts(&body));
        for (v, w) in body.vertices().zip(out.vertices()) {
            assert!(w.point().distance(v.point()) <= 1e-12, "{v:?} vs {w:?}");
        }
        close(vol(out), vol(&body), "volume");
        close(surface_area(out), surface_area(&body), "area");
    }
}

#[test]
fn a_wedge_reaching_the_axis_is_refused() {
    // A slanted side running from u = 2 to u = -1: the bend folds it.
    let body = prism(&[[2.0, 0.0], [5.0, 0.0], [5.0, 3.0], [-1.0, 3.0]], 1.0);
    match run(&body, &bend(10.0)) {
        Err(DeformError::Refused(DeformRefusal::MeetsAxis { face, edge })) => {
            named(&body, face, edge);
        }
        other => panic!("{other:?}"),
    }
}
