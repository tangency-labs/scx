// Written for solidcorex. Apache-2.0.
//! The offset surface as a body and the stand-in net (research 80 row OF7) against closed
//! forms: the pin's `offset_surface.rs` cases (box planes, a cylinder side, a ball, bad
//! arguments), measured on the exact B-rep as there, plus the cone's and torus's closed forms
//! and `certified_offset_net` on a NURBS cylinder whose offset radius is known. No number is
//! read from the pin.
//!
//! Not ported, by intent: the pin's `recorded_into` history lines (`Change::Generated`,
//! `FaceOrigin::OffsetOf`): the result's faces are named with the source face's own
//! `FaceOffset` in `OffsetSheets::faces`, and the stitch's `Changes` carries the operand
//! origin. The pin's `tolerance` argument is the document's resolution here.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use scx_brep::op::PlainCx;
use std::f64::consts::PI;
use std::sync::Arc;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId};
use scx_curve::Curve;
use scx_mass::{RelAccuracy, area, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_num::extent2d::Extent2d;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::Vec3;
use scx_offset::{
    EdgeImage, OffsetNetError, OffsetSheets, OffsetSheetsError, OffsetSurfaceError, Part, Route,
    certified_offset_net, offset_sheets, offset_surface,
};
use scx_surface::{Cylinder, Definition, Surface};

const AIM: f64 = 1e-2;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn run(body: &Brep, asks: &[(FaceId, f64)]) -> Result<OffsetSheets, OffsetSheetsError> {
    granted(body, asks, Settings::new())
}

fn granted(
    body: &Brep,
    asks: &[(FaceId, f64)],
    settings: Settings,
) -> Result<OffsetSheets, OffsetSheetsError> {
    let doc = Document::default();
    let asks: Vec<_> = asks.iter().map(|&(f, d)| (f, mm(d))).collect();
    let mut scratch = Scratch::new();
    let stop = Stop::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    offset_sheets(body, &asks, AIM, &mut cx)
}

fn rel(a: f64, b: f64) -> f64 {
    (a - b).abs() / b.abs().max(1e-9)
}

fn area_of(b: &Brep) -> f64 {
    area(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn volume_of(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

fn cube() -> scx_make::Made<scx_make::BlockFaces> {
    scx_make::block(
        &Frame::WORLD,
        [mm(10.0); 3],
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap()
}

/// A cube's top 5 up is a 10 x 10 square at z = 15, the offset of the top, its four corners
/// where the closed form puts them. Two faces across a sharp edge come apart (8 edges, none
/// shared); a distance of zero copies, and the two faces still share their edge. The body
/// is unchanged.
#[test]
fn planes_move_and_sharp_edges_come_apart() {
    let b = cube();
    let (top, side) = (b.faces.top, b.faces.sides[0]);
    let up = run(&b.body, &[(top, 5.0)]).unwrap();
    assert!(!up.closed);
    assert!(rel(area_of(&up.done.body), 100.0) < 1e-9);
    let mut corners: Vec<[f64; 3]> = up
        .done
        .body
        .vertices()
        .map(|v| v.point().to_array())
        .collect();
    corners.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let want = [
        [0.0, 0.0, 15.0],
        [0.0, 10.0, 15.0],
        [10.0, 0.0, 15.0],
        [10.0, 10.0, 15.0],
    ];
    assert_eq!(corners.len(), 4);
    for (g, w) in corners.iter().zip(want) {
        for k in 0..3 {
            assert!((g[k] - w[k]).abs() < 1e-9, "{g:?} {w:?}");
        }
    }
    assert_eq!(up.faces.len(), 1);
    assert_eq!(up.faces[0].offset.face, top);
    assert_eq!(up.faces[0].offset.offset.route, Route::Closed);
    assert!(up.done.body.face(up.faces[0].face).is_some());

    let two = run(&b.body, &[(top, 1.0), (side, 1.0)]).unwrap();
    assert!(!two.closed);
    assert_eq!(
        (two.done.body.faces().len(), two.done.body.edges().len()),
        (2, 8)
    );
    assert!(two.joined.joined.is_empty());

    let copy = run(&b.body, &[(top, 0.0), (side, 0.0)]).unwrap();
    assert!(rel(area_of(&copy.done.body), 200.0) < 1e-9);
    assert_eq!(copy.done.body.edges().len(), 7, "the shared edge is joined");
    assert_eq!(copy.faces[0].offset.offset.route, Route::Unmoved);
    assert!(rel(volume_of(&b.body), 1000.0) < 1e-9);
}

/// A cylinder's side (r 10, h 20, one face closed round its seam) moved out by 2 keeps its
/// seam joined, radius 12: area 2 pi 12 20, its rims circles of radius 12. Moved in past its
/// axis: refused, naming the radius.
#[test]
fn a_cylinder_side_changes_radius() {
    let c = scx_make::cylinder(
        &Frame::WORLD,
        mm(10.0),
        mm(20.0),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap();
    let wall = c.faces.wall;
    let out = run(&c.body, &[(wall, 2.0)]).unwrap();
    assert!(rel(area_of(&out.done.body), 2.0 * PI * 12.0 * 20.0) < 1e-9);
    let joined = run(&c.body, &[(wall, 0.0)]).unwrap();
    assert_eq!(
        out.done.body.edges().len(),
        joined.done.body.edges().len(),
        "the side still closes on its seam"
    );
    let radii: Vec<f64> = out
        .done
        .body
        .edges()
        .filter_map(|e| match e.shape() {
            scx_brep::EdgeShape::Curve {
                curve: Curve::Circle(k),
                ..
            } => Some(k.radius().mm()),
            _ => None,
        })
        .collect();
    assert_eq!(radii.len(), 2);
    assert!(radii.iter().all(|r| (r - 12.0).abs() < 1e-9), "{radii:?}");
    let Err(OffsetSheetsError::Faces(e)) = run(&c.body, &[(wall, -10.5)]) else {
        panic!("a radius past the axis is refused");
    };
    let scx_offset::OffsetFacesError::Face { face, cause } = e else {
        panic!("{e:?}");
    };
    assert_eq!(face, wall);
    assert!(matches!(
        cause,
        OffsetSurfaceError::Collapses {
            part: Part::Radius,
            ..
        }
    ));
}

/// A cylinder's wall moved out by just over the aim, and one cap as it was: the rim between them
/// is too near the limit to tell on a small share of the budget, and the wall's other rim is free
/// at any. So the sheets come out, the rim left open and told as spent, whichever cap it is; a
/// grant that ends is told as that and as nothing else (PR #2503).
#[test]
fn a_rim_no_share_tells_keeps_the_sheets() {
    let c = scx_make::cylinder(
        &Frame::WORLD,
        mm(1.0),
        mm(20.0),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap();
    let wall = c.faces.wall;
    let on = |cap: FaceId, out: f64, limit: u64| {
        let settings = Settings::new().with_budget(limit);
        granted(&c.body, &[(wall, out), (cap, 0.0)], settings)
    };
    let caps: Vec<FaceId> = (c.body.faces().map(scx_brep::Face::id))
        .filter(|&f| f != wall)
        .collect();
    assert_eq!(caps.len(), 2);
    for cap in caps {
        let two = |made: &OffsetSheets, limit: u64| {
            let b = &made.done.body;
            assert!(!made.closed, "{cap:?} {limit}");
            let count = (b.faces().len(), b.edges().len());
            assert_eq!(count, (2, 4), "{cap:?} {limit}");
        };
        let mut spent = 0;
        for limit in 1..=200 {
            match on(cap, 0.010_000_000_000_001, limit) {
                Ok(made) => {
                    two(&made, limit);
                    spent += u32::from(made.joined.spent().is_some());
                }
                Err(e) => {
                    assert_eq!(e.kind(), ErrorKind::Exhausted, "{cap:?} {limit}: {e:?}");
                    assert!(limit < 50, "{cap:?} {limit}: {e:?}");
                }
            }
        }
        assert!(spent > 0, "{cap:?}");
        for limit in [50, 120] {
            let made = on(cap, 0.010_000_000_000_001, limit).unwrap();
            assert!(made.joined.spent().is_some(), "{cap:?} {limit}");
        }
        // told apart on the same grant, and nothing left to say of it
        let made = on(cap, 0.010_000_000_000_01, 50).unwrap();
        two(&made, 50);
        assert!(made.joined.left.is_empty(), "{cap:?}: {:?}", made.joined);
        assert!(on(cap, 0.010_000_000_000_001, 1).is_err());
    }
}

/// A ball (r 10) moved out by 2: its one face closes on its seam and poles into the ball of
/// radius 12 (area 4 pi 144, volume 4 pi 1728 / 3), as many edges as the ball; moved in to
/// its centre: refused.
#[test]
fn a_ball_closes_and_is_refused_at_its_centre() {
    let s = scx_make::sphere(
        &Frame::WORLD,
        mm(10.0),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap();
    let out = run(&s.body, &[(s.faces.face, 2.0)]).unwrap();
    assert!(out.closed, "the offset ball closes into a solid");
    assert_eq!(out.done.body.edges().len(), s.body.edges().len());
    assert!(rel(area_of(&out.done.body), 4.0 * PI * 144.0) < 1e-9);
    assert!(rel(volume_of(&out.done.body), 4.0 / 3.0 * PI * 1728.0) < 1e-9);
    assert!(matches!(
        run(&s.body, &[(s.faces.face, -10.0)]),
        Err(OffsetSheetsError::Faces(_))
    ));
}

/// The first circular edge of `face`, tilted by `angle` about the frame's x axis through its
/// start (a vertex stays on it): off the surface's axis, so no longer the circle the surface
/// carries and its offset is no circle (a cylinder's tilted section is an ellipse). The body
/// still finishes when the tilt's gap is within the document's resolution, so the angle
/// here is a hair (the rim of radius 10 moves 1e-6, the resolution is 1e-5) and the
/// refusal is for being off the structure, not for the document's gap.
fn with_tilted_rim(body: &Brep, face: FaceId, angle: f64) -> Brep {
    let rim = body
        .face(face)
        .unwrap()
        .loops()
        .flat_map(|l| l.uses().map(|u| u.edge().id()).collect::<Vec<_>>())
        .find(|&e| {
            matches!(
                body.edge(e).unwrap().shape(),
                scx_brep::EdgeShape::Curve {
                    curve: Curve::Circle(_),
                    ..
                }
            )
        })
        .unwrap();
    let mut draft = body.edit();
    let geom = draft.edge_mut(rim).unwrap();
    let scx_brep::EdgeShape::Curve {
        curve: Curve::Circle(c),
        interval,
    } = geom.shape.clone()
    else {
        panic!("the rim is a circle");
    };
    let f = c.frame();
    let (s, k) = scx_num::fmath::sin_cos(angle);
    let z = Vec3::new(0.0, -s, k);
    let tilted = Frame::new(f.origin(), z, *f.x()).unwrap();
    geom.shape = scx_brep::EdgeShape::Curve {
        curve: Curve::Circle(scx_curve::Circle::new(tilted, c.radius(), c.sense()).unwrap()),
        interval,
    };
    draft
        .finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

/// An edge whose image is no line or circle is refused by name (`EdgeImage::Off`), with the
/// surface and curve kinds: a cylinder's and a cone's rim circle tilted off the axis (by a
/// hair, within the document's resolution) is not about the axis, and its offset is no circle.
#[test]
fn an_edge_whose_image_is_no_circle_is_refused_by_name() {
    let doc = Document::default();
    let cyl = scx_make::cylinder(
        &Frame::WORLD,
        mm(10.0),
        mm(20.0),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap();
    let bent = with_tilted_rim(&cyl.body, cyl.faces.wall, 1e-7);
    let Err(OffsetSheetsError::Edge { face, why, .. }) = run(&bent, &[(cyl.faces.wall, 1.0)])
    else {
        panic!("a tilted rim has no circle image");
    };
    assert_eq!(face, cyl.faces.wall);
    assert_eq!(
        why,
        EdgeImage::Off {
            surface: "cylinder",
            curve: "circle"
        }
    );

    let cone = scx_make::cone(
        &Frame::WORLD,
        [mm(10.0), mm(5.0)],
        mm(20.0),
        &mut PlainCx::new().cx(&doc),
    )
    .unwrap();
    let bent = with_tilted_rim(&cone.body, cone.faces.wall, 1e-7);
    let Err(OffsetSheetsError::Edge { why, .. }) = run(&bent, &[(cone.faces.wall, 1.0)]) else {
        panic!("a tilted rim has no circle image");
    };
    assert_eq!(
        why,
        EdgeImage::Off {
            surface: "cone",
            curve: "circle"
        }
    );
    // The same faces, untilted, still offset; and a distance of zero copies any edge.
    assert!(run(&cyl.body, &[(cyl.faces.wall, 1.0)]).is_ok());
    assert!(run(&bent, &[(cone.faces.wall, 0.0)]).is_ok());
}

/// Arguments: no face, a face twice, a face the body lacks, an aim of 0.
#[test]
fn bad_arguments_are_refused() {
    let b = cube();
    let top = b.faces.top;
    assert!(matches!(run(&b.body, &[]), Err(OffsetSheetsError::NoFaces)));
    assert!(matches!(
        run(&b.body, &[(top, 1.0), (top, 1.0)]),
        Err(OffsetSheetsError::Faces(
            scx_offset::OffsetFacesError::Repeated { .. }
        ))
    ));
    let absent = FaceId::from_raw(60);
    assert!(matches!(
        run(&b.body, &[(absent, 1.0)]),
        Err(OffsetSheetsError::Faces(
            scx_offset::OffsetFacesError::NoFace { .. }
        ))
    ));
    let doc = Document::default();
    let (mut scratch, settings, stop) = (Scratch::new(), Settings::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    assert!(matches!(
        offset_sheets(&b.body, &[(top, mm(1.0))], 0.0, &mut cx),
        Err(OffsetSheetsError::NotAim { .. })
    ));
}

/// A frustum's wall (radii 2 and 6, height 8, slant sqrt 80) moved out by d is the frustum
/// of the same slant with radii r + d cos(a), where cos(a) = 8 / sqrt 80 for the half angle
/// a: lateral area pi (r1 + r2 + 2 d cos a) sqrt 80. Moved in by 1 it is the same with -1.
/// Each of its rims is a circle of that radius.
#[test]
fn a_cone_wall_moves_to_the_closed_form_frustum() {
    let c = scx_make::cone(
        &Frame::WORLD,
        [mm(2.0), mm(6.0)],
        mm(8.0),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap();
    let slant = 80.0_f64.sqrt();
    let cos_a = 8.0 / slant;
    for d in [1.5, -1.0] {
        let out = run(&c.body, &[(c.faces.wall, d)]).unwrap();
        let want = PI * (2.0 + 6.0 + 2.0 * d * cos_a) * slant;
        assert!(rel(area_of(&out.done.body), want) < 1e-9, "{d}");
        let mut radii: Vec<f64> = out
            .done
            .body
            .edges()
            .filter_map(|e| match e.shape() {
                scx_brep::EdgeShape::Curve {
                    curve: Curve::Circle(k),
                    ..
                } => Some(k.radius().mm()),
                _ => None,
            })
            .collect();
        radii.sort_by(|a, b| a.partial_cmp(b).unwrap());
        assert_eq!(radii.len(), 2);
        assert!((radii[0] - (2.0 + d * cos_a)).abs() < 1e-9, "{radii:?}");
        assert!((radii[1] - (6.0 + d * cos_a)).abs() < 1e-9, "{radii:?}");
    }
}

/// A ring torus (R 10, r 3) moved out by 1: its one face closes on its two seams into the
/// torus of tube radius 4: area 4 pi^2 R r', volume 2 pi^2 R r'^2.
#[test]
fn a_torus_closes_on_its_seams_with_the_new_tube() {
    let t = scx_make::torus(
        &Frame::WORLD,
        mm(10.0),
        mm(3.0),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap();
    let out = run(&t.body, &[(t.faces.face, 1.0)]).unwrap();
    assert!(out.closed);
    assert_eq!(out.done.body.edges().len(), t.body.edges().len());
    assert!(rel(area_of(&out.done.body), 4.0 * PI * PI * 10.0 * 4.0) < 1e-9);
    assert!(rel(volume_of(&out.done.body), 2.0 * PI * PI * 10.0 * 16.0) < 1e-9);
}

/// A quarter of the radius-5 cylinder as a NURBS net: its `u` round the axis (a net read as
/// a revolution, `offset_revolved`) or, `across`, its `u` and `v` exchanged and its turn
/// raised to degree 3, the same surface exactly (no revolution: `offset_revolved` reads a
/// degree-2 turn; its normal points in).
fn nurbs_quarter(across: bool) -> Surface {
    let c = Cylinder::new(Frame::WORLD, mm(5.0), scx_num::frame::Sense::Forward).unwrap();
    let n = c
        .to_nurbs(&Extent2d::from_bounds(0.0, 0.0, 0.5 * PI, 10.0).unwrap())
        .unwrap();
    Surface::Nurbs(Arc::new(if across {
        n.swapped()
            .elevate(scx_nurbs_surface::ParamAxis::V, 1)
            .unwrap()
    } else {
        n
    }))
}

/// The face on all of `s` moved by each `(d, r)`: the offset is `route`, it is the same piece
/// of radius `r`, every edge point at that distance from the axis (within the aim), its four
/// edges fitted NURBS curves, the area the source's scaled by `r / 5`, and the sheet checks
/// clean.
fn fits_its_edges(s: &Surface, route: Route, moves: [(f64, f64); 2]) {
    let dom = match s {
        Surface::Nurbs(n) => n.domain(),
        _ => unreachable!(),
    };
    let made = scx_make::face(
        s,
        &scx_make::Bound::Box(dom),
        &mut PlainCx::new().cx(&Document::default()),
    )
    .unwrap();
    let source = area_of(&made.body);
    for (d, r) in moves {
        let out = run(&made.body, &[(made.faces, d)]).unwrap();
        assert!(!out.closed);
        assert_eq!(out.faces[0].offset.offset.route, route);
        let body = &out.done.body;
        let mut fitted = 0;
        for e in body.edges() {
            let scx_brep::EdgeShape::Curve { curve, interval } = e.shape() else {
                continue;
            };
            if matches!(curve, Curve::Nurbs(_)) {
                fitted += 1;
            }
            for k in 0..=8 {
                let t = interval.min() + (interval.max() - interval.min()) * f64::from(k) / 8.0;
                let p = curve.point(t);
                let rho = scx_num::fmath::hypot(p.x, p.y);
                assert!((rho - r).abs() < 2.0 * AIM, "offset {d}: {rho} at {t}");
            }
        }
        assert_eq!(fitted, 4, "offset {d}");
        let a = area_of(body);
        assert!(rel(a, source * r / 5.0) < 1e-6, "offset {d}: {a}");
        let found = scx_check::check(
            body,
            &mut PlainCx::new().cx(&Document::default()),
            scx_check::Scope::Import,
        )
        .unwrap();
        assert!(found.list.is_empty(), "offset {d}: {:?}", found.list);
    }
}

/// A NURBS face's offset is the procedural route (row PF1107, the pin's
/// `offset_surface_rail`): each edge is the certified cubic fit of its image, its pcurve the
/// source's. A piece of a radius-5 cylinder as a NURBS net that is no revolution (its `u`
/// along the axis), moved in by 1 and out by 1 (its normal points in), is the same piece of
/// radius 4 or 6.
#[test]
fn a_defined_offset_fits_its_edges() {
    fits_its_edges(
        &nurbs_quarter(true),
        Route::Defined,
        [(1.0, 4.0), (-1.0, 6.0)],
    );
}

/// A NURBS net read as a revolution takes the revolution of its offset meridian, on the
/// source's `uv`; each edge is its pcurve's image on that net (the pin's `EdgeuseOffset`
/// approximating the uv curve on the offset surface): the net restricted to an iso line, or
/// the certified fit. The same piece, moved out by 1 and in by 1, is radius 6 or 4.
#[test]
fn a_revolved_offset_fits_its_edges() {
    fits_its_edges(
        &nurbs_quarter(false),
        Route::Revolved,
        [(1.0, 6.0), (-1.0, 4.0)],
    );
}

/// The same faces offset on every budget up to the first that is enough: each below it says that it ran out, in
/// the images of the edges too, on the definition and on the net of a revolution, and none that an edge has none.
#[test]
fn a_sheet_offset_short_of_budget_says_so() {
    for across in [true, false] {
        let s = nurbs_quarter(across);
        let Surface::Nurbs(n) = &s else {
            unreachable!()
        };
        let (doc, uv) = (Document::default(), scx_make::Bound::Box(n.domain()));
        let made = scx_make::face(&s, &uv, &mut PlainCx::new().cx(&doc)).unwrap();
        let (mut limit, mut wrong) = (0, Vec::new());
        let out = loop {
            let settings = Settings::new().with_budget(limit);
            match granted(&made.body, &[(made.faces, 1.0)], settings) {
                Ok(out) => break out,
                Err(e) if e.kind() == ErrorKind::Exhausted => {}
                Err(e) => wrong.push((limit, e)),
            }
            limit += 1 + limit / 200;
            assert!(limit < 1_000_000);
        };
        let (first, last) = (wrong.first(), wrong.last());
        assert!(
            wrong.is_empty(),
            "{across}: {} below {limit}, {first:?} to {last:?}",
            wrong.len()
        );
        assert!(limit > 20, "{limit}");
        let ample = run(&made.body, &[(made.faces, 1.0)]).unwrap();
        let (got, want) = (area_of(&out.done.body), area_of(&ample.done.body));
        assert_eq!(got.to_bits(), want.to_bits(), "{across}: {got} {want}");
        let r = if across { 4.0 } else { 6.0 };
        let source = area_of(&made.body);
        assert!(rel(got, source * r / 5.0) < 1e-6, "{across}: {got}");
    }
}

// ------------------------------------------------------- certified_offset_net

/// A radius-5 NURBS cylinder over its whole domain, its `u` along the axis and its turn raised
/// to degree 3 (no revolution, so its offset is the definition; its normal points in), offset
/// by -1: every point of the
/// offset is 6 from the axis, so the net's gap is the distance from 6.
fn offset_of_nurbs_cylinder() -> (Surface, Extent2d) {
    let c = Cylinder::new(Frame::WORLD, mm(5.0), scx_num::frame::Sense::Forward).unwrap();
    let n = c
        .to_nurbs(&Extent2d::from_bounds(0.0, 0.0, 2.5 * PI, 10.0).unwrap())
        .unwrap()
        .swapped()
        .elevate(scx_nurbs_surface::ParamAxis::V, 1)
        .unwrap();
    let dom = n.domain();
    let s = Surface::Nurbs(Arc::new(n));
    let off = offset_surface(
        &s,
        mm(-1.0),
        Some(dom),
        AIM,
        &mut Budget::new(50_000_000),
        &Stop::new(),
    )
    .unwrap();
    assert!(
        matches!(&off.surface, Surface::Procedural(p) if matches!(p.definition(), Definition::Offset(_)))
    );
    (off.surface, dom)
}

fn radial_gaps(net: &Surface, over: Extent2d) -> f64 {
    let mut worst = 0.0_f64;
    for i in 0..9 {
        for j in 0..9 {
            let uv = scx_num::vector2d::Point2::new(
                over.x_min() + (over.x_max() - over.x_min()) * f64::from(i) / 8.0,
                over.y_min() + (over.y_max() - over.y_min()) * f64::from(j) / 8.0,
            );
            let p = net.point(uv);
            worst = worst.max((scx_num::fmath::hypot(p.x, p.y) - 6.0).abs());
        }
    }
    worst
}

/// Within the offset's own bound the net is the recorded one, for no work; a tighter
/// tolerance refits it, and in both the net's radial miss from 6 is within the bound given
/// and the bound is within the tolerance.
#[test]
fn the_stand_in_net_is_within_its_certified_bound_of_the_known_radius() {
    let (s, dom) = offset_of_nurbs_cylinder();
    let Surface::Procedural(p) = &s else { panic!() };
    let Definition::Offset(o) = p.definition() else {
        panic!()
    };
    let recorded = o.bound();

    let mut b = Budget::new(50_000_000);
    let loose = certified_offset_net(&s, AIM.max(recorded), &mut b, &Stop::new())
        .unwrap()
        .unwrap();
    assert_eq!(b.used(), 0, "a read");
    assert_eq!(loose.bound, recorded);
    assert_eq!(loose.over, dom);
    assert!(radial_gaps(&loose.net, loose.over) <= loose.bound + 1e-12);

    let tol = recorded / 20.0;
    let mut b = Budget::new(50_000_000);
    let tight = certified_offset_net(&s, tol, &mut b, &Stop::new())
        .unwrap()
        .unwrap();
    assert!(b.used() > 0, "a refit");
    assert!(tight.bound <= tol, "{} {tol}", tight.bound);
    assert!(radial_gaps(&tight.net, tight.over) <= tight.bound + 1e-12);
    assert!(matches!(tight.net, Surface::Nurbs(_)));
}

#[test]
fn a_surface_that_is_no_offset_has_no_net_and_a_bad_tolerance_is_refused() {
    let cyl = Surface::Cylinder(
        Cylinder::new(Frame::WORLD, mm(5.0), scx_num::frame::Sense::Forward).unwrap(),
    );
    let stop = Stop::new();
    assert_eq!(
        certified_offset_net(&cyl, 1e-3, &mut Budget::new(10), &stop),
        Ok(None)
    );
    let (s, _) = offset_of_nurbs_cylinder();
    for t in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        assert!(matches!(
            certified_offset_net(&s, t, &mut Budget::new(10), &stop),
            Err(OffsetNetError::NotTolerance { .. })
        ));
    }
    // A refit that cannot be afforded says so, by the fit's own refusal.
    assert!(matches!(
        certified_offset_net(&s, 1e-9, &mut Budget::new(1), &stop),
        Err(OffsetNetError::Refit(_))
    ));
    let _ = Vec3::new(0.0, 0.0, 0.0);
}
