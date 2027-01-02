// Written for solidcorex. Apache-2.0.
//! An edge a face uses twice is a seam only where its two pcurves lie a period apart; with
//! the same pcurves it is a slit, a [`Finding::Slit`] (row `PF3668`). Seams of the analytic
//! kinds and of their periodic NURBS twins stay clean; the slit row PF3648 found (a shaft's
//! side face fused over itself) and a spur cut into a plane face are found.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::expect_used
)]

use std::sync::Arc;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{
    Brep, Document, Draft, EdgeGeom, EdgeId, EdgeShape, FaceId, FaceRecord, RegionId, ShellRecord,
    UseGeom, VertexRecord,
};
use scx_check::{Finding, Findings, Scope, check, check_edit, check_feature};
use scx_curve::{Curve, Line};
use scx_num::budget::Stop;
use scx_num::cert::{Basis, Recorded};
use scx_num::extent1d::Extent1d;
use scx_num::extent2d::Extent2d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length};
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::{Plane, Surface};
use scx_testkit::bodies::made;

fn found(b: &Brep, scope: Scope) -> Findings {
    let doc = Document::with_resolution(b.resolution());
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::default(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    check(b, &mut cx, scope).unwrap()
}

/// The slits `scope` finds, as `(face, edge)`.
fn slits(b: &Brep, scope: Scope) -> Vec<(FaceId, EdgeId)> {
    of(&found(b, scope))
}

fn of(f: &Findings) -> Vec<(FaceId, EdgeId)> {
    f.list
        .iter()
        .filter_map(|f| match f {
            Finding::Slit { face, edge, .. } => Some((*face, *edge)),
            _ => None,
        })
        .collect()
}

/// The edges a face of `b` uses twice, as `(face, edge)`.
fn twice(b: &Brep) -> Vec<(FaceId, EdgeId)> {
    let mut out = Vec::new();
    for f in b.faces() {
        let mut edges: Vec<EdgeId> = f
            .uses()
            .filter(|u| matches!(u.geom(), UseGeom::Pcurve { .. }))
            .map(|u| u.edge().id())
            .collect();
        edges.sort();
        for w in edges.windows(2) {
            if w[0] == w[1] {
                out.push((f.id(), w[0]));
            }
        }
    }
    out
}

fn read(bytes: &[u8]) -> Brep {
    scx_record::decode(bytes, &Document::default(), scx_record::Limits::default()).unwrap()
}

/// `x`, or `to` when it is a rounding off it.
fn snap(x: f64, to: f64) -> f64 {
    if (x - to).abs() < 1e-12 { to } else { x }
}

/// `body` with every face rewritten as the NURBS image of its surface over the face's uv
/// box, in the same uv (as `faces_cross_nurbs.rs`'s twin): a round face's image is a closed
/// net over its whole period.
fn twin(body: &Brep) -> Brep {
    let swaps: Vec<(FaceId, Surface)> = body
        .faces()
        .map(|f| {
            let b = f.uv_box().expect("a uv box");
            let over = Extent2d::from_bounds(
                snap(b.x_interval().min(), 0.0),
                snap(b.y_interval().min(), 0.0),
                snap(b.x_interval().max(), 1.0),
                snap(b.y_interval().max(), 1.0),
            )
            .expect("a box");
            let image = f.surface().to_nurbs(&over).unwrap();
            (f.id(), Surface::Nurbs(Arc::new(image)))
        })
        .collect();
    let mut draft = body.clone().into_draft();
    for (id, s) in swaps {
        draft.face_mut(id).expect("the face").surface = s;
    }
    draft
        .finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

fn seamed() -> Vec<(&'static str, Brep)> {
    let doc = Document::default();
    let f = Frame::new(Point3::new(0.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    let t = Frame::new(
        Point3::new(0.3, -0.2, 0.1),
        Vec3::new(0.2, 0.3, 1.0),
        Vec3::new(1.0, 0.0, -0.2),
    )
    .unwrap();
    let l = Length::from_mm;
    vec![
        (
            "cylinder",
            made::cylinder(&f, l(10.0), l(40.0), &doc).unwrap().body,
        ),
        (
            "cylinder-tilted",
            made::cylinder(&t, l(1.0), l(2.0), &doc).unwrap().body,
        ),
        (
            "cone",
            made::cone(&f, [l(1.0), l(0.5)], l(2.0), &doc).unwrap().body,
        ),
        (
            "cone-apex",
            made::cone(&f, [l(1.0), l(0.0)], l(2.0), &doc).unwrap().body,
        ),
        ("sphere", made::sphere(&f, l(1.0), &doc).unwrap().body),
        ("torus", made::torus(&f, l(2.0), l(0.5), &doc).unwrap().body),
    ]
}

/// The seams of the round kinds, and of their closed NURBS twins, are not slits.
#[test]
fn seams_are_not_slits() {
    for (name, b) in seamed() {
        let mut bodies = vec![(name.to_owned(), b.clone())];
        // A cone's apex is past its NURBS image's domain (the net ends at the apex row).
        if name != "cone-apex" {
            bodies.push((format!("{name} twin"), twin(&b)));
        }
        for (what, b) in bodies {
            assert!(!twice(&b).is_empty(), "{what}: no seam");
            for scope in [Scope::Full, Scope::Feature] {
                let r = found(&b, scope);
                assert!(r.is_clean(), "{what} {scope:?}: {:?}", r.list);
            }
        }
    }
}

/// Row PF3648's wrong body, as main built it before that row (main 8935fdc397): a shaft
/// r 10 h 40 less the box `[-3,-11,10]..[13,11,30]`, its pocket floor (x = -3) deleted. Its
/// side face was fused over itself: the bands z 0..10 and z 30..40 joined along one line
/// edge the face uses twice with the same pcurve (u = 38.0129 both ways), which passed every
/// other test (Full clean, a "Solid" of `2000 pi`). The slit is found, and only it.
#[test]
fn the_pocket_floor_bodys_slit_is_found() {
    let b = read(include_bytes!("data/pf3648_pocket_floor_slit.scxr"));
    // The side face uses three edges twice: each band's own seam and the slit.
    let pairs = twice(&b);
    assert_eq!(pairs.len(), 3, "{pairs:?}");
    for scope in [Scope::Full, Scope::Feature] {
        let r = found(&b, scope);
        let got = slits(&b, scope);
        assert_eq!(got.len(), 1, "{scope:?}: {got:?}");
        assert!(pairs.contains(&got[0]), "{scope:?}: {got:?}");
        assert_eq!(r.list.len(), 1, "{scope:?}: {:?}", r.list);
        let Some(Finding::Slit { offset, .. }) = r.list.first() else {
            panic!("{:?}", r.list)
        };
        // The same pcurve both ways: the offset holds zero along both directions.
        assert!(offset.iter().all(|o| o.mag() < 1e-9), "{offset:?}");
    }
}

/// A slit is listed at an edit of its face or of an edge round it, and not at an edit of another face, where `base`
/// had it; `check_feature` lists it at each.
#[test]
fn a_slit_is_listed_at_the_edits_that_touch_its_face() {
    let base = read(include_bytes!("data/pf3648_pocket_floor_slit.scxr"));
    let all = slits(&base, Scope::Feature);
    let (face, edge) = all[0];
    let recorded = || {
        Some(Arc::new(Recorded {
            acc: Accuracy::new(Length::from_mm(2e-5)).unwrap(),
            basis: Basis::Measured,
        }))
    };
    let asked = |d: Draft| {
        let doc = Document::default();
        let after = d.finish(&doc).map_err(|u| u.cause).unwrap().0;
        let (settings, stop) = (Settings::new(), Stop::new());
        let (mut one, mut two) = (Scratch::default(), Scratch::default());
        let mut cx = Cx::new(&doc, &settings, &mut one, &stop, &NoTrace);
        let edited = check_edit(&after, &base, None, &mut cx, Scope::Feature).unwrap();
        let mut cx = Cx::new(&doc, &settings, &mut two, &stop, &NoTrace);
        let feature = check_feature(&after, &base, &[], &mut cx).unwrap();
        assert_eq!(of(&feature), all);
        of(&edited)
    };
    let mut elsewhere = 0;
    for f in base.faces() {
        // a bound on one use: the face differs, its edges do not
        let mut d = base.edit();
        d.face_mut(f.id()).unwrap().loops[0].uses[0].bound = recorded();
        if f.id() == face {
            assert_eq!(asked(d), all);
        } else {
            assert_eq!(asked(d), [], "{}", f.id());
            elsewhere += 1;
        }
    }
    assert!(elsewhere > 0);
    let mut d = base.edit();
    d.edge_mut(edge).unwrap().accuracy = recorded();
    assert_eq!(asked(d), all);
}

/// A plane face of the square `[0, 10]^2` with a spur from its corner to `(5, 5)`, the spur
/// used once each way: a slit (a sheet; no period on a plane). Without the spur, clean.
#[test]
fn a_spur_into_a_plane_face_is_a_slit() {
    let pts = [
        [0.0, 0.0],
        [10.0, 0.0],
        [10.0, 10.0],
        [0.0, 10.0],
        [5.0, 5.0],
    ];
    for spur in [false, true] {
        let mut d = Draft::new();
        let v: Vec<_> = pts[..4 + usize::from(spur)]
            .iter()
            .map(|&[x, y]| {
                d.add_vertex(VertexRecord::new(Point3::new(x, y, 0.0)))
                    .unwrap()
            })
            .collect();
        let line = |d: &mut Draft, a: usize, b: usize| {
            let (p, q) = (
                Point3::new(pts[a][0], pts[a][1], 0.0),
                Point3::new(pts[b][0], pts[b][1], 0.0),
            );
            let c = Curve::Line(Line::new(p, q - p).unwrap());
            let interval = Extent1d::new(0.0, 1.0).unwrap();
            let e = EdgeGeom::new(EdgeShape::Curve { curve: c, interval }, [v[a], v[b]]);
            d.add_edge(e).unwrap()
        };
        let mut uses = Vec::new();
        if spur {
            let s = line(&mut d, 0, 4);
            uses.push((s, Sense::Forward));
            uses.push((s, Sense::Reversed));
        }
        for i in 0..4 {
            uses.push((line(&mut d, i, (i + 1) % 4), Sense::Forward));
        }
        let doc = Document::default();
        let surface = Surface::Plane(Plane::new(Frame::WORLD));
        let shell = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
        let loops = d.exact_loops(&surface, &[uses], &doc).unwrap();
        d.add_face(FaceRecord::new(surface, [shell, shell], loops))
            .unwrap();
        let b = d.finish(&doc).map_err(|u| u.cause).unwrap().0;
        let want = if spur { twice(&b) } else { Vec::new() };
        assert_eq!(want.len(), usize::from(spur));
        for scope in [Scope::Full, Scope::Feature] {
            assert_eq!(slits(&b, scope), want, "spur {spur} {scope:?}");
        }
        // Import and Stitched do not ask it.
        assert!(slits(&b, Scope::Import).is_empty());
    }
}
