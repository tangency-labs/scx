// Written for solidcorex. Apache-2.0.
//! Row `PF800` for the morph's writer: a body whose map moves a face 1e-6 to 9e-6, inside the
//! resolution, comes out with records that cover what its fitted faces and edges stand off one
//! another (the checker's gaps judge it), and its volume, Cavalieri's for a shear, is the same
//! where the body stands and after it is moved 10 mm.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Contacts, Scope};
use scx_deform::{Carry, Faces, Projection, Reference, SurfaceMorph, UvMatch, morph};
use scx_mass::{RelAccuracy, area, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector3d::Vec3;
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_testkit::bodies::made;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn nurbs(degree: usize, knots: &[f64], pole: impl Fn(usize, usize) -> [f64; 3]) -> NurbsSurface<3> {
    let n = knots.len() - degree - 1;
    let pts = (0..n)
        .flat_map(|i| (0..n).map(move |j| (i, j)))
        .map(|(i, j)| pole(i, j))
        .collect();
    let k = || KnotVector::new(degree, knots.to_vec()).unwrap();
    NurbsSurface::new(k(), k(), Net::new(n, n, pts).unwrap(), None).unwrap()
}

/// The bilinear sheet `[-5, 15]^2` on `z = 0`: wider than the block over it, so every foot of
/// the map lies inside its domain.
fn flat() -> NurbsSurface<3> {
    nurbs(1, &[0.0, 0.0, 1.0, 1.0], |i, j| {
        [i as f64 * 20.0 - 5.0, j as f64 * 20.0 - 5.0, 0.0]
    })
}

/// The quadratic dome over `[-5, 15]^2`, peak `h` at the centre.
fn dome(h: f64) -> NurbsSurface<3> {
    nurbs(2, &[0.0, 0.0, 0.0, 1.0, 1.0, 1.0], |i, j| {
        let z = if i == 1 && j == 1 { 4.0 * h } else { 0.0 };
        [i as f64 * 10.0 - 5.0, j as f64 * 10.0 - 5.0, z]
    })
}

fn sheet(s: NurbsSurface<3>) -> Reference {
    let m = scx_make::nurbs_sheet(s, None, &mut PlainCx::new().cx(&Document::default())).unwrap();
    let face = m.body.faces().next().unwrap().id();
    Reference::of_face(&m.body, face).unwrap()
}

/// The largest bound recorded on any use, edge or vertex of `b`, even inside its resolution.
/// The largest rim record of `b`'s faces (a face's own, its edges' and vertices'): under
/// research 98 (a1e) a face no longer reads a use bound its edge's record already holds.
fn largest_record(b: &Brep) -> f64 {
    b.faces()
        .filter_map(scx_brep::Face::rim_accuracy)
        .map(|a| a.length().mm())
        .fold(0.0, f64::max)
}

/// `b` checked clean (its edges against its faces, uses and vertices within their records),
/// and its volume with the stated error.
fn measured(b: &Brep, what: &str) -> (f64, f64) {
    let doc = Document::with_resolution(b.resolution());
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let found = scx_check::check(b, &mut cx, Scope::Import).unwrap();
    assert!(
        found.list.is_empty() && found.undecided.is_empty(),
        "{what}: {:?} {:?}",
        found.list,
        found.undecided
    );
    scx_check::contract(b, &mut cx, Contacts::Refused).unwrap_or_else(|e| panic!("{what}: {e:?}"));
    let v = volume(
        b,
        RelAccuracy::new(1e-10).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    (v.value, v.error)
}

fn surface_area(b: &Brep) -> f64 {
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

#[test]
fn a_shear_inside_the_resolution_records_what_its_fits_stand_off_and_closes_the_volume() {
    let doc = Document::default();
    let base = sheet(flat());
    for h in [1e-6, 5e-6, 9e-6] {
        let control = sheet(dome(h));
        let m = SurfaceMorph::new(
            base.clone(),
            control,
            Projection::Normal,
            Carry::Translate,
            UvMatch::SAME,
            1.0,
        )
        .unwrap();
        let block = made::block(&Frame::WORLD, [10.0, 10.0, 2.0].map(mm), &doc)
            .unwrap()
            .body;
        for aim in [1e-2, 1e-5] {
            let what = format!("dome {h}, aim {aim}");
            let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let out = morph(&block, &m, Faces::All, mm(aim), &mut cx)
                .unwrap_or_else(|e| panic!("{what}: {e:?}"))
                .body;
            let (v, err) = measured(&out, &what);
            let reach = surface_area(&out) * aim.min(1e-5) / 4.0;
            // Cavalieri: a shear keeps the volume
            assert!(
                (v - 200.0).abs() <= reach + err,
                "{what}: volume {v}, reach {reach}"
            );
            // every fitted edge records at least the zone (never tighter inside it), and every
            // use keeps a bound of its own
            let zone = out.resolution().zone().mm();
            for e in out.edges() {
                let acc = e.accuracy().map(|r| r.acc.length().mm());
                assert!(acc.is_some_and(|a| a >= zone), "{what}: edge {acc:?}");
            }
            assert!(
                out.faces().all(|f| f.uses().all(|u| u.bound().is_some())),
                "{what}: a use with no bound"
            );
            assert!(largest_record(&out) >= zone, "{what}");
            let mut d = out.edit();
            let rdoc = Document::with_resolution(out.resolution());
            d.transform(&Affine::translation(Vec3::new(10.0, 10.0, 10.0)), &rdoc)
                .unwrap();
            let there = d.finish(&rdoc).unwrap().0;
            let (vt, et) = measured(&there, &what);
            assert!(
                (vt - v).abs() <= reach + err + et,
                "{what}: moved volume {vt} against {v}"
            );
        }
    }
}
