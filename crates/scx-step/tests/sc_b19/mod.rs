// Written for solidcorex. Apache-2.0.
//! The reading harness shared by SolidCraft's STEP-import tests (PF3018 batch B19): a file read
//! and built with scx's importer, then held to closed forms (volume, area, counts) and the
//! full check.

pub mod fixtures;

mod figures;
mod files;
mod patches;
mod reads;
mod rounds;
mod sheets;
mod spline;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_check::{Class, Scope};
use scx_mass::{RelAccuracy, area, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::units::Length;
use scx_p21::units::Units;
use scx_step::{Built, Import, ReadOptions, SolidOrSheet, import};
pub use scx_tess::DISPLAY_ANGLE;
use scx_tess::{Mesh, TessSpec, tessellate};

pub use fixtures::*;

pub fn run<R>(f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let (doc, settings, stop) = (Document::default(), Settings::new(), Stop::new());
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

pub fn rel(a: f64, b: f64) -> f64 {
    (a - b).abs() / b.abs().max(1e-9)
}

/// `text` read and built with the options, millimetres assumed where the file names no units.
pub fn import_with(text: &str, opts: &ReadOptions) -> Import {
    let ex = match scx_p21::parse(text) {
        Ok(p) => p.exchange,
        Err(e) => panic!("{}", e.one_line()),
    };
    let opts = (*opts).assuming_units(Units::default());
    run(|cx| import(&ex, &opts, cx)).unwrap()
}

/// `text` read and built with the default options.
pub fn read_text(text: &str) -> Import {
    import_with(text, &ReadOptions::default())
}

/// A full check finds nothing in the body.
#[track_caller]
pub fn full_clean(what: &str, b: &Brep) -> Class {
    let r = run(|cx| scx_check::check(b, cx, Scope::Full)).unwrap();
    assert!(r.is_clean(), "{what}: {:?} {:?}", r.list, r.undecided);
    r.class
}

/// A full check finds nothing and the body is a solid.
#[track_caller]
pub fn sound_solid(what: &str, b: &Brep) {
    assert_eq!(full_clean(what, b), Class::Solid, "{what}");
}

pub fn vol(b: &Brep) -> f64 {
    volume(
        b,
        RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::default(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

pub fn surface_area(b: &Brep) -> f64 {
    area(
        b,
        RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::default(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// The one body of `imp`, built (nothing unbuilt), as the given kind.
#[track_caller]
pub fn the_body<'a>(imp: &'a Import, kind: SolidOrSheet, what: &str) -> &'a Built {
    assert!(imp.unbuilt.is_empty(), "{what}: {:?}", imp.unbuilt);
    assert_eq!(imp.built.len(), 1, "{what}");
    let b = &imp.built[0];
    assert_eq!(b.kind, kind, "{what}");
    b
}

/// A full check finds no defect in the body, which is a solid. What it leaves undecided is
/// returned (a full check that is clean has none).
#[track_caller]
pub fn no_defect_solid(what: &str, b: &Brep) -> usize {
    let r = run(|cx| scx_check::check(b, cx, Scope::Full)).unwrap();
    assert!(r.list.is_empty(), "{what}: {:?}", r.list);
    assert_eq!(r.class, Class::Solid, "{what}");
    r.undecided.len()
}

/// SolidCraft's `assert_closed_solid`: `text` imports as one closed solid with `faces` faces and
/// `volume`, nothing found by the import's own check.
#[track_caller]
pub fn assert_closed_solid(text: &str, faces: usize, volume: f64) -> Import {
    let imp = read_text(text);
    let b = the_body(&imp, SolidOrSheet::Solid, "closed solid");
    assert_eq!(b.body.faces().count(), faces);
    assert!(
        rel(vol(&b.body), volume) < 1e-4,
        "volume {} vs {volume}",
        vol(&b.body)
    );
    assert!(b.findings.list.is_empty(), "{:?}", b.findings.list);
    imp
}

/// `b` meshed at `chord` mm, with `angle` radians between normals where given.
pub fn mesh_of(b: &Brep, chord: f64, angle: Option<f64>) -> Mesh {
    let mut spec = TessSpec::new(Length::from_mm(chord), Document::default().resolution()).unwrap();
    if let Some(a) = angle {
        spec = spec.with_angle(a).unwrap();
    }
    tessellate(b, &spec, &mut Budget::unlimited(), &Stop::new()).unwrap()
}

/// The area of a mesh's triangles.
pub fn mesh_area(m: &Mesh) -> f64 {
    m.triangles
        .iter()
        .map(|t| {
            let [a, b, c] = t.map(|i| m.positions[i as usize]);
            0.5 * (b - a).cross(c - a).length()
        })
        .sum()
}

/// The diagonal of a mesh's box.
pub fn mesh_diagonal(m: &Mesh) -> f64 {
    let mut lo = [f64::INFINITY; 3];
    let mut hi = [f64::NEG_INFINITY; 3];
    for p in &m.positions {
        for (k, c) in [p.x, p.y, p.z].into_iter().enumerate() {
            lo[k] = lo[k].min(c);
            hi[k] = hi[k].max(c);
        }
    }
    (0..3)
        .map(|k| scx_num::fmath::powi(hi[k] - lo[k], 2))
        .sum::<f64>()
        .sqrt()
}
