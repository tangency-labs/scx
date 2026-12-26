// Written for solidcorex. Apache-2.0.
//! STEP round trips of the lab's bodies (PF8600): the shapes scx makes, written, read back and
//! compared.
//!
//! What a body must keep ([`compare`]): one body back for each solid; each a solid that faces
//! outward; a Full check with no finding and no undecided item it did not have; volume, area and
//! centroid within what the distance uncertainty the file states allows; shells, faces, edges and
//! vertices; the kind of every surface; the file's units, read with no warning, and uncertainty.
//! The same body written twice is the same text, and the body read back writes the same file
//! again. [`TRIPS`] has the bodies, each for a form no other has, and what is known to change.

#[path = "../../scx-step/tests/x/same_file.rs"]
mod same_file;

use std::collections::{BTreeMap, BTreeSet};
use std::path::PathBuf;

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeShape};
use scx_check::{Scope, check};
use scx_lab::points::{PointFile, scx_run};
use scx_lab::run::{Mode, surface_kind};
use scx_mass::{Mass, MassSpec, RelAccuracy, mass};
use scx_num::budget::Stop;
use scx_num::vector3d::{Point3, Vec3};
use scx_step::write::{Body, WriteOptions, write_bodies};
use scx_step::{Built, Import, Note, ReadOptions, SolidOrSheet, Uncertainty, import};
use scx_surface::Surface;

/// Runs `f` with a context in the default document under `mode`.
fn run<R>(mode: Mode, f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let (doc, stop) = (Document::default(), Stop::new());
    let settings = Settings::new().with_proofs(mode.proofs());
    let mut scratch = Scratch::default();
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// The text of the file of `bodies`, each with its name, the uncertainty it states, and why
/// it has no volume, area and centroid.
fn text(bodies: &[(&str, &Brep)], mode: Mode) -> Result<(String, f64, Vec<String>), String> {
    let bodies: Vec<Body<'_>> = bodies.iter().map(|(n, b)| Body::new(n, b)).collect();
    let w = run(mode, |cx| {
        write_bodies("part", &bodies, &WriteOptions::default(), cx)
    })
    .map_err(|e| format!("not written: {}", e.name()))?;
    let u = w.uncertainty;
    let left_out = w
        .omitted
        .iter()
        .map(|(_, why)| format!("no figures: {}", variant(why)))
        .collect();
    Ok((w.into_parts().0.text, u, left_out))
}

fn read(text: &str, mode: Mode) -> Result<Import, String> {
    let ex = scx_p21::parse(text)
        .map_err(|e| format!("not parsed: {e:?}"))?
        .exchange;
    run(mode, |cx| import(&ex, &ReadOptions::default(), cx))
        .map_err(|e| format!("not read: {}", e.name()))
}

fn measure(b: &Brep, mode: Mode) -> Result<Mass, String> {
    let spec =
        MassSpec::new(RelAccuracy::new(1e-8).unwrap()).with_about(Point3::new(0.0, 0.0, 0.0));
    run(mode, |cx| {
        mass(b, &spec, cx.scratch, &mut cx.budget(), cx.stop)
    })
    .map_err(|e| format!("not measured: {}", e.name()))
}

/// The first word of a value's debug text: its variant.
fn variant(x: &impl std::fmt::Debug) -> String {
    let s = format!("{x:?}");
    let end = s.find(|c: char| !c.is_alphanumeric()).unwrap_or(s.len());
    s[..end].to_owned()
}

/// The Full check's findings and undecided items by kind.
fn findings(b: &Brep, mode: Mode, into: &mut BTreeMap<String, usize>) {
    match run(mode, |cx| check(b, cx, Scope::Full)) {
        Ok(f) => {
            for x in &f.list {
                *into.entry(format!("finding {}", variant(x))).or_default() += 1;
            }
            for x in &f.undecided {
                *into.entry(format!("undecided {}", variant(x))).or_default() += 1;
            }
        }
        Err(e) => *into.entry(format!("check {}", e.name())).or_default() += 1,
    }
}

/// The surface a file states for `s`: a revolution or an extrusion has no entity of its own and
/// is written as its net, or as the torus it is a part of.
fn stated_kind(s: &Surface) -> &'static str {
    match s {
        Surface::Procedural(_) => "nurbs",
        _ => surface_kind(s),
    }
}

/// No more than the length of `b`'s edges, each counted for each of its uses: the chords of
/// eight steps along it.
fn rims(b: &Brep) -> f64 {
    b.edges()
        .map(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                let at = |k: u32| {
                    let t = f64::from(k) / 8.0;
                    curve.point(interval.min() * (1.0 - t) + interval.max() * t)
                };
                let chords: f64 = (0..8).map(|k| (at(k + 1) - at(k)).length()).sum();
                e.fins().len() as f64 * chords
            }
            EdgeShape::Collapsed => 0.0,
        })
        .sum()
}

/// `[shells, faces, edges, vertices]`; the shells of the solids, or of an open body all.
fn counts(b: &Brep) -> [usize; 4] {
    let open = !b.regions().any(scx_brep::Region::is_solid);
    [
        b.regions()
            .filter(|r| open || r.is_solid())
            .map(|r| r.shells().count())
            .sum(),
        b.faces().len(),
        b.edges().len(),
        b.vertices().len(),
    ]
}

/// Whether the record `d` is of the volume, area and centroid a file states.
fn of_the_figures(d: &str) -> bool {
    let name = d[1..].split('(').next().unwrap_or_default();
    matches!(
        name,
        "AREA_UNIT"
            | "DERIVED_UNIT"
            | "DERIVED_UNIT_ELEMENT"
            | "MEASURE_REPRESENTATION_ITEM"
            | "PROPERTY_DEFINITION"
            | "PROPERTY_DEFINITION_REPRESENTATION"
            | "REPRESENTATION"
    ) || d.contains("\"centre point\"")
}

/// What `body` written under `mode` and read back does not keep; empty where nothing is lost.
fn compare(body: &Brep, mode: Mode) -> Vec<String> {
    match differences(body, mode) {
        Ok(d) | Err(d) => d,
    }
}

fn differences(body: &Brep, mode: Mode) -> Result<Vec<String>, Vec<String>> {
    let one = |e: String| vec![e];
    let mut out = Vec::new();
    let (first, uncertainty, left_out) = text(&[("Body", body)], mode).map_err(one)?;
    out.extend(left_out.iter().cloned());
    if text(&[("Body", body)], mode).map_err(one)?.0 != first {
        out.push("the second write is another text".to_owned());
    }
    if !first.contains("SI_UNIT(.MILLI.,.METRE.)") {
        out.push("not in millimetres".to_owned());
    }
    let imp = read(&first, mode).map_err(one)?;
    for u in &imp.unbuilt {
        out.push(format!("not built: {}", u.why.name()));
    }
    // A unit the reader had to take on trust is here too.
    let report = &imp.read.report;
    out.extend(report.warnings.iter().map(|w| format!("warning: {w}")));
    if !report.assumed.is_empty() {
        out.push("units assumed".to_owned());
    }
    for b in &imp.read.bodies {
        if b.context.uncertainty != Uncertainty::Stated(uncertainty) {
            out.push(format!("uncertainty {:?}", b.context.uncertainty));
        }
    }
    let solids = body.regions().filter(|r| r.is_solid()).count();
    // An open body is one sheet model.
    let (bodies, kind) = match solids {
        0 => (1, SolidOrSheet::Sheet),
        n => (n, SolidOrSheet::Solid),
    };
    if imp.built.len() != bodies {
        out.push(format!("bodies {bodies} -> {}", imp.built.len()));
    }
    let mut notes = BTreeSet::new();
    for b in &imp.built {
        if b.kind != kind {
            out.push(format!("a {kind:?} came back as a {:?}", b.kind));
        }
        notes.extend(b.notes.iter().map(|n| match n {
            Note::Fitted { proved: false, .. } => "Fitted, not proved".to_owned(),
            n => variant(n),
        }));
        for r in &b.raised {
            notes.insert(format!("Raise {}", variant(&r.gap)));
        }
        if !b.recognized.is_empty() {
            notes.insert("Recognition".to_owned());
        }
    }
    out.extend(notes.iter().map(|n| format!("note {n}")));
    // The rest is of the bodies that did come back.
    if imp.built.len() != bodies {
        return Err(out);
    }
    shape(body, &imp.built, uncertainty, mode, &mut out);

    let again: Vec<(&str, &Brep)> = imp
        .built
        .iter()
        .map(|b| (b.name.as_str(), &b.body))
        .collect();
    let (second, ..) = text(&again, mode).map_err(one)?;
    let ex = |t: &str| scx_p21::parse(t).map(|p| p.exchange);
    if let (Ok(a), Ok(b)) = (ex(&first), ex(&second)) {
        let changed = same_file::differences(&a, &b)
            .into_iter()
            .any(|d| left_out.is_empty() || !of_the_figures(&d));
        if changed {
            out.push("written again, other records".to_owned());
        }
    }
    // What the reader draws or recognises it does once.
    let twice = read(&second, mode).map_err(one)?;
    let again: Vec<(&str, &Brep)> = twice
        .built
        .iter()
        .map(|b| (b.name.as_str(), &b.body))
        .collect();
    let (third, ..) = text(&again, mode).map_err(one)?;
    if let (Ok(a), Ok(b)) = (ex(&second), ex(&third)) {
        for d in same_file::differences(&a, &b).into_iter().take(12) {
            out.push(format!(
                "written a third time: {}",
                d.chars().take(160).collect::<String>()
            ));
        }
    }
    Ok(out)
}

/// What the solids read back, taken together, do not keep of `body`.
fn shape(body: &Brep, built: &[Built], uncertainty: f64, mode: Mode, out: &mut Vec<String>) {
    let (mut had, mut has) = (BTreeMap::new(), BTreeMap::new());
    findings(body, mode, &mut had);
    for b in built {
        findings(&b.body, mode, &mut has);
    }
    for (kind, n) in &has {
        let was = had.get(kind).copied().unwrap_or(0);
        if *n > was {
            out.push(format!("{kind} {was} -> {n}"));
        }
    }

    let was = counts(body);
    let mut now = [0; 4];
    let (mut kinds_were, mut kinds_are) = (BTreeMap::new(), BTreeMap::new());
    for f in body.faces() {
        *kinds_were.entry(stated_kind(f.surface())).or_insert(0) += 1;
    }
    for b in built {
        for (n, m) in now.iter_mut().zip(counts(&b.body)) {
            *n += m;
        }
        for f in b.body.faces() {
            *kinds_are.entry(stated_kind(f.surface())).or_insert(0) += 1;
        }
    }
    for (k, what) in ["shells", "faces", "edges", "vertices"].iter().enumerate() {
        if was[k] != now[k] {
            out.push(format!("{what} {} -> {}", was[k], now[k]));
        }
    }
    if kinds_were != kinds_are {
        out.push(format!("surfaces {kinds_were:?} -> {kinds_are:?}"));
    }

    let m0 = match measure(body, mode) {
        Ok(m) => m,
        Err(e) => return out.push(format!("the body itself: {e}")),
    };
    let (mut volume, mut area, mut first) = (0.0, 0.0, Vec3::new(0.0, 0.0, 0.0));
    let (mut ev, mut ea) = (m0.error.volume, m0.error.area);
    let mut ef = m0.error.first.length();
    for b in built {
        match measure(&b.body, mode) {
            Ok(m) if m.volume > 0.0 || m0.volume == 0.0 => {
                volume += m.volume;
                area += m.area;
                first += m.first;
                ev += m.error.volume;
                ea += m.error.area;
                ef += m.error.first.length();
            }
            Ok(m) => return out.push(format!("volume {} is inside out", m.volume)),
            Err(e) => return out.push(e),
        }
    }
    // A boundary that moves by no more than the uncertainty changes the volume by that times the
    // area and the first moments by that times the area and the farthest point; trims that move
    // so change the area by that times the length of the rims.
    let u = uncertainty;
    let mut near = |what: &str, a: f64, b: f64, tol: f64| {
        // A figure that is no number is off.
        let off = (a - b).abs();
        if off.is_nan() || off > tol {
            out.push(format!("{what} {a} -> {b}, more than {tol:.1e} off"));
        }
    };
    near("volume", m0.volume, volume, u * m0.area + ev);
    near("area", m0.area, area, u * rims(body) + ea);
    let moved = (m0.first - first).length();
    near("first moments", 0.0, moved, u * m0.area * m0.reach + ef);
}

fn points(case: &str) -> (String, PointFile) {
    let file = |ext: &str| {
        let path = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
            .join("cases")
            .join(format!("{case}.{ext}"));
        std::fs::read_to_string(&path).unwrap_or_else(|e| panic!("{}: {e}", path.display()))
    };
    (file("rhai"), PointFile::parse(&file("points")).unwrap())
}

/// A body and what a round trip is known to change of it.
struct Trip {
    /// `case/point`.
    of: &'static str,
    /// What [`compare`] says, in both modes.
    known: &'static [&'static str],
}

/// The file has no volume, area and centroid: the writer finds them past the accuracy asked, or the
/// area's error no bound (`Omitted::Inexact`, row PF8739).
const NO_FIGURES: &str = "no figures: Inexact";
/// Where the reader has no closed form for an edge's curve on a face, it fits one, and proves the
/// fit.
const FITTED: &str = "note Fitted";
/// The file written of the body read back differs from the first by what the reader did, which the
/// lines beside this one name; the third file is the second again.
const OTHER: &str = "written again, other records";

const TRIPS: &[Trip] = &[
    // Planes and lines alone.
    trip("six_edge_vertex/unblended", &[]),
    // The seams of a cone, a cylinder and a sphere.
    trip("acid_6_needle_ball/ball", &[]),
    // The same ball beside a thin ring: two bodies in one file.
    trip("acid_6_needle_ball/final", &[]),
    // A torus with its seam; two shells.
    trip("acid_1_half_torus/bare", &[]),
    // A cone's apex; ellipses.
    trip("variable_fillets/ratio_step_closed", &[]),
    // A sphere's pole.
    trip("acid_10_grazing_union/final", &[]),
    // Three loops on a face.
    trip("acid_3_padded_block/pads_shell_rounds", &[]),
    // A hyperbola.
    trip("hole_tangent_wall/corner_chamfer_2", &[]),
    // Rational nets. Straight rational edges come back as lines.
    trip("rim_dip_block/far_union", &[FITTED, OTHER]),
    // Splines; a swept face, written as its net.
    trip("spline_plate/plate_arch", &[FITTED]),
    // A spindle's face, to its poles.
    trip("spindles/one_turned_45", &[NO_FIGURES, FITTED, OTHER]),
    // A cut across a seam.
    trip("post_cross_cut_seam/cut_only", &[]),
    // Planes stored as nets are read as the planes they are.
    trip(
        "six_edge_vertex/unblended_nurbs",
        &[
            "note Recognition",
            "note Recognized",
            "surfaces {\"nurbs\": 12} -> {\"plane\": 12}",
            OTHER,
        ],
    ),
    // Nets that stay nets.
    trip("concave_square_loft/loft_unsplit", &[FITTED, OTHER]),
    // An open sheet.
    trip("trim_touch/flat_cross", &[]),
    // A sphere with two rims: the reader joins them by a seam of its own, which splits an edge
    // of one of them. The sphere is the same.
    trip(
        "wedge_dimple_notch/wedge_only",
        &["edges 26 -> 27", "vertices 17 -> 18", OTHER],
    ),
    // Two solids that touch at a point, a `VERTEX_LOOP` on the flat face. Each is a body of its
    // own when read, with a vertex of its own there.
    trip("acid_4_bored_cube/pair", &["vertices 6 -> 7", OTHER]),
];

const fn trip(of: &'static str, known: &'static [&'static str]) -> Trip {
    Trip { of, known }
}

/// Every body of [`TRIPS`], built, written and read under `mode`, keeps all but what is known.
fn all(mode: Mode) {
    let mut off = Vec::new();
    for t in TRIPS {
        let (case, name) = t.of.split_once('/').unwrap();
        let (source, file) = points(case);
        let mut p = file.points.into_iter().find(|p| p.name == name).unwrap();
        p.mode = mode;
        let body = match scx_run(&source, &p) {
            Ok((_, Some(b))) => b,
            other => {
                off.push(format!("{}: no body: {:?}", t.of, other.err()));
                continue;
            }
        };
        let got = compare(&body, mode);
        if got != t.known {
            off.push(format!("{}: {got:#?}", t.of));
        }
    }
    assert!(off.is_empty(), "{}", off.join("\n"));
}

#[test]
fn the_lab_s_bodies_come_back_from_their_files_in_sample() {
    all(Mode::Sample);
}

#[test]
fn the_lab_s_bodies_come_back_from_their_files_in_prove() {
    all(Mode::Prove);
}
