// Written for solidcorex. Apache-2.0.
//! The mesh family's outcome difftest (research 78 ME10): every constructor recipe of T12
//! that builds (`recipe::all`, no Boolean step) is made in scx, tessellated at a chord of 1%
//! of `cbrt(V)`, welded and reconstructed (`scx_mesh::reconstruct`), and judged against
//! truth: the reconstructed body's volume is the recipe's closed form within
//! `2 A (deviation + chord)` (A the closed-form boundary area, the deviation scx's own
//! certificate).
//!
//! scx also writes the mesh as ASCII STL and reads it back (the soup bit-equal), and runs
//! the reconstruction twice (the form, the faces' triangles, the proof's bounds and the
//! volume equal by bits). Every check scx runs must pass. The pin's `reconstruct_mesh` on the
//! same mesh, judged against the same truth and printed (never failed), ran beside it until
//! QK14: its count is not a check of scx.

use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_mesh::{Fit, Proof, Weld, reconstruct, stl, weld};
use scx_num::budget::{Budget, Stop};
use scx_num::vector3d::Point3;
use scx_testkit::recipe::{self, Outcome, Recipe, Shape};

use crate::t_slice::{RES, mm, scx_build, scx_frame};

/// The mesh's chord as a fraction of the body's size, `cbrt(V)`.
const CHORD: f64 = 0.01;

struct Mesh {
    soup: Vec<[Point3; 3]>,
    chord: f64,
}

fn volume_of(b: &scx_brep::Brep) -> Result<f64, String> {
    scx_mass::volume(
        b,
        scx_mass::RelAccuracy::new(1e-10).map_err(|e| format!("{e:?}"))?,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .map(|v| v.value)
    .map_err(|e| format!("{e:?}"))
}

fn bits(soup: &[[Point3; 3]]) -> Vec<[u64; 9]> {
    soup.iter()
        .map(|[a, b, c]| [a.x, a.y, a.z, b.x, b.y, b.z, c.x, c.y, c.z].map(f64::to_bits))
        .collect()
}

fn make_mesh(r: &Recipe) -> Result<(Mesh, scx_brep::Brep), String> {
    let t = r.truth.ok_or("no truth")?;
    let frame = scx_frame(&r.base.frame).ok_or("frame")?;
    let (body, _) = scx_build(&frame, &r.base).map_err(|e| format!("make: {e:?}"))?;
    let chord = (CHORD * scx_num::fmath::cbrt(t.volume)).max(10.0 * RES);
    let spec = scx_tess::TessSpec::new(mm(chord), body.resolution())
        .map_err(|e| format!("spec: {e:?}"))?;
    let m = scx_tess::tessellate(&body, &spec, &mut Budget::unlimited(), &Stop::new())
        .map_err(|e| format!("tessellate: {e:?}"))?;
    let soup = m
        .triangles
        .iter()
        .map(|c| c.map(|i| m.positions[i as usize]))
        .collect();
    Ok((Mesh { soup, chord }, body))
}

/// One reconstruction as a string of what it states, bit for bit.
fn run_scx(
    mesh: &scx_mesh::TriMesh,
    fit: f64,
    res: scx_num::units::Resolution,
) -> Result<(String, f64, f64), String> {
    let doc = scx_brep::Document::with_resolution(res);
    let (settings, stop) = (Settings::new(), Stop::new());
    let mut scratch = Scratch::new();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let r = reconstruct(mesh, Fit { deviation: mm(fit) }, &mut cx)
        .map_err(|e| format!("reconstruct: {e:?}"))?;
    let dev = match r.proof {
        Proof::Proven { deviation, .. } => deviation.mm(),
        ref other => return Err(format!("not proven: {other:?}")),
    };
    let v = volume_of(&r.body)?;
    let faces: Vec<Vec<usize>> = r
        .faces
        .iter()
        .map(|s| s.triangles.iter().map(|t| t.index()).collect())
        .collect();
    Ok((
        format!(
            "{:?} {faces:?} {:x} {:x}",
            r.form,
            dev.to_bits(),
            v.to_bits()
        ),
        v,
        dev,
    ))
}

fn scx_case(r: &Recipe) -> Result<String, String> {
    let t = r.truth.ok_or("no truth")?;
    let (m, _) = make_mesh(r)?;
    let res = scx_num::units::Resolution::DEFAULT;
    let doc = scx_brep::Document::with_resolution(res);
    let mesh = match weld(&m.soup, Weld::Exact, &doc) {
        Ok(mesh) => mesh,
        // A horn torus (major radius no more than the minor) touches itself at one point:
        // the mesh is not a manifold there, and the typed refusal is the right answer.
        Err(scx_mesh::MeshError::Refused(scx_mesh::MeshRefusal::NonManifoldVertex { .. })) if matches!(r.base.shape, Shape::Torus { major, minor } if major <= minor) =>
        {
            return Ok("refused: the horn's pinched vertex, typed".into());
        }
        Err(e) => return Err(format!("weld: {e:?}")),
    };
    let fit = (1.5 * m.chord).max(res.zone().mm().max(1e-3));
    let (a, v, dev) = run_scx(&mesh, fit, res)?;
    let area = t.area.ok_or("no area")?;
    let bound = 2.0 * area * (dev + m.chord) + t.slack + 1e-9 * t.volume;
    if (v - t.volume).abs() > bound {
        return Err(format!(
            "volume {v} against closed form {} (bound {bound}, deviation {dev})",
            t.volume
        ));
    }
    // Run twice, and through an ASCII file.
    let (b, _, _) = run_scx(&mesh, fit, res)?;
    if a != b {
        return Err("two runs differ".into());
    }
    let text = stl::write(&m.soup, stl::Format::Ascii).map_err(|e| format!("{e:?}"))?;
    let back = stl::read(&text).map_err(|e| format!("{e:?}"))?.facets;
    if bits(&back) != bits(&m.soup) {
        return Err("the ASCII file is not the soup".into());
    }
    let again = weld(&back, Weld::Exact, &doc).map_err(|e| format!("weld: {e:?}"))?;
    let (c, _, _) = run_scx(&again, fit, res)?;
    if a != c {
        return Err("the file's reconstruction differs from the mesh's".into());
    }
    Ok(format!("v {v:.6} truth {:.6} dev {dev:.3e}", t.volume))
}

fn judged(r: &Recipe) -> bool {
    r.is_constructor()
        && matches!(r.outcome, Outcome::Built(_))
        && r.truth.is_some_and(|t| t.area.is_some())
}

#[test]
fn t_mesh() {
    let recipes: Vec<Recipe> = recipe::all(RES).into_iter().filter(judged).collect();
    let outs: Vec<Result<String, String>> = std::thread::scope(|s| {
        let hs: Vec<_> = recipes.iter().map(|r| s.spawn(|| scx_case(r))).collect();
        hs.into_iter().map(|h| h.join().unwrap()).collect()
    });
    let mut failures = Vec::new();
    for (r, scx) in recipes.iter().zip(&outs) {
        match scx {
            Ok(s) => println!("  scx {}: {s}", r.name),
            Err(e) => failures.push(format!("{}: {e}", r.name)),
        }
    }
    println!(
        "difftest t_mesh: {} constructor recipes; scx {} pass",
        recipes.len(),
        recipes.len() - failures.len()
    );
    assert!(
        failures.is_empty(),
        "{} failures:\n{}",
        failures.len(),
        failures.join("\n")
    );
}
