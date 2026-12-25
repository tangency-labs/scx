// Written for solidcorex. Apache-2.0.
//! Export a field-defined saddle closed to z=0, checked before and after STEP.
use scx_brep::{Document, op::PlainCx};
use scx_field::{
    Aabb, Graph,
    Node::{Mul, Sub, X, Y, Z},
};
use scx_field_eval::Evaluator;
use scx_field_mesh::sheet::height_sheet;
use scx_hybrid::quilt::quilt;
use scx_num::budget::{Budget, Stop};
use scx_step::write::{Body, WriteOptions, write_bodies};
use std::io::Write;

fn verify(body: &scx_brep::Brep, cx: &mut scx_brep::op::Cx<'_>) -> Result<(), String> {
    let counts = (
        body.faces().len(),
        body.edges().len(),
        body.vertices().len(),
        body.shells().len(),
        body.regions().len(),
    );
    if counts != (6, 12, 8, 2, 2) {
        return Err(format!("Unexpected topology {counts:?}"));
    }
    let checked = scx_check::contract(body, cx, scx_check::Contacts::Manifold)
        .map_err(|e| format!("contract {e:?}"))?;
    let volume = checked.volume();
    println!("volume {volume:?}");
    if !volume.is_finite() || volume.lo <= 0. || volume.lo > 2.250266 || volume.hi < 2.249734 {
        return Err(format!("Unexpected volume {volume:?}"));
    }
    Ok(())
}

// Exercise the return path through a revisioned native field node. On the
// analytic saddle the closest interior point to (1.5,1.5,z) here is (t,t,t²)
// where t³ + (1-z)t = 1.5. The remaining branch has vertical gap 1.
// Each wall is at least 0.5 away for these two probes.
fn check_field(
    body: scx_brep::Brep,
    work: &mut Budget,
    stop: &Stop,
) -> Result<(), scx_field::Error> {
    use scx_field::Field;
    let native = scx_hybrid::native::BrepSolid::metered_only(body)?;
    let mut registry = scx_hybrid::Registry::new();
    let source = registry.insert_brep(1, 1, native)?;
    let plan = source.bind(&registry)?;
    for (p, expected, tolerance) in [
        ([1.5, 1.5, -0.25], 0.25, 1e-8),
        ([1.5, 1.5, 0.25], -0.25, 1e-8),
        ([0.75, 1.5, 0.5], 0.25, 1e-8),
        ([1.5, 1.5, 2.45], 0.084_040_428_022, 0.000_266),
        ([1.5, 1.5, 2.05], -0.086_578_862_961, 0.000_266),
    ] {
        let d = plan.sample_with(p, work, stop)?;
        if !d.is_finite() || (d - expected).abs() > tolerance {
            return Err(scx_field::Error::Defect);
        }
        println!("Reopened field at {p:?} = {d} mm");
    }
    Ok(())
}

fn solid() -> Result<String, String> {
    let mut work = Budget::new(10_000_000);
    let stop = Stop::new();
    let doc = Document::default();
    let mut plain = PlainCx::with_budget(10_000_000);
    let mut cx = plain.cx(&doc);
    let graph = Graph {
        nodes: vec![X, Y, Z, Mul(0, 1), Sub(2, 3)],
        root: 4,
    };
    let field = Evaluator::new(&graph, None).map_err(|e| format!("{e:?}"))?;
    let domain = Aabb {
        min: [1., 1., 0.],
        max: [2., 2., 5.],
    };
    let sheet = height_sheet(&field, domain, 0.16, 16384, &mut work, &stop)
        .map_err(|e| format!("{e:?}"))?;
    let result = quilt(&sheet, 0.8, &mut work, &stop).map_err(|e| format!("{e:?}"))?;
    let bound = result
        .bilinear_error([0., 0., 0., 1.], &mut work, &stop)
        .map_err(|e| format!("{e:?}"))?;
    if bound >= 0.000266 {
        return Err(format!("Saddle error bound too large {bound}"));
    }
    let panels = result
        .panels_to(0., &mut work, &stop)
        .map_err(|e| format!("{e:?}"))?;
    let mut sheets = Vec::new();
    for s in panels {
        let made = scx_make::nurbs_sheet(s, None, &mut cx).map_err(|e| format!("sheet {e:?}"))?;
        sheets.push(made.body);
    }
    let refs = sheets.iter().collect::<Vec<_>>();
    let joined = scx_stitch::stitch(&refs, scx_stitch::Want::Solid, &mut cx)
        .map_err(|e| format!("stitch {e:?}"))?;
    if joined.report.joined.len() != 12
        || !joined.report.left.is_empty()
        || !joined.report.split.is_empty()
        || !joined.report.removed.is_empty()
    {
        return Err("Incomplete stitch".into());
    }
    let made = joined.done;
    verify(&made.body, &mut cx)?;
    let name = "Implicit saddle solid";
    let file = write_bodies(
        name,
        &[Body::new(name, &made.body)],
        &WriteOptions::default(),
        &mut cx,
    )
    .map_err(|e| format!("{e:?}"))?;
    let text = file.into_parts().0.text;
    let exchange = scx_p21::parse(&text)
        .map_err(|e| format!("{e:?}"))?
        .exchange;
    let imported = scx_step::import(&exchange, &scx_step::ReadOptions::default(), &mut cx)
        .map_err(|e| format!("{e:?}"))?;
    let [part] = imported.built.as_slice() else {
        return Err("Expected a single solid".into());
    };
    if !imported.unbuilt.is_empty() || !part.findings.is_clean() {
        return Err(format!(
            "Unexpected STEP topology or findings {:?}",
            part.findings
        ));
    }
    verify(&part.body, &mut cx)?;
    check_field(part.body.clone(), &mut work, &stop).map_err(|e| format!("field {e:?}"))?;
    println!(
        "{} source triangles, six NURBS faces, twelve edges, bound {bound} mm, {} bytes",
        sheet.mesh().triangles.len(),
        text.len()
    );
    Ok(text)
}

#[test]
fn saddle_solid_round_trip() -> Result<(), String> {
    solid().map(drop)
}

fn main() -> Result<(), String> {
    let text = solid()?;
    if let Some(path) = std::env::args_os().nth(1) {
        let mut out = std::fs::File::create_new(path).map_err(|e| e.to_string())?;
        out.write_all(text.as_bytes()).map_err(|e| e.to_string())?;
    }
    Ok(())
}
