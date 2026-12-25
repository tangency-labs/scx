// Written for solidcorex. Apache-2.0.
//! Export a field-defined saddle only after reopening it as one native sheet.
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

fn main() -> Result<(), String> {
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
    let made = scx_make::nurbs_sheet(result.surface().clone(), None, &mut cx)
        .map_err(|e| format!("{e:?}"))?;
    let name = "Implicit saddle";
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
        return Err("Expected a single sheet".into());
    };
    if !imported.unbuilt.is_empty()
        || !part.findings.is_clean()
        || part.body.faces().len() != 1
        || part.body.edges().len() != 4
    {
        return Err(format!(
            "Unexpected STEP topology or findings {:?}",
            part.findings
        ));
    }
    println!(
        "{} triangles, one NURBS face, four edges, {} bytes",
        sheet.mesh().triangles.len(),
        text.len()
    );
    if let Some(path) = std::env::args_os().nth(1) {
        let mut out = std::fs::File::create_new(path).map_err(|e| e.to_string())?;
        out.write_all(text.as_bytes()).map_err(|e| e.to_string())?;
    }
    Ok(())
}
