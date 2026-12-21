// Written for solidcorex.
//! Extract a display OBJ from a self-contained SCXF graph.
use scx_field::Aabb;
use scx_field_mesh::Settings;
use scx_hybrid::{Registry, Solid};
use std::io::{BufWriter, Read, Write};

fn main() -> Result<(), String> {
    let mut args = std::env::args().skip(1);
    let usage = "expected graph.scxf preview.obj xmin ymin zmin xmax ymax zmax tolerance_mm";
    let input = args.next().ok_or(usage)?;
    let output = args.next().ok_or(usage)?;
    let params = args
        .map(|s| s.parse::<f64>())
        .collect::<Result<Vec<_>, _>>()
        .map_err(|_| usage)?;
    let &[x, y, z, u, v, w, tolerance] = params.as_slice() else {
        return Err(usage.to_owned());
    };
    let mut bytes = Vec::new();
    std::fs::File::open(input)
        .and_then(|f| f.take(8 * 1024 * 1024).read_to_end(&mut bytes))
        .map_err(|e| e.to_string())?;
    let solid = Solid::reopen(&bytes).map_err(|e| format!("invalid graph {e:?}"))?;
    let registry = Registry::new();
    let plan = solid
        .bind(&registry)
        .map_err(|e| format!("binding failed {e:?}"))?;
    let mesh = scx_field_mesh::mesh_refined(
        &plan,
        Aabb {
            min: [x, y, z],
            max: [u, v, w],
        },
        Settings {
            tolerance,
            max_cells: 2_000_000,
        },
        4_000_000,
    )
    .map_err(|e| format!("extraction failed {e:?}"))?;
    eprintln!(
        "{} triangles, {} unresolved cells, closed preview {}",
        mesh.triangles.len(),
        mesh.unresolved.len(),
        mesh.is_closed_preview()
    );
    if mesh.triangles.is_empty() {
        return Err("no display triangles".into());
    }
    let write = || -> std::io::Result<()> {
        let mut file = BufWriter::new(std::fs::File::create_new(output)?);
        writeln!(
            file,
            "# SCX preview in mm, {} unresolved cells, uncertified",
            mesh.unresolved.len()
        )?;
        for [a, b, c] in mesh.vertices {
            writeln!(file, "v {a} {b} {c}")?;
        }
        for [a, b, c] in mesh.triangles {
            writeln!(file, "f {} {} {}", a + 1, b + 1, c + 1)?;
        }
        file.flush()
    };
    write().map_err(|e| e.to_string())
}
