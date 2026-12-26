// Written for SCX. Single-shell display fixture only.
#![forbid(unsafe_code)]
use scx_field::{Aabb, Graph};
use scx_field_eval::Evaluator;
use scx_field_mesh::{Settings, mesh_refined_with_budget};
use scx_num::budget::{Budget, Stop};
use std::io::{self, Read, Write};

fn main() -> Result<(), String> {
    let mut bytes = Vec::new();
    io::stdin()
        .take(8193)
        .read_to_end(&mut bytes)
        .map_err(|e| e.to_string())?;
    if bytes.len() > 8192 {
        return Err("oversized graph".into());
    }
    let graph = Graph::from_bytes(&bytes).map_err(|e| format!("graph {e:?}"))?;
    let field = Evaluator::new(&graph, None).map_err(|e| format!("field {e:?}"))?;
    let params = std::env::args()
        .skip(1)
        .map(|x| x.parse::<f64>())
        .collect::<Result<Vec<_>, _>>()
        .map_err(|_| "expected numbers")?;
    let &[x, y, z, u, v, w, tolerance] = params.as_slice() else {
        return Err("expected min, max, tolerance".into());
    };
    let mut budget = Budget::new(1_000_000_000);
    let mesh = mesh_refined_with_budget(
        &field,
        Aabb {
            min: [x, y, z],
            max: [u, v, w],
        },
        Settings {
            tolerance,
            max_cells: 2_000_000,
        },
        4_000_000,
        &mut budget,
        &Stop::new(),
    )
    .map_err(|e| format!("mesh {e:?}"))?;
    if !mesh.is_closed_preview() {
        return Err(format!(
            "open preview or {} unresolved cells",
            mesh.unresolved.len()
        ));
    }
    let shells = mesh
        .shell_orientations(100_000_000)
        .map_err(|e| format!("contact or orientation unresolved {e:?}"))?;
    if shells.len() != 1 || !shells[0].outward {
        return Err("expected one outward shell".into());
    }
    let mut out = io::BufWriter::new(io::stdout().lock());
    let emit = || -> io::Result<()> {
        writeln!(out, "# SCX mount preview in mm. Uncertified.")?;
        for [x, y, z] in mesh.vertices {
            writeln!(out, "v {x} {y} {z}")?;
        }
        for [a, b, c] in mesh.triangles {
            writeln!(out, "f {} {} {}", a + 1, b + 1, c + 1)?;
        }
        out.flush()
    };
    emit().map_err(|e| e.to_string())
}
