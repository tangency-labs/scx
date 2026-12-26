// Written for solidcorex. Apache-2.0.
use scx_num::budget::{Budget, Stop};
use std::{
    fs::{self, File},
    io::{BufWriter, Write},
    path::PathBuf,
};
fn main() -> Result<(), String> {
    let dir = std::env::args_os()
        .nth(1)
        .map(PathBuf::from)
        .ok_or("usage: field-opt OUTPUT_DIRECTORY")?;
    let model = field_opt::idler().map_err(|e| format!("{e:?}"))?;
    let states = model
        .solve(100, &mut Budget::new(50_000_000_000), &Stop::new())
        .map_err(|e| format!("{e:?}"))?;
    let last = states.last().ok_or("no states")?;
    let graph = last.graph().map_err(|e| format!("{e:?}"))?;
    let bytes = graph.to_bytes().map_err(|e| format!("{e:?}"))?;
    println!(
        "{} states, {} nodes, {:.10} N mm",
        states.len(),
        graph.nodes.len(),
        last.compliance
    );
    let save = || -> std::io::Result<()> {
        fs::create_dir_all(&dir)?;
        let mut history = BufWriter::new(File::create(dir.join("history.csv"))?);
        let mut raw = BufWriter::new(File::create(dir.join("density.f64le"))?);
        writeln!(
            history,
            "iteration,penalty,mean_density,weighted_compliance_Nmm,max_change"
        )?;
        for (i, s) in states.iter().enumerate() {
            writeln!(
                history,
                "{i},{},{},{},{}",
                s.penalty, s.mean, s.compliance, s.next_change
            )?;
            for v in &s.density {
                raw.write_all(&v.to_le_bytes())?;
            }
        }
        history.flush()?;
        raw.flush()?;
        fs::write(dir.join("density.scfg"), bytes)
    };
    save().map_err(|e| e.to_string())
}
