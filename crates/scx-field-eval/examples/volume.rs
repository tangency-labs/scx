// Written for solidcorex.
//! Conditional material-volume bounds for the wing fixture.
use scx_field::{Aabb, Error, Graph};
use scx_field_eval::{Evaluator, volume_enclosure};

fn main() -> Result<(), Error> {
    let file = std::env::args_os().nth(1).ok_or(Error::Invalid)?;
    let graph = Graph::from_bytes(&std::fs::read(file).map_err(|_| Error::Missing)?)?;
    let plan = Evaluator::new(&graph, None)?;
    let domain = Aabb {
        min: [-5., -85., -11.],
        max: [112., 85., 11.],
    };
    println!("queries,unresolved,lower_mm3,upper_mm3");
    for budget in [10_000, 100_000, 1_000_000] {
        let report = volume_enclosure(&plan, domain, 0.1, budget)?;
        println!(
            "{},{},{},{}",
            report.queries, report.unresolved, report.volume.lo, report.volume.hi
        );
    }
    Ok(())
}
