// Written for solidcorex. Apache-2.0.
//! AC1 (research 74): the CAD acid tests runner. The tests are those of
//! <https://github.com/theironchef/cad-acid-tests> (Apache-2.0 per the owner's ruling of 11-30);
//! the recipes and checks are in `benches/common/acid_cases.rs`. Each test is built stage by
//! stage with scx and scored as the site scores it: the stages passed before the first failure.
//!
//! ```text
//! cargo run --release --manifest-path crates/scx-bench/Cargo.toml --example acid -- [test ...]
//! cargo run --release --manifest-path crates/scx-bench/Cargo.toml --example acid -- --pin-input DIR
//! cargo run --release --manifest-path crates/scx-bench/Cargo.toml --example acid -- --pin-score DIR
//! ```
//!
//! `--pin-input` writes, for each test, `DIR/<test>.json`: the input the repository's own
//! solidcore harness (`solidcore/` there) reads. Run that harness, built against the pin, on
//! each file into `DIR/<test>.jsonl`; `--pin-score` then grades those lines with the same
//! checks, which gives the pin's column.

// A command-line tool over fixed inputs: printing is its output.
#![allow(
    clippy::print_stdout,
    clippy::print_stderr,
    clippy::disallowed_types,
    clippy::disallowed_methods,
    clippy::indexing_slicing,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::missing_docs_in_private_items,
    clippy::cast_possible_truncation,
    clippy::cast_sign_loss,
    clippy::cast_precision_loss,
    clippy::float_cmp,
    missing_docs
)]

#[path = "../benches/common/acid_cases.rs"]
mod acid_cases;

use acid_cases::{StageOut, Test, pin_input, run_test, score_pin, tests};

fn line(t: &Test, outs: &[StageOut]) -> String {
    let total = t.stages.len();
    let passed = outs.iter().take_while(|s| s.bad.is_empty()).count();
    let secs: f64 = outs.iter().map(|s| s.secs).sum();
    let why = outs.iter().find(|s| !s.bad.is_empty()).map_or_else(
        || "-".to_string(),
        |s| format!("s{}: {}", s.stage, s.bad.join("; ")),
    );
    format!(
        "{:<8} {:<18} {passed}/{total}  {secs:>8.2}s  {why}",
        t.id, t.name
    )
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let all = tests();
    if let Some(i) = args.iter().position(|a| a == "--pin-input") {
        let dir = std::path::PathBuf::from(&args[i + 1]);
        std::fs::create_dir_all(&dir).unwrap();
        for t in &all {
            std::fs::write(dir.join(format!("{}.json", t.id)), pin_input(t)).unwrap();
        }
        return;
    }
    if let Some(i) = args.iter().position(|a| a == "--pin-score") {
        let dir = std::path::PathBuf::from(&args[i + 1]);
        let (mut sum, mut tot) = (0, 0);
        for t in &all {
            let lines =
                std::fs::read_to_string(dir.join(format!("{}.jsonl", t.id))).unwrap_or_default();
            let outs = score_pin(t, &lines);
            sum += outs.iter().take_while(|s| s.bad.is_empty()).count();
            tot += t.stages.len();
            println!("{}", line(t, &outs));
        }
        println!("pin total {sum}/{tot}");
        return;
    }
    let (mut sum, mut tot) = (0, 0);
    for t in all
        .iter()
        .filter(|t| args.is_empty() || args.contains(&t.id.to_string()))
    {
        let outs = run_test(t);
        for s in &outs {
            eprintln!(
                "  {} s{} {:.2}s vol {:?} {}",
                t.id,
                s.stage,
                s.secs,
                s.volume,
                if s.bad.is_empty() {
                    "ok".to_string()
                } else {
                    s.bad.join("; ")
                }
            );
        }
        sum += outs.iter().take_while(|s| s.bad.is_empty()).count();
        tot += t.stages.len();
        println!("{}", line(t, &outs));
    }
    println!("scx total {sum}/{tot}");
}

#[cfg(test)]
mod tests_run {
    use super::acid_cases::tests;

    /// The suite has the site's shape: 11 tests, 72 stages.
    #[test]
    fn suite_shape() {
        let t = tests();
        assert_eq!(t.len(), 11);
        assert_eq!(t.iter().map(|t| t.stages.len()).sum::<usize>(), 72);
    }
}
