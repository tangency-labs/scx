// Written for solidcorex. Apache-2.0.
//! The NIST PMI files, for the tests of callouts and views: all of them, or none where there is
//! no corpus.

use std::io::ErrorKind;
use std::path::{Path, PathBuf};

use scx_p21::Exchange;

/// The files with PMI, in the order they are read in.
const NAMES: [&str; 22] = [
    "ctc_01_asme1_ap203",
    "ctc_02_asme1_ap203",
    "ctc_03_asme1_ap203",
    "ctc_04_asme1_ap203",
    "ctc_05_asme1_ap203",
    "ctc_01_asme1_ap242-e1",
    "ctc_02_asme1_ap242-e2",
    "ctc_03_asme1_ap242-e2",
    "ctc_04_asme1_ap242-e1",
    "ctc_05_asme1_ap242-e1",
    "ftc_06_asme1_ap242-e2",
    "ftc_07_asme1_ap242-e2",
    "ftc_08_asme1_ap242-e1-tg",
    "ftc_08_asme1_ap242-e2",
    "ftc_09_asme1_ap242-e1",
    "ftc_10_asme1_ap242-e2",
    "ftc_11_asme1_ap242-e2",
    "stc_06_asme1_ap242-e3",
    "stc_07_asme1_ap242-e3",
    "stc_08_asme1_ap242-e3",
    "stc_09_asme1_ap242-e3",
    "stc_10_asme1_ap242-e2",
];

/// The files of the corpus with PMI, by name: every one of [`NAMES`], or none where
/// `SCX_CORPUS_CACHE` is not set or has none of them.
pub(super) fn files() -> Vec<(String, Exchange)> {
    let Some(dir) = std::env::var_os("SCX_CORPUS_CACHE").map(PathBuf::from) else {
        eprintln!("SCX_CORPUS_CACHE not set: the NIST PMI files are not read");
        return Vec::new();
    };
    let paths = listed(&dir.join("nist-pmi/NIST-PMI-STEP-Files"));
    paths
        .into_iter()
        .map(|(name, p)| {
            let bytes = std::fs::read(&p).unwrap();
            let ex = scx_p21::parse(&String::from_utf8_lossy(&bytes))
                .unwrap()
                .exchange;
            (name, ex)
        })
        .collect()
}

/// The files with PMI under `dir` by name: all, or none.
fn listed(dir: &Path) -> Vec<(String, PathBuf)> {
    let mut found = steps(&dir.join("AP203 with PMI"));
    found.extend(steps(dir));
    let names: Vec<&str> = found.iter().map(|f| f.0.as_str()).collect();
    assert!(
        names.is_empty() || names == NAMES,
        "{} has some of the NIST PMI files and not all: {names:?}",
        dir.display()
    );
    found
}

/// The STEP files in `dir`, by name; none where it is not there.
fn steps(dir: &Path) -> Vec<(String, PathBuf)> {
    let list = match std::fs::read_dir(dir) {
        Ok(list) => list,
        Err(e) if e.kind() == ErrorKind::NotFound => {
            eprintln!("{} is not there: not read", dir.display());
            return Vec::new();
        }
        Err(e) => panic!("{}: {e}", dir.display()),
    };
    let mut found: Vec<_> = list
        .map(|e| {
            e.unwrap_or_else(|e| panic!("{}: {e}", dir.display()))
                .path()
        })
        .filter(|p| p.extension().is_some_and(|x| x == "stp"))
        .map(|p| {
            let name = p.file_stem().unwrap().to_string_lossy();
            (name.trim_start_matches("nist_").to_owned(), p)
        })
        .collect();
    found.sort();
    found
}

/// No corpus is no file; anything else that is not the whole corpus fails.
#[test]
fn a_corpus_is_there_whole_or_not_at_all() {
    let dir = std::env::temp_dir().join(format!(
        "scx-step-files-{}-{}",
        std::process::id(),
        module_path!().replace(':', "-")
    ));
    assert!(listed(&dir).is_empty());
    let fails = |dir: &Path| std::panic::catch_unwind(|| listed(dir)).is_err();
    std::fs::create_dir_all(&dir).unwrap();
    let part = dir.join("nist_ctc_01_asme1_ap242-e1.stp");
    std::fs::write(&part, "").unwrap();
    let some = fails(&dir);
    // A file where a directory should be.
    let no_directory = fails(&part);
    std::fs::remove_dir_all(&dir).unwrap();
    assert!(some && no_directory);
}
