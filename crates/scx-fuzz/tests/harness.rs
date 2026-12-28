// Written for solidcorex. Apache-2.0.
//! The harness: its seeds are files the readers take, its changes keep to the size limit and
//! come out the same for the same seed, and it notices every way an input can go wrong.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use std::path::{Path, PathBuf};
use std::process::{Command, Output};

use scx_fuzz::mutate::{Changes, Kind, MAX_INPUT, Rng, mutate, records, tokens};
use scx_fuzz::seeds;
use scx_fuzz::target::Target;
use scx_num::budget::Stop;

/// A new directory of this test's own.
fn dir(name: &str) -> PathBuf {
    let dir = Path::new(env!("CARGO_TARGET_TMPDIR")).join(name);
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

fn scx_fuzz(args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_scx-fuzz"))
        .args(args)
        .output()
        .unwrap()
}

#[test]
fn every_seed_is_within_the_limit_and_read_with_no_finding() {
    let all = seeds::all().unwrap();
    assert_eq!(all.len(), seeds::FILES.len() + 1);
    for (i, text) in all.iter().enumerate() {
        let name = seeds::FILES.get(i).unwrap_or(&"product data");
        assert!(text.len() <= MAX_INPUT, "{name}: {} bytes", text.len());
        // A target passes over a text the parser refuses.
        let parsed = scx_p21::parse(text);
        assert!(parsed.is_ok(), "{name}: {:?}", parsed.err());
        for t in [Target::Parse, Target::Pmi] {
            let got = t.run(text, &Stop::new());
            assert!(got.is_ok(), "{name}: {got:?}");
        }
    }
}

/// The one seed with product data has some of each kind the reader gives.
#[test]
fn the_product_data_seed_is_read_back() {
    let text = seeds::product_data().unwrap();
    let read = scx_step::pmi::read(&scx_p21::parse(&text).unwrap().exchange);
    assert!(read.skipped.is_empty(), "{:?}", read.skipped);
    let [part] = read.parts.as_slice() else {
        panic!("{} parts", read.parts.len());
    };
    let pmi = &part.pmi;
    assert_eq!(
        (pmi.datums.len(), pmi.dimensions.len(), pmi.tolerances.len()),
        (2, 6, 3)
    );
    // The third datum is the one a size establishes.
    assert_eq!(pmi.dimensions[0].datum.as_deref(), Some("C"));
}

#[test]
fn the_changes_keep_to_the_limit_and_follow_from_the_seed() {
    let all = seeds::all().unwrap();
    for changes in [Changes::All, Changes::Values] {
        let run = |seed| -> Vec<String> {
            let mut rng = Rng::new(seed);
            (0..2000)
                .map(|i| mutate(&mut rng, &all[i % all.len()], &all[i % 7], changes))
                .collect()
        };
        let first = run(1);
        assert!(first.iter().all(|t| t.len() <= MAX_INPUT));
        let changed = first
            .iter()
            .enumerate()
            .filter(|(i, t)| **t != all[i % all.len()])
            .count();
        assert!(changed > 1800, "{changes:?}: {changed} of 2000 changed");
        let parsed = first.iter().filter(|t| scx_p21::parse(t).is_ok()).count();
        // Those that keep to values are read on past the parser, most of them.
        assert_eq!(
            parsed > 1000,
            changes == Changes::Values,
            "{changes:?}: {parsed}"
        );
        assert_eq!(first, run(1));
        assert_ne!(first, run(2));
        // No text at all is changed too.
        let mut rng = Rng::new(3);
        for _ in 0..200 {
            let _ = mutate(&mut rng, "", "", changes);
        }
    }
}

#[test]
fn tokens_and_records_are_found() {
    let text = b"#12=POINT('a;b',(1.E-3,-2.),.T.);x";
    let got: Vec<(Kind, &[u8])> = tokens(text)
        .into_iter()
        .map(|(k, r)| (k, &text[r]))
        .filter(|(k, _)| *k != Kind::Mark)
        .collect();
    let want: [(Kind, &[u8]); 7] = [
        (Kind::Reference, b"#12"),
        (Kind::Word, b"POINT"),
        (Kind::Text, b"'a;b'"),
        (Kind::Number, b"1.E-3"),
        (Kind::Number, b"-2."),
        (Kind::Enumeration, b".T."),
        (Kind::Word, b"x"),
    ];
    assert_eq!(got, want);
    // The `;` in the string ends one too: these are places to cut, not a reading.
    assert_eq!(records(text), [0..13, 13..33, 33..34]);
}

/// Each way to go wrong is a finding with its own name, and an input that goes well is none.
#[test]
fn a_replay_names_every_kind_of_finding() {
    let dir = dir("replay");
    let file = dir.join("input.step");
    let replay = |text: &str| {
        std::fs::write(&file, text).unwrap();
        let out = scx_fuzz(&["replay", "trap", file.to_str().unwrap()]);
        let said = String::from_utf8(out.stdout).unwrap();
        (out.status.code(), said)
    };
    assert_eq!(replay("").0, Some(0));
    for (text, name) in [
        ("PANIC", "FOUND panic-src-target-rs-"),
        ("RULE", "FOUND trap: asked for"),
        ("HANG", "FOUND timeout: still running after 1 s"),
    ] {
        let (code, said) = replay(text);
        assert!(code == Some(1) && said.starts_with(name), "{text}: {said}");
    }
    // Where the system says how much memory a process holds.
    if Path::new("/proc/self/status").exists() {
        let (code, said) = replay("MEMORY");
        assert!(
            code == Some(1) && said.starts_with("FOUND memory"),
            "{said}"
        );
    }
    // A stack overflow ends the process.
    assert!(!matches!(replay("STACK").0, Some(0 | 1)));
}

/// A run keeps each finding with its reason, and goes on after one that ended the process. The
/// next one leaves them there and counts its own.
#[test]
fn a_run_keeps_what_it_finds_and_counts_only_that() {
    let dir = dir("run");
    let run = |seconds: &str| {
        let out = dir.to_str().unwrap();
        let out = scx_fuzz(&[
            "run",
            "trap",
            "--seconds",
            seconds,
            "--seed",
            "3",
            "--out",
            out,
        ]);
        let said = String::from_utf8(out.stdout).unwrap();
        (out.status.code(), said)
    };
    let kept = || {
        let mut found = std::collections::BTreeMap::new();
        for entry in std::fs::read_dir(dir.join("trap/findings")).unwrap() {
            let path = entry.unwrap().path();
            if path.extension().unwrap() == "step" {
                assert!(path.with_extension("txt").exists(), "{}", path.display());
                let name = path.file_stem().unwrap().to_str().unwrap().to_owned();
                found.insert(name, std::fs::read(&path).unwrap());
            }
        }
        found
    };
    // A hang takes the second it is given and ends its process. With this seed the first few
    // processes come to every kind; the time is twice what they take.
    let (code, said) = run("16");
    assert_eq!(code, Some(1), "{said}");
    let first = kept();
    let mut names = vec!["trap-1", "panic-", "abort-1", "timeout-1"];
    if Path::new("/proc/self/status").exists() {
        names.push("memory-1");
    }
    for name in names {
        assert!(first.keys().any(|f| f.starts_with(name)), "{first:?}");
    }
    assert!(
        said.ends_with(&format!("trap: {} findings\n", first.len())),
        "{said}"
    );
    // A run of no time finds nothing.
    let (code, said) = run("0");
    assert_eq!(code, Some(0), "{said}");
    assert!(said.ends_with("trap: 0 findings\n"), "{said}");
    assert_eq!(kept(), first);
    // The same faults again are findings again, and no input of the first run is lost.
    let (code, said) = run("2");
    assert_eq!(code, Some(1), "{said}");
    let both = kept();
    assert!(
        first
            .iter()
            .all(|(name, text)| both.get(name) == Some(text))
    );
}

/// Two processes of one target would share its directory.
#[test]
fn a_target_named_twice_is_refused() {
    let dir = dir("twice");
    let out = dir.to_str().unwrap();
    let out = scx_fuzz(&["run", "trap", "trap", "--seconds", "0", "--out", out]);
    assert_eq!(out.status.code(), Some(2), "{out:?}");
    assert_eq!(std::fs::read_dir(&dir).unwrap().count(), 0);
}

#[test]
fn a_reduced_input_keeps_its_finding() {
    let dir = dir("reduce");
    let (file, small) = (dir.join("input.step"), dir.join("small.step"));
    let long = format!(
        "{}#7=RULE((1.,2.));{}",
        "#1=A();".repeat(40),
        "#2=B();".repeat(40)
    );
    std::fs::write(&file, long).unwrap();
    let (file, small) = (file.to_str().unwrap(), small.to_str().unwrap());
    for old in [false, true] {
        if old {
            std::fs::write(small, "old case").unwrap();
        }
        let out = scx_fuzz(&["reduce", "trap", file, small]);
        assert_eq!(out.status.code(), Some(0), "{out:?}");
        assert_eq!(std::fs::read_to_string(small).unwrap(), "RULE");
        let replay = scx_fuzz(&["replay", "trap", small]);
        assert_eq!(replay.status.code(), Some(1), "{replay:?}");
        assert!(replay.stdout.starts_with(b"FOUND trap: "));
        assert_eq!(std::fs::read_dir(&dir).unwrap().count(), 2);
    }
}

/// The output can be the input itself.
#[test]
fn an_input_is_reduced_in_place() {
    let dir = dir("reduce-in-place");
    let file = dir.join("input.step");
    std::fs::write(&file, "ONE;RULE;TWO").unwrap();
    let name = file.to_str().unwrap();
    let out = scx_fuzz(&["reduce", "trap", name, name]);
    assert_eq!(out.status.code(), Some(0), "{out:?}");
    assert_eq!(std::fs::read_to_string(&file).unwrap(), "RULE");
    assert_eq!(std::fs::read_dir(&dir).unwrap().count(), 1);
}

/// An output that exists stays its owner's alone, also through a link, whose own file is left as
/// it was. A new output has the rights of any new file, whatever those of the input are.
#[cfg(unix)]
#[test]
fn an_output_gives_no_one_new_rights() {
    use std::os::unix::fs::PermissionsExt;
    let dir = dir("reduce-rights");
    let rights = |path: &Path| std::fs::metadata(path).unwrap().permissions().mode() & 0o777;
    let reduce = |file: &Path, small: &Path| {
        let (file, small) = (file.to_str().unwrap(), small.to_str().unwrap());
        let out = scx_fuzz(&["reduce", "trap", file, small]);
        assert_eq!(out.status.code(), Some(0), "{out:?}");
        assert_eq!(std::fs::read_to_string(small).unwrap(), "RULE");
    };
    let (file, link, new) = (dir.join("in"), dir.join("link"), dir.join("new"));
    for mode in [0o600, 0o640, 0o644] {
        std::fs::write(&file, "ONE;RULE;TWO").unwrap();
        std::fs::set_permissions(&file, PermissionsExt::from_mode(mode)).unwrap();
        reduce(&file, &file);
        assert_eq!(rights(&file), 0o600, "{mode:o}");
    }
    std::fs::write(&file, "ONE;RULE;TWO").unwrap();
    std::fs::set_permissions(&file, PermissionsExt::from_mode(0o644)).unwrap();
    std::os::unix::fs::symlink(&file, &link).unwrap();
    reduce(&file, &link);
    assert!(!link.is_symlink());
    assert_eq!(rights(&link), 0o600);
    assert_eq!(std::fs::read_to_string(&file).unwrap(), "ONE;RULE;TWO");
    assert_eq!(rights(&file), 0o644);
    reduce(&file, &new);
    let any = dir.join("any");
    std::fs::write(&any, "").unwrap();
    assert_eq!(rights(&new), rights(&any));
    assert_eq!(std::fs::read_dir(&dir).unwrap().count(), 4);
}

/// With an access list the group's part of the mode is the list's mask: 0640 here, though the
/// group may do nothing. A copy of that mode let the group read the case.
#[cfg(target_os = "linux")]
#[test]
fn an_access_list_s_mask_is_not_the_group_s_right() {
    use std::os::unix::fs::PermissionsExt;
    let dir = dir("reduce-access-list");
    let file = dir.join("input.step");
    std::fs::write(&file, "ONE;RULE;TWO").unwrap();
    std::fs::set_permissions(&file, PermissionsExt::from_mode(0o600)).unwrap();
    let mode = || std::fs::metadata(&file).unwrap().permissions().mode() & 0o777;
    let set = Command::new("setfacl")
        .args(["-m", "g::---,m::r--"])
        .arg(&file)
        .output();
    if !set.is_ok_and(|o| o.status.success()) {
        eprintln!("passed over: no setfacl, or no access lists on this file system");
        return;
    }
    assert_eq!(mode(), 0o640);
    let name = file.to_str().unwrap();
    let out = scx_fuzz(&["reduce", "trap", name, name]);
    assert_eq!(out.status.code(), Some(0), "{out:?}");
    assert_eq!(std::fs::read_to_string(&file).unwrap(), "RULE");
    assert_eq!(mode(), 0o600);
}

/// An output whose name is as long as a name can be (255 bytes) leaves no room for a suffix.
#[cfg(unix)]
#[test]
fn an_output_with_the_longest_name_is_written() {
    let dir = dir("reduce-long-name");
    let (file, small) = (dir.join("input.step"), dir.join("s".repeat(255)));
    std::fs::write(&file, "ONE;RULE;TWO").unwrap();
    let (file, small) = (file.to_str().unwrap(), small.to_str().unwrap());
    let out = scx_fuzz(&["reduce", "trap", file, small]);
    assert_eq!(out.status.code(), Some(0), "{out:?}");
    assert_eq!(std::fs::read(small).unwrap(), b"RULE");
    assert_eq!(std::fs::read_dir(&dir).unwrap().count(), 2);
}

/// As above, for an input that replays cleanly: the earlier case stays.
#[cfg(unix)]
#[test]
fn a_clean_replay_leaves_an_output_with_the_longest_name() {
    let dir = dir("clean-long-name");
    let (file, small) = (dir.join("input.step"), dir.join("s".repeat(255)));
    std::fs::write(&file, "").unwrap();
    std::fs::write(&small, "RULE").unwrap();
    let (file, small) = (file.to_str().unwrap(), small.to_str().unwrap());
    let out = scx_fuzz(&["reduce", "trap", file, small]);
    assert_eq!(out.status.code(), Some(2), "{out:?}");
    let said = String::from_utf8_lossy(&out.stderr);
    assert!(said.contains("no finding in this file"), "{said}");
    assert_eq!(std::fs::read(small).unwrap(), b"RULE");
    assert_eq!(std::fs::read_dir(&dir).unwrap().count(), 2);
}

/// Removing the first record leaves a different finding. It must not be accepted.
#[test]
fn another_finding_does_not_count() {
    let dir = dir("reduce-name");
    let (file, small) = (dir.join("input.step"), dir.join("small.step"));
    std::fs::write(&file, "PANIC;RULE").unwrap();
    let (file, small) = (file.to_str().unwrap(), small.to_str().unwrap());
    let out = scx_fuzz(&["reduce", "trap", file, small]);
    assert_eq!(out.status.code(), Some(0), "{out:?}");
    assert_eq!(std::fs::read_to_string(small).unwrap(), "PANIC");
}

#[test]
fn a_failed_reduction_leaves_the_destination_alone() {
    for (text, error) in [
        ("", "no finding in this file"),
        ("EXIT2", "replay exited 2"),
        // The original gives a finding. Removing the first record makes replay fail.
        ("RULE;EXIT2", "replay exited 2"),
    ] {
        for old in [false, true] {
            let dir = dir("failed-reduction");
            let (file, small) = (dir.join("input.step"), dir.join("small.step"));
            std::fs::write(&file, text).unwrap();
            if old {
                std::fs::write(&small, "RULE").unwrap();
            }
            let out = scx_fuzz(&[
                "reduce",
                "trap",
                file.to_str().unwrap(),
                small.to_str().unwrap(),
            ]);
            assert_eq!(out.status.code(), Some(2), "{text}: {out:?}");
            assert!(
                String::from_utf8_lossy(&out.stderr).contains(error),
                "{text}: {out:?}"
            );
            if old {
                assert_eq!(std::fs::read(&small).unwrap(), b"RULE");
            } else {
                assert!(!small.try_exists().unwrap());
            }
            assert_eq!(
                std::fs::read_dir(&dir).unwrap().count(),
                1 + usize::from(old)
            );
        }
    }
}

#[cfg(unix)]
#[test]
fn a_signal_is_still_a_finding() {
    let dir = dir("reduce-signal");
    let (file, small) = (dir.join("input.step"), dir.join("small.step"));
    std::fs::write(&file, "STACK").unwrap();
    let (file, small) = (file.to_str().unwrap(), small.to_str().unwrap());
    let signal = scx_fuzz(&["replay", "trap", file]).status;
    assert_eq!(signal.code(), None);
    let out = scx_fuzz(&["reduce", "trap", file, small]);
    assert_eq!(out.status.code(), Some(0), "{out:?}");
    assert_eq!(scx_fuzz(&["replay", "trap", small]).status, signal);
}
