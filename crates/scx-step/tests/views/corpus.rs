// Written for solidcorex. Apache-2.0.
//! The views of the NIST PMI files. Without `SCX_CORPUS_CACHE`, or the files, the tests say so
//! and pass.

use scx_step::views::counts::{Figure, check, stated};

use super::files::files;
use super::*;

/// Of every file: its views and the callouts of each view that has any, in the order of the
/// models' entity ids. The numbers are the files' own, taken from the items of their draughting
/// models.
const VIEWS: [(&str, usize, &[usize]); 22] = [
    ("ctc_01_asme1_ap203", 1, &[21]),
    ("ctc_02_asme1_ap203", 3, &[14, 16, 24]),
    ("ctc_03_asme1_ap203", 1, &[29]),
    ("ctc_04_asme1_ap203", 1, &[23]),
    ("ctc_05_asme1_ap203", 2, &[14, 9]),
    ("ctc_01_asme1_ap242-e1", 1, &[23]),
    ("ctc_02_asme1_ap242-e2", 3, &[14, 15, 24]),
    ("ctc_03_asme1_ap242-e2", 1, &[29]),
    ("ctc_04_asme1_ap242-e1", 1, &[27]),
    ("ctc_05_asme1_ap242-e1", 2, &[13, 10]),
    ("ftc_06_asme1_ap242-e2", 3, &[32, 13, 22]),
    ("ftc_07_asme1_ap242-e2", 16, &[21, 21, 6, 5]),
    ("ftc_08_asme1_ap242-e1-tg", 4, &[15, 17, 6, 22]),
    ("ftc_08_asme1_ap242-e2", 12, &[14, 18, 6, 14]),
    ("ftc_09_asme1_ap242-e1", 23, &[14, 13, 17, 18]),
    ("ftc_10_asme1_ap242-e2", 18, &[16, 28, 30, 14, 3]),
    ("ftc_11_asme1_ap242-e2", 10, &[9, 5]),
    ("stc_06_asme1_ap242-e3", 12, &[44, 22, 16, 44]),
    ("stc_07_asme1_ap242-e3", 4, &[20, 17, 3, 2]),
    ("stc_08_asme1_ap242-e3", 4, &[15, 16, 5, 8]),
    ("stc_09_asme1_ap242-e3", 5, &[13, 17, 10, 18, 18]),
    ("stc_10_asme1_ap242-e2", 13, &[15, 21, 21, 8, 3]),
];

#[test]
fn every_nist_view_is_read_with_its_callouts() {
    for ((name, ex), (want_name, n, shown)) in files().into_iter().zip(VIEWS) {
        assert_eq!(name, want_name);
        let (drawn, v) = views(&ex);
        assert!(v.skipped.is_empty(), "{name} {:?}", v.skipped);
        assert_eq!(v.views.len(), n, "{name}");
        let got: Vec<usize> = v
            .views
            .iter()
            .map(|x| v.model(x.model).unwrap().callouts.len())
            .filter(|n| *n > 0)
            .collect();
        assert_eq!(got, shown, "{name}");
        // One model collects every callout.
        let all: Vec<_> = v.models.iter().filter(|m| m.global).collect();
        assert_eq!(all.len(), 1, "{name}");
        assert_eq!(all[0].callouts.len(), drawn.callouts.len(), "{name}");
        let default: Vec<_> = v.views.iter().filter(|v| v.default).collect();
        let want = match name.as_str() {
            "ftc_08_asme1_ap242-e2" | "ftc_11_asme1_ap242-e2" => Some("MBD_A"),
            "stc_10_asme1_ap242-e2" => Some("MBD_C"),
            _ => None,
        };
        assert_eq!(default.first().map(|v| v.name.as_str()), want, "{name}");
        let cut: Vec<_> = v.views.iter().filter(|v| v.section.is_some()).collect();
        assert_eq!(cut.len(), usize::from(name.starts_with("ftc_11")), "{name}");
        let unique = v.unique_names();
        let distinct: std::collections::BTreeSet<_> = unique.iter().collect();
        assert_eq!(distinct.len(), n, "{name} {unique:?}");
        for x in &v.views {
            assert!(!x.name.is_empty() && v.model(x.model).unwrap().shape.is_some());
            // AP203 has the older setup. A standard view is seen the way its name says.
            let old = name.ends_with("ap203");
            assert_eq!(x.at.setup == Setup::Part46, old, "{name} {}", x.name);
            let way = match x.name.trim_start_matches("* ").to_lowercase().as_str() {
                "top" => [0.0, 0.0, -1.0],
                "bottom" => [0.0, 0.0, 1.0],
                _ => continue,
            };
            assert!(
                (x.at.looks() - Vec3::from_array(way)).length() < 1e-9,
                "{name}"
            );
            assert!(x.at.up().z.abs() < 1e-9 && x.at.right().z.abs() < 1e-9);
        }
    }
}

/// Every figure the files state of their views and annotations is what was read, but for these,
/// which are the files' own: `ctc_05` and `stc_09` count views they do not have, and
/// `ftc_07` and `stc_06` state twice the scale the practice defines (the window's diagonal, not half
/// of it).
#[test]
fn the_figures_the_nist_files_state_of_their_views_are_what_is_read() {
    let mut compared = [0; 3];
    let mut views_wrong = Vec::new();
    let mut doubled = std::collections::BTreeMap::new();
    let files = files();
    if files.is_empty() {
        return;
    }
    for (name, ex) in files {
        let (drawn, v) = views(&ex);
        let figures = stated(&ex, &ReadOptions::default()).stated;
        for f in &figures {
            compared[match f.figure {
                Figure::Count(..) => 0,
                Figure::Scale(_) => 1,
                Figure::Position { .. } => 2,
            }] += 1;
        }
        for m in check(&figures, &drawn, &v) {
            match m {
                Mismatch::Count {
                    on: On::Part(_),
                    count: Count::Views,
                    stated,
                    read,
                } => views_wrong.push((name.clone(), stated, read)),
                Mismatch::Scale {
                    stated,
                    read: Some(read),
                    ..
                } if (stated / read - 2.0).abs() < 1e-5 => {
                    *doubled.entry(name.clone()).or_insert(0) += 1;
                }
                other => panic!("{name} {other:?}"),
            }
        }
    }
    assert_eq!(compared, [141, 39, 33]);
    let wrong: Vec<_> = views_wrong.iter().map(|w| (&w.0[..6], w.1, w.2)).collect();
    assert_eq!(wrong, [("ctc_05", 10, 2), ("stc_09", 13, 5)]);
    let doubled: Vec<_> = doubled.iter().map(|d| (&d.0[..6], *d.1)).collect();
    assert_eq!(doubled, [("ftc_07", 16), ("stc_06", 12)]);
}

/// `MBD_B` of `ftc_11`, the one view of the files with a section (#426), and the sums over the 17
/// AP242 files. The issue has 131 views: the `CAMERA_MODEL_D3`s. This view's camera is a
/// `CAMERA_MODEL_D3_MULTI_CLIPPING` and makes 132. The five AP203 files have 8.
#[test]
fn the_one_section_view_and_the_number_of_views() {
    let (mut plain, mut cut, mut old) = (0, 0, 0);
    let files = files();
    if files.is_empty() {
        return;
    }
    for (name, ex) in files {
        let (_, v) = views(&ex);
        if name.ends_with("ap203") {
            old += v.views.len();
            continue;
        }
        for x in &v.views {
            match ex.get(x.camera).unwrap().name() {
                "CAMERA_MODEL_D3" => plain += 1,
                "CAMERA_MODEL_D3_MULTI_CLIPPING" => cut += 1,
                other => panic!("{name} {other}"),
            }
        }
        if name != "ftc_11_asme1_ap242-e2" {
            continue;
        }
        let x = v.views.iter().find(|v| v.name == "MBD_B").unwrap();
        let c = &x.at;
        assert_eq!(c.projection, Projection::Parallel);
        let eye = Point3::new(132.4766, 3.7756, -5.8157);
        assert!(c.at.origin().distance(eye) < 1e-4, "{:?}", c.at.origin());
        assert!((c.looks() + Vec3::X).length() < 1e-12);
        for size in c.window.size {
            assert!((size - 66.0603).abs() < 5e-5, "{size}");
        }
        let Some(Section::Plane(at)) = &x.section else {
            panic!("{:?}", x.section)
        };
        assert_eq!(at.z().as_vec().to_array(), [1.0, 0.0, 0.0]);
        assert_eq!(at.origin().x, 0.0);
        // The side with x > 0 stays.
        assert!(x.keeps(Point3::new(1.0, 0.0, 0.0)) && !x.keeps(Point3::new(-1.0, 0.0, 0.0)));
    }
    assert_eq!([plain, cut, old], [131, 1, 8]);
}

/// What each view of the NIST files shows of the part: its one body the file does not hide, or
/// its mesh. The files with several bodies hide the others (surfaces). `ftc_09`'s views map the
/// shape of a product that has nothing, and the views of the five AP203 files and of `ctc_05` map
/// none. All callouts are in a view but one of `ctc_02` and the 60 placeholders `stc_07` gives
/// beside those that are drawn.
#[test]
fn the_views_of_the_nist_files_show_one_body() {
    let files = files();
    if files.is_empty() {
        return;
    }
    let (mut one, mut silent) = (0, 0);
    for (name, ex) in files {
        let opts = ReadOptions::default();
        let (drawn, v) = views(&ex);
        let read = scx_step::read(&ex, &opts).unwrap();
        let shown = v.shown(&ex, &read, &[]);
        let want = match name.as_str() {
            "ftc_08_asme1_ap242-e1-tg" => (0, 1),
            "ftc_09_asme1_ap242-e1" => (0, 0),
            _ => (1, 0),
        };
        for x in &v.views {
            let Some(s) = shown.get(&x.model) else {
                assert!(
                    name.ends_with("ap203") || name.starts_with("ctc_05"),
                    "{name}"
                );
                silent += 1;
                continue;
            };
            assert_eq!((s.bodies.len(), s.meshes.len()), want, "{name} {}", x.name);
            for b in &s.bodies {
                assert_eq!(read.products.placed[b.placed.unwrap()].body, b.entity);
            }
            one += 1;
        }
        let unshown = match name.as_str() {
            "ctc_02_asme1_ap242-e2" => 1,
            "stc_07_asme1_ap242-e3" => 60,
            _ => 0,
        };
        assert_eq!(v.unshown.len(), unshown, "{name}");
        if unshown == 60 {
            let is = |c: &u64| {
                let c = drawn.callout(*c).unwrap();
                c.drawings.is_empty() && !c.placeholders.is_empty()
            };
            assert!(v.unshown.iter().all(is));
        }
    }
    assert_eq!((one, silent), (130, 10));
}
