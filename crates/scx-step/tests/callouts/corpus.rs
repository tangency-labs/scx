// Written for solidcorex. Apache-2.0.
//! The NIST PMI files (US Government works, fetched by `cargo xtask corpus fetch nist-pmi`, never
//! committed). Without `SCX_CORPUS_CACHE`, or the files, the tests say so and pass.

use super::files::files;
use super::*;

/// Of every file: its callouts, annotation planes, placeholders, leader lines and links. The
/// numbers are the files' own entity counts, taken from their text; the files say twice how
/// many annotations they have, and [`stated`] checks that too.
const COUNTS: [(&str, [usize; 5]); 22] = [
    ("ctc_01_asme1_ap203", [21, 21, 0, 0, 64]),
    ("ctc_02_asme1_ap203", [46, 46, 0, 0, 89]),
    ("ctc_03_asme1_ap203", [29, 29, 0, 0, 67]),
    ("ctc_04_asme1_ap203", [23, 23, 0, 0, 177]),
    ("ctc_05_asme1_ap203", [22, 22, 0, 0, 35]),
    ("ctc_01_asme1_ap242-e1", [23, 23, 0, 0, 46]),
    ("ctc_02_asme1_ap242-e2", [46, 46, 46, 0, 138]),
    ("ctc_03_asme1_ap242-e2", [29, 29, 29, 0, 87]),
    ("ctc_04_asme1_ap242-e1", [27, 27, 0, 0, 56]),
    ("ctc_05_asme1_ap242-e1", [22, 7, 0, 0, 46]),
    ("ftc_06_asme1_ap242-e2", [67, 67, 67, 0, 134]),
    ("ftc_07_asme1_ap242-e2", [53, 53, 0, 0, 117]),
    ("ftc_08_asme1_ap242-e1-tg", [60, 8, 0, 0, 212]),
    ("ftc_08_asme1_ap242-e2", [52, 52, 0, 0, 119]),
    ("ftc_09_asme1_ap242-e1", [62, 7, 0, 0, 128]),
    ("ftc_10_asme1_ap242-e2", [91, 91, 0, 0, 190]),
    ("ftc_11_asme1_ap242-e2", [14, 14, 0, 0, 32]),
    ("stc_06_asme1_ap242-e3", [82, 82, 41, 44, 180]),
    ("stc_07_asme1_ap242-e3", [102, 17, 60, 69, 315]),
    ("stc_08_asme1_ap242-e3", [44, 44, 44, 37, 88]),
    ("stc_09_asme1_ap242-e3", [58, 58, 0, 0, 136]),
    ("stc_10_asme1_ap242-e2", [68, 68, 68, 0, 141]),
];

#[test]
fn every_nist_callout_plane_placeholder_and_link_is_read() {
    let mut wrong = Vec::new();
    for ((name, ex), (want_name, want)) in files().into_iter().zip(COUNTS) {
        assert_eq!(name, want_name);
        let r = read(&ex, &ReadOptions::default());
        let mut whys: BTreeMap<String, usize> = BTreeMap::new();
        for s in &r.skipped {
            let why = format!("{:?}", s.why);
            let why = why.split('(').next().unwrap().to_owned();
            *whys.entry(why).or_default() += 1;
        }
        let holders = r.callouts.iter().flat_map(|c| &c.placeholders);
        let got = [
            r.callouts.len(),
            r.planes.len(),
            holders.clone().count(),
            holders.map(|p| p.leaders.len()).sum(),
            r.callouts.iter().map(|c| c.links.len()).sum(),
        ];
        eprintln!("{name}: {got:?} skipped {whys:?}");
        if got != want {
            wrong.push((name.clone(), got, want));
        }
        // Every callout is some part's (`ftc_09` is an assembly) and is shown. Every link's
        // placeholder is its callout's.
        for c in &r.callouts {
            assert!(c.shape.is_some(), "{name} #{}", c.entity);
            assert!(!c.models.is_empty(), "{name} #{}", c.entity);
            for p in c.links.iter().filter_map(|l| l.placeholder) {
                assert!(c.placeholders.iter().any(|x| x.entity == p), "{name} #{p}");
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// The millimetres, or square millimetres, of the unit of a measure; 1 for a count.
fn per_unit(ex: &Exchange, unit: Option<&Param>) -> f64 {
    let Some(unit) = unit.and_then(Param::as_ref_id) else {
        return 1.0;
    };
    let e = ex.get(unit).unwrap();
    let elements = e.record("DERIVED_UNIT").and_then(|p| p.first()?.as_list());
    let Some(elements) = elements else {
        return scx_p21::units::unit_factor(ex, unit).unwrap().1;
    };
    elements
        .iter()
        .map(|x| {
            let p = ex.get(x.as_ref_id().unwrap()).unwrap().params();
            let mm = scx_p21::units::unit_factor(ex, p[0].as_ref_id().unwrap()).unwrap();
            scx_num::fmath::powi(mm.1, p[1].as_f64().unwrap() as i32)
        })
        .product()
}

/// The sums of the issue over the 17 AP242 files (#426): 840 `DRAUGHTING_CALLOUT`s, 355
/// placeholders, 116 of them with leader lines, 693 planes. `ftc_08` in edition 1 has no
/// `DRAUGHTING_CALLOUT` at all; its 60 drawn annotations, which it states itself, are read as
/// callouts all the same (RP 4.1 §8.1.1), so 900 are read.
#[test]
fn the_ap242_files_add_up() {
    let mut sums = [0; 6];
    let files = files();
    if files.is_empty() {
        return;
    }
    for (name, ex) in files {
        if name.ends_with("ap203") {
            continue;
        }
        let r = read(&ex, &ReadOptions::default());
        let is = |id: u64| ex.get(id).unwrap().name() == "DRAUGHTING_CALLOUT";
        let own = r.callouts.iter().filter(|c| is(c.entity)).count();
        if name == "ftc_08_asme1_ap242-e1-tg" {
            assert_eq!((own, r.callouts.len()), (0, 60));
            assert!(r.callouts.iter().all(drawn));
        } else {
            assert_eq!(own, r.callouts.len(), "{name}");
        }
        let placed = || r.callouts.iter().flat_map(|c| &c.placeholders);
        let led = placed().filter(|p| !p.leaders.is_empty()).count();
        let links = || r.callouts.iter().flat_map(|c| &c.links);
        let plain = links().filter(|l| l.placeholder.is_none()).count();
        for (sum, n) in sums.iter_mut().zip([
            own,
            r.callouts.len(),
            placed().count(),
            led,
            r.planes.len(),
            plain,
        ]) {
            *sum += n;
        }
    }
    assert_eq!(sums, [840, 900, 355, 116, 693, 1802]);
}

/// The measure a callout's (or its occurrence's) `pmi validation property` gives under `item`,
/// in millimetres, by callout.
fn stated(ex: &Exchange, r: &Read, item: &str) -> Vec<(u64, f64)> {
    let at = |id: u64, k: usize| ex.get(id)?.params().get(k)?.as_ref_id();
    let mut out = Vec::new();
    for (_, e) in ex.instances() {
        if e.name() != "PROPERTY_DEFINITION_REPRESENTATION" {
            continue;
        }
        let link = |k: usize| e.params().get(k).and_then(Param::as_ref_id).unwrap();
        // The property's definition is a `CHARACTERIZED_ITEM_WITHIN_REPRESENTATION` of the callout.
        let Some(on) = at(link(0), 2).and_then(|d| at(d, 2)) else {
            continue;
        };
        let callout = r
            .callouts
            .iter()
            .find(|c| c.entity == on || c.drawings.iter().any(|d| d.entity == on));
        let Some(callout) = callout else { continue };
        let Some(items) = ex.get(link(1)).and_then(|r| r.params().get(1)?.as_list()) else {
            continue;
        };
        for i in items
            .iter()
            .filter_map(Param::as_ref_id)
            .filter_map(|i| ex.get(i))
        {
            if str_at(i, 0) == item {
                let v = match &i.params()[1] {
                    Param::Typed { value, .. } => value.as_f64().unwrap(),
                    p => p.as_f64().unwrap(),
                };
                out.push((callout.entity, v * per_unit(ex, i.params().get(2))));
            }
        }
    }
    out
}

/// The lengths of the lines `ctc_05` draws its callouts with are the ones it states: of ten
/// callouts exactly. The figures of the other ten leave out what fills a leader line's end, which
/// the practice does not ask for: of seven, the ten rings round one centre that fill a dot, and
/// without them the figure is exact; of three, a part of an arrowhead's hatching, the same
/// length of each.
#[test]
fn nist_polylines_are_as_long_as_the_file_says() {
    const DOTS: [u64; 7] = [271, 272, 273, 274, 276, 277, 278];
    const ARROWS: [u64; 3] = [275, 279, 280];
    for (name, ex) in files() {
        let r = read(&ex, &ReadOptions::default());
        let figures = stated(&ex, &r, "polyline curve length");
        let ctc_05 = name == "ctc_05_asme1_ap242-e1";
        assert_eq!(figures.len(), if ctc_05 { 20 } else { 0 }, "{name}");
        for (id, mm) in figures {
            let c = r.callout(id).unwrap();
            assert!(drawn(c));
            let whole: f64 = c.drawings.iter().map(Drawing::length).sum();
            let circles: Vec<_> = c
                .drawings
                .iter()
                .flat_map(|d| d.paths.iter().flatten())
                .filter_map(|s| match s {
                    Stroke::Arc(a) if a.sweep == TAU => Some(a),
                    _ => None,
                })
                .collect();
            let rings: f64 = circles
                .iter()
                .filter(|a| {
                    let same = |b: &&&Arc| a.at.origin().distance(b.at.origin()) < 1e-9;
                    circles.iter().filter(same).count() > 2
                })
                .map(|a| TAU * a.radius)
                .sum();
            let left_out = whole - mm;
            if DOTS.contains(&id) {
                assert!(
                    rings > 1.0 && (left_out - rings).abs() < 1e-10 * mm,
                    "#{id}: {left_out} {rings} {circles:?}"
                );
            } else if ARROWS.contains(&id) {
                assert!((left_out - 16.4077).abs() < 1e-3, "#{id}: {left_out}");
            } else {
                assert!(left_out.abs() < 1e-10 * mm, "#{id}: {whole} for {mm}");
            }
        }
    }
}

/// What the tessellated drawings of a callout are by the figures files state of them: the
/// segments, the length of the lines, the area of the triangles.
fn measured(c: &Callout) -> [f64; 3] {
    let lines = || {
        let strokes = c.drawings.iter().flat_map(|d| d.paths.iter().flatten());
        strokes.map(|s| match s {
            Stroke::Line(l) => l.len() - 1,
            Stroke::Arc(_) => panic!("an arc in a tessellated drawing"),
        })
    };
    [
        lines().sum::<usize>() as f64,
        c.drawings.iter().map(Drawing::length).sum(),
        c.drawings.iter().map(|d| d.triangles.area()).sum(),
    ]
}

/// The tessellated drawings of seven files have the segments, the length and the area their
/// validation properties state, and every drawing of every file reads whole.
#[test]
fn nist_tessellated_drawings_measure_what_the_files_say() {
    let mut compared = [0; 3];
    let files = files();
    if files.is_empty() {
        return;
    }
    for (name, ex) in files {
        let r = read(&ex, &ReadOptions::default());
        for s in &r.skipped {
            assert!(
                matches!(s.why, Skip::NoItems | Skip::NotAnItem(_)),
                "{name} {s:?}"
            );
        }
        for d in r.callouts.iter().flat_map(|c| &c.drawings) {
            assert!(!d.paths.is_empty() || !d.triangles.triangles.is_empty());
        }
        for (k, item) in [
            "number of segments",
            "tessellated curve length",
            "tessellated surface area",
        ]
        .into_iter()
        .enumerate()
        {
            for (id, want) in stated(&ex, &r, item) {
                let got = measured(r.callout(id).unwrap())[k];
                compared[k] += 1;
                // The figures are of coordinates that the files round to five digits or so.
                let near = if k == 0 { 0.0 } else { 2e-5 * want };
                assert!(
                    (got - want).abs() <= near,
                    "{name} #{id} {item}: {got} for {want}"
                );
            }
        }
    }
    assert_eq!(compared, [223, 290, 41]);
}
