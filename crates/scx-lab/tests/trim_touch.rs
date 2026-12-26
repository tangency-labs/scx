// Written for solidcorex. Apache-2.0.
//! Sheets, trims and splits (PF6665) by their closed forms, on small scripts and on the case
//! `trim_touch`: an area or a volume that a wrong piece, a wrong cut or a sheet pulled the
//! wrong way would miss. The tool crosses the body everywhere here; the case's touch and its
//! dips within the coincidence are test points (`trim_touch.points`, row PF6582).

use scx_lab::case::Value;
use scx_lab::run::{Mode, ModeReport, run, shown_body};
use scx_lab::{Point, load};
use scx_num::fmath;

const CASE: &str = include_str!("../cases/trim_touch.rhai");
const PI: f64 = core::f64::consts::PI;
/// The case's round sheet: its radius.
const R: f64 = 5.0;

/// `source` at `point` under each mode.
fn both(source: &str, point: &Point) -> Vec<ModeReport> {
    let case = load(source, point).unwrap_or_default();
    assert!(!case.nodes.is_empty(), "the script makes no shape");
    run(&case, &Mode::BOTH).modes
}

/// `body` (a script's lines) after `describe`, at no parameters.
fn script(body: &str) -> Vec<ModeReport> {
    both(
        &format!("describe(\"t\", \"t\");\n{body}"),
        &Point::default(),
    )
}

fn close(m: &ModeReport, got: Option<(f64, f64)>, want: f64, what: &str) {
    assert!(m.not_made.is_none() && m.unmet.is_empty(), "{what}: {m:?}");
    assert!(m.findings.is_empty() && m.undecided == 0, "{what}: {m:?}");
    let got = got.map_or(f64::NAN, |v| v.0);
    // the lab integrates to 1e-10 relative; a cut line is placed to the resolution, 1e-5 mm,
    // over at most two cuts 10 long
    assert!(
        (got - want).abs() <= 2e-4,
        "{what}: {got}, closed form {want}: {m:?}"
    );
}

fn areas(modes: &[ModeReport], want: f64, what: &str) {
    assert_eq!(modes.len(), 2);
    for m in modes {
        close(m, m.area, want, what);
    }
}

fn volumes(modes: &[ModeReport], want: f64, what: &str) {
    assert_eq!(modes.len(), 2);
    for m in modes {
        close(m, m.volume, want, what);
    }
}

fn refused(modes: &[ModeReport], name: &str) {
    for m in modes {
        assert_eq!(
            m.not_made.as_ref().map(|n| n.name.as_str()),
            Some(name),
            "{m:?}"
        );
    }
}

/// A path pulled sideways: the rectangle and the cylinder strip, by area, and where they lie
/// (the path along the frame's z bending to its x, pulled along its y).
#[test]
fn a_sheet_is_its_path_pulled_along_y() {
    let up = "frame([1.0, 2.0, 3.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0])";
    let flat = format!("sheet({up}, line(7.0), 4.0);");
    let round = format!("sheet({up}, arc_path(5.0, 90.0), 4.0);");
    areas(&script(&flat), 28.0, "flat");
    areas(&script(&round), 5.0 * PI / 2.0 * 4.0, "round");
    for (s, hi) in [(flat, [1.0, 6.0, 10.0]), (round, [6.0, 6.0, 8.0])] {
        let case =
            load(&format!("describe(\"t\", \"t\");\n{s}"), &Point::default()).unwrap_or_default();
        let body = shown_body(&case, Mode::Sample).unwrap_or_else(|e| unreachable!("{e:?}"));
        let b = body.bounding_box().unwrap_or_else(|| unreachable!());
        for (got, want) in [
            (b.min().to_array(), [1.0, 2.0, 3.0]),
            (b.max().to_array(), hi),
        ] {
            for k in 0..3 {
                assert!((got[k] - want[k]).abs() < 1e-4, "{got:?} {want:?}");
            }
        }
    }
}

/// The case at `dip`: the area kept.
fn kept(dip: f64, sheet: &str, op: &str, keep: &str) -> (Vec<ModeReport>, f64) {
    let text = |s: &str| Value::Text(s.to_string());
    let point: Point = [
        ("dip", Value::Num(dip)),
        ("sheet", text(sheet)),
        ("op", text(op)),
        ("keep", text(keep)),
    ]
    .into_iter()
    .map(|(k, v)| (k.to_string(), v))
    .collect();
    let a = (2.0 * R * dip - dip * dip).sqrt();
    let f = fmath::acos(1.0 - dip / R);
    let want = match (sheet, keep) {
        ("flat", "side") => 10.0 * (8.0 - a),
        ("flat", _) => 20.0 * a,
        (_, "side") => 10.0 * R * (PI / 3.0 - f),
        _ => 20.0 * R * f,
    };
    (both(CASE, &point), want)
}

/// Trim and split keep the piece at the point, whichever of the two sheets is cut.
#[test]
fn a_crossing_parts_the_sheet_in_three() {
    for dip in [0.01, 1.0, 1.7] {
        for sheet in ["flat", "round"] {
            for op in ["trim", "split"] {
                for keep in ["side", "middle"] {
                    let (modes, want) = kept(dip, sheet, op, keep);
                    areas(&modes, want, &format!("{op} {sheet} {keep} at {dip}"));
                }
            }
        }
    }
}

/// The flat sheet x -6..8, y 0..10, and the round one dipping 1 past it.
const PAIR: &str = "
    let flat = sheet(frame([-6.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, -1.0]), line(14.0), 10.0);
    let s = sin_deg(60.0);
    let round = sheet(frame([5.0 * s, -1.0, 1.5], [-0.5, 0.0, -s], [-s, 0.0, 0.5]), arc_path(5.0, 120.0), 12.0);
";

/// Several points keep several regions: the two sides, 140 less the middle's 20 a, a = 3.
#[test]
fn a_trim_keeps_every_region_a_point_picks() {
    let m = script(&format!(
        "{PAIR} trim(flat, round, [[7.0, 5.0, 0.0], [-5.5, 5.0, 0.0]]);"
    ));
    areas(&m, 80.0, "two sides");
    assert!(m.iter().all(|m| m.counts.map(|c| c[0]) == Some(2)), "{m:?}");
}

/// A solid splits into the side of the tool the point is inside: the block under the flat
/// sheet, 2 deep, and the round sheet dipping 1 into it. Above the round sheet, the circular
/// segment R^2 (f - sin f cos f) for cos f = 4/5, 10 long; below it, the rest.
#[test]
fn a_split_solid_keeps_the_side_of_the_point() {
    let f = fmath::acos(0.8);
    let above = 10.0 * R * R * (f - 0.6 * 0.8);
    let block = "let block = box(frame([-6.0, 0.0, -2.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]), 14.0, 10.0, 2.0);";
    for (at, want) in [
        ("[0.0, 5.0, -0.5]", above),
        ("[6.0, 5.0, -1.0]", 280.0 - above),
    ] {
        let m = script(&format!("{PAIR} {block} split(block, round, {at});"));
        volumes(&m, want, at);
    }
}

/// A point on the cut settles no piece: the lab refuses the split, the kernel the trim.
#[test]
fn a_point_on_the_cut_settles_no_piece() {
    refused(
        &script(&format!("{PAIR} split(flat, round, [3.0, 5.0, 0.0]);")),
        "lab_piece_undecided",
    );
    let m = script(&format!("{PAIR} trim(flat, round, [[3.0, 5.0, 0.0]]);"));
    assert!(
        m.iter().all(|m| m
            .not_made
            .as_ref()
            .is_some_and(|n| !n.name.starts_with("lab_"))),
        "{m:?}"
    );
}

/// What a script may not ask: a sheet of a helix or a full turn or no width, a trim that
/// keeps nothing.
#[test]
fn a_script_error_names_what_is_wrong() {
    let at = "frame([0.0, 0.0, 0.0], [0.0, 0.0, 1.0])";
    for (body, says) in [
        (
            format!("sheet({at}, helix_path(5.0, 1.0, 2.0), 1.0);"),
            "sheet:",
        ),
        (format!("sheet({at}, arc_path(5.0, 360.0), 1.0);"), "sheet:"),
        (format!("sheet({at}, line(5.0), 0.0);"), "sheet:"),
        (
            format!("let a = sheet({at}, line(5.0), 1.0); trim(a, a, []);"),
            "trim: no point",
        ),
    ] {
        let e = load(
            &format!("describe(\"t\", \"t\");\n{body}"),
            &Point::default(),
        );
        assert!(
            e.as_ref().is_err_and(|e| e.message.contains(says)),
            "{body}: {e:?}"
        );
    }
}

#[test]
fn carrying_a_scarf_cut_across_two_corners_keeps_the_origin_side() {
    // A right triangle of leg 10, a trapezoid with ends 25 and 5,
    // then the whole 600 less the opposite corner triangle of leg 10.
    for op in ["trim", "split"] {
        for (span, want) in [(10.0, 50.0), (25.0, 300.0), (40.0, 550.0)] {
            let p = Point::from([
                ("span".into(), Value::Num(span)),
                ("op".into(), Value::Text(op.into())),
            ]);
            let m = both(include_str!("../cases/scarf_panel.rhai"), &p);
            areas(&m, want, &format!("{op} at {span}"));
        }
    }
}
