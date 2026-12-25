// Written for solidcorex. Apache-2.0.
//! The lab's arc-sided profile, loft and loft seams (PF6126): `arcs` by its circles and its
//! closed-form area, a free loft between coaxial discs as the frustum, and `loft_seams` picking
//! the corner seams only (the case `concave_square_loft`, split and unsplit).

use scx_lab::case::Value;
use scx_lab::run::{Mode, ModeReport, run};
use scx_lab::taper::{Piece, arcs_pieces};
use scx_lab::{Point, load};
use scx_num::fmath;

const CASE: &str = include_str!("../cases/concave_square_loft.rhai");
const PI: f64 = core::f64::consts::PI;
const SQUARE: [[f64; 2]; 4] = [[-10.0, -10.0], [10.0, -10.0], [10.0, 10.0], [-10.0, 10.0]];

fn at(pairs: &[(&str, Value)]) -> Point {
    pairs
        .iter()
        .map(|(k, v)| ((*k).to_string(), v.clone()))
        .collect()
}

/// `source` at `point` under Sample: the shown body's report.
fn sample(source: &str, point: &Point) -> ModeReport {
    let case = load(source, point).unwrap_or_default();
    let r = run(&case, &[Mode::Sample]);
    r.modes.into_iter().next().unwrap_or_else(|| unreachable!())
}

fn volume(m: &ModeReport) -> f64 {
    m.volume.map_or(f64::NAN, |(v, _)| v)
}

fn ends(p: &Piece) -> [[f64; 2]; 2] {
    match *p {
        Piece::Line { start, end }
        | Piece::Arc { start, end, .. }
        | Piece::Cubic { start, end, .. }
        | Piece::Conic { start, end, .. } => [start, end],
        Piece::Circle { .. } => unreachable!(),
    }
}

fn near(a: [f64; 2], b: [f64; 2]) -> bool {
    fmath::hypot(a[0] - b[0], a[1] - b[1]) <= 1e-12
}

#[test]
fn an_arc_side_is_the_circle_through_its_corners_and_its_dip() {
    // sag 2 on a half chord of 10: radius (100 + 4) / 4 = 26, the -y side's centre at (0, -34)
    let p = arcs_pieces(&SQUARE, &[2.0; 4], false, 0, false).unwrap_or_default();
    assert_eq!(p.len(), 4);
    let Some(&Piece::Arc {
        centre,
        radius,
        start,
        end,
        from,
        to,
        clockwise,
    }) = p.first()
    else {
        unreachable!("{p:?}")
    };
    assert!(
        (radius - 26.0).abs() <= 1e-12 && near(centre, [0.0, -34.0]),
        "{p:?}"
    );
    assert!(near(start, [-10.0, -10.0]) && near(end, [10.0, -10.0]) && clockwise);
    // the middle of the arc is the dip, 2 in from the chord
    let mid = (from + to) / 2.0;
    let m = [
        centre[0] + radius * fmath::cos(mid),
        centre[1] + radius * fmath::sin(mid),
    ];
    assert!(near(m, [0.0, -8.0]), "{m:?}");
    // the pieces run end to start round the loop
    for (a, b) in p.iter().zip(p.iter().cycle().skip(1)) {
        assert_eq!(ends(a)[1], ends(b)[0]);
    }
}

#[test]
fn a_split_side_breaks_at_its_dip_and_a_straight_side_is_a_line() {
    let p = arcs_pieces(&SQUARE, &[2.0, 2.0, 0.0, 2.0], true, 0, false).unwrap_or_default();
    assert_eq!(p.len(), 8);
    let mids: Vec<[f64; 2]> = p.iter().step_by(2).map(|q| ends(q)[1]).collect();
    for (m, want) in mids
        .iter()
        .zip([[0.0, -8.0], [8.0, 0.0], [0.0, 10.0], [-8.0, 0.0]])
    {
        assert!(near(*m, want), "{m:?} {want:?}");
    }
    assert!(matches!(p.get(4), Some(Piece::Line { .. })));
    assert!(matches!(p.get(5), Some(Piece::Line { .. })));
}

#[test]
fn neighbouring_arcs_crossing_at_a_corner_are_refused() {
    // a square's arcs cross at the corner past a sag of 10 (sqrt 2 - 1)
    let most = 10.0 * (2.0_f64.sqrt() - 1.0);
    assert!(arcs_pieces(&SQUARE, &[most - 1e-6; 4], false, 0, false).is_some());
    assert!(arcs_pieces(&SQUARE, &[most + 1e-6; 4], false, 0, false).is_none());
    // clockwise corners are refused
    let mut cw = SQUARE;
    cw.reverse();
    assert!(arcs_pieces(&cw, &[1.0; 4], false, 0, false).is_none());
    assert!(arcs_pieces(&SQUARE, &[1.0; 4], false, 4, false).is_none());
}

#[test]
fn start_and_sense_reorder_the_same_pieces() {
    let ccw = arcs_pieces(&SQUARE, &[2.0; 4], false, 0, false).unwrap_or_default();
    let from_x = arcs_pieces(&SQUARE, &[2.0; 4], false, 1, false).unwrap_or_default();
    assert_eq!(from_x.first(), ccw.get(1));
    // clockwise from side 0: the -x side reversed first, from (-10, -10) up to (-10, 10)
    let cw = arcs_pieces(&SQUARE, &[2.0; 4], false, 0, true).unwrap_or_default();
    assert_eq!(cw.first().map(ends), Some([[-10.0, -10.0], [-10.0, 10.0]]));
    assert_eq!(cw.first(), ccw.get(3).map(|p| p.reversed()).as_ref());
    for (a, b) in cw.iter().zip(cw.iter().cycle().skip(1)) {
        assert_eq!(ends(a)[1], ends(b)[0]);
    }
}

#[test]
fn an_arc_sided_square_extruded_has_its_closed_form_area() {
    // each side cuts off the circular segment of half angle 2 atan(s / h): r^2 (t - sin t) / 2
    // for the whole angle t
    let script = r#"
        describe("arc_square", "an arc-sided square extruded");
        let s = param("sag", 2.0, #{ min: 0.0, max: 4.0 });
        let split = choice("split", "off", ["off", "on"]);
        let f = frame([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
        let p = arcs([[-10.0, -10.0], [10.0, -10.0], [10.0, 10.0], [-10.0, 10.0]], [s, s, s, s],
                     #{ split: split == "on" });
        let b = tapered(f, p, 5.0, 0.0);
        expect(b, #{ check: "clean" });
        show(b);
    "#;
    for (sag, split) in [(2.0, "off"), (3.0, "on")] {
        let m = sample(
            script,
            &at(&[
                ("sag", Value::Num(sag)),
                ("split", Value::Text(split.to_string())),
            ]),
        );
        let r = (100.0 + sag * sag) / (2.0 * sag);
        let t = 4.0 * fmath::atan(sag / 10.0);
        let area = 400.0 - 4.0 * r * r * (t - fmath::sin(t)) / 2.0;
        assert!(m.not_made.is_none() && m.unmet.is_empty(), "{m:?}");
        assert!(
            (volume(&m) - 5.0 * area).abs() <= 1e-8 * 5.0 * area,
            "{m:?}, closed form {}",
            5.0 * area
        );
    }
}

#[test]
fn a_free_loft_between_coaxial_discs_is_the_frustum() {
    let script = r#"
        describe("disc_loft", "two discs lofted");
        let up = [0.0, 0.0, 1.0];
        let b = loft(frame([0.0, 0.0, 0.0], up, [1.0, 0.0, 0.0]), disc([0.0, 0.0], 4.0),
                     frame([0.0, 0.0, 6.0], up, [1.0, 0.0, 0.0]), disc([0.0, 0.0], 2.0));
        expect(b, #{ check: "clean", faces: 3 });
        show(b);
    "#;
    let m = sample(script, &Point::new());
    let want = PI * 6.0 / 3.0 * (16.0 + 8.0 + 4.0);
    assert!(m.not_made.is_none() && m.unmet.is_empty(), "{m:?}");
    assert!((volume(&m) - want).abs() <= 1e-8 * want, "{m:?} {want}");
}

#[test]
fn loft_seams_round_the_four_corner_seams_only() {
    // unsplit, loop from -y: 4 walls, 2 caps, a round on each corner seam: 10 faces. The loft
    // alone is 5177.184734411, its walls at the asked angles all along both ends (scx-make
    // `loft_leave`). Each round takes 30.285762960 (PF6184's integral on these walls): the area
    // between the wall's section and the rolling ball's path, integrated over the height from the
    // wall's control net alone. The allowance is the one four such rounds were given on the
    // walls of before: the face within 2.4e-6 of the path over 65 mm2.
    let off = sample(
        CASE,
        &at(&[
            ("split", Value::Text("off".to_string())),
            ("side", Value::Num(2.0)),
        ]),
    );
    assert!(off.not_made.is_none(), "{off:?}");
    assert_eq!(off.counts.map(|c| c[0]), Some(10), "{off:?}");
    let truth = 5_177.184_734_411 - 4.0 * 30.285_762_960;
    assert!((volume(&off) - truth).abs() <= 6.3e-4, "{off:?}");
    // split: 8 walls, but still 4 rounds (the smooth seams at the arcs' middles are not taken)
    let on = sample(CASE, &at(&[("side", Value::Num(2.0))]));
    assert!(on.not_made.is_none(), "{on:?}");
    assert_eq!(on.counts.map(|c| c[0]), Some(14), "{on:?}");
    // each taking 30.392442119, found the same way, from the split loft
    let truth = 5_158.620_948_095 - 4.0 * 30.392_442_119;
    assert!((volume(&on) - truth).abs() <= 6.3e-4, "{on:?}");
}

/// PF6128: the case's `limit_swell`, off by default. At sag 2 the loft is 5177.184734411 (scx-make
/// `loft_leave`, integrated apart from the kernel) and the limit asks nothing. At sag 4 the
/// walls, at the asked angles all along both ends, cross at the corners' rails, and the loft
/// is refused with the limit and without.
#[test]
fn a_limited_swell_is_an_option_of_the_loft() {
    let off = |sag: f64| {
        at(&[
            ("split", Value::Text("off".to_string())),
            ("sag", Value::Num(sag)),
        ])
    };
    let on = |sag: f64| {
        let mut p = off(sag);
        p.insert("limit_swell".to_string(), Value::Text("on".to_string()));
        p
    };
    for point in [off(2.0), on(2.0)] {
        let want = 5_177.184_734_411;
        let m = sample(CASE, &point);
        assert!(m.not_made.is_none(), "{m:?}");
        assert!((volume(&m) - want).abs() <= 1e-9 * want, "{m:?}");
    }
    for point in [off(4.0), on(4.0)] {
        let m = sample(CASE, &point);
        let why = m.not_made.as_ref().map(|n| n.name.as_str());
        assert_eq!(why, Some("loft_walls_cross"), "{m:?}");
    }
    let bad = CASE.replace("limit_swell == \"on\", hold", "\"on\", hold");
    assert_ne!(bad, CASE);
    assert!(load(&bad, &off(2.0)).is_err());
}

/// PF8131 (Brett's D137): the case's `hold`, `all` by default; `points` holds the angles as before,
/// where the loft is solidcore's: 5278.116014 at sag 2 and 21135.135311 at sag 4, which is refused
/// with them held all along (scx-make `loft_leave::the_rule_of_before_gives_the_lofts_of_before`).
#[test]
fn a_loft_saved_with_the_rule_of_before_keeps_its_shape() {
    for (sag, want) in [(2.0, 5_278.116_014_025), (4.0, 21_135.135_311_334)] {
        let m = sample(
            CASE,
            &at(&[
                ("split", Value::Text("off".to_string())),
                ("sag", Value::Num(sag)),
                ("hold", Value::Text("points".to_string())),
            ]),
        );
        assert!(m.not_made.is_none(), "{m:?}");
        assert!((volume(&m) - want).abs() <= 1e-9 * want, "{m:?}");
    }
    let bad = CASE.replace("hold: hold }", "hold: \"some\" }");
    assert_ne!(bad, CASE);
    assert!(load(&bad, &at(&[])).is_err());
}
