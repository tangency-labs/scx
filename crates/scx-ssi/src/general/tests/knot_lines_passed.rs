// Written for solidcorex. Apache-2.0.
//! The knot lines a guide passes from place to place ([`Walk`]), against each line read on its own
//! over all the places.

use crate::general::sampled::Walk;

/// The places between which `xs`, read at 0, 1, 2 and so on, passes `line` from one side to the other:
/// twice the first of those on the line where some are.
fn alone(xs: &[f64], line: f64) -> Vec<(f64, [f64; 2])> {
    let mut out = Vec::new();
    let (mut last, mut on): (Option<(f64, f64)>, Option<f64>) = (None, None);
    for (t, x) in (0_u32..).map(f64::from).zip(xs) {
        let off = x - line;
        if off == 0.0 {
            on = on.or(Some(t));
            continue;
        }
        if let Some((from, was)) = last
            && (was < 0.0) != (off < 0.0)
        {
            out.push((line, on.map_or([from, t], |on| [on, on])));
        }
        (last, on) = (Some((t, off)), None);
    }
    out
}

#[test]
fn the_lines_passed_are_those_each_line_finds_alone() {
    let lines = [-1.0, 0.0, 1.0, 1.5, 3.0];
    let values = [-2.0, -1.0, 0.0, 0.5, 1.0, 2.0, 3.0];
    // every run of five places at these coordinates: up, down, back, along a line and at its end
    let (n, mut passed) = (values.len(), 0);
    for code in 0..n.pow(5) {
        let xs: Vec<f64> = (0..5_u32)
            .filter_map(|i| values.get(code / n.pow(i) % n).copied())
            .collect();
        let mut walk = Walk::default();
        let mut got: Vec<(f64, [f64; 2])> = Vec::new();
        for (t, &x) in (0_u32..).map(f64::from).zip(&xs) {
            got.extend(walk.on(t, x, &lines));
        }
        got.sort_by(|a, b| a.0.total_cmp(&b.0));
        let want: Vec<_> = lines.iter().flat_map(|&l| alone(&xs, l)).collect();
        assert_eq!(got, want, "{xs:?}");
        passed += got.len();
    }
    assert!(passed > n.pow(5), "{passed}");
}
