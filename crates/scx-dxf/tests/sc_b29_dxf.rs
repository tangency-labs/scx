// Written for solidcorex. Apache-2.0.
//! PF3018 batch B29: SolidCraft's `text_is_splines_and_lines_not_chords` (`crates/engine/src/cmd/sheet_dxf_tests.rs`)
//! restated on [`write_dxf`]. SolidCraft wrote a sheet with the letters "AB" cut out; a glyph's
//! outline is lines, quadratic Béziers and cubic Béziers (the font is SolidCraft's, not scx's).
//! Here two glyph-like closed outlines of those pieces are written: one entity for each piece,
//! a line a `LINE`, a quadratic a `SPLINE` of degree 2 and a cubic one of degree 3, never
//! chords; read back by [`read`], each outline encloses the area its pieces enclose (Green's
//! theorem, exact by Gauss-Legendre on the polynomial pieces).
#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::float_cmp,
    clippy::cast_precision_loss
)]

use scx_dxf::{FreeForm, Geometry, Version, WriteOptions, read, write_dxf};
use scx_num::budget::{Budget, Stop};
use scx_num::vector2d::Point2;
use scx_nurbs::Approach;
use scx_planar::{Loop2, PlanarPath, Seg2, Segment};

fn p(x: f64, y: f64) -> Point2 {
    Point2::new(x, y)
}

/// Four-point Gauss-Legendre on [0, 1]: exact for `x y' - y x'` of a cubic (degree 5).
const GAUSS: [(f64, f64); 4] = [
    (0.069_431_844_202_973_71, 0.173_927_422_568_726_93),
    (0.330_009_478_207_571_87, 0.326_072_577_431_273_07),
    (0.669_990_521_792_428_1, 0.326_072_577_431_273_07),
    (0.930_568_155_797_026_3, 0.173_927_422_568_726_93),
];

/// Twice the area a Bézier of `ctrl` sweeps about the origin: `int x y' - y x'`.
fn bezier_doubled(ctrl: &[Point2]) -> f64 {
    let n = ctrl.len() - 1;
    let at = |t: f64| {
        let mut q: Vec<Point2> = ctrl.to_vec();
        for r in 1..=n {
            for i in 0..=n - r {
                q[i] = p(
                    q[i].x * (1.0 - t) + q[i + 1].x * t,
                    q[i].y * (1.0 - t) + q[i + 1].y * t,
                );
            }
        }
        let mut d: Vec<Point2> = ctrl
            .windows(2)
            .map(|w| p((w[1].x - w[0].x) * n as f64, (w[1].y - w[0].y) * n as f64))
            .collect();
        for r in 1..n {
            for i in 0..n - r {
                d[i] = p(
                    d[i].x * (1.0 - t) + d[i + 1].x * t,
                    d[i].y * (1.0 - t) + d[i + 1].y * t,
                );
            }
        }
        (q[0], d[0])
    };
    GAUSS
        .iter()
        .map(|&(t, w)| {
            let (q, d) = at(t);
            w * (q.x * d.y - q.y * d.x)
        })
        .sum()
}

/// Twice the area a piece sweeps about the origin.
fn doubled(s: &Seg2) -> f64 {
    match *s {
        Seg2::Line { a, b } => a.x * b.y - b.x * a.y,
        Seg2::Conic { a, apex, b, w } => {
            assert_eq!(w, 1.0);
            bezier_doubled(&[a, apex, b])
        }
        Seg2::Cubic { p0, p1, p2, p3 } => bezier_doubled(&[p0, p1, p2, p3]),
        ref other => panic!("{other:?}"),
    }
}

/// An "O"-like glyph and a "D"-like one, each one closed outline of lines, quadratics and
/// cubics, counter-clockwise; the counts of each kind.
fn glyphs() -> (Vec<Vec<Seg2>>, [usize; 3]) {
    let q = |a: Point2, apex: Point2, b: Point2| Seg2::Conic { a, apex, b, w: 1.0 };
    let c = |p0, p1, p2, p3| Seg2::Cubic { p0, p1, p2, p3 };
    let d = vec![
        Seg2::Line {
            a: p(0.0, 0.0),
            b: p(6.0, 0.0),
        },
        c(p(6.0, 0.0), p(10.0, 0.0), p(10.0, 12.0), p(6.0, 12.0)),
        Seg2::Line {
            a: p(6.0, 12.0),
            b: p(1.0, 12.0),
        },
        q(p(1.0, 12.0), p(0.0, 12.0), p(0.0, 11.0)),
        Seg2::Line {
            a: p(0.0, 11.0),
            b: p(0.0, 0.0),
        },
    ];
    let o = vec![
        q(p(20.0, 0.0), p(24.0, 0.0), p(24.0, 4.0)),
        c(p(24.0, 4.0), p(24.0, 9.0), p(22.0, 12.0), p(18.0, 12.0)),
        q(p(18.0, 12.0), p(14.0, 12.0), p(14.0, 8.0)),
        Seg2::Line {
            a: p(14.0, 8.0),
            b: p(14.0, 4.0),
        },
        c(p(14.0, 4.0), p(14.0, 1.0), p(16.0, 0.0), p(20.0, 0.0)),
    ];
    (vec![d, o], [4, 3, 3])
}

#[test]
fn text_is_splines_and_lines_not_chords() {
    let (outlines, [lines, quadratics, cubics]) = glyphs();
    let pieces: usize = outlines.iter().map(Vec::len).sum();
    let kind = |f: &dyn Fn(&Seg2) -> bool| outlines.iter().flatten().filter(|s| f(s)).count();
    assert_eq!(kind(&|s| matches!(s, Seg2::Line { .. })), lines);
    assert_eq!(kind(&|s| matches!(s, Seg2::Conic { .. })), quadratics);
    assert_eq!(kind(&|s| matches!(s, Seg2::Cubic { .. })), cubics);
    assert_eq!(
        lines + quadratics + cubics,
        pieces,
        "only lines and Béziers"
    );
    let loops: Vec<Loop2> = outlines.iter().map(|o| Loop2 { segs: o.clone() }).collect();
    let paths: Vec<PlanarPath<'_>> = loops.iter().map(PlanarPath::Closed).collect();
    let options = WriteOptions {
        version: Version::R2000,
        free_form: FreeForm::Exact,
        join: None,
        ..WriteOptions::default()
    };
    let w = write_dxf(&paths, &options).unwrap();
    let d = read(w.text.as_bytes(), &mut Budget::unlimited(), &Stop::new()).unwrap();
    // One entity for each piece: a line a LINE, a quadratic and a cubic SPLINEs of degree 2 and 3.
    assert_eq!(d.entities.len(), pieces, "{:?}", w.counts);
    let mut got = [0; 3];
    let mut area = 0.0;
    for e in &d.entities {
        match &e.geometry {
            Geometry::Segment(Segment::Line { start, end }) => {
                got[0] += 1;
                area += start.x * end.y - end.x * start.y;
            }
            Geometry::Spline(s) => {
                let c = &s.curve;
                match c.degree() {
                    2 => got[1] += 1,
                    3 => got[2] += 1,
                    k => panic!("a SPLINE of degree {k}"),
                }
                // Twice the area it sweeps, Gauss-Legendre on each knot span (each a polynomial).
                let knots = c.knots();
                for span in knots.windows(2).filter(|k| k[1] > k[0]) {
                    let (a, b) = (span[0], span[1]);
                    for &(t, wt) in &GAUSS {
                        let u = a + (b - a) * t;
                        let [pt, dp] = c.derivs::<2>(u, Approach::Above).unwrap();
                        area += wt * (b - a) * (pt[0] * dp[1] - pt[1] * dp[0]);
                    }
                }
            }
            other => panic!("not a line or a spline: {other:?}"),
        }
    }
    assert_eq!(got, [lines, quadratics, cubics]);
    let want: f64 = outlines.iter().flatten().map(doubled).sum();
    assert!(want > 0.0);
    assert!(
        (area - want).abs() < 1e-9 * want,
        "read back {} against {}",
        area / 2.0,
        want / 2.0
    );
}
