// Written for solidcorex. Apache-2.0.
//! Discs and rings along paths of several curves, some of them free, along ones that turn by half a turn
//! and more, and along splines with uneven weights. Each path is known here by its own formulas, and what
//! is built is held against these.

use scx_brep::{EdgeShape, Face, UseGeom};
use scx_make::{FrameError, MakeError, Refusal};
use scx_num::fmath;
use scx_surface::Surface;

use super::free::{
    Faces, PROVED, Path, Spline, along, fold_undecided, lies, one_span, spans, tells_its_work, tube,
};
use super::*;

/// One curve of a path.
enum Part {
    Line([f64; 3], [f64; 3]),
    /// About `at`, with two axes that are square to each other and as long as its own, between two angles.
    Round {
        at: [f64; 3],
        x: [f64; 3],
        y: [f64; 3],
        axes: [f64; 2],
        span: [f64; 2],
    },
    Free(Spline),
}

impl Part {
    fn span(&self) -> [f64; 2] {
        match self {
            Self::Line(..) => [0.0, 1.0],
            Self::Round { span, .. } => *span,
            Self::Free(s) => [s.knots[0], s.knots[s.knots.len() - 1]],
        }
    }

    /// Where it is at a part of its way and how it goes on there.
    fn at(&self, part: f64) -> [Vec3; 2] {
        let [lo, hi] = self.span();
        let t = lo + (hi - lo) * part;
        let [p, v] = match self {
            Self::Line(a, b) => {
                let [a, b] = [a, b].map(|p| Vec3::from(*p));
                [a + (b - a) * t, b - a]
            }
            Self::Round { at, x, y, axes, .. } => {
                let [at, x, y] = [at, x, y].map(|v| Vec3::from(*v));
                let (x, y) = (x * axes[0], y * axes[1]);
                let (s, c) = fmath::sin_cos(t);
                [at + x * c + y * s, y * c - x * s]
            }
            Self::Free(s) => s.at(t),
        };
        [p, v * (hi - lo)]
    }

    fn draw(&self, d: &mut Drawing) -> u64 {
        match self {
            Self::Line(a, b) => d.polyline(&[*a, *b]),
            Self::Round {
                at,
                x,
                y,
                axes: [a, b],
                span: [from, to],
            } => {
                let whole = if a.total_cmp(b).is_eq() {
                    d.circle(*at, *x, *y, *a)
                } else {
                    let frame = d.frame(*at, *x, *y);
                    d.add(&format!("ELLIPSE('',#{frame},{a:?},{b:?})"))
                };
                d.trimmed(whole, *from, *to)
            }
            Self::Free(s) => s.draw(d),
        }
    }
}

/// Curves one after another, each with whether it is run as it is.
struct Chain {
    what: &'static str,
    parts: Vec<(Part, bool)>,
    closed: bool,
}

impl Chain {
    fn len(&self) -> f64 {
        f64::from(u32::try_from(self.parts.len()).unwrap())
    }

    /// Where it is at `t`, one for each of its parts, and how it goes on.
    fn at(&self, t: f64) -> [Vec3; 2] {
        let t = if self.closed {
            t.rem_euclid(self.len())
        } else {
            t
        };
        let k = (0..self.parts.len())
            .rev()
            .find(|k| f64::from(u32::try_from(*k).unwrap()) <= t)
            .unwrap_or(0);
        let part = t - f64::from(u32::try_from(k).unwrap());
        let (curve, up) = &self.parts[k];
        let [p, v] = curve.at(if *up { part } else { 1.0 - part });
        [p, if *up { v } else { -v }]
    }

    /// The parameter of the file's curve at `t`.
    fn parameter(&self, t: f64) -> f64 {
        let mut left = t;
        let mut out = 0.0;
        for (part, _) in &self.parts {
            let [lo, hi] = part.span();
            out += (hi - lo) * left.clamp(0.0, 1.0);
            left -= 1.0;
        }
        out
    }

    /// The file with the disc of `radii` between two places on it, down it where the second is before.
    fn text(&self, [from, to]: [f64; 2], radii: Radii, place: Place, unit: Unit) -> String {
        let mut d = Drawing::new(place);
        let ids: Vec<_> = self
            .parts
            .iter()
            .map(|(part, up)| (part.draw(&mut d), *up))
            .collect();
        let [a, b] = [from, to].map(|t| self.parameter(t));
        let (ids, span) = if a < b {
            (ids, [a, b])
        } else {
            // From its end on: each part the other way.
            let whole = self.parameter(self.len());
            let back = ids.into_iter().rev().map(|(id, up)| (id, !up));
            (back.collect(), [whole - a, whole - b])
        };
        let path = d.composite(&ids, self.closed);
        let disc = d.disc(40, path, radii, span);
        part(unit, "#40", &(place.records() + &disc))
    }

    /// Builds the disc of `radii` between two places, in the place and the unit of the row `k`: so many
    /// walls, of which so many are cylinders and tori.
    fn check(&self, k: usize, span: [f64; 2], radii: Radii, [walls, straight, bent]: [usize; 3]) {
        let (place, unit) = lies(k);
        let what = format!("{}, {span:?}, {radii:?}, {place:?}, {unit:?}", self.what);
        let [lo, hi] = [span[0].min(span[1]), span[0].max(span[1])];
        let inside = (0..=self.parts.len()).map(|k| f64::from(u32::try_from(k).unwrap()));
        let inside = inside.filter(|t| lo < *t && *t < hi);
        let mut stops: Vec<f64> = std::iter::once(lo).chain(inside).chain([hi]).collect();
        if span[0] > span[1] {
            stops.reverse();
        }
        let round = self.closed && hi - lo == self.len();
        let path = Path {
            at: &|t| self.at(t),
            stops: &stops,
            closed: round,
            place,
            unit,
        };
        let sides = if radii.1.is_some() { 2 } else { 1 };
        let faces = Faces {
            walls: sides * walls,
            caps: if round { 0 } else { 2 },
        };
        let text = self.text(span, radii, place, unit);
        let body = tube(&text, &path, radii, faces, &what);
        let count = |is: fn(&Face<'_, _>) -> bool| body.faces().filter(is).count();
        let cylinders = count(|f| matches!(f.surface(), Surface::Cylinder(_)));
        let tori = count(|f| matches!(f.surface(), Surface::Torus(_)));
        assert_eq!(
            [cylinders, tori],
            [sides * straight, sides * bent],
            "{what}"
        );
    }
}

/// The arc of `radius` that starts at `from` along `way`, turns towards `side` and goes on for `turn`.
fn bend(from: [f64; 3], way: [f64; 3], side: [f64; 3], radius: f64, turn: f64) -> Part {
    let at = std::array::from_fn(|k| from[k] + side[k] * radius);
    Part::Round {
        at,
        x: side.map(|c| -c),
        y: way,
        axes: [radius; 2],
        span: [0.0, turn],
    }
}

/// A line shorter than the zone before or after a free curve has no wall of its own. The cap is then that
/// much off, and the note says so; between two curves that stay, the later one is moved by as much.
#[test]
fn a_short_line_that_is_left_out_is_told() {
    let parabola = || Part::Free(one_span(2, &[[0.0; 3], [5.0, 0.0, 0.0], [10.0, 5.0, 0.0]]));
    for short in [2e-6, 5e-6, 8e-6] {
        let line = || Part::Line([-short, 0.0, 0.0], [0.0; 3]);
        let long = || Part::Line([-9.0, 0.0, 0.0], [-short, 0.0, 0.0]);
        for (what, parts, walls) in [
            ("before", vec![(line(), true), (parabola(), true)], 1),
            ("after", vec![(parabola(), false), (line(), false)], 1),
            (
                "between",
                vec![(long(), true), (line(), true), (parabola(), true)],
                2,
            ),
        ] {
            let chain = Chain {
                what,
                closed: false,
                parts,
            };
            let text = chain.text([0.0, chain.len()], (1.0, Some(0.5)), PLAIN, Unit::Mm);
            let got = read(&text);
            let [b] = got.built.as_slice() else {
                panic!("{what}, {short}: {:?}", got.unbuilt)
            };
            assert!(b.findings.is_clean(), "{what}, {short}: {:?}", b.findings);
            assert_eq!(b.body.faces().len(), 2 * walls + 2, "{what}, {short}");
            let [Note::DirectrixMoved { solid: 40, by }] = b.notes[..] else {
                panic!("{what}, {short}: {:?}", b.notes)
            };
            assert!(short <= by && by <= 1e-5, "{what}, {short}: {by}");
        }
    }
}

/// The cubic from `a` to `b` that starts and ends as far along two ways as these are long.
fn joins(a: [f64; 3], along: [f64; 3], b: [f64; 3], ends: [f64; 3]) -> Part {
    let first = std::array::from_fn(|k| a[k] + along[k]);
    let last = std::array::from_fn(|k| b[k] - ends[k]);
    Part::Free(one_span(3, &[a, first, last, b]))
}

/// A line, a cubic, a line, an arc out of the plane of these, and a line.
fn pipe() -> Chain {
    let parts = vec![
        Part::Line([-20.0, 0.0, 0.0], [0.0; 3]),
        joins(
            [0.0; 3],
            [12.0, 0.0, 0.0],
            [20.0, 12.0, 0.0],
            [0.0, 8.0, 0.0],
        ),
        Part::Line([20.0, 12.0, 0.0], [20.0, 30.0, 0.0]),
        bend([20.0, 30.0, 0.0], Y, Z, 10.0, FRAC_PI_2),
        Part::Line([20.0, 40.0, 10.0], [20.0, 40.0, 25.0]),
    ];
    Chain {
        what: "a pipe",
        parts: parts.into_iter().map(|part| (part, true)).collect(),
        closed: false,
    }
}

const Z: [f64; 3] = [0.0, 0.0, 1.0];

/// Between a free curve and another the disc goes on along lines and arcs, whose walls are cylinders and
/// tori: all of it, down it, and from the middle of one part to that of another.
#[test]
fn a_free_curve_between_lines_and_arcs() {
    let pipe = pipe();
    for (k, radii) in [
        (0, (3.0, None)),
        (1, (3.0, Some(2.0))),
        (2, (1.0, Some(0.5))),
    ] {
        pipe.check(k, [0.0, 5.0], radii, [5, 3, 1]);
    }
    pipe.check(2, [5.0, 0.0], (2.0, Some(1.0)), [5, 3, 1]);
    pipe.check(0, [0.25, 3.5], (2.0, None), [4, 2, 1]);
    pipe.check(1, [1.5, 2.5], (2.0, Some(1.0)), [2, 1, 0]);
    pipe.check(0, [4.75, 1.25], (2.0, Some(1.0)), [4, 2, 1]);
}

/// A path that comes back to its start by two halves of an ellipse, with lines between them: it turns all
/// round, and has no caps. A part of it turns by a half and more.
#[test]
fn two_halves_of_an_ellipse_and_two_lines() {
    let half = |at, from: f64| Part::Round {
        at,
        x: X,
        y: Y,
        axes: [10.0, 6.0],
        span: [from, from + PI],
    };
    let (low, high) = ([0.0, -25.0, 0.0], [0.0; 3]);
    let parts = [
        half(high, 0.0),
        Part::Line([-10.0, 0.0, 0.0], [-10.0, -25.0, 0.0]),
        half(low, PI),
        Part::Line([10.0, -25.0, 0.0], [10.0, 0.0, 0.0]),
    ];
    let track = Chain {
        what: "a track",
        parts: parts.into_iter().map(|part| (part, true)).collect(),
        closed: true,
    };
    track.check(0, [0.0, 4.0], (3.5, None), [4, 2, 0]);
    track.check(1, [0.0, 4.0], (2.5, Some(1.0)), [4, 2, 0]);
    track.check(2, [0.25, 3.5], (3.0, Some(1.0)), [4, 2, 0]);
    track.check(0, [2.75, 0.25], (3.0, None), [3, 1, 0]);
}

/// Five right angles, each rounded to radius 10. The last straight goes along X from 10 to 50.
/// Transport round these bends turns a radius by about 22.6 degrees.
fn five_corners() -> (Chain, Spline) {
    let corners = [
        [0.0; 3],
        [60.0, 0.0, 0.0],
        [60.0, 60.0, 0.0],
        [60.0, 60.0, 40.0],
        [0.0, 60.0, 40.0],
    ]
    .map(Vec3::from);
    let at = |i: usize| corners[i % 5];
    let way = |i: usize| (at(i + 1) - at(i)).normalized().unwrap().as_vec();
    let before = |i: usize| at(i) - way(i - 1) * 10.0;
    let mut parts = Vec::new();
    let mut points = vec![before(1).to_array()];
    let mut weights = vec![1.0];
    for i in 1..=5 {
        let start = before(i).to_array();
        let end = at(i) + way(i) * 10.0;
        let next = before(i + 1);
        let arc = bend(
            start,
            way(i - 1).to_array(),
            way(i).to_array(),
            10.0,
            FRAC_PI_2,
        );
        let line = if i == 5 {
            let third = ((next - end) / 3.0).to_array();
            joins(end.to_array(), third, next.to_array(), third)
        } else {
            Part::Line(end.to_array(), next.to_array())
        };
        parts.extend([(arc, true), (line, true)]);
        // The same quarter circle and line as two spans of a rational quadratic.
        points.extend([at(i), end, (end + next) * 0.5, next].map(|p| p.to_array()));
        weights.extend([0.5_f64.sqrt(), 1.0, 1.0, 1.0]);
    }
    let chain = Chain {
        what: "five corners",
        parts,
        closed: true,
    };
    let knots: Vec<_> = (0..=10)
        .map(|i| (f64::from(i), if i == 0 || i == 10 { 3 } else { 2 }))
        .collect();
    (chain, weighted(spans(2, &points, &knots), &weights))
}

fn check_five_corners(one_spline: bool, place: Place, hole: Option<f64>) {
    let (mut chain, spline) = five_corners();
    if !one_spline && hole.is_some() {
        // Close on a torus as well as on a cylinder.
        chain.parts.rotate_left(1);
    }
    let radii = (3.0, hole);
    let sides = 1 + usize::from(hole.is_some());
    let span = [0.0, 10.0];
    let text = if one_spline {
        along(&spline, span, radii, place, Unit::Mm)
    } else {
        chain.text(span, radii, place, Unit::Mm)
    };
    let path = Path {
        at: &|t| chain.at(t),
        stops: &(0..=10).map(f64::from).collect::<Vec<_>>(),
        closed: true,
        place,
        unit: Unit::Mm,
    };
    let body = tube(
        &text,
        &path,
        radii,
        Faces {
            walls: 10 * sides,
            caps: 0,
        },
        chain.what,
    );
    // Carrying Y round five right angles gives (0, 12/13, -5/13). The two seams cut
    // off this angle on the closing circle, whatever the first seam's direction.
    let turn = atan2(5.0, 12.0);
    let mut splits = 0;
    let mut cylinders = 0;
    for face in body.faces() {
        match face.surface() {
            Surface::Cylinder(_) => cylinders += 1,
            Surface::Torus(_) => (),
            _ => panic!("expected an exact wall"),
        }
        let mut seams = 0;
        for u in face.uses() {
            let edge = u.edge();
            let EdgeShape::Curve { curve, interval } = edge.shape() else {
                panic!("missing edge curve")
            };
            if edge.uses_on(|f| f.id() == face.id()).count() == 2 {
                seams += 1;
            } else if interval.length() < PI {
                near(interval.length(), turn, turn, "the short arc between seams");
                splits += 1;
            }
            let UseGeom::Pcurve { curve: pc, .. } = u.geom() else {
                panic!("missing pcurve")
            };
            // A chord can meet the wall at both ends and miss it in the middle.
            for k in 0..=8 {
                let t = interval.min() + (interval.max() - interval.min()) * f64::from(k) / 8.0;
                let gap = curve.point(t).distance(face.surface().point(pc.point(t)));
                assert!(gap < 1e-9, "{gap} mm on {:?}", face.id());
            }
        }
        assert_eq!(seams, 2);
    }
    assert_eq!(cylinders, 5 * sides);
    assert_eq!(splits, 2 * sides); // One short arc per tube, on two faces.
}

#[test]
fn five_corners_with_a_straight_cubic() {
    check_five_corners(false, PLAIN, None);
    check_five_corners(false, TURNED, Some(1.0));
}

#[test]
fn five_corners_in_one_spline() {
    check_five_corners(true, PLAIN, None);
    check_five_corners(true, TURNED, Some(1.0));
}

/// With one corner drawn as a cubic, its fitted wall takes up the whole turn.
#[test]
fn five_corners_with_one_fitted_bend() {
    let (mut chain, _) = five_corners();
    chain.parts[0].0 = joins(
        [50.0, 0.0, 0.0],
        [5.5, 0.0, 0.0],
        [60.0, 10.0, 0.0],
        [0.0, 5.5, 0.0],
    );
    chain.check(0, [0.0, 10.0], (3.0, None), [10, 5, 4]);
}

/// A path round six edges of a cube, whose corners are rounded by arcs and by cubics in turn. It does not
/// stay in a plane, but the six bends bring the seam back to its starting direction.
#[test]
fn round_a_cube_and_back() {
    let corners = [
        [0.0; 3],
        [40.0, 0.0, 0.0],
        [40.0, 40.0, 0.0],
        [40.0, 40.0, 40.0],
        [0.0, 40.0, 40.0],
        [0.0, 0.0, 40.0],
    ];
    let point = |k: usize, by: f64| -> [f64; 3] {
        let [a, b] = [corners[k % 6], corners[(k + 1) % 6]];
        std::array::from_fn(|i| a[i] + (b[i] - a[i]) * by)
    };
    let way = |k: usize, long: f64| -> [f64; 3] {
        let [a, b] = [corners[k % 6], corners[(k + 1) % 6]];
        std::array::from_fn(|i| (b[i] - a[i]) / 40.0 * long)
    };
    let mut parts = Vec::new();
    for k in 0..6 {
        let (from, to) = (point(k, 0.25), point(k, 0.75));
        // Every other line is drawn the other way.
        let line = if k % 2 == 0 {
            (Part::Line(from, to), true)
        } else {
            (Part::Line(to, from), false)
        };
        parts.push(line);
        parts.push(if k % 3 == 0 {
            let round = bend(to, way(k, 1.0), way(k + 1, 1.0), 10.0, FRAC_PI_2);
            (round, true)
        } else {
            let next = point(k + 1, 0.25);
            (joins(to, way(k, 7.0), next, way(k + 1, 7.0)), true)
        });
    }
    let cube = Chain {
        what: "round a cube",
        parts,
        closed: true,
    };
    cube.check(1, [0.0, 12.0], (3.0, Some(2.0)), [12, 6, 2]);
    cube.check(2, [0.0, 12.0], (4.0, None), [12, 6, 2]);
    cube.check(0, [7.5, 1.5], (3.0, None), [7, 3, 2]);
}

/// One cubic that turns by more than half a turn, in a plane and out of it.
#[test]
fn a_cubic_of_more_than_half_a_turn() {
    let flat = one_span(
        3,
        &[
            [0.0; 3],
            [40.0, 0.0, 0.0],
            [40.0, 20.0, 0.0],
            [0.0, 14.0, 0.0],
        ],
    );
    let climbs = one_span(
        3,
        &[
            [0.0; 3],
            [40.0, 0.0, 0.0],
            [40.0, 20.0, 8.0],
            [0.0, 14.0, 12.0],
        ],
    );
    for (what, spline) in [("in a plane", &flat), ("out of one", &climbs)] {
        let [first, last] = [2.0, 6.0].map(|t| spline.at(t)[1].normalized().unwrap());
        // By more than a half, as it goes back past its first way.
        assert!(first.cross(last.as_vec()).z < 0.0 && first.dot(last.as_vec()) < 0.0);
        for (k, span, radii) in [
            (0, [2.0, 6.0], (2.5, None)),
            (1, [2.0, 6.0], (2.5, Some(2.0))),
            (2, [6.0, 2.0], (2.0, None)),
            (0, [2.0, 5.75], (2.0, Some(1.0))),
        ] {
            let (place, unit) = lies(k);
            let stops = &span;
            let path = Path {
                at: &|t| spline.at(t),
                stops,
                closed: false,
                place,
                unit,
            };
            let faces = Faces {
                walls: if radii.1.is_some() { 2 } else { 1 },
                caps: 2,
            };
            let text = along(spline, span, radii, place, unit);
            tube(
                &text,
                &path,
                radii,
                faces,
                &format!("{what}, {span:?}, {radii:?}"),
            );
        }
    }
}

/// `spline` with `weights`.
fn weighted(spline: Spline, weights: &[f64]) -> Spline {
    Spline {
        weights: weights.to_vec(),
        ..spline
    }
}

/// Splines with uneven weights: of one span, of several that go on smoothly and with a corner in how fast
/// they run, all round, and cut.
#[test]
fn splines_with_uneven_weights() {
    let half = 0.5_f64.sqrt();
    let bow = [[0.0; 3], [10.0, 0.0, 0.0], [10.0, 10.0, 0.0]];
    let wave = [
        [0.0; 3],
        [8.0, 0.0, 0.0],
        [16.0, 6.0, 3.0],
        [12.0, 16.0, 6.0],
        [22.0, 22.0, 4.0],
        [32.0, 16.0, 0.0],
    ];
    // An ellipse of the axes 10 and 6 by its four quarters.
    let oval = [
        [10.0, 0.0, 0.0],
        [10.0, 6.0, 0.0],
        [0.0, 6.0, 0.0],
        [-10.0, 6.0, 0.0],
        [-10.0, 0.0, 0.0],
        [-10.0, -6.0, 0.0],
        [0.0, -6.0, 0.0],
        [10.0, -6.0, 0.0],
        [10.0, 0.0, 0.0],
    ];
    let quarters = [(0.0, 3), (1.0, 2), (2.0, 2), (3.0, 2), (4.0, 3)];
    /// What it is, where it is less smooth, the radius of the disc, how many walls that has, and whether it
    /// is closed.
    type Row<'a> = (&'a str, Spline, &'a [f64], f64, usize, bool);
    let rows: [Row<'_>; 6] = [
        (
            "near its start",
            weighted(one_span(2, &bow), &[1.0, 0.5, 2.0]),
            &[2.0, 6.0],
            2.0,
            1,
            false,
        ),
        (
            "past an inflection",
            weighted(one_span(3, &cubic::INFLECTION), &[1.0, 2.0, 1.0, 1.0]),
            &[2.0, 6.0],
            2.0,
            1,
            false,
        ),
        (
            "a hyperbola",
            weighted(one_span(2, &bow), &[1.0, 1.4, 1.0]),
            &[2.0, 6.0],
            2.0,
            1,
            false,
        ),
        (
            "a cubic in three spans",
            weighted(
                spans(3, &wave, &[(0.0, 4), (1.0, 1), (2.5, 1), (4.0, 4)]),
                &[1.0, 2.0, 1.5, 0.8, 1.0, 1.2],
            ),
            &[0.0, 1.0, 2.5, 4.0],
            1.5,
            1,
            false,
        ),
        (
            "quarters of an ellipse",
            weighted(
                spans(2, &oval, &quarters),
                &[1.0, half, 1.0, half, 1.0, half, 1.0, half, 1.0],
            ),
            &[0.0, 1.0, 2.0, 3.0, 4.0],
            2.0,
            4,
            true,
        ),
        (
            "half of it",
            weighted(
                spans(2, &oval, &quarters),
                &[1.0, half, 1.0, half, 1.0, half, 1.0, half, 1.0],
            ),
            &[0.5, 1.0, 2.0, 2.75],
            2.0,
            3,
            false,
        ),
    ];
    for (k, (what, spline, stops, radius, walls, closed)) in rows.into_iter().enumerate() {
        let last = stops[stops.len() - 1];
        let at = |t: f64| spline.at(if closed { t.rem_euclid(last) } else { t });
        let back: Vec<f64> = stops.iter().rev().copied().collect();
        for (stops, inner, k) in [
            (stops, None, k),
            (stops, Some(0.5 * radius), k + 1),
            (&back[..], Some(0.5 * radius), k + 2),
        ] {
            if closed && stops[0] > 0.0 {
                // A trim down it from its end to its start is the same place.
                continue;
            }
            let (place, unit) = lies(k);
            let path = Path {
                at: &at,
                stops,
                closed,
                place,
                unit,
            };
            let faces = Faces {
                walls: walls * if inner.is_some() { 2 } else { 1 },
                caps: if closed { 0 } else { 2 },
            };
            let radii = (radius, inner);
            let span = [stops[0], stops[stops.len() - 1]];
            let text = along(&spline, span, radii, place, unit);
            tube(
                &text,
                &path,
                radii,
                faces,
                &format!("{what}, {stops:?}, {radii:?}"),
            );
        }
    }
}

/// A line, an arc and a line in one spline: its spans that are straight have cylinders, whatever weights
/// the others have, and the one that is an arc has a torus.
#[test]
fn a_filleted_line_in_one_spline() {
    let points = [
        [0.0; 3],
        [10.0, 0.0, 0.0],
        [20.0, 0.0, 0.0],
        [28.0, 0.0, 0.0],
        [28.0, 8.0, 0.0],
        [28.0, 13.0, 0.0],
        [28.0, 18.0, 0.0],
    ];
    let fillet = weighted(
        spans(2, &points, &[(0.0, 3), (1.0, 2), (2.0, 2), (3.0, 3)]),
        &[1.0, 1.0, 1.0, 0.5_f64.sqrt(), 1.0, 1.0, 1.0],
    );
    for (k, radii) in [(0, (3.0, None)), (1, (3.0, Some(2.0)))] {
        let (place, unit) = lies(k);
        let path = Path {
            at: &|t| fillet.at(t),
            stops: &[0.0, 1.0, 2.0, 3.0],
            closed: false,
            place,
            unit,
        };
        let sides = if radii.1.is_some() { 2 } else { 1 };
        let faces = Faces {
            walls: 3 * sides,
            caps: 2,
        };
        let text = along(&fillet, [0.0, 3.0], radii, place, unit);
        let body = tube(&text, &path, radii, faces, "a fillet");
        let count = |is: fn(&Face<'_, _>) -> bool| body.faces().filter(is).count();
        assert_eq!(
            count(|f| matches!(f.surface(), Surface::Cylinder(_))),
            2 * sides
        );
        assert_eq!(count(|f| matches!(f.surface(), Surface::Torus(_))), sides);
        // 30 of lines and a quarter of a circle of radius 8.
        near(
            path.length() / unit.mm(),
            30.0 + 4.0 * PI,
            50.0,
            "its length",
        );
    }
}

/// What rounded numbers leave between two curves is taken out, and how far that moves the solid is told; a
/// gap that is more than the file says its points may be off by is one, and a kink is a corner. Here the
/// second line starts `aside` from the end of a cubic and goes `off` another way than that.
#[test]
fn a_joint_of_rounded_numbers() {
    let joint = |aside: f64, off: f64| Chain {
        what: "a joint",
        parts: vec![
            (
                joins(
                    [0.0; 3],
                    [12.0, 0.0, 0.0],
                    [20.0, 12.0, 0.0],
                    [0.0, 8.0, 0.0],
                ),
                true,
            ),
            (
                Part::Line(
                    [20.0 + aside, 12.0, 0.0],
                    [20.0 + aside + 20.0 * off, 32.0, 0.0],
                ),
                true,
            ),
        ],
        closed: false,
    };
    let radii = (3.0, Some(1.0));
    let text = |aside, off| {
        within(
            &joint(aside, off).text([0.0, 2.0], radii, PLAIN, Unit::Mm),
            Some(1e-3),
        )
    };
    for (aside, off) in [(4e-5, 0.0), (0.0, 1e-5), (-2e-5, 1.5e-5), (3e-10, 1e-10)] {
        let got = read(&text(aside, off));
        let [b] = &got.built[..] else {
            panic!("{aside} {off}: {:?}", got.unbuilt)
        };
        assert!(b.findings.is_clean(), "{aside} {off}: {:?}", b.findings);
        assert_eq!(b.body.faces().count(), 6);
        let [Note::DirectrixMoved { solid: 40, by }] = b.notes[..] else {
            panic!("{aside} {off}: {:?}", b.notes)
        };
        // The end of the line goes by both, and the disc there leans.
        let far = aside.abs().max((aside + 20.0 * off).abs());
        assert!(
            by >= far && by <= aside.abs() + 24.0 * off + 1e-5,
            "{aside} {off}: {by} {far}"
        );
        // The solid is off by no more than that all over.
        let path = joint(aside, off);
        let path = Path {
            at: &|t| path.at(t),
            stops: &[0.0, 1.0, 2.0],
            closed: false,
            place: PLAIN,
            unit: Unit::Mm,
        };
        let (length, volume) = (path.length(), measure(&b.body).volume);
        let walls = TAU * 4.0 * length + TAU * 8.0;
        assert!(
            (volume - 8.0 * PI * length).abs() <= walls * by,
            "{aside} {off}: {volume}"
        );
    }
    let why = why_not(&text(2e-3, 0.0));
    let BuildError::Solid { cause, .. } = &why else {
        panic!("{why:?}")
    };
    let MakeError::Refused(Refusal::Path(FrameError::Gap { index: 1, gap })) = **cause else {
        panic!("{cause:?}")
    };
    near(gap, 2e-3, 2e-3, "the gap");
    let why = why_not(&text(0.0, 1e-3));
    let BuildError::Directrix {
        cause: DirectrixFault::Corner(angle),
        ..
    } = why
    else {
        panic!("{why:?}")
    };
    near(angle, atan2(1e-3, 1.0), 1e-3, "the corner");
}

/// A free curve and then arcs of `radius` one after another about the same axis, each of one of `turns`.
/// Each starts `back` before the end of the one before, and goes on by `lean` off the way of that.
fn many_arcs(radius: f64, turns: &[f64], [back, lean]: [f64; 2]) -> Chain {
    let start = one_span(
        2,
        &[[radius, -2.0, 0.2], [radius, -1.0, 0.0], [radius, 0.0, 0.0]],
    );
    let mut parts = vec![(Part::Free(start), true)];
    let (mut end, mut at) = ([radius, 0.0, 0.0], 0.0);
    for &turn in turns {
        let (s, c) = fmath::sin_cos(at);
        let way = [-s, c, 0.0];
        let from = std::array::from_fn(|i| end[i] - way[i] * back);
        let arc = bend(from, way, [-c, -s, 0.0], radius, turn);
        let last = arc.at(1.0)[0];
        end = [last.x, last.y, last.z];
        at += turn + lean;
        parts.push((arc, true));
    }
    Chain {
        what: "many arcs",
        parts,
        closed: false,
    }
}

/// What each of many joints leaves is far less than the zone, and together it is too much to be taken out.
/// Beside a bend hardly wider than the disc it is more than the disc goes forward, so sections of two arcs
/// meet: there is no solid, either way along. So it is where the arcs are all as long, and where a short one
/// between two long ones has both steps on it: the long ones go forward by enough, but not there. Without the
/// steps there is a solid, and with them where the disc has room.
#[test]
fn what_many_joints_leave_adds_up() {
    let text = |chain: &Chain, radius: f64, up: bool| {
        let all = [0.0, chain.len()];
        let span = if up { all } else { [all[1], all[0]] };
        chain.text(span, (radius, None), PLAIN, Unit::Mm)
    };
    let leaning = |lean| many_arcs(1.00002, &[0.05; 14], [0.0, lean]);
    let stepping = |back| many_arcs(1.00004, &[0.03; 60], [back, 0.0]);
    let uneven = |back| {
        let mut turns = [0.32; 9];
        turns[1] = 0.01;
        many_arcs(1.0001, &turns, [back, 0.0])
    };
    let wide = many_arcs(1.0, &[0.1; 40], [2e-7, 6e-7]);
    for up in [true, false] {
        for (bend, chain) in [
            (1.00002, leaning(3e-6)),
            (1.00004, stepping(2e-6)),
            (1.0001, uneven(2e-6)),
        ] {
            fold_undecided(&text(&chain, 1.0, up), bend, "many joints");
        }
        for (chain, radius) in [
            (&leaning(0.0), 1.0),
            (&stepping(0.0), 1.0),
            (&uneven(0.0), 1.0),
            (&wide, 0.5),
        ] {
            let got = read(&text(chain, radius, up));
            let [b] = &got.built[..] else {
                panic!("{radius} {up}: {:?}", got.unbuilt)
            };
            assert!(b.findings.is_clean(), "{radius} {up}: {:?}", b.findings);
            assert_eq!(b.body.faces().count(), chain.parts.len() + 2);
        }
    }
}

/// The tightest bend is the one that tells, on a free curve, an ellipse or an arc between others, and it is
/// told at that curve. Just past it the disc is refused, and a little short of it built.
#[test]
fn the_tightest_of_several_bends() {
    let zone = Document::default().resolution().zone().mm();
    let hook = |radius: f64| Chain {
        what: "a hook",
        parts: vec![
            // Its least radius of curvature is 6 · 6 / 10 = 3.6, a quarter of the way.
            (
                Part::Round {
                    at: [0.0; 3],
                    x: X,
                    y: Y,
                    axes: [10.0, 6.0],
                    span: [-FRAC_PI_2, FRAC_PI_2],
                },
                true,
            ),
            (Part::Line([0.0, 6.0, 0.0], [-30.0, 6.0, 0.0]), true),
            (
                bend([-30.0, 6.0, 0.0], [-1.0, 0.0, 0.0], Z, radius, FRAC_PI_2),
                true,
            ),
        ],
        closed: false,
    };
    for (arc, least) in [(3.0, 3.0), (8.0, 3.6)] {
        let hook = hook(arc);
        let kinds = [2, 1, 1];
        let [walls, straight, bent] = [kinds[0] + 1, kinds[1], kinds[2]];
        hook.check(
            0,
            [0.0, 3.0],
            (least - PROVED, Some(1.0)),
            [walls, straight, bent],
        );
        let text = |radius: f64| hook.text([0.0, 3.0], (radius, Some(1.0)), PLAIN, Unit::Mm);
        for radius in [least - 0.9 * zone, least, least + 0.5] {
            let why = why_not(&text(radius));
            let BuildError::Directrix {
                cause: DirectrixFault::Tight(told),
                ..
            } = why
            else {
                panic!("{arc} {radius}: {why:?}")
            };
            // The first of them that is too tight is told.
            let first = if radius > 3.6 - zone { 3.6 } else { least };
            near(told, first, first, "the bend");
        }
        if least > 3.5 {
            fold_undecided(&text(least - 1.1 * zone), least, "next to the bend");
        }
    }
}

/// A line that comes back beside the one before by a bend of more than half a turn: 4 apart where they are
/// the nearest. A disc that is thinner is built, and one that is not is refused for that.
#[test]
fn a_hairpin_that_meets_itself() {
    let hairpin = Chain {
        what: "a hairpin",
        parts: vec![
            (Part::Line([0.0; 3], [40.0, 0.0, 0.0]), true),
            (
                joins(
                    [40.0, 0.0, 0.0],
                    [20.0, 0.0, 0.0],
                    [40.0, 12.0, 0.0],
                    [-20.0, -4.0, 0.0],
                ),
                true,
            ),
            (Part::Line([40.0, 12.0, 0.0], [0.0, 4.0, 0.0]), true),
        ],
        closed: false,
    };
    hairpin.check(2, [0.0, 3.0], (1.8, Some(1.0)), [3, 2, 0]);
    let why = why_not(&hairpin.text([0.0, 3.0], (2.2, Some(1.0)), PLAIN, Unit::Mm));
    let BuildError::Solid { cause, .. } = &why else {
        panic!("{why:?}")
    };
    let met = matches!(**cause, MakeError::Refused(Refusal::MeetsItself { .. }));
    assert!(met, "{why:?}");
}

/// The work of a path of several curves is told apart from a wall that is not near enough.
#[test]
fn a_pipe_tells_its_work() {
    let text = pipe().text([0.0, 5.0], (3.0, Some(2.0)), PLAIN, Unit::Mm);
    tells_its_work(&text, "a pipe");
}
