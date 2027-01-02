// Written for solidcorex. Apache-2.0.
//! Discs along free paths, each held against the tube itself. What that is comes from the path's own
//! formula alone: its length is an integral of its speed, and the distance of a wall is that to the
//! nearest point of the path.

use scx_brep::{EdgeShape, Face, FaceSide};
use scx_curve::Curve;
use scx_curve::arcs::Arcs;
use scx_make::{MakeError, Refusal};
use scx_num::fmath;
use scx_num::vector2d::Point2;
use scx_nurbs::Approach;
use scx_nurbs_surface::ParamAxis;
use scx_surface::Surface;

use super::*;

/// A path as the test knows it: where it is at a parameter and how it goes on there, in the frame of
/// a place and the unit of the file.
pub(super) struct Path<'a> {
    pub(super) at: &'a dyn Fn(f64) -> [Vec3; 2],
    /// Where the disc starts, ends, and is where the path is less smooth: up or down.
    pub(super) stops: &'a [f64],
    /// Whether it ends where it starts; then `at` goes on past both.
    pub(super) closed: bool,
    pub(super) place: Place,
    pub(super) unit: Unit,
}

impl Path<'_> {
    /// The place on it in millimetres, and the way the disc faces there.
    fn world(&self, t: f64) -> (Point3, Vec3) {
        let [p, _] = (self.at)(t);
        // Where it starts or ends at a corner it goes as the part before or after that does.
        let (first, last) = (self.stops[0], self.stops[self.stops.len() - 1]);
        let own = t.clamp(first.min(last) + 1e-13, first.max(last) - 1e-13);
        let [_, d] = (self.at)(if self.closed { t } else { own });
        let p = self.place.point(p.to_array()).map(|x| x * self.unit.mm());
        let d = Vec3::from(self.place.direction(d.to_array()));
        let up = first < last;
        let d = d.normalized().unwrap().as_vec();
        (Point3::from(p), if up { d } else { -d })
    }

    /// Its length in millimetres, by Simpson's rule on its speed.
    pub(super) fn length(&self) -> f64 {
        let n = 1 << 12;
        let speed = |t| (self.at)(t)[1].length();
        let of = |a: f64, b: f64| {
            let h = (b - a) / f64::from(n);
            // Where the speed steps at an end it is that of this part.
            let own = |t: f64| speed(t.clamp(a.min(b) + 1e-13, a.max(b) - 1e-13));
            let one = |i: i32| {
                let t = a + h * f64::from(i);
                (own(t) + 4.0 * own(t + 0.5 * h) + own(t + h)) * h / 6.0
            };
            (0..n).map(one).sum::<f64>().abs()
        };
        let parts = self.stops.windows(2).map(|w| of(w[0], w[1]));
        parts.sum::<f64>() * self.unit.mm()
    }

    /// Many places on it, with their parameters.
    fn many(&self) -> Vec<(f64, Point3)> {
        let n = 600;
        let of = |w: &[f64]| {
            let (a, b) = (w[0], w[1]);
            let at = move |i: i32| a + (b - a) * f64::from(i) / f64::from(n);
            (0..=n).map(at).collect::<Vec<_>>()
        };
        let mut all: Vec<f64> = self.stops.windows(2).flat_map(of).collect();
        all.dedup();
        if self.closed {
            let (first, last) = (all[0], all[all.len() - 1]);
            let step = (last - first) * 1e-3;
            all.insert(0, first - step);
            all.push(last + step);
        }
        all.into_iter().map(|t| (t, self.world(t).0)).collect()
    }

    /// The point of the path nearest to `p`, from the nearest of `many` on: where the way there is
    /// square to the path, or an end of it.
    fn nearest(&self, p: Point3, many: &[(f64, Point3)]) -> Point3 {
        let far = |q: Point3| p.distance(q);
        // Those past the ends of a closed one are there only to look between.
        let past = usize::from(self.closed);
        let best = (past..many.len() - past)
            .min_by(|a, b| far(many[*a].1).total_cmp(&far(many[*b].1)))
            .unwrap();
        let side = |t: f64| {
            let (q, d) = self.world(t);
            (p - q).dot(d)
        };
        let mut lo = many[best.saturating_sub(1)].0;
        let mut hi = many[(best + 1).min(many.len() - 1)].0;
        for _ in 0..60 {
            let mid = f64::midpoint(lo, hi);
            if side(mid) > 0.0 { lo = mid } else { hi = mid }
        }
        self.world(f64::midpoint(lo, hi)).0
    }
}

/// Where the shape in the row `k` of a test is and what the file's unit is: each way in turn.
pub(super) fn lies(k: usize) -> (Place, Unit) {
    let all = [(PLAIN, Unit::Mm), (TURNED, Unit::Inch), (TURNED, Unit::Mm)];
    all[k % all.len()]
}

/// How many walls and caps a solid has.
#[derive(Clone, Copy)]
pub(super) struct Faces {
    pub(super) walls: usize,
    pub(super) caps: usize,
}

/// The way out of the solid at `uv` on `f`.
fn outward(f: Face<'_, scx_brep::Finished>, body: &Brep, uv: Point2) -> Vec3 {
    let normal = f.surface().normal(uv, [Approach::Above; 2]).unwrap();
    let front = f.shell(FaceSide::Front).region().id() == body.outside().id();
    normal.as_vec() * if front { 1.0 } else { -1.0 }
}

/// The one solid of `text`, a disc or ring of `radii` (in the file's unit) along `path`: sound, of the
/// size that the integral gives, with each wall no farther from the tube than the note says and the
/// caps where the path ends. In inches it is written too, and comes back as it is.
pub(super) fn tube(text: &str, path: &Path<'_>, radii: Radii, faces: Faces, what: &str) -> Brep {
    let mm = path.unit.mm();
    let got = read(text);
    assert!(got.unbuilt.is_empty(), "{what}: {:?}", got.unbuilt);
    let [b] = got.built.as_slice() else {
        panic!("{what}: {} bodies", got.built.len())
    };
    let body = &b.body;
    assert_eq!(b.findings.class, scx_check::Class::Solid, "{what}");
    assert!(b.findings.list.is_empty(), "{what}: {:?}", b.findings);
    let full = run(|cx| check(body, cx, Scope::Full)).unwrap();
    assert!(full.list.is_empty(), "{what}: {full:?}");
    assert!(full.undecided.is_empty(), "{what}: {full:?}");
    let [Note::DirectrixMoved { solid: 40, by }] = b.notes[..] else {
        panic!("{what}: {:?}", b.notes)
    };
    let zone = Document::default().resolution().zone().mm();
    assert!(by > 0.0 && by <= zone, "{what}: {by}");

    let (outer, inner) = (radii.0 * mm, radii.1.map(|r| r * mm));
    let hole = inner.unwrap_or(0.0);
    let length = path.length();
    let section = PI * (outer * outer - hole * hole);
    let walls = TAU * (outer + hole) * length;
    let caps = section * f64::from(u32::try_from(faces.caps).unwrap());
    let m = measure(body);
    // No more than a wall that is off by so much all over, one way.
    let off = (m.volume - section * length).abs();
    assert!(
        off <= walls * by,
        "{what}: {} for {}",
        m.volume,
        section * length
    );
    let off = (m.area - walls - caps).abs() / walls;
    assert!(off < 1e-6, "{what}: {} for {}", m.area, walls + caps);

    let flat = |f: &Face<'_, _>| matches!(f.surface(), Surface::Plane(_));
    let (flats, rounds): (Vec<_>, Vec<_>) = body.faces().partition(flat);
    let count = (rounds.len(), flats.len());
    assert_eq!(count, (faces.walls, faces.caps), "{what}");
    let many = path.many();
    for f in rounds {
        wall(f, body, path, &many, (outer, inner), by, what);
    }
    if faces.caps > 0 {
        let [start, .., end] = path.stops else {
            panic!("{what}")
        };
        let (from, along) = path.world(*start);
        let (to, on) = path.world(*end);
        for (at, out) in [(from, -along), (to, on)] {
            let is = |f: &&Face<'_, _>| {
                let Surface::Plane(p) = f.surface() else {
                    return false;
                };
                let way = outward(**f, body, Point2::new(0.0, 0.0));
                // Another cap may be in the same plane.
                let about = |c: &Curve| match c {
                    Curve::Circle(c) => c.frame().origin().distance(at) < 1e-6 * mm,
                    _ => false,
                };
                let mut edges = f.uses().map(|u| u.edge());
                let here = edges
                    .any(|e| matches!(e.shape(), EdgeShape::Curve { curve, .. } if about(curve)));
                let off = (at - p.frame().origin()).dot(out).abs();
                here && way.dot(out) > 1.0 - 1e-12 && off < 1e-9 * mm
            };
            let cap = flats.iter().find(is);
            let cap = cap.unwrap_or_else(|| panic!("{what}: no cap at {at:?}"));
            let mut round: Vec<f64> = Vec::new();
            for u in cap.uses() {
                let edge = u.edge();
                let EdgeShape::Curve { curve, .. } = edge.shape() else {
                    panic!("{what}")
                };
                let Curve::Circle(c) = curve else {
                    panic!("{what}: {curve:?}")
                };
                assert!(c.frame().origin().distance(at) < 1e-9 * mm, "{what}");
                round.push(c.radius().mm());
            }
            round.sort_by(f64::total_cmp);
            let known: Vec<f64> = inner.into_iter().chain([outer]).collect();
            assert_eq!(round.len(), known.len(), "{what}");
            for (got, want) in round.into_iter().zip(known) {
                near(got, want, want, what);
            }
        }
    }
    if matches!(path.unit, Unit::Inch) {
        comes_back(body, faces.walls + faces.caps, what);
    }
    b.body.clone()
}

/// Holds one wall against the tube, at its stations and between them, and which way its material is.
fn wall(
    f: Face<'_, scx_brep::Finished>,
    body: &Brep,
    path: &Path<'_>,
    many: &[(f64, Point3)],
    (outer, inner): Radii,
    by: f64,
    what: &str,
) {
    let s = f.surface();
    // The centres of the circles at its two ends.
    let ends = || {
        let mut ends: Vec<(Point3, f64)> = Vec::new();
        for u in f.uses() {
            if let EdgeShape::Curve { curve, interval } = u.edge().shape()
                && let Curve::Circle(c) = curve
                && [Some(outer), inner].contains(&Some(c.radius().mm()))
            {
                // Both arcs of a split joint still make up exactly one rim.
                let centre = c.frame().origin();
                if let Some((_, turn)) = ends.iter_mut().find(|(p, _)| *p == centre) {
                    *turn += interval.length();
                } else {
                    ends.push((centre, interval.length()));
                }
            }
        }
        let &[(a, first), (b, last)] = &ends[..] else {
            panic!("{what}: {ends:?}")
        };
        near(first, TAU, TAU, what);
        near(last, TAU, TAU, what);
        [a, b]
    };
    let parts = [0.0, 0.17, 0.5, 0.83, 1.0];
    let round = |u: i32| (f64::from(u) + 0.3) / 8.0;
    // A turn on a cylinder or a torus takes one of its parameter, by quarters.
    let turn = |angle: f64| Arcs::turn(1.0).parameter(angle);
    let places: Vec<[Point2; 8]> = match s {
        Surface::Nurbs(n) => {
            let knots = n.knots(ParamAxis::V).to_vec();
            let of = |k: &[f64]| [0.0, 0.21, 0.5, 0.79].map(|by| k[0] + (k[1] - k[0]) * by);
            let mut at: Vec<f64> = knots
                .windows(2)
                .filter(|k| k[0] < k[1])
                .flat_map(of)
                .collect();
            at.push(knots[knots.len() - 1]);
            let ring =
                |v: f64| std::array::from_fn(|u| Point2::new(round(u.try_into().unwrap()), v));
            at.into_iter().map(ring).collect()
        }
        Surface::Cylinder(c) => {
            let up = |p: Point3| (p - c.frame().origin()).dot(c.frame().z().as_vec());
            let [a, b] = ends().map(up);
            let ring = |part: f64| {
                let v = a + (b - a) * part;
                std::array::from_fn(|u| Point2::new(turn(round(u.try_into().unwrap()) * TAU), v))
            };
            parts.map(ring).into()
        }
        Surface::Torus(t) => {
            let frame = t.frame();
            let on = |p: Point3| {
                let out = p - frame.origin();
                atan2(out.dot(frame.y().as_vec()), out.dot(frame.x().as_vec()))
            };
            let [a, b] = ends().map(on);
            // Of the two ways round the one that the path is on.
            let far = |a: f64, b: f64| {
                let middle = a + 0.5 * (b - a).rem_euclid(TAU);
                let (s, c) = fmath::sin_cos(middle);
                let out = frame.x().as_vec() * c + frame.y().as_vec() * s;
                let p = frame.origin() + out * t.major().mm();
                p.distance(path.nearest(p, many))
            };
            let [a, b] = if far(a, b) < far(b, a) {
                [a, b]
            } else {
                [b, a]
            };
            let ring = |part: f64| {
                let u = a + (b - a).rem_euclid(TAU) * part;
                std::array::from_fn(|v| {
                    Point2::new(turn(u), turn(round(v.try_into().unwrap()) * TAU))
                })
            };
            parts.map(ring).into()
        }
        s => panic!("{what}: {s:?}"),
    };
    let mut radius = None;
    for ring in places {
        for uv in ring {
            let p = s.point(uv);
            let out = p - path.nearest(p, many);
            let nearer = |r: f64| (out.length() - r).abs();
            let r = *radius.get_or_insert_with(|| {
                let hole = inner.filter(|r| nearer(*r) < nearer(outer));
                hole.unwrap_or(outer)
            });
            // What the points of the test are rounded by.
            let more = 1e-12 * (p - Point3::ORIGIN).length();
            assert!(
                nearer(r) <= by + more,
                "{what}: {uv:?} off by {}",
                nearer(r)
            );
            let facing = outward(f, body, uv).dot(out) / r;
            let want = if r == outer { 1.0 } else { -1.0 };
            // Where the disc almost reaches the centre of a bend the wall hardly goes on, and the way it
            // faces is told by what it is off by as well.
            assert!((facing - want).abs() < 1e-2, "{what}: {uv:?} {facing}");
        }
    }
}

/// The point at `t` of the ellipse about the origin with the axes `[a, b]`, and how it goes on.
fn on_ellipse([a, b]: [f64; 2], t: f64) -> [Vec3; 2] {
    let (s, c) = (sin(t), cos(t));
    [Vec3::new(a * c, b * s, 0.0), Vec3::new(-a * s, b * c, 0.0)]
}

/// A disc of `radii` along a part of an ellipse, from the first of `span` to the last. Down, the file
/// has a curve that is trimmed the other way round.
fn part_of_ellipse(
    [a, b]: [f64; 2],
    [from, to]: [f64; 2],
    radii: Radii,
    place: Place,
    unit: Unit,
) -> String {
    let mut d = Drawing::new(place);
    let frame = d.frame([0.0; 3], X, Y);
    let path = d.add(&format!("ELLIPSE('',#{frame},{a:?},{b:?})"));
    let (path, span) = if from < to {
        (path, [from, to])
    } else {
        (d.trimmed(path, from, to), [0.0, from - to])
    };
    part(
        unit,
        "#40",
        &(place.records() + &d.disc(40, path, radii, span)),
    )
}

/// Parts of an ellipse, short ones and all but a slit, over each end of its axes, run up and down.
#[test]
fn a_part_of_an_ellipse() {
    let axes = [10.0, 6.0];
    let rows = [
        ([0.3, 1.2], 2.0),
        ([-0.5, 2.0], 1.0),
        ([1.0, 4.5], 3.0),
        ([4.5, 1.0], 3.0),
        ([5.5, 8.0], 2.5),
        ([0.02, TAU - 0.02], 2.0),
        ([PI - 0.01, 0.01 - PI], 3.5),
    ];
    for (k, (span, r)) in rows.into_iter().enumerate() {
        let (place, unit) = lies(k);
        let path = Path {
            at: &|t| on_ellipse(axes, t),
            stops: &span,
            closed: false,
            place,
            unit,
        };
        let text = part_of_ellipse(axes, span, (r, None), place, unit);
        let what = format!("{span:?}, {r}, {place:?}, {unit:?}");
        tube(&text, &path, (r, None), Faces { walls: 1, caps: 2 }, &what);
    }
}

/// A spline, in the order that a file has it: worth so much at a parameter by the recursion for its
/// basis functions, which is not how the kernel has it.
pub(super) struct Spline {
    pub(super) degree: usize,
    pub(super) points: Vec<[f64; 3]>,
    pub(super) knots: Vec<f64>,
    /// None where they are all one.
    pub(super) weights: Vec<f64>,
}

impl Spline {
    fn basis(&self, i: usize, degree: usize, t: f64) -> f64 {
        let u = &self.knots;
        if degree == 0 {
            let last = u[u.len() - 1];
            // The end is on the last span that is one.
            let on = u[i] <= t && t < u[i + 1] || t >= last && u[i] < u[i + 1] && u[i + 1] == last;
            // Before the start it goes on as the first one.
            let before = t < u[0] && u[i] == u[0] && u[i] < u[i + 1];
            return f64::from(u8::from(on || before));
        }
        let part = |from: f64, to: f64, of: f64| {
            if from < to {
                (t - from) / (to - from) * of
            } else {
                0.0
            }
        };
        let down = u[i + degree + 1] - t;
        let wide = u[i + degree + 1] - u[i + 1];
        part(u[i], u[i + degree], self.basis(i, degree - 1, t))
            + if wide > 0.0 {
                down / wide * self.basis(i + 1, degree - 1, t)
            } else {
                0.0
            }
    }

    pub(super) fn at(&self, t: f64) -> [Vec3; 2] {
        let whole = self.sum(t, |i| Vec3::from(self.points[i]) * self.weight(i));
        if self.weights.is_empty() {
            return whole;
        }
        let [w, dw] = self
            .sum(t, |i| Vec3::new(self.weight(i), 0.0, 0.0))
            .map(|w| w.x);
        let p = whole[0] / w;
        [p, (whole[1] - p * dw) / w]
    }

    fn weight(&self, i: usize) -> f64 {
        self.weights.get(i).copied().unwrap_or(1.0)
    }

    /// The sum of its base functions times `of` each, and how that goes on.
    fn sum(&self, t: f64, of: impl Fn(usize) -> Vec3) -> [Vec3; 2] {
        let (p, u) = (self.degree, &self.knots);
        let mut out = [Vec3::ZERO; 2];
        for i in 0..self.points.len() {
            let point = of(i);
            out[0] += point * self.basis(i, p, t);
            let slope = |k: usize| {
                let wide = u[k + p] - u[k];
                if wide > 0.0 {
                    self.basis(k, p - 1, t) / wide
                } else {
                    0.0
                }
            };
            let degree = f64::from(u32::try_from(p).unwrap());
            out[1] += point * (degree * (slope(i) - slope(i + 1)));
        }
        out
    }

    /// The curve of a file.
    pub(super) fn draw(&self, d: &mut Drawing) -> u64 {
        let mut knots: Vec<(f64, usize)> = Vec::new();
        for &k in &self.knots {
            match knots.last_mut() {
                Some((at, times)) if *at == k => *times += 1,
                _ => knots.push((k, 1)),
            }
        }
        let text = |v: Vec<String>| v.join(",");
        let times = text(knots.iter().map(|k| k.1.to_string()).collect());
        let at = text(knots.iter().map(|k| format!("{:?}", k.0)).collect());
        let points = d.list(&self.points);
        if !self.weights.is_empty() {
            let weights = text(self.weights.iter().map(|w| format!("{w:?}")).collect());
            return d.add(&format!(
                "(BOUNDED_CURVE()B_SPLINE_CURVE({},({points}),.UNSPECIFIED.,.F.,.F.)\
                 B_SPLINE_CURVE_WITH_KNOTS(({times}),({at}),.UNSPECIFIED.)CURVE()\
                 GEOMETRIC_REPRESENTATION_ITEM()RATIONAL_B_SPLINE_CURVE(({weights}))\
                 REPRESENTATION_ITEM(''))",
                self.degree
            ));
        }
        d.add(&format!(
            "B_SPLINE_CURVE_WITH_KNOTS('',{},({points}),.UNSPECIFIED.,.F.,.F.,({times}),({at}),.UNSPECIFIED.)",
            self.degree
        ))
    }
}

/// A disc of `radii` along a spline from the first of `span` to the last, which may be down it.
pub(super) fn along(
    spline: &Spline,
    [from, to]: [f64; 2],
    radii: Radii,
    place: Place,
    unit: Unit,
) -> String {
    let mut d = Drawing::new(place);
    let path = spline.draw(&mut d);
    let (path, span) = if from < to {
        (path, [from, to])
    } else {
        (d.trimmed(path, from, to), [0.0, from - to])
    };
    part(
        unit,
        "#40",
        &(place.records() + &d.disc(40, path, radii, span)),
    )
}

/// A ring all round an ellipse is two walls and no cap, wherever its seam is and whichever way the
/// ellipse goes.
#[test]
fn a_ring_round_an_ellipse() {
    let rows = [
        ([10.0, 6.0], 0.0, (2.0, 1.0)),
        ([10.0, 6.0], 0.7, (3.5, 0.5)),
        ([6.0, 10.0], -2.0, (2.0, 1.99)),
        ([7.0, 6.9], FRAC_PI_2, (1.0, 0.01)),
    ];
    for (k, (axes, seam, radii)) in rows.into_iter().enumerate() {
        let (place, unit) = lies(k);
        let radii = (radii.0, Some(radii.1));
        let span = [seam, seam + TAU];
        let path = Path {
            at: &|t| on_ellipse(axes, t),
            stops: &span,
            closed: true,
            place,
            unit,
        };
        let text = part_of_ellipse(axes, span, radii, place, unit);
        let what = format!("{axes:?} from {seam}, {radii:?}, {place:?}, {unit:?}");
        tube(&text, &path, radii, Faces { walls: 2, caps: 0 }, &what);
    }
}

/// A spline of one span between the knots 2 and 6.
pub(super) fn one_span(degree: usize, points: &[[f64; 3]]) -> Spline {
    let ends = |k: f64| std::iter::repeat_n(k, degree + 1);
    Spline {
        degree,
        points: points.to_vec(),
        knots: ends(2.0).chain(ends(6.0)).collect(),
        weights: Vec::new(),
    }
}

/// A spline that is straight, evenly or not, is swept along as a line: its walls are cylinders. The disc
/// along one of those the fitted wall of a parabola is made for.
#[test]
fn a_straight_spline() {
    let far = [12.0, 5.0, 0.0];
    let [even, near] = [0.5, 0.2].map(|part| far.map(|x| x * part));
    let cubic = [[0.0; 3], even, near, far];
    let cubic = one_span(3, &[cubic[0], cubic[2], cubic[1], cubic[3]]);
    let line = |of: &[[f64; 3]]| one_span(2, of);
    let rows = [
        (line(&[[0.0; 3], even, far]), Some(0.5)),
        (line(&[[0.0; 3], near, far]), Some(0.5)),
        (cubic, Some(1.5)),
        (line(&[[0.0; 3], even, far]), None),
        (line(&[[0.0; 3], near, far]), None),
    ];
    for (k, (spline, inner)) in rows.into_iter().enumerate() {
        let (place, unit) = lies(k);
        let radii = (2.0, inner);
        let span = [2.0, 6.0];
        let path = Path {
            at: &|t| spline.at(t),
            stops: &span,
            closed: false,
            place,
            unit,
        };
        let walls = if inner.is_some() { 2 } else { 1 };
        let text = along(&spline, span, radii, place, unit);
        let what = format!("straight {k}");
        let body = tube(&text, &path, radii, Faces { walls, caps: 2 }, &what);
        let round = |f: &Face<'_, _>| matches!(f.surface(), Surface::Cylinder(_));
        assert!(
            inner.is_none() || body.faces().filter(round).count() == 2,
            "{what}"
        );
    }
}

/// Bends the most between its ends.
const BOW: [[f64; 3]; 3] = [[0.0; 3], [10.0, 0.0, 0.0], [10.0, 10.0, 0.0]];

/// Leaves its plane.
const CLIMBS: [[f64; 3]; 4] = [
    [0.0; 3],
    [10.0, 0.0, 0.0],
    [10.0, 10.0, 2.0],
    [0.0, 12.0, 12.0],
];

/// A ring along a part of an ellipse, a parabola and a cubic is two walls and two caps with a hole.
#[test]
fn a_ring_with_two_ends() {
    let ends = Faces { walls: 2, caps: 2 };
    let axes = [10.0, 6.0];
    let rows = [([0.4, 5.9], (3.5, 2.5)), ([2.0, -1.0], (2.0, 0.1))];
    for (k, (span, radii)) in rows.into_iter().enumerate() {
        let (place, unit) = lies(k);
        let radii = (radii.0, Some(radii.1));
        let path = Path {
            at: &|t| on_ellipse(axes, t),
            stops: &span,
            closed: false,
            place,
            unit,
        };
        let text = part_of_ellipse(axes, span, radii, place, unit);
        let what = format!("ellipse {span:?}, {radii:?}, {place:?}, {unit:?}");
        tube(&text, &path, radii, ends, &what);
    }
    let bow = one_span(2, &BOW);
    // It has its vertex past one end.
    let slope = one_span(2, &[[0.0; 3], [5.0, 1.0, 0.0], [12.0, 12.0, 0.0]]);
    let both = one_span(3, &cubic::INFLECTION);
    let climbs = one_span(3, &CLIMBS);
    let arch = [[0.0; 3], [4.0, 0.0, 0.0], [8.0, 4.0, 0.0], [8.0, 12.0, 0.0]];
    let arch = one_span(3, &arch);
    let rows = [
        ("a bow", &bow, [2.0, 6.0], (3.0, 2.0)),
        ("a bow, down", &bow, [6.0, 2.0], (3.4, 0.2)),
        ("a part of a bow", &bow, [2.5, 4.75], (1.0, 0.5)),
        ("a slope", &slope, [2.0, 6.0], (1.0, 0.75)),
        ("both ways", &both, [2.0, 6.0], (3.0, 2.99)),
        ("a part, down", &both, [5.1, 3.0], (2.0, 1.0)),
        ("climbs", &climbs, [2.0, 6.0], (2.0, 1.5)),
        ("climbs, a part", &climbs, [2.2, 5.0], (2.0, 0.5)),
        ("an arch", &arch, [2.0, 6.0], (5.0, 4.0)),
    ];
    for (k, (what, spline, span, radii)) in rows.into_iter().enumerate() {
        let (place, unit) = lies(k);
        let radii = (radii.0, Some(radii.1));
        let path = Path {
            at: &|t| spline.at(t),
            stops: &span,
            closed: false,
            place,
            unit,
        };
        let text = along(spline, span, radii, place, unit);
        let what = format!("{what}, {radii:?}, {place:?}, {unit:?}");
        tube(&text, &path, radii, ends, &what);
    }
}

/// A ring along the file's own parabola, whichever way it is trimmed: it is at 5 t² along its axis and
/// at 10 t across for a focal distance of 5.
#[test]
fn a_ring_along_a_parabola_as_such() {
    for (k, span) in [[-0.4, 1.0], [1.0, 0.25]].into_iter().enumerate() {
        let (place, unit) = lies(k);
        let radii = (1.0, Some(0.5));
        let mut d = Drawing::new(place);
        let frame = d.frame([0.0; 3], X, Y);
        let path = d.add(&format!("PARABOLA('',#{frame},5.)"));
        let [from, to] = span;
        let (path, on) = if from < to {
            (path, span)
        } else {
            (d.trimmed(path, from, to), [0.0, from - to])
        };
        let text = part(
            unit,
            "#40",
            &(place.records() + &d.disc(40, path, radii, on)),
        );
        let at = |t: f64| {
            let [axis, across] = [X, Y].map(Vec3::from);
            [
                axis * (5.0 * t * t) + across * (10.0 * t),
                axis * (10.0 * t) + across * 10.0,
            ]
        };
        let path = Path {
            at: &at,
            stops: &span,
            closed: false,
            place,
            unit,
        };
        let what = format!("a parabola {span:?}, {place:?}, {unit:?}");
        tube(&text, &path, radii, Faces { walls: 2, caps: 2 }, &what);
    }
}

/// How far (mm) short of the tightest bend a disc or a ring is built in all the tests here, wherever its
/// seam is. Closer than a few thousandths the check of a body has no proof that the wall is not folded:
/// it asks for one that holds with all controls off by half the zone.
pub(super) const PROVED: f64 = 0.02;

/// The run whose wall was not proved free of folds, with the tightest bend found on it.
/// Returns the parameter of that bend.
pub(super) fn fold_undecided(text: &str, expected: f64, what: &str) -> f64 {
    let why = why_not(text);
    let BuildError::Directrix {
        cause: cause @ DirectrixFault::FoldUndecided { bend, parameter },
        ..
    } = why
    else {
        panic!("{what}: {why:?}")
    };
    assert_eq!(cause.kind(), ErrorKind::Refused);
    assert_eq!(cause.name(), "step_directrix_fold_undecided");
    let message = cause.to_string();
    assert!(message.contains("could not rule out a fold at the tightest sampled bend"));
    assert!(message.contains(&format!("radius {bend} mm at parameter {parameter}")));
    let zone = Document::default().resolution().zone().mm();
    assert!(
        (bend - expected).abs() <= 0.25 * zone,
        "{what}: {why:?}, expected {expected}"
    );
    assert!(parameter.is_finite(), "{what}: {why:?}");
    parameter
}

/// A ring may be as wide outside as a disc: nearly up to the tightest bend. One closer to it than a wall
/// is proved for is refused for that, and one that reaches it for the bend. A bow bends the most halfway, by its two sides of length 10: its speed there is 10 √2 / 4 for one of its knots, the
/// second derivative is 20 √2 / 16 square to it, so the radius of curvature is 5 √2.
#[test]
fn a_ring_up_to_its_tightest_bend() {
    let zone = Document::default().resolution().zone().mm();
    let bow = one_span(2, &BOW);
    let bow_bend = 5.0 * 2.0_f64.sqrt();
    let axes = [10.0, 6.0];
    let round = [0.3, 0.3 + TAU];
    let radii = |bend: f64, short: f64| (bend - short, Some(1.0));
    for short in [PROVED, 1.1 * zone, 0.9 * zone] {
        let on_bow = radii(bow_bend, short);
        let on_round = radii(3.6, short);
        let rows: [(&str, f64, String, Path<'_>, Radii, Faces); 2] = [
            (
                "a bow",
                bow_bend,
                along(&bow, [2.0, 6.0], on_bow, PLAIN, Unit::Mm),
                Path {
                    at: &|t| bow.at(t),
                    stops: &[2.0, 6.0],
                    closed: false,
                    place: PLAIN,
                    unit: Unit::Mm,
                },
                on_bow,
                Faces { walls: 2, caps: 2 },
            ),
            (
                "all round",
                3.6,
                part_of_ellipse(axes, round, on_round, PLAIN, Unit::Mm),
                Path {
                    at: &|t| on_ellipse(axes, t),
                    stops: &round,
                    closed: true,
                    place: PLAIN,
                    unit: Unit::Mm,
                },
                on_round,
                Faces { walls: 2, caps: 0 },
            ),
        ];
        for (what, bend, text, path, radii, faces) in rows {
            let what = format!("{what}, short by {short}");
            if short >= PROVED {
                tube(&text, &path, radii, faces, &what);
                continue;
            }
            if short > zone {
                fold_undecided(&text, bend, &what);
                continue;
            }
            let why = why_not(&text);
            let BuildError::Directrix {
                cause: DirectrixFault::Tight(told),
                ..
            } = why
            else {
                panic!("{what}: {why:?}")
            };
            // A spline's is found to a part of the zone.
            assert!((told - bend).abs() <= 0.25 * zone, "{what}: {told}");
        }
    }
}

/// A spline of `degree` with the knots `at` between 0 and as many as it takes, each so often, through
/// the controls `points`; its ends are its first and last control.
pub(super) fn spans(degree: usize, points: &[[f64; 3]], at: &[(f64, usize)]) -> Spline {
    let mut knots = Vec::new();
    for &(k, times) in at {
        knots.extend(std::iter::repeat_n(k, times));
    }
    assert_eq!(knots.len(), points.len() + degree + 1);
    Spline {
        degree,
        points: points.to_vec(),
        knots,
        weights: Vec::new(),
    }
}

/// The spline of `degree` that goes round the controls `points` and on as it began, its knots a unit
/// apart. It is no less smooth where it closes than anywhere else, and none of its knots is there more
/// than once.
fn round(degree: usize, points: &[[f64; 3]]) -> Spline {
    let more = points.iter().take(degree);
    let points: Vec<_> = points.iter().chain(more).copied().collect();
    let count = u32::try_from(points.len() + degree + 1).unwrap();
    Spline {
        degree,
        points,
        knots: (0..count).map(f64::from).collect(),
        weights: Vec::new(),
    }
}

/// What a disc or a ring of `radii` along `spline`, between the first and the last of `stops`, is.
struct Swept<'a> {
    what: &'a str,
    spline: &'a Spline,
    stops: &'a [f64],
    radii: (f64, Option<f64>),
    walls: usize,
}

impl Swept<'_> {
    /// Builds it in the place and the unit of the row `k`, all round where `closed`.
    fn check(&self, k: usize, closed: bool) {
        let Self {
            what,
            spline,
            stops,
            radii,
            walls,
        } = *self;
        let (place, unit) = lies(k);
        let span = [stops[0], stops[stops.len() - 1]];
        let (lo, hi) = (span[0].min(span[1]), span[0].max(span[1]));
        let at = |t: f64| {
            let t = if closed && !(lo..=hi).contains(&t) {
                lo + (t - lo).rem_euclid(hi - lo)
            } else {
                t
            };
            spline.at(t)
        };
        let path = Path {
            at: &at,
            stops,
            closed,
            place,
            unit,
        };
        let faces = Faces {
            walls: walls * if radii.1.is_some() { 2 } else { 1 },
            caps: if closed { 0 } else { 2 },
        };
        let text = along(spline, span, radii, place, unit);
        let what = format!("{what}, {radii:?}, {place:?}, {unit:?}");
        tube(&text, &path, radii, faces, &what);
    }
}

/// Four spans that go one way and the other, and leave their plane.
const WAVE: [[f64; 3]; 7] = [
    [0.0, 0.0, 0.0],
    [6.0, 0.0, 0.0],
    [12.0, 8.0, 1.0],
    [20.0, 8.0, 5.0],
    [27.0, -2.0, 6.0],
    [35.0, -3.0, 3.0],
    [44.0, 2.0, 0.0],
];

/// A spline in several spans is swept along as one wall where it goes on smoothly to the second
/// derivative, and as one for each part between the knots where it does not: a quadratic at each knot,
/// a cubic at one that is there twice, or three times with its controls in line.
#[test]
fn a_spline_in_several_spans() {
    let cubic = [(0.0, 4), (1.0, 1), (2.5, 1), (3.0, 1), (5.0, 4)];
    let cubic = spans(3, &WAVE, &cubic);
    let square = [(0.0, 3), (1.0, 1), (2.5, 1), (3.0, 1), (4.5, 1), (5.0, 3)];
    let square = spans(2, &WAVE, &square);
    let twice = [(0.0, 4), (1.0, 1), (2.5, 2), (5.0, 4)];
    let twice = spans(3, &WAVE, &twice);
    // The control at the knot is on the line of those beside it, at a third and not halfway: the
    // second part starts twice as fast as the first ends.
    let mut line = WAVE;
    line[3] = [0, 1, 2].map(|k| line[2][k] + (line[4][k] - line[2][k]) / 3.0);
    let thrice = spans(3, &line, &[(0.0, 4), (1.0, 3), (2.0, 4)]);
    let rows = [
        (
            "a cubic",
            &cubic,
            &[0.0, 1.0, 2.5, 3.0, 5.0][..],
            (2.0, None),
            1,
        ),
        (
            "one down",
            &cubic,
            &[4.5, 3.0, 2.5, 1.0, 0.25],
            (3.0, Some(1.0)),
            1,
        ),
        (
            "from a knot to a knot",
            &cubic,
            &[1.0, 2.5, 3.0],
            (1.0, None),
            1,
        ),
        // The cut leaves less of the last span than any disc can tell.
        (
            "just past a knot",
            &cubic,
            &[1.0 - 1e-12, 2.5 + 1e-12],
            (1.0, Some(0.5)),
            1,
        ),
        (
            "a quadratic",
            &square,
            &[0.0, 1.0, 2.5, 3.0, 4.5, 5.0],
            (1.5, None),
            5,
        ),
        (
            "one down",
            &square,
            &[4.75, 4.5, 3.0, 2.5, 1.5],
            (1.0, Some(0.25)),
            4,
        ),
        (
            "a cubic with a knot twice",
            &twice,
            &[0.0, 1.0, 2.5, 5.0],
            (2.0, Some(1.5)),
            2,
        ),
        (
            "one with a knot three times",
            &thrice,
            &[0.0, 1.0, 2.0],
            (1.5, None),
            2,
        ),
    ];
    for (k, (what, spline, stops, radii, walls)) in rows.into_iter().enumerate() {
        Swept {
            what,
            spline,
            stops,
            radii,
            walls,
        }
        .check(k, false);
    }
}

/// A spline that ends where it starts, and goes on there as it began, has no caps, wherever on it that
/// is, and whether its knots there are the ends of it or not.
#[test]
fn a_closed_spline() {
    let ring = [
        [10.0, 0.0, 0.0],
        [8.0, 9.0, 2.0],
        [-3.0, 11.0, 0.0],
        [-12.0, 3.0, -2.0],
        [-7.0, -9.0, 1.0],
        [4.0, -10.0, 0.0],
    ];
    let mut turned = ring;
    turned.rotate_left(2);
    let [cubic, other, square] = [round(3, &ring), round(3, &turned), round(2, &ring)];
    // The same as the file has it with its ends on the curve: the corner of a loop that is in line with
    // the controls beside it.
    let bow = [
        [0.0, 0.0, 0.0],
        [6.0, 0.0, 0.0],
        [12.0, 6.0, 3.0],
        [6.0, 14.0, 0.0],
        [-6.0, 14.0, 0.0],
        [-12.0, 6.0, -3.0],
        [-6.0, 0.0, 0.0],
        [0.0, 0.0, 0.0],
    ];
    let bow = spans(
        3,
        &bow,
        &[(0.0, 4), (1.0, 1), (2.0, 1), (3.0, 1), (4.0, 1), (5.0, 4)],
    );
    let of = |from: u32, spans: u32| -> Vec<f64> { (from..=from + spans).map(f64::from).collect() };
    let rows = [
        ("round", &cubic, of(3, 6), (2.0, None), 1),
        (
            "round from elsewhere",
            &other,
            of(3, 6),
            (2.0, Some(1.0)),
            1,
        ),
        ("a quadratic", &square, of(2, 6), (1.0, None), 6),
        ("a bow", &bow, of(0, 5), (2.5, Some(0.5)), 1),
        (
            "a bow, down",
            &bow,
            of(0, 5).into_iter().rev().collect(),
            (2.5, None),
            1,
        ),
    ];
    for (k, (what, spline, stops, radii, walls)) in rows.into_iter().enumerate() {
        Swept {
            what,
            spline,
            stops: &stops,
            radii,
            walls,
        }
        .check(k, true);
    }
}

/// Where the spans of a spline meet at an angle, or its end meets its start at one, that is told.
#[test]
fn a_spline_with_a_corner() {
    let points = [
        [0.0; 3],
        [4.0, 0.0, 0.0],
        [8.0, 0.0, 0.0],
        [12.0, 0.0, 0.0],
        [15.0, 3.0, 0.0],
        [15.0, 8.0, 0.0],
        [15.0, 12.0, 0.0],
    ];
    let bent = spans(3, &points, &[(0.0, 4), (1.0, 3), (2.0, 4)]);
    // A knot of a quadratic that is there twice.
    let square = spans(2, &points[2..], &[(0.0, 3), (1.0, 2), (2.0, 3)]);
    // It leaves along x and comes back along -y.
    let drop = [
        [0.0; 3],
        [12.0, 0.0, 0.0],
        [14.0, 8.0, 0.0],
        [8.0, 14.0, 0.0],
        [0.0, 12.0, 0.0],
        [0.0; 3],
    ];
    let drop = spans(3, &drop, &[(0.0, 4), (1.0, 1), (2.0, 1), (3.0, 4)]);
    for (what, spline, span, want) in [
        ("a cubic", &bent, [0.0, 2.0], PI / 4.0),
        ("one down", &bent, [1.5, 0.5], PI / 4.0),
        ("a quadratic", &square, [0.0, 2.0], PI / 4.0),
        ("a drop", &drop, [0.0, 3.0], FRAC_PI_2),
    ] {
        for radii in [(1.0, None), (1.0, Some(0.5))] {
            let why = why_not(&along(spline, span, radii, PLAIN, Unit::Mm));
            let BuildError::Directrix {
                cause: DirectrixFault::Corner(angle),
                ..
            } = why
            else {
                panic!("{what}, {radii:?}: {why:?}")
            };
            assert!((angle - want).abs() < 1e-9, "{what}: {angle}");
        }
    }
    // A part that ends at the corner has none, nor one that stops short of the start.
    for (what, spline, stops) in [
        ("up to the corner", &bent, &[0.0, 1.0][..]),
        ("short of the start", &drop, &[0.0, 1.0, 2.0, 2.75]),
    ] {
        let radii = (1.0, None);
        Swept {
            what,
            spline,
            stops,
            radii,
            walls: 1,
        }
        .check(0, false);
    }
}

/// The tightest bend of a spline limits a disc wherever on it that is, and only where the disc comes by.
/// The curvature is worked out here from the velocity of the spline alone.
#[test]
fn a_spline_up_to_its_tightest_bend() {
    let zone = Document::default().resolution().zone().mm();
    let knots = [(0.0, 4), (1.0, 1), (2.5, 1), (3.0, 1), (5.0, 4)];
    let climbs = spans(3, &WAVE, &knots);
    let flat = spans(3, &WAVE.map(|[x, y, _]| [x, y, 0.0]), &knots);
    // The velocity is a square in the parameter, so its middle step is exact inside a span.
    let bend = |spline: &Spline, t: f64| {
        let h = 1e-4;
        let v = spline.at(t)[1];
        let a = (spline.at(t + h)[1] - spline.at(t - h)[1]) / (2.0 * h);
        let speed = v.length();
        speed * speed * speed / v.cross(a).length()
    };
    let least = |spline: &Spline, from: f64, to: f64| {
        let n = 5_000;
        let at = |k: i32| from + (to - from) * f64::from(k) / f64::from(n);
        let bend = |t: f64| bend(spline, t);
        let near = (1..n).map(at);
        let best = near.min_by(|a, b| bend(*a).total_cmp(&bend(*b))).unwrap();
        // It is between the two beside that.
        let step = (to - from) / f64::from(n);
        let (mut lo, mut hi) = (best - step, best + step);
        for _ in 0..100 {
            let third = (hi - lo) / 3.0;
            if bend(lo + third) > bend(hi - third) {
                lo += third;
            } else {
                hi -= third;
            }
        }
        bend(f64::midpoint(lo, hi))
    };
    let all = &[0.0, 1.0, 2.5, 3.0, 5.0][..];
    for (what, spline, stops) in [
        ("in a plane", &flat, all),
        ("a part of it", &flat, &[0.0, 0.75]),
        ("in space", &climbs, all),
        ("a part of it", &climbs, &[0.0, 0.75]),
    ] {
        let span = [stops[0], stops[stops.len() - 1]];
        let most = least(spline, span[0], span[1]);
        // The tightest is not on the part.
        let on_all = least(spline, 0.0, 5.0);
        assert!(
            stops.len() > 2 || most > 1.4 * on_all,
            "{what}: {most} {on_all}"
        );
        for inner in [None, Some(1.0)] {
            let radii = (most - PROVED, inner);
            Swept {
                what,
                spline,
                stops,
                radii,
                walls: 1,
            }
            .check(0, false);
            // What the test finds is off by far less than a tenth of the zone.
            let radii = (most - 1.2 * zone, inner);
            fold_undecided(&along(spline, span, radii, PLAIN, Unit::Mm), most, what);
            let radii = (most - 0.8 * zone, inner);
            let why = why_not(&along(spline, span, radii, PLAIN, Unit::Mm));
            let BuildError::Directrix {
                cause: DirectrixFault::Tight(told),
                ..
            } = why
            else {
                panic!("{what}: {why:?}")
            };
            assert!((told - most).abs() < 0.35 * zone, "{what}: {told} {most}");
        }
    }
}

/// Where the seam is on the wall makes no difference to what is built: the same bow, turned about the way
/// it starts in, has it all round the ring, once on the inside of the bend and once where the net of the
/// wall is the farthest past its centre. The ring nearly reaches that centre.
#[test]
fn a_seam_anywhere_round_the_ring() {
    let zone = Document::default().resolution().zone().mm();
    let bow = one_span(2, &BOW);
    let bend = 5.0 * 2.0_f64.sqrt();
    let middle = 4.0;
    let mut seams = Vec::new();
    for k in 0..8 {
        let (s, c) = fmath::sin_cos(TAU * f64::from(k) / 8.0);
        let place = Place {
            at: [0.0; 3],
            z: [0.0, -s, c],
            x: [1.0, 0.0, 0.0],
        };
        let path = Path {
            at: &|t| bow.at(t),
            stops: &[2.0, 6.0],
            closed: false,
            place,
            unit: Unit::Mm,
        };
        let radii = (bend - PROVED, Some(1.0));
        let text = along(&bow, [2.0, 6.0], radii, place, Unit::Mm);
        let what = format!("turned by {k} eighths");
        let faces = Faces { walls: 2, caps: 2 };
        let body = tube(&text, &path, radii, faces, &what);
        let round = body
            .faces()
            .find(|f| matches!(f.surface(), Surface::Nurbs(_)));
        let on = round.unwrap().surface().point(Point2::new(0.0, middle));
        let (centre, _) = path.world(middle);
        // The bow is its own mirror image in the diagonal, so the bend's centre is that way.
        let (corner, _) = path.world(2.0);
        let (end, _) = path.world(6.0);
        let inside = (corner.midpoint(end) - centre).normalized().unwrap();
        seams.push((on - centre).normalized().unwrap().dot(inside.as_vec()));
        // At five thousandths the proof still depends on the seam.
        let radii = (bend - 0.005, Some(1.0));
        let text = along(&bow, [2.0, 6.0], radii, place, Unit::Mm);
        if k == 0 {
            tube(&text, &path, radii, faces, &what);
        } else if k == 1 {
            fold_undecided(&text, bend, &what);
        }
        for short in [0.002, 1.1 * zone] {
            let radii = (bend - short, Some(1.0));
            let text = along(&bow, [2.0, 6.0], radii, place, Unit::Mm);
            let at = fold_undecided(&text, bend, &what);
            assert!((at - middle).abs() < 1e-6, "{what}: {at}");
        }
    }
    let least = |to: f64| {
        let off = seams.iter().map(|s| (s - to).abs());
        off.fold(f64::INFINITY, f64::min)
    };
    for to in [1.0, 0.5_f64.sqrt(), 0.0, -1.0] {
        assert!(least(to) < 1e-6, "{to}: {seams:?}");
    }
}

/// So many turns of radius 10, each 5 above the one before, by eight controls to each.
fn coil(turns: u32) -> (Spline, Vec<f64>) {
    let count = turns * 8 + 3;
    let point = |k: u32| {
        let (s, c) = fmath::sin_cos(f64::from(k) * TAU / 8.0);
        [10.0 * c, 10.0 * s, 5.0 * f64::from(k) / 8.0]
    };
    let coil = Spline {
        degree: 3,
        points: (0..count).map(point).collect(),
        knots: (0..count + 4).map(f64::from).collect(),
        weights: Vec::new(),
    };
    (coil, (3..=count).map(f64::from).collect())
}

/// A coil comes back above itself with every turn. It is built up to where the turns would touch, and
/// refused as a path that meets itself past that. One of many turns takes no other way.
#[test]
fn a_spline_that_comes_back_beside_itself() {
    let (three, stops) = coil(3);
    let row = |radii| Swept {
        what: "a coil",
        spline: &three,
        stops: &stops,
        radii,
        walls: 1,
    };
    row((2.45, None)).check(1, false);
    row((2.0, Some(1.75))).check(0, false);
    for radii in [(2.55, None), (2.55, Some(1.0))] {
        let why = why_not(&along(&three, [3.0, 27.0], radii, PLAIN, Unit::Mm));
        let BuildError::Solid { cause, .. } = &why else {
            panic!("{radii:?}: {why:?}")
        };
        assert!(
            matches!(**cause, MakeError::Refused(Refusal::MeetsItself { .. })),
            "{radii:?}: {why:?}"
        );
    }
    let (many, stops) = coil(40);
    let span = [stops[0], stops[stops.len() - 1]];
    let got = read(&along(&many, span, (1.0, None), PLAIN, Unit::Mm));
    let [b] = got.built.as_slice() else {
        panic!("{:?}", got.unbuilt)
    };
    assert!(b.findings.is_clean(), "{:?}", b.findings);
    assert_eq!(b.body.faces().len(), 3);
}

/// A ring a thousandth thick is built with no fault. The full check does not settle all of its walls
/// against each other within its own limit, so that is not asked here.
#[test]
fn a_very_thin_ring() {
    for (outer, inner) in [(2.0, 1.999), (0.001, 0.0005)] {
        let radii = (outer, Some(inner));
        let text = along(&one_span(2, &BOW), [2.0, 6.0], radii, PLAIN, Unit::Mm);
        let got = read(&text);
        let [b] = got.built.as_slice() else {
            panic!("{radii:?}: {:?}", got.unbuilt)
        };
        assert_eq!(b.findings.class, scx_check::Class::Solid);
        assert!(b.findings.list.is_empty(), "{radii:?}: {:?}", b.findings);
        let [Note::DirectrixMoved { by, .. }] = b.notes[..] else {
            panic!("{radii:?}: {:?}", b.notes)
        };
        // No wall is half way to the other.
        assert!(by < 0.5 * (outer - inner), "{radii:?}: {by}");
        assert_eq!(b.body.faces().len(), 4);
    }
}

/// What comes of `text` when a build has no more work than `budget`, and is stopped where `stops`.
fn within_work(text: &str, budget: u64, stops: bool) -> Result<Brep, BuildError> {
    let ex = exchange(text);
    let read = scx_step::read(&ex, &ReadOptions::default()).unwrap();
    let (doc, settings) = (Document::default(), Settings::new().with_budget(budget));
    let (mut scratch, stop) = (Scratch::default(), Stop::new());
    if stops {
        stop.set();
    }
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    scx_step::build(&ex, &read.bodies[0], &mut cx).map(|b| b.body)
}

/// Each budget up to one that is enough is told as that, never as a wall that is not near enough; and
/// a stop is told as one.
pub(super) fn tells_its_work(text: &str, what: &str) {
    let mut budget = 1;
    let mut spent = 0;
    while let Err(why) = within_work(text, budget, false) {
        // Also in the check of what is built.
        assert_eq!(why.kind(), ErrorKind::Exhausted, "{what}: {why:?}");
        spent += 1;
        budget *= 4;
    }
    assert!(spent > 4, "{what}: enough at {budget}");
    let why = within_work(text, u64::MAX, true).unwrap_err();
    assert!(matches!(why, BuildError::Cancelled), "{what}: {why:?}");
}

/// The least budget that is enough is enough each time, and one less is told as spent.
#[test]
fn the_exact_work_of_a_tube_is_enough() {
    let ring = (1.5, Some(1.0));
    let text = along(&one_span(2, &BOW), [2.0, 6.0], ring, PLAIN, Unit::Mm);
    let is_enough = |budget: u64| match within_work(&text, budget, false) {
        Ok(_) => true,
        Err(why) => {
            assert_eq!(why.kind(), ErrorKind::Exhausted, "{budget}: {why:?}");
            false
        }
    };
    let mut enough = 1_u64;
    while !is_enough(enough) {
        enough *= 2;
    }
    let mut short = enough / 2;
    while enough - short > 1 {
        let mid = short.midpoint(enough);
        if is_enough(mid) {
            enough = mid;
        } else {
            short = mid;
        }
    }
    assert!(is_enough(enough) && !is_enough(enough - 1), "{enough}");
}

/// The disc may be as wide as the part it is swept along lets it, which is wider than the whole
/// ellipse does: nearly up to the tightest bend there, and no farther. That bend is at an end of the long axis where the path comes by one, else at the end of the path closer to one.
#[test]
fn a_part_of_an_ellipse_up_to_its_tightest_bend() {
    let zone = Document::default().resolution().zone().mm();
    for (axes, span, at) in [
        ([10.0, 6.0], [0.6, 1.4], 0.6),
        ([10.0, 6.0], [0.6, 2.7], 2.7),
        ([6.0, 10.0], [-0.9, 0.8], -0.9),
        ([10.0, 6.0], [-0.4, 1.4], 0.0),
        ([6.0, 10.0], [1.0, 2.0], FRAC_PI_2),
        ([10.0, 6.0], [6.0, 6.9], TAU),
        ([10.0, 6.0], [3.0, 4.0], PI),
    ] {
        // The speed cubed, over the product of the axes.
        let [a, b] = axes;
        let speed = on_ellipse(axes, at)[1].length();
        let bend = speed * speed * speed / (a * b);
        let units: &[_] = if at == 0.6 || at == FRAC_PI_2 {
            &[Unit::Mm, Unit::Inch]
        } else {
            &[Unit::Mm]
        };
        for &unit in units {
            let small = zone / unit.mm();
            let path = Path {
                at: &|t| on_ellipse(axes, t),
                stops: &span,
                closed: false,
                place: PLAIN,
                unit,
            };
            for short in [PROVED / zone, 1.1, 0.9, 0.0, -0.1] {
                let r = bend - short * small;
                let text = part_of_ellipse(axes, span, (r, None), PLAIN, unit);
                let what = format!("{axes:?} {span:?} {unit:?}, short by {short} zones");
                if short > 2.0 {
                    let faces = Faces { walls: 1, caps: 2 };
                    tube(&text, &path, (r, None), faces, &what);
                    continue;
                }
                if short > 1.0 {
                    fold_undecided(&text, bend * unit.mm(), &what);
                    continue;
                }
                let why = why_not(&text);
                let BuildError::Directrix { cause, .. } = why else {
                    panic!("{what}: {why:?}")
                };
                let DirectrixFault::Tight(told) = cause else {
                    panic!("{what}: {cause:?}")
                };
                near(told, bend * unit.mm(), bend * unit.mm(), &what);
            }
        }
    }
}

/// The work of a tube is told apart from a wall that is not near enough.
#[test]
fn a_tube_tells_its_work() {
    let axes = [10.0, 6.0];
    let text = part_of_ellipse(axes, [0.3, 4.0], (2.0, None), PLAIN, Unit::Mm);
    tells_its_work(&text, "a part of an ellipse");
    let ring = (2.0, Some(1.0));
    let text = part_of_ellipse(axes, [0.0, TAU], ring, PLAIN, Unit::Mm);
    tells_its_work(&text, "a ring round an ellipse");
    let text = along(&one_span(3, &CLIMBS), [2.0, 6.0], ring, PLAIN, Unit::Mm);
    tells_its_work(&text, "a ring along a cubic");
    let knots = [(0.0, 3), (1.0, 1), (2.5, 1), (3.0, 1), (4.5, 1), (5.0, 3)];
    let thin = (1.5, Some(1.0));
    let text = along(&spans(2, &WAVE, &knots), [0.0, 5.0], thin, PLAIN, Unit::Mm);
    tells_its_work(&text, "a ring along a quadratic in five spans");
}
