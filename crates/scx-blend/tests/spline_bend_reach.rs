// Written for solidcorex. Apache-2.0.
//! A blend across a bend where a side widens (row `PF13931`, issue 4649): its contact line on the
//! straight part runs past the side that widens, farther the wider and the bigger the blend. On a
//! spline wall the trace stopped at a share of the wall's own domain, short of the place where the
//! side's wall takes the blend over, and the blend was built on the unfinished line: a solid with
//! too much left and crossing outlines. Each wall may be a plane, a cylinder or its spline copy.
//! The volumes on flat walls are worked out without the kernel.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::sync::Arc;

use scx_blend::{BlendAsk, Chamfer, InsertError, Size, blend};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, FaceId, UseGeom};
use scx_check::{Class, Scope};
use scx_curve::Curve2;
use scx_make::loft::{Loft, LoftRules, Section as LoftSection, loft};
use scx_num::budget::Stop;
use scx_num::fmath::{cos, sin, tan};
use scx_nurbs::{KnotVector, NurbsCurve};

use scx_surface::Surface;
use scx_surface::blend::{Rho, Section};

use crate::plan::as_nurbs;
use crate::sc::{cut, cylinder, edges_at, frame, mm, polygon, union, vol, with_cx};

const HEIGHT: f64 = 34.0;
const KINK: f64 = 20.0;
const LONG: f64 = 15.0;

/// A bar 34 high from x = 0 to 35, its bottom rising and its side at y = 0 widening from x = 20 on.
#[derive(Debug, Clone, Copy)]
struct Bar {
    wide: f64,
    rise: f64,
    widen: f64,
    /// How far its bottom's far corner at x = 0 is lifted: with the edge level, no plane.
    twist: f64,
    /// Turned about a leaning axis and moved off the origin.
    turned: bool,
}

#[derive(Debug, Clone, Copy)]
enum By {
    Round(f64),
    Chamfer(f64),
}

impl Bar {
    const fn new(wide: f64, rise: f64, widen: f64) -> Self {
        Self {
            wide,
            rise,
            widen,
            twist: 0.0,
            turned: false,
        }
    }

    fn way(&self, [x, y, z]: [f64; 3]) -> [f64; 3] {
        if !self.turned {
            return [x, y, z];
        }
        let ((s, c), (t, k)) = ((sin(0.7), cos(0.7)), (sin(0.3), cos(0.3)));
        let (x, y) = (c * x - s * y, s * x + c * y);
        [x, k * y - t * z, t * y + k * z]
    }

    fn place(&self, p: [f64; 3]) -> [f64; 3] {
        let [x, y, z] = self.way(p);
        let by = if self.turned { 300.0 } else { 0.0 };
        [x + by, y - 0.5 * by, z + 0.25 * by]
    }

    fn body(&self) -> Brep {
        let (up, out) = (tan(self.rise.to_radians()), tan(self.widen.to_radians()));
        let section = |x: f64| {
            let s = (x - KINK).max(0.0);
            let (n, u) = (-s * out, s * up);
            let far = u + self.twist * (1.0 - x / KINK).max(0.0);
            LoftSection::new(
                frame(
                    self.place([x, 0.0, 0.0]),
                    self.way([1.0, 0.0, 0.0]),
                    self.way([0.0, 1.0, 0.0]),
                ),
                polygon(&[[n, u], [self.wide, far], [self.wide, HEIGHT], [n, HEIGHT]]),
            )
        };
        let piece = |a: f64, b: f64| {
            let ends = [section(a), section(b)];
            with_cx(|cx| {
                loft(&ends, &Loft::new(LoftRules::as_saved()), cx)
                    .unwrap()
                    .body
            })
        };
        union(&piece(0.0, KINK), &piece(KINK, KINK + LONG))
    }

    fn edge(&self) -> [f64; 3] {
        self.place([KINK, 0.5 * self.wide, 0.0])
    }

    /// What is left under the blend: over each x the height between the walls and the blend's own
    /// section, times the bar's width there.
    fn left(&self, by: By) -> f64 {
        let (turn, out) = (self.rise.to_radians(), tan(self.widen.to_radians()));
        let (up, w) = (tan(turn), self.wide);
        let sharp =
            w * HEIGHT * KINK + w * HEIGHT * LONG + 0.5 * LONG * LONG * (out * HEIGHT - up * w)
                - out * up * LONG * LONG * LONG / 3.0;
        let off = match by {
            By::Chamfer(d) => {
                // `k (s + d) - s up` from `s = 0`, where it is `k d`, down to none at `d cos turn`
                let (k, e) = (tan(0.5 * turn), d * cos(turn));
                k * d * (0.5 * w * d + 0.5 * w * e + out * e * e / 6.0)
            }
            By::Round(r) => {
                let back = r * tan(0.5 * turn);
                let over = |s: f64| r - (r * r - (s + back) * (s + back)).sqrt();
                simpson(&|s| w * over(s), [-back, 0.0])
                    + simpson(
                        &|s| (w + s * out) * (over(s) - s * up),
                        [0.0, back * cos(turn)],
                    )
            }
        };
        sharp - off
    }
}

fn simpson(f: &dyn Fn(f64) -> f64, [a, b]: [f64; 2]) -> f64 {
    let n = 2000;
    let h = (b - a) / f64::from(n);
    let sum: f64 = (1..n)
        .map(|i| f(a + h * f64::from(i)) * if i % 2 == 1 { 4.0 } else { 2.0 })
        .sum();
    (f(a) + f(b) + sum) * h / 3.0
}

/// `f` with no spline read as the plane it is.
fn within<T>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let settings = Settings::new()
        .with_proofs(proofs)
        .with_geometry_promotion_disabled(true);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

fn blended(b: &Brep, at: [f64; 3], size: Size, proofs: Proofs) -> Result<Brep, InsertError> {
    let ask = BlendAsk {
        edges: edges_at(b, &[at]),
        section: match size {
            Size::Chamfer(_) => Section::Chord,
            _ => Section::Circle,
        },
        size,
    };
    within(proofs, |cx| blend(b, &[ask], cx).map(|d| d.done.body))
}

fn size(by: By) -> Size {
    match by {
        By::Round(r) => Size::Radius(mm(r)),
        By::Chamfer(d) => Size::Chamfer(Chamfer::Equal(mm(d))),
    }
}

/// `b` is a clean solid of `faces` faces, and its volume.
fn clean(case: &str, b: &Brep, faces: usize, proofs: Proofs) -> f64 {
    let report = within(proofs, |cx| scx_check::check(b, cx, Scope::Full).unwrap());
    assert!(
        report.is_clean() && report.class == Class::Solid,
        "{case}: {report:?}"
    );
    assert_eq!(b.faces().len(), faces, "{case}");
    vol(b)
}

fn nets(b: &Brep, faces: &[FaceId]) -> Brep {
    faces.iter().fold(b.clone(), |b, f| as_nurbs(&b, *f))
}

/// The copies of `b` asked: every wall a spline, and each of the two at the edge `at` alone.
fn copies(b: &Brep, at: [f64; 3]) -> Vec<(String, Brep)> {
    let all: Vec<FaceId> = b.faces().map(scx_brep::Face::id).collect();
    let edge = edges_at(b, &[at])[0];
    let beside = b.edge(edge).unwrap().uses().map(|u| u.face().id());
    let mut out = vec![("as made".into(), b.clone()), ("all".into(), nets(b, &all))];
    out.extend(beside.map(|f| (format!("{f:?} alone"), nets(b, &[f]))));
    out
}

fn holds(bar: Bar, by: By, proofs: Proofs) {
    let want = bar.left(by);
    for (copy, b) in copies(&bar.body(), bar.edge()) {
        let case = format!("{bar:?} {by:?} {proofs:?}, {copy}");
        let got =
            blended(&b, bar.edge(), size(by), proofs).unwrap_or_else(|e| panic!("{case}: {e}"));
        let v = clean(&case, &got, 9, proofs);
        assert!((v - want).abs() < 1e-6, "{case}: {v}, {want}");
    }
}

/// The issue's bars, each size past the place where half the wall's width ran out.
#[test]
fn a_chamfer_across_a_bend_is_right_where_a_side_widens() {
    for proofs in [Proofs::Sample, Proofs::Prove] {
        holds(Bar::new(20.0, 45.0, 45.0), By::Chamfer(14.9), proofs);
        holds(Bar::new(20.0, 30.0, 45.0), By::Chamfer(13.0), proofs);
    }
    for (rise, d) in [(45.0, 14.1), (45.0, 14.2), (45.0, 16.0), (20.0, 13.9)] {
        holds(Bar::new(20.0, rise, 45.0), By::Chamfer(d), Proofs::Sample);
    }
}

/// On a bar narrow beside how far the side widens, where all of the wall's width ran out too, for
/// a round as well.
#[test]
fn a_blend_across_a_bend_of_a_narrow_bar_is_right_where_a_side_widens() {
    for proofs in [Proofs::Sample, Proofs::Prove] {
        holds(Bar::new(5.0, 45.0, 45.0), By::Chamfer(14.0), proofs);
        holds(Bar::new(5.0, 45.0, 45.0), By::Round(14.0), proofs);
    }
    holds(Bar::new(2.0, 45.0, 45.0), By::Chamfer(14.0), Proofs::Sample);
    holds(Bar::new(5.0, 30.0, 15.0), By::Chamfer(14.0), Proofs::Sample);
    // a bottom that rises little: the chamfer's offsets are many times its distances, its run long
    holds(Bar::new(5.0, 15.0, 15.0), By::Chamfer(14.0), Proofs::Sample);
    holds(Bar::new(5.0, 15.0, 30.0), By::Chamfer(14.9), Proofs::Sample);
}

/// Turned and moved off, where no spline's points lie in one plane to the last bit.
#[test]
fn a_blend_across_a_bend_of_a_turned_bar_is_right_where_a_side_widens() {
    for (wide, by) in [
        (20.0, By::Chamfer(14.9)),
        (5.0, By::Chamfer(9.0)),
        (5.0, By::Round(14.0)),
    ] {
        let bar = Bar {
            turned: true,
            ..Bar::new(wide, 45.0, 45.0)
        };
        holds(bar, by, Proofs::Sample);
    }
    let low = Bar {
        turned: true,
        ..Bar::new(5.0, 15.0, 30.0)
    };
    holds(low, By::Chamfer(14.9), Proofs::Sample);
}

/// Two distances, each along either wall, and a distance with an angle: as on the planes.
#[test]
fn an_uneven_chamfer_across_a_bend_is_the_same_on_splines() {
    let bar = Bar::new(5.0, 45.0, 45.0);
    let b = bar.body();
    let edge = edges_at(&b, &[bar.edge()])[0];
    let beside: Vec<FaceId> = (b.edge(edge).unwrap().uses().map(|u| u.face().id())).collect();
    for along in beside {
        for chamfer in [
            Chamfer::Distances {
                first: mm(9.0),
                second: mm(12.0),
                along,
            },
            Chamfer::DistanceAngle {
                distance: mm(9.0),
                angle: 0.3,
                along,
            },
        ] {
            let mut want = None;
            for (copy, b) in copies(&b, bar.edge()) {
                let case = format!("{chamfer:?}, {copy}");
                let got = blended(&b, bar.edge(), Size::Chamfer(chamfer), Proofs::Sample)
                    .unwrap_or_else(|e| panic!("{case}: {e}"));
                let v = clean(&case, &got, 9, Proofs::Sample);
                let want = *want.get_or_insert(v);
                assert!((v - want).abs() < 1e-6, "{case}: {v}, {want}");
            }
        }
    }
}

/// On a bottom twisted a little, neither a plane nor swept along its rulings, the blend is the flat
/// one's but for what the twist itself takes: no more than twice the twist over the straight
/// part's bottom. The wrong bodies had 0.5 to 114 too much.
#[test]
fn a_blend_across_a_bend_of_a_twisted_bar_is_near_the_flat_ones() {
    for (wide, twist, by) in [
        (20.0, 1e-4, By::Chamfer(14.9)),
        (5.0, 1e-4, By::Chamfer(9.0)),
        (5.0, 1e-4, By::Chamfer(14.9)),
        (5.0, 1e-4, By::Round(9.0)),
        (5.0, 1e-3, By::Round(14.9)),
        (20.0, 0.01, By::Chamfer(14.9)),
    ] {
        let bar = Bar {
            twist,
            ..Bar::new(wide, 45.0, 45.0)
        };
        let want = bar.left(by);
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let case = format!("{bar:?} {by:?} {proofs:?}");
            let got = blended(&bar.body(), bar.edge(), size(by), proofs)
                .unwrap_or_else(|e| panic!("{case}: {e}"));
            let v = clean(&case, &got, 9, proofs);
            let room = 2.0 * twist * wide * KINK;
            assert!((v - want).abs() < room, "{case}: {v}, {want}");
        }
    }
}

/// On a narrow bar twisted so far that its bottom is not proved to keep the chamfer's wedge, the
/// chamfer is refused by name: it was built on the unfinished line, with too much left.
#[test]
fn a_chamfer_across_a_bend_of_a_strongly_twisted_bar_is_refused_by_name() {
    let bar = Bar {
        twist: 3.0,
        ..Bar::new(5.0, 45.0, 45.0)
    };
    for proofs in [Proofs::Sample, Proofs::Prove] {
        for (copy, b) in copies(&bar.body(), bar.edge()) {
            let got = blended(&b, bar.edge(), size(By::Chamfer(9.0)), proofs);
            let why = format!("{:?}", got.map(|b| vol(&b)));
            assert!(why.contains("WallEnds"), "{copy}, {proofs:?}: {why}");
        }
    }
}

/// Beside a wall curved round the edge's direction, one pair of offsets stands for a conic chamfer's
/// distances only as far as the wall's radius lets it, and that isn't read. Where its spline copy
/// is long enough it gives the body as made; where it would have to be carried on, the chamfer is
/// refused by name: it was built on the unfinished line, with 0.8 to 46 too much left.
#[test]
fn a_conic_chamfer_beside_a_curved_wall_is_the_same_on_its_spline_or_refused() {
    let r = 60.0_f64;
    for (wide, d, reaches) in [
        (5.0, 4.0, false),
        (5.0, 14.9, false),
        (20.0, 9.0, true),
        (20.0, 14.9, false),
    ] {
        // the straight part's bottom hollowed by a cylinder through the edge
        let bar = Bar::new(wide, 45.0, 45.0);
        let x = KINK - (r * r - (r - 4.0) * (r - 4.0)).sqrt();
        let hollow = cylinder([x, -1.0, 4.0 - r], [0.0, 1.0, 0.0], r, wide + 2.0);
        let b = cut(&bar.body(), &hollow);
        let curved = (b.faces())
            .find(|f| matches!(f.surface(), Surface::Cylinder(_)))
            .unwrap()
            .id();
        let chamfered = |b: &Brep| {
            let ask = BlendAsk {
                edges: edges_at(b, &[bar.edge()]),
                section: Section::Conic(Rho::new(0.5).unwrap()),
                size: size(By::Chamfer(d)),
            };
            within(Proofs::Sample, |cx| {
                blend(b, &[ask], cx).map(|x| vol(&x.done.body))
            })
        };
        let want = chamfered(&b).unwrap();
        let got = chamfered(&nets(&b, &[curved]));
        let case = format!("{wide} {d}: {got:?}, {want}");
        match got {
            Ok(v) => assert!(reaches && (v - want).abs() < 1e-6, "{case}"),
            Err(_) => assert!(!reaches && case.contains("WallEnds"), "{case}"),
        }
    }
}

/// `b` with the pcurves of the edge at `at` in `n` equal straight spans each.
fn in_spans(b: &Brep, at: [f64; 3], n: u32) -> Brep {
    let edge = edges_at(b, &[at])[0];
    let mut draft = b.clone().into_draft();
    for f in b.edge(edge).unwrap().fins().map(|f| f.face) {
        let record = draft.face_mut(f).unwrap();
        let uses = record.loops.iter_mut().flat_map(|l| &mut l.uses);
        for u in uses.filter(|u| u.edge == edge) {
            let UseGeom::Pcurve { curve, interval } = &u.geom else {
                panic!("a curve")
            };
            let at = |i: u32| {
                let s = f64::from(i) / f64::from(n);
                interval.min() + s * (interval.max() - interval.min())
            };
            let knots = [0].into_iter().chain(0..=n).chain([n]).map(at).collect();
            let points = (0..=n).map(|i| curve.point(at(i))).map(|p| [p.x, p.y]);
            let knots = KnotVector::new(1, knots).unwrap();
            let spans = NurbsCurve::<2>::new(knots, points.collect(), None).unwrap();
            let (curve, interval) = (Curve2::Nurbs(Arc::new(spans)), *interval);
            u.geom = UseGeom::Pcurve { curve, interval };
        }
    }
    let made = draft.finish(&Document::default());
    made.map_err(|u| u.cause).unwrap().0
}

/// A side edge at the bend in many spans: what is read of it there is paid for, in the trace, and in the
/// plan too where the blend is refused for its wall's end. A grant that ends anywhere before that ends the
/// blend as spent, never as a body or another refusal.
#[test]
fn a_blend_beside_a_side_edge_in_many_spans_is_spent_on_any_short_grant() {
    for (twist, refused) in [(0.0, false), (3.0, true)] {
        let bar = Bar {
            twist,
            ..Bar::new(5.0, 45.0, 45.0)
        };
        let all: Vec<FaceId> = bar.body().faces().map(scx_brep::Face::id).collect();
        let b = nets(&bar.body(), &all);
        let [few, many] = [4, 1024].map(|n| {
            let b = in_spans(&b, [10.0, 0.0, 0.0], n);
            let asked = |limit: u64| {
                let doc = Document::default();
                let settings = Settings::new()
                    .with_proofs(Proofs::Sample)
                    .with_geometry_promotion_disabled(true)
                    .with_budget(limit);
                let (mut scratch, stop) = (Scratch::new(), Stop::new());
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let ask = BlendAsk {
                    edges: edges_at(&b, &[bar.edge()]),
                    section: Section::Chord,
                    size: size(By::Chamfer(9.0)),
                };
                blend(&b, &[ask], &mut cx).map(|d| d.done.body)
            };
            let mut limit = 0;
            loop {
                match asked(limit) {
                    Err(InsertError::Exhausted(_)) => limit += 1499,
                    Ok(_) if !refused => break limit,
                    Err(e) if refused && format!("{e:?}").contains("WallEnds") => break limit,
                    got => panic!("{n} spans, {limit}: {:?}", got.map(|b| vol(&b))),
                }
            }
        });
        // a reading of the edge takes ten units a span or more, and there are two: where the blend is
        // refused, the trace's and the plan's
        assert!(many > few + 2 * 10 * 1024, "{twist}: {few} {many}");
    }
}

/// A bar whose bottom is hollowed by a cylinder of radius 60 through the edge, 4 deep, its flat part
/// rising at 45 degrees, and a conic chamfer of the edge.
#[derive(Debug, Clone, Copy)]
struct Hollowed {
    widen: f64,
    /// The distances along the hollow and along the flat.
    d: [f64; 2],
    rho: f64,
    turned: bool,
}

const HOLLOW: f64 = 60.0;

impl Hollowed {
    fn bar(&self) -> Bar {
        Bar {
            turned: self.turned,
            ..Bar::new(20.0, 45.0, self.widen)
        }
    }

    /// The hollow's axis, in x and z.
    fn axis() -> [f64; 2] {
        let down = HOLLOW - 4.0;
        [KINK - (HOLLOW * HOLLOW - down * down).sqrt(), -down]
    }

    /// The bar with its hollow's and its flat's faces beside the edge.
    fn body(&self) -> (Brep, [FaceId; 2]) {
        let (bar, [x, z]) = (self.bar(), Self::axis());
        let from = bar.place([x, -1.0, z]);
        let way = bar.way([0.0, 1.0, 0.0]);
        let b = cut(&bar.body(), &cylinder(from, way, HOLLOW, 22.0));
        let edge = edges_at(&b, &[bar.edge()])[0];
        let mut faces: Vec<_> = b
            .edge(edge)
            .unwrap()
            .uses()
            .map(scx_brep::Use::face)
            .collect();
        faces.sort_by_key(|f| !matches!(f.surface(), Surface::Cylinder(_)));
        let faces = [faces[0].id(), faces[1].id()];
        (b, faces)
    }

    /// The bar's volume under the chamfer, worked out without the kernel: each foot its distance from
    /// the edge along its wall, the section's tangents there the walls' own, which meet in its apex.
    fn left(&self) -> f64 {
        let ([x, z], [d, e]) = (Self::axis(), self.d);
        let out = tan(self.widen.to_radians());
        let wide = |x: f64| 20.0 + out * (x - KINK).max(0.0);
        let hollow = |s: f64| z + (HOLLOW * HOLLOW - (s - x) * (s - x)).sqrt();
        // the hollow's foot, `d` round the circle from the edge, and the rise's
        let round = scx_num::fmath::asin((KINK - x) / HOLLOW) - d / HOLLOW;
        let (c, s) = (cos(round), sin(round));
        let p = [x + HOLLOW * s, z + HOLLOW * c];
        let k = 0.5_f64.sqrt();
        let q = [KINK + k * e, k * e];
        // where the circle's tangent at `p` meets the rise
        let down = (p[1] - (p[0] - KINK)) / (c + s);
        let apex = [p[0] + c * down, p[1] - s * down];
        let w = self.rho / (1.0 - self.rho);
        let on = |t: f64| {
            let b = [(1.0 - t) * (1.0 - t), 2.0 * w * t * (1.0 - t), t * t];
            let sum = b[0] + b[1] + b[2];
            [0, 1].map(|i| (b[0] * p[i] + b[1] * apex[i] + b[2] * q[i]) / sum)
        };
        // the section's points and their slopes in `t`
        let run = |t: f64| {
            let g = [(1.0 - t) * (1.0 - t), 2.0 * w * t * (1.0 - t), t * t];
            let h = [2.0 * t - 2.0, 2.0 * w * (1.0 - 2.0 * t), 2.0 * t];
            let (sum, rise) = (g[0] + g[1] + g[2], h[0] + h[1] + h[2]);
            let top = g[0] * p[0] + g[1] * apex[0] + g[2] * q[0];
            let up = h[0] * p[0] + h[1] * apex[0] + h[2] * q[0];
            (up * sum - top * rise) / (sum * sum)
        };
        // a step in the section where the side begins to widen
        let (mut lo, mut hi) = (0.0, 1.0);
        for _ in 0..60 {
            let mid = 0.5 * (lo + hi);
            if on(mid)[0] < KINK {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        let under = |t: f64| {
            let [x, z] = on(t);
            (HEIGHT - z) * wide(x) * run(t)
        };
        simpson(&|x| (HEIGHT - hollow(x)) * 20.0, [0.0, p[0]])
            + simpson(&under, [0.0, lo])
            + simpson(&under, [lo, 1.0])
            + simpson(&|x| (HEIGHT - (x - KINK)) * wide(x), [q[0], KINK + LONG])
    }

    fn chamfered(&self, b: &Brep, faces: [FaceId; 2], proofs: Proofs) -> Result<Brep, InsertError> {
        let ask = BlendAsk {
            edges: edges_at(b, &[self.bar().edge()]),
            section: Section::Conic(Rho::new(self.rho).unwrap()),
            size: Size::Chamfer(Chamfer::Distances {
                first: mm(self.d[0]),
                second: mm(self.d[1]),
                along: faces[0],
            }),
        };
        within(proofs, |cx| blend(b, &[ask], cx).map(|d| d.done.body))
    }
}

/// Issue 4919: beside a hollowed wall a conic chamfer came out up to 276 too large where the flat wall
/// next to it was a spline, its distances read along the tangents at the edge. Each wall is a
/// cylinder or plane, or its spline; the spline of the hollow is refused by name where it is too short.
#[test]
fn a_conic_chamfer_beside_a_hollow_is_the_same_on_a_flat_spline_wall() {
    let bar = Hollowed {
        widen: 0.0,
        d: [14.9, 14.9],
        rho: 0.5,
        turned: false,
    };
    let d = |x: f64| [x, x];
    for h in [
        bar,
        Hollowed { d: d(4.0), ..bar },
        Hollowed { d: d(0.1), ..bar },
        Hollowed { widen: 45.0, ..bar },
        Hollowed {
            d: [6.0, 12.0],
            ..bar
        },
        Hollowed {
            d: [12.0, 6.0],
            ..bar
        },
        Hollowed { rho: 0.3, ..bar },
        Hollowed {
            rho: 0.8,
            d: d(9.0),
            ..bar
        },
        Hollowed {
            turned: true,
            ..bar
        },
    ] {
        let want = h.left();
        let (made, faces) = h.body();
        let all: Vec<FaceId> = made.faces().map(scx_brep::Face::id).collect();
        for proofs in [Proofs::Sample, Proofs::Prove] {
            for (copy, as_nets) in [
                ("as made", &[][..]),
                ("flat", &faces[1..]),
                ("hollow", &faces[..1]),
                ("all", &all),
            ] {
                let case = format!("{h:?} {proofs:?} {copy}");
                let b = nets(&made, as_nets);
                match h.chamfered(&b, faces, proofs) {
                    Ok(got) => {
                        let v = clean(&case, &got, made.faces().len() + 1, proofs);
                        assert!((v - want).abs() < 1e-5, "{case}: {v}, {want}");
                    }
                    Err(e) => {
                        let short = format!("{e:?}").contains("WallEnds");
                        assert!(short && as_nets.contains(&faces[0]), "{case}: {e:?}");
                    }
                }
            }
        }
    }
}

/// A wall that bulges, and a distance and an angle: each copy has the volume of the bar as made. And
/// round the top of a bar with round ends, whose walls are straight across every edge of the chain,
/// however far from the origin: the spline copy of every wall is still one chamfer.
#[test]
fn a_conic_chamfer_on_spline_copies_is_the_one_on_the_walls_as_made() {
    let conic = Section::Conic(Rho::new(0.5).unwrap());
    let run = |b: &Brep, edges: Vec<scx_brep::EdgeId>, size: Size, proofs: Proofs| {
        let ask = BlendAsk {
            edges,
            section: conic,
            size,
        };
        within(proofs, |cx| blend(b, &[ask], cx).map(|d| d.done.body))
    };
    let all = |b: &Brep| -> Vec<FaceId> { b.faces().map(scx_brep::Face::id).collect() };
    // a half-round bar cut flat: its edges between a flat and a wall curved across them
    let bar = cylinder([0.0, 0.0, 0.0], [0.0, 1.0, 0.0], 30.0, 20.0);
    let bulged = cut(
        &bar,
        &crate::sc::block([-40.0, -1.0, -40.0], [80.0, 22.0, 50.0]),
    );
    let at = [(30.0_f64 * 30.0 - 100.0).sqrt(), 10.0, 10.0];
    let faces = (bulged.edge(edges_at(&bulged, &[at])[0]).unwrap().uses())
        .map(|u| u.face().id())
        .collect::<Vec<_>>();
    let angled = |along, angle: f64| {
        Size::Chamfer(Chamfer::DistanceAngle {
            distance: mm(3.0),
            angle,
            along,
        })
    };
    for size in [
        size(By::Chamfer(1.0)),
        size(By::Chamfer(6.0)),
        angled(faces[0], 0.4),
        angled(faces[1], 0.4),
    ] {
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let made = run(&bulged, edges_at(&bulged, &[at]), size.clone(), proofs).unwrap();
            let want = vol(&made);
            for which in [vec![faces[0]], vec![faces[1]], all(&bulged)] {
                let b = nets(&bulged, &which);
                let case = format!("{size:?} {proofs:?} {which:?}");
                let got = run(&b, edges_at(&b, &[at]), size.clone(), proofs);
                let v = clean(
                    &case,
                    &got.unwrap_or_else(|e| panic!("{case}: {e:?}")),
                    5,
                    proofs,
                );
                assert!((v - want).abs() < 1e-5, "{case}: {v}, {want}");
            }
        }
    }
    for x in [0.0, 731.3, 5000.7] {
        let (a, b) = ([x, 0.3 * x, 0.0], [x + 40.0, 0.3 * x, 0.0]);
        let ends = [a, b].map(|c| cylinder(c, [0.0, 0.0, 1.0], 9.0, 20.0));
        let middle = crate::sc::block([a[0], a[1] - 9.0, 0.0], [40.0, 18.0, 20.0]);
        let slot = union(&union(&middle, &ends[0]), &ends[1]);
        let rim = [
            [a[0] + 20.0, a[1] + 9.0, 20.0],
            [a[0] + 20.0, a[1] - 9.0, 20.0],
            [a[0] - 9.0, a[1], 20.0],
            [b[0] + 9.0, a[1], 20.0],
        ];
        // 2/3 of a square millimetre off all along, its centroid 0.4 in from the wall
        let pi = core::f64::consts::PI;
        let want = 20.0 * (720.0 + 81.0 * pi) - 160.0 / 3.0 - 2.0 * pi * (6.0 - 4.0 / 15.0);
        let b = nets(&slot, &all(&slot));
        let got = run(
            &b,
            edges_at(&b, &rim),
            size(By::Chamfer(2.0)),
            Proofs::Sample,
        );
        let v = vol(&got.unwrap_or_else(|e| panic!("{x}: {e:?}")));
        // the nets' blend is a fitted one: 1e-6 over its 350 square millimetres, with room
        assert!((v - want).abs() < 1e-3, "{x}: {v}, {want}");
    }
}
