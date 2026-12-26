// Written for solidcorex. Apache-2.0.
//! Row `PF7157`: a round or a chamfer whose rail runs off a side face, every face of the body a
//! NURBS net and geometry promotion off. The body is a prism 40 long: the section (0, 10),
//! (20, 10), (20, 0), (10 cot a, 0) and its edge at (0, 10), the wedge there `a`.
//!
//! The truths use no kernel code. In polar form about the edge, a square section loses the
//! sector out to the blend or to the floor, whichever is nearer: `rho = r u(phi)` for a size
//! `r`, `10 / sin(phi)` for the floor. The blend is a cone about its apex, so `u` is one
//! function for the whole of a linear law.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::disallowed_methods // the quadratures are the test's own reference
)]

use std::sync::Arc;

use scx_blend::{
    BlendAsk, BlendOptions, Chamfer, EdgeLaw, EdgeOverflow, InsertError, RollWhy, Size, blend_with,
};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::{
    Cx, NoTrace, NotHonoured, Proofs, Scratch, Settings, WarningKind, sampled_warnings,
};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, Entity, UseGeom, VertexId};
use scx_check::{Class, Scope};
use scx_curve::{Curve, Curve2};
use scx_make::{Span, extrude};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Claim, Recorded};
use scx_num::frame::Frame;
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::{Approach, NurbsCurve};
use scx_nurbs_surface::{Net, ParamAxis};
use scx_planar::{Region, Segment};
use scx_surface::Surface;
use scx_surface::blend::{LawRound, Measure, Section};

const LONG: f64 = 40.0;
const HIGH: f64 = 10.0;

/// The blend's reach from the edge at the angle `phi` from the top face, for a size of 1.
#[derive(Clone, Copy)]
enum Shape {
    /// A rolling ball growing `k` a unit of length.
    Ball {
        k: f64,
    },
    Chord,
}

fn reach(phi: f64, a: f64, shape: Shape) -> f64 {
    let c = (phi - a / 2.0).cos();
    match shape {
        // the chord between the two feet, each 1 from the edge
        Shape::Chord => (a / 2.0).cos() / c,
        Shape::Ball { k } => {
            // the ball's centre is `h` off the edge on the bisector
            let h = 1.0 / (a / 2.0).sin();
            if k == 0.0 {
                return h * c - ((h * c).powi(2) - h * h + 1.0).max(0.0).sqrt();
            }
            // the cone about the line from its apex, `x` back along the edge, to the centre
            let x = 1.0 / k;
            let q = x * x + h * h - 1.0;
            let (p, b, e) = ((h * c).powi(2) - q, x * x * h * c, x.powi(4) - q * x * x);
            let d = (b * b - p * e).max(0.0).sqrt();
            [(-b + d) / p, (-b - d) / p]
                .into_iter()
                .filter(|t| *t >= -1e-9)
                .fold(f64::INFINITY, f64::min)
        }
    }
}

/// The volume left by sizes `r0` to `r1`, by midpoint sums at two steps, extrapolated.
fn plain(angle: f64, r0: f64, r1: f64, chord: bool) -> f64 {
    let a = angle.to_radians();
    let shape = if chord {
        Shape::Chord
    } else {
        Shape::Ball {
            k: (r1 - r0) / LONG,
        }
    };
    let total = |n: u32| {
        let mut out = 0.0;
        for i in 0..n {
            // graded, as the blend is tangent to both faces
            let w = (f64::from(i) + 0.5) / f64::from(n);
            let (phi, turn) = (a * w * w * (3.0 - 2.0 * w), 6.0 * w * (1.0 - w));
            let (u, floor) = (reach(phi, a, shape), HIGH / phi.sin());
            for j in 0..n {
                let r = r0 + (r1 - r0) * (f64::from(j) + 0.5) / f64::from(n);
                out += turn * 0.5 * (u * r).min(floor).powi(2);
            }
        }
        out * a * LONG / f64::from(n).powi(2)
    };
    let (t1, t2) = (total(600), total(1200));
    whole(angle) - (t2 + (t2 - t1) / 3.0)
}

fn whole(angle: f64) -> f64 {
    LONG * (200.0 - 50.0 / angle.to_radians().tan())
}

/// The volume left by a ball of radius `r > 10` that touches the top and the far edge of the
/// side face: its centre `r` under the top, `sqrt(r^2 - (r - 10)^2)` from the far edge.
fn far_edge_kept(angle: f64, r: f64) -> f64 {
    let far = HIGH / angle.to_radians().tan();
    kept_beside(far + (r * r - (r - HIGH).powi(2)).sqrt(), r)
}

/// The volume left by a ball of radius `r > 10` that touches the top at x = `c`: the area between
/// its arc and x = 20 is that of the rectangle from x = `c`, plus the arc's.
fn kept_beside(c: f64, r: f64) -> f64 {
    let part = |z: f64| 0.5 * (z * (r * r - z * z).sqrt() + r * r * (z / r).asin());
    LONG * (HIGH * (20.0 - c) + part(r) - part(r - HIGH))
}

struct Prism {
    doc: Document,
    body: Brep,
    edge: EdgeId,
    /// The edge's ends, at x = 0 and x = 40 from the body's own start.
    ends: [VertexId; 2],
    /// Whether geometry promotion is on.
    promote: bool,
}

fn prism(angle: f64, at: f64, nets: bool) -> Prism {
    prism_bowed(angle, at, nets, [0.0; 2])
}

/// [`prism`] with its top and its side face bowed out by `bow` half way across.
fn prism_bowed(angle: f64, at: f64, nets: bool, bow: [f64; 2]) -> Prism {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let body = prism_solid(angle, [at, LONG], bow, cx);
    named(doc, body, Point3::new(at + 0.5 * LONG, 0.0, HIGH), at, nets)
}

/// [`prism_bowed`]'s solid, from x = `at` on for `long`.
fn prism_solid(angle: f64, [at, long]: [f64; 2], bow: [f64; 2], cx: &mut Cx<'_>) -> Brep {
    let foot = HIGH / angle.to_radians().tan();
    let q = [
        Point2::new(0.0, HIGH),
        Point2::new(foot, 0.0),
        Point2::new(20.0, 0.0),
        Point2::new(20.0, HIGH),
    ];
    let segs = q
        .iter()
        .zip(q.iter().cycle().skip(1))
        .enumerate()
        .map(|(k, (a, b))| {
            // the side runs from the edge down, the top back to it
            let out = match k {
                0 => bow[1],
                3 => bow[0],
                _ => 0.0,
            };
            if out == 0.0 {
                return Segment::line(*a, *b);
            }
            let d = *b - *a;
            let n = scx_num::vector2d::Vec2::new(d.y, -d.x) * (4.0 / 3.0 * out / d.length());
            Segment::cubic(*a, *a + d * (1.0 / 3.0) + n, *a + d * (2.0 / 3.0) + n, *b)
        })
        .collect();
    let region = Region::new(segs, vec![], cx.doc.resolution()).unwrap();
    let frame = Frame::new(Point3::new(at, 0.0, 0.0), Vec3::X, Vec3::Y).unwrap();
    let span = Span::new(Length::from_mm(0.0), Length::from_mm(long));
    extrude(&region, &frame, span, cx).unwrap().body
}

/// [`prism_bowed`] of 96 degrees with its top and side bowed by `bow`, on nets with geometry promotion
/// on, its end at x = 40 a net bowed by `end` over z from -5 to 15: a quarter of that off the plane
/// through its corners.
fn prism_ended(bow: [f64; 2], end: f64) -> Prism {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let body = if end == 0.0 {
        prism_solid(96.0, [0.0, LONG], bow, cx)
    } else {
        let whole = prism_solid(96.0, [0.0, LONG + 10.0], bow, cx);
        // the bow is 3/4 of `end` at z = 0 and 10, which are put at x = 40
        let (q, x) = (Point2::new, LONG - 0.75 * end);
        let out = x + 4.0 / 3.0 * end;
        let segs = vec![
            Segment::line(q(-5.0, -5.0), q(x, -5.0)),
            Segment::cubic(
                q(x, -5.0),
                q(out, -5.0 + 20.0 / 3.0),
                q(out, 15.0 - 20.0 / 3.0),
                q(x, 15.0),
            ),
            Segment::line(q(x, 15.0), q(-5.0, 15.0)),
            Segment::line(q(-5.0, 15.0), q(-5.0, -5.0)),
        ];
        let region = Region::new(segs, vec![], cx.doc.resolution()).unwrap();
        let frame = Frame::new(Point3::new(0.0, 30.0, 0.0), -Vec3::Y, Vec3::X).unwrap();
        let span = Span::new(Length::from_mm(0.0), Length::from_mm(40.0));
        let tool = extrude(&region, &frame, span, cx).unwrap().body;
        boolean(&whole, &tool, BooleanOp::Intersect, cx)
            .unwrap()
            .body
    };
    Prism {
        promote: true,
        ..named(doc, body, Point3::new(0.5 * LONG, 0.0, HIGH), 0.0, true)
    }
}

/// `body`'s edge through `mid`, its middle, from x = `at` on, the body's faces as nets where
/// `nets`.
fn named(doc: Document, body: Brep, mid: Point3, at: f64, nets: bool) -> Prism {
    let e = body
        .edges()
        .find(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => {
                (curve.point(interval.mid()) - mid).length() < 1e-6
            }
            EdgeShape::Collapsed => false,
        })
        .unwrap();
    let end = |x: f64| {
        [e.start(), e.end()]
            .into_iter()
            .find(|v| (v.point().x - x).abs() < 1e-6)
            .unwrap()
            .id()
    };
    let (edge, ends) = (e.id(), [end(at), end(at + LONG)]);
    let body = if nets {
        scx_bodyq::nurbs_twin(&body, &[]).unwrap().body
    } else {
        body
    };
    Prism {
        doc,
        body,
        edge,
        ends,
        promote: false,
    }
}

/// How far the bowed end stands past x = 40 at the height `z`: a parabola, 0 at the floor and
/// the top and `bow` half way up.
fn bulge(bow: f64, z: f64) -> f64 {
    bow * (1.0 - (2.0 * z / HIGH - 1.0).powi(2))
}

/// The box 40 x 20 x 10 with the end at x = 40 bowed by `bow` ([`bulge`]), its edge at
/// y = 0, z = 10 the square wedge's, and that edge's ends.
fn bowed(bow: f64) -> Prism {
    bowed_wide(bow, 20.0)
}

/// [`bowed`]'s box, `wide` across instead of 20.
fn bowed_wide(bow: f64, wide: f64) -> Prism {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let q = |x: f64, z: f64| Point2::new(x, z);
    let segs = vec![
        Segment::line(q(0.0, 0.0), q(LONG, 0.0)),
        Segment::cubic(
            q(LONG, 0.0),
            q(LONG + 4.0 / 3.0 * bow, HIGH / 3.0),
            q(LONG + 4.0 / 3.0 * bow, 2.0 * HIGH / 3.0),
            q(LONG, HIGH),
        ),
        Segment::line(q(LONG, HIGH), q(0.0, HIGH)),
        Segment::line(q(0.0, HIGH), q(0.0, 0.0)),
    ];
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    // x and z in the profile's plane, swept along -y from y = `wide`
    let frame = Frame::new(Point3::new(0.0, wide, 0.0), -Vec3::Y, Vec3::X).unwrap();
    let span = Span::new(Length::from_mm(0.0), Length::from_mm(wide));
    let body = extrude(&region, &frame, span, cx).unwrap().body;
    named(doc, body, Point3::new(0.5 * LONG, 0.0, HIGH), 0.0, true)
}

/// The volume left on [`bowed`]'s box: each line along the edge runs to the end's bow at its
/// height, and loses what the ball takes of it, where the law's radius is past `rho / u`: from
/// there on under a rising law, up to there under a falling one. The law runs on past x = 40.
fn plain_bowed(r0: f64, r1: f64, bow: f64) -> f64 {
    let k = (r1 - r0) / LONG;
    let a = core::f64::consts::FRAC_PI_2;
    let total = |n: u32| {
        let mut out = 0.0;
        for i in 0..n {
            let w = (f64::from(i) + 0.5) / f64::from(n);
            let (phi, turn) = (a * w * w * (3.0 - 2.0 * w), 6.0 * w * (1.0 - w));
            let u = reach(phi, a, Shape::Ball { k });
            let top = (u * r0.max(r1 + k * bow.max(0.0))).min(HIGH / phi.sin());
            for j in 0..n {
                let rho = top * (f64::from(j) + 0.5) / f64::from(n);
                let end = LONG + bulge(bow, HIGH - rho * phi.sin());
                let at = ((rho / u - r0) / k).clamp(0.0, end);
                let taken = if k > 0.0 { end - at } else { at };
                out += turn * taken * rho * top;
            }
        }
        out * a / f64::from(n).powi(2)
    };
    let (t1, t2) = (total(600), total(1200));
    whole(90.0) + 2.0 / 3.0 * bow * HIGH * 20.0 - (t2 + (t2 - t1) / 3.0)
}

/// How far `e` is from the crossing of its two faces in `body`, at most, to first order in its
/// distances from them on their images of it; `None` where they touch along it, or an image is none.
fn off_crossing(body: &Brep, e: EdgeId) -> Option<f64> {
    let EdgeShape::Curve { curve, interval } = body.edge(e)?.shape() else {
        return None;
    };
    let on: Vec<_> = body
        .faces()
        .flat_map(|f| f.uses().map(move |u| (f, u)))
        .filter(|(_, u)| u.record().edge == e)
        .collect();
    let mut most = 0.0_f64;
    for k in 0..=64 {
        let t = interval.min() + interval.length() * f64::from(k) / 64.0;
        let off: Vec<_> = on
            .iter()
            .filter_map(|(f, u)| {
                let UseGeom::Pcurve { curve: image, .. } = u.geom() else {
                    return None;
                };
                let at = image.point(t);
                let n = f.surface().normal(at, [Approach::Above; 2])?.as_vec();
                Some((n, (curve.point(t) - f.surface().point(at)).dot(n)))
            })
            .collect();
        let [(n, a), (m, b)] = off[..] else {
            return None;
        };
        let sin = n.cross(m).length();
        if sin < 1e-3 {
            return None;
        }
        most = most.max((a * a + b * b - 2.0 * a * b * n.dot(m)).max(0.0).sqrt() / sin);
    }
    Some(most)
}

/// What `body` states of its edges against what is measured of them on the faces it has: each
/// use's bound against the edge's distance from its image on that face, and each edge's own
/// against its distance from the faces' crossing, to first order in both distances. The edges
/// that fall short, with by how much.
fn overstated(body: &Brep) -> Vec<String> {
    // the rounding of the coordinates themselves
    const NOISE: f64 = 1e-9;
    let mm = |r: Option<&Recorded>| r.map_or(0.0, |r| r.acc.length().mm());
    let mut out = Vec::new();
    for e in body.edges() {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            continue;
        };
        let uses: Vec<_> = body
            .faces()
            .flat_map(|f| f.uses().map(move |u| (f, u)))
            .filter(|(_, u)| u.record().edge == e.id())
            .collect();
        let (mut apart, mut worst, mut touching): (f64, f64, bool) = (0.0, 0.0, false);
        let mut gaps = vec![0.0_f64; uses.len()];
        for k in 0..=64 {
            let t = interval.min() + interval.length() * f64::from(k) / 64.0;
            let c = curve.point(t);
            let mut off = Vec::new();
            for ((f, u), gap) in uses.iter().zip(&mut gaps) {
                let UseGeom::Pcurve { curve: image, .. } = u.geom() else {
                    continue;
                };
                let at = image.point(t);
                let (p, n) = (
                    f.surface().point(at),
                    f.surface().normal(at, [Approach::Above; 2]).unwrap(),
                );
                *gap = gap.max((c - p).length());
                off.push((n.as_vec(), (c - p).dot(n.as_vec())));
            }
            let [(n, a), (m, b)] = off[..] else { continue };
            worst = worst.max(a.abs()).max(b.abs());
            let (cos, sin) = (n.dot(m), n.cross(m).length());
            // two faces that touch along the edge have no crossing to be off
            touching |= sin < 1e-3;
            apart = apart.max((a * a + b * b - 2.0 * a * b * cos).max(0.0).sqrt() / sin);
        }
        for ((f, u), gap) in uses.iter().zip(&gaps) {
            if *gap > mm(u.bound()) + NOISE {
                out.push(format!(
                    "{:?} on {:?}: {gap} over {:?}",
                    e.id(),
                    f.id(),
                    u.bound()
                ));
            }
        }
        let crossing = e.accuracy().is_none_or(|r| match &r.basis {
            Basis::Certified(c) => !matches!(c.claim, Claim::CurveOnSurfaces),
            _ => true,
        });
        let is = if crossing && !touching { apart } else { worst };
        // an edge that states nothing lies within the body's resolution
        let states = e.accuracy().and_then(Recorded::stated);
        let zone = body.resolution().zone();
        if is > states.map_or(zone, Accuracy::length).mm() + NOISE {
            out.push(format!("{:?}: {is} over {:?}", e.id(), e.accuracy()));
        }
    }
    out
}

impl Prism {
    /// The volume, faces and edges of the body blended by `size`, checked whole and clean.
    fn blended(
        &self,
        size: Size,
        proofs: Proofs,
        over: EdgeOverflow,
    ) -> Result<(f64, usize, usize), InsertError> {
        self.blended_all(vec![(self.edge, size)], proofs, over)
    }

    /// [`Self::blended`], every edge of `sizes` by its own in one call.
    fn blended_all(
        &self,
        sizes: Vec<(EdgeId, Size)>,
        proofs: Proofs,
        over: EdgeOverflow,
    ) -> Result<(f64, usize, usize), InsertError> {
        let (body, v) = self.made(sizes, proofs, over)?;
        Ok((v, body.faces().len(), body.edges().len()))
    }

    /// [`Self::blended_all`]'s body, checked, and its volume.
    fn made(
        &self,
        sizes: Vec<(EdgeId, Size)>,
        proofs: Proofs,
        over: EdgeOverflow,
    ) -> Result<(Brep, f64), InsertError> {
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let settings = Settings::new()
            .with_proofs(proofs)
            .with_geometry_promotion_disabled(!self.promote);
        let cx = &mut Cx::new(&self.doc, &settings, &mut scratch, &stop, &NoTrace);
        let asks: Vec<BlendAsk> = sizes
            .into_iter()
            .map(|(edge, size)| BlendAsk {
                edges: vec![edge],
                section: if matches!(size, Size::Chamfer(_)) {
                    Section::Chord
                } else {
                    Section::Circle
                },
                size,
            })
            .collect();
        let opts = BlendOptions {
            edge_overflow: over,
            ..BlendOptions::default()
        };
        let body = blend_with(&self.body, &asks, &opts, cx)?.done.body;
        let v = volume(
            &body,
            RelAccuracy::new(1e-10).unwrap(),
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &Stop::new(),
        )
        .unwrap();
        let check = scx_check::check(&body, cx, Scope::Full).unwrap();
        assert_eq!(check.class, Class::Solid, "{:?}", check.list);
        assert!(check.list.is_empty(), "{:?}", check.list);
        assert!(check.undecided.is_empty(), "{:?}", check.undecided);
        println!("{proofs:?} {:.6} {:?}", v.value, sampled_warnings(&body));
        let over = overstated(&body);
        assert!(over.is_empty(), "{over:#?}");
        Ok((body, v.value))
    }

    fn law(&self, r0: f64, r1: f64) -> Size {
        law_from(self.ends[0], r0, r1)
    }

    /// The edge through `mid`, its middle, and its end at x = 0.
    fn other(&self, mid: Point3) -> (EdgeId, VertexId) {
        let e = self
            .body
            .edges()
            .find(|e| match e.shape() {
                EdgeShape::Curve { curve, interval } => {
                    (curve.point(interval.mid()) - mid).length() < 1e-6
                }
                EdgeShape::Collapsed => false,
            })
            .unwrap();
        let at = [e.start(), e.end()]
            .into_iter()
            .find(|v| v.point().x.abs() < 1e-6);
        (e.id(), at.unwrap().id())
    }
}

/// The linear law `r0` to `r1` along an edge from its end `from`.
fn law_from(from: VertexId, r0: f64, r1: f64) -> Size {
    let r = [r0, r1].map(Length::from_mm);
    Size::law(EdgeLaw::new(Measure::Radius, LawRound::RollingBall, &r, from).unwrap())
}

const PROOFS: [Proofs; 2] = [Proofs::Sample, Proofs::Prove];

/// The quadratures' own error is well inside this: 1e-3 of some 7,500 mm^3 on the bowed end,
/// whose integrand has a crease, and less elsewhere.
fn near(got: f64, truth: f64, what: &str) {
    assert!((got - truth).abs() < 1e-3, "{what}: {got} against {truth}");
}

/// The case reported: a law from 1 to 14 on a wedge of 96 degrees, its rail off the side face
/// from about r 11 on, and its neighbours: a smaller end, a square wedge, and the body far out.
#[test]
fn a_law_that_runs_off_a_net_side_is_cut_at_the_floor() {
    for proofs in PROOFS {
        for (angle, at, r1) in [
            (96.0, 0.0, 14.0),
            (96.0, 0.0, 12.0),
            (90.0, 0.0, 14.0),
            (96.0, 2000.0, 14.0),
        ] {
            let p = prism(angle, at, true);
            let what = format!("{angle} at {at} to {r1} {proofs:?}");
            let got = p
                .blended(p.law(1.0, r1), proofs, EdgeOverflow::KeepEdges)
                .unwrap_or_else(|e| panic!("{what}: {e:?}"));
            near(got.0, plain(angle, 1.0, r1, false), &what);
            assert_eq!((got.1, got.2), (7, 15), "{what}");
        }
    }
}

/// The law falling along the edge is the rising one seen from the other end.
#[test]
fn a_falling_law_is_the_rising_one_turned_round() {
    let p = prism(96.0, 0.0, true);
    for proofs in PROOFS {
        let got = p
            .blended(p.law(14.0, 1.0), proofs, EdgeOverflow::KeepEdges)
            .unwrap();
        near(got.0, plain(96.0, 1.0, 14.0, false), "falling");
    }
}

/// An end face that is no plane, on nets: the round runs on to it, whichever way the law runs
/// and whichever way the end is bowed.
#[test]
fn a_law_past_a_net_side_ends_on_a_bowed_net_end() {
    let mut off = Vec::new();
    for bow in [3.0, -3.0] {
        let p = bowed(bow);
        // (14 to 1 has no ball past x = 43.08: the outward end stands too near that for the round
        // to run past it, and is refused)
        let falling = if bow > 0.0 { 5.0 } else { 1.0 };
        for (r0, r1) in [(1.0, 14.0), (14.0, falling)] {
            let truth = plain_bowed(r0, r1, bow);
            for proofs in PROOFS {
                let what = format!("bow {bow}, {r0} to {r1} {proofs:?}");
                match p.blended(p.law(r0, r1), proofs, EdgeOverflow::KeepEdges) {
                    Ok(got) if (got.0 - truth).abs() < 1e-3 => {}
                    Ok(got) => off.push(format!("{what}: {} against {truth}", got.0)),
                    Err(e) => off.push(format!("{what}: {e:?}")),
                }
            }
        }
    }
    assert!(off.is_empty(), "{off:#?}");
}

/// Two edges of one call, 60 apart, each with a law that runs off its own side face and on to the
/// one bowed end: each takes what it takes alone.
#[test]
fn two_edges_of_one_call_each_end_on_a_bowed_net_end() {
    const WIDE: f64 = 60.0;
    let mut off = Vec::new();
    for bow in [3.0, -3.0] {
        let p = bowed_wide(bow, WIDE);
        let (far, from) = p.other(Point3::new(0.5 * LONG, WIDE, HIGH));
        let section = LONG * HIGH + 2.0 / 3.0 * bow * HIGH;
        let left = |r0: f64, r1: f64| section * 20.0 - plain_bowed(r0, r1, bow);
        for second in [(1.0, 14.0), (14.0, 5.0)] {
            let truth = section * WIDE - left(1.0, 14.0) - left(second.0, second.1);
            for proofs in PROOFS {
                let sizes = vec![
                    (p.edge, p.law(1.0, 14.0)),
                    (far, law_from(from, second.0, second.1)),
                ];
                let what = format!("bow {bow}, second {second:?} {proofs:?}");
                match p.blended_all(sizes, proofs, EdgeOverflow::KeepEdges) {
                    Ok(got) if (got.0 - truth).abs() < 2e-3 => {}
                    Ok(got) => off.push(format!("{what}: {} against {truth}", got.0)),
                    Err(e) => off.push(format!("{what}: {e:?}")),
                }
            }
        }
    }
    assert!(off.is_empty(), "{off:#?}");
}

/// How far the crease of [`creased`] draws the `k`-th of a cubic's 7 control points out, of 1 at
/// the crease: the points of the straight rise to it and fall from it.
fn tent(k: usize) -> f64 {
    let k = f64::from(u32::try_from(k).unwrap());
    1.0 - (k / 3.0 - 1.0).abs()
}

/// `c`, one cubic piece, in two that meet at its middle, that point drawn out by `by`.
fn folded<const D: usize>(c: &NurbsCurve<D>, by: [f64; D]) -> NurbsCurve<D> {
    let c = c.insert_knot(c.domain().mid(), 3).unwrap();
    assert_eq!(c.points().len(), 7);
    let points = c.points().iter().enumerate().map(|(k, q)| {
        let mut q = *q;
        for (x, d) in q.iter_mut().zip(by) {
            *x += tent(k) * d;
        }
        q
    });
    NurbsCurve::new(c.knot_vector().clone(), points.collect(), None).unwrap()
}

/// The square prism, every face a net, its side one cubic net in two pieces that meet half way down
/// on a line along the edge, drawn out of the body there by `out`: a crease 22.6 degrees sharp for
/// `out` 1 or -1, 1.1 for 0.05. (The side is bowed out
/// by 1e-6 all the same, so that it is written as a cubic.)
fn creased(out: f64) -> Prism {
    let p = prism_bowed(90.0, 0.0, false, [0.0, 1e-6]);
    let by = Vec3::new(0.0, -out, 0.0);
    let (side, net) = p
        .body
        .faces()
        .find_map(|f| match f.surface() {
            Surface::Nurbs(n) => Some((f.id(), n.clone())),
            _ => None,
        })
        .expect("the bowed side is a net");
    let axis = if net.degree(ParamAxis::U) == 3 {
        ParamAxis::U
    } else {
        ParamAxis::V
    };
    let mid = net.knot_vector(axis).domain().mid();
    let cut = net.insert_knot(axis, mid, 3).unwrap();
    let old = cut.points();
    let points = old
        .rows()
        .enumerate()
        .flat_map(|(i, row)| {
            row.iter().enumerate().map(move |(j, q)| {
                let k = if axis == ParamAxis::U { i } else { j };
                [q[0], q[1] - tent(k) * out, q[2]]
            })
        })
        .collect();
    let points = Net::new(old.nrows(), old.ncols(), points).unwrap();
    let new = Surface::Nurbs(Arc::new(cut.with_points(points).unwrap()));
    let mut draft = p.body.edit();
    draft.face_mut(side).unwrap().surface = new;
    // the side's two curved edges, and their images on the end faces
    let mut bent = 0;
    for e in p.body.edges() {
        let EdgeShape::Curve {
            curve: Curve::Nurbs(c),
            interval,
        } = e.shape()
        else {
            continue;
        };
        bent += 1;
        draft.edge_mut(e.id()).unwrap().shape = EdgeShape::Curve {
            curve: Curve::Nurbs(Arc::new(folded(c, [by.x, by.y, by.z]))),
            interval: *interval,
        };
    }
    assert_eq!(bent, 2, "the side's ends");
    for f in p.body.faces() {
        let Surface::Plane(on) = f.surface() else {
            continue;
        };
        let (x, y) = (Vec3::from(on.frame().x()), Vec3::from(on.frame().y()));
        for l in &mut draft.face_mut(f.id()).unwrap().loops {
            for u in &mut l.uses {
                if let UseGeom::Pcurve {
                    curve: Curve2::Nurbs(c),
                    ..
                } = &mut u.geom
                {
                    let new = folded(c, [by.dot(x), by.dot(y)]);
                    *c = Arc::new(new);
                }
            }
        }
    }
    let body = draft.finish(&p.doc).unwrap().0;
    named(p.doc, body, Point3::new(0.5 * LONG, 0.0, HIGH), 0.0, true)
}

/// The square prism, every face a net, its side with a knot as heavy as the degree half way down and
/// no crease.
fn knotted() -> Prism {
    let mut p = prism(90.0, 0.0, true);
    let side = p
        .body
        .faces()
        .find(|f| {
            f.uses().all(|u| {
                let e = p.body.edge(u.record().edge).unwrap();
                [e.start(), e.end()]
                    .iter()
                    .all(|v| v.point().y.abs() < 1e-9)
            })
        })
        .unwrap();
    let Surface::Nurbs(n) = side.surface() else {
        panic!("the side is a net");
    };
    // the direction down the side
    let d = n.domain();
    let z = |u: f64, v: f64| side.surface().point(Point2::new(u, v)).z;
    let axis = if (z(d.x_max(), d.y_min()) - z(d.x_min(), d.y_min())).abs() > 1.0 {
        ParamAxis::U
    } else {
        ParamAxis::V
    };
    let mid = n.knot_vector(axis).domain().mid();
    let cut = n.insert_knot(axis, mid, n.degree(axis)).unwrap();
    let id = side.id();
    let mut draft = p.body.edit();
    draft.face_mut(id).unwrap().surface = Surface::Nurbs(Arc::new(cut));
    p.body = draft.finish(&p.doc).unwrap().0;
    p
}

/// A side face with a real crease along the edge, which the ball would leave on one side to land
/// on the other: refused, drawn out or in, whichever way the law runs. The square side with such a
/// knot and no crease is the square side.
#[test]
fn a_law_over_a_crease_in_a_net_side_is_refused() {
    let (flat, truth) = (knotted(), plain(90.0, 1.0, 14.0, false));
    for proofs in PROOFS {
        for (r0, r1) in [(1.0, 14.0), (14.0, 1.0)] {
            let run = |p: &Prism| p.blended(p.law(r0, r1), proofs, EdgeOverflow::KeepEdges);
            let got = run(&flat).unwrap_or_else(|e| panic!("{r0} to {r1} {proofs:?}: {e:?}"));
            near(got.0, truth, "with the knot");
            for out in [1.0, -1.0, 0.2, -0.2, 0.05, -0.05] {
                let got = run(&creased(out));
                assert!(
                    matches!(
                        got,
                        Err(InsertError::Plan(_) | InsertError::Unrolled { .. })
                    ),
                    "out {out}, {r0} to {r1} {proofs:?}: {got:?}"
                );
            }
        }
    }
}

/// A chamfer wider than the side face, on nets.
#[test]
fn a_chamfer_past_a_net_side_is_cut_at_the_floor() {
    let p = prism(96.0, 0.0, true);
    for proofs in PROOFS {
        let size = Size::Chamfer(Chamfer::Equal(Length::from_mm(11.0)));
        let got = p.blended(size, proofs, EdgeOverflow::KeepEdges).unwrap();
        near(got.0, plain(96.0, 11.0, 11.0, true), "chamfer");
    }
}

/// A constant round wholly past the side face obeys the setting for the far edge the same on
/// nets as on planes: kept (the default), the ball touches it; rolled past, the round is cut
/// at the floor.
#[test]
fn a_constant_round_past_the_side_is_one_body_on_nets_and_planes() {
    let kept = far_edge_kept(96.0, 12.0);
    let past = plain(96.0, 12.0, 12.0, false);
    assert!((kept - past).abs() > 9.0, "{kept} {past}");
    for proofs in PROOFS {
        for nets in [false, true] {
            let p = prism(96.0, 0.0, nets);
            for (over, truth) in [
                (EdgeOverflow::KeepEdges, kept),
                (EdgeOverflow::RollPast, past),
            ] {
                let what = format!("nets {nets} {over:?} {proofs:?}");
                let got = p
                    .blended(Size::Radius(Length::from_mm(12.0)), proofs, over)
                    .unwrap_or_else(|e| panic!("{what}: {e:?}"));
                near(got.0, truth, &what);
            }
        }
    }
}

/// Faces that are planes only to within the tolerance, geometry promotion off: the top, the side
/// or both bowed out by 1e-6. The ball touches the same far edge, and what the planes stand off
/// the nets is within the 1e-3 the volume is held to (1e-6 over 20 x 40).
#[test]
fn a_constant_round_past_a_side_bowed_within_the_tolerance_keeps_the_edge() {
    for bow in [[1e-6, 0.0], [0.0, 1e-6], [1e-6, 1e-6]] {
        let p = prism_bowed(96.0, 0.0, true, bow);
        for proofs in PROOFS {
            let what = format!("bow {bow:?} {proofs:?}");
            let got = p
                .blended(
                    Size::Radius(Length::from_mm(12.0)),
                    proofs,
                    EdgeOverflow::KeepEdges,
                )
                .unwrap_or_else(|e| panic!("{what}: {e:?}"));
            near(got.0, far_edge_kept(96.0, 12.0), &what);
        }
    }
}

/// The top a net bowed by 3e-6, out or in: near its middle, where the ball touches it, it is so far
/// from the plane through its corners, which the round is swept on. The round's arcs on the end
/// faces end there: one that states a figure states no less than that, and one that states none lies
/// within the body's resolution, which is more ([`overstated`] measures every edge).
#[test]
fn a_round_on_a_bowed_top_states_no_less_than_its_distance_from_the_plane_through_the_edge() {
    let stated = |bow: f64, proofs: Proofs| {
        let p = prism_bowed(96.0, 0.0, true, [bow, 0.0]);
        let size = Size::Radius(Length::from_mm(12.0));
        let (body, _) = p
            .made(vec![(p.edge, size)], proofs, EdgeOverflow::KeepEdges)
            .unwrap_or_else(|e| panic!("bow {bow} {proofs:?}: {e:?}"));
        // where the arc from the top to the far edge is half way on the section
        let mid = body
            .edges()
            .filter_map(|e| {
                let EdgeShape::Curve { curve, interval } = e.shape() else {
                    return None;
                };
                let m = curve.point(interval.mid());
                let end = m.x.abs().min((m.x - LONG).abs()) < 1e-3;
                (end && m.z > 5.0 && m.z < 9.0 && m.y < 8.0).then(|| {
                    let states = e.accuracy().and_then(Recorded::stated);
                    let zone = body.resolution().zone();
                    states.map_or(zone, Accuracy::length).mm()
                })
            })
            .collect::<Vec<_>>();
        assert_eq!(mid.len(), 2, "bow {bow} {proofs:?}: {mid:?}");
        mid.into_iter().fold(f64::MAX, f64::min)
    };
    // where the ball touches the top: under it by its radius, on the far edge
    let foot = HIGH / 96.0_f64.to_radians().tan() + (144.0_f64 - 4.0).sqrt();
    // the parabola over the top, 0 at y = 0 and 20
    let off = 3e-6 * (1.0 - (foot / 10.0 - 1.0).powi(2));
    assert!(off > 2.9e-6, "{off}");
    for proofs in PROOFS {
        for bow in [3e-6, -3e-6] {
            let states = stated(bow, proofs);
            println!("bow {bow} {proofs:?}: {states} against {off}");
            assert!(states >= off, "bow {bow} {proofs:?}: {states} under {off}");
        }
    }
}

/// The top bowed by 6e-6, more than half the body's resolution off the plane through its corners and
/// less than all of it: not held to that plane, so the round rolls past the far edge, and says so.
#[test]
fn a_top_over_half_the_resolution_off_its_plane_rolls_past_with_a_warning() {
    let past = plain(96.0, 12.0, 12.0, false);
    for proofs in PROOFS {
        let p = prism_bowed(96.0, 0.0, true, [6e-6, 0.0]);
        let size = Size::Radius(Length::from_mm(12.0));
        let (_, v) = p
            .made(vec![(p.edge, size)], proofs, EdgeOverflow::KeepEdges)
            .unwrap_or_else(|e| panic!("{proofs:?}: {e:?}"));
        assert!((v - past).abs() < 4e-3, "{proofs:?}: {v} against {past}");
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let settings = Settings::new()
            .with_proofs(proofs)
            .with_geometry_promotion_disabled(true);
        let cx = &mut Cx::new(&p.doc, &settings, &mut scratch, &stop, &NoTrace);
        let ask = BlendAsk {
            edges: vec![p.edge],
            section: Section::Circle,
            size: Size::Radius(Length::from_mm(12.0)),
        };
        let got = blend_with(&p.body, &[ask], &BlendOptions::default(), cx).unwrap();
        let said = got.done.report.warnings.iter().any(|w| {
            w.entity == Entity::Edge(p.edge)
                && w.kind
                    == WarningKind::PickNotHonoured {
                        why: NotHonoured::EdgeRolledPast,
                    }
        });
        assert!(said, "{proofs:?}: {:?}", got.done.report.warnings);
    }
}

/// Row `PF8484`: the end a net standing out of its plane. The Boolean that cuts it states a distance
/// on its edge with the floor, inside the resolution, which says no more than an edge that states
/// nothing: the edge stays the line it is when the end is put on its plane. Met again it is not
/// found, and the round was refused `GapDoesNotClose`. The volume is the closed
/// form's and what the end's bow adds over the section left, also in by as much.
#[test]
fn a_round_rolls_past_beside_an_end_that_stands_out_of_its_plane() {
    let r = 12.0;
    let touch = r / 48.0_f64.to_radians().tan();
    // the bow over z from -5 to 15, past x = 40, times the section's width at z; z = 10 - 10 w^2,
    // as the width's slope is unbounded where the ball touches the top
    let n = 2000_u32;
    let per_bow = (0..n).fold(0.0, |sum, i| {
        let w = (f64::from(i) + 0.5) / f64::from(n);
        let z = HIGH * (1.0 - w * w);
        let wide = 20.0 - touch + (r * r - (z - (HIGH - r)).powi(2)).sqrt();
        let u = (z + 5.0) / 20.0;
        sum + wide * (4.0 * u * (1.0 - u) - 0.75) * 2.0 * HIGH * w / f64::from(n)
    });
    for end in [1e-7, 1e-6, 9e-6, -9e-6, 1e-5] {
        let p = prism_ended([0.0; 2], end);
        for proofs in PROOFS {
            let size = Size::Radius(Length::from_mm(r));
            let (v, faces, edges) = p
                .blended(size, proofs, EdgeOverflow::RollPast)
                .unwrap_or_else(|e| panic!("end {end:e} {proofs:?}: {e:?}"));
            let truth = kept_beside(touch, r) + per_bow * end;
            // the volume is asked to 1e-10 of itself, 7.2e-7
            assert!(
                (v - truth).abs() < 2e-6,
                "end {end:e} {proofs:?}: {v} against {truth}"
            );
            assert_eq!((faces, edges), (6, 12), "end {end:e} {proofs:?}");
        }
    }
}

/// [`prism_bowed`] of 96 degrees with its top bowed by `bow`, every face a net, and a square
/// hole through it from the top to the floor about (20, 5), `HOLE` to each side and turned by 30
/// degrees, inside the strip a round of 12 takes. (A round hole's edge on the top is no line, and the
/// far edge is not kept beside one, on planes either.)
fn prism_holed(bow: f64) -> Prism {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let cx = &mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let whole = prism_solid(96.0, [0.0, LONG], [bow, 0.0], cx);
    let up = Frame::new(Point3::new(0.5 * LONG, 5.0, -5.0), Vec3::Z, Vec3::X).unwrap();
    let corners = [[1.0, 1.0], [-1.0, 1.0], [-1.0, -1.0], [1.0, -1.0]].map(|[a, b]| turned(a, b));
    let next = corners.iter().cycle().skip(1);
    let segs = corners
        .iter()
        .zip(next)
        .map(|(a, b)| Segment::line(*a, *b))
        .collect();
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let span = Span::new(Length::from_mm(0.0), Length::from_mm(20.0));
    let drill = extrude(&region, &up, span, cx).unwrap().body;
    let body = boolean(&whole, &drill, BooleanOp::Subtract, cx)
        .unwrap()
        .body;
    named(doc, body, Point3::new(0.5 * LONG, 0.0, HIGH), 0.0, true)
}

const HOLE: f64 = 1.5;

/// The point `(a, b)` of the square hole, each from -1 to 1, off its middle.
fn turned(a: f64, b: f64) -> Point2 {
    let (sin, cos) = (30.0_f64.to_radians().sin(), 30.0_f64.to_radians().cos());
    Point2::new(HOLE * (a * cos - b * sin), HOLE * (a * sin + b * cos))
}

/// A hole the kept round crosses: its rim on the round is marched, and states a figure. With the top
/// bowed by 3e-6 it states what the round's plane is off the top as well.
#[test]
fn a_hole_s_rim_on_a_kept_round_states_what_the_top_is_off_its_plane() {
    let foot = HIGH / 96.0_f64.to_radians().tan() + (144.0_f64 - 4.0).sqrt();
    // the hole's column under the round, by midpoint sums across it
    let n = 400;
    let at = |k: i32| 2.0 * (f64::from(k) + 0.5) / f64::from(n) - 1.0;
    let column: f64 = (0..n * n)
        .map(|k| {
            let y = 5.0 + turned(at(k % n), at(k / n)).y;
            let under = HIGH - 12.0 + (144.0 - (y - foot).powi(2)).sqrt();
            under * (2.0 * HOLE / f64::from(n)).powi(2)
        })
        .sum();
    let truth = far_edge_kept(96.0, 12.0) - column;
    for proofs in PROOFS {
        let states = |bow: f64| {
            let p = prism_holed(bow);
            let size = Size::Radius(Length::from_mm(12.0));
            let (body, v) = p
                .made(vec![(p.edge, size)], proofs, EdgeOverflow::KeepEdges)
                .unwrap_or_else(|e| panic!("bow {bow} {proofs:?}: {e:?}"));
            assert!((v - truth).abs() < 4e-3, "bow {bow}: {v} against {truth}");
            let on_rim = |m: Point3| {
                let out = (m.x - 0.5 * LONG).hypot(m.y - 5.0);
                out < 1.5 * HOLE && m.z > 5.0 && m.z < 9.99
            };
            // (not the hole's own upright edges)
            let level = |c: &Curve, over: &scx_num::extent1d::Extent1d| {
                let (p, q) = (c.point(over.min()), c.point(over.max()));
                (p.x - q.x).hypot(p.y - q.y) > 1.0
            };
            let mut stated = Vec::new();
            for e in body.edges() {
                let EdgeShape::Curve { curve, interval } = e.shape() else {
                    continue;
                };
                let ends = [interval.min(), interval.mid(), interval.max()];
                if ends.iter().all(|&t| on_rim(curve.point(t))) && level(curve, interval) {
                    let s = e.accuracy().and_then(Recorded::stated);
                    let s = s.unwrap_or_else(|| {
                        panic!("bow {bow} {proofs:?}: {:?} states nothing", e.id())
                    });
                    stated.push(s.length().mm());
                }
            }
            // one edge to each side of the hole
            assert_eq!(stated.len(), 4, "bow {bow} {proofs:?}: {stated:?}");
            stated
        };
        let most = states(0.0).into_iter().reduce(f64::max).unwrap();
        let least = states(3e-6).into_iter().reduce(f64::min).unwrap();
        println!("{proofs:?}: flat {most}, bowed {least}, volume {truth}");
        assert!(most < 1e-9, "{proofs:?}: {most}");
        assert!(least >= most + 2.9e-6, "{proofs:?}: {most} {least}");
    }
}

/// The top and the side bowed by 3.7e-6 each, the end 4e-6 off the plane through its corners. Two
/// faces alone, or the end alone, are built on those planes; the three together are farther from them
/// than the body's resolution, and the far edge the ball is decided to touch is named, not rolled past.
#[test]
fn faces_and_an_end_too_far_from_their_planes_together_do_not_pass_the_far_edge() {
    let size = || Size::Radius(Length::from_mm(12.0));
    let (kept, past) = (far_edge_kept(96.0, 12.0), plain(96.0, 12.0, 12.0, false));
    let (faces, end) = ([3.7e-6; 2], 1.6e-5);
    for proofs in PROOFS {
        // (the end alone is not proved on its plane: Prove does not keep the edge, row PF7782)
        let alone = [(faces, 0.0), ([0.0; 2], end)];
        let built = if proofs == Proofs::Prove { 1 } else { 2 };
        for (bow, end) in alone.into_iter().take(built) {
            let what = format!("faces {bow:?}, end {end} {proofs:?}");
            let got = prism_ended(bow, end)
                .blended(size(), proofs, EdgeOverflow::KeepEdges)
                .unwrap_or_else(|e| panic!("{what}: {e:?}"));
            // (the bows' own volume is 5e-3 at most)
            println!("{what}: {} against {kept}", got.0);
            assert!(
                (got.0 - kept).abs() < 6e-3,
                "{what}: {} against {kept}",
                got.0
            );
        }
        let got = prism_ended(faces, end).blended(size(), proofs, EdgeOverflow::KeepEdges);
        println!("together {proofs:?}: {got:?}");
        match got.expect_err("the far edge") {
            InsertError::Unrolled {
                why: RollWhy::FarEdge { .. },
                ..
            } => {}
            e => panic!("{proofs:?}: {e:?}"),
        }
        // asked to roll past the edge, it does, with promotion on or off
        for promote in [false, true] {
            let p = Prism {
                promote,
                ..prism_ended([6e-6, 0.0], 1e-5)
            };
            let got = p.blended(size(), proofs, EdgeOverflow::RollPast);
            println!("past, promote {promote} {proofs:?}: {got:?} against {past}");
            let got = got.unwrap_or_else(|e| panic!("past, promote {promote} {proofs:?}: {e:?}"));
            assert!((got.0 - past).abs() < 5e-3, "{} against {past}", got.0);
        }
    }
}

/// A flat side beside a top that is really curved, bowed by 0.05: the round wider than the side does
/// the same whether the side is written as a plane or as a net.
#[test]
fn a_flat_side_beside_a_curved_top_does_the_same_as_a_plane_and_as_a_net() {
    for proofs in PROOFS {
        let [plane, net] = [false, true].map(|nets| {
            let got = prism_bowed(96.0, 0.0, nets, [0.05, 0.0]).blended(
                Size::Radius(Length::from_mm(12.0)),
                proofs,
                EdgeOverflow::KeepEdges,
            );
            println!("side a net {nets} {proofs:?}: {got:?}");
            got
        });
        match (&plane, &net) {
            (Ok(a), Ok(b)) => near(b.0, a.0, &format!("{proofs:?}")),
            (Err(a), Err(b)) => assert_eq!(
                core::mem::discriminant(a),
                core::mem::discriminant(b),
                "{a:?} {b:?}"
            ),
            _ => panic!("{proofs:?}: a plane {plane:?}, a net {net:?}"),
        }
    }
}

/// The truths themselves, against the figures an independent program gives.
/// Row `PF8316`: two nets a Boolean reads as the planes they are nearest to cross off the
/// planes' line by both distances at once, and the edge states that, not the larger of the two.
#[test]
fn an_edge_between_two_nets_read_as_planes_states_its_distance_from_their_crossing() {
    for (top, end) in [(3e-6, 3e-6), (-3e-6, 3e-6), (5e-6, -3e-6), (-5e-6, -5e-6)] {
        let p = prism_ended([top, 0.0], end);
        let mut both = 0;
        for e in p.body.edges() {
            let Some(states) = e.accuracy().and_then(Recorded::stated) else {
                continue;
            };
            let (states, is) = (states.length().mm(), off_crossing(&p.body, e.id()).unwrap());
            assert!(
                states >= is,
                "{top:e} {end:e} {:?}: {is} over {states}",
                e.id()
            );
            // here the top is 0.68 of its bow off its plane and the end 0.07; the end's bound is
            // over its whole face, 0.68 of its bow, and the two planes are square to one another
            let far = f64::hypot(0.68 * top, 0.07 * end);
            let bound = f64::hypot(0.68 * top, 0.68 * end);
            both += usize::from((is - far).abs() < 1e-3 * far && states < 1.001 * bound);
        }
        assert_eq!(both, 1, "{top:e} {end:e}: the top's edge at the end");
    }
}

/// Row `PF8316`: the same edge on the body a round rolls past, which keeps the figure and owes
/// a proof besides ([`overstated`] reads every edge).
#[test]
fn a_round_past_the_side_of_two_bowed_nets_overstates_no_edge() {
    let size = Size::Radius(Length::from_mm(12.0));
    for (top, end) in [(3e-6, 3e-6), (-3e-6, -3e-6)] {
        let p = Prism {
            promote: false,
            ..prism_ended([top, 0.0], end)
        };
        for proofs in PROOFS {
            let got = p.blended(size.clone(), proofs, EdgeOverflow::RollPast);
            assert!(got.is_ok(), "{top:e} {end:e} {proofs:?}: {got:?}");
        }
    }
}

/// Row `PF8120`: the top's net, bowed, is read as a plane 0.68 of its bow over the edge. From a bow
/// of 3.4e-6 to 7.3e-6 the round was refused (`NotExact`): its section was read from the net's
/// tangent plane at the edge, whose foot stood 1.48 of the bow off that plane. The section is read
/// from the plane now, and where the plane stands more than 2.5e-6 off the edge (a bow of 3.7e-6)
/// the round is traced on the net itself, as it is where the net is no plane at all.
#[test]
fn a_round_on_a_net_read_as_a_plane_stands_on_that_plane() {
    let r = 12.0;
    let touch = r / 48.0_f64.to_radians().tan();
    // a top higher by `b` at the foot moves the ball by (b / tan 84, b), along the side; the arc
    // from the foot to the floor sweeps the chord's normal times that
    let floor = touch - (r * r - (HIGH - r).powi(2)).sqrt();
    let swept = (touch - floor) - HIGH * 6.0_f64.to_radians().tan();
    // the net's bow over y, whole at y = 10: at the foot, and over what is left of the top
    let w = touch / 10.0 - 1.0;
    let foot = 1.0 - w * w;
    let left = 10.0 * ((1.0 - w) - (1.0 - w.powi(3)) / 3.0);
    for bow in [1e-6, 3e-6, 3.5e-6, 5e-6, -5e-6, 7e-6, 9e-6] {
        for promote in [true, false] {
            let p = Prism {
                promote,
                ..prism_ended([bow, 0.0], 0.0)
            };
            // where the net is read as the plane the ball touches at the edge's own height, not
            // at the net's over the foot
            let off = if promote && bow.abs() < 3.6e-6 {
                foot * bow.abs() * swept * LONG
            } else {
                0.0
            };
            for proofs in PROOFS {
                let size = Size::Radius(Length::from_mm(r));
                let (v, faces, edges) = p
                    .blended(size, proofs, EdgeOverflow::RollPast)
                    .unwrap_or_else(|e| panic!("top {bow:e} {promote} {proofs:?}: {e:?}"));
                let truth = kept_beside(touch, r) + LONG * (left + foot * swept) * bow;
                assert!(
                    (v - truth).abs() < 1.05 * off + 4e-6,
                    "top {bow:e} {promote} {proofs:?}: {v} against {truth}, {off:e} allowed"
                );
                assert_eq!((faces, edges), (6, 12), "top {bow:e} {promote} {proofs:?}");
            }
        }
    }
}

#[test]
fn the_truths_are_the_independent_figures() {
    for (got, want) in [
        (plain(96.0, 1.0, 14.0, false), 7752.892460),
        (plain(96.0, 1.0, 12.0, false), 7866.932663),
        (plain(90.0, 1.0, 14.0, false), 7418.527556),
        (far_edge_kept(96.0, 12.0), 7255.909685),
        (plain_bowed(1.0, 14.0, 3.0), 7742.518691),
    ] {
        near(got, want, "truth");
    }
}
