// Written for solidcorex. Apache-2.0.
//! A display mesh made through a [`DisplayCache`] is the one made afresh, to the bit, whatever
//! edits came before it: walks of trim edits on one curved face, an edit undone and redone, a
//! net changed at one control point, and a call that ran out or was stopped half way.
//!
//! Each body is one trimmed curved face as a sheet: a rectangle of the face's parameters with
//! rectangular openings, every edge an iso curve with its exact pcurve.

#![allow(
    missing_docs,
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::panic
)]

use std::sync::Arc;

use scx_brep::{
    Brep, Document, Draft, EdgeGeom, EdgeId, EdgeShape, EdgeUse, FaceRecord, LoopRecord, RegionId,
    ShellRecord, UseGeom, VertexRecord,
};
use scx_curve::{Circle, Curve, Curve2, Line, Line2};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::fmath::{cos, sin};
use scx_num::frame::{Frame, Sense};
use scx_num::units::Length;
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_surface::{Cylinder, Surface, Torus};
use scx_tess::{DisplayCache, DisplayMesh, TessSpec, display_mesh, display_mesh_cached};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// A rectangle `[a0, b0, a1, b1]` of a face's own coordinates: an angle and a height on the
/// cylinder, two angles on the torus, the net's parameters.
type Rect = [f64; 4];

#[derive(Clone)]
enum Base {
    /// A cylinder of this radius about z.
    Cylinder(f64),
    /// A ring torus of these radii about z.
    Torus(f64, f64),
    Net(Arc<NurbsSurface<3>>),
}

/// A bicubic net 100 mm square, its points' heights up to 6 mm, one of them raised.
fn net(raise: f64) -> Base {
    net_of(|i, j| {
        let z = 3.0 * sin(1.7 * i as f64) + 3.0 * cos(1.3 * j as f64 + i as f64);
        if (i, j) == (3, 4) { z + raise } else { z }
    })
}

/// A bicubic net 100 mm square, 8 by 8 points at the heights `z`.
fn net_of(z: impl Fn(usize, usize) -> f64) -> Base {
    const N: usize = 8;
    let mut knots = vec![0.0; 4];
    knots.extend((1..N - 3).map(|i| i as f64 / (N - 3) as f64));
    knots.extend([1.0; 4]);
    let kv = KnotVector::new(3, knots.clone()).unwrap();
    let at = |i: usize| 100.0 * (knots[i + 1] + knots[i + 2] + knots[i + 3]) / 3.0;
    let mut pts = Vec::new();
    for i in 0..N {
        for j in 0..N {
            pts.push([at(i), at(j), z(i, j)]);
        }
    }
    let net = Net::new(N, N, pts).unwrap();
    Base::Net(Arc::new(
        NurbsSurface::new(kv.clone(), kv, net, None).unwrap(),
    ))
}

impl Base {
    fn surface(&self) -> Surface {
        match self {
            Base::Cylinder(r) => {
                Surface::Cylinder(Cylinder::new(Frame::WORLD, mm(*r), Sense::Forward).unwrap())
            }
            Base::Torus(big, r) => {
                Surface::Torus(Torus::new(Frame::WORLD, mm(*big), mm(*r), Sense::Forward).unwrap())
            }
            Base::Net(n) => Surface::Nurbs(Arc::clone(n)),
        }
    }

    fn outer(&self) -> Rect {
        match self {
            Base::Cylinder(_) => [0.3, 0.0, 2.9, 80.0],
            Base::Torus(..) => [0.2, 0.3, 2.4, 2.7],
            Base::Net(_) => [0.0, 0.0, 1.0, 1.0],
        }
    }

    fn point(&self, a: f64, b: f64) -> Point3 {
        match self {
            Base::Cylinder(r) => Point3::new(r * cos(a), r * sin(a), b),
            Base::Torus(big, r) => {
                let rho = big + r * cos(b);
                Point3::new(rho * cos(a), rho * sin(a), r * sin(b))
            }
            Base::Net(_) => self.surface().point(Point2::new(a, b)),
        }
    }

    /// The curve at `b` over `a0..a1`.
    fn along_a(&self, b: f64, a: [f64; 2]) -> (Curve, [f64; 2]) {
        match self {
            Base::Cylinder(r) => (ring(b, *r), a),
            Base::Torus(big, r) => (ring(r * sin(b), big + r * cos(b)), a),
            Base::Net(n) => (Curve::Nurbs(Arc::new(n.iso(ParamAxis::V, b).unwrap())), a),
        }
    }

    /// The curve at `a` over `b0..b1`.
    fn along_b(&self, a: f64, b: [f64; 2]) -> (Curve, [f64; 2]) {
        match self {
            Base::Cylinder(_) => {
                let (p, q) = (self.point(a, b[0]), self.point(a, b[1]));
                (Curve::Line(Line::new(p, q - p).unwrap()), [0.0, 1.0])
            }
            Base::Torus(big, r) => {
                let (out, on) = (
                    Vec3::new(cos(a), sin(a), 0.0),
                    Vec3::new(-sin(a), cos(a), 0.0),
                );
                let frame = Frame::new(Point3::new(0.0, 0.0, 0.0) + out * *big, -on, out).unwrap();
                let c = Circle::new(frame, mm(*r), Sense::Forward).unwrap();
                (Curve::Circle(c), b)
            }
            Base::Net(n) => (Curve::Nurbs(Arc::new(n.iso(ParamAxis::U, a).unwrap())), b),
        }
    }

    /// The sheet of this surface over [`Base::outer`] with `holes` cut out.
    fn sheet(&self, holes: &[Rect]) -> Brep {
        let doc = Document::default();
        let mut d = Draft::new();
        let outside = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
        let mut loops: Vec<Vec<(EdgeId, Sense)>> = Vec::new();
        let mut rects = vec![self.outer()];
        rects.extend(holes);
        for (k, &[a0, b0, a1, b1]) in rects.iter().enumerate() {
            let [p, q, r, s] = [(a0, b0), (a1, b0), (a1, b1), (a0, b1)]
                .map(|(a, b)| d.add_vertex(VertexRecord::new(self.point(a, b))).unwrap());
            let mut edge = |(curve, [lo, hi]): (Curve, [f64; 2]), ends| {
                let interval = Extent1d::new(lo, hi).unwrap();
                d.add_edge(EdgeGeom::new(EdgeShape::Curve { curve, interval }, ends))
                    .unwrap()
            };
            let low = edge(self.along_a(b0, [a0, a1]), [p, q]);
            let right = edge(self.along_b(a1, [b0, b1]), [q, r]);
            let high = edge(self.along_a(b1, [a0, a1]), [s, r]);
            let left = edge(self.along_b(a0, [b0, b1]), [p, s]);
            let (fw, rv) = (Sense::Forward, Sense::Reversed);
            loops.push(if k == 0 {
                vec![(low, fw), (right, fw), (high, rv), (left, rv)]
            } else {
                vec![(left, fw), (high, fw), (right, rv), (low, rv)]
            });
        }
        let surface = self.surface();
        let records = if matches!(self, Base::Net(_)) {
            // An iso curve of the net runs over the net's own parameter.
            let mut out = Vec::new();
            for (k, (l, &[a0, b0, a1, b1])) in loops.iter().zip(&rects).enumerate() {
                let line = |o: [f64; 2], v: [f64; 2], lo: f64, hi: f64| UseGeom::Pcurve {
                    curve: Curve2::Line(
                        Line2::new(Point2::new(o[0], o[1]), Vec2::new(v[0], v[1])).unwrap(),
                    ),
                    interval: Extent1d::new(lo, hi).unwrap(),
                };
                let low = line([0.0, b0], [1.0, 0.0], a0, a1);
                let right = line([a1, 0.0], [0.0, 1.0], b0, b1);
                let high = line([0.0, b1], [1.0, 0.0], a0, a1);
                let left = line([a0, 0.0], [0.0, 1.0], b0, b1);
                let at = if k == 0 {
                    [low, right, high, left]
                } else {
                    [left, high, right, low]
                };
                let uses = l.iter().zip(at).map(|(&(e, s), g)| EdgeUse::new(e, s, g));
                out.push(LoopRecord::new(uses.collect()));
            }
            out
        } else {
            d.exact_loops(&surface, &loops, &doc).unwrap()
        };
        d.add_face(FaceRecord::new(surface, [outside, outside], records))
            .unwrap();
        d.finish(&doc).map_err(|u| u.cause).unwrap().0
    }

    /// `n` by `n` openings over the face, each a third of its cell.
    fn holes(&self, n: usize) -> Vec<Rect> {
        let [a0, b0, a1, b1] = self.outer();
        let (da, db) = ((a1 - a0) / n as f64, (b1 - b0) / n as f64);
        let cell = |k: usize| {
            let (a, b) = (
                a0 + da * ((k % n) as f64 + 0.5),
                b0 + db * ((k / n) as f64 + 0.5),
            );
            [a - da / 6.0, b - db / 6.0, a + da / 6.0, b + db / 6.0]
        };
        (0..n * n).map(cell).collect()
    }
}

/// The circle of radius `r` about z at height `z`.
fn ring(z: f64, r: f64) -> Curve {
    let frame = Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap();
    Curve::Circle(Circle::new(frame, mm(r), Sense::Forward).unwrap())
}

/// Everything a display mesh shows, as bits: `==` on floats takes `-0.0` for `0.0`.
fn bits(m: &DisplayMesh) -> Vec<u64> {
    let mut out = Vec::new();
    for p in m.positions() {
        out.extend(p.to_array().map(f64::to_bits));
    }
    for t in m.triangles() {
        out.extend(t.map(u64::from));
    }
    for n in m.normals().iter().flatten() {
        out.extend([n.x, n.y, n.z].map(f64::to_bits));
    }
    for (_, sag) in m.sag() {
        out.push(sag.mm().to_bits());
    }
    out
}

/// What a walk reused, so that a walk that reuses nothing does not pass for one that agrees.
#[derive(Debug, Default)]
struct Reused {
    checks: usize,
    points: usize,
}

/// Meshes `body` through `cache` and afresh; both must agree in every bit and every charge.
fn agree(body: &Brep, spec: &TessSpec, cache: &mut DisplayCache, sum: &mut Reused, what: &str) {
    let stop = Stop::new();
    let mut fresh = Budget::unlimited();
    let want = display_mesh(body, spec, &mut fresh, &stop).unwrap();
    let mut budget = Budget::new(fresh.used());
    let got = display_mesh_cached(body, spec, cache, &mut budget, &stop).unwrap();
    assert!(got == want, "{what}: another mesh");
    assert!(bits(&got.0) == bits(&want.0), "{what}: other bits");
    assert_eq!(budget.used(), fresh.used(), "{what}: other charges");
    sum.checks += cache.reused_triangle_checks();
    sum.points += cache.reused_lattice_points();
}

fn spec(chord: f64) -> TessSpec {
    TessSpec::new(mm(chord), Document::default().resolution()).unwrap()
}

/// A small generator, so a failing walk is the same walk again.
struct Dice(u64);

impl Dice {
    fn next(&mut self, n: usize) -> usize {
        self.0 = self
            .0
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        ((self.0 >> 33) % n as u64) as usize
    }
    /// In `-1..=1`.
    fn part(&mut self) -> f64 {
        self.next(2001) as f64 / 1000.0 - 1.0
    }
}

/// Forty edits of the openings of `base`: one moved, resized, filled in or opened again, or
/// the last edit undone, each meshed through one cache at one of two display settings or at a
/// chord up to a tenth off the first, as a view zoomed a little asks: there a history made at
/// one chord is read at another.
fn walk(base: &Base, chords: [f64; 2], seed: u64) {
    let mut dice = Dice(seed);
    let home = base.holes(3);
    let mut now: Vec<Option<Rect>> = home.iter().copied().map(Some).collect();
    let mut before = now.clone();
    let specs = chords.map(spec);
    let mut cache = DisplayCache::default();
    let mut sum = Reused::default();
    for step in 0..40 {
        let k = dice.next(now.len());
        let [a0, b0, a1, b1] = home[k];
        let (da, db) = (a1 - a0, b1 - b0);
        let edit = dice.next(6);
        let last = now.clone();
        match edit {
            0 | 1 => {
                let (x, y) = (dice.part() * da, dice.part() * db);
                now[k] = Some([a0 + x, b0 + y, a1 + x, b1 + y]);
            }
            2 => {
                let (x, y) = (dice.part() * da / 3.0, dice.part() * db / 3.0);
                now[k] = Some([a0 - x, b0 - y, a1 + x, b1 + y]);
            }
            3 => now[k] = None,
            4 => now[k] = Some(home[k]),
            _ => now = before.clone(),
        }
        before = last;
        let holes: Vec<Rect> = now.iter().copied().flatten().collect();
        let body = base.sheet(&holes);
        let s = match dice.next(4) {
            0 => specs[0].clone(),
            1 => specs[1].clone(),
            _ => spec(chords[0] * (1.0 + 0.1 * dice.part())),
        };
        agree(
            &body,
            &s,
            &mut cache,
            &mut sum,
            &format!("step {step}, edit {edit}"),
        );
    }
    assert!(sum.checks > 1000 && sum.points > 1000, "{sum:?}");
}

#[test]
fn a_walk_of_trim_edits_on_a_cylinder_meshes_as_afresh() {
    walk(&Base::Cylinder(40.0), [0.004, 0.02], 1);
}

#[test]
fn a_walk_of_trim_edits_on_a_torus_meshes_as_afresh() {
    walk(&Base::Torus(30.0, 12.0), [0.02, 0.05], 2);
}

#[test]
fn a_walk_of_trim_edits_on_a_net_meshes_as_afresh() {
    walk(&net(0.0), [0.004, 0.01], 3);
}

/// An opening moved, moved back and moved again: each state twice, at two settings.
#[test]
fn an_edit_undone_and_redone_meshes_as_afresh() {
    for (base, chord) in [
        (Base::Cylinder(40.0), 0.004),
        (Base::Torus(30.0, 12.0), 0.02),
        (net(0.0), 0.004),
    ] {
        let a = base.holes(3);
        let mut b = a.clone();
        let da = (a[4][2] - a[4][0]) / 5.0;
        b[4][0] += da;
        b[4][2] += da;
        let bodies = [base.sheet(&a), base.sheet(&b)];
        let specs = [spec(chord), spec(3.0 * chord)];
        let mut cache = DisplayCache::default();
        let mut sum = Reused::default();
        for (i, (body, s)) in [
            (0, 0),
            (1, 0),
            (0, 0),
            (1, 0),
            (1, 1),
            (0, 1),
            (0, 0),
            (1, 1),
        ]
        .into_iter()
        .enumerate()
        {
            agree(
                &bodies[body],
                &specs[s],
                &mut cache,
                &mut sum,
                &format!("{i}"),
            );
        }
        assert!(sum.checks > 100 && sum.points > 100, "{sum:?}");
    }
}

/// One control point raised by a micrometre changes the net a little way round it and no
/// trim: nothing read off the old net may stand, near the point or far from it.
#[test]
fn a_net_changed_at_one_control_point_reuses_no_reading_of_the_old_one() {
    let (old, new) = (net(0.0), net(1e-3));
    let holes = old.holes(3);
    let s = spec(0.004);
    let mut cache = DisplayCache::default();
    for base in [&old, &new, &old] {
        // A net holds its own openings: the same rectangles, their edges on that net.
        let body = base.sheet(&holes);
        let mut sum = Reused::default();
        agree(&body, &s, &mut cache, &mut sum, "raised");
        assert_eq!((sum.checks, sum.points), (0, 0));
    }
}

/// Two nets flat over the same part, at height `0.0` and at `-0.0`: equal under `==`, their
/// points there equal but for a zero's sign. To the bit they are two surfaces, so neither is
/// drawn with the other's points.
#[test]
fn a_net_with_a_negative_zero_is_another_surface() {
    let flat = |zero: f64| net_of(|i, _| if i < 5 { zero } else { i as f64 });
    let (a, b) = (flat(0.0), flat(-0.0));
    assert_eq!(a.surface(), b.surface());
    let holes = a.holes(3);
    let bodies = [a.sheet(&holes), b.sheet(&holes)];
    let mut cache = DisplayCache::default();
    for body in [&bodies[0], &bodies[1], &bodies[0]] {
        let mut sum = Reused::default();
        agree(body, &spec(0.002), &mut cache, &mut sum, "signed zero");
        assert_eq!((sum.checks, sum.points), (0, 0));
    }
}

/// A call that runs out of budget or is stopped leaves the cache as it was: the next calls,
/// on the old body and on the new one, mesh as afresh.
#[test]
fn a_call_cut_short_leaves_the_cache_whole() {
    for (base, chord) in [
        (Base::Cylinder(40.0), 0.004),
        (Base::Torus(30.0, 12.0), 0.02),
        (net(0.0), 0.004),
    ] {
        let a = base.holes(3);
        let mut b = a.clone();
        b.remove(4);
        let [a, b] = [a, b].map(|h| base.sheet(&h));
        let s = spec(chord);
        let mut cache = DisplayCache::default();
        let mut sum = Reused::default();
        agree(&a, &s, &mut cache, &mut sum, "first");
        let mut full = Budget::unlimited();
        display_mesh(&b, &s, &mut full, &Stop::new()).unwrap();
        for part in [0, 1, 3, 7, 9] {
            let mut short = Budget::new(full.used() * part / 10);
            assert!(display_mesh_cached(&b, &s, &mut cache, &mut short, &Stop::new()).is_err());
        }
        let stop = Stop::new();
        stop.set();
        let got = display_mesh_cached(&b, &s, &mut cache, &mut Budget::unlimited(), &stop);
        assert!(got.is_err());
        agree(&a, &s, &mut cache, &mut sum, "the old body");
        assert_eq!(
            cache.reused_faces(),
            1,
            "the old body's face was put back whole"
        );
        agree(&b, &s, &mut cache, &mut sum, "the new body");
        assert!(sum.checks > 100, "{sum:?}");
    }
}
