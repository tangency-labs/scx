// Written for solidcorex. Apache-2.0.
//! The box of a body whose face has a ridge inside it: a crease of its net, where the coordinate
//! rises to the line from both sides and no partial vanishes on it (PF10912). The search halves its
//! cells, so a ridge on a halving line is the end of two cells, each monotone.
//!
//! Truth: over a net of degree 2 by 1 a coordinate is linear in `v` between two knots, so its
//! largest value lies on one of the net's own lines, each a parabola with a closed form.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_bodyq::{faces_contact, tight_body_box, tight_box};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, Entity};
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::frame::Frame;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface, ParamAxis};
use scx_surface::Aim;
use scx_testkit::bodies::net_lid;

const WHOLE: [[f64; 2]; 4] = [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]];

fn with_cx<R>(proofs: Proofs, f: impl FnOnce(&mut Cx<'_>) -> R) -> R {
    let (doc, settings) = (Document::default(), Settings::new().with_proofs(proofs));
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    f(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace))
}

/// Where a body stands: a point `(x, y, z)` of the plain one at `o + x a + y b + z c`.
#[derive(Clone, Copy)]
struct Place {
    o: Vec3,
    a: Vec3,
    b: Vec3,
    c: Vec3,
}

impl Place {
    const PLAIN: Self = Self {
        o: Vec3::ZERO,
        a: Vec3::X,
        b: Vec3::Y,
        c: Vec3::Z,
    };

    fn turned(o: Vec3) -> Self {
        let c = *Vec3::new(1.0, 2.0, 3.0).normalized().unwrap();
        let a = *Vec3::new(3.0, 0.0, -1.0).normalized().unwrap();
        Self {
            o,
            a,
            b: c.cross(a),
            c,
        }
    }

    fn at(&self, [x, y, z]: [f64; 3]) -> Point3 {
        Point3::ORIGIN + self.o + self.a * x + self.b * y + self.c * z
    }
}

/// The tent of the report: nine control points on a flat 10 x 10 square, the middle one `top` up
/// (or down). The ridge is the line `v = at`, or with `along_v` the line `u = at`.
fn tent(at: f64, top: f64, along_v: bool, place: &Place) -> NurbsSurface<3> {
    let smooth = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let creased = KnotVector::new(1, vec![0.0, 0.0, at, 1.0, 1.0]).unwrap();
    let mut rows = Vec::new();
    for i in 0..3 {
        for j in 0..3 {
            let z = if i == 1 && j == 1 { top } else { 0.0 };
            let p = place.at([5.0 * f64::from(i), 5.0 * f64::from(j), z]);
            rows.push([p.x, p.y, p.z]);
        }
    }
    let net = Net::new(3, 3, rows).unwrap();
    if along_v {
        NurbsSurface::new(creased, smooth, net, None).unwrap()
    } else {
        NurbsSurface::new(smooth, creased, net, None).unwrap()
    }
}

/// The solid between a net whose outline is flat and its base.
fn closed(net: &NurbsSurface<3>, up: bool, place: &Place) -> Brep {
    let doc = Document::default();
    let down = if up { -place.c } else { place.c };
    let floor = Frame::new(place.at([0.0; 3]), down, place.a).unwrap();
    let net = if up {
        net.clone()
    } else {
        net.reversed(ParamAxis::U)
    };
    let (l, h) = (net.domain().min(), net.domain().max());
    let whole = [[l.x, l.y], [h.x, l.y], [h.x, h.y], [l.x, h.y]];
    let (draft, _) = net_lid(&net, &whole, Some(floor), &doc).unwrap();
    draft.finish(&doc).unwrap().0
}

/// The most of the quadratic of Bernstein coefficients `c` over `[0, 1]`.
fn most(c: [f64; 3]) -> f64 {
    let bend = c[0] - 2.0 * c[1] + c[2];
    let ends = c[0].max(c[2]);
    let t = (c[0] - c[1]) / bend;
    if bend < 0.0 && t > 0.0 && t < 1.0 {
        ends.max(c[0] + (c[1] - c[0]) * t)
    } else {
        ends
    }
}

/// The box of the tent's net, one side at a time.
fn truth(top: f64, along_v: bool, place: &Place) -> [f64; 6] {
    let mut out = [0.0; 6];
    for (k, side) in out.iter_mut().enumerate() {
        let sign = if k < 3 { -1.0 } else { 1.0 };
        let axis = [Vec3::X, Vec3::Y, Vec3::Z][k % 3] * sign;
        *side = sign
            * (0..3)
                .map(|j| {
                    most([0, 1, 2].map(|i| {
                        let z = if i == 1 && j == 1 { top } else { 0.0 };
                        let (x, y) = if along_v { (j, i) } else { (i, j) };
                        let p = place.at([5.0 * f64::from(x), 5.0 * f64::from(y), z]);
                        axis.dot(p.to_vec())
                    }))
                })
                .fold(f64::NEG_INFINITY, f64::max);
    }
    out
}

/// `got` holds the box `want` and passes it by no more than `slack`, with room for the rounding
/// of coordinates that far out.
fn holds(what: &str, got: &Extent3d, want: [f64; 6], slack: f64) {
    let (l, h) = (got.min(), got.max());
    for (k, (g, w)) in [l.x, l.y, l.z, h.x, h.y, h.z]
        .into_iter()
        .zip(want)
        .enumerate()
    {
        let out = if k < 3 { w - g } else { g - w };
        let least = -1e-14 * w.abs().max(1.0);
        assert!(
            out >= least && out <= slack,
            "{what}: side {k} is {g}, the true one {w}"
        );
    }
}

fn boxed(body: &Brep, proofs: Proofs) -> Extent3d {
    with_cx(proofs, |cx| tight_body_box(body, cx).unwrap())
}

/// The ridge on every sixteenth and off them, along either direction, up and down, plain, turned
/// and 1e5 out, under both proofs.
#[test]
fn a_body_with_a_ridge_is_boxed_to_its_top() {
    let mut places = (1..16).map(|k| f64::from(k) / 16.0).collect::<Vec<_>>();
    places.extend([0.3, 0.37]);
    let far = Vec3::new(1e5, -1e5, 1e5);
    let stands = [
        ("plain", Place::PLAIN, 3e-5),
        ("turned", Place::turned(Vec3::ZERO), 3e-5),
        (
            "far",
            Place {
                o: far,
                ..Place::PLAIN
            },
            1e-3,
        ),
        ("turned and far", Place::turned(far), 1e-3),
    ];
    for at in places {
        for (name, place, slack) in &stands {
            for (top, along_v) in [(2.0, false), (2.0, true), (-2.0, false), (-2.0, true)] {
                let net = tent(at, top, along_v, place);
                let body = closed(&net, top > 0.0, place);
                for proofs in [Proofs::Prove, Proofs::Sample] {
                    let what = format!("{name}, ridge at {at}, top {top}, along v {along_v}");
                    holds(
                        &what,
                        &boxed(&body, proofs),
                        truth(top, along_v, place),
                        *slack,
                    );
                }
            }
        }
    }
}

/// Two creases that cross in a peak: four flat-ruled patches, the top their common corner, 2 up.
#[test]
fn a_peak_where_two_creases_cross_is_boxed() {
    for at in [0.25, 0.3, 0.5, 0.75] {
        for across in [0.3, 0.5, 0.625] {
            let k = |t: f64| KnotVector::new(1, vec![0.0, 0.0, t, 1.0, 1.0]).unwrap();
            let mut rows = Vec::new();
            for i in 0..3 {
                for j in 0..3 {
                    let z = if i == 1 && j == 1 { 2.0 } else { 0.0 };
                    rows.push([5.0 * f64::from(i), 5.0 * f64::from(j), z]);
                }
            }
            let net = Net::new(3, 3, rows).unwrap();
            let net = NurbsSurface::new(k(at), k(across), net, None).unwrap();
            let body = closed(&net, true, &Place::PLAIN);
            let got = boxed(&body, Proofs::Prove);
            let want = [0.0, 0.0, 0.0, 10.0, 10.0, 2.0];
            holds(&format!("creases at {at} and {across}"), &got, want, 3e-5);
        }
    }
}

/// A rational net, and a crease of a cubic direction: a knot of multiplicity 3 between two spans.
#[test]
fn a_rational_and_a_cubic_ridge_are_boxed() {
    let smooth = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let cubic = [0.0, 0.0, 0.0, 0.0, 0.5, 0.5, 0.5, 1.0, 1.0, 1.0, 1.0];
    let cubic = KnotVector::new(3, cubic.to_vec()).unwrap();
    // the heights along the cubic direction, straight up to the ridge on either side
    let h = [0.0, 1.0, 2.0, 3.0, 2.0, 1.0, 0.0].map(|x| x / 3.0);
    for weight in [1.0, 2.0, 0.5] {
        let (mut rows, mut weights) = (Vec::new(), Vec::new());
        for i in 0..3 {
            for (j, h) in (0..7).zip(h) {
                let z = if i == 1 { 2.0 * h } else { 0.0 };
                rows.push([5.0 * f64::from(i), 10.0 * f64::from(j) / 6.0, z]);
                weights.push(if i == 1 { weight } else { 1.0 });
            }
        }
        let net = Net::new(3, 7, rows).unwrap();
        let net = NurbsSurface::new(
            smooth.clone(),
            cubic.clone(),
            net,
            Some(Net::new(3, 7, weights).unwrap()),
        )
        .unwrap();
        let body = closed(&net, true, &Place::PLAIN);
        // at the middle of `u`: the weights 1/4, w/2, 1/4
        let top = 2.0 * weight / (1.0 + weight);
        let want = [0.0, 0.0, 0.0, 10.0, 10.0, top];
        let got = boxed(&body, Proofs::Prove);
        holds(&format!("weight {weight}"), &got, want, 3e-5);
    }
}

/// The ridge runs into the outline inside the box of the face's uv, the top still on it, and one
/// cut short of the top.
#[test]
fn a_ridge_that_ends_inside_the_outline_is_boxed() {
    let doc = Document::default();
    let net = tent(0.5, 2.0, false, &Place::PLAIN);
    // a corner is cut off beyond `u = end`, from `v = 0.3` up
    for (end, top) in [(0.7, 1.0), (0.5, 1.0), (0.4, 0.96)] {
        let outline = [
            [0.0, 0.0],
            [1.0, 0.0],
            [1.0, 0.3],
            [end, 0.3],
            [end, 1.0],
            [0.0, 1.0],
        ];
        let (draft, face) = net_lid(&net, &outline, None, &doc).unwrap();
        let body = draft.finish(&doc).unwrap().0;
        let got = with_cx(Proofs::Prove, |cx| {
            tight_box(&body, Entity::Face(face), cx).unwrap()
        });
        let want = [0.0, 0.0, 0.0, 10.0, 10.0, top];
        holds(&format!("cut at {end}"), &got, want, 3e-5);
    }
}

/// A face whose outline ends on the crease: the ridge is its edge, from either side of it.
#[test]
fn a_face_that_ends_on_its_ridge_is_boxed() {
    let doc = Document::default();
    let net = tent(0.5, 2.0, false, &Place::PLAIN);
    for (from, to, y) in [(0.0, 0.5, [0.0, 5.0]), (0.5, 1.0, [5.0, 10.0])] {
        let outline = [[0.0, from], [1.0, from], [1.0, to], [0.0, to]];
        let (draft, _) = net_lid(&net, &outline, None, &doc).unwrap();
        let body = draft.finish(&doc).unwrap().0;
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let want = [0.0, y[0], 0.0, 10.0, y[1], 1.0];
            holds(
                &format!("{from} to {to}"),
                &boxed(&body, proofs),
                want,
                3e-5,
            );
        }
    }
}

/// The gap from a flat sheet above a tent to its ridge: the nearest place is on the crease, and
/// each side of it falls away.
#[test]
fn a_ridge_is_the_nearest_place_of_its_face() {
    let doc = Document::default();
    for at in [0.25, 0.3, 0.5] {
        let body = closed(&tent(at, 2.0, false, &Place::PLAIN), true, &Place::PLAIN);
        let flat = |x: f64, y: f64| [x, y, 1.25];
        let line = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let rows = vec![
            flat(-5.0, -5.0),
            flat(-5.0, 15.0),
            flat(15.0, -5.0),
            flat(15.0, 15.0),
        ];
        let sheet = NurbsSurface::new(line(), line(), Net::new(2, 2, rows).unwrap(), None);
        let (draft, _) = net_lid(&sheet.unwrap(), &WHOLE, None, &doc).unwrap();
        let sheet = draft.finish(&doc).unwrap().0;
        let faces = |b: &Brep| b.faces().map(scx_brep::Face::id).collect::<Vec<_>>();
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let gap = faces_contact(
            &body,
            &faces(&body),
            &sheet,
            &faces(&sheet),
            Aim::Width(1e-4),
            &mut budget,
            &stop,
        )
        .unwrap();
        let (lo, hi) = (gap.gap.lower(), gap.gap.upper());
        assert!(
            lo <= 0.25 + 1e-12 && 0.25 - 1e-12 <= hi && hi - lo <= 1e-4,
            "ridge at {at}: {lo} to {hi}"
        );
    }
}

/// A square tube 10 high round `z`, closed round `u`, whose corners bulge from 5 out to 7 half way
/// up; the corner on the `+x` side is the net's line `u = at`.
fn ring(at: usize) -> NurbsSurface<3> {
    let u = KnotVector::new(1, vec![0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0]).unwrap();
    let v = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let mut rows = Vec::new();
    for i in 0..5 {
        let (x, y) = [(1.0, 0.0), (0.0, 1.0), (-1.0, 0.0), (0.0, -1.0)][(i + 4 - at) % 4];
        for (r, z) in [(5.0, 0.0), (9.0, 5.0), (5.0, 10.0)] {
            rows.push([r * x, r * y, z]);
        }
    }
    let net = NurbsSurface::new(u, v, Net::new(5, 3, rows).unwrap(), None).unwrap();
    net.with_period(ParamAxis::U).unwrap()
}

/// The part of a closed net from `a` to `b` round it, a sheet.
fn part(net: &NurbsSurface<3>, a: f64, b: f64) -> Brep {
    let doc = Document::default();
    let outline = [[a, 0.0], [b, 0.0], [b, 1.0], [a, 1.0]];
    let (draft, _) = net_lid(net, &outline, None, &doc).unwrap();
    draft.finish(&doc).unwrap().0
}

/// PF11373: a corner of a closed net, on each of its lines and on its cut, in the whole turn and in
/// a part about the corner.
#[test]
fn a_ridge_of_a_closed_net_is_boxed() {
    for proofs in [Proofs::Prove, Proofs::Sample] {
        for at in 0..4_u8 {
            let net = ring(usize::from(at));
            let got = boxed(&part(&net, 0.0, 4.0), proofs);
            let want = [-7.0, -7.0, 0.0, 7.0, 7.0, 10.0];
            holds(&format!("{proofs:?} at {at}"), &got, want, 3e-5);
            let mid = if at == 0 { 4.0 } else { f64::from(at) };
            for (a, b) in [(0.5, 0.5), (0.5, 0.25)] {
                let got = boxed(&part(&net, mid - a, mid + b), proofs);
                assert!((7.0..7.0 + 3e-5).contains(&got.max().x), "{at}: {got:?}");
            }
        }
    }
}

/// PF11373: a closed net whose two ends are apart by less than a period's proof allows. The slopes
/// on both sides of the cut rise, and the surface steps down there, so its largest value is what
/// it tends to at the cut. Without the step it is on a line further on. So too where the net's knots
/// end at 0, and a count of the turns is one off beside the cut.
#[test]
fn a_step_at_the_cut_of_a_closed_net_is_boxed() {
    let e = 1.0 / 4096.0;
    let plain = [0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0];
    let moved = [-4.0, -4.0, -3.0, -2.0, -1.0, 0.0, 0.0];
    let step = 2.0 * e;
    for (knots, (from, to), step, top) in [
        (plain, (3.5, 4.5), step, e),
        (plain, (3.5, 4.5), 0.0, e / 4.0),
        (moved, (-0.5, 0.5), step, e),
        (moved, (-0.5, 0.5), 0.0, e / 4.0),
        // (a face that ends on the cut to the bit has its edge on the step's other side)
        (moved, (-0.5, f64::EPSILON), step, e),
        // clear of the cut: the line 1 of the net
        (moved, (-3.5, -0.5), step, e / 2.0),
    ] {
        let u = KnotVector::new(1, knots.to_vec()).unwrap();
        let v = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
        let mut rows = Vec::new();
        let lines = [
            (0.0, 0.0, 0.0),
            (1.0, e / 2.0, 0.0),
            (0.0, -1.0, 0.0),
            (-1.0, -1.0, 0.0),
            (0.0, 0.0, step),
        ];
        for (x, up, middle) in lines {
            for (y, z) in [(0.0, -1.0), (0.5, 1.0 + middle), (1.0, -1.0)] {
                rows.push([1_048_576.0 + x, y, z + up]);
            }
        }
        let net = NurbsSurface::new(u, v, Net::new(5, 3, rows).unwrap(), None).unwrap();
        let net = net.with_period(ParamAxis::U).unwrap();
        assert_eq!(net.steps_at_cut(ParamAxis::U), step > 0.0);
        let body = part(&net, from, to);
        let face = body.faces().next().unwrap();
        let whole = Extent2d::from_bounds(from, 0.0, to, 1.0).unwrap();
        let range = face.surface().along(Vec3::Z, whole).unwrap().range;
        assert!(range.hi >= top, "{from} {to}: {range:?} for {top}");
        for proofs in [Proofs::Prove, Proofs::Sample] {
            let z = boxed(&body, proofs).max().z;
            assert!(
                (top..top + 3e-5).contains(&z),
                "{proofs:?} {from} {to}: {z} for {top}"
            );
        }
    }
}

/// PF11373: the gap from a flat sheet to the corner of a closed net, on each of its lines.
#[test]
fn a_ridge_of_a_closed_net_is_its_nearest_place() {
    let doc = Document::default();
    let line = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let rows = vec![
        [8.0, -9.0, -5.0],
        [8.0, -9.0, 15.0],
        [8.0, 9.0, -5.0],
        [8.0, 9.0, 15.0],
    ];
    let sheet = NurbsSurface::new(line(), line(), Net::new(2, 2, rows).unwrap(), None);
    let (draft, _) = net_lid(&sheet.unwrap(), &WHOLE, None, &doc).unwrap();
    let sheet = draft.finish(&doc).unwrap().0;
    let faces = |b: &Brep| b.faces().map(scx_brep::Face::id).collect::<Vec<_>>();
    for at in 0..4 {
        let body = part(&ring(at), 0.0, 4.0);
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let gap = faces_contact(
            &body,
            &faces(&body),
            &sheet,
            &faces(&sheet),
            Aim::Width(1e-4),
            &mut budget,
            &stop,
        )
        .unwrap();
        let (lo, hi) = (gap.gap.lower(), gap.gap.upper());
        assert!(
            lo <= 1.0 + 1e-12 && 1.0 - 1e-12 <= hi && hi - lo <= 1e-4,
            "corner at {at}: {lo} to {hi}"
        );
    }
}
