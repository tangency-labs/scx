// Written for solidcorex. Apache-2.0.
//! `tight_box` of spline faces and their offsets (#1593): the box holds the face at every point
//! read, a flat face's is its plane, and every search ends after a set amount of work.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::indexing_slicing)]

use std::sync::Arc;

use scx_bodyq::{TightBox, tight_body_boxes, tight_box_charged};
use scx_brep::iso_face::{box_loops, iso_sheet};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_brep::{Brep, Document, Entity};
use scx_num::budget::{Budget, Stop};
use scx_num::extent2d::Extent2d;
use scx_num::extent3d::Extent3d;
use scx_num::fmath;
use scx_num::math::Affine;
use scx_num::units::Length;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::{Offset, Procedural, Surface};

/// A bicubic net of `spans` spans a side, 2 apart, its points off an even grid by up to `skew` in
/// its plane and `lift` across it, with weights off 1 by up to `heavy`.
fn net(spans: u32, skew: f64, lift: f64, heavy: f64) -> Surface {
    let side = spans + 3;
    let knots = || {
        let mut k = vec![0.0; 4];
        k.extend((1..spans).map(f64::from));
        k.extend([f64::from(spans); 4]);
        KnotVector::new(3, k).unwrap()
    };
    let (mut points, mut weights) = (Vec::new(), Vec::new());
    for i in 0..side {
        for j in 0..side {
            let (a, b) = (f64::from(i), f64::from(j));
            points.push([
                2.0 * a + skew * fmath::sin(a * 1.7 + b * 2.3),
                2.0 * b + skew * fmath::cos(a * 2.9 - b * 1.3),
                lift * fmath::sin(a + 2.0 * b),
            ]);
            weights.push(1.0 + heavy * fmath::sin(a * 2.1 - b * 0.7));
        }
    }
    let n = side as usize;
    let weights = (heavy != 0.0).then(|| Net::new(n, n, weights).unwrap());
    let points = Net::new(n, n, points).unwrap();
    Surface::Nurbs(Arc::new(
        NurbsSurface::<3>::new(knots(), knots(), points, weights).unwrap(),
    ))
}

/// One face on `base` moved by `d` along its normal, and by `place` where there is one.
fn sheet(base: &Surface, d: f64, spans: u32, place: Option<&Affine>) -> Brep {
    let (doc, wide) = (Document::default(), f64::from(spans));
    let over = Extent2d::from_bounds(0.0, 0.0, wide, wide).unwrap();
    let (aim, budget) = (doc.resolution().approx(), &mut Budget::unlimited());
    let o = Offset::new(
        base.clone(),
        Length::from_mm(d),
        over,
        aim.mm(),
        budget,
        &Stop::new(),
    );
    let mut made = Procedural::new(o.unwrap()).unwrap();
    if let Some(place) = place {
        made = made.transformed(place).unwrap().0;
    }
    let net = made.net_over(&over).unwrap().0.clone();
    let s = Surface::Procedural(Arc::new(made));
    iso_sheet(&s, &net, box_loops(&over).unwrap(), true, budget, doc)
        .unwrap()
        .0
}

/// The body's boxes; `None` where they, or the box of its one face alone, take more than [`MOST`].
fn boxed(body: &Brep) -> Option<TightBox> {
    let mut scratch = Scratch::new();
    let (doc, stop) = (Document::default(), Stop::new());
    let settings = Settings::new().with_budget(MOST);
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let got = tight_body_boxes(body, &mut cx).ok()?;
    let (mut scratch, mut budget) = (Scratch::new(), Budget::new(MOST));
    let face = Entity::Face(body.faces().next()?.id());
    tight_box_charged(body, face, &mut scratch, &mut budget, &stop).ok()?;
    Some(got)
}

fn sides(b: &Extent3d) -> [f64; 6] {
    let (lo, hi) = (b.min(), b.max());
    [-lo.x, -lo.y, -lo.z, hi.x, hi.y, hi.z]
}

/// The farthest the body's face is read to reach each way, at `n` by `n` even places.
fn read(body: &Brep, n: u32) -> [f64; 6] {
    let face = body.faces().next().unwrap();
    let uv = face.uv_box().unwrap();
    let (lo, size) = (uv.min(), uv.size());
    let mut most = [f64::NEG_INFINITY; 6];
    for i in 0..=n {
        for j in 0..=n {
            let (a, b) = (f64::from(i) / f64::from(n), f64::from(j) / f64::from(n));
            let q = Point2::new(lo.x + a * size.x, lo.y + b * size.y);
            let p = Extent3d::from_point(face.surface().point(q)).unwrap();
            most = std::array::from_fn(|k| most[k].max(sides(&p)[k]));
        }
    }
    most
}

/// The most cells a box may take here: more than the six sides of any of these faces do, and a
/// fraction of what halving one all over does.
const MOST: u64 = 100_000;

/// An offset of a flat net, rational or not, lies in a plane, and so does what its box says it
/// reached. The box stands off by the zone and the accuracy of the face and its edges.
#[test]
fn an_offset_of_a_flat_net_is_boxed_by_its_plane() {
    let res = Document::default().resolution();
    let grown = 0.0..=res.zone().mm() + 2.0 * res.approx().mm();
    let mut bad = Vec::new();
    for (spans, skew, heavy, d) in [
        (1, 0.0, 0.0, 1.0),
        (3, 0.4, 0.0, -0.5),
        (1, 0.0, 0.1, -0.5),
        (1, 0.2, 0.1, 1.0),
        (3, 0.2, 0.1, 1.0),
    ] {
        let what = format!("{spans} spans, off by {skew}, weights {heavy}, by {d}");
        let Some(got) = boxed(&sheet(&net(spans, skew, 0.0, heavy), d, spans, None)) else {
            bad.push(format!("{what}: no box"));
            continue;
        };
        let (out, inn) = (got.outer, got.inner);
        let held = grown.contains(&(d - out.min().z))
            && grown.contains(&(out.max().z - d))
            && (inn.min().z - d).abs() < 1e-9
            && (inn.max().z - d).abs() < 1e-9;
        if !held {
            bad.push(format!("{what}: {out:?}, reached {inn:?}"));
        }
    }
    assert!(bad.is_empty(), "{}", bad.join("\n"));
}

/// A face with thousands of tops of one height, each to be found apart: it takes more cells than a
/// face of few pieces may, and its box is as near as any other's.
#[test]
fn a_face_of_many_equal_tops_is_boxed_near_them() {
    let (spans, side) = (80_u32, 83_u32);
    let knots = || {
        let mut k = vec![0.0; 4];
        k.extend((1..spans).map(f64::from));
        k.extend([f64::from(spans); 4]);
        KnotVector::new(3, k).unwrap()
    };
    let mut points = Vec::new();
    for i in 0..side {
        for j in 0..side {
            let up = if (i + j) % 2 == 0 { 3.0 } else { -3.0 };
            points.push([10.0 * f64::from(i), 10.0 * f64::from(j), up]);
        }
    }
    let side = side as usize;
    let points = Net::new(side, side, points).unwrap();
    let net = NurbsSurface::<3>::new(knots(), knots(), points, None).unwrap();
    let (loops, budget) = (box_loops(&net.domain()).unwrap(), &mut Budget::unlimited());
    let on = Surface::Nurbs(Arc::new(net.clone()));
    let body = iso_sheet(&on, &net, loops, true, budget, Document::default())
        .unwrap()
        .0;
    let got = boxed(&body).unwrap();
    let (out, inn, at) = (sides(&got.outer), sides(&got.inner), read(&body, 4 * spans));
    for k in 0..6 {
        assert!(
            at[k] <= out[k] && inn[k] <= out[k],
            "side {k}: {out:?} {at:?}"
        );
        assert!(
            out[k] - at[k] < 2e-5 && at[k] - inn[k] < 1e-9,
            "side {k}: {out:?} {inn:?} {at:?}"
        );
    }
}

/// Flat, nearly flat and bent nets, rational or not, moved to either side and turned: no point of
/// the face lies outside the box, what the box says it reached is as far as any of them goes, and
/// the search ends.
#[test]
fn no_point_of_an_offset_lies_outside_its_box() {
    let tilt =
        Affine::rotation(Point3::new(1.0, 2.0, 3.0), Vec3::new(0.3, -0.5, 0.8), 0.7).unwrap();
    let mut bad = Vec::new();
    for (spans, lift, heavy, d) in [
        (1, 0.0, 0.1, 1.0),
        (1, 1e-6, 0.1, -0.5),
        (1, 0.3, 0.1, 1.0),
        (3, 1e-3, 0.0, 1.0),
        (3, 0.3, 0.0, -0.5),
    ] {
        let base = net(spans, 0.2, lift, heavy);
        for place in [None, Some(&tilt)] {
            let body = sheet(&base, d, spans, place);
            let what = format!(
                "{spans} spans, lift {lift}, weights {heavy}, by {d}, turned {}",
                place.is_some()
            );
            let Some(got) = boxed(&body) else {
                bad.push(format!("{what}: no box"));
                continue;
            };
            let (out, inn, at) = (sides(&got.outer), sides(&got.inner), read(&body, 150));
            let loose = (0..6).map(|k| out[k] - at[k]).fold(0.0, f64::max);
            let short = (0..6).map(|k| at[k] - inn[k]).fold(0.0, f64::max);
            for k in 0..6 {
                if at[k] > out[k] || inn[k] > out[k] {
                    bad.push(format!("{what}, side {k}: {} past {}", at[k], out[k]));
                }
            }
            if loose > 1e-3 || short > 1e-9 {
                bad.push(format!("{what}: {loose:e} loose, {short:e} short"));
            }
        }
    }
    assert!(bad.is_empty(), "{}", bad.join("\n"));
}
