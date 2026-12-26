// Written for solidcorex.
//! The claims a quilt makes, tried on fields that should break them: one sheet over the
//! whole rectangle, the stated height bound, and solids that stay sound through the
//! operations that follow.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use scx_blend::{BlendAsk, Size, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::{Brep, Document, op::Cx, op::PlainCx};
use scx_field::{
    Aabb, Error, Graph,
    Node::{self, *},
};
use scx_field_eval::Evaluator;
use scx_field_mesh::sheet::height_sheet;
use scx_hybrid::quilt::{Quilt, quilt};
use scx_mass::{RelAccuracy, volume};
use scx_num::{
    budget::{Budget, Stop},
    frame::Frame,
    units::Length,
    vector3d::{Point3, Vec3},
};
use scx_nurbs::Approach::Above;
use scx_nurbs_surface::NurbsSurface;
use scx_step::write::{Body, WriteOptions, write_bodies};
use scx_surface::blend::Section;

type Height = fn(f64, f64) -> f64;

fn fit(nodes: Vec<Node>, min: [f64; 3], max: [f64; 3], tol: f64) -> Result<Quilt, Error> {
    let root = nodes.len() as u32 - 1;
    let field = Evaluator::new(&Graph { nodes, root }, None)?;
    let (mut budget, stop) = (Budget::new(200_000_000), Stop::new());
    let domain = Aabb { min, max };
    let sheet = height_sheet(&field, domain, tol, 65_536, &mut budget, &stop)?;
    quilt(&sheet, 8. * tol, &mut budget, &stop)
}

/// The largest height error over a grid finer than the spans, `noise` allowed for evaluation.
fn worst(q: &Quilt, truth: Height, noise: f64) -> f64 {
    let net = q.surface().points();
    let (nu, nv) = (net.nrows() - 2, net.ncols() - 2);
    let mut worst = 0_f64;
    for i in 0..=nu * 5 {
        for j in 0..=nv * 5 {
            let uv = [i as f64 / 5., j as f64 / 5.];
            let [x, y, z] = q.surface().point(uv, [Above; 2]).unwrap();
            worst = worst.max((z - truth(x, y)).abs());
        }
    }
    assert!(worst <= q.bound() + noise, "{worst} over {}", q.bound());
    worst
}

/// A sheet that touches a cap, leaves through a cap, or folds over is refused.
#[test]
fn a_sheet_that_is_not_one_graph_strictly_inside_is_refused() {
    let saddle = || vec![X, Y, Z, Mul(0, 1), Sub(2, 3)];
    let ramp = vec![
        X,
        Constant(10.),
        Mul(0, 1),
        Constant(10.),
        Sub(2, 3),
        Z,
        Sub(5, 4),
    ];
    // z^3 - z = x: three heights over |x| < 0.38.
    let fold = vec![Z, Mul(0, 0), Mul(1, 0), Sub(2, 0), X, Sub(3, 4)];
    // 0.5 + 4 sin^2(4 pi x): 0.5 at the first samples (x = 0, 0.5, 1), up to 4.5 between.
    let pocket = vec![
        X,
        Constant(4. * std::f64::consts::PI),
        Mul(0, 1),
        Sin(2),
        Mul(3, 3),
        Constant(4.),
        Mul(4, 5),
        Z,
        Sub(7, 6),
        Constant(0.5),
        Sub(8, 9),
    ];
    let [lo, hi] = [[1., 1.], [2., 2.]];
    for (name, nodes, min, max) in [
        (
            "top touched at a corner",
            saddle(),
            [1., 1., 0.],
            [2., 2., 4.],
        ),
        (
            "floor touched at a corner",
            saddle(),
            [1., 1., 1.],
            [2., 2., 5.],
        ),
        (
            "top passed at a corner",
            saddle(),
            [1., 1., 0.],
            [2., 2., 3.999],
        ),
        (
            "out through the top",
            ramp,
            [lo[0], lo[1], -1.],
            [hi[0], hi[1], 5.],
        ),
        ("fold", fold, [-0.7, 0., -2.], [0.75, 1., 2.]),
        (
            "hidden waves over the cap",
            pocket,
            [0., 0., 0.],
            [1., 1., 2.],
        ),
    ] {
        let got = fit(nodes, min, max, 0.2).map(|q| q.bound());
        assert!(
            matches!(got, Err(Error::Unknown | Error::Limit)),
            "{name}: {got:?}"
        );
    }
}

/// The stated bound holds on steep graphs, far from the origin, and at any size.
#[test]
fn the_height_bound_holds_steep_far_and_at_any_size() {
    let steep = vec![X, Constant(1000.), Mul(0, 1), Y, Add(2, 3), Z, Sub(5, 4)];
    let q = fit(steep, [1., 1., 0.], [2., 2., 3000.], 40.).unwrap();
    worst(&q, |x, y| 1000. * x + y, 1e-9);

    for scale in [1e-3, 1., 1e3] {
        // z = xy / scale, so the shape is the same at each size.
        let nodes = vec![X, Y, Mul(0, 1), Constant(scale), Div(2, 3), Z, Sub(5, 4)];
        let q = fit(
            nodes,
            [scale, scale, 0.],
            [2. * scale, 2. * scale, 5. * scale],
            0.16 * scale,
        )
        .unwrap();
        let truth: Height = match scale {
            1e-3 => |x, y| x * y / 1e-3,
            1e3 => |x, y| x * y / 1e3,
            _ => |x, y| x * y,
        };
        worst(&q, truth, 1e-12 * scale);
    }

    // (x - 1e6)(y - 1e6) about a corner a kilometre out.
    let far = vec![
        X,
        Y,
        Constant(1e6),
        Sub(0, 2),
        Sub(1, 2),
        Mul(3, 4),
        Z,
        Sub(6, 5),
    ];
    let q = fit(
        far,
        [1e6 + 1., 1e6 + 1., 0.],
        [1e6 + 2., 1e6 + 2., 5.],
        0.16,
    )
    .unwrap();
    worst(&q, |x, y| (x - 1e6) * (y - 1e6), 1e-8);
}

fn vol(body: &Brep, cx: &mut Cx<'_>) -> f64 {
    let rel = RelAccuracy::new(1e-7).unwrap();
    let mut budget = cx.budget();
    volume(body, rel, cx.scratch, &mut budget, cx.stop)
        .unwrap()
        .value
}

fn full_clean(name: &str, body: &Brep, cx: &mut Cx<'_>) {
    let full = scx_check::check(body, cx, scx_check::Scope::Full).unwrap();
    assert_eq!(full.class, scx_check::Class::Solid, "{name}: {full:?}");
    assert!(
        full.list.is_empty() && full.undecided.is_empty(),
        "{name}: {full:?}"
    );
}

fn sewn(panels: [NurbsSurface<3>; 6], cx: &mut Cx<'_>) -> Brep {
    let sheets = panels.map(|s| scx_make::nurbs_sheet(s, None, cx).unwrap().body);
    let refs = sheets.iter().collect::<Vec<_>>();
    let sewn = scx_stitch::stitch(&refs, scx_stitch::Want::Solid, cx).unwrap();
    assert_eq!(sewn.report.joined.len(), 12);
    sewn.done.body
}

fn reopened(body: &Brep, cx: &mut Cx<'_>) -> Brep {
    let part = Body::new("part", body);
    let file = write_bodies("part", &[part], &WriteOptions::default(), cx).unwrap();
    let exchange = scx_p21::parse(&file.into_parts().0.text).unwrap().exchange;
    let read = scx_step::import(&exchange, &scx_step::ReadOptions::default(), cx).unwrap();
    assert!(read.unbuilt.is_empty() && read.built.len() == 1);
    read.built[0].body.clone()
}

/// The saddle z = xy over [1, 2] x [1, 2], closed to z = 0 (volume 2.25) and to
/// z = xy - 0.75 (volume 0.75): Full clean as made, saved and reopened, and through STEP,
/// then cut by a block and rounded along the rim at x = 2.
#[test]
fn quilted_solids_check_full_and_take_a_cut_and_a_round() {
    let doc = Document::default();
    let mut plain = PlainCx::with_budget(2_000_000_000);
    let cx = &mut plain.cx(&doc);
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let [min, max] = [[1., 1., 0.], [2., 2., 5.]];
    let top = fit(vec![X, Y, Z, Mul(0, 1), Sub(2, 3)], min, max, 0.16).unwrap();
    let low = vec![X, Y, Z, Mul(0, 1), Constant(0.75), Sub(3, 4), Sub(5, 2)];
    let low = fit(low, min, max, 0.16).unwrap();
    let to_plane = top.panels_to(0., &mut budget, &stop).unwrap();
    let between = top.panels_between(&low, &mut budget, &stop).unwrap();
    // The block over [1.5, 4.5] x [1.5, 4.5] takes all above z = 2: the saddle there is over 2.25,
    // and the lower graph is under 2 where xy < 2.75.
    let above = 0.875 * 0.875 - 2. * 0.25;
    for (name, panels, truth) in [("plane", to_plane, 2.25), ("layer", between, 0.75)] {
        let made = sewn(panels, cx);
        let saved = scx_record::encode(&made).unwrap();
        let back = scx_record::decode(&saved, &doc, scx_record::Limits::default()).unwrap();
        let step = reopened(&made, cx);
        for (how, body) in [("made", &made), ("saved", &back), ("step", &step)] {
            full_clean(&format!("{name} {how}"), body, cx);
            let v = vol(body, cx);
            assert!((v - truth).abs() < 6e-4, "{name} {how}: {v}");
        }
        if name == "plane" {
            let frame = Frame::from_axes(Point3::new(1.5, 1.5, 2.), Vec3::X, Vec3::Z).unwrap();
            let tool = scx_make::block(&frame, [Length::from_mm(3.); 3], cx).unwrap();
            let cut = boolean(&made, &tool.body, BooleanOp::Subtract, cx).unwrap();
            full_clean("cut", &cut.body, cx);
            let v = vol(&cut.body, cx);
            assert!((v - (truth - above)).abs() < 3e-4, "cut: {v}");
        }
        let rim = made
            .edges()
            .find(|e| {
                let [p, q] = [e.start(), e.end()].map(scx_brep::Vertex::point);
                let upper = [p, q].iter().all(|p| p.x > 1.999 && p.z > 1.9);
                upper && (p.y - q.y).abs() > 0.5
            })
            .unwrap()
            .id();
        let ask = BlendAsk {
            edges: vec![rim],
            size: Size::Radius(Length::from_mm(0.1)),
            section: Section::Circle,
        };
        let round = blend(&made, &[ask], cx).unwrap_or_else(|e| panic!("{name} round: {e:?}"));
        full_clean("round", &round.done.body, cx);
        // By the angle between the faces, 65.9 to 48.2 degrees, over an edge sqrt(5) long.
        let taken = truth - vol(&round.done.body, cx);
        assert!((0.010..0.026).contains(&taken), "{name} round: {taken}");
    }
}
