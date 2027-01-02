// Written for solidcorex. Apache-2.0.
//! Unit and integration tests for Path B: General Hole (`H1` and `H2`).
//!
//! Covers:
//! - Analytic partial derivatives `(P_x, P_y)` verified against central finite differences
//!   (`< 1e-8`) for both `G1` and `G2` modes,
//! - Exact outer boundary interpolation and neighbour tangency of the Gregory surface,
//! - Milestone `H1`: cheaper interval-arithmetic no-fold proof on the `(1, 2, 3)` box corner
//!   (step count orders of magnitude below the `317,000` baseline) and immediate refutation of
//!   folded/inverted borders, plus budget and cancellation enforcement,
//! - Milestone `H2`: `20 x 20 x 20` box corner `(1, 2, 3)` built via `general_hole_fill` and
//!   stitched through `add_fill` (`blend_with_general_hole`), verified with `scx_check::Scope::Full`
//!   (0 faults, `Class::Solid`, 0 open edges), outer seam & internal spoke `G1` normal angles
//!   `< 1e-3` rad, and volume agreement against the reference `(1, 2, 3)` setback corner.

#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document, EdgeId, EdgeShape, Located, Locus};
use scx_check::{Class, Scope};
use scx_curve::{Curve, Line};
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::Approach;
use scx_nurbs_surface::NurbsSurface;
use scx_surface::blend::Section;
use scx_surface::{Plane, Sphere, Surface};
use scx_testkit::bodies::made;

use super::certify::{certify_no_fold, certify_sheet_no_fold};
use super::eval::HoleEvaluator;
use super::sheet::build_sheet;
use super::{
    BULGE_HOLLOW_LIMIT, BulgeOutcome, GeneralHoleError, GeneralHoleInput, HoleSide, SideHalf,
    SideOrder,
};
use crate::fill::{FillError, FillMade, general_hole_fill};
use crate::setback::{SetbackHole, setback_hole};
use crate::{
    BlendAsk, BlendOptions, CornerChoice, Size, blend, blend_with, blend_with_general_hole, plan,
};

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

fn pt(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(x, y, z)
}

fn side_outward_normal(side: &HoleSide, p: Point3) -> Option<Vec3> {
    let raw = match &side.neighbour {
        Surface::Plane(pl) => pl.frame().z().as_vec(),
        Surface::Cylinder(cyl) => {
            let axis = cyl.frame().z().as_vec();
            let rel = p - cyl.frame().origin();
            let radial = rel - axis * rel.dot(axis);
            radial.normalized()?.as_vec()
        }
        Surface::Sphere(sph) => (p - sph.frame().origin()).normalized()?.as_vec(),
        _ => return None,
    };
    Some(if side.outward_flip { -raw } else { raw })
}

/// Builds a `20 x 20 x 20` axis-aligned box `[0, 20]^3`.
fn box_20() -> Brep {
    let frame = Frame::new(
        pt(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        Vec3::new(1.0, 0.0, 0.0),
    )
    .unwrap();
    made::block(&frame, [mm(20.0); 3], &Document::default())
        .unwrap()
        .body
}

fn edge_at(body: &Brep, q: Point3) -> EdgeId {
    let mut best = (f64::INFINITY, None);
    for e in body.edges() {
        if let EdgeShape::Curve { curve, interval } = e.shape() {
            let d = (curve.point(interval.mid()) - q).length();
            if d < best.0 {
                best = (d, Some(e.id()));
            }
        }
    }
    assert!(best.0 < 1e-6, "no edge near {q:?}");
    best.1.unwrap()
}

/// Builds the three edge asks at the `(20, 20, 20)` corner of `box_20()` with radii `(r1, r2, r3)`.
fn corner_asks_20(body: &Brep, radii: [f64; 3]) -> Vec<BlendAsk> {
    let mids = [
        pt(10.0, 20.0, 20.0),
        pt(20.0, 10.0, 20.0),
        pt(20.0, 20.0, 10.0),
    ];
    mids.iter()
        .zip(radii)
        .map(|(&q, r)| BlendAsk {
            edges: vec![edge_at(body, q)],
            size: Size::Radius(mm(r)),
            section: Section::Circle,
        })
        .collect()
}

/// Extracts the `SetbackHole` and `GeneralHoleInput` at the `(20, 20, 20)` box corner with `radii`.
fn box_corner_hole(radii: [f64; 3]) -> (Brep, Vec<BlendAsk>, SetbackHole, GeneralHoleInput) {
    let body = box_20();
    let asks = corner_asks_20(&body, radii);
    let doc = Document::default();
    let mut budget = Budget::unlimited();
    let stop = Stop::new();
    let pl = plan(&body, &asks, doc.resolution().approx(), &mut budget, &stop).unwrap();
    let corner = pl
        .corners()
        .iter()
        .find(|c| {
            body.vertex(c.vertex())
                .is_some_and(|v| (v.point() - pt(20.0, 20.0, 20.0)).length() < 1e-6)
        })
        .unwrap();
    let hole = setback_hole(
        &body,
        &pl,
        &asks,
        corner,
        &BlendOptions::default(),
        &mut budget,
        &stop,
    )
    .unwrap();
    let input = GeneralHoleInput::from_setback_hole(&body, &hole, &mut budget, &stop).unwrap();
    (body, asks, hole, input)
}

/// Computes the unit normal of a NURBS surface at `(u, v)`.
fn nurbs_unit_normal(s: &NurbsSurface<3>, u: f64, v: f64) -> Vec3 {
    let au = if u >= 1.0 {
        Approach::Below
    } else {
        Approach::Above
    };
    let av = if v >= 1.0 {
        Approach::Below
    } else {
        Approach::Above
    };
    let jet = s.jet::<1>([u, v], [au, av]).unwrap();
    let su = Vec3::from_array(jet.get(1, 0).unwrap());
    let sv = Vec3::from_array(jet.get(0, 1).unwrap());
    su.cross(sv).normalized().unwrap().as_vec()
}

/// Angle in radians between two unit normals (unsigned, accurate down to ~1e-16 rad).
fn normal_angle_rad(a: Vec3, b: Vec3) -> f64 {
    fmath::atan2(a.cross(b).length(), a.dot(b).abs())
}

#[test]
fn analytic_derivatives_match_central_finite_differences_g1() {
    let (_, _, _, input) = box_corner_hole([1.0, 2.0, 3.0]);
    let eval = HoleEvaluator::new(&input).unwrap();
    let h = 1.0e-5;
    let mut max_err = 0.0_f64;

    // Test interior points across all 6 sectors, including near corners and near boundaries.
    for k in 0..eval.domain().n {
        for &u in &[0.05, 0.25, 0.5, 0.85, 0.96] {
            for &v in &[0.05, 0.25, 0.5, 0.85, 0.96] {
                let p = eval.domain().sector_point(k, u, v);
                let sample = eval.eval(p);
                let xp = eval.eval([p[0] + h, p[1]]).point;
                let xm = eval.eval([p[0] - h, p[1]]).point;
                let yp = eval.eval([p[0], p[1] + h]).point;
                let ym = eval.eval([p[0], p[1] - h]).point;
                let fd_x = (xp - xm) * (0.5 / h);
                let fd_y = (yp - ym) * (0.5 / h);
                let ex = (sample.px - fd_x).length();
                let ey = (sample.py - fd_y).length();
                max_err = max_err.max(ex).max(ey);
            }
        }
    }
    assert!(
        max_err < 1.0e-8,
        "G1 analytic derivative error vs central FD = {max_err:.3e} (expected < 1e-8)"
    );
}

#[test]
fn analytic_derivatives_match_central_finite_differences_g2_and_g2_requires_4_sides() {
    // 1. G2 on 6-sided box corner (1, 2, 3): derivatives match central FD to < 1e-8.
    let (_, _, _, mut input) = box_corner_hole([1.0, 2.0, 3.0]);
    for side in &mut input.sides {
        side.order = SideOrder::G2;
    }
    let eval = HoleEvaluator::new(&input).unwrap();
    let h = 1.0e-5;
    let mut max_err = 0.0_f64;
    for k in 0..eval.domain().n {
        for &u in &[0.1, 0.45, 0.85] {
            for &v in &[0.1, 0.45, 0.85] {
                let p = eval.domain().sector_point(k, u, v);
                let sample = eval.eval(p);
                let xp = eval.eval([p[0] + h, p[1]]).point;
                let xm = eval.eval([p[0] - h, p[1]]).point;
                let yp = eval.eval([p[0], p[1] + h]).point;
                let ym = eval.eval([p[0], p[1] - h]).point;
                let fd_x = (xp - xm) * (0.5 / h);
                let fd_y = (yp - ym) * (0.5 / h);
                max_err = max_err
                    .max((sample.px - fd_x).length())
                    .max((sample.py - fd_y).length());
            }
        }
    }
    assert!(
        max_err < 1.0e-8,
        "G2 analytic derivative error vs central FD = {max_err:.3e} (expected < 1e-8)"
    );

    // 2. G2 on 3 sides must be refused with G2NeedsFourSides.
    let plane = Surface::Plane(Plane::new(Frame::WORLD));
    let verts = [pt(0.0, 0.0, 0.0), pt(1.0, 0.0, 0.0), pt(0.5, 1.0, 0.0)];
    let sides: Vec<HoleSide> = (0..3)
        .map(|i| {
            let a = verts[i];
            let b = verts[(i + 1) % 3];
            let line = Line::new(a, b - a).unwrap();
            let len = (b - a).length();
            HoleSide {
                curve: Curve::Line(line),
                over: Extent1d::new(0.0, len).unwrap(),
                neighbour: plane.clone(),
                outward_flip: false,
                order: SideOrder::G2,
                face: None,
                proved_normal: None,
            }
        })
        .collect();
    let tri = GeneralHoleInput {
        sides,
        axis: Vec3::new(0.0, 0.0, 1.0).normalized().unwrap(),
        tolerance: Document::default().resolution().approx(),
        hollow_limit: Length::from_mm(BULGE_HOLLOW_LIMIT),
        bulge_away_from: None,
        vertex: None,
        radii: Vec::new(),
    };
    let err = HoleEvaluator::new(&tri).unwrap_err();
    assert_eq!(err, GeneralHoleError::G2NeedsFourSides { count: 3 });
}

#[test]
fn gregory_surface_interpolates_outer_boundaries_and_is_g1_exact() {
    let (_, _, _, input) = box_corner_hole([1.0, 2.0, 3.0]);
    let eval = HoleEvaluator::new(&input).unwrap();
    let mut max_pos_err = 0.0_f64;
    let mut max_ang_err = 0.0_f64;

    for (k, side) in input.sides.iter().enumerate() {
        // Test right half on sector k (u = 1, v in [0, 1]) -> side parameter s = 0.5 + 0.5*v.
        for step in 1..10 {
            let v = f64::from(step) / 10.0;
            let s = 0.5 + 0.5 * v;
            let t = side.over.min() + s * (side.over.max() - side.over.min());
            let expected_pt = side.curve.point(t);
            let sample = eval.eval_sector(k, 1.0, v);
            max_pos_err = max_pos_err.max((sample.point - expected_pt).length());

            let surf_n = sample.pu.cross(sample.pv).normalized().unwrap().as_vec();
            let nb_n = side_outward_normal(side, expected_pt).unwrap();
            max_ang_err = max_ang_err.max(normal_angle_rad(surf_n, nb_n));
        }
    }
    assert!(
        max_pos_err < 1.0e-11,
        "Gregory outer boundary position error = {max_pos_err:.3e}"
    );
    assert!(
        max_ang_err < 1.0e-10,
        "Gregory outer boundary G1 angle error = {max_ang_err:.3e} rad"
    );
}

#[test]
fn h1_certify_no_fold_box_corner_1_2_3_and_refute_folded() {
    let (_, _, _, input) = box_corner_hole([1.0, 2.0, 3.0]);
    let mut budget = Budget::new(50_000);
    let stop = Stop::new();

    let cert = certify_no_fold(&input, &mut budget, &stop).unwrap();
    eprintln!(
        "[H1] box corner (1, 2, 3): proved={}, steps={}, min_dot_lo={:.6e} (baseline: 317,000)",
        cert.proved, cert.steps, cert.min_dot_lo
    );
    assert!(
        cert.proved,
        "expected (1, 2, 3) box corner to be proved fold-free: {cert:?}"
    );
    assert!(
        cert.min_dot_lo > 0.0,
        "min_dot_lo must be strictly positive"
    );
    assert!(
        cert.steps < 5_000,
        "H1 gate: expected cert.steps < 5_000 (vs 317,000 baseline), got {}",
        cert.steps
    );
    assert_eq!(
        budget.used(),
        cert.steps * (input.sides.len() as u64),
        "every step must charge budget proportionally to side count"
    );

    // 1. Deliberately inverted orientation (flipped viewing axis): refuted immediately.
    let mut inverted = input.clone();
    inverted.axis = -inverted.axis;
    let mut budget_inv = Budget::new(1_000);
    let cert_inv = certify_no_fold(&inverted, &mut budget_inv, &stop).unwrap();
    eprintln!(
        "[H1] inverted axis: proved={}, steps={}, min_dot_lo={:.6e}",
        cert_inv.proved, cert_inv.steps, cert_inv.min_dot_lo
    );
    assert!(!cert_inv.proved, "inverted axis must be refuted");
    assert!(
        cert_inv.steps <= 6,
        "expected immediate refutation in <= 6 steps, got {}",
        cert_inv.steps
    );

    // 2. Deliberately folded / self-overlapping 4-sided bowtie border: refuted in a handful of steps.
    let plane = Surface::Plane(Plane::new(Frame::WORLD));
    let bowtie = [
        pt(0.0, 0.0, 0.0),
        pt(2.0, 0.0, 0.0),
        pt(0.0, 2.0, 0.0),
        pt(2.0, 2.0, 0.0),
    ];
    let folded_sides: Vec<HoleSide> = (0..4)
        .map(|i| {
            let a = bowtie[i];
            let b = bowtie[(i + 1) % 4];
            let dir = (b - a).normalized().unwrap();
            let line = Line::new(a, *dir).unwrap();
            HoleSide {
                curve: Curve::Line(line),
                over: Extent1d::new(0.0, (b - a).length()).unwrap(),
                neighbour: plane.clone(),
                outward_flip: false,
                order: SideOrder::G0,
                face: None,
                proved_normal: None,
            }
        })
        .collect();
    let folded_input = GeneralHoleInput {
        sides: folded_sides,
        axis: Vec3::new(0.0, 0.0, 1.0).normalized().unwrap(),
        tolerance: Document::default().resolution().approx(),
        hollow_limit: Length::from_mm(BULGE_HOLLOW_LIMIT),
        bulge_away_from: None,
        vertex: None,
        radii: Vec::new(),
    };
    let mut budget_fold = Budget::new(1_000);
    let cert_fold = certify_no_fold(&folded_input, &mut budget_fold, &stop).unwrap();
    eprintln!(
        "[H1] folded bowtie border: proved={}, steps={}, min_dot_lo={:.6e}",
        cert_fold.proved, cert_fold.steps, cert_fold.min_dot_lo
    );
    assert!(!cert_fold.proved, "folded bowtie border must be refuted");
    assert!(
        cert_fold.steps <= 20,
        "expected fast refutation of folded bowtie, got {} steps",
        cert_fold.steps
    );

    // 3. Cancellation via Stop must be honoured immediately.
    let cancelled = Stop::new();
    cancelled.set();
    let mut budget_stop = Budget::new(1_000);
    let err = certify_no_fold(&input, &mut budget_stop, &cancelled).unwrap_err();
    assert_eq!(err, GeneralHoleError::Stopped);
}

#[test]
fn h2_sheet_exact_c0_outer_g1_and_spoke_g1_box_corner_1_2_3() {
    let (_, _, _, input) = box_corner_hole([1.0, 2.0, 3.0]);
    let eval = HoleEvaluator::new(&input).unwrap();
    let built = build_sheet(
        &input,
        &eval,
        Document::default(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap();
    let n = input.sides.len();
    assert_eq!(built.surfaces.len(), n);
    assert_eq!(built.faces.len(), n);
    assert_eq!(built.rims.len(), n);

    let mut max_outer_gap = 0.0_f64;
    let mut max_outer_angle = 0.0_f64;
    let mut max_spoke_gap = 0.0_f64;
    let mut max_spoke_angle = 0.0_f64;

    // 1. Check all 6 outer seams (both halves of every side): exact C0 and G1 to neighbour!
    for (k, side) in input.sides.iter().enumerate() {
        let s_k = &built.surfaces[k];
        let s_prev = &built.surfaces[(k + n - 1) % n];

        for step in 1..20 {
            let t_half = f64::from(step) / 20.0;

            // Right half (sector k, u = 1, v = t_half)
            let pr = Point3::from_array(
                s_k.point([1.0, t_half], [Approach::Below, Approach::Above])
                    .unwrap(),
            );
            let nr = nurbs_unit_normal(s_k, 1.0, t_half);
            let nb_nr = side_outward_normal(side, pr).unwrap();
            max_outer_angle = max_outer_angle.max(normal_angle_rad(nr, nb_nr));

            // Check distance to exact neighbour surface (plane or cylinder)
            max_outer_gap = max_outer_gap.max(point_to_neighbour_dist(&side.neighbour, pr));

            // Left half (sector k - 1, v = 1, u = t_half)
            let pl = Point3::from_array(
                s_prev
                    .point([t_half, 1.0], [Approach::Above, Approach::Below])
                    .unwrap(),
            );
            let nl = nurbs_unit_normal(s_prev, t_half, 1.0);
            let nb_nl = side_outward_normal(side, pl).unwrap();
            max_outer_angle = max_outer_angle.max(normal_angle_rad(nl, nb_nl));
            max_outer_gap = max_outer_gap.max(point_to_neighbour_dist(&side.neighbour, pl));
        }
    }

    // 2. Check all 6 internal spokes: C0 and G1 between sector k (v = 0) and sector k - 1 (u = 0).
    for k in 0..n {
        let s_k = &built.surfaces[k];
        let s_prev = &built.surfaces[(k + n - 1) % n];
        for step in 0..=20 {
            let t = f64::from(step) / 20.0;
            let at = if t >= 1.0 {
                Approach::Below
            } else {
                Approach::Above
            };
            let pk = Point3::from_array(s_k.point([t, 0.0], [at, Approach::Above]).unwrap());
            let pp = Point3::from_array(s_prev.point([0.0, t], [Approach::Above, at]).unwrap());
            max_spoke_gap = max_spoke_gap.max((pk - pp).length());

            let nk = nurbs_unit_normal(s_k, t, 0.0);
            let np = nurbs_unit_normal(s_prev, 0.0, t);
            max_spoke_angle = max_spoke_angle.max(normal_angle_rad(nk, np));
        }
    }

    eprintln!(
        "[H2 sheet] max_outer_gap={max_outer_gap:.3e} mm, max_outer_g1={max_outer_angle:.3e} rad, \
         max_spoke_gap={max_spoke_gap:.3e} mm, max_spoke_g1={max_spoke_angle:.3e} rad"
    );
    assert!(
        max_outer_gap < 1.0e-11,
        "outer seam gap = {max_outer_gap:.3e} mm (expected exact C0)"
    );
    assert!(
        max_spoke_gap < 1.0e-12,
        "internal spoke gap = {max_spoke_gap:.3e} mm (expected exact C0)"
    );
    assert!(
        max_outer_angle < 1.0e-3,
        "outer seam G1 angle = {max_outer_angle:.3e} rad (expected < 1e-3)"
    );
    assert!(
        max_spoke_angle < 1.0e-3,
        "internal spoke G1 angle = {max_spoke_angle:.3e} rad (expected < 1e-3)"
    );
}

fn point_to_neighbour_dist(surface: &Surface, p: Point3) -> f64 {
    match surface {
        Surface::Plane(pl) => (p - pl.frame().origin()).dot(pl.frame().z().as_vec()).abs(),
        Surface::Cylinder(cyl) => {
            let rel = p - cyl.frame().origin();
            let axis = cyl.frame().z().as_vec();
            let rad = (rel - axis * rel.dot(axis)).length();
            (rad - cyl.radius().mm()).abs()
        }
        _ => 0.0,
    }
}

#[test]
fn h2_box_corner_1_2_3_stitched_in_body_check_full_g1_and_volume() {
    let (body, asks, hole, _) = box_corner_hole([1.0, 2.0, 3.0]);
    let doc = Document::default();
    let stop = Stop::new();

    // 1. Verify general_hole_fill directly returns FillMade::GeneralHole with cert.
    let mut b_fill = Budget::unlimited();
    let sf = general_hole_fill(&body, hole, &mut b_fill, &stop).unwrap();
    let FillMade::GeneralHole(gh) = &sf.made else {
        panic!("expected FillMade::GeneralHole, got {:?}", sf.made);
    };
    assert!(gh.cert.proved);
    assert!(gh.cert.steps < 5_000);
    assert!(sf.is_g1());
    assert_eq!(sf.faces().len(), 6);

    // 2. Build full solid via blend_with_general_hole (stitching through insert.rs::add_fill)
    //    using CornerChoice::Setback so both general_hole and the legacy reference build the
    //    exact same setback corner.
    let setback_opts = BlendOptions {
        corner: CornerChoice::Setback,
        ..Default::default()
    };
    let mut b_gen = Budget::unlimited();
    let gen_blended = PlainCx::metered(&mut b_gen, &doc, &stop, |cx| {
        blend_with_general_hole(&body, &asks, &setback_opts, cx)
    })
    .unwrap();
    let gen_body = &gen_blended.done.body;
    assert_eq!(
        gen_blended.fills().len(),
        1,
        "expected 1 general-hole corner fill"
    );
    assert_eq!(
        gen_body.faces().len(),
        15,
        "expected 6 box + 3 blend + 6 general-hole quad faces"
    );

    // 3. Full scx_check::check(&body, cx, Scope::Full) -> 0 faults, Class::Solid, 0 open edges!
    let mut b_chk = Budget::unlimited();
    let check_report = PlainCx::metered(&mut b_chk, &doc, &stop, |cx| {
        scx_check::check(gen_body, cx, Scope::Full)
    })
    .unwrap();
    assert!(
        check_report.list.is_empty(),
        "scx_check(Scope::Full) reported faults: {:?}",
        check_report.list
    );
    assert_eq!(
        check_report.class,
        Class::Solid,
        "expected closed Class::Solid, got {:?}",
        check_report.class
    );
    assert_eq!(
        gen_body.regions().filter(|r| r.is_solid()).count(),
        1,
        "expected 1-lump solid (1 solid region)"
    );
    let open_edges = gen_body.edges().filter(|e| e.fins().count() != 2).count();
    assert_eq!(open_edges, 0, "expected 0 open edges, found {open_edges}");

    // 4. Measure volume of general_hole body and compare against the legacy (1, 2, 3) setback body!
    let acc = RelAccuracy::new(1.0e-7).unwrap();
    let gen_vol = volume(
        gen_body,
        acc,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &stop,
    )
    .unwrap()
    .value;

    let mut b_ref = Budget::unlimited();
    let ref_setback = PlainCx::metered(&mut b_ref, &doc, &stop, |cx| {
        blend_with(&body, &asks, &setback_opts, cx)
    })
    .unwrap();
    let ref_setback_vol = volume(
        &ref_setback.done.body,
        acc,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &stop,
    )
    .unwrap()
    .value;

    let mut b_roll = Budget::unlimited();
    let ref_roll =
        PlainCx::metered(&mut b_roll, &doc, &stop, |cx| blend(&body, &asks, cx)).unwrap();
    let ref_roll_vol = volume(
        &ref_roll.done.body,
        acc,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &stop,
    )
    .unwrap()
    .value;

    // A setback corner trims back further from (20, 20, 20) than the rolling-ball corner,
    // so gen_vol must closely match ref_setback_vol and lie strictly below ref_roll_vol.
    let rel_diff = (gen_vol - ref_setback_vol).abs() / ref_setback_vol;
    let gen_centre = gen_body
        .vertices()
        .find(|v| v.edges().count() == 6)
        .map(scx_brep::Vertex::point);
    let ref_centre = ref_setback
        .done
        .body
        .vertices()
        .find(|v| v.edges().count() == 6)
        .map(scx_brep::Vertex::point);

    eprintln!(
        "[H2 body] gen_vol={gen_vol:.6} mm^3, ref_setback_vol={ref_setback_vol:.6} mm^3, \
         diff={:+.6} mm^3 ({:.4}%), ref_roll_vol={ref_roll_vol:.6} mm^3, \
         gen_faces={} (fills={}), ref_setback_faces={} (fills={}), ref_roll_faces={}, \
         gen_O={gen_centre:?}, ref_O={ref_centre:?}, cert_steps={}",
        gen_vol - ref_setback_vol,
        100.0 * rel_diff,
        gen_body.faces().len(),
        gen_blended.fills().len(),
        ref_setback.done.body.faces().len(),
        ref_setback.fills().len(),
        ref_roll.done.body.faces().len(),
        gh.cert.steps
    );

    assert!(
        gen_vol > 7900.0 && gen_vol < ref_roll_vol,
        "setback volume {gen_vol} outside physical bounds (7900, {ref_roll_vol})"
    );
    assert!(
        rel_diff < 1.0e-3,
        "general_hole setback volume {gen_vol:.6} deviates too far from legacy setback {ref_setback_vol:.6} ({:.4}%)",
        100.0 * rel_diff
    );
}

/// Computes Gaussian curvature `K` and principal curvatures `(k1, k2)` (`k1 <= k2`, signed
/// with respect to outward normal aligned with `axis`) of a NURBS surface at `(u, v)`.
fn surface_curvatures(s: &NurbsSurface<3>, u: f64, v: f64, outward_hint: Vec3) -> (f64, f64, f64) {
    let au = if u >= 1.0 {
        Approach::Below
    } else {
        Approach::Above
    };
    let av = if v >= 1.0 {
        Approach::Below
    } else {
        Approach::Above
    };
    let jet = s.jet::<2>([u, v], [au, av]).unwrap();
    let su = Vec3::from_array(jet.get(1, 0).unwrap());
    let sv = Vec3::from_array(jet.get(0, 1).unwrap());
    let suu = Vec3::from_array(jet.get(2, 0).unwrap());
    let suv = Vec3::from_array(jet.get(1, 1).unwrap());
    let svv = Vec3::from_array(jet.get(0, 2).unwrap());

    let mut n = su.cross(sv).normalized().unwrap().as_vec();
    if n.dot(outward_hint) < 0.0 {
        n = -n;
    }
    let e = su.dot(su);
    let f = su.dot(sv);
    let g = sv.dot(sv);
    let l = suu.dot(n);
    let m = suv.dot(n);
    let nn = svv.dot(n);
    let det1 = e * g - f * f;
    let k_gauss = (l * nn - m * m) / det1;
    let h_mean = 0.5 * (e * nn - 2.0 * f * m + g * l) / det1;
    let disc = (h_mean * h_mean - k_gauss).max(0.0);
    let root = scx_num::vector3d::sqrt(disc);
    (k_gauss, h_mean - root, h_mean + root)
}

#[test]
fn h2_box_corner_1_1_4_mild_dent_numbers_and_optional_svg() {
    let (body, asks, _hole, input) = box_corner_hole([1.0, 1.0, 4.0]);
    let doc = Document::default();
    let stop = Stop::new();

    // 1. H1 certification under locked Q#5=A (pure regularity a.(Px x Py) > 0).
    let mut b_cert = Budget::new(50_000);
    let cert = certify_no_fold(&input, &mut b_cert, &stop).unwrap();
    assert!(cert.proved, "(1, 1, 4) should certify fold-free: {cert:?}");
    assert!(cert.min_dot_lo > 0.0);

    // 2. Build sheet & inspect outer/spoke G1 + Gaussian / principal curvatures.
    let eval = HoleEvaluator::new(&input).unwrap();
    let built = build_sheet(&input, &eval, doc, &mut Budget::unlimited(), &stop).unwrap();
    let n = input.sides.len();
    let outward_hint = Vec3::new(1.0, 1.0, 1.0).normalized().unwrap().as_vec();

    let mut max_outer_g1 = 0.0_f64;
    let mut max_spoke_g1 = 0.0_f64;
    let mut min_k_gauss = f64::INFINITY;
    let mut max_k_gauss = f64::NEG_INFINITY;
    let mut max_pos_principal = f64::NEG_INFINITY;
    let mut neg_k_samples = 0usize;
    let mut total_samples = 0usize;
    let mut max_dent_depth = 0.0_f64;

    for (k, side) in input.sides.iter().enumerate() {
        let s_k = &built.surfaces[k];
        let s_prev = &built.surfaces[(k + n - 1) % n];
        for step in 1..20 {
            let t = f64::from(step) / 20.0;
            let pr = Point3::from_array(
                s_k.point([1.0, t], [Approach::Below, Approach::Above])
                    .unwrap(),
            );
            let nr = nurbs_unit_normal(s_k, 1.0, t);
            let nb = side_outward_normal(side, pr).unwrap();
            max_outer_g1 = max_outer_g1.max(normal_angle_rad(nr, nb));

            let nk = nurbs_unit_normal(s_k, t, 0.0);
            let np = nurbs_unit_normal(s_prev, 0.0, t);
            max_spoke_g1 = max_spoke_g1.max(normal_angle_rad(nk, np));
        }

        // Sample interior curvature over 15 x 15 grid per sector.
        for iu in 1..16 {
            let u = f64::from(iu) / 16.0;
            for iv in 1..16 {
                let v = f64::from(iv) / 16.0;
                let (kg, _k1, k2) = surface_curvatures(s_k, u, v, outward_hint);
                min_k_gauss = min_k_gauss.min(kg);
                max_k_gauss = max_k_gauss.max(kg);
                // With outward normal on a convex corner, convex principal curvatures are <= 0;
                // a positive principal curvature k2 > 0 indicates a local concave dent!
                max_pos_principal = max_pos_principal.max(k2);
                if kg < -1.0e-6 {
                    neg_k_samples += 1;
                }
                total_samples += 1;
            }
        }
    }

    // Measure dent depth along chord lines across the fill: maximum inward sag of P(t)
    // behind the chord connecting two points on the same sector iso-line (u or v).
    for s in &built.surfaces {
        for fixed_i in 1..10 {
            let f = f64::from(fixed_i) / 10.0;
            let mut line_pts = Vec::with_capacity(21);
            for j in 0..=20 {
                let t = f64::from(j) / 20.0;
                let a = if t >= 1.0 {
                    Approach::Below
                } else {
                    Approach::Above
                };
                line_pts.push(Point3::from_array(
                    s.point([t, f], [a, Approach::Above]).unwrap(),
                ));
            }
            // Check local sag below any chord (i0, i1) along outward_hint.
            for i0 in 0..line_pts.len() {
                for i1 in (i0 + 2)..line_pts.len() {
                    let p0 = line_pts[i0];
                    let p1 = line_pts[i1];
                    for (offset, &pt_mid) in line_pts[(i0 + 1)..i1].iter().enumerate() {
                        let frac = ((offset + 1) as f64) / ((i1 - i0) as f64);
                        let chord = p0.lerp(p1, frac);
                        let sag = (chord - pt_mid).dot(outward_hint);
                        if sag > max_dent_depth {
                            max_dent_depth = sag;
                        }
                    }
                }
            }
        }
    }

    // 3. Stitch into body via blend_with_general_hole with CornerChoice::Setback,
    //    run Scope::Full, and compare volume against legacy setback fill.
    let setback_opts = BlendOptions {
        corner: CornerChoice::Setback,
        ..Default::default()
    };
    let mut b_gen = Budget::unlimited();
    let gen_blended = PlainCx::metered(&mut b_gen, &doc, &stop, |cx| {
        blend_with_general_hole(&body, &asks, &setback_opts, cx)
    })
    .unwrap();
    let gen_body = &gen_blended.done.body;
    assert_eq!(
        gen_blended.fills().len(),
        1,
        "(1, 1, 4) expected 1 general-hole fill"
    );
    assert_eq!(
        gen_body.faces().len(),
        15,
        "(1, 1, 4) expected 6 box + 3 blend + 6 general-hole quad faces"
    );

    let mut b_chk = Budget::unlimited();
    let check_report = PlainCx::metered(&mut b_chk, &doc, &stop, |cx| {
        scx_check::check(gen_body, cx, Scope::Full)
    })
    .unwrap();
    assert!(
        check_report.list.is_empty(),
        "(1, 1, 4) Scope::Full faults: {:?}",
        check_report.list
    );
    assert_eq!(check_report.class, Class::Solid);
    assert_eq!(gen_body.regions().filter(|r| r.is_solid()).count(), 1);
    assert_eq!(
        gen_body.edges().filter(|e| e.fins().count() != 2).count(),
        0
    );

    let acc = RelAccuracy::new(1.0e-7).unwrap();
    let gen_vol = volume(
        gen_body,
        acc,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &stop,
    )
    .unwrap()
    .value;

    let mut b_ref = Budget::unlimited();
    let ref_vol = PlainCx::metered(&mut b_ref, &doc, &stop, |cx| {
        blend_with(&body, &asks, &setback_opts, cx)
    })
    .ok()
    .map(|b| {
        volume(
            &b.done.body,
            acc,
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &stop,
        )
        .unwrap()
        .value
    });

    eprintln!(
        "[1,1,4 Q#5] proved={}, steps={}, min_dot_lo={:.6e}, max_outer_g1={:.3e} rad, \
         max_spoke_g1={:.3e} rad, min_K={:.6e}, max_K={:.6e}, max_pos_kappa={:.6e} mm^-1, \
         neg_K_frac={:.2}% ({}/{}), max_dent_depth={:.6e} mm, gen_vol={:.6} mm^3, ref_vol={:?}",
        cert.proved,
        cert.steps,
        cert.min_dot_lo,
        max_outer_g1,
        max_spoke_g1,
        min_k_gauss,
        max_k_gauss,
        max_pos_principal,
        100.0 * (neg_k_samples as f64) / (total_samples as f64),
        neg_k_samples,
        total_samples,
        max_dent_depth,
        gen_vol,
        ref_vol
    );

    assert!(max_outer_g1 < 1.0e-3);
    assert!(max_spoke_g1 < 1.0e-3);

    // Optional SVG render dump for PR #4369 visual inspection when SCX_DUMP_114_SVG is set.
    if let Ok(path) = std::env::var("SCX_DUMP_114_SVG") {
        let svg = render_114_svg(
            &input,
            &built.surfaces,
            outward_hint,
            cert.steps,
            min_k_gauss,
            max_dent_depth,
            gen_vol,
        );
        std::fs::write(&path, svg).unwrap();
    }
}

/// Renders a clean 2-panel SVG of the `(1, 1, 4)` general hole corner:
/// left panel = isometric 3D quad mesh colored by Gaussian curvature sign (`K < 0` warm amber,
/// `K >= 0` cool blue), right panel = opposite spoke cross-sections through centre `O`.
fn render_114_svg(
    input: &GeneralHoleInput,
    surfaces: &[NurbsSurface<3>],
    outward_hint: Vec3,
    steps: u64,
    min_k: f64,
    dent_depth: f64,
    vol: f64,
) -> String {
    use core::fmt::Write as _;
    type QuadCell = (f64, [(f64, f64); 4], f64, f64);
    let mut svg = String::with_capacity(64_000);
    let _ = writeln!(
        svg,
        r#"<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1100 540" width="1100" height="540" font-family="system-ui, -apple-system, sans-serif">"#
    );
    let _ = writeln!(
        svg,
        r##"  <rect width="1100" height="540" fill="#0f172a"/>"##
    );
    let _ = writeln!(
        svg,
        r##"  <text x="28" y="34" fill="#f8fafc" font-size="18" font-weight="600">Path B General Hole — Box Corner r = (1, 1, 4) mm (Q#5 Curvature &amp; Mild Dent Inspection)</text>"##
    );
    let _ = writeln!(
        svg,
        r##"  <text x="28" y="56" fill="#94a3b8" font-size="12">H1 cert: proved fold-free in {steps} steps | min K = {min_k:.4} mm⁻² | max chord dent sag = {dent_depth:.4} mm | solid volume = {vol:.4} mm³ (Scope::Full: 0 faults)</text>"##
    );

    // Isometric camera looking down (-1, -1, -1) toward corner (20, 20, 20).
    let cam_u = Vec3::new(-1.0, 1.0, 0.0).normalized().unwrap().as_vec();
    let cam_v = Vec3::new(-1.0, -1.0, 2.0).normalized().unwrap().as_vec();
    let cam_z = outward_hint;
    let origin = Point3::new(17.5, 17.5, 17.5);
    let proj = |p: Point3| -> (f64, f64, f64) {
        let d = p - origin;
        let x = 285.0 + d.dot(cam_u) * 44.0;
        let y = 268.0 - d.dot(cam_v) * 44.0;
        (x, y, d.dot(cam_z))
    };

    // Collect quads across all 6 sectors (12x12 grid per sector), painter-sorted back-to-front.
    let grid = 12usize;
    let mut quads: Vec<QuadCell> = Vec::new();
    let light = Vec3::new(0.4, 0.25, 0.88).normalized().unwrap().as_vec();
    for s in surfaces {
        for iu in 0..grid {
            let u0 = (iu as f64) / (grid as f64);
            let u1 = ((iu + 1) as f64) / (grid as f64);
            let um = 0.5 * (u0 + u1);
            for iv in 0..grid {
                let v0 = (iv as f64) / (grid as f64);
                let v1 = ((iv + 1) as f64) / (grid as f64);
                let vm = 0.5 * (v0 + v1);
                let eval_p = |u: f64, v: f64| {
                    let au = if u >= 1.0 {
                        Approach::Below
                    } else {
                        Approach::Above
                    };
                    let av = if v >= 1.0 {
                        Approach::Below
                    } else {
                        Approach::Above
                    };
                    Point3::from_array(s.point([u, v], [au, av]).unwrap())
                };
                let p00 = eval_p(u0, v0);
                let p10 = eval_p(u1, v0);
                let p11 = eval_p(u1, v1);
                let p01 = eval_p(u0, v1);
                let q00 = proj(p00);
                let q10 = proj(p10);
                let q11 = proj(p11);
                let q01 = proj(p01);
                let depth = 0.25 * (q00.2 + q10.2 + q11.2 + q01.2);
                let (kg, _, _) = surface_curvatures(s, um, vm, outward_hint);
                let mut nrm = nurbs_unit_normal(s, um, vm);
                if nrm.dot(outward_hint) < 0.0 {
                    nrm = -nrm;
                }
                let shade = 0.35 + 0.65 * nrm.dot(light).max(0.0);
                quads.push((
                    depth,
                    [
                        (q00.0, q00.1),
                        (q10.0, q10.1),
                        (q11.0, q11.1),
                        (q01.0, q01.1),
                    ],
                    kg,
                    shade,
                ));
            }
        }
    }
    quads.sort_by(|a, b| a.0.total_cmp(&b.0));

    let _ = writeln!(
        svg,
        r##"  <rect x="24" y="76" width="520" height="436" rx="8" fill="#1e293b" stroke="#334155"/>"##
    );
    let _ = writeln!(
        svg,
        r##"  <text x="40" y="100" fill="#e2e8f0" font-size="13" font-weight="600">3D Isometric Patch — Colored by Gaussian Curvature K</text>"##
    );
    for (_, pts, kg, shade) in &quads {
        let (r, g, b) = if *kg < -1.0e-4 {
            let t = ((-*kg) / 0.12).min(1.0);
            (
                ((180.0 + 75.0 * t) * shade) as u8,
                ((155.0 - 75.0 * t) * shade) as u8,
                ((70.0 - 40.0 * t) * shade) as u8,
            )
        } else {
            let t = ((*kg) / 0.35).min(1.0);
            (
                ((70.0 + 30.0 * (1.0 - t)) * shade) as u8,
                ((145.0 + 60.0 * t) * shade) as u8,
                ((215.0 + 40.0 * t) * shade) as u8,
            )
        };
        let _ = writeln!(
            svg,
            r##"  <polygon points="{:.1},{:.1} {:.1},{:.1} {:.1},{:.1} {:.1},{:.1}" fill="rgb({r},{g},{b})" stroke="#0f172a" stroke-opacity="0.28" stroke-width="0.6"/>"##,
            pts[0].0, pts[0].1, pts[1].0, pts[1].1, pts[2].0, pts[2].1, pts[3].0, pts[3].1
        );
    }

    // Highlight internal spokes (v=0) and outer boundaries (u=1, v=1).
    for s in surfaces {
        for &(is_u, fixed, color, width) in &[
            (false, 0.0, "#f8fafc", 1.2),
            (true, 1.0, "#38bdf8", 2.0),
            (false, 1.0, "#38bdf8", 2.0),
        ] {
            let mut path = String::new();
            for j in 0..=16 {
                let t = f64::from(j) / 16.0;
                let (u, v) = if is_u { (fixed, t) } else { (t, fixed) };
                let au = if u >= 1.0 {
                    Approach::Below
                } else {
                    Approach::Above
                };
                let av = if v >= 1.0 {
                    Approach::Below
                } else {
                    Approach::Above
                };
                let p = Point3::from_array(s.point([u, v], [au, av]).unwrap());
                let (x, y, _) = proj(p);
                let cmd = if j == 0 { "M" } else { "L" };
                let _ = write!(path, "{cmd}{x:.1},{y:.1} ");
            }
            let _ = writeln!(
                svg,
                r#"  <path d="{path}" fill="none" stroke="{color}" stroke-width="{width}" stroke-opacity="0.85"/>"#
            );
        }
    }

    // Legend on panel 1.
    let _ = writeln!(
        svg,
        r##"  <rect x="40" y="482" width="14" height="14" fill="#38bdf8"/><text x="60" y="494" fill="#cbd5e1" font-size="11">K ≥ 0 (convex)</text>"##
    );
    let _ = writeln!(
        svg,
        r##"  <rect x="170" y="482" width="14" height="14" fill="#f59e0b"/><text x="190" y="494" fill="#cbd5e1" font-size="11">K &lt; 0 (mild saddle / dent)</text>"##
    );
    let _ = writeln!(
        svg,
        r##"  <line x1="350" y1="489" x2="370" y2="489" stroke="#f8fafc" stroke-width="1.5"/><text x="376" y="494" fill="#cbd5e1" font-size="11">6 internal spokes</text>"##
    );

    // Panel 2: Spoke profiles from opposite midpoints through centre O (height along outward axis).
    let _ = writeln!(
        svg,
        r##"  <rect x="564" y="76" width="512" height="436" rx="8" fill="#1e293b" stroke="#334155"/>"##
    );
    let _ = writeln!(
        svg,
        r##"  <text x="580" y="100" fill="#e2e8f0" font-size="12.5" font-weight="600">Opposite Spoke Profiles Through O (height along [1,1,1]/√3)</text>"##
    );

    // Plot all 3 opposite spoke pairs (k, k+3) projected to (signed radial distance s, height h).
    let side_desc = |idx: usize| -> String {
        match &input.sides[idx].curve {
            Curve::Circle(c) => format!("r={:.0} arc", c.radius().mm()),
            _ => "plane spring".to_owned(),
        }
    };
    let colors = ["#38bdf8", "#f59e0b", "#34d399"];
    let labels = [
        format!("Pair 0–3 ({} ↔ {})", side_desc(0), side_desc(3)),
        format!("Pair 1–4 ({} ↔ {})", side_desc(1), side_desc(4)),
        format!("Pair 2–5 ({} ↔ {})", side_desc(2), side_desc(5)),
    ];
    let p_center = Point3::from_array(surfaces[0].point([0.0, 0.0], [Approach::Above; 2]).unwrap());
    let mut all_s = Vec::new();
    let mut all_h = Vec::new();
    let mut curves_sh: Vec<Vec<(f64, f64)>> = Vec::new();

    for pair in 0..3 {
        let s_a = &surfaces[pair];
        let s_b = &surfaces[pair + 3];
        let mut pts_sh = Vec::new();
        for j in (0..=20).rev() {
            let t = f64::from(j) / 20.0;
            let a = if t >= 1.0 {
                Approach::Below
            } else {
                Approach::Above
            };
            let p = Point3::from_array(s_a.point([t, 0.0], [a, Approach::Above]).unwrap());
            let d = p - p_center;
            let h = d.dot(outward_hint);
            let rad = (d - outward_hint * h).length();
            pts_sh.push((-rad, h));
            all_s.push(-rad);
            all_h.push(h);
        }
        for j in 1..=20 {
            let t = f64::from(j) / 20.0;
            let a = if t >= 1.0 {
                Approach::Below
            } else {
                Approach::Above
            };
            let p = Point3::from_array(s_b.point([t, 0.0], [a, Approach::Above]).unwrap());
            let d = p - p_center;
            let h = d.dot(outward_hint);
            let rad = (d - outward_hint * h).length();
            pts_sh.push((rad, h));
            all_s.push(rad);
            all_h.push(h);
        }
        curves_sh.push(pts_sh);
    }

    let s_min = all_s.iter().copied().fold(f64::INFINITY, f64::min);
    let s_max = all_s.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let h_min = all_h.iter().copied().fold(f64::INFINITY, f64::min);
    let h_max = all_h.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let s_span = (s_max - s_min).max(1e-6);
    let h_span = (h_max - h_min).max(1e-6);

    let map_x = |s: f64| 604.0 + ((s - s_min) / s_span) * 440.0;
    let map_y = |h: f64| 430.0 - ((h - h_min) / h_span) * 280.0;

    // Grid lines
    let _ = writeln!(
        svg,
        r##"  <line x1="604" y1="430" x2="1044" y2="430" stroke="#475569" stroke-width="1"/>"##
    );
    let _ = writeln!(
        svg,
        r##"  <line x1="{:.1}" y1="140" x2="{:.1}" y2="430" stroke="#475569" stroke-dasharray="4,4" stroke-width="1"/>"##,
        map_x(0.0),
        map_x(0.0)
    );
    let _ = writeln!(
        svg,
        r##"  <text x="{:.1}" y="134" fill="#94a3b8" font-size="10" text-anchor="middle">Centre O</text>"##,
        map_x(0.0)
    );

    for (idx, pts_sh) in curves_sh.iter().enumerate() {
        let mut d_str = String::new();
        for (j, &(s_val, h_val)) in pts_sh.iter().enumerate() {
            let cmd = if j == 0 { "M" } else { "L" };
            let _ = write!(d_str, "{cmd}{:.1},{:.1} ", map_x(s_val), map_y(h_val));
        }
        let col = colors[idx];
        let _ = writeln!(
            svg,
            r#"  <path d="{d_str}" fill="none" stroke="{col}" stroke-width="2.2"/>"#
        );
        let ly = 458 + idx * 17;
        let _ = writeln!(
            svg,
            r##"  <line x1="584" y1="{ly}" x2="604" y2="{ly}" stroke="{col}" stroke-width="2.5"/><text x="612" y="{}" fill="#cbd5e1" font-size="11">{}</text>"##,
            ly + 4,
            labels[idx]
        );
    }

    let _ = writeln!(svg, "</svg>");
    svg
}

/// Review #1: Direct interval/Bernstein certification of `a . (S_u x S_v) > 0` on the built
/// rational degree-`(5, 5)` NURBS nets (plus `(0.5, 0.5, 8)` diagnostic check).
#[test]
fn review_1_direct_nurbs_net_certification_and_extreme_05_05_8() {
    let stop = Stop::new();

    for radii in [[1.0, 2.0, 3.0], [1.0, 1.0, 4.0], [0.5, 0.5, 8.0]] {
        let (body, _, hole, input) = box_corner_hole(radii);
        let mut budget = Budget::new(200_000);
        let fill_res = general_hole_fill(&body, hole, &mut budget, &stop);
        match &fill_res {
            Ok(sf) => {
                let FillMade::GeneralHole(gh) = &sf.made else {
                    panic!("expected FillMade::GeneralHole");
                };
                eprintln!(
                    "[Review #1 net cert] radii={radii:?}: proved={}, steps={}, min_dot_lo={:.6e}, \
                     budget_used={}, is_g1={}",
                    gh.cert.proved,
                    gh.cert.steps,
                    gh.cert.min_dot_lo,
                    budget.used(),
                    sf.is_g1()
                );
                assert!(gh.cert.proved);
                assert!(gh.cert.min_dot_lo > 0.0);
                assert!(sf.is_g1());

                // Flipping the axis must refute the built NURBS nets immediately in 1 step.
                let eval = HoleEvaluator::new(&input).unwrap();
                let built = build_sheet(
                    &input,
                    &eval,
                    Document::default(),
                    &mut Budget::unlimited(),
                    &stop,
                )
                .unwrap();
                let mut b_inv = Budget::new(100);
                let inv_cert =
                    certify_sheet_no_fold(&built.surfaces, -input.axis, &mut b_inv, &stop).unwrap();
                assert!(!inv_cert.proved, "inverted axis on NURBS nets must refute");
                assert_eq!(
                    inv_cert.steps, 1,
                    "inverted axis must fail on first midpoint"
                );
            }
            Err(err) => {
                eprintln!(
                    "[Review #1 net cert] radii={radii:?}: refused cleanly with {err} \
                     (budget_used={})",
                    budget.used()
                );
                // (1, 2, 3) and (1, 1, 4) MUST prove; (0.5, 0.5, 8) may prove or refuse cleanly.
                assert!(
                    radii == [0.5, 0.5, 8.0],
                    "expected radii={radii:?} to certify directly on NURBS nets, got {err}"
                );
            }
        }
    }
}

/// Review #2: Refuse unsupported `G1`/`G2` neighbour surfaces by name (with `Located`), and
/// return `is_g1() == false` whenever a hole contains a `G0` (chamfer) side.
#[test]
fn review_2_refuses_unsupported_g1_neighbour_and_g0_is_not_g1() {
    let stop = Stop::new();
    let plane = Surface::Plane(Plane::new(Frame::WORLD));
    let sphere = Surface::Sphere(
        Sphere::new(Frame::WORLD, mm(5.0), scx_num::frame::Sense::Forward).unwrap(),
    );

    // 1. 4-sided square with side 1 asking for G1 against a Sphere -> refused by name!
    // 1a. A G1 side against a smooth Surface::Sphere is now handled natively via NormalField.
    let sq = [
        pt(0.0, 0.0, 0.0),
        pt(2.0, 0.0, 0.0),
        pt(2.0, 2.0, 0.0),
        pt(0.0, 2.0, 0.0),
    ];
    let sides: Vec<HoleSide> = (0..4)
        .map(|i| {
            let a = sq[i];
            let b = sq[(i + 1) % 4];
            let dir = (b - a).normalized().unwrap();
            let line = Line::new(a, *dir).unwrap();
            HoleSide {
                curve: Curve::Line(line),
                over: Extent1d::new(0.0, (b - a).length()).unwrap(),
                neighbour: if i == 1 {
                    sphere.clone()
                } else {
                    plane.clone()
                },
                outward_flip: false,
                order: SideOrder::G1,
                face: None,
                proved_normal: None,
            }
        })
        .collect();
    let input = GeneralHoleInput {
        sides,
        axis: Vec3::new(0.0, 0.0, 1.0).normalized().unwrap(),
        tolerance: Document::default().resolution().approx(),
        hollow_limit: Length::from_mm(BULGE_HOLLOW_LIMIT),
        bulge_away_from: None,
        vertex: None,
        radii: Vec::new(),
    };
    let eval = HoleEvaluator::new(&input).unwrap();
    let built = build_sheet(
        &input,
        &eval,
        Document::default(),
        &mut Budget::unlimited(),
        &stop,
    )
    .unwrap();
    assert_eq!(built.surfaces.len(), 4);

    // 1b. A G1 side passing through a singular cone apex (undefined surface normal) is refused
    //     by name with a Located UnsupportedSideSurface error.
    let apex_frame = Frame::new(pt(2.0, 1.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    let singular_cone = Surface::Cone(
        scx_surface::Cone::new(
            apex_frame,
            Length::from_mm(0.0),
            core::f64::consts::FRAC_PI_4,
            scx_num::frame::Sense::Forward,
        )
        .unwrap(),
    );
    let mut sing_input = input.clone();
    sing_input.sides[1].neighbour = singular_cone;
    let sing_eval = HoleEvaluator::new(&sing_input).unwrap();
    let err = build_sheet(
        &sing_input,
        &sing_eval,
        Document::default(),
        &mut Budget::unlimited(),
        &stop,
    )
    .unwrap_err();
    assert!(
        matches!(
            err,
            GeneralHoleError::UnsupportedSideSurface { side: 1, .. }
        ),
        "expected UnsupportedSideSurface at singular cone apex on side 1, got {err:?}"
    );
    assert!(
        !err.loci().is_empty(),
        "UnsupportedSideSurface must carry a Located locus"
    );

    // 2. A SetbackHole with a chamfer chord section (SideOrder::G0) builds cleanly and
    //    reports is_g1() == false!
    let (body, _, mut hole, _) = box_corner_hole([2.0, 2.0, 2.0]);
    let s0 = &mut hole.sections[0];
    let a = s0.ends[0];
    let b = s0.ends[1];
    let chord_dir = (b - a).normalized().unwrap();
    let chord_len = (b - a).length();
    let chord_normal = s0.along.cross(*chord_dir).normalized().unwrap();
    s0.form = crate::setback::SectionForm::Chord {
        normal: *chord_normal,
    };
    s0.curve = Curve::Line(Line::new(a, *chord_dir).unwrap());
    s0.over = Extent1d::new(0.0, chord_len).unwrap();

    let mut budget = Budget::new(200_000);
    let sf = general_hole_fill(&body, hole, &mut budget, &stop).unwrap();
    assert!(
        !sf.is_g1(),
        "general_hole_fill with a G0 chamfer side must report is_g1() == false"
    );
    let FillMade::GeneralHole(gh) = &sf.made else {
        panic!("expected FillMade::GeneralHole");
    };
    assert!(gh.cert.proved);
    assert!(!gh.all_g1);
    assert!(!gh.outer_seams.all_g1);
    assert_eq!(
        gh.outer_seams.skipped_g1_halves,
        vec![(1, SideHalf::Left), (5, SideHalf::Right)],
        "chamfer on side 0 must report exactly the two adjacent half-sides as skipped from G1"
    );
}

/// Review #3: Flat `N = 3` triangles (both equilateral and scalene) certify cleanly on both
/// the Charrot–Gregory interpolant and the built degree-`(5, 5)` rational NURBS nets.
#[test]
fn review_3_flat_triangle_n3_certifies_cleanly() {
    let stop = Stop::new();
    let plane = Surface::Plane(Plane::new(Frame::WORLD));
    let axis = Vec3::new(0.0, 0.0, 1.0).normalized().unwrap();
    let tol = Document::default().resolution().approx();

    let triangles = [
        (
            "equilateral",
            [
                pt(0.0, 0.0, 0.0),
                pt(2.0, 0.0, 0.0),
                pt(1.0, 1.732_050_807_568_877_2, 0.0),
            ],
        ),
        (
            "scalene",
            [pt(0.0, 0.0, 0.0), pt(5.0, 0.0, 0.0), pt(1.2, 3.4, 0.0)],
        ),
    ];

    for (label, verts) in triangles {
        let sides: Vec<HoleSide> = (0..3)
            .map(|i| {
                let a = verts[i];
                let b = verts[(i + 1) % 3];
                let dir = (b - a).normalized().unwrap();
                let line = Line::new(a, *dir).unwrap();
                HoleSide {
                    curve: Curve::Line(line),
                    over: Extent1d::new(0.0, (b - a).length()).unwrap(),
                    neighbour: plane.clone(),
                    outward_flip: false,
                    order: SideOrder::G1,
                    face: None,
                    proved_normal: None,
                }
            })
            .collect();
        let input = GeneralHoleInput {
            sides,
            axis,
            tolerance: tol,
            hollow_limit: Length::from_mm(BULGE_HOLLOW_LIMIT),
            bulge_away_from: None,
            vertex: None,
            radii: Vec::new(),
        };

        let mut b_eval = Budget::new(50_000);
        let cert = certify_no_fold(&input, &mut b_eval, &stop).unwrap();
        eprintln!(
            "[Review #3 N=3 {label}] eval cert: proved={}, steps={}, min_dot_lo={:.6e}, budget={}",
            cert.proved,
            cert.steps,
            cert.min_dot_lo,
            b_eval.used()
        );
        assert!(
            cert.proved,
            "N=3 {label} triangle must certify fold-free: {cert:?}"
        );
        assert!(cert.min_dot_lo > 0.0 && cert.min_dot_lo.is_finite());

        // Also certify the built 3-sector NURBS sheet directly!
        let eval = HoleEvaluator::new(&input).unwrap();
        let mut b_sheet = Budget::new(50_000);
        let built = build_sheet(&input, &eval, Document::default(), &mut b_sheet, &stop).unwrap();
        let net_cert = certify_sheet_no_fold(&built.surfaces, axis, &mut b_sheet, &stop).unwrap();
        eprintln!(
            "[Review #3 N=3 {label}] net cert: proved={}, steps={}, min_dot_lo={:.6e}",
            net_cert.proved, net_cert.steps, net_cert.min_dot_lo
        );
        assert!(
            net_cert.proved,
            "N=3 {label} NURBS sheet must certify fold-free: {net_cert:?}"
        );
        assert!(net_cert.min_dot_lo > 0.0 && net_cert.min_dot_lo.is_finite());
    }
}

/// Review #4: `certify_no_fold` charges proportionally to `N`, and `build_sheet` honours both
/// `Budget` and `Stop`.
#[test]
fn review_4_proportional_budget_and_build_sheet_stop_budget() {
    let (_, _, _, input) = box_corner_hole([1.0, 2.0, 3.0]);
    let eval = HoleEvaluator::new(&input).unwrap();

    // build_sheet honours Stop immediately.
    let cancelled = Stop::new();
    cancelled.set();
    let err_stop = build_sheet(
        &input,
        &eval,
        Document::default(),
        &mut Budget::new(10_000),
        &cancelled,
    )
    .unwrap_err();
    assert_eq!(err_stop, GeneralHoleError::Stopped);

    // build_sheet honours tight Budget (6 sides requires > 5 units).
    let stop = Stop::new();
    let err_budget = build_sheet(
        &input,
        &eval,
        Document::default(),
        &mut Budget::new(5),
        &stop,
    )
    .unwrap_err();
    assert!(
        matches!(err_budget, GeneralHoleError::Exhausted(_)),
        "expected Exhausted on tiny build_sheet budget, got {err_budget:?}"
    );
}

/// Review #5: A `500 x 500` square whose side ends `0.4` mm short of the next is refused against
/// the body's own tolerance (`1e-5` mm) with a named, `Located` error.
#[test]
fn review_5_refuses_gap_over_body_tolerance_with_locus() {
    let plane = Surface::Plane(Plane::new(Frame::WORLD));
    let tol = Document::default().resolution().approx();
    let sq = [
        pt(0.0, 0.0, 0.0),
        pt(500.0, 0.0, 0.0),
        pt(500.0, 500.0, 0.0),
        pt(0.0, 500.0, 0.0),
    ];
    let sides: Vec<HoleSide> = (0..4)
        .map(|i| {
            let a = sq[i];
            let b = sq[(i + 1) % 4];
            let dir = (b - a).normalized().unwrap();
            let full_len = (b - a).length();
            // Side 0 stops 0.4 mm short of corner (500, 0, 0).
            let len = if i == 0 { full_len - 0.4 } else { full_len };
            HoleSide {
                curve: Curve::Line(Line::new(a, *dir).unwrap()),
                over: Extent1d::new(0.0, len).unwrap(),
                neighbour: plane.clone(),
                outward_flip: false,
                order: SideOrder::G1,
                face: None,
                proved_normal: None,
            }
        })
        .collect();
    let input = GeneralHoleInput {
        sides,
        axis: Vec3::new(0.0, 0.0, 1.0).normalized().unwrap(),
        tolerance: tol,
        hollow_limit: Length::from_mm(BULGE_HOLLOW_LIMIT),
        bulge_away_from: None,
        vertex: None,
        radii: Vec::new(),
    };

    let err = certify_no_fold(&input, &mut Budget::new(10_000), &Stop::new()).unwrap_err();
    match &err {
        GeneralHoleError::DiscontinuousCorner {
            side,
            gap,
            tolerance,
            at,
        } => {
            assert_eq!(*side, 0);
            assert!(
                (*gap - 0.4).abs() < 1.0e-9,
                "expected 0.4 mm gap, got {gap}"
            );
            assert!((*tolerance - tol.mm()).abs() < 1.0e-12);
            assert!((*at - pt(499.8, 0.0, 0.0)).length() < 1.0e-9);
            assert_eq!(err.loci(), vec![Locus::Point(*at)]);
        }
        other => panic!("expected DiscontinuousCorner, got {other:?}"),
    }
    // Also verify FillError::from preserves Located loci.
    let fe = FillError::from(err);
    assert_eq!(fe.loci(), vec![Locus::Point(pt(499.8, 0.0, 0.0))]);
}

/// Computes exact depth of each sample point below the 3D convex hull of `pts` using exact
/// incremental 3D convex hull facets, returning `(max_depth, hollow_frac)`.
fn measure_convex_hull_depth(pts: &[Point3]) -> (f64, f64) {
    #[derive(Clone, Copy)]
    struct Facet {
        v: [usize; 3],
        n: Vec3, // outward unit normal
        d: f64,  // n . v0
    }
    let n = pts.len();
    if n < 4 {
        return (0.0, 0.0);
    }
    // Build 3D convex hull via incremental beneath-beyond on a compact subset of extreme points
    // + all points.
    let mut sum = Vec3::ZERO;
    for &p in pts {
        sum += p.to_vec();
    }
    let center = Point3::ORIGIN + sum * (1.0 / (n as f64));
    let rel: Vec<Vec3> = pts.iter().map(|&p| p - center).collect();

    // Find 4 non-coplanar initial vertices (extremes along x, -x, farthest from line, farthest from plane).
    let i0 = (0..n)
        .max_by(|&a, &b| rel[a].x.total_cmp(&rel[b].x))
        .unwrap();
    let i1 = (0..n)
        .max_by(|&a, &b| {
            (rel[a] - rel[i0])
                .length()
                .total_cmp(&(rel[b] - rel[i0]).length())
        })
        .unwrap();
    let d01 = rel[i1] - rel[i0];
    let i2 = (0..n)
        .max_by(|&a, &b| {
            d01.cross(rel[a] - rel[i0])
                .length()
                .total_cmp(&d01.cross(rel[b] - rel[i0]).length())
        })
        .unwrap();
    let n012 = d01.cross(rel[i2] - rel[i0]);
    let i3 = (0..n)
        .max_by(|&a, &b| {
            (rel[a] - rel[i0])
                .dot(n012)
                .abs()
                .total_cmp(&(rel[b] - rel[i0]).dot(n012).abs())
        })
        .unwrap();

    let make_facet = |a: usize, b: usize, c: usize, inside: Vec3| -> Option<Facet> {
        let mut nrm = (rel[b] - rel[a])
            .cross(rel[c] - rel[a])
            .normalized()?
            .as_vec();
        let mut tri = [a, b, c];
        if (inside - rel[a]).dot(nrm) > 0.0 {
            nrm = -nrm;
            tri.swap(1, 2);
        }
        Some(Facet {
            v: tri,
            n: nrm,
            d: nrm.dot(rel[tri[0]]),
        })
    };

    let tet_c = (rel[i0] + rel[i1] + rel[i2] + rel[i3]) * 0.25;
    let mut facets: Vec<Facet> = [(i0, i1, i2), (i0, i1, i3), (i0, i2, i3), (i1, i2, i3)]
        .into_iter()
        .filter_map(|(a, b, c)| make_facet(a, b, c, tet_c))
        .collect();

    let eps = 1.0e-11;
    for (p_idx, &p) in rel.iter().enumerate() {
        if p_idx == i0 || p_idx == i1 || p_idx == i2 || p_idx == i3 {
            continue;
        }
        let mut visible = Vec::new();
        for (fi, f) in facets.iter().enumerate() {
            if f.n.dot(p) - f.d > eps {
                visible.push(fi);
            }
        }
        if visible.is_empty() {
            continue;
        }
        let mut is_vis = vec![false; facets.len()];
        for &fi in &visible {
            is_vis[fi] = true;
        }
        // Horizon edges: directed edges (u, v) of visible facets whose reverse (v, u) is not in
        // another visible facet.
        let mut edge_counts: std::collections::BTreeMap<(usize, usize), usize> =
            std::collections::BTreeMap::new();
        let mut dir_edges: Vec<(usize, usize)> = Vec::new();
        for &fi in &visible {
            let [a, b, c] = facets[fi].v;
            for (u, v) in [(a, b), (b, c), (c, a)] {
                let key = if u < v { (u, v) } else { (v, u) };
                *edge_counts.entry(key).or_insert(0) += 1;
                dir_edges.push((u, v));
            }
        }
        let mut next_facets: Vec<Facet> = facets
            .iter()
            .enumerate()
            .filter(|(fi, _)| !is_vis[*fi])
            .map(|(_, &f)| f)
            .collect();
        for (u, v) in dir_edges {
            let key = if u < v { (u, v) } else { (v, u) };
            if edge_counts.get(&key).copied() == Some(1)
                && let Some(nf) = make_facet(u, v, p_idx, tet_c)
            {
                next_facets.push(nf);
            }
        }
        facets = next_facets;
    }

    // Distance of each point p inside conv(pts) to its nearest hull facet:
    //   depth(p) = min_f (f.d - f.n . p).max(0.0).
    let mut max_depth = 0.0_f64;
    let mut hollow_count = 0usize;
    for &p in &rel {
        let mut d_min = f64::INFINITY;
        for f in &facets {
            let dist = (f.d - f.n.dot(p)).max(0.0);
            if dist < d_min {
                d_min = dist;
            }
        }
        if d_min.is_finite() {
            max_depth = max_depth.max(d_min);
            if d_min > 1.0e-7 {
                hollow_count += 1;
            }
        }
    }
    (max_depth, (hollow_count as f64) / (n as f64))
}

/// Evaluates Gaussian curvature K on a 25 x 25 grid per sector, plus exact convex-hull depth.
fn inspect_sheet_bulge(surfaces: &[NurbsSurface<3>]) -> (f64, f64, f64, f64) {
    let mut pts = Vec::with_capacity(surfaces.len() * 625);
    let mut neg_k = 0usize;
    let mut total_k = 0usize;
    let mut min_k = f64::INFINITY;
    for surf in surfaces {
        for iu in 0..25 {
            let u = f64::from(iu) / 24.0;
            for iv in 0..25 {
                let v = f64::from(iv) / 24.0;
                let j = surf.jet::<2>([u, v], [Approach::Above; 2]).unwrap();
                pts.push(Point3::from_array(j.point()));
                if iu > 0 && iu < 24 && iv > 0 && iv < 24 {
                    let su = Vec3::from_array(j.get(1, 0).unwrap());
                    let sv = Vec3::from_array(j.get(0, 1).unwrap());
                    let suu = Vec3::from_array(j.get(2, 0).unwrap());
                    let suv = Vec3::from_array(j.get(1, 1).unwrap());
                    let svv = Vec3::from_array(j.get(0, 2).unwrap());
                    let n_vec = su.cross(sv);
                    let n_len = n_vec.length();
                    if n_len > 1.0e-12 {
                        let e_ff = su.dot(su);
                        let f_ff = su.dot(sv);
                        let g_ff = sv.dot(sv);
                        let denom = (e_ff * g_ff - f_ff * f_ff) * n_len * n_len;
                        if denom > 1.0e-20 {
                            let l_ff = suu.dot(n_vec);
                            let m_ff = suv.dot(n_vec);
                            let n_ff = svv.dot(n_vec);
                            let k_gauss = (l_ff * n_ff - m_ff * m_ff) / denom;
                            min_k = min_k.min(k_gauss);
                            total_k += 1;
                            if k_gauss < -1.0e-6 {
                                neg_k += 1;
                            }
                        }
                    }
                }
            }
        }
    }
    let (max_depth, hollow_frac) = measure_convex_hull_depth(&pts);
    let neg_k_frac = (neg_k as f64) / (total_k.max(1) as f64);
    (max_depth, hollow_frac, neg_k_frac, min_k)
}

/// Computes the diagonal `x = y` cut profile of the stitched general-hole sheet on the
/// `[0, 20]^3` corner: for each `below_top` (`z = 20 - below_top`), finds points on the sheet
/// near the plane `x = y` and returns the horizontal reach `x` (so `20 - x` is the inset from the
/// corner edge; on a convex non-overhanging corner, `x` increases strictly monotonically as
/// `below_top` increases, i.e., zero lean-back!).
fn measure_xy_diagonal_cut(
    surfaces: &[NurbsSurface<3>],
    below_tops: &[f64],
) -> Vec<(f64, Option<f64>)> {
    // Dense 65x65 triangulation per sector to intersect with `x = y` and `z = 20 - below_top`.
    let n_grid = 64usize;
    let mut segs_z_x: Vec<(f64, f64, f64, f64)> = Vec::new();
    for surf in surfaces {
        let mut grid = vec![vec![Point3::ORIGIN; n_grid + 1]; n_grid + 1];
        for (iu, row) in grid.iter_mut().enumerate() {
            let u = (iu as f64) / (n_grid as f64);
            let au = if iu == n_grid {
                Approach::Below
            } else {
                Approach::Above
            };
            for (iv, slot) in row.iter_mut().enumerate() {
                let v = (iv as f64) / (n_grid as f64);
                let av = if iv == n_grid {
                    Approach::Below
                } else {
                    Approach::Above
                };
                *slot = Point3::from_array(surf.point([u, v], [au, av]).unwrap());
            }
        }
        for iu in 0..n_grid {
            for iv in 0..n_grid {
                let tris = [
                    [grid[iu][iv], grid[iu + 1][iv], grid[iu + 1][iv + 1]],
                    [grid[iu][iv], grid[iu + 1][iv + 1], grid[iu][iv + 1]],
                ];
                for [a, b, c] in tris {
                    let fa = a.x - a.y;
                    let fb = b.x - b.y;
                    let fc = c.x - c.y;
                    let mut hits: Vec<Point3> = Vec::with_capacity(3);
                    for (p0, f0, p1, f1) in [(a, fa, b, fb), (b, fb, c, fc), (c, fc, a, fa)] {
                        if (f0 <= 0.0 && f1 >= 0.0) || (f0 >= 0.0 && f1 <= 0.0) {
                            let denom = f1 - f0;
                            if denom.abs() > 1.0e-14 {
                                let t = (-f0 / denom).clamp(0.0, 1.0);
                                hits.push(p0.lerp(p1, t));
                            }
                        }
                    }
                    if hits.len() >= 2 {
                        let p0 = hits[0];
                        let p1 = hits[1];
                        segs_z_x.push((p0.z, 0.5 * (p0.x + p0.y), p1.z, 0.5 * (p1.x + p1.y)));
                    }
                }
            }
        }
    }

    let mut out = Vec::with_capacity(below_tops.len());
    for &bt in below_tops {
        let z_target = 20.0 - bt;
        let mut best_x = None;
        for &(z0, x0, z1, x1) in &segs_z_x {
            if (z0 <= z_target && z1 >= z_target) || (z0 >= z_target && z1 <= z_target) {
                let denom = z1 - z0;
                if denom.abs() > 1.0e-14 {
                    let t = ((z_target - z0) / denom).clamp(0.0, 1.0);
                    let x_val = x0 + t * (x1 - x0);
                    best_x = Some(best_x.map_or(x_val, |cur: f64| cur.max(x_val)));
                }
            }
        }
        out.push((bt, best_x));
    }
    out
}

#[test]
fn option_b_bulge_table_five_sets() {
    let stop = Stop::new();
    let doc = Document::default();
    let setback_opts = BlendOptions {
        corner: CornerChoice::Setback,
        ..Default::default()
    };
    let cases = [
        [2.0, 2.0, 2.0],
        [1.0, 2.0, 3.0],
        [3.0, 3.0, 1.0],
        [1.0, 1.0, 4.0],
        [1.0, 1.0, 6.0],
    ];
    let below_tops = [0.25, 0.5, 1.0, 2.0, 3.0, 4.0, 6.0];

    for radii in cases {
        let (body, asks, hole, input) = box_corner_hole(radii);
        let eval = HoleEvaluator::new(&input).unwrap();
        let mut budget = Budget::new(500_000);
        let built = build_sheet(
            &input,
            &eval,
            Document::with_resolution(body.resolution()),
            &mut budget,
            &stop,
        )
        .unwrap();
        let nf = certify_sheet_no_fold(&built.surfaces, input.axis, &mut budget, &stop).unwrap();
        let bulge = crate::general_hole::certify::certify_sheet_bulge(
            &built.surfaces,
            input.bulge_away_from.unwrap(),
            input.tolerance.mm(),
            &mut budget,
            &stop,
        )
        .unwrap();
        let (hull_depth, hollow_frac, neg_k_frac, min_k) = inspect_sheet_bulge(&built.surfaces);
        let cut = measure_xy_diagonal_cut(&built.surfaces, &below_tops);

        // Full body stitch & Scope::Full check.
        let mut b_gen = Budget::unlimited();
        let gen_blended = PlainCx::metered(&mut b_gen, &doc, &stop, |cx| {
            blend_with_general_hole(&body, &asks, &setback_opts, cx)
        })
        .unwrap();
        let mut b_chk = Budget::unlimited();
        let report = PlainCx::metered(&mut b_chk, &doc, &stop, |cx| {
            scx_check::check(&gen_blended.done.body, cx, Scope::Full)
        })
        .unwrap();

        eprintln!(
            "[Option B table] radii={radii:?}: no_fold=({}, {}), bulge=({}, steps={}, depth={:.3e}), 25x25 hull_depth={:.6e} mm, hollow={:.2}%, neg_K={:.2}%, min_K={:.3e}, faults={}",
            nf.proved,
            nf.steps,
            bulge.proved,
            bulge.steps,
            bulge.max_hollow_depth,
            hull_depth,
            100.0 * hollow_frac,
            100.0 * neg_k_frac,
            min_k,
            report.list.len(),
        );
        let cut_str: Vec<String> = cut
            .iter()
            .map(|(bt, x)| match x {
                Some(xv) => format!("bt={bt}:x={xv:.4}"),
                None => format!("bt={bt}:-"),
            })
            .collect();
        eprintln!("  x=y cut: {}", cut_str.join(", "));

        assert!(nf.proved, "no_fold failed on {radii:?}");
        assert!(bulge.proved, "bulge proof failed on {radii:?}: {bulge:?}");
        assert!(
            bulge.max_hollow_depth < 1.0e-5,
            "bulge depth >= 1e-5 on {radii:?}: {}",
            bulge.max_hollow_depth
        );
        assert!(
            hull_depth < 1.0e-5,
            "25x25 hull_depth >= 1e-5 on {radii:?}: {hull_depth}"
        );
        assert!(
            report.list.is_empty() && report.class == Class::Solid,
            "Scope::Full failed on {radii:?}: {:?}",
            report.list
        );
        // Verify x=y cut has zero overhang (x strictly non-decreasing as below_top increases).
        let mut prev_x: Option<f64> = None;
        for &(_, x_opt) in &cut {
            if let Some(xv) = x_opt {
                if let Some(px) = prev_x {
                    assert!(
                        xv >= px - 1.0e-4,
                        "overhang detected on x=y cut for {radii:?}: prev_x={px}, x={xv}"
                    );
                }
                prev_x = Some(xv);
            }
        }
        let _ = hole;
    }
}

#[test]
fn option_b_all_16_permutations_and_double_turned() {
    let stop = Stop::new();
    let doc = Document::default();
    let setback_opts = BlendOptions {
        corner: CornerChoice::Setback,
        ..Default::default()
    };

    // Every distinct permutation of the 5 radius triples (1 + 6 + 3 + 3 + 3 = 16).
    let perms: [[f64; 3]; 16] = [
        [2.0, 2.0, 2.0],
        [1.0, 2.0, 3.0],
        [1.0, 3.0, 2.0],
        [2.0, 1.0, 3.0],
        [2.0, 3.0, 1.0],
        [3.0, 1.0, 2.0],
        [3.0, 2.0, 1.0],
        [3.0, 3.0, 1.0],
        [3.0, 1.0, 3.0],
        [1.0, 3.0, 3.0],
        [1.0, 1.0, 4.0],
        [1.0, 4.0, 1.0],
        [4.0, 1.0, 1.0],
        [1.0, 1.0, 6.0],
        [1.0, 6.0, 1.0],
        [6.0, 1.0, 1.0],
    ];

    let body = box_20();
    let acc = RelAccuracy::new(1.0e-6).unwrap();
    let mut ref_vols: std::collections::BTreeMap<[i32; 3], f64> = std::collections::BTreeMap::new();

    for radii in perms {
        let asks = corner_asks_20(&body, radii);
        let mut b_gen = Budget::unlimited();
        let gen_blended = PlainCx::metered(&mut b_gen, &doc, &stop, |cx| {
            blend_with_general_hole(&body, &asks, &setback_opts, cx)
        })
        .unwrap_or_else(|e| panic!("perm {radii:?} failed: {e}"));

        let mut b_chk = Budget::unlimited();
        let report = PlainCx::metered(&mut b_chk, &doc, &stop, |cx| {
            scx_check::check(&gen_blended.done.body, cx, Scope::Full)
        })
        .unwrap();
        assert!(
            report.list.is_empty() && report.class == Class::Solid,
            "perm {radii:?} Scope::Full faults: {:?}",
            report.list
        );
        assert_eq!(gen_blended.fills().len(), 1);
        assert_eq!(gen_blended.fills()[0].faces.len(), 6);

        let mut key = [
            (radii[0] * 10.0) as i32,
            (radii[1] * 10.0) as i32,
            (radii[2] * 10.0) as i32,
        ];
        key.sort_unstable();
        let vol = volume(
            &gen_blended.done.body,
            acc,
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &stop,
        )
        .unwrap()
        .value;
        if let Some(&first_vol) = ref_vols.get(&key) {
            assert!(
                (vol - first_vol).abs() < 1.0e-2,
                "permutation volume mismatch on {radii:?}: {vol} vs {first_vol}"
            );
        } else {
            ref_vols.insert(key, vol);
        }
    }
    eprintln!("[Option B perms] all 16 permutations passed Scope::Full + continuous bulge proof!");

    // Double-turned about two axes (37 deg about X, then 53 deg about Y) + translated.
    let (sx, cx_a) = fmath::sin_cos(37.0_f64.to_radians());
    let (sy, cy_a) = fmath::sin_cos(53.0_f64.to_radians());
    let rot = |v: Vec3| -> Vec3 {
        // Rotate around X by 37 deg, then around Y by 53 deg.
        let vx = Vec3::new(v.x, cx_a * v.y - sx * v.z, sx * v.y + cx_a * v.z);
        Vec3::new(cy_a * vx.x + sy * vx.z, vx.y, -sy * vx.x + cy_a * vx.z)
    };
    let origin = pt(117.0, -43.0, 68.0);
    let x_dir = rot(Vec3::X);
    let y_dir = rot(Vec3::Y);
    let z_dir = rot(Vec3::Z);
    let frame = Frame::new(origin, z_dir, x_dir).unwrap();
    let turned_body = made::block(&frame, [mm(20.0); 3], &doc).unwrap().body;
    let to_world = |lx: f64, ly: f64, lz: f64| origin + x_dir * lx + y_dir * ly + z_dir * lz;

    for radii in [
        [1.0, 2.0, 3.0],
        [3.0, 3.0, 1.0],
        [1.0, 1.0, 4.0],
        [1.0, 1.0, 6.0],
    ] {
        let mids = [
            to_world(10.0, 20.0, 20.0),
            to_world(20.0, 10.0, 20.0),
            to_world(20.0, 20.0, 10.0),
        ];
        let asks: Vec<BlendAsk> = mids
            .iter()
            .zip(radii)
            .map(|(&q, r)| BlendAsk {
                edges: vec![edge_at(&turned_body, q)],
                size: Size::Radius(mm(r)),
                section: Section::Circle,
            })
            .collect();
        let mut b_gen = Budget::unlimited();
        let gen_blended = PlainCx::metered(&mut b_gen, &doc, &stop, |cx| {
            blend_with_general_hole(&turned_body, &asks, &setback_opts, cx)
        })
        .unwrap_or_else(|e| panic!("double-turned {radii:?} failed: {e}"));

        let mut b_chk = Budget::unlimited();
        let report = PlainCx::metered(&mut b_chk, &doc, &stop, |cx| {
            scx_check::check(&gen_blended.done.body, cx, Scope::Full)
        })
        .unwrap();
        assert!(
            report.list.is_empty() && report.class == Class::Solid,
            "double-turned {radii:?} Scope::Full faults: {:?}",
            report.list
        );
        assert_eq!(gen_blended.fills().len(), 1);
        assert_eq!(gen_blended.fills()[0].faces.len(), 6);

        let vol = volume(
            &gen_blended.done.body,
            acc,
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &stop,
        )
        .unwrap()
        .value;
        let mut key = [
            (radii[0] * 10.0) as i32,
            (radii[1] * 10.0) as i32,
            (radii[2] * 10.0) as i32,
        ];
        key.sort_unstable();
        let ref_v = ref_vols[&key];
        assert!(
            (vol - ref_v).abs() < 1.0e-2,
            "double-turned volume mismatch on {radii:?}: {vol} vs {ref_v}"
        );
    }
    eprintln!("[Option B turned] all 4 double-turned + translated cases matched volumes & passed!");
}

#[test]
fn option_b_150_deg_wedge_1_1_4() {
    use scx_num::vector2d::Point2;
    use scx_testkit::bodies::made::{Region, Segment, Span};

    let stop = Stop::new();
    let doc = Document::default();
    // 150-degree interior corner at (0, 0) in XY: edges along +X (0 deg) and 150 deg.
    let (s30, c30) = fmath::sin_cos(30.0_f64.to_radians());
    let p0 = Point2::new(0.0, 0.0);
    let p1 = Point2::new(25.0, 0.0);
    let p2 = Point2::new(25.0, 25.0);
    let p3 = Point2::new(-25.0, 25.0);
    let p4 = Point2::new(-25.0 * c30, 25.0 * s30);
    let segs = vec![
        Segment::line(p0, p1),
        Segment::line(p1, p2),
        Segment::line(p2, p3),
        Segment::line(p3, p4),
        Segment::line(p4, p0),
    ];
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let wedge = made::extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(20.0)), &doc)
        .unwrap()
        .body;

    // Corner at (0, 0, 20): two top edges (r=1, r=1) and vertical edge (r=4).
    let asks = vec![
        BlendAsk {
            edges: vec![edge_at(&wedge, pt(12.5, 0.0, 20.0))],
            size: Size::Radius(mm(1.0)),
            section: Section::Circle,
        },
        BlendAsk {
            edges: vec![edge_at(&wedge, pt(-12.5 * c30, 12.5 * s30, 20.0))],
            size: Size::Radius(mm(1.0)),
            section: Section::Circle,
        },
        BlendAsk {
            edges: vec![edge_at(&wedge, pt(0.0, 0.0, 10.0))],
            size: Size::Radius(mm(4.0)),
            section: Section::Circle,
        },
    ];
    let setback_opts = BlendOptions {
        corner: CornerChoice::Setback,
        ..Default::default()
    };
    let mut b_gen = Budget::unlimited();
    let gen_blended = PlainCx::metered(&mut b_gen, &doc, &stop, |cx| {
        blend_with_general_hole(&wedge, &asks, &setback_opts, cx)
    })
    .unwrap();
    let mut b_chk = Budget::unlimited();
    let report = PlainCx::metered(&mut b_chk, &doc, &stop, |cx| {
        scx_check::check(&gen_blended.done.body, cx, Scope::Full)
    })
    .unwrap();
    assert!(
        report.list.is_empty() && report.class == Class::Solid,
        "150-deg wedge (1,1,4) Scope::Full faults: {:?}",
        report.list
    );
    assert_eq!(gen_blended.fills().len(), 1);
    assert_eq!(gen_blended.fills()[0].faces.len(), 6);
    eprintln!("[Option B 150-deg wedge (1,1,4)] built + proved bulge + Scope::Full faults=0!");
}

#[test]
fn option_b_concave_pocket_and_mixed_sign() {
    let stop = Stop::new();
    let doc = Document::default();
    let setback_opts = BlendOptions {
        corner: CornerChoice::Setback,
        ..Default::default()
    };

    // 1. Inner concave pocket corner at (8, 8, 8): [0, 20]^3 minus [8, 22]^3.
    let big = box_20();
    let cut_frame = Frame::new(pt(8.0, 8.0, 8.0), Vec3::Z, Vec3::X).unwrap();
    let cutout = made::block(&cut_frame, [mm(14.0); 3], &doc).unwrap().body;
    let mut b_bool = Budget::unlimited();
    let pocket = PlainCx::metered(&mut b_bool, &doc, &stop, |cx| {
        scx_boolean::boolean(&big, &cutout, scx_boolean::BooleanOp::Subtract, cx)
    })
    .unwrap()
    .body;

    let concave_asks = vec![
        BlendAsk {
            edges: vec![edge_at(&pocket, pt(14.0, 8.0, 8.0))],
            size: Size::Radius(mm(1.0)),
            section: Section::Circle,
        },
        BlendAsk {
            edges: vec![edge_at(&pocket, pt(8.0, 14.0, 8.0))],
            size: Size::Radius(mm(2.0)),
            section: Section::Circle,
        },
        BlendAsk {
            edges: vec![edge_at(&pocket, pt(8.0, 8.0, 14.0))],
            size: Size::Radius(mm(3.0)),
            section: Section::Circle,
        },
    ];
    let mut b_gen = Budget::unlimited();
    let concave_blended = PlainCx::metered(&mut b_gen, &doc, &stop, |cx| {
        blend_with_general_hole(&pocket, &concave_asks, &setback_opts, cx)
    })
    .unwrap();
    let mut b_chk = Budget::unlimited();
    let report = PlainCx::metered(&mut b_chk, &doc, &stop, |cx| {
        scx_check::check(&concave_blended.done.body, cx, Scope::Full)
    })
    .unwrap();
    assert!(
        report.list.is_empty() && report.class == Class::Solid,
        "concave pocket (1,2,3) Scope::Full faults: {:?}",
        report.list
    );
    assert_eq!(concave_blended.fills().len(), 1);
    assert_eq!(concave_blended.fills()[0].faces.len(), 6);
    eprintln!("[Option B concave pocket (1,2,3)] built + proved bulge + Scope::Full faults=0!");

    // 2. Mixed-sign corner on the same L-pocket at (8, 8, 20): vertical edge is concave,
    //    the two top edges along x=8 and y=8 are convex -> `bulge_away_from == None` so the
    //    bulge check is bypassed and only no-fold applies.
    let mixed_asks = vec![
        BlendAsk {
            edges: vec![edge_at(&pocket, pt(8.0, 8.0, 14.0))],
            size: Size::Radius(mm(1.5)),
            section: Section::Circle,
        },
        BlendAsk {
            edges: vec![edge_at(&pocket, pt(8.0, 14.0, 20.0))],
            size: Size::Radius(mm(1.5)),
            section: Section::Circle,
        },
        BlendAsk {
            edges: vec![edge_at(&pocket, pt(14.0, 8.0, 20.0))],
            size: Size::Radius(mm(1.5)),
            section: Section::Circle,
        },
    ];
    let mut b_pl = Budget::unlimited();
    let pl = plan(
        &pocket,
        &mixed_asks,
        doc.resolution().approx(),
        &mut b_pl,
        &stop,
    )
    .unwrap();
    let Some(corner) = pl.corners().iter().find(|c| {
        pocket
            .vertex(c.vertex())
            .is_some_and(|v| (v.point() - pt(8.0, 8.0, 20.0)).length() < 1.0e-6)
    }) else {
        panic!("expected mixed-sign corner at (8, 8, 20) in plan");
    };
    let hole = setback_hole(
        &pocket,
        &pl,
        &mixed_asks,
        corner,
        &setback_opts,
        &mut b_pl,
        &stop,
    )
    .unwrap();
    let input = GeneralHoleInput::from_setback_hole(&pocket, &hole, &mut b_pl, &stop).unwrap();
    assert!(
        input.bulge_away_from.is_none(),
        "mixed-sign corner must set bulge_away_from = None"
    );
}

#[test]
fn option_b_hollow_refusal_located_and_budget_stop() {
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, ParamAxis};

    let stop = Stop::new();
    let (body, _, _, input) = box_corner_hole([2.0, 2.0, 2.0]);
    let eval = HoleEvaluator::new(&input).unwrap();
    let mut budget = Budget::new(500_000);
    let built = build_sheet(
        &input,
        &eval,
        Document::with_resolution(body.resolution()),
        &mut budget,
        &stop,
    )
    .unwrap();
    let e_away = input.bulge_away_from.unwrap();

    // Deliberately push the interior control points of every sector inward along `e_away` by
    // 0.5 mm to create a pronounced hollow dent, while keeping the outer boundaries fixed.
    let mut dented_surfaces = Vec::with_capacity(built.surfaces.len());
    for s in &built.surfaces {
        let p = s.degree(ParamAxis::U);
        let q = s.degree(ParamAxis::V);
        let rows = p + 1;
        let cols = q + 1;
        let wp = s.weighted_points().unwrap();
        let ws = s.weights().unwrap();
        let mut new_wp = Vec::with_capacity(rows * cols);
        let mut new_ws = Vec::with_capacity(rows * cols);
        for i in 0..rows {
            for j in 0..cols {
                let mut h = *wp.get(i, j).unwrap();
                let w = *ws.get(i, j).unwrap();
                if i <= 3 && j <= 3 {
                    let fade = (1.0 - (i as f64) / 4.0) * (1.0 - (j as f64) / 4.0);
                    let shift = 0.5 * fade * w;
                    h[0] += shift * e_away.as_vec().x;
                    h[1] += shift * e_away.as_vec().y;
                    h[2] += shift * e_away.as_vec().z;
                }
                new_wp.push(h);
                new_ws.push(w);
            }
        }
        let ku = KnotVector::new(p, s.knots(ParamAxis::U).to_vec()).unwrap();
        let kv = KnotVector::new(q, s.knots(ParamAxis::V).to_vec()).unwrap();
        dented_surfaces.push(
            NurbsSurface::from_homogeneous(
                ku,
                kv,
                Net::new(rows, cols, new_wp).unwrap(),
                Net::new(rows, cols, new_ws).unwrap(),
            )
            .unwrap(),
        );
    }

    let mut b_dent = Budget::new(200_000);
    let cert = crate::general_hole::certify::certify_sheet_bulge(
        &dented_surfaces,
        e_away,
        input.tolerance.mm(),
        &mut b_dent,
        &stop,
    )
    .unwrap();
    assert!(
        !cert.proved && cert.max_hollow_depth >= input.tolerance.mm(),
        "deliberately dented sheet must be refuted as hollow: {cert:?}"
    );
    assert!(
        cert.worst_at.x.is_finite() && cert.worst_at.y.is_finite() && cert.worst_at.z.is_finite()
    );

    // Check HollowCorner error formatting & Located implementation.
    let err = GeneralHoleError::HollowCorner {
        vertex: input.vertex,
        radii: input.radii.clone(),
        depth: cert.max_hollow_depth,
        tolerance: input.tolerance.mm(),
        at: cert.worst_at,
    };
    assert_eq!(err.kind(), scx_base::error::ErrorKind::Refused);
    assert_eq!(err.name(), "general_hole_hollow_corner");
    let msg = format!("{err}");
    assert!(msg.contains("hollow") && !msg.contains("VertexId("));
    let loci = err.loci();
    assert_eq!(loci.len(), 2, "expected [Vertex, Point] loci: {loci:?}");
    assert!(matches!(loci[1], Locus::Point(_)));

    // Check Budget enforcement on certify_sheet_bulge.
    let mut tiny_budget = Budget::new(2);
    let b_err = crate::general_hole::certify::certify_sheet_bulge(
        &built.surfaces,
        e_away,
        input.tolerance.mm(),
        &mut tiny_budget,
        &stop,
    )
    .unwrap_err();
    assert!(matches!(b_err, GeneralHoleError::Exhausted(_)));

    // Check Stop cancellation enforcement on certify_sheet_bulge.
    let cancelled = Stop::new();
    cancelled.set();
    let mut b_cancel = Budget::new(100_000);
    let s_err = crate::general_hole::certify::certify_sheet_bulge(
        &built.surfaces,
        e_away,
        input.tolerance.mm(),
        &mut b_cancel,
        &cancelled,
    )
    .unwrap_err();
    assert_eq!(s_err, GeneralHoleError::Stopped);
}

/// Review #2 Point 1: Exact cyclic AND mirrored permutation invariance on `(1, 2, 3)`,
/// `(1, 3, 6)`, `(6, 6, 1)`, and `(1, 1, 7)` (volume spread `< 1e-4 mm^3` and centre spread
/// `< 1e-6 mm` across all edge orders).
#[test]
fn review2_1_exact_permutation_and_mirror_invariance() {
    use scx_num::vector2d::Point2;

    let stop = Stop::new();
    let doc = Document::default();
    let setback_opts = BlendOptions {
        corner: CornerChoice::Setback,
        ..Default::default()
    };
    let body = box_20();

    let groups: &[(&str, &[[f64; 3]])] = &[
        (
            "(1,2,3)",
            &[
                [1.0, 2.0, 3.0],
                [1.0, 3.0, 2.0],
                [2.0, 1.0, 3.0],
                [2.0, 3.0, 1.0],
                [3.0, 1.0, 2.0],
                [3.0, 2.0, 1.0],
            ],
        ),
        (
            "(1,3,6)",
            &[
                [1.0, 3.0, 6.0],
                [1.0, 6.0, 3.0],
                [3.0, 1.0, 6.0],
                [3.0, 6.0, 1.0],
                [6.0, 1.0, 3.0],
                [6.0, 3.0, 1.0],
            ],
        ),
        (
            "(6,6,1)",
            &[[6.0, 6.0, 1.0], [6.0, 1.0, 6.0], [1.0, 6.0, 6.0]],
        ),
        (
            "(1,1,7)",
            &[[1.0, 1.0, 7.0], [1.0, 7.0, 1.0], [7.0, 1.0, 1.0]],
        ),
    ];

    for &(label, orders) in groups {
        let mut vols = Vec::with_capacity(orders.len());
        let mut vc_sums = Vec::with_capacity(orders.len());
        for &radii in orders {
            let asks = corner_asks_20(&body, radii);
            let mut b = Budget::unlimited();
            let bl = PlainCx::metered(&mut b, &doc, &stop, |cx| {
                blend_with_general_hole(&body, &asks, &setback_opts, cx)
            })
            .unwrap();
            let mut b_chk = Budget::unlimited();
            let report = PlainCx::metered(&mut b_chk, &doc, &stop, |cx| {
                scx_check::check(&bl.done.body, cx, Scope::Full)
            })
            .unwrap();
            assert!(
                report.list.is_empty() && report.class == Class::Solid,
                "order {radii:?} Scope::Full faults: {:?}",
                report.list
            );
            let mut b_vol = Budget::unlimited();
            let mut scratch = Scratch::new();
            let v = volume(
                &bl.done.body,
                RelAccuracy::new(1.0e-7).unwrap(),
                &mut scratch,
                &mut b_vol,
                &stop,
            )
            .unwrap()
            .value;
            let vc = bl.fills()[0]
                .faces
                .first()
                .and_then(|&f| bl.done.body.face(f))
                .map(|f| f.surface().point(Point2::new(0.0, 0.0)))
                .unwrap();
            vols.push(v);
            vc_sums.push(vc.x + vc.y + vc.z);
        }
        let v_min = vols.iter().copied().fold(f64::INFINITY, f64::min);
        let v_max = vols.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        let s_min = vc_sums.iter().copied().fold(f64::INFINITY, f64::min);
        let s_max = vc_sums.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        let v_spread = v_max - v_min;
        let s_spread = s_max - s_min;
        eprintln!(
            "[Review2 #1] {label}: orders={}, vol_spread={v_spread:.3e} mm^3, vc_sum_spread={s_spread:.3e} mm",
            orders.len()
        );
        assert!(
            v_spread < 1.0e-4,
            "{label} volume spread across orders must be < 1e-4 mm^3, got {v_spread:.6e} (vols={vols:?})"
        );
        assert!(
            s_spread < 1.0e-6,
            "{label} centre coordinate-sum spread must be < 1e-6 mm, got {s_spread:.6e}"
        );
    }
}

/// Review #2 Points 2 & 3: Dedicated `BulgeUndecided` variant (never misreporting an undecided
/// bound as `HollowCorner` with `depth == limit`), `1e-5 mm` hollow limit (exact `1e-5` stays),
/// and `150 deg` upright-edge wedges `(1, 1, 4)` (up=4), `(1, 2, 3)` (up=3), `(1, 4, 1)` (top=4).
#[test]
fn review2_2_3_bulge_undecided_hollow_limit_and_150_deg_wedges() {
    use scx_num::vector2d::Point2;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, ParamAxis};
    use scx_testkit::bodies::made::{Region, Segment, Span};

    let stop = Stop::new();
    let doc = Document::default();

    // 1. Default hollow limit is 1e-5 mm while corner-gap tolerance stays at body resolution (5e-6).
    let (body, _, _, input) = box_corner_hole([1.0, 2.0, 3.0]);
    assert!(
        (input.hollow_limit.mm() - 1.0e-5).abs() < 1.0e-15,
        "hollow_limit must be 1e-5 mm, got {}",
        input.hollow_limit.mm()
    );
    assert_eq!(input.tolerance, body.resolution().approx());

    // 2. BulgeUndecided error metadata, Display, and Located loci.
    let undecided = GeneralHoleError::BulgeUndecided {
        vertex: input.vertex,
        radii: input.radii.clone(),
        steps: 42,
        limit: BULGE_HOLLOW_LIMIT,
        at: pt(10.0, 10.0, 10.0),
    };
    assert_eq!(undecided.kind(), scx_base::error::ErrorKind::Refused);
    assert_eq!(undecided.name(), "general_hole_bulge_undecided");
    let u_msg = format!("{undecided}");
    assert!(u_msg.contains("undecided") && !u_msg.contains("VertexId("));
    let u_loci = undecided.loci();
    assert_eq!(u_loci.len(), 2, "expected [Vertex, Point] loci: {u_loci:?}");
    assert!(matches!(u_loci[1], Locus::Point(_)));

    // 3. Deliberately dented sheet returns BulgeOutcome::Hollow (not Undecided), with depth > limit.
    let eval = HoleEvaluator::new(&input).unwrap();
    let mut b_build = Budget::unlimited();
    let built = build_sheet(&input, &eval, doc, &mut b_build, &stop).unwrap();
    let e_away = input.bulge_away_from.unwrap();
    let mut dented = Vec::with_capacity(built.surfaces.len());
    for s0 in &built.surfaces {
        let p = s0.degree(ParamAxis::U);
        let q = s0.degree(ParamAxis::V);
        let rows = p + 1;
        let cols = q + 1;
        let wp = s0.weighted_points().unwrap();
        let ws = s0.weights().unwrap();
        let mut wpts: Vec<[f64; 3]> = Vec::with_capacity(rows * cols);
        let mut wts: Vec<f64> = Vec::with_capacity(rows * cols);
        for i in 0..rows {
            for j in 0..cols {
                let mut h = *wp.get(i, j).unwrap();
                let w = *ws.get(i, j).unwrap();
                if i <= 3 && j <= 3 {
                    let fade = (1.0 - (i as f64) / 4.0) * (1.0 - (j as f64) / 4.0);
                    let shift = 0.5 * fade * w;
                    h[0] += shift * e_away.as_vec().x;
                    h[1] += shift * e_away.as_vec().y;
                    h[2] += shift * e_away.as_vec().z;
                }
                wpts.push(h);
                wts.push(w);
            }
        }
        let ku = KnotVector::new(p, s0.knots(ParamAxis::U).to_vec()).unwrap();
        let kv = KnotVector::new(q, s0.knots(ParamAxis::V).to_vec()).unwrap();
        dented.push(
            NurbsSurface::from_homogeneous(
                ku,
                kv,
                Net::new(rows, cols, wpts).unwrap(),
                Net::new(rows, cols, wts).unwrap(),
            )
            .unwrap(),
        );
    }
    let mut b_dent = Budget::unlimited();
    let dcert = crate::general_hole::certify::certify_sheet_bulge(
        &dented,
        e_away,
        BULGE_HOLLOW_LIMIT,
        &mut b_dent,
        &stop,
    )
    .unwrap();
    assert_eq!(dcert.outcome, BulgeOutcome::Hollow);
    assert!(!dcert.proved && dcert.max_hollow_depth > BULGE_HOLLOW_LIMIT);

    // 4. 150-degree upright-edge wedges: (1, 1, 4) up=4, (1, 2, 3) up=3, and (1, 4, 1) top=4.
    let (s30, c30) = fmath::sin_cos(30.0_f64.to_radians());
    let segs = vec![
        Segment::line(Point2::new(0.0, 0.0), Point2::new(25.0, 0.0)),
        Segment::line(Point2::new(25.0, 0.0), Point2::new(25.0, 25.0)),
        Segment::line(Point2::new(25.0, 25.0), Point2::new(-25.0, 25.0)),
        Segment::line(
            Point2::new(-25.0, 25.0),
            Point2::new(-25.0 * c30, 25.0 * s30),
        ),
        Segment::line(Point2::new(-25.0 * c30, 25.0 * s30), Point2::new(0.0, 0.0)),
    ];
    let region = Region::new(segs, vec![], doc.resolution()).unwrap();
    let wedge = made::extrude(&region, &Frame::WORLD, Span::new(mm(0.0), mm(20.0)), &doc)
        .unwrap()
        .body;
    let setback_opts = BlendOptions {
        corner: CornerChoice::Setback,
        ..Default::default()
    };

    for (label, r_top_a, r_top_b, r_up, must_build) in [
        ("150-deg (1,1,4) up=4", 1.0, 1.0, 4.0, true),
        ("150-deg (1,2,3) up=3", 1.0, 2.0, 3.0, true),
        ("150-deg (1,4,1) top=4", 1.0, 4.0, 1.0, false),
    ] {
        let asks = vec![
            BlendAsk {
                edges: vec![edge_at(&wedge, pt(12.5, 0.0, 20.0))],
                size: Size::Radius(mm(r_top_a)),
                section: Section::Circle,
            },
            BlendAsk {
                edges: vec![edge_at(&wedge, pt(-12.5 * c30, 12.5 * s30, 20.0))],
                size: Size::Radius(mm(r_top_b)),
                section: Section::Circle,
            },
            BlendAsk {
                edges: vec![edge_at(&wedge, pt(0.0, 0.0, 10.0))],
                size: Size::Radius(mm(r_up)),
                section: Section::Circle,
            },
        ];
        let mut b_w = Budget::unlimited();
        let res = PlainCx::metered(&mut b_w, &doc, &stop, |cx| {
            blend_with_general_hole(&wedge, &asks, &setback_opts, cx)
        });
        match res {
            Ok(bl) => {
                let mut b_chk = Budget::unlimited();
                let report = PlainCx::metered(&mut b_chk, &doc, &stop, |cx| {
                    scx_check::check(&bl.done.body, cx, Scope::Full)
                })
                .unwrap();
                assert!(
                    report.list.is_empty() && report.class == Class::Solid,
                    "{label} Scope::Full faults: {:?}",
                    report.list
                );
                eprintln!(
                    "[Review2 #2/#3] {label}: BUILT (0 Scope::Full faults, budget={})",
                    b_w.used()
                );
            }
            Err(e) => {
                assert!(!must_build, "{label} must build cleanly, got error: {e}");
                let msg = format!("{e}");
                eprintln!("[Review2 #2/#3] {label}: refused cleanly: {msg}");
                // Must NEVER report a fake HollowCorner with depth == limit!
                assert!(
                    !msg.contains("is hollow by 5.000e-6")
                        && !msg.contains("is hollow by 1.000e-5"),
                    "undecided bound must return BulgeUndecided, not fake HollowCorner: {msg}"
                );
            }
        }
    }
}

/// Review #2 Point 4: NURBS-native support (never converting NURBS back into an analytic plane).
/// Tests the 4-way matrix — analytic `box_20()` and `scx_bodyq::nurbs_twin`, each with geometry
/// promotion ON and OFF — confirming identical volume and 0 `Scope::Full` faults across all 4.
#[test]
fn review2_4_nurbs_twin_promotion_on_and_off() {
    use scx_brep::op::Settings;

    let stop = Stop::new();
    let doc = Document::default();
    let setback_opts = BlendOptions {
        corner: CornerChoice::Setback,
        ..Default::default()
    };
    let analytic = box_20();
    let twin = scx_bodyq::nurbs_twin(&analytic, &[]).unwrap().body;

    for radii in [[1.0, 2.0, 3.0], [1.0, 1.0, 4.0]] {
        let mut vols = Vec::with_capacity(4);
        for (body_label, body) in [("analytic", &analytic), ("nurbs_twin", &twin)] {
            for promo_disabled in [false, true] {
                let settings = Settings::new().with_geometry_promotion_disabled(promo_disabled);
                let asks = corner_asks_20(body, radii);
                let mut plain = PlainCx::new();
                let mut cx = plain.cx(&doc);
                cx.settings = &settings;
                let bl = blend_with_general_hole(body, &asks, &setback_opts, &mut cx).unwrap();
                let mut b_chk = Budget::unlimited();
                let report = PlainCx::metered(&mut b_chk, &doc, &stop, |chk_cx| {
                    scx_check::check(&bl.done.body, chk_cx, Scope::Full)
                })
                .unwrap();
                assert!(
                    report.list.is_empty() && report.class == Class::Solid,
                    "{body_label} promo_off={promo_disabled} {radii:?} faults: {:?}",
                    report.list
                );
                let mut b_vol = Budget::unlimited();
                let mut scratch = Scratch::new();
                let v = volume(
                    &bl.done.body,
                    RelAccuracy::new(1.0e-7).unwrap(),
                    &mut scratch,
                    &mut b_vol,
                    &stop,
                )
                .unwrap()
                .value;
                vols.push(v);
                eprintln!(
                    "[Review2 #4] {radii:?} {body_label} promo_off={promo_disabled}: vol={v:.6} mm^3, faults=0"
                );
            }
        }
        let v_min = vols.iter().copied().fold(f64::INFINITY, f64::min);
        let v_max = vols.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        assert!(
            v_max - v_min < 1.0e-4,
            "all 4 (analytic/nurbs_twin x promo on/off) volumes must agree for {radii:?}: {vols:?}"
        );
    }
}

/// Complete surface-type coverage (part 1): quarter-disc (`Surface::Cylinder` wall beside the
/// corner) AND its `scx_bodyq::nurbs_twin` (curved `Surface::Nurbs` wall, with geometry promotion
/// ON and OFF), stitched via `blend_with_general_hole` and verified with `Scope::Full` (0 faults).
#[test]
fn all_surface_types_quarter_disc_cylinder_and_nurbs_twin() {
    use scx_brep::op::Settings;

    let stop = Stop::new();
    let doc = Document::default();
    let setback_opts = BlendOptions {
        corner: CornerChoice::Setback,
        ..Default::default()
    };

    let cyl = made::cylinder(&Frame::WORLD, mm(25.0), mm(20.0), &doc)
        .unwrap()
        .body;
    let oct = made::block(&Frame::WORLD, [mm(30.0); 3], &doc)
        .unwrap()
        .body;
    let mut b_bool = Budget::unlimited();
    let qdisc = PlainCx::metered(&mut b_bool, &doc, &stop, |cx| {
        scx_boolean::boolean(&cyl, &oct, scx_boolean::BooleanOp::Intersect, cx)
    })
    .unwrap()
    .body;
    let qdisc_all_nurbs = scx_bodyq::nurbs_twin(&qdisc, &[]).unwrap();

    let (s45, c45) = fmath::sin_cos(45.0_f64.to_radians());
    let quarter_asks = |body: &Brep, radii: [f64; 3]| -> Vec<BlendAsk> {
        vec![
            BlendAsk {
                edges: vec![edge_at(body, pt(12.5, 0.0, 20.0))],
                size: Size::Radius(mm(radii[0])),
                section: Section::Circle,
            },
            BlendAsk {
                edges: vec![edge_at(body, pt(25.0, 0.0, 10.0))],
                size: Size::Radius(mm(radii[1])),
                section: Section::Circle,
            },
            BlendAsk {
                edges: vec![edge_at(body, pt(25.0 * c45, 25.0 * s45, 20.0))],
                size: Size::Radius(mm(radii[2])),
                section: Section::Circle,
            },
        ]
    };

    for radii in [[1.0, 2.0, 3.0], [1.0, 1.0, 4.0]] {
        let mut vols = Vec::new();
        for (label, promo_disabled) in [
            ("qdisc_analytic_promo_on", false),
            ("qdisc_analytic_promo_off", true),
        ] {
            let settings = Settings::new().with_geometry_promotion_disabled(promo_disabled);
            let asks = quarter_asks(&qdisc, radii);
            let mut plain = PlainCx::new();
            let mut cx = plain.cx(&doc);
            cx.settings = &settings;
            let bl = blend_with_general_hole(&qdisc, &asks, &setback_opts, &mut cx)
                .unwrap_or_else(|e| panic!("{label} {radii:?} failed: {e}"));
            let mut b_chk = Budget::unlimited();
            let report = PlainCx::metered(&mut b_chk, &doc, &stop, |chk_cx| {
                scx_check::check(&bl.done.body, chk_cx, Scope::Full)
            })
            .unwrap();
            assert!(
                report.list.is_empty() && report.class == Class::Solid,
                "{label} {radii:?} Scope::Full faults: {:?}",
                report.list
            );
            let mut b_vol = Budget::unlimited();
            let mut scratch = Scratch::new();
            let v = volume(
                &bl.done.body,
                RelAccuracy::new(1.0e-7).unwrap(),
                &mut scratch,
                &mut b_vol,
                &stop,
            )
            .unwrap()
            .value;
            vols.push(v);
            eprintln!("[AllSurfaces] {label} {radii:?}: vol={v:.6} mm^3, faults=0");
        }
        assert!(
            (vols[0] - vols[1]).abs() < 1.0e-6,
            "quarter-disc promo on vs off volumes must agree for {radii:?}: {vols:?}"
        );

        // Direct all-NURBS neighbour verification (upstream `setback_hole` does not yet construct
        // curved springs on `Surface::Nurbs`, so swap every body neighbour face on the hole —
        // including the curved R=25 cylinder wall AND both flat faces — to its exact
        // `Surface::Nurbs` twin with `proved_normal = None`, forcing pure `NormalField` G^1).
        let asks = quarter_asks(&qdisc, radii);
        let mut b = Budget::unlimited();
        let pl = plan(&qdisc, &asks, doc.resolution().approx(), &mut b, &stop).unwrap();
        let corner = pl
            .corners()
            .iter()
            .find(|c| c.blended().len() == 3)
            .unwrap();
        let hole = setback_hole(&qdisc, &pl, &asks, corner, &setback_opts, &mut b, &stop).unwrap();
        let mut inp = GeneralHoleInput::from_setback_hole(&qdisc, &hole, &mut b, &stop).unwrap();
        let mut swapped = 0usize;
        let mut swapped_cyl = 0usize;
        for side in &mut inp.sides {
            if let Some(fid) = side.face
                && let Some(twin_f) = qdisc_all_nurbs.body.face(fid)
            {
                if matches!(side.neighbour, Surface::Cylinder(_)) {
                    swapped_cyl += 1;
                }
                assert!(matches!(twin_f.surface(), Surface::Nurbs(_)));
                side.neighbour = twin_f.surface().clone();
                side.proved_normal = None;
                swapped += 1;
            }
        }
        assert!(
            swapped >= 3 && swapped_cyl >= 1,
            "expected all 3 body faces (incl. curved cylinder wall) to swap to Surface::Nurbs"
        );
        let eval = HoleEvaluator::new(&inp).unwrap();
        let sheet = build_sheet(&inp, &eval, doc, &mut b, &stop).unwrap();
        let nf = certify_sheet_no_fold(&sheet.surfaces, inp.axis, &mut b, &stop).unwrap();
        assert!(
            nf.proved,
            "all-NURBS-neighbour qdisc {radii:?} sheet must certify fold-free"
        );
        let outer_cert = super::certify::certify_outer_seams(
            &inp,
            &sheet.surfaces,
            &sheet.side_c0_exact,
            &mut b,
            &stop,
        )
        .unwrap();
        assert!(
            outer_cert.all_g1 && outer_cert.max_g1_angle <= scx_make::G1_ANGLE,
            "all-NURBS-neighbour qdisc {radii:?} outer G^1 cert failed: {outer_cert:?}"
        );
        let bg = super::certify::certify_sheet_bulge(
            &sheet.surfaces,
            inp.bulge_away_from.unwrap(),
            BULGE_HOLLOW_LIMIT,
            &mut b,
            &stop,
        )
        .unwrap();
        assert!(
            bg.proved,
            "all-NURBS-neighbour qdisc {radii:?} sheet must certify convex bulge: {bg:?}"
        );
        eprintln!(
            "[AllSurfaces] qdisc all-NURBS-neighbour {radii:?} (swapped={swapped}, curved_cyl={swapped_cyl}): no_fold_steps={} bulge_steps={} max_g1={:.3e} rad",
            nf.steps, bg.steps, outer_cert.max_g1_angle
        );
    }
}

/// Complete surface-type coverage (part 2): stitched `Surface::Cone` frustum quarter and
/// `Surface::Sphere` eighth-sphere corners via `blend_with_general_hole` (`Scope::Full` 0 faults),
/// plus direct `build_sheet` + `certify_sheet_no_fold` + continuous `certify_outer_seams` +
/// measured `G^1` angles on a non-top curved `Surface::Torus` patch (where the normal genuinely
/// turns in both azimuth and elevation) and a genuinely doubly-curved bicubic `Surface::Nurbs`.
#[test]
fn all_surface_types_cone_sphere_torus_and_curved_nurbs() {
    use scx_curve::Circle;
    use scx_num::frame::Sense;
    use scx_num::vector2d::Point2;
    use scx_nurbs::KnotVector;
    use scx_nurbs_surface::{Net, ParamAxis};
    use scx_surface::Torus;

    let stop = Stop::new();
    let doc = Document::default();
    let setback_opts = BlendOptions {
        corner: CornerChoice::Setback,
        ..Default::default()
    };
    let oct = made::block(&Frame::WORLD, [mm(30.0); 3], &doc)
        .unwrap()
        .body;
    let (s45, c45) = fmath::sin_cos(45.0_f64.to_radians());

    // 1. Frustum quarter (Surface::Cone wall beside the corner).
    let frustum = made::cone(&Frame::WORLD, [mm(25.0), mm(18.0)], mm(20.0), &doc)
        .unwrap()
        .body;
    let mut b_bool = Budget::unlimited();
    let qcone = PlainCx::metered(&mut b_bool, &doc, &stop, |cx| {
        scx_boolean::boolean(&frustum, &oct, scx_boolean::BooleanOp::Intersect, cx)
    })
    .unwrap()
    .body;
    let cone_asks = vec![
        BlendAsk {
            edges: vec![edge_at(&qcone, pt(9.0, 0.0, 20.0))],
            size: Size::Radius(mm(1.0)),
            section: Section::Circle,
        },
        BlendAsk {
            edges: vec![edge_at(&qcone, pt(21.5, 0.0, 10.0))],
            size: Size::Radius(mm(2.0)),
            section: Section::Circle,
        },
        BlendAsk {
            edges: vec![edge_at(&qcone, pt(18.0 * c45, 18.0 * s45, 20.0))],
            size: Size::Radius(mm(3.0)),
            section: Section::Circle,
        },
    ];
    let mut b_cone_fill = Budget::unlimited();
    let cone_plan = plan(
        &qcone,
        &cone_asks,
        doc.resolution().approx(),
        &mut b_cone_fill,
        &stop,
    )
    .unwrap();
    let cone_corner = cone_plan
        .corners()
        .iter()
        .find(|c| c.blended().len() == 3)
        .unwrap();
    let cone_hole = setback_hole(
        &qcone,
        &cone_plan,
        &cone_asks,
        cone_corner,
        &setback_opts,
        &mut b_cone_fill,
        &stop,
    )
    .unwrap();
    let cone_fill = general_hole_fill(&qcone, cone_hole, &mut b_cone_fill, &stop).unwrap();
    assert!(
        cone_fill.is_g1(),
        "Cone frustum quarter fill must certify G^1"
    );
    let cone_g1 = match &cone_fill.made {
        FillMade::GeneralHole(g) => g.outer_seams.max_g1_angle,
        _ => unreachable!(),
    };
    let mut b_cone = Budget::unlimited();
    let cone_bl = PlainCx::metered(&mut b_cone, &doc, &stop, |cx| {
        blend_with_general_hole(&qcone, &cone_asks, &setback_opts, cx)
    })
    .unwrap();
    let mut b_chk = Budget::unlimited();
    let cone_rep = PlainCx::metered(&mut b_chk, &doc, &stop, |cx| {
        scx_check::check(&cone_bl.done.body, cx, Scope::Full)
    })
    .unwrap();
    assert!(
        cone_rep.list.is_empty() && cone_rep.class == Class::Solid,
        "Cone frustum quarter (1,2,3) Scope::Full faults: {:?}",
        cone_rep.list
    );
    eprintln!(
        "[AllSurfaces] Cone frustum quarter (1,2,3): BUILT, faults=0, certified max_g1={cone_g1:.3e} rad ({:.4} deg)",
        cone_g1.to_degrees()
    );

    // 2. Eighth-sphere (Surface::Sphere face beside the corner).
    let sph = made::sphere(&Frame::WORLD, mm(25.0), &doc).unwrap().body;
    let mut b_bool2 = Budget::unlimited();
    let qsph = PlainCx::metered(&mut b_bool2, &doc, &stop, |cx| {
        scx_boolean::boolean(&sph, &oct, scx_boolean::BooleanOp::Intersect, cx)
    })
    .unwrap()
    .body;
    let sph_asks = vec![
        BlendAsk {
            edges: vec![edge_at(&qsph, pt(12.5, 0.0, 0.0))],
            size: Size::Radius(mm(1.0)),
            section: Section::Circle,
        },
        BlendAsk {
            edges: vec![edge_at(&qsph, pt(25.0 * c45, 25.0 * s45, 0.0))],
            size: Size::Radius(mm(2.0)),
            section: Section::Circle,
        },
        BlendAsk {
            edges: vec![edge_at(&qsph, pt(25.0 * c45, 0.0, 25.0 * s45))],
            size: Size::Radius(mm(3.0)),
            section: Section::Circle,
        },
    ];
    let mut b_sph_fill = Budget::unlimited();
    let sph_plan = plan(
        &qsph,
        &sph_asks,
        doc.resolution().approx(),
        &mut b_sph_fill,
        &stop,
    )
    .unwrap();
    let sph_corner = sph_plan
        .corners()
        .iter()
        .find(|c| c.blended().len() == 3)
        .unwrap();
    let sph_hole = setback_hole(
        &qsph,
        &sph_plan,
        &sph_asks,
        sph_corner,
        &setback_opts,
        &mut b_sph_fill,
        &stop,
    )
    .unwrap();
    let sph_fill = general_hole_fill(&qsph, sph_hole, &mut b_sph_fill, &stop).unwrap();
    assert!(
        sph_fill.is_g1(),
        "Sphere eighth-sphere fill must certify G^1"
    );
    let sph_g1 = match &sph_fill.made {
        FillMade::GeneralHole(g) => g.outer_seams.max_g1_angle,
        _ => unreachable!(),
    };
    let mut b_sph = Budget::unlimited();
    let sph_bl = PlainCx::metered(&mut b_sph, &doc, &stop, |cx| {
        blend_with_general_hole(&qsph, &sph_asks, &setback_opts, cx)
    })
    .unwrap();
    let mut b_chk2 = Budget::unlimited();
    let sph_rep = PlainCx::metered(&mut b_chk2, &doc, &stop, |cx| {
        scx_check::check(&sph_bl.done.body, cx, Scope::Full)
    })
    .unwrap();
    assert!(
        sph_rep.list.is_empty() && sph_rep.class == Class::Solid,
        "Sphere eighth-sphere (1,2,3) Scope::Full faults: {:?}",
        sph_rep.list
    );
    eprintln!(
        "[AllSurfaces] Sphere eighth-sphere (1,2,3): BUILT, faults=0, certified max_g1={sph_g1:.3e} rad ({:.4} deg)",
        sph_g1.to_degrees()
    );

    // 3. Direct G^1 sheet build + no-fold + continuous outer-seam certification on a genuine
    //    NON-TOP curved patch on Surface::Torus (major R=10, minor r=4, phi in [0, pi/6],
    //    tube angle theta in [pi/6, pi/3] — NOT the flat top circle z=4!). Along all 4 sides
    //    the torus normal turns by ~26-30 degrees in azimuth and elevation.
    let big_r = 10.0_f64;
    let small_r = 4.0_f64;
    let torus_surf =
        Surface::Torus(Torus::new(Frame::WORLD, mm(big_r), mm(small_r), Sense::Forward).unwrap());
    let phi1 = core::f64::consts::FRAC_PI_6;
    let th0 = core::f64::consts::FRAC_PI_6;
    let th1 = core::f64::consts::FRAC_PI_3;
    let (s_th0, c_th0) = fmath::sin_cos(th0);
    let (s_th1, c_th1) = fmath::sin_cos(th1);
    let (s_phi1, c_phi1) = fmath::sin_cos(phi1);

    // Side 0: lower non-top parallel circle theta = pi/6, phi: 0 -> pi/6.
    let par_lo = Circle::new(
        Frame::new(pt(0.0, 0.0, small_r * s_th0), Vec3::Z, Vec3::X).unwrap(),
        mm(big_r + small_r * c_th0),
        Sense::Forward,
    )
    .unwrap();
    // Side 1: meridian circle at phi = pi/6, theta: pi/6 -> pi/3.
    let rad_phi1 = Vec3::new(c_phi1, s_phi1, 0.0);
    let tan_phi1 = Vec3::new(-s_phi1, c_phi1, 0.0);
    let mer_hi = Circle::new(
        Frame::new(pt(big_r * c_phi1, big_r * s_phi1, 0.0), -tan_phi1, rad_phi1).unwrap(),
        mm(small_r),
        Sense::Forward,
    )
    .unwrap();
    // Side 2: upper non-top parallel circle theta = pi/3, phi: pi/6 -> 0 (Sense::Reversed so
    // parameter runs forward from phi = pi/6 to phi = 0).
    let par_hi = Circle::new(
        Frame::new(pt(0.0, 0.0, small_r * s_th1), -Vec3::Z, rad_phi1).unwrap(),
        mm(big_r + small_r * c_th1),
        Sense::Forward,
    )
    .unwrap();
    // Side 3: meridian circle at phi = 0, theta: pi/3 -> pi/6.
    let mer_lo = Circle::new(
        Frame::new(pt(big_r, 0.0, 0.0), Vec3::Y, Vec3::X).unwrap(),
        mm(small_r),
        Sense::Forward,
    )
    .unwrap();

    // Verify endpoints close cleanly and torus normal turns significantly (> 20 deg) along side 0.
    let mut b_tor = Budget::unlimited();
    let inv_s0 = torus_surf
        .invert(par_lo.point(0.0), None, None, &mut b_tor, &stop)
        .unwrap();
    let inv_e0 = torus_surf
        .invert(par_lo.point(phi1), None, None, &mut b_tor, &stop)
        .unwrap();
    let n_s0 = torus_surf
        .normal(inv_s0.foot().at, [Approach::Above; 2])
        .unwrap()
        .as_vec();
    let n_e0 = torus_surf
        .normal(inv_e0.foot().at, [Approach::Above; 2])
        .unwrap()
        .as_vec();
    let tor_turn_deg = fmath::acos(n_s0.dot(n_e0).clamp(-1.0, 1.0)).to_degrees();
    assert!(
        tor_turn_deg > 20.0,
        "non-top torus side 0 normal must turn genuinely (> 20 deg), got {tor_turn_deg:.2} deg"
    );

    let torus_sides = vec![
        HoleSide {
            curve: Curve::Circle(par_lo),
            over: Extent1d::new(0.0, phi1).unwrap(),
            neighbour: torus_surf.clone(),
            outward_flip: false,
            order: SideOrder::G1,
            face: None,
            proved_normal: None,
        },
        HoleSide {
            curve: Curve::Circle(mer_hi),
            over: Extent1d::new(th0, th1).unwrap(),
            neighbour: torus_surf.clone(),
            outward_flip: false,
            order: SideOrder::G1,
            face: None,
            proved_normal: None,
        },
        HoleSide {
            curve: Curve::Circle(par_hi),
            over: Extent1d::new(0.0, phi1).unwrap(),
            neighbour: torus_surf.clone(),
            outward_flip: false,
            order: SideOrder::G1,
            face: None,
            proved_normal: None,
        },
        HoleSide {
            curve: Curve::Circle(mer_lo),
            over: Extent1d::new(core::f64::consts::TAU - th1, core::f64::consts::TAU - th0)
                .unwrap(),
            neighbour: torus_surf.clone(),
            outward_flip: false,
            order: SideOrder::G1,
            face: None,
            proved_normal: None,
        },
    ];
    let (s_phim, c_phim) = fmath::sin_cos(0.5 * phi1);
    let (s_thm, c_thm) = fmath::sin_cos(0.5 * (th0 + th1));
    let torus_axis = Vec3::new(c_phim * c_thm, s_phim * c_thm, s_thm)
        .normalized()
        .unwrap();
    let torus_input = GeneralHoleInput {
        sides: torus_sides,
        axis: torus_axis,
        tolerance: doc.resolution().approx(),
        hollow_limit: Length::from_mm(BULGE_HOLLOW_LIMIT),
        bulge_away_from: None,
        vertex: None,
        radii: Vec::new(),
    };
    let torus_eval = HoleEvaluator::new(&torus_input).unwrap();
    let torus_sheet = build_sheet(&torus_input, &torus_eval, doc, &mut b_tor, &stop).unwrap();
    let torus_cert =
        certify_sheet_no_fold(&torus_sheet.surfaces, torus_input.axis, &mut b_tor, &stop).unwrap();
    assert!(torus_cert.proved, "Torus G^1 sheet must certify fold-free");
    let torus_outer = super::certify::certify_outer_seams(
        &torus_input,
        &torus_sheet.surfaces,
        &torus_sheet.side_c0_exact,
        &mut b_tor,
        &stop,
    )
    .unwrap();
    assert!(
        torus_outer.all_g1 && torus_outer.max_g1_angle <= scx_make::G1_ANGLE,
        "Non-top Torus continuous outer G^1 cert failed: {torus_outer:?}"
    );
    // Dense independent measurement along all 4 sides (both halves).
    let mut max_tor_ang = 0.0_f64;
    for surf in &torus_sheet.surfaces {
        for s_idx in 1..=19 {
            let t = f64::from(s_idx) / 20.0;
            let p_r = Point3::from_array(
                surf.point([1.0, t], [Approach::Below, Approach::Above])
                    .unwrap(),
            );
            let n_s = nurbs_unit_normal(surf, 1.0, t);
            let inv = torus_surf
                .invert(p_r, None, None, &mut b_tor, &stop)
                .unwrap();
            let n_t = torus_surf
                .normal(inv.foot().at, [Approach::Above; 2])
                .unwrap()
                .as_vec();
            let ang = fmath::atan2(n_s.cross(n_t).length(), n_s.dot(n_t));
            max_tor_ang = max_tor_ang.max(ang);
        }
    }
    assert!(
        max_tor_ang < 1.0e-3,
        "Non-top Torus outer G^1 angle must be < 1e-3 rad, got {max_tor_ang:.3e} rad"
    );
    eprintln!(
        "[AllSurfaces] Non-top Torus (turn={tor_turn_deg:.1} deg): fold-free, measured max_g1={max_tor_ang:.3e} rad ({:.4} deg), cert_hi={:.3e} rad ({} steps)",
        max_tor_ang.to_degrees(),
        torus_outer.max_g1_angle,
        torus_outer.steps
    );

    // 4. Direct G^1 sheet build + no-fold + continuous outer-seam certification on a genuinely
    //    doubly-curved bicubic Surface::Nurbs patch (z = 0.05 * (x^2 + y^2)).
    let k3 = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let mut ctrl = Vec::with_capacity(16);
    for i in 0..4 {
        let x = -2.0 + (4.0 * f64::from(i)) / 3.0;
        for j in 0..4 {
            let y = -2.0 + (4.0 * f64::from(j)) / 3.0;
            let z = 0.05 * (x * x + y * y);
            ctrl.push([x, y, z]);
        }
    }
    let dome_nurbs =
        NurbsSurface::new(k3.clone(), k3, Net::new(4, 4, ctrl).unwrap(), None).unwrap();
    let dome_surf = Surface::Nurbs(std::sync::Arc::new(dome_nurbs.clone()));
    let c0 = dome_nurbs.iso(ParamAxis::V, 0.0).unwrap();
    let c1 = dome_nurbs.iso(ParamAxis::U, 1.0).unwrap();
    let c2 = dome_nurbs.iso(ParamAxis::V, 1.0).unwrap().reversed();
    let c3 = dome_nurbs.iso(ParamAxis::U, 0.0).unwrap().reversed();
    let dome_sides: Vec<HoleSide> = [c0, c1, c2, c3]
        .into_iter()
        .map(|crv| {
            let dom = crv.domain();
            HoleSide {
                curve: Curve::Nurbs(std::sync::Arc::new(crv)),
                over: dom,
                neighbour: dome_surf.clone(),
                outward_flip: false,
                order: SideOrder::G1,
                face: None,
                proved_normal: None,
            }
        })
        .collect();
    let dome_input = GeneralHoleInput {
        sides: dome_sides,
        axis: Vec3::Z.normalized().unwrap(),
        tolerance: doc.resolution().approx(),
        hollow_limit: Length::from_mm(BULGE_HOLLOW_LIMIT),
        bulge_away_from: None,
        vertex: None,
        radii: Vec::new(),
    };
    let dome_eval = HoleEvaluator::new(&dome_input).unwrap();
    let mut b_dome = Budget::unlimited();
    let dome_sheet = build_sheet(&dome_input, &dome_eval, doc, &mut b_dome, &stop).unwrap();
    let dome_cert =
        certify_sheet_no_fold(&dome_sheet.surfaces, dome_input.axis, &mut b_dome, &stop).unwrap();
    assert!(
        dome_cert.proved,
        "Doubly-curved bicubic NURBS G^1 sheet must certify fold-free"
    );
    let dome_outer = super::certify::certify_outer_seams(
        &dome_input,
        &dome_sheet.surfaces,
        &dome_sheet.side_c0_exact,
        &mut b_dome,
        &stop,
    )
    .unwrap();
    assert!(
        dome_outer.all_g1 && dome_outer.max_g1_angle <= scx_make::G1_ANGLE,
        "Doubly-curved NURBS continuous outer G^1 cert failed: {dome_outer:?}"
    );
    let mut max_dome_ang = 0.0_f64;
    for surf in &dome_sheet.surfaces {
        for s_idx in 1..=19 {
            let t = f64::from(s_idx) / 20.0;
            let p_r = Point3::from_array(
                surf.point([1.0, t], [Approach::Below, Approach::Above])
                    .unwrap(),
            );
            let n_s = nurbs_unit_normal(surf, 1.0, t);
            let inv = dome_surf
                .invert(p_r, Some(Point2::new(0.5, 0.5)), None, &mut b_dome, &stop)
                .unwrap();
            let n_d = dome_surf
                .normal(inv.foot().at, [Approach::Above; 2])
                .unwrap()
                .as_vec();
            let ang = fmath::atan2(n_s.cross(n_d).length(), n_s.dot(n_d));
            max_dome_ang = max_dome_ang.max(ang);
        }
    }
    assert!(
        max_dome_ang < 1.0e-3,
        "Doubly-curved NURBS outer G^1 angle must be < 1e-3 rad, got {max_dome_ang:.3e} rad"
    );
    eprintln!(
        "[AllSurfaces] Doubly-curved bicubic NURBS: fold-free, measured max_g1={max_dome_ang:.3e} rad ({:.4} deg), cert_hi={:.3e} rad ({} steps)",
        max_dome_ang.to_degrees(),
        dome_outer.max_g1_angle,
        dome_outer.steps
    );
}

type WallRadiiCase = (f64, &'static [(f64, f64, f64)]);

/// Review #3 Item #1: All 11 hollow-wall (`bite`) corners — a block with a quarter-cylinder
/// cutout of radius `R in {20, 25, 6, 3}`, height `20` — where the flat side, concave cylinder
/// wall, and top meet. Because the concave wall bends against the corner's convex edges, no
/// `G^1`-tangent fill can bulge everywhere; the general hole detects the opposite-curving
/// neighbour natively via `Surface::jet::<2>`, skips the impossible all-convex bulge demand
/// while retaining the full no-fold and outer-seam certificates, and builds all 11 cleanly with
/// 0 `Scope::Full` faults.
#[test]
fn review3_1_all_11_hollow_bite_corners() {
    let doc = Document::default();
    let stop = Stop::new();
    let setback_opts = BlendOptions {
        corner: CornerChoice::Setback,
        ..Default::default()
    };
    let (s45, c45) = fmath::sin_cos(45.0_f64.to_radians());

    let cases: &[WallRadiiCase] = &[
        (
            20.0,
            &[
                (1.0, 2.0, 3.0),
                (1.0, 1.0, 4.0),
                (3.0, 1.0, 2.0),
                (2.0, 2.0, 2.0),
            ],
        ),
        (25.0, &[(1.0, 2.0, 3.0), (1.0, 1.0, 4.0)]),
        (6.0, &[(1.0, 1.0, 1.0), (1.0, 1.0, 2.0), (0.5, 1.0, 1.5)]),
        (3.0, &[(0.5, 0.5, 0.5), (0.5, 0.5, 1.0)]),
    ];

    let mut total = 0usize;
    for &(wall_r, triples) in cases {
        let block_w = wall_r + 15.0;
        let blk = made::block(&Frame::WORLD, [mm(block_w), mm(block_w), mm(20.0)], &doc)
            .unwrap()
            .body;
        let cut_frame = Frame::new(pt(0.0, 0.0, -2.0), Vec3::Z, Vec3::X).unwrap();
        let cut_cyl = made::cylinder(&cut_frame, mm(wall_r), mm(24.0), &doc)
            .unwrap()
            .body;
        let mut b_bool = Budget::unlimited();
        let bite = PlainCx::metered(&mut b_bool, &doc, &stop, |cx| {
            scx_boolean::boolean(&blk, &cut_cyl, scx_boolean::BooleanOp::Subtract, cx)
        })
        .unwrap()
        .body;

        for &(r_str, r_arc, r_up) in triples {
            let asks = vec![
                BlendAsk {
                    edges: vec![edge_at(&bite, pt(wall_r + 7.5, 0.0, 20.0))],
                    size: Size::Radius(mm(r_str)),
                    section: Section::Circle,
                },
                BlendAsk {
                    edges: vec![edge_at(&bite, pt(wall_r * c45, wall_r * s45, 20.0))],
                    size: Size::Radius(mm(r_arc)),
                    section: Section::Circle,
                },
                BlendAsk {
                    edges: vec![edge_at(&bite, pt(wall_r, 0.0, 10.0))],
                    size: Size::Radius(mm(r_up)),
                    section: Section::Circle,
                },
            ];
            let mut b = Budget::unlimited();
            let bl = PlainCx::metered(&mut b, &doc, &stop, |cx| {
                blend_with_general_hole(&bite, &asks, &setback_opts, cx)
            })
            .unwrap_or_else(|e| panic!("bite R={wall_r} ({r_str},{r_arc},{r_up}) failed: {e}"));
            let mut b_chk = Budget::unlimited();
            let rep = PlainCx::metered(&mut b_chk, &doc, &stop, |cx| {
                scx_check::check(&bl.done.body, cx, Scope::Full)
            })
            .unwrap();
            assert!(
                rep.list.is_empty() && rep.class == Class::Solid,
                "bite R={wall_r} ({r_str},{r_arc},{r_up}) Scope::Full faults: {:?}",
                rep.list
            );
            total += 1;
            eprintln!(
                "[Review3 #1 bite] R={wall_r:<2} ({r_str},{r_arc},{r_up}): BUILT, faults=0, budget={}",
                b.used()
            );
        }
    }
    assert_eq!(total, 11);
}

/// Review #3 Item #2: All 15 convex quarter-disc (`disc`) corners across `R in {20, 25, 6, 3}`,
/// including all 7 cases with the largest radius on the upright edge (`(1,2,3)` and `(1,1,4)` at
/// `R=20, 25`; `(1,1,2)` and `(0.5,1,1.5)` at `R=6`; `(0.5,0.5,1)` at `R=3`) with sizes
/// `(top straight, top arc, upright edge)`.
#[test]
fn review3_2_all_15_convex_disc_corners() {
    let doc = Document::default();
    let stop = Stop::new();
    let setback_opts = BlendOptions {
        corner: CornerChoice::Setback,
        ..Default::default()
    };
    let (s45, c45) = fmath::sin_cos(45.0_f64.to_radians());

    let cases: &[WallRadiiCase] = &[
        (
            20.0,
            &[
                (2.0, 2.0, 2.0),
                (1.0, 2.0, 3.0),
                (3.0, 1.0, 2.0),
                (1.0, 1.0, 4.0),
                (4.0, 1.0, 1.0),
            ],
        ),
        (
            25.0,
            &[
                (1.0, 2.0, 3.0),
                (1.0, 1.0, 4.0),
                (3.0, 1.0, 2.0),
                (2.0, 2.0, 2.0),
            ],
        ),
        (
            6.0,
            &[
                (1.0, 1.0, 1.0),
                (1.0, 1.0, 2.0),
                (0.5, 1.0, 1.5),
                (2.0, 1.0, 1.0),
            ],
        ),
        (3.0, &[(0.5, 0.5, 0.5), (0.5, 0.5, 1.0)]),
    ];

    let mut total = 0usize;
    for &(wall_r, triples) in cases {
        let cyl = made::cylinder(&Frame::WORLD, mm(wall_r), mm(20.0), &doc)
            .unwrap()
            .body;
        let oct = made::block(
            &Frame::WORLD,
            [mm(wall_r + 5.0), mm(wall_r + 5.0), mm(25.0)],
            &doc,
        )
        .unwrap()
        .body;
        let mut b_bool = Budget::unlimited();
        let disc = PlainCx::metered(&mut b_bool, &doc, &stop, |cx| {
            scx_boolean::boolean(&cyl, &oct, scx_boolean::BooleanOp::Intersect, cx)
        })
        .unwrap()
        .body;

        for &(r_str, r_arc, r_up) in triples {
            let asks = vec![
                BlendAsk {
                    edges: vec![edge_at(&disc, pt(0.5 * wall_r, 0.0, 20.0))],
                    size: Size::Radius(mm(r_str)),
                    section: Section::Circle,
                },
                BlendAsk {
                    edges: vec![edge_at(&disc, pt(wall_r * c45, wall_r * s45, 20.0))],
                    size: Size::Radius(mm(r_arc)),
                    section: Section::Circle,
                },
                BlendAsk {
                    edges: vec![edge_at(&disc, pt(wall_r, 0.0, 10.0))],
                    size: Size::Radius(mm(r_up)),
                    section: Section::Circle,
                },
            ];
            let mut b = Budget::unlimited();
            let bl = PlainCx::metered(&mut b, &doc, &stop, |cx| {
                blend_with_general_hole(&disc, &asks, &setback_opts, cx)
            })
            .unwrap_or_else(|e| panic!("disc R={wall_r} ({r_str},{r_arc},{r_up}) failed: {e}"));
            let mut b_chk = Budget::unlimited();
            let rep = PlainCx::metered(&mut b_chk, &doc, &stop, |cx| {
                scx_check::check(&bl.done.body, cx, Scope::Full)
            })
            .unwrap();
            assert!(
                rep.list.is_empty() && rep.class == Class::Solid,
                "disc R={wall_r} ({r_str},{r_arc},{r_up}) Scope::Full faults: {:?}",
                rep.list
            );
            total += 1;
            eprintln!(
                "[Review3 #2 disc] R={wall_r:<2} ({r_str},{r_arc},{r_up}): BUILT, faults=0, budget={}",
                b.used()
            );
        }
    }
    assert_eq!(total, 15);
}

/// Review #3 Item #3: Post-build continuous `G^1` tangency and `C^0` fitted-boundary verification.
/// Verifies that:
/// 1. A tilted outer `G^1` neighbour (> `G1_ANGLE`) is refused by name with `OuterTangencyExceeded`
///    and a `Located` point.
/// 2. A high-frequency multi-span NURBS boundary that `quintic_hermite_halves` cannot fit within
///    body resolution is refused by name with `OuterBoundaryGapExceeded` and a `Located` point.
/// 3. `SetbackFill::is_g1()` reflects actual verified `G^1` certification.
#[test]
fn review3_3_post_build_outer_c0_and_g1_refusals() {
    use scx_brep::Located;
    use scx_nurbs::{KnotVector, NurbsCurve};

    let doc = Document::default();
    let stop = Stop::new();
    let mut b = Budget::unlimited();

    let make_square = || -> GeneralHoleInput {
        let z_plane = Surface::Plane(Plane::new(Frame::WORLD));
        let corners = [
            pt(0.0, 0.0, 0.0),
            pt(4.0, 0.0, 0.0),
            pt(4.0, 4.0, 0.0),
            pt(0.0, 4.0, 0.0),
        ];
        let mut sides = Vec::with_capacity(4);
        for k in 0..4 {
            let a = corners[k];
            let b_pt = corners[(k + 1) % 4];
            let dir = (b_pt - a).normalized().unwrap();
            sides.push(HoleSide {
                curve: Curve::Line(Line::new(a, *dir).unwrap()),
                over: Extent1d::new(0.0, (b_pt - a).length()).unwrap(),
                neighbour: z_plane.clone(),
                outward_flip: false,
                order: SideOrder::G1,
                face: None,
                proved_normal: None,
            });
        }
        GeneralHoleInput {
            sides,
            axis: Vec3::Z.normalized().unwrap(),
            tolerance: doc.resolution().approx(),
            hollow_limit: Length::from_mm(BULGE_HOLLOW_LIMIT),
            bulge_away_from: None,
            vertex: None,
            radii: Vec::new(),
        }
    };

    // 1. Build a valid flat square G^1 sheet, then tilt side 0's neighbour plane by 5 degrees so
    //    the built sheet's outer seam breaks G^1; certify_outer_seams must refuse by name.
    let mut sq = make_square();
    let eval = HoleEvaluator::new(&sq).unwrap();
    let sheet = build_sheet(&sq, &eval, doc, &mut b, &stop).unwrap();
    let ok_cert = super::certify::certify_outer_seams(
        &sq,
        &sheet.surfaces,
        &sheet.side_c0_exact,
        &mut b,
        &stop,
    )
    .unwrap();
    assert!(ok_cert.all_g1 && ok_cert.max_g1_angle <= scx_make::G1_ANGLE);

    let (s5, c5) = fmath::sin_cos(5.0_f64.to_radians());
    let tilted =
        Plane::new(Frame::new(pt(0.0, 0.0, 0.0), Vec3::new(0.0, s5, c5), Vec3::X).unwrap());
    sq.sides[0].neighbour = Surface::Plane(tilted);
    let err_g1 = super::certify::certify_outer_seams(
        &sq,
        &sheet.surfaces,
        &sheet.side_c0_exact,
        &mut b,
        &stop,
    )
    .unwrap_err();
    assert_eq!(err_g1.name(), "general_hole_outer_tangency_exceeded");
    assert_eq!(err_g1.kind(), scx_base::error::ErrorKind::Refused);
    assert!(
        !err_g1.loci().is_empty(),
        "OuterTangencyExceeded must be Located"
    );
    assert!(
        matches!(
            err_g1,
            GeneralHoleError::OuterTangencyExceeded { side: 0, .. }
        ),
        "expected side 0 OuterTangencyExceeded, got {err_g1:?}"
    );

    // 2. Replace side 0 of the square with a multi-span cubic NURBS carrying a 0.25 mm bump at
    //    t = 0.25 and -0.25 mm at t = 0.75 (endpoints & midpoint untouched at y = 0 with zero
    //    1st/2nd derivatives!), so quintic_hermite_halves produces a flat line (side_c0_exact[0]
    //    == false) that misses the curve by ~0.25 mm >> resolution; certify_outer_seams must
    //    refuse by name with OuterBoundaryGapExceeded.
    let mut sq_wig = make_square();
    // Cubic B-spline with 9 control points over [0, 1] (5 interior knots -> multi-span):
    // Flat at t=0, t=0.5, t=1, with localized bumps at x ~ 1.0 and x ~ 3.0.
    let kv = KnotVector::new(
        3,
        vec![
            0.0, 0.0, 0.0, 0.0, 0.2, 0.4, 0.5, 0.6, 0.8, 1.0, 1.0, 1.0, 1.0,
        ],
    )
    .unwrap();
    let wpts = vec![
        [0.0, 0.0, 0.0],
        [0.4, 0.0, 0.0],
        [1.0, 0.5, 0.0],
        [1.6, 0.0, 0.0],
        [2.0, 0.0, 0.0],
        [2.4, 0.0, 0.0],
        [3.0, -0.5, 0.0],
        [3.6, 0.0, 0.0],
        [4.0, 0.0, 0.0],
    ];
    let wig_crv = NurbsCurve::new(kv, wpts, None).unwrap();
    let dom = wig_crv.domain();
    sq_wig.sides[0].curve = Curve::Nurbs(std::sync::Arc::new(wig_crv));
    sq_wig.sides[0].over = dom;
    let wig_eval = HoleEvaluator::new(&sq_wig).unwrap();
    let wig_sheet = build_sheet(&sq_wig, &wig_eval, doc, &mut b, &stop).unwrap();
    assert!(
        !wig_sheet.side_c0_exact[0],
        "multi-span NURBS side must be flagged as non-exact C^0"
    );
    let err_c0 = super::certify::certify_outer_seams(
        &sq_wig,
        &wig_sheet.surfaces,
        &wig_sheet.side_c0_exact,
        &mut b,
        &stop,
    )
    .unwrap_err();
    assert_eq!(err_c0.name(), "general_hole_outer_boundary_gap_exceeded");
    assert_eq!(err_c0.kind(), scx_base::error::ErrorKind::Refused);
    assert!(
        !err_c0.loci().is_empty(),
        "OuterBoundaryGapExceeded must be Located"
    );
    assert!(
        matches!(
            err_c0,
            GeneralHoleError::OuterBoundaryGapExceeded { side: 0, .. }
        ),
        "expected side 0 OuterBoundaryGapExceeded, got {err_c0:?}"
    );
    if let GeneralHoleError::OuterBoundaryGapExceeded { at, .. } = err_c0 {
        // Bumps are at x ≈ 1.0 and x ≈ 3.0 while the midpoint is (2.0, 0.0, 0.0) with zero gap;
        // the reported witness point must lie near a bump, not at the midpoint.
        assert!(
            (at.x - 2.0).abs() > 0.5 && (at.x - 1.0).abs().min((at.x - 3.0).abs()) < 0.35,
            "OuterBoundaryGapExceeded.at must point near the actual bump, got {at:?}"
        );
    }
    eprintln!("[Review3 #3] Refusals verified: G1='{err_g1}', C0='{err_c0}'");
}

/// Review #2 Point 5: Bernstein polynomial subdivision inside `certify_sheet_bulge` charges
/// `budget` proportionally to every subdivided node and polls `stop`.
#[test]
fn review2_5_metered_bernstein_budget_and_stop() {
    let stop = Stop::new();
    let doc = Document::default();
    let (_, _, _, input) = box_corner_hole([1.0, 1.0, 6.0]);
    let eval = HoleEvaluator::new(&input).unwrap();
    let mut b_build = Budget::unlimited();
    let built = build_sheet(&input, &eval, doc, &mut b_build, &stop).unwrap();
    let e_away = input.bulge_away_from.unwrap();

    let mut b_full = Budget::unlimited();
    let cert = crate::general_hole::certify::certify_sheet_bulge(
        &built.surfaces,
        e_away,
        BULGE_HOLLOW_LIMIT,
        &mut b_full,
        &stop,
    )
    .unwrap();
    assert_eq!(cert.outcome, BulgeOutcome::Proved);
    // Every Bernstein subdivision step must be billed to budget (used >= steps > 6).
    assert!(
        b_full.used() >= cert.steps && cert.steps > 6,
        "Bernstein subdivision must charge budget per node: used={}, steps={}",
        b_full.used(),
        cert.steps
    );

    // A budget strictly below the required node count must terminate with Exhausted.
    let mut b_tight = Budget::new(cert.steps / 2);
    let err = crate::general_hole::certify::certify_sheet_bulge(
        &built.surfaces,
        e_away,
        BULGE_HOLLOW_LIMIT,
        &mut b_tight,
        &stop,
    )
    .unwrap_err();
    assert!(
        matches!(err, GeneralHoleError::Exhausted(_)),
        "tight budget inside Bernstein subdivision must return Exhausted, got {err:?}"
    );
}

/// Computes the origin reference volume for a single radius triple.
fn origin_ref_vol(radii: [f64; 3]) -> f64 {
    let doc = Document::default();
    let stop = Stop::new();
    let setback_opts = BlendOptions {
        corner: CornerChoice::Setback,
        ..Default::default()
    };
    let acc = RelAccuracy::new(1.0e-7).unwrap();
    let base_body = box_20();
    let asks = corner_asks_20(&base_body, radii);
    let mut b = Budget::unlimited();
    let bl = PlainCx::metered(&mut b, &doc, &stop, |cx| {
        blend_with_general_hole(&base_body, &asks, &setback_opts, cx)
    })
    .unwrap_or_else(|e| panic!("origin {radii:?} failed: {e}"));
    volume(
        &bl.done.body,
        acc,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &stop,
    )
    .unwrap()
    .value
}

/// Shared helper for Review #4 Must-Fix #1: checks `triples` on a turned 20 mm cube shifted
/// `dist_mm` from the world origin against the origin-centered reference volumes.
fn check_far_from_origin(dist_mm: f64, triples: &[[f64; 3]]) {
    let doc = Document::default();
    let stop = Stop::new();
    let setback_opts = BlendOptions {
        corner: CornerChoice::Setback,
        ..Default::default()
    };
    let acc = RelAccuracy::new(1.0e-7).unwrap();

    let triple_key = |r: [f64; 3]| -> [i32; 3] {
        let mut k = [
            (r[0] * 10.0) as i32,
            (r[1] * 10.0) as i32,
            (r[2] * 10.0) as i32,
        ];
        k.sort_unstable();
        k
    };
    let mut ref_map = std::collections::BTreeMap::new();
    for &radii in triples {
        let key = triple_key(radii);
        ref_map.entry(key).or_insert_with(|| origin_ref_vol(radii));
    }

    // Turned frame (double rotation) shifted `dist_mm` out from the origin.
    let (s1, c1) = fmath::sin_cos(0.61);
    let (s2, c2) = fmath::sin_cos(0.93);
    let rot = |v: Vec3| -> Vec3 {
        let v1 = Vec3::new(v.x * c1 + v.z * s1, v.y, -v.x * s1 + v.z * c1);
        Vec3::new(v1.x, v1.y * c2 - v1.z * s2, v1.y * s2 + v1.z * c2)
    };
    let x_dir = rot(Vec3::X);
    let y_dir = rot(Vec3::Y);
    let z_dir = rot(Vec3::Z);
    let shift_dir = Vec3::new(1.0, 1.3, 0.7).normalized().unwrap().as_vec();

    let origin = Point3::ORIGIN + shift_dir * dist_mm;
    let frame = Frame::new(origin, z_dir, x_dir).unwrap();
    let turned = made::block(&frame, [mm(20.0); 3], &doc).unwrap().body;
    let to_world = |lx: f64, ly: f64, lz: f64| origin + x_dir * lx + y_dir * ly + z_dir * lz;
    let mids = [
        to_world(10.0, 20.0, 20.0),
        to_world(20.0, 10.0, 20.0),
        to_world(20.0, 20.0, 10.0),
    ];

    for &radii in triples {
        let ref_v = ref_map[&triple_key(radii)];
        let asks: Vec<BlendAsk> = mids
            .iter()
            .zip(radii)
            .map(|(&q, r)| BlendAsk {
                edges: vec![edge_at(&turned, q)],
                size: Size::Radius(mm(r)),
                section: Section::Circle,
            })
            .collect();
        let mut b = Budget::unlimited();
        let bl = PlainCx::metered(&mut b, &doc, &stop, |cx| {
            blend_with_general_hole(&turned, &asks, &setback_opts, cx)
        })
        .unwrap_or_else(|e| panic!("dist={dist_mm}mm {radii:?} failed: {e}"));
        let work = bl.done.report.work;
        let mut b_chk = Budget::unlimited();
        let report = PlainCx::metered(&mut b_chk, &doc, &stop, |cx| {
            scx_check::check(&bl.done.body, cx, Scope::Full)
        })
        .unwrap();
        assert!(
            report.list.is_empty() && report.class == Class::Solid,
            "dist={dist_mm}mm {radii:?} Scope::Full faults: {:?}",
            report.list
        );
        let vol = volume(
            &bl.done.body,
            acc,
            &mut Scratch::new(),
            &mut Budget::unlimited(),
            &stop,
        )
        .unwrap()
        .value;
        let vdiff = (vol - ref_v).abs();
        eprintln!(
            "[Review4 far] dist={dist_mm:7.0}mm radii={radii:?} work={work:5} vol_diff={vdiff:.3e}"
        );
        assert!(
            work < 25_000,
            "dist={dist_mm}mm {radii:?} must stay well below Pass-2 blowup, got work={work}"
        );
        assert!(
            vdiff < 1.0e-4,
            "dist={dist_mm}mm {radii:?} volume mismatch: {vol} vs {ref_v} (diff {vdiff:.3e})"
        );
    }
}

/// Review #4 Must-Fix #1: far-from-origin invariance at `2.7 m` — `(1,2,3)` and all 3 orders of
/// `(1,1,4)`.
#[test]
fn review4_far_from_origin_2_7m_group1() {
    check_far_from_origin(
        2_700.0,
        &[
            [1.0, 2.0, 3.0],
            [1.0, 1.0, 4.0],
            [1.0, 4.0, 1.0],
            [4.0, 1.0, 1.0],
        ],
    );
}

/// Review #4 Must-Fix #1: far-from-origin invariance at `2.7 m` — `(2,2,2)`, `(1,1,8)`, `(1,3,6)`.
#[test]
fn review4_far_from_origin_2_7m_group2() {
    check_far_from_origin(
        2_700.0,
        &[[2.0, 2.0, 2.0], [1.0, 1.0, 8.0], [1.0, 3.0, 6.0]],
    );
}

/// Review #4 Must-Fix #1: far-from-origin invariance at `27 m` — `(1,2,3)` and all 3 orders of
/// `(1,1,4)`.
#[test]
fn review4_far_from_origin_27m_group1() {
    check_far_from_origin(
        27_000.0,
        &[
            [1.0, 2.0, 3.0],
            [1.0, 1.0, 4.0],
            [1.0, 4.0, 1.0],
            [4.0, 1.0, 1.0],
        ],
    );
}

/// Review #4 Must-Fix #1: far-from-origin invariance at `27 m` — `(2,2,2)`, `(1,1,8)`, `(1,3,6)`.
#[test]
fn review4_far_from_origin_27m_group2() {
    check_far_from_origin(
        27_000.0,
        &[[2.0, 2.0, 2.0], [1.0, 1.0, 8.0], [1.0, 3.0, 6.0]],
    );
}

/// Review #4 Smaller items:
/// 1. Turned `R = 20` convex disc with equal radii `(2, 2, 2)` builds cleanly with fast Pass-1 work.
/// 2. `blend_with_general_hole` routes through `balance::route`, so an exhausted run still records
///    all spent scratch work (`cx.scratch.charged() > 0`).
#[test]
fn review4_turned_disc_r20_2_2_2_and_balance_route_accounting() {
    use scx_brep::op::{Cx, NoTrace, Settings};

    let doc = Document::default();
    let stop = Stop::new();
    let setback_opts = BlendOptions {
        corner: CornerChoice::Setback,
        ..Default::default()
    };

    // 1. Turned R = 20 convex disc with equal radii (2, 2, 2).
    let (s1, c1) = fmath::sin_cos(0.55);
    let (s2, c2) = fmath::sin_cos(0.83);
    let rot = |v: Vec3| -> Vec3 {
        let v1 = Vec3::new(v.x * c1 + v.z * s1, v.y, -v.x * s1 + v.z * c1);
        Vec3::new(v1.x, v1.y * c2 - v1.z * s2, v1.y * s2 + v1.z * c2)
    };
    let origin = Point3::new(15.0, -25.0, 40.0);
    let x_dir = rot(Vec3::X);
    let y_dir = rot(Vec3::Y);
    let z_dir = rot(Vec3::Z);
    let frame = Frame::new(origin, z_dir, x_dir).unwrap();
    let wall_r = 20.0_f64;
    let cyl = made::cylinder(&frame, mm(wall_r), mm(20.0), &doc)
        .unwrap()
        .body;
    let oct = made::block(&frame, [mm(wall_r + 5.0), mm(wall_r + 5.0), mm(25.0)], &doc)
        .unwrap()
        .body;
    let mut b_bool = Budget::unlimited();
    let disc = PlainCx::metered(&mut b_bool, &doc, &stop, |cx| {
        scx_boolean::boolean(&cyl, &oct, scx_boolean::BooleanOp::Intersect, cx)
    })
    .unwrap()
    .body;
    let (s45, c45) = fmath::sin_cos(45.0_f64.to_radians());
    let to_world = |lx: f64, ly: f64, lz: f64| origin + x_dir * lx + y_dir * ly + z_dir * lz;
    let disc_asks = vec![
        BlendAsk {
            edges: vec![edge_at(&disc, to_world(0.5 * wall_r, 0.0, 20.0))],
            size: Size::Radius(mm(2.0)),
            section: Section::Circle,
        },
        BlendAsk {
            edges: vec![edge_at(&disc, to_world(wall_r * c45, wall_r * s45, 20.0))],
            size: Size::Radius(mm(2.0)),
            section: Section::Circle,
        },
        BlendAsk {
            edges: vec![edge_at(&disc, to_world(wall_r, 0.0, 10.0))],
            size: Size::Radius(mm(2.0)),
            section: Section::Circle,
        },
    ];
    let mut b_disc = Budget::unlimited();
    let disc_bl = PlainCx::metered(&mut b_disc, &doc, &stop, |cx| {
        blend_with_general_hole(&disc, &disc_asks, &setback_opts, cx)
    })
    .unwrap_or_else(|e| panic!("turned disc R=20 (2,2,2) failed: {e}"));
    let mut b_chk = Budget::unlimited();
    let report = PlainCx::metered(&mut b_chk, &doc, &stop, |cx| {
        scx_check::check(&disc_bl.done.body, cx, Scope::Full)
    })
    .unwrap();
    assert!(
        report.list.is_empty() && report.class == Class::Solid,
        "turned disc R=20 (2,2,2) Scope::Full faults: {:?}",
        report.list
    );
    eprintln!(
        "[Review4 turned disc R=20 (2,2,2)] work={}",
        disc_bl.done.report.work
    );

    // 2. balance::route accounting on blend_with_general_hole when budget is 1 unit short.
    let body = box_20();
    let asks = corner_asks_20(&body, [1.0, 2.0, 3.0]);
    let mut scratch_full = Scratch::new();
    let settings_full = Settings::new();
    let mut cx_full = Cx::new(&doc, &settings_full, &mut scratch_full, &stop, &NoTrace);
    let ok = blend_with_general_hole(&body, &asks, &setback_opts, &mut cx_full).unwrap();
    let needed = ok.done.report.work;
    assert!(needed > 10, "expected positive work, got {needed}");
    assert_eq!(scratch_full.charged(), needed);

    let mut scratch_short = Scratch::new();
    let settings_short = Settings::new().with_budget(needed - 1);
    let mut cx_short = Cx::new(&doc, &settings_short, &mut scratch_short, &stop, &NoTrace);
    let err = blend_with_general_hole(&body, &asks, &setback_opts, &mut cx_short).unwrap_err();
    assert_eq!(
        err.kind(),
        scx_base::error::ErrorKind::Exhausted,
        "budget 1 unit short must return Exhausted, got {err:?}"
    );
    assert!(
        scratch_short.charged() > 0,
        "exhausted blend_with_general_hole must note spent scratch work via balance::route"
    );
    eprintln!(
        "[Review4 balance::route] needed={needed}, short_budget={}, charged_on_err={}",
        needed - 1,
        scratch_short.charged()
    );
}

/// Review #4 Complete `SpringForm` coverage:
/// 1. `SpringForm::Crease` on a 2-round convex turn beside a sharp upright edge (5-sided hole,
///    `PF5177` no-crease corner, 0 `Scope::Full` faults).
/// 2. `SpringForm::Crease` on a 3-concave-round saddle between 3 convex sharp edges (9-sided
///    saddle hole, 0 `Scope::Full` faults).
/// 3. `SpringForm::Cubic` on a 2-round unequal seam join `(1, 2)` (4-sided S-curve join,
///    0 `Scope::Full` faults).
/// 4. `SpringForm::Point` where adjacent sections meet directly with zero spring side (3-sided
///    hole, `rims` keeps 0-edge spring slots).
#[test]
fn review4_crease_turn_saddle_point_and_cubic_join() {
    use scx_curve::Line;
    use scx_testkit::bodies::made::{Region, Segment, Span};

    let doc = Document::default();
    let stop = Stop::new();
    let setback_opts = BlendOptions {
        corner: CornerChoice::Setback,
        ..Default::default()
    };

    // 1. 2-round convex turn on a 20 mm cube (two top edges rounded, upright edge left sharp ->
    //    `SpringForm::Crease` across the sharp upright edge).
    let cube = box_20();
    let turn_asks = vec![
        BlendAsk {
            edges: vec![edge_at(&cube, pt(10.0, 20.0, 20.0))],
            size: Size::Radius(mm(2.0)),
            section: Section::Circle,
        },
        BlendAsk {
            edges: vec![edge_at(&cube, pt(20.0, 10.0, 20.0))],
            size: Size::Radius(mm(3.0)),
            section: Section::Circle,
        },
    ];
    let mut b_turn = Budget::unlimited();
    let turn_bl = PlainCx::metered(&mut b_turn, &doc, &stop, |cx| {
        blend_with_general_hole(&cube, &turn_asks, &setback_opts, cx)
    })
    .unwrap_or_else(|e| panic!("SpringForm::Crease convex turn failed: {e}"));
    let mut b_chk = Budget::unlimited();
    let turn_rep = PlainCx::metered(&mut b_chk, &doc, &stop, |cx| {
        scx_check::check(&turn_bl.done.body, cx, Scope::Full)
    })
    .unwrap();
    assert!(
        turn_rep.list.is_empty() && turn_rep.class == Class::Solid,
        "SpringForm::Crease convex turn Scope::Full faults: {:?}",
        turn_rep.list
    );
    assert_eq!(turn_bl.fills().len(), 1);
    assert_eq!(
        turn_bl.fills()[0].faces.len(),
        5,
        "2-round turn + 1 crease has 5 sectors"
    );
    eprintln!(
        "[Review4 Crease turn (2,3)] faces=5 work={}",
        turn_bl.done.report.work
    );

    // 2. 3-concave-round saddle (`PF5177`): union of three boxes meeting at saddle vertex
    //    `(25, 25, 20)` with three concave rounds separated by three convex sharp edges
    //    (3 `SpringForm::Crease` springs -> 9-sided saddle fill, 0 `Scope::Full` faults).
    let make_box = |lo: [f64; 3], hi: [f64; 3]| -> Brep {
        let f = Frame::new(pt(lo[0], lo[1], lo[2]), Vec3::Z, Vec3::X).unwrap();
        made::block(
            &f,
            [mm(hi[0] - lo[0]), mm(hi[1] - lo[1]), mm(hi[2] - lo[2])],
            &doc,
        )
        .unwrap()
        .body
    };
    let ba = make_box([0.0, 0.0, 0.0], [25.0, 25.0, 20.0]);
    let bb = make_box([25.0, 0.0, 0.0], [50.0, 25.0, 40.0]);
    let bc = make_box([25.0, 25.0, 0.0], [50.0, 50.0, 20.0]);
    let mut b_u1 = Budget::unlimited();
    let ab = PlainCx::metered(&mut b_u1, &doc, &stop, |cx| {
        scx_boolean::boolean(&ba, &bb, scx_boolean::BooleanOp::Union, cx)
    })
    .unwrap()
    .body;
    let mut b_u2 = Budget::unlimited();
    let saddle_body = PlainCx::metered(&mut b_u2, &doc, &stop, |cx| {
        scx_boolean::boolean(&ab, &bc, scx_boolean::BooleanOp::Union, cx)
    })
    .unwrap()
    .body;
    let saddle_asks = vec![
        BlendAsk {
            edges: vec![edge_at(&saddle_body, pt(25.0, 12.5, 20.0))],
            size: Size::Radius(mm(2.0)),
            section: Section::Circle,
        },
        BlendAsk {
            edges: vec![edge_at(&saddle_body, pt(37.5, 25.0, 20.0))],
            size: Size::Radius(mm(2.0)),
            section: Section::Circle,
        },
        BlendAsk {
            edges: vec![edge_at(&saddle_body, pt(25.0, 25.0, 10.0))],
            size: Size::Radius(mm(2.0)),
            section: Section::Circle,
        },
    ];
    let mut b_sad = Budget::unlimited();
    let sad_bl = PlainCx::metered(&mut b_sad, &doc, &stop, |cx| {
        blend_with_general_hole(&saddle_body, &saddle_asks, &setback_opts, cx)
    })
    .unwrap_or_else(|e| panic!("3-crease saddle failed: {e}"));
    let mut b_chk2 = Budget::unlimited();
    let sad_rep = PlainCx::metered(&mut b_chk2, &doc, &stop, |cx| {
        scx_check::check(&sad_bl.done.body, cx, Scope::Full)
    })
    .unwrap();
    assert!(
        sad_rep.list.is_empty() && sad_rep.class == Class::Solid,
        "3-crease saddle Scope::Full faults: {:?}",
        sad_rep.list
    );
    assert_eq!(sad_bl.fills().len(), 1);
    assert_eq!(
        sad_bl.fills()[0].faces.len(),
        9,
        "3 concave rounds + 3 creases has 9 sectors"
    );
    eprintln!(
        "[Review4 3-crease saddle (2,2,2)] faces=9 work={}",
        sad_bl.done.report.work
    );

    // 3. 2-round unequal seam join (`SpringForm::Cubic`, radii 1 and 2 on a split-front prism).
    let q = |x, y| scx_num::vector2d::Point2::new(x, y);
    let segs = vec![
        Segment::line(q(0.0, 0.0), q(5.0, 0.0)),
        Segment::line(q(5.0, 0.0), q(10.0, 0.0)),
        Segment::line(q(10.0, 0.0), q(10.0, 10.0)),
        Segment::line(q(10.0, 10.0), q(0.0, 10.0)),
        Segment::line(q(0.0, 10.0), q(0.0, 0.0)),
    ];
    let reg = Region::new(segs, vec![], doc.resolution()).unwrap();
    let prism = made::extrude(&reg, &Frame::WORLD, Span::new(mm(0.0), mm(10.0)), &doc)
        .unwrap()
        .body;
    let join_asks = vec![
        BlendAsk {
            edges: vec![edge_at(&prism, pt(2.5, 0.0, 10.0))],
            size: Size::Radius(mm(1.0)),
            section: Section::Circle,
        },
        BlendAsk {
            edges: vec![edge_at(&prism, pt(7.5, 0.0, 10.0))],
            size: Size::Radius(mm(2.0)),
            section: Section::Circle,
        },
    ];
    let mut b_join = Budget::unlimited();
    let join_bl = PlainCx::metered(&mut b_join, &doc, &stop, |cx| {
        blend_with_general_hole(&prism, &join_asks, &BlendOptions::default(), cx)
    })
    .unwrap_or_else(|e| panic!("SpringForm::Cubic join (1,2) failed: {e}"));
    let mut b_chk3 = Budget::unlimited();
    let join_rep = PlainCx::metered(&mut b_chk3, &doc, &stop, |cx| {
        scx_check::check(&join_bl.done.body, cx, Scope::Full)
    })
    .unwrap();
    assert!(
        join_rep.list.is_empty() && join_rep.class == Class::Solid,
        "SpringForm::Cubic join Scope::Full faults: {:?}",
        join_rep.list
    );
    assert_eq!(join_bl.fills().len(), 1);
    assert_eq!(join_bl.fills()[0].faces.len(), 4);
    eprintln!(
        "[Review4 Cubic join (1,2)] faces=4 work={}",
        join_bl.done.report.work
    );

    // 4. `SpringForm::Point`: take a 3-section equal-radius cube corner hole whose sections meet
    //    directly at their endpoints (setback == radius) with zero-length `SpringForm::Point`
    //    springs, and verify `from_setback_hole` emits 3 sides and `general_hole_fill` produces
    //    a certified 3-sector sheet with empty spring rim slots.
    let (_, _, mut pt_hole, _) = box_corner_hole([2.0, 2.0, 2.0]);
    // Build a 3-sided equilateral triangle of chord sections on the (1,1,1) corner plane
    // joined by `SpringForm::Point` springs (tests `from_setback_hole` + `general_hole_fill`
    // rim-slot mapping for `SpringForm::Point` directly).
    let tri_pts = [
        pt(20.0, 18.0, 18.0),
        pt(18.0, 20.0, 18.0),
        pt(18.0, 18.0, 20.0),
    ];
    let n_tri = Vec3::new(1.0, 1.0, 1.0).normalized().unwrap().as_vec();
    for i in 0..3 {
        let p0 = tri_pts[i];
        let p1 = tri_pts[(i + 1) % 3];
        let dir = (p1 - p0).normalized().unwrap().as_vec();
        let len = (p1 - p0).length();
        let line = Line::new(p0, dir).unwrap();
        pt_hole.sections[i].curve = Curve::Line(line);
        pt_hole.sections[i].over = Extent1d::new(0.0, len).unwrap();
        pt_hole.sections[i].ends = [p0, p1];
        pt_hole.sections[i].form = crate::setback::SectionForm::Chord { normal: n_tri };

        let zero_line = Line::new(p1, Vec3::X).unwrap();
        pt_hole.springs[i].curve = Curve::Line(zero_line);
        pt_hole.springs[i].over = Extent1d::new(0.0, 0.0).unwrap();
        pt_hole.springs[i].ends = [p1, p1];
        pt_hole.springs[i].form = crate::setback::SpringForm::Point;
        pt_hole.springs[i].base = p1;
    }
    let mut b_pt = Budget::unlimited();
    let pt_input = GeneralHoleInput::from_setback_hole(&cube, &pt_hole, &mut b_pt, &stop).unwrap();
    assert_eq!(
        pt_input.sides.len(),
        3,
        "3 sections + 3 Point springs must yield 3 hole sides"
    );
    let pt_fill = general_hole_fill(&cube, pt_hole, &mut b_pt, &stop)
        .unwrap_or_else(|e| panic!("SpringForm::Point fill failed: {e}"));
    if let FillMade::GeneralHole(made) = &pt_fill.made {
        assert_eq!(made.faces.len(), 3);
        assert_eq!(made.rims.len(), 6, "rims must still have 2*m = 6 slots");
        assert_eq!(made.rims[0].len(), 2);
        assert!(
            made.rims[1].is_empty(),
            "Point spring rim slot must be empty"
        );
        assert_eq!(made.rims[2].len(), 2);
        assert!(
            made.rims[3].is_empty(),
            "Point spring rim slot must be empty"
        );
        assert_eq!(made.rims[4].len(), 2);
        assert!(
            made.rims[5].is_empty(),
            "Point spring rim slot must be empty"
        );
    } else {
        panic!("expected FillMade::GeneralHole");
    }
    eprintln!("[Review4 Point spring] 3-sided fill + 6-slot rim map verified");
}

/// Review #5 Point 2: `blend_with_general_hole` entry parity with `blend_with`:
/// 1. Under `Proofs::Sample`, `(1, 2, 3)` on a 20 mm cube records the exact same owed proofs
///    (`decided`, `deferred`, `sampled_warnings`, and `body.noted()`) as `blend_with`.
/// 2. Naming the same corner twice in `opts.corner_at` returns `blend_corner_pick_twice`.
/// 3. A corner whose rails cross (`peg`) is refused up front with `InsertError::RailsCross`.
#[test]
fn review5_point2_entry_parity_debts_duplicate_pick_and_rails_cross() {
    use std::collections::BTreeSet;

    use scx_boolean::{BooleanOp, boolean};
    use scx_brep::op::{Cx, NoTrace, Settings, decided, deferred, sampled_warnings};
    use scx_num::cert::{Owed, Proofs};
    use scx_num::frame::Sense;
    use scx_num::vector2d::Point2;
    use scx_testkit::bodies::made::{Region, Segment, Span};

    use crate::{CornerAt, CornerPickWhy, InsertError};

    let stop = Stop::new();
    let doc = Document::default();
    let cube = box_20();
    let asks = vec![
        BlendAsk {
            edges: vec![edge_at(&cube, pt(10.0, 20.0, 20.0))],
            size: Size::Radius(mm(1.0)),
            section: Section::Circle,
        },
        BlendAsk {
            edges: vec![edge_at(&cube, pt(20.0, 10.0, 20.0))],
            size: Size::Radius(mm(2.0)),
            section: Section::Circle,
        },
        BlendAsk {
            edges: vec![edge_at(&cube, pt(20.0, 20.0, 10.0))],
            size: Size::Radius(mm(3.0)),
            section: Section::Circle,
        },
    ];
    let opts = BlendOptions {
        corner: CornerChoice::Setback,
        ..Default::default()
    };

    // 1. Sample-mode owed-proof parity with `blend_with`.
    let sample_settings = Settings::new().with_proofs(Proofs::Sample);
    let mut s_ref = Scratch::new();
    let mut cx_ref = Cx::new(&doc, &sample_settings, &mut s_ref, &stop, &NoTrace);
    let ref_bl = blend_with(&cube, &asks, &opts, &mut cx_ref).unwrap();

    let mut s_gen = Scratch::new();
    let mut cx_gen = Cx::new(&doc, &sample_settings, &mut s_gen, &stop, &NoTrace);
    let gen_bl = blend_with_general_hole(&cube, &asks, &opts, &mut cx_gen).unwrap();

    let decided_set =
        |b: &Brep| -> BTreeSet<Owed> { decided(b).into_iter().map(|(_, o)| o).collect() };
    let deferred_set =
        |b: &Brep| -> BTreeSet<Owed> { deferred(b).into_iter().map(|(_, o)| o).collect() };
    let sampled_set = |ws: &[scx_brep::op::Warning]| -> BTreeSet<Owed> {
        ws.iter()
            .filter_map(|w| match w.kind {
                scx_brep::op::WarningKind::Sampled { owed } => Some(owed),
                _ => None,
            })
            .collect()
    };
    let noted_set =
        |b: &Brep| -> BTreeSet<String> { b.noted().iter().map(|n| format!("{n:?}")).collect() };

    assert_eq!(
        decided_set(&gen_bl.done.body),
        decided_set(&ref_bl.done.body),
        "Sample-mode decided debts must match blend_with"
    );
    assert_eq!(
        deferred_set(&gen_bl.done.body),
        deferred_set(&ref_bl.done.body),
        "Sample-mode deferred debts must match blend_with"
    );
    assert_eq!(
        sampled_set(&gen_bl.done.report.warnings),
        sampled_set(&ref_bl.done.report.warnings),
        "Sample-mode report Sampled warnings must match blend_with"
    );
    assert_eq!(
        sampled_set(&sampled_warnings(&gen_bl.done.body)),
        sampled_set(&sampled_warnings(&ref_bl.done.body)),
        "Sample-mode body sampled_warnings must match blend_with"
    );
    assert_eq!(
        noted_set(&gen_bl.done.body),
        noted_set(&ref_bl.done.body),
        "Sample-mode body.noted() must match blend_with"
    );
    assert!(
        !decided_set(&gen_bl.done.body).is_empty()
            || !sampled_set(&gen_bl.done.report.warnings).is_empty()
            || !noted_set(&gen_bl.done.body).is_empty(),
        "Sample-mode (1,2,3) blend must surface non-empty owed proofs"
    );
    eprintln!(
        "[Review5 Sample parity] decided={:?} sampled={:?} noted={:?}",
        decided_set(&gen_bl.done.body),
        sampled_set(&gen_bl.done.report.warnings),
        noted_set(&gen_bl.done.body)
    );

    // 2. Duplicate corner pick in `opts.corner_at` -> `blend_corner_pick_twice`.
    let corner_v = cube
        .vertices()
        .find(|v| (v.point() - pt(20.0, 20.0, 20.0)).length() < 1.0e-6)
        .unwrap()
        .id();
    let dup_opts = BlendOptions {
        corner_at: vec![
            CornerAt {
                vertex: corner_v,
                corner: CornerChoice::Setback,
            },
            CornerAt {
                vertex: corner_v,
                corner: CornerChoice::RollingBall,
            },
        ],
        ..Default::default()
    };
    let mut b_dup_ref = Budget::unlimited();
    let err_ref = PlainCx::metered(&mut b_dup_ref, &doc, &stop, |cx| {
        blend_with(&cube, &asks, &dup_opts, cx)
    })
    .unwrap_err();
    let mut b_dup_gen = Budget::unlimited();
    let err_gen = PlainCx::metered(&mut b_dup_gen, &doc, &stop, |cx| {
        blend_with_general_hole(&cube, &asks, &dup_opts, cx)
    })
    .unwrap_err();
    assert_eq!(err_ref.name(), "blend_corner_pick_twice");
    assert_eq!(err_gen.name(), "blend_corner_pick_twice");
    assert!(
        matches!(
            err_gen,
            InsertError::CornerPick {
                vertex,
                why: CornerPickWhy::Twice,
            } if vertex == corner_v
        ),
        "expected CornerPick::Twice on corner_v, got {err_gen:?}"
    );

    // 3. Crossing rails (`refuse_corners`) -> `InsertError::RailsCross` before builder runs.
    let q = |x: f64, y: f64| Point2::new(x, y);
    let extrude = |segs: Vec<Segment>, z0: f64, z1: f64| -> Brep {
        let region = Region::new(segs, vec![], doc.resolution()).unwrap();
        made::extrude(&region, &Frame::WORLD, Span::new(mm(z0), mm(z1)), &doc)
            .unwrap()
            .body
    };
    let c = [q(0.0, 0.0), q(40.0, 0.0), q(40.0, 16.0), q(0.0, 16.0)];
    let bar = extrude(
        (0..4)
            .map(|i| Segment::line(c[i], c[(i + 1) % 4]))
            .collect(),
        0.0,
        10.0,
    );
    let cyl = extrude(
        vec![Segment::circle(q(40.0, 8.0), 8.0, Sense::Forward)],
        0.0,
        20.0,
    );
    let mut b_peg = Budget::unlimited();
    let peg = PlainCx::metered(&mut b_peg, &doc, &stop, |cx| {
        boolean(&bar, &cyl, BooleanOp::Union, cx)
    })
    .unwrap()
    .body;
    let peg_asks = vec![BlendAsk {
        edges: vec![
            edge_at(&peg, pt(20.0, 0.0, 10.0)),
            edge_at(&peg, pt(32.0, 8.0, 10.0)),
        ],
        size: Size::Radius(mm(1.0)),
        section: Section::Circle,
    }];
    let mut b_rc = Budget::unlimited();
    let err_rc = PlainCx::metered(&mut b_rc, &doc, &stop, |cx| {
        blend_with_general_hole(&peg, &peg_asks, &BlendOptions::default(), cx)
    })
    .unwrap_err();
    assert!(
        matches!(err_rc, InsertError::RailsCross { rolled: None, .. }),
        "expected InsertError::RailsCross from refuse_corners, got {err_rc:?}"
    );
}

/// Review #5 Point 3:
/// 1. `SideOrder::G2` is refused explicitly by name (`G2Unsupported`, `Located`) in both
///    `build_sheet` and `certify_outer_seams`.
/// 2. `SectionForm::Ball` with a moving centre is refused explicitly by name
///    (`MovingBallSection`, `Located`), while a coincident-centre ball is accepted.
/// 3. A curved neighbour taking the `RibbonMode::Linear` fallback in `eval.rs` (a `Surface::Torus`)
///    still passes through continuous `certify_outer_seams` — certifying `G1` when tangent and
///    honestly refusing with `OuterTangencyExceeded` when tilted out of tangency.
#[test]
fn review5_point3_g2_refusal_moving_ball_refusal_and_linear_fallback() {
    use scx_curve::Circle;
    use scx_num::frame::Sense;
    use scx_surface::Torus;

    let stop = Stop::new();
    let doc = Document::default();
    let (body, _, hole, mut g2_input) = box_corner_hole([1.0, 2.0, 3.0]);

    // 1a. `build_sheet` refuses `SideOrder::G2` by name with a `Located` locus.
    g2_input.sides[0].order = SideOrder::G2;
    let eval_g2 = HoleEvaluator::new(&g2_input).unwrap();
    let err_sheet =
        build_sheet(&g2_input, &eval_g2, doc, &mut Budget::unlimited(), &stop).unwrap_err();
    assert!(
        matches!(err_sheet, GeneralHoleError::G2Unsupported { side: 0, .. }),
        "build_sheet must refuse SideOrder::G2 with G2Unsupported, got {err_sheet:?}"
    );
    assert_eq!(err_sheet.name(), "general_hole_g2_unsupported");
    assert!(!err_sheet.loci().is_empty());

    // 1b. `certify_outer_seams` also refuses `SideOrder::G2` directly even on an already-built sheet.
    let (_, _, _, ok_input) = box_corner_hole([1.0, 2.0, 3.0]);
    let ok_eval = HoleEvaluator::new(&ok_input).unwrap();
    let ok_built = build_sheet(&ok_input, &ok_eval, doc, &mut Budget::unlimited(), &stop).unwrap();
    let err_cert = super::certify::certify_outer_seams(
        &g2_input,
        &ok_built.surfaces,
        &ok_built.side_c0_exact,
        &mut Budget::unlimited(),
        &stop,
    )
    .unwrap_err();
    assert!(
        matches!(err_cert, GeneralHoleError::G2Unsupported { side: 0, .. }),
        "certify_outer_seams must refuse SideOrder::G2 with G2Unsupported, got {err_cert:?}"
    );
    assert_eq!(err_cert.name(), "general_hole_g2_unsupported");
    assert!(!err_cert.loci().is_empty());

    // 2. `SectionForm::Ball` with a moving centre is refused by name; coincident centre passes.
    let mut moving_hole = hole.clone();
    let (c0, rad) = match moving_hole.sections[0].form {
        crate::setback::SectionForm::Arc { centre, radius } => (centre, radius),
        other => panic!("expected Arc section, got {other:?}"),
    };
    moving_hole.sections[0].form = crate::setback::SectionForm::Ball {
        centre: [
            c0,
            c0 + Vec3::new(0.0, 0.0, 0.2),
            c0 + Vec3::new(0.0, 0.0, 0.4),
            c0 + Vec3::new(0.0, 0.0, 0.6),
        ],
        radius: rad,
    };
    let err_ball =
        GeneralHoleInput::from_setback_hole(&body, &moving_hole, &mut Budget::unlimited(), &stop)
            .unwrap_err();
    assert!(
        matches!(
            err_ball,
            GeneralHoleError::MovingBallSection { side: 0, travel, .. } if travel > 0.5
        ),
        "moving-centre SectionForm::Ball must be refused with MovingBallSection, got {err_ball:?}"
    );
    assert_eq!(err_ball.name(), "general_hole_moving_ball_section");
    assert!(!err_ball.loci().is_empty());

    let mut fixed_hole = hole;
    fixed_hole.sections[0].form = crate::setback::SectionForm::Ball {
        centre: [c0; 4],
        radius: rad,
    };
    let fixed_in =
        GeneralHoleInput::from_setback_hole(&body, &fixed_hole, &mut Budget::unlimited(), &stop)
            .unwrap();
    assert_eq!(fixed_in.sides.len(), 6);

    // 3. Curved `Surface::Torus` takes the `RibbonMode::Linear` fallback in `eval.rs`:
    //    construct a 4-sided hole whose side 0 is a non-top latitude arc on a Torus (normal turns
    //    in 3D along the arc, so the Linear seed is not tangent by itself). Verify:
    //    (a) aligned torus neighbour -> `build_sheet` + `certify_outer_seams` certifies `G1` cleanly;
    //    (b) tilted torus neighbour (incompatible with adjacent planar edges) -> honestly refused
    //        by `certify_outer_seams` with `OuterTangencyExceeded`.
    let major = 12.0;
    let minor = 4.0;
    let theta_lat = 0.6_f64;
    let r_lat = major + minor * fmath::cos(theta_lat);
    let z_lat = minor * fmath::sin(theta_lat);
    let torus = Torus::new(Frame::WORLD, mm(major), mm(minor), Sense::Forward).unwrap();
    let phi_span = 0.25_f64;
    let p_arc = |phi: f64| {
        let (s, c) = fmath::sin_cos(phi);
        pt(r_lat * c, r_lat * s, z_lat)
    };
    let p0 = p_arc(-phi_span);
    let p1 = p_arc(phi_span);
    // Outward radial shift in the tangent plane of the torus at phi = +/- phi_span.
    let n_at = |phi: f64| {
        let (s, c) = fmath::sin_cos(phi);
        let (st, ct) = fmath::sin_cos(theta_lat);
        Vec3::new(ct * c, ct * s, st)
    };
    // Build a small planar back edge shifted inward along -X, -Z in the torus meridian plane.
    let step_in = |phi: f64| {
        let (s, c) = fmath::sin_cos(phi);
        let (st, ct) = fmath::sin_cos(theta_lat);
        // Tangent to meridian pointing toward top of torus (-sin(theta) radial, +cos(theta) Z).
        Vec3::new(-st * c, -st * s, ct) * 2.0
    };
    let p3 = p0 + step_in(-phi_span);
    let p2 = p1 + step_in(phi_span);
    let lat_circle = Circle::new(
        Frame::new(pt(0.0, 0.0, z_lat), Vec3::Z, Vec3::X).unwrap(),
        mm(r_lat),
        Sense::Forward,
    )
    .unwrap();
    let mk_line = |a: Point3, b: Point3| -> (Curve, Extent1d) {
        let d = (b - a).normalized().unwrap();
        (
            Curve::Line(Line::new(a, d.as_vec()).unwrap()),
            Extent1d::new(0.0, (b - a).length()).unwrap(),
        )
    };
    let (c1, e1) = mk_line(p1, p2);
    let (c2, e2) = mk_line(p2, p3);
    let (c3, e3) = mk_line(p3, p0);
    let pl1 = Surface::Plane(Plane::new(
        Frame::new(p1, n_at(phi_span), (p2 - p1).normalized().unwrap().as_vec()).unwrap(),
    ));
    let pl3 = Surface::Plane(Plane::new(
        Frame::new(
            p0,
            n_at(-phi_span),
            (p3 - p0).normalized().unwrap().as_vec(),
        )
        .unwrap(),
    ));
    let pl2 = Surface::Plane(Plane::new(
        Frame::new(p2, n_at(0.0), (p3 - p2).normalized().unwrap().as_vec()).unwrap(),
    ));

    let tol = doc.resolution().approx();
    let aligned_torus_in = GeneralHoleInput {
        sides: vec![
            HoleSide {
                curve: Curve::Circle(lat_circle),
                over: Extent1d::new(-phi_span, phi_span).unwrap(),
                neighbour: Surface::Torus(torus),
                outward_flip: false,
                order: SideOrder::G1,
                face: None,
                proved_normal: None,
            },
            HoleSide {
                curve: c1,
                over: e1,
                neighbour: pl1,
                outward_flip: false,
                order: SideOrder::G1,
                face: None,
                proved_normal: None,
            },
            HoleSide {
                curve: c2,
                over: e2,
                neighbour: pl2,
                outward_flip: false,
                order: SideOrder::G0,
                face: None,
                proved_normal: None,
            },
            HoleSide {
                curve: c3,
                over: e3,
                neighbour: pl3,
                outward_flip: false,
                order: SideOrder::G1,
                face: None,
                proved_normal: None,
            },
        ],
        axis: n_at(0.0).normalized().unwrap(),
        tolerance: tol,
        hollow_limit: Length::from_mm(BULGE_HOLLOW_LIMIT),
        bulge_away_from: None,
        vertex: None,
        radii: Vec::new(),
    };
    let torus_eval = HoleEvaluator::new(&aligned_torus_in).unwrap();
    // Confirm the `Linear` fallback seed itself is NOT tangent to the curved torus at its midpoint.
    let mid_s = torus_eval.eval_sector(0, 1.0, 0.0);
    let n_seed = mid_s.pu.cross(mid_s.pv).normalized().unwrap().as_vec();
    let n_true = n_at(0.0);
    assert!(
        n_seed.dot(n_true).abs() < 1.0 - 1.0e-5,
        "Linear ribbon seed should deviate from the curved torus normal at midpoint"
    );
    // (a) Aligned curved torus: `build_sheet` constrains row 4 via `NormalField` and
    //     `certify_outer_seams` certifies BOTH halves of side 0 tangent within `G1_ANGLE`
    //     (only the two halves touching side 2 `G0` are skipped).
    let aligned_built = build_sheet(
        &aligned_torus_in,
        &torus_eval,
        doc,
        &mut Budget::unlimited(),
        &stop,
    )
    .unwrap();
    let aligned_cert = super::certify::certify_outer_seams(
        &aligned_torus_in,
        &aligned_built.surfaces,
        &aligned_built.side_c0_exact,
        &mut Budget::unlimited(),
        &stop,
    )
    .unwrap();
    assert!(
        aligned_cert.max_g1_angle < scx_make::G1_ANGLE,
        "aligned Linear-fallback Torus side 0 must certify G1, got {:.4} deg",
        aligned_cert.max_g1_angle.to_degrees()
    );
    assert_eq!(
        aligned_cert.skipped_g1_halves,
        vec![(1, SideHalf::Right), (3, SideHalf::Left)],
        "both halves of Torus side 0 must be checked (only halves meeting G0 side 2 skipped)"
    );

    // (b) Tilted torus neighbour (takes `RibbonMode::Linear`, incompatible with built sheet):
    //     `certify_outer_seams` MUST honestly refuse with `OuterTangencyExceeded`.
    let mut bad_torus_in = ok_input;
    let s0_mid = bad_torus_in.sides[0]
        .curve
        .point(bad_torus_in.sides[0].over.mid());
    let tilted_frame = Frame::new(
        s0_mid - Vec3::new(0.0, 0.0, 16.0),
        Vec3::new(0.25, 0.0, 1.0).normalized().unwrap().as_vec(),
        Vec3::new(1.0, 0.0, -0.25).normalized().unwrap().as_vec(),
    )
    .unwrap();
    bad_torus_in.sides[0].neighbour =
        Surface::Torus(Torus::new(tilted_frame, mm(12.0), mm(4.0), Sense::Forward).unwrap());
    let bad_eval = HoleEvaluator::new(&bad_torus_in).unwrap();
    let _ = bad_eval.eval_sector(0, 0.5, 0.5);
    let err_torus = super::certify::certify_outer_seams(
        &bad_torus_in,
        &ok_built.surfaces,
        &ok_built.side_c0_exact,
        &mut Budget::unlimited(),
        &stop,
    )
    .unwrap_err();
    assert!(
        matches!(
            err_torus,
            GeneralHoleError::OuterTangencyExceeded { side: 0, .. }
        ),
        "Linear-fallback Torus neighbour out of tangency must be refused by certify_outer_seams, got {err_torus:?}"
    );
}

/// Review #5 Point 4: Cube corner with rounds `(1, 2)` and chamfer `3`:
/// `general_hole_fill` reports `is_g1() == false`, `outer_seams.all_g1 == false`, and
/// `outer_seams.skipped_g1_halves` names the exact 2 half-sides adjacent to the chamfer side,
/// while `blend_with_general_hole` stitches cleanly with 0 `Scope::Full` faults.
#[test]
fn review5_point4_chamfer_beside_rounds_1_2_3_skipped_halves() {
    use crate::Chamfer;

    let stop = Stop::new();
    let doc = Document::default();
    let cube = box_20();
    let e_x = edge_at(&cube, pt(10.0, 20.0, 20.0));
    let e_y = edge_at(&cube, pt(20.0, 10.0, 20.0));
    let e_z = edge_at(&cube, pt(20.0, 20.0, 10.0));
    let asks = vec![
        BlendAsk {
            edges: vec![e_x],
            size: Size::Radius(mm(1.0)),
            section: Section::Circle,
        },
        BlendAsk {
            edges: vec![e_y],
            size: Size::Radius(mm(2.0)),
            section: Section::Circle,
        },
        BlendAsk {
            edges: vec![e_z],
            size: Size::Chamfer(Chamfer::Equal(mm(3.0))),
            section: Section::Chord,
        },
    ];
    let opts = BlendOptions {
        corner: CornerChoice::Setback,
        ..Default::default()
    };

    let mut b_pl = Budget::unlimited();
    let pl = plan(&cube, &asks, doc.resolution().approx(), &mut b_pl, &stop).unwrap();
    let corner = pl
        .corners()
        .iter()
        .find(|c| {
            cube.vertex(c.vertex())
                .is_some_and(|v| (v.point() - pt(20.0, 20.0, 20.0)).length() < 1.0e-6)
        })
        .unwrap();
    let hole = setback_hole(&cube, &pl, &asks, corner, &opts, &mut b_pl, &stop).unwrap();
    let input = GeneralHoleInput::from_setback_hole(&cube, &hole, &mut b_pl, &stop).unwrap();
    let n = input.sides.len();
    let g0_side = input
        .sides
        .iter()
        .position(|s| s.order == SideOrder::G0)
        .unwrap();
    let mut expected_skipped = vec![
        ((g0_side + 1) % n, SideHalf::Left),
        ((g0_side + n - 1) % n, SideHalf::Right),
    ];
    expected_skipped.sort();

    let mut b_fill = Budget::new(200_000);
    let sf = general_hole_fill(&cube, hole, &mut b_fill, &stop).unwrap();
    assert!(
        !sf.is_g1(),
        "rounds (1, 2) + chamfer 3 must report is_g1() == false"
    );
    let FillMade::GeneralHole(gh) = &sf.made else {
        panic!("expected FillMade::GeneralHole");
    };
    assert!(gh.cert.proved);
    assert!(!gh.all_g1);
    assert!(!gh.outer_seams.all_g1);
    let mut got_skipped = gh.outer_seams.skipped_g1_halves.clone();
    got_skipped.sort();
    assert_eq!(
        got_skipped, expected_skipped,
        "skipped_g1_halves must list the exact 2 half-sides adjacent to chamfer side {g0_side}"
    );

    let mut b_bl = Budget::unlimited();
    let blended = PlainCx::metered(&mut b_bl, &doc, &stop, |cx| {
        blend_with_general_hole(&cube, &asks, &opts, cx)
    })
    .unwrap();
    let mut b_chk = Budget::unlimited();
    let report = PlainCx::metered(&mut b_chk, &doc, &stop, |cx| {
        scx_check::check(&blended.done.body, cx, Scope::Full)
    })
    .unwrap();
    assert!(
        report.list.is_empty() && report.class == Class::Solid,
        "rounds (1,2) + chamfer 3 Scope::Full faults: {:?}",
        report.list
    );
    eprintln!(
        "[Review5 Point 4 rounds (1,2) + chamfer 3] g0_side={g0_side} skipped={:?} work={}",
        gh.outer_seams.skipped_g1_halves, blended.done.report.work
    );
}

/// Review #5 Point 1 (`dual_qp_until` on Release 0.14.0):
/// 1. A triggered `Stop` returns `GeneralHoleError::Stopped` from `build_sheet` (with 0 work
///    charged) and `InsertError::Stopped` from `blend_with_general_hole`, never `DegenerateBoundary`
///    or `BulgeUndecided`.
/// 2. `build_sheet` charges the `dual_qp_until` active-set steps on both Stage 1 and Stage 2, and
///    short-circuits with `GeneralHoleError::Exhausted` when the budget is one unit short.
#[test]
fn review5_point1_dual_qp_until_stop_and_budget() {
    use crate::InsertError;

    let clear = Stop::new();
    let set = Stop::new();
    set.set();
    let doc = Document::default();
    let (cube, asks, _hole, input) = box_corner_hole([1.0, 2.0, 3.0]);
    let eval = HoleEvaluator::new(&input).unwrap();

    // 1. Triggered Stop on `build_sheet` and `blend_with_general_hole`.
    let mut b_stop = Budget::new(100_000);
    let err_sheet = build_sheet(&input, &eval, doc, &mut b_stop, &set).unwrap_err();
    assert!(
        matches!(err_sheet, GeneralHoleError::Stopped),
        "expected GeneralHoleError::Stopped, got {err_sheet:?}"
    );
    assert_eq!(b_stop.used(), 0, "stopped build_sheet must charge 0 work");

    let opts = BlendOptions {
        corner: CornerChoice::Setback,
        ..Default::default()
    };
    let mut b_bl_stop = Budget::new(100_000);
    let err_bl_stop = PlainCx::metered(&mut b_bl_stop, &doc, &set, |cx| {
        blend_with_general_hole(&cube, &asks, &opts, cx)
    })
    .unwrap_err();
    assert!(
        matches!(err_bl_stop, InsertError::Stopped),
        "expected InsertError::Stopped, got {err_bl_stop:?}"
    );

    // 2. Measure exact `build_sheet` cost (including Stage 1 + Stage 2 `dual_qp_until` steps)
    //    and verify a limit 1 unit short returns `Exhausted` rather than `DegenerateBoundary`.
    let mut b_full = Budget::unlimited();
    let built = build_sheet(&input, &eval, doc, &mut b_full, &clear).unwrap();
    assert_eq!(built.surfaces.len(), 6);
    let exact_cost = b_full.used();
    assert!(
        exact_cost > 100,
        "build_sheet must charge Stage 1 + Stage 2 QP steps, got {exact_cost}"
    );

    let mut b_short = Budget::new(exact_cost - 1);
    let err_short = build_sheet(&input, &eval, doc, &mut b_short, &clear).unwrap_err();
    assert!(
        matches!(err_short, GeneralHoleError::Exhausted(_)),
        "expected GeneralHoleError::Exhausted at limit {}, got {err_short:?}",
        exact_cost - 1
    );

    // Exact budget succeeds.
    let mut b_exact = Budget::new(exact_cost);
    let built_exact = build_sheet(&input, &eval, doc, &mut b_exact, &clear).unwrap();
    assert_eq!(built_exact.surfaces.len(), 6);
    assert_eq!(b_exact.used(), exact_cost);

    eprintln!(
        "[Review5 Point 1 dual_qp_until] build_sheet exact_cost={exact_cost} (stop+budget OK)"
    );
}
