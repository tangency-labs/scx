// Written for solidcorex. Apache-2.0.
#![allow(
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::panic,
    clippy::unnecessary_wraps,
    clippy::needless_pass_by_value
)]

use super::*;
use scx_brep::{
    Document, EdgeGeom, EdgeUse, FaceRecord, LoopRecord, RegionId, ShellRecord, VertexId,
    VertexRecord,
};
use scx_curve::Line;
use scx_num::cert::{Basis, Recorded};
use scx_num::fmath::{exp, sin};
use scx_num::frame::Frame;
use scx_num::units::{Accuracy, Length};
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::fit::{End, least_squares};
use scx_surface::{Plane, Surface, pcurve_of};

fn recorded(mm: f64) -> Option<Arc<Recorded>> {
    Some(Arc::new(Recorded {
        acc: Accuracy::new(Length::from_mm(mm)).unwrap(),
        basis: Basis::Measured,
    }))
}

/// A sheet in `z = 0` bounded by `first` (from `corners[0]` to `corners[1]` over
/// `interval`) and lines back; every accuracy `acc`.
pub(super) fn sheet(first: Curve, interval: Extent1d, corners: &[Point3], acc: f64) -> Brep {
    let frame = Frame::new(Point3::ORIGIN, Vec3::new(0., 0., 1.), Vec3::new(1., 0., 0.)).unwrap();
    sheet_on(
        Surface::Plane(Plane::new(frame)),
        first,
        None,
        interval,
        corners,
        acc,
    )
}

/// The flat bilinear patch `x = u`, `y = v` over `[0, 1]^2`, `z = 0`: a plane on which only
/// iso curves have a closed-form pcurve, so a trim sync there fits the pin's traces.
fn unit_patch() -> Surface {
    use scx_nurbs_surface::{Net, NurbsSurface};
    let lin = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let net = Net::new(
        2,
        2,
        vec![
            [0.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
        ],
    )
    .unwrap();
    Surface::Nurbs(Arc::new(
        NurbsSurface::new(lin(), lin(), net, None).unwrap(),
    ))
}

/// [`sheet`] on `surface`, the first edge's pcurve `first_pc` where given (else
/// [`pcurve_of`]'s).
fn sheet_on(
    surface: Surface,
    first: Curve,
    first_pc: Option<Curve2>,
    interval: Extent1d,
    corners: &[Point3],
    acc: f64,
) -> Brep {
    let mut d = Draft::new();
    let outer = d.add_shell(ShellRecord::new(RegionId::OUTSIDE)).unwrap();
    let vs: Vec<VertexId> = corners
        .iter()
        .map(|&p| {
            let mut r = VertexRecord::new(p);
            r.accuracy = recorded(acc);
            d.add_vertex(r).unwrap()
        })
        .collect();
    let res = Document::default().resolution();
    let n = corners.len();
    let mut uses = Vec::new();
    for k in 0..n {
        let (a, b) = (k, (k + 1) % n);
        let (curve, over) = if k == 0 {
            (first.clone(), interval)
        } else {
            let line = Line::new(corners[a], corners[b] - corners[a]).unwrap();
            (Curve::Line(line), Extent1d::new(0.0, 1.0).unwrap())
        };
        let mut g = EdgeGeom::new(
            EdgeShape::Curve {
                curve: curve.clone(),
                interval: over,
            },
            [vs[a], vs[b]],
        );
        g.accuracy = recorded(acc);
        let e = d.add_edge(g).unwrap();
        let c2 = match (&first_pc, k) {
            (Some(pc), 0) => pc.clone(),
            _ => pcurve_of(&curve, &surface, over, res).unwrap(),
        };
        let mut u = EdgeUse::new(
            e,
            Sense::Forward,
            UseGeom::Pcurve {
                curve: c2,
                interval: over,
            },
        );
        u.bound = recorded(acc);
        uses.push(u);
    }
    d.add_face(FaceRecord::new(
        surface,
        [outer, outer],
        vec![LoopRecord::new(uses)],
    ))
    .unwrap();
    d.finish(&Document::default())
        .map_err(|u| u.cause)
        .unwrap()
        .0
}

/// A cubic on `spans` even spans of `[0, 1]` through `f` at 8 points a span.
fn traced(f: impl Fn(f64) -> [f64; 3], spans: usize) -> NurbsCurve<3> {
    let n = 8 * spans;
    let ts: Vec<f64> = (0..=n).map(|i| i as f64 / n as f64).collect();
    let ps: Vec<[f64; 3]> = ts.iter().map(|&t| f(t)).collect();
    let mut knots = vec![0.0; 4];
    knots.extend((1..spans).map(|j| j as f64 / spans as f64));
    knots.extend([1.0; 4]);
    let kv = KnotVector::new(3, knots).unwrap();
    least_squares(&kv, &ps, &ts, &End::Point, &End::Point)
        .unwrap()
        .into_curve()
        .unwrap()
}

/// A candidate along `x` that nearly stops and backs up at its middle
/// (`x = t - 1.01 sin(2 pi (t - 1/2)) / (2 pi)`, with a bump `1e-3 exp(-(20 (t - 1/2))^2)`
/// in `y`): the projected trace's fit on 8 spans is certified within the edge's tolerance of
/// it but turns sharply where it backs up (test 13); a finer fit passes both.
fn backing_up() -> Curve {
    let tau = std::f64::consts::TAU;
    Curve::Nurbs(Arc::new(traced(
        |t| {
            let s = t - 0.5;
            [
                t - 1.01 * sin(tau * s) / tau,
                1e-3 * exp(-400.0 * s * s),
                0.0,
            ]
        },
        64,
    )))
}

/// The pin's `validate_2d_uv_trim_candidate` order in the trim sync
/// (`sync_trims_for_replaced_3d_curve`): a fit within the edge's tolerance of the candidate
/// that fails a trim shape test (`check_bspline`) is passed over and the next fit is taken.
/// The edge is the straight unit edge of a square sheet on the flat patch [`unit_patch`]
/// (accuracy `1e-2`; the candidate has no closed-form pcurve there, so the sync fits); its
/// pcurve stands up to `0.16` off the candidate [`backing_up`], so the sync rebuilds it. Offered in the
/// pin's order, the excised trace's fits are not within the tolerance (the pcurve's own
/// points, no foot near), the projected trace's fits on 8, 12 and 24 spans are within it and
/// sharp, and the fit on 48 spans is within it and passes: that one is installed.
#[test]
fn a_sharp_fit_within_the_tolerance_is_passed_over_for_the_next() {
    let tol = 1e-2;
    let line = traced(|t| [t, 0.0, 0.0], 1);
    let corners = [
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(1.0, 0.0, 0.0),
        Point3::new(1.0, 1.0, 0.0),
        Point3::new(0.0, 1.0, 0.0),
    ];
    let ivl = Extent1d::new(0.0, 1.0).unwrap();
    // on the patch `(u, v) = (x, y)`: the line's own spline is its pcurve
    let pc = NurbsCurve::new(
        line.knot_vector().clone(),
        line.points().iter().map(|p| [p[0], p[1]]).collect(),
        None,
    )
    .unwrap();
    let body = sheet_on(
        unit_patch(),
        Curve::Nurbs(Arc::new(line)),
        Some(Curve2::Nurbs(Arc::new(pc))),
        ivl,
        &corners,
        tol,
    );
    let e = body.edges().next().unwrap();
    let u = e.uses().next().unwrap();
    let (face, edge) = (u.face().id(), e.id());
    let surface = u.face().surface().clone();
    let res = Document::default().resolution();
    assert!(exact_pcurve(&backing_up(), &surface, ivl, res).is_none());
    let UseGeom::Pcurve {
        curve: Curve2::Nurbs(old),
        ..
    } = u.geom()
    else {
        panic!()
    };
    let cand = backing_up();
    let stop = Stop::new();

    // every fit in the pin's order: (control points, shape findings, lift within)
    let src = trim2d::Source {
        surface: &surface,
        curve: &cand,
        interval: ivl,
        tol,
    };
    let mut fits = Vec::new();
    let (mut b1, mut b2) = (Budget::unlimited(), Budget::unlimited());
    let mut log = |f: NurbsCurve<2>| -> Result<bool, RepairError> {
        let shape = scx_check::trim_shape(u, &f, ivl, &mut b2, &stop).unwrap();
        let n = f.points().len();
        let pc = Curve2::Nurbs(Arc::new(f));
        let on = trim2d::lift_within(&surface, &pc, &cand, ivl, tol, &mut b2, &stop)?;
        fits.push((n, shape.len(), on));
        Ok(false)
    };
    trim2d::candidates(&src, old, &[], &mut b1, &stop, &mut log).unwrap();
    let first_on = fits.iter().position(|f| f.2).unwrap();
    assert_eq!(fits[first_on], (11, 1, true), "{fits:?}");
    // on the patch the 12- and 24-span fits are sharp too; the 48-span fit passes
    assert_eq!(fits[first_on + 1], (15, 1, true), "{fits:?}");
    assert_eq!(fits[first_on + 3], (51, 0, true), "{fits:?}");

    // the candidate installed as the edge, as the refit's `accept` does before the sync
    let mut trial = body.edit();
    trial.edge_mut(edge).unwrap().shape = EdgeShape::Curve {
        curve: cand.clone(),
        interval: ivl,
    };
    let (mut traces, mut gauge) = (Budget::unlimited(), Budget::unlimited());
    let ok = synced(
        &mut trial,
        &body,
        (edge, &cand, ivl, tol),
        &[],
        res,
        &mut traces,
        &mut gauge,
        &stop,
    )
    .unwrap();
    assert!(ok);
    let f = trial.face_mut(face).unwrap();
    let got = f.loops[0]
        .uses
        .iter()
        .find(|x| x.edge == edge)
        .map(|x| x.geom.clone())
        .unwrap();
    let UseGeom::Pcurve {
        curve: Curve2::Nurbs(pc),
        ..
    } = got
    else {
        panic!()
    };
    assert_eq!(pc.points().len(), 51);
    assert!(
        scx_check::trim_shape(u, &pc, ivl, &mut Budget::unlimited(), &stop)
            .unwrap()
            .is_empty()
    );
}

/// PF2258: on a plane the trim sync gives the candidate its own pcurve, the plane's affine
/// image of it ([`exact_pcurve`]): the square sheet's straight edge (accuracy `1e-5`, an
/// import's) and the candidate [`backing_up`], whose parameter crowds about its middle so no
/// fit of the pin's traces follows it within that. The pcurve installed has the candidate's
/// knots and control points (in `x`, `y`) and its lift is exact.
#[test]
fn on_a_plane_the_sync_gives_the_candidate_its_own_pcurve() {
    let tol = 1e-5;
    let line = traced(|t| [t, 0.0, 0.0], 1);
    let corners = [
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(1.0, 0.0, 0.0),
        Point3::new(1.0, 1.0, 0.0),
        Point3::new(0.0, 1.0, 0.0),
    ];
    let ivl = Extent1d::new(0.0, 1.0).unwrap();
    let body = sheet(Curve::Nurbs(Arc::new(line)), ivl, &corners, tol);
    let edge = body.edges().next().unwrap().id();
    let face = body.faces().next().unwrap().id();
    let cand = backing_up();
    let Curve::Nurbs(c3) = &cand else { panic!() };
    let mut trial = body.edit();
    trial.edge_mut(edge).unwrap().shape = EdgeShape::Curve {
        curve: cand.clone(),
        interval: ivl,
    };
    let (mut traces, mut gauge) = (Budget::unlimited(), Budget::unlimited());
    let stop = Stop::new();
    let ok = synced(
        &mut trial,
        &body,
        (edge, &cand, ivl, tol),
        &[],
        Document::default().resolution(),
        &mut traces,
        &mut gauge,
        &stop,
    )
    .unwrap();
    assert!(ok);
    let got = trial.face_mut(face).unwrap().loops[0]
        .uses
        .iter()
        .find(|x| x.edge == edge)
        .map(|x| x.geom.clone())
        .unwrap();
    let UseGeom::Pcurve {
        curve: Curve2::Nurbs(pc),
        ..
    } = got
    else {
        panic!()
    };
    assert_eq!(pc.knots(), c3.knots());
    for (p, q) in pc.points().iter().zip(c3.points()) {
        assert!((p[0] - q[0]).abs() < 1e-12 && (p[1] - q[1]).abs() < 1e-12);
    }
    let lift = scx_surface::pcurve_edge_gap(
        &body.faces().next().unwrap().surface().clone(),
        &Curve2::Nurbs(pc),
        &cand,
        &ivl,
        scx_surface::Aim::near(tol),
        &mut Budget::unlimited(),
        &stop,
    )
    .unwrap();
    assert_eq!(lift.exceeds(1e-12), Some(false), "{lift:?}");
}
