// Written for solidcorex. Apache-2.0.
//! PF8515: an edge written on a face farther off it than its reach says records the gap
//! ([`record_left_off`]), and nothing where the search did not finish.
#![allow(clippy::unwrap_used, clippy::panic)]

use std::sync::Arc;

use scx_brep::{Draft, EdgeGeom, EdgeId, EdgeShape, EdgeUse, FittedUse, UseGeom, VertexRecord};
use scx_curve::{Curve, Curve2};
use scx_num::budget::{Budget, Stop};
use scx_num::cert::{Basis, Cert, Claim, Method, Owed, Reads, Recorded};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::units::{Accuracy, Length};
use scx_num::vector2d::Point2;
use scx_num::vector3d::Point3;
use scx_nurbs::{KnotVector, NurbsCurve};
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_surface::{Plane, Surface};

use super::record_left_off;
use crate::error::BooleanError;

const ZONE: f64 = 1e-5;
/// How far off the plane `z = 0` the edges stand.
const OFF: f64 = 1.5 * ZONE;

fn recorded(mm: f64, basis: Basis) -> Arc<Recorded> {
    let acc = Accuracy::new(Length::from_mm(mm)).unwrap();
    Arc::new(Recorded { acc, basis })
}

/// An edge on a cubic at the height [`OFF`]: no closed form, so its gap is searched for.
fn edge(draft: &mut Draft, y: f64, had: Option<Arc<Recorded>>) -> EdgeId {
    let net = vec![
        [0.0, y, OFF],
        [1.0, y + 0.5, OFF],
        [2.0, y - 0.5, OFF],
        [3.0, y, OFF],
    ];
    let knots = KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let ends = [0.0, 3.0].map(|x| {
        draft
            .add_vertex(VertexRecord::new(Point3::new(x, y, OFF)))
            .unwrap()
    });
    let shape = EdgeShape::Curve {
        curve: Curve::Nurbs(Arc::new(NurbsCurve::new(knots, net, None).unwrap())),
        interval: Extent1d::new(0.0, 1.0).unwrap(),
    };
    let mut geom = EdgeGeom::new(shape, ends);
    geom.accuracy = had;
    draft.add_edge(geom).unwrap()
}

/// A use of `e` certified within three resolutions of it: past the reach of every edge here.
fn on_plane(e: EdgeId, sense: Sense) -> EdgeUse {
    let bound = 3.0 * ZONE;
    let mut u = EdgeUse::new(e, sense, UseGeom::Point(Point2::new(0.0, 0.0)));
    u.bound = Some(recorded(
        bound,
        Basis::Certified(Cert {
            claim: Claim::PcurveOnSurface,
            bound: Length::from_mm(bound),
            method: Method::Interval,
            reads: Reads::NONE,
        }),
    ));
    u
}

fn record(
    draft: &mut Draft,
    uses: &[EdgeUse],
    budget: &mut Budget,
    stop: &Stop,
) -> Result<(), BooleanError> {
    let plane = Surface::Plane(Plane::new(Frame::WORLD));
    record_left_off(draft, uses, &[], &plane, ZONE, budget, stop)
}

fn states(draft: &Draft, e: EdgeId) -> Option<Recorded> {
    draft.edge(e).unwrap().accuracy().copied()
}

/// With no work allowed, and with one unit less than the two searches take, the call is
/// exhausted and neither edge is recorded, also the one whose search had finished; a stop cancels.
#[test]
fn a_search_the_budget_ends_records_nothing() {
    let mut draft = Draft::new();
    let made = [0.0, 5.0].map(|y| edge(&mut draft, y, None));
    let uses = made.map(|e| on_plane(e, Sense::Forward));
    let mut whole = Budget::unlimited();
    record(&mut draft.clone(), &uses, &mut whole, &Stop::new()).unwrap();
    let work = whole.used();
    assert!(work > 1, "the gap needs a search: {work}");
    for limit in [0, work - 1] {
        let got = record(&mut draft, &uses, &mut Budget::new(limit), &Stop::new());
        assert_eq!(
            got,
            Err(BooleanError::Exhausted { limit }),
            "{limit} of {work}"
        );
        assert_eq!(
            made.map(|e| states(&draft, e)),
            [None, None],
            "{limit} of {work}"
        );
    }
    let stop = Stop::new();
    stop.set();
    let got = record(&mut draft, &uses, &mut Budget::unlimited(), &stop);
    assert_eq!(got, Err(BooleanError::Cancelled));
    assert_eq!(made.map(|e| states(&draft, e)), [None, None]);
    record(&mut draft, &uses, &mut Budget::new(work), &Stop::new()).unwrap();
    assert!(made.iter().all(|&e| states(&draft, e).is_some()));
}

/// An edge used twice records its gap once, to the writer's width; one that owes a proof keeps the debt;
/// one whose own accuracy holds the gap keeps its record, though its use's bound is past it.
#[test]
fn the_gap_joins_what_the_edge_has() {
    let owed = Owed::MarchCert;
    let mut draft = Draft::new();
    let plain = edge(&mut draft, 0.0, None);
    let owing = edge(
        &mut draft,
        5.0,
        Some(recorded(1e-7, Basis::Sampled { owed })),
    );
    let held = recorded(2.0 * ZONE, Basis::Measured);
    let within = edge(&mut draft, 10.0, Some(Arc::clone(&held)));
    let uses = [
        on_plane(plain, Sense::Forward),
        on_plane(owing, Sense::Forward),
        on_plane(plain, Sense::Reversed),
        on_plane(within, Sense::Forward),
    ];
    record(&mut draft, &uses, &mut Budget::unlimited(), &Stop::new()).unwrap();
    for e in [plain, owing] {
        let mm = states(&draft, e).unwrap().acc.length().mm();
        assert!((OFF..OFF + ZONE / 32.0).contains(&mm), "{mm:e}");
    }
    assert_eq!(states(&draft, plain).unwrap().basis, Basis::Measured);
    assert_eq!(states(&draft, owing).unwrap().basis.owed(), Some(owed));
    assert_eq!(states(&draft, within), Some(*held));
}

/// Row PF8605 (t2 1294F): an edge past the end of a net, its image on the net's continuation and
/// certified there at 0, stands off the net by as much: recorded, where the use's bound is within
/// the edge's reach. The same edge on a net that runs on under it records nothing.
#[test]
fn an_edge_past_the_end_of_a_net_is_not_held_by_its_use() {
    let x = 1.0 + OFF;
    let flat = |end: f64| {
        let u = KnotVector::new(1, vec![0.0, 0.0, end, end]).unwrap();
        let v = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let points = [[0.0, 0.0], [0.0, 1.0], [end, 0.0], [end, 1.0]];
        let net = Net::new(2, 2, points.map(|[x, y]| [x, y, 0.0]).to_vec()).unwrap();
        Surface::Nurbs(Arc::new(NurbsSurface::new(u, v, net, None).unwrap()))
    };
    for (end, off) in [(1.0, true), (2.0, false)] {
        let mut draft = Draft::new();
        let ends = [0.2, 0.8].map(|y| {
            let at = Point3::new(x, y, 0.0);
            draft.add_vertex(VertexRecord::new(at)).unwrap()
        });
        let knots = || KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
        let line = NurbsCurve::new(knots(), vec![[x, 0.2, 0.0], [x, 0.8, 0.0]], None).unwrap();
        let image = NurbsCurve::new(knots(), vec![[x, 0.2], [x, 0.8]], None).unwrap();
        let interval = Extent1d::new(0.0, 1.0).unwrap();
        let shape = EdgeShape::Curve {
            curve: Curve::Nurbs(Arc::new(line)),
            interval,
        };
        let e = draft.add_edge(EdgeGeom::new(shape, ends)).unwrap();
        let mut u = on_plane(e, Sense::Forward);
        u.geom = UseGeom::Pcurve {
            curve: Curve2::Nurbs(Arc::new(image)),
            interval,
        };
        u.bound = Some(recorded(
            0.0,
            Basis::Certified(Cert {
                claim: Claim::PcurveOnSurface,
                bound: Length::ZERO,
                method: Method::Interval,
                reads: Reads::NONE,
            }),
        ));
        let projected = FittedUse {
            edge: e,
            bound: 0.0,
            proved: true,
            deferred: false,
            fits: 0,
            raise: None,
        };
        let (budget, stop) = (&mut Budget::unlimited(), Stop::new());
        record_left_off(
            &mut draft,
            &[u],
            &[projected],
            &flat(end),
            ZONE,
            budget,
            &stop,
        )
        .unwrap();
        let mm = states(&draft, e).map(|r| r.acc.length().mm());
        assert_eq!(mm.is_some(), off, "{mm:?}");
        assert!(
            mm.is_none_or(|mm| (OFF * (1.0 - 1e-9)..OFF + ZONE / 32.0).contains(&mm)),
            "{mm:?}"
        );
    }
}
