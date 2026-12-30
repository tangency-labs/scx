// Written for solidcorex. Apache-2.0.
//! What is done before the first bend is read is paid for first (row `PF11819`).

use scx_brep::Document;
use scx_brep::op::PlainCx;
use scx_num::error::ErrorKind;
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};

use super::*;

/// Poles of the long edge.
const POLES: u32 = 2000;
/// What its conversion is charged: its knots and its points' numbers, three times over.
const CONVERTED: u64 = (3 * (5 * POLES as u64 + 2)).div_ceil(16);

/// A wall 1 tall on a line through [`POLES`] points a step apart, each other one 0.1 aside, with its
/// top edge and the upright one at its start.
fn wall() -> (Brep, [EdgeId; 2]) {
    let mut knots = vec![0.0];
    knots.extend((0..POLES).map(f64::from));
    knots.push(f64::from(POLES - 1));
    let at = |k: u32, z: f64| [f64::from(k), 0.1 * f64::from(k % 2), z];
    let rows = (0..POLES).flat_map(|k| [at(k, 0.0), at(k, 1.0)]).collect();
    let up = KnotVector::new(1, vec![0.0, 0.0, 1.0, 1.0]).unwrap();
    let net = Net::new(POLES as usize, 2, rows).unwrap();
    let surface = NurbsSurface::new(KnotVector::new(1, knots).unwrap(), up, net, None).unwrap();
    let doc = Document::default();
    let body = scx_make::nurbs_sheet(surface, None, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body;
    let from = |p: [f64; 3], q: [f64; 3]| {
        let is = |v: Point3, p: [f64; 3]| v.distance(Point3::from_array(p)) < 1e-9;
        body.edges()
            .find(|e| {
                let (a, z) = (e.start().point(), e.end().point());
                is(a, p) && is(z, q) || is(a, q) && is(z, p)
            })
            .unwrap()
            .id()
    };
    let edges = [
        from(at(0, 1.0), at(POLES - 1, 1.0)),
        from(at(0, 0.0), at(0, 1.0)),
    ];
    (body, edges)
}

/// What a wrong or an unsupported question costs beside a long edge, and one about a short edge of
/// its chain, which pays for its own readings alone. The stop is asked all the same.
#[test]
fn a_long_edge_that_is_not_measured_is_not_paid_for() {
    let (body, [long, short]) = wall();
    let r = RuledStrip::new(1.0, Rulings::Normal);
    let ask = |edges: &[EdgeId], r: &RuledStrip, strip| {
        let mut budget = Budget::unlimited();
        let found = measured(&body, edges, r, strip, &mut budget, &Stop::new());
        (found, budget.used())
    };
    let gone = EdgeId::from_raw(1000);
    for (edges, strip, want) in [
        (&[long, short][..], 2, StripRefusal::Edges(2)),
        (&[long, long], 1, StripRefusal::Edges(1)),
        (&[long, short, gone], 0, StripRefusal::NotAnEdge(gone)),
    ] {
        let (found, used) = ask(edges, &r, strip);
        assert_eq!(found, Err(StripError::Refused(want)));
        assert!(used < 10, "{used}");
    }
    let along = RuledStrip::new(1.0, Rulings::Direction(Vec3::Z));
    let handled = RuledStrip {
        handles: vec![Some(Vec::new())],
        ..r.clone()
    };
    for r in [&along, &handled] {
        assert_eq!(ask(&[long, short], r, 0), (Ok(None), 1));
        let stop = Stop::new();
        stop.set();
        let e = measured(&body, &[long], r, 0, &mut Budget::unlimited(), &stop).unwrap_err();
        assert_eq!(e.kind(), ErrorKind::Cancelled);
    }
    // the short edge is straight
    let (chain, _) = super::super::chain(&body, &[long, short]).unwrap();
    let place = chain.iter().position(|c| c.0 == short).unwrap();
    let (found, used) = ask(&[long, short], &r, place);
    assert_eq!(found, Ok(None));
    assert!(used < CONVERTED / 2, "{used}");
}

/// A grant short of the setup ends it, and so does a stop set on the way: before the long edge's
/// numbers are copied, as they are paid for as one.
#[test]
fn the_setup_of_a_long_edge_ends_where_told() {
    let (body, [long, short]) = wall();
    let r = RuledStrip::new(1.0, Rulings::Normal);
    let ask = |budget: &mut Budget| {
        let (chain, _) = super::super::chain(&body, &[long, short]).unwrap();
        let place = chain.iter().position(|c| c.0 == long).unwrap();
        measured(&body, &[long, short], &r, place, budget, &Stop::new()).unwrap_err()
    };
    let before = 10;
    for at in (0..CONVERTED).step_by(97).chain(0..before) {
        let mut short = Budget::new(at);
        assert_eq!(ask(&mut short).kind(), ErrorKind::Exhausted, "{at}");
        assert!(short.used() <= before + CONVERTED, "{at}: {}", short.used());
        if at > 0 {
            let mut open = Budget::new(u64::MAX - at);
            assert_eq!(ask(&mut open).kind(), ErrorKind::Cancelled, "{at}");
            assert!(open.used() <= before + CONVERTED, "{at}: {}", open.used());
        }
    }
}
