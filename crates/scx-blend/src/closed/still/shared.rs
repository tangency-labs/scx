// Written for solidcorex. Apache-2.0.

//! Row `PF2412`: a still ball read by its face's curvature is read once for the stations of
//! one edge. The part is blend-track's 3374 (`3374-fillet-second-bore-intersection-edge-
//! after-the-first-r2`) before its call 15: a block bored three ways, the second bores'
//! crossing edge rounded R2. Call 15 rounds the four edges round that first round at R2, and
//! on edge 72, between the first round (a NURBS face as wide as the ball) and the bore, the
//! ball stands still: every station of the pin's band-cut check (`band_cut`) reads it.

#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_num::budget::{Budget, Stop};
use scx_num::units::Length;
use scx_num::vector3d::Point3;
use scx_surface::blend::Section;

use super::SHARE;
use crate::Size;
use crate::closed::Rims;
use crate::trace::contacts_along;

/// 3374's body before call 15, as scx reads the pin's record of it.
fn part() -> Brep {
    let text = include_str!("shared_3374_15.txt");
    scx_record::read_text(text, &Document::default(), scx_record::Limits::default()).unwrap()
}

/// The edge from `a` to `b` (either way).
fn edge(body: &Brep, a: [f64; 3], b: [f64; 3]) -> EdgeId {
    let (a, b) = (Point3::new(a[0], a[1], a[2]), Point3::new(b[0], b[1], b[2]));
    let at = |p: Point3, q: Point3| (p - q).length() < 1e-6;
    body.edges()
        .find(|e| {
            let (s, t) = (e.start().point(), e.end().point());
            (at(s, a) && at(t, b)) || (at(s, b) && at(t, a))
        })
        .unwrap()
        .id()
}

/// Call 15's four edges, edge 72 second.
fn asked(body: &Brep) -> [EdgeId; 4] {
    let p = [
        [
            18.344_016_850_454_14,
            -16.985_200_787_457_536,
            18.344_016_850_454_31,
        ],
        [
            16.985_200_787_457_522,
            -18.344_016_850_454_125,
            18.344_016_850_454_313,
        ],
        [
            20.446_704_828_949_432,
            14.385_140_306_504_343,
            20.446_704_828_949_436,
        ],
        [
            17.677_669_529_663_685,
            17.677_669_529_663_69,
            17.677_669_529_663_675,
        ],
        [
            -17.677_669_529_663_678,
            -17.677_669_529_663_675,
            17.677_669_529_663_685,
        ],
    ];
    [
        edge(body, p[0], p[2]),
        edge(body, p[1], p[0]),
        edge(body, p[2], p[3]),
        edge(body, p[1], p[4]),
    ]
}

/// The band-cut check's stations of `e`: the middles of 32 equal steps.
fn stations(body: &Brep, e: EdgeId) -> Vec<Option<f64>> {
    let EdgeShape::Curve { interval, .. } = body.edge(e).unwrap().shape() else {
        panic!("edge {e:?} has no curve");
    };
    (0..32)
        .map(|j| Some(interval.min() + interval.length() * (f64::from(j) + 0.5) / 32.0))
        .collect()
}

/// The stations `at` of edge `e` of `chain` read through `rims`, and the work charged.
fn read(body: &Brep, chain: &[EdgeId], e: EdgeId, at: &[Option<f64>], rims: &Rims<'_>) -> u64 {
    let mut budget = Budget::unlimited();
    contacts_along(
        body,
        chain,
        e,
        &Size::Radius(Length::from_mm(2.0)),
        Section::Circle,
        body.resolution().approx(),
        at,
        &mut budget,
        &Stop::new(),
        rims,
        |_| true,
    )
    .unwrap();
    budget.used()
}

/// The ball stands still on edge 72 at every station of the band-cut check. One reading of
/// the first round's curvature serves them all: the rims keep one still ball, and each
/// station's own reading (read alone, through rims of its own) has the same centre to the
/// share of the tolerance. Read so, the 32 stations cost less than a quarter of their reads
/// apart.
#[test]
fn one_reading_of_the_still_ball_serves_every_station_of_the_edge() {
    let part = part();
    let chain = asked(&part);
    let e = chain[1];
    let at = stations(&part, e);
    let tol = part.resolution().approx().mm();

    let rims = Rims::new(&part);
    let together = read(&part, &chain, e, &at, &rims);
    let centre = rims.still_read(e).unwrap().centre().unwrap();

    let mut apart = 0;
    for t in &at {
        let own = Rims::new(&part);
        apart += read(&part, &chain, e, &[*t], &own);
        let c = own.still_read(e).unwrap().centre().unwrap();
        assert!(
            (c - centre).length() <= SHARE * tol,
            "station {t:?}: {c:?} against the shared {centre:?}"
        );
    }
    assert!(4 * together < apart, "together {together}, apart {apart}");
}
