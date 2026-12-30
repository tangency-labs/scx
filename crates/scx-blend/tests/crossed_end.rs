// Written for solidcorex. Apache-2.0.
//! The two pieces of an upright inside corner that steps (row `PF12383`), the narrower one blended first:
//! the second blend ends on the step's face, which the first one has cut back within its section. Each
//! blend gives the section of its own corner over its own height: `d^2 sin(w) / 2` for a chamfer `d` of a
//! corner of angle `w`, `r^2 (cot(w / 2) - (pi - w) / 2)` for a round `r`.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use core::f64::consts::PI;
use std::sync::Arc;

use scx_blend::{BlendAsk, BlendOptions, EdgeLaw, InsertError, Size, blend_with};
use scx_brep::op::{Cx, NoTrace, Scratch, Settings, Warning, WarningKind};
use scx_brep::{Brep, Document, EdgeId, Entity, VertexId};
use scx_num::budget::Stop;
use scx_num::cert::Proofs;
use scx_num::error::ErrorKind;
use scx_num::fmath;
use scx_num::units::Length;
use scx_surface::blend::{LawRound, Measure, Rho, Section};

use crate::sc::b5::{chamfer_ask, round_ask};
use crate::sc::{cut, edge_at, extrude_xy, polygon, rect, sound, union, vol};

const HEIGHTS: [f64; 2] = [9.0, 12.0];

/// The corner `from..to` (degrees) between two heights.
fn sector([from, to]: [f64; 2], low: f64, top: f64) -> Brep {
    let on = |angle: f64, far: f64| {
        let t = angle.to_radians();
        [far * fmath::cos(t), far * fmath::sin(t)]
    };
    let outline = [
        [0.0, 0.0],
        on(from, 30.0),
        on(0.5 * (from + to), 40.0),
        on(to, 30.0),
    ];
    extrude_xy(polygon(&outline), vec![], low, top)
}

/// A pocket through a block, one corner below and one above, each as high as given, and the two edges.
fn pocket([below, above]: [[f64; 2]; 2], [low, high]: [f64; 2]) -> (Brep, [EdgeId; 2]) {
    let hole = union(&sector(below, 0.0, low), &sector(above, low, low + high));
    let stock = extrude_xy(rect([-60.0; 2], [60.0; 2]), vec![], 0.0, low + high);
    let body = cut(&stock, &hole);
    let edges = [0.5 * low, low + 0.5 * high].map(|z| edge_at(&body, [0.0, 0.0, z]));
    (body, edges)
}

fn chamfer_gives([from, to]: [f64; 2], d: f64) -> f64 {
    0.5 * d * d * fmath::sin((to - from).to_radians())
}

fn round_gives([from, to]: [f64; 2], r: f64) -> f64 {
    let half = 0.5 * (to - from).to_radians();
    r * r * (fmath::cos(half) / fmath::sin(half) - 0.5 * PI + half)
}

/// `body` with one ask blended, and where `edge` went.
fn blended(
    body: &Brep,
    ask: BlendAsk,
    edge: EdgeId,
    proofs: Proofs,
) -> Result<(Brep, EdgeId), InsertError> {
    let doc = Document::default();
    let settings = Settings::new().with_proofs(proofs);
    let (mut scratch, stop) = (Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let done = blend_with(body, &[ask], &BlendOptions::default(), &mut cx)?;
    let now = done.done.changes.edges.kept(edge);
    Ok((done.done.body, now.first().copied().unwrap_or(edge)))
}

/// The narrower piece rounded, then the wider one chamfered as much, somewhat less and more, with the step
/// above or below, at either side of the corner, and as fine as a third of a degree.
#[test]
fn a_chamfer_crosses_the_round_across_a_step_and_both_are_whole() {
    let wide = [0.0, 90.0];
    for narrow in [[0.3, 90.0], [7.0, 90.0], [0.0, 80.0], [0.0, 60.0]] {
        for [r, d] in [[5.0, 5.0], [5.0, 4.0], [3.0, 3.3]] {
            for above in [true, false] {
                let corners = if above {
                    [wide, narrow]
                } else {
                    [narrow, wide]
                };
                let (first, second) = (usize::from(above), usize::from(!above));
                let (body, edges) = pocket(corners, HEIGHTS);
                let truth = HEIGHTS[first] * round_gives(narrow, r)
                    + HEIGHTS[second] * chamfer_gives(wide, d);
                for proofs in [Proofs::Prove, Proofs::Sample] {
                    let case = format!("{narrow:?} above {above} r {r} d {d} {proofs:?}");
                    let ask = round_ask(vec![edges[first]], r);
                    let (one, edge) = blended(&body, ask, edges[second], proofs).unwrap();
                    let both = blended(&one, chamfer_ask(vec![edge], d), edge, proofs);
                    let (both, _) = both.unwrap_or_else(|e| panic!("{case}: {e:?}"));
                    sound(&case, &both);
                    let gave = vol(&both) - vol(&body);
                    assert!((gave - truth).abs() < 1e-6, "{case}: {gave}, not {truth}");
                }
            }
        }
    }
}

/// The end's reading, its block and the blend are all paid: the work the report gives is enough, a tenth
/// less is not, and no call reports more than it was granted.
#[test]
fn the_end_on_a_step_pays_for_its_work() {
    let (body, [low, high]) = pocket([[0.0, 90.0], [7.0, 90.0]], HEIGHTS);
    let (one, edge) = blended(&body, round_ask(vec![high], 5.0), low, Proofs::Sample).unwrap();
    let on = |budget: Option<u64>| {
        let doc = Document::default();
        let mut settings = Settings::new().with_proofs(Proofs::Sample);
        if let Some(b) = budget {
            settings = settings.with_budget(b);
        }
        let (mut scratch, stop) = (Scratch::new(), Stop::new());
        let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
        let asks = [chamfer_ask(vec![edge], 5.0)];
        blend_with(&one, &asks, &BlendOptions::default(), &mut cx).map(|b| b.done.report)
    };
    let unread = |warnings: &[Warning]| -> Vec<Entity> {
        let of = |w: &&Warning| w.kind == WarningKind::BlendContactsUnread;
        warnings.iter().filter(of).map(|w| w.entity).collect()
    };
    let whole = on(None).unwrap();
    let work = whole.work;
    assert!(unread(&whole.warnings).is_empty());
    let enough = on(Some(work)).unwrap();
    assert_eq!(enough.work, work);
    assert!(unread(&enough.warnings).is_empty());
    // last the lines the ends meet are read, for a warning only: a grant that ends there gives the body,
    // is spent, and the warning says of the edge that they were not
    for grant in work - 5..work {
        match on(Some(grant)) {
            Ok(said) => {
                let want = (grant, vec![Entity::Edge(edge)]);
                assert_eq!((said.work, unread(&said.warnings)), want);
            }
            Err(e) => {
                assert_eq!(e.kind(), ErrorKind::Exhausted, "{grant}");
                assert!(grant < work - 1);
            }
        }
    }
    for grant in [work - work / 10, work / 2, 10] {
        let short = on(Some(grant)).unwrap_err();
        assert_eq!(short.kind(), ErrorKind::Exhausted, "{grant}");
    }
}

/// A conic's end is not read before it is made: where the round crosses it the call says so and names the
/// edge, and gives no body.
#[test]
fn a_conic_that_crosses_the_round_is_refused_by_its_edge() {
    let (body, [low, high]) = pocket([[0.0, 90.0], [0.0, 60.0]], [10.0; 2]);
    let (one, edge) = blended(&body, round_ask(vec![high], 3.0), low, Proofs::Sample).unwrap();
    let ask = BlendAsk {
        section: Section::Conic(Rho::new(0.1).unwrap()),
        ..round_ask(vec![edge], 5.0)
    };
    match blended(&one, ask, edge, Proofs::Sample) {
        Err(InsertError::EndFaceCrossed { edge: named, .. }) => assert_eq!(named, edge),
        other => panic!("{:?}", other.map(|b| vol(&b.0))),
    }
}

/// A radius that varies along the wider piece, `r` at the foot and half of it at the step, after a round of
/// the narrower one that is a third of a degree short: each takes its own section, whose square is
/// `7 / 12 r^2` on the average.
#[test]
fn a_varying_round_beside_the_round_across_a_step_is_whole() {
    let (narrow, wide, r) = ([0.4, 130.0], [0.0, 130.0], 5.0);
    let (body, [low, high]) = pocket([narrow, wide], [10.0; 2]);
    let (one, edge) = blended(&body, round_ask(vec![low], r), high, Proofs::Sample).unwrap();
    let height = |v: &VertexId| one.vertex(*v).unwrap().point().z;
    let ends = one.edge(edge).unwrap().ends().into_iter();
    let foot = ends.min_by(|a, b| height(a).total_cmp(&height(b))).unwrap();
    let radii = [r, 0.5 * r].map(Length::from_mm);
    let law = EdgeLaw::new(Measure::Radius, LawRound::CrossSection, &radii, foot).unwrap();
    let ask = BlendAsk {
        size: Size::Law(Arc::new(law)),
        ..round_ask(vec![edge], r)
    };
    let (both, _) = blended(&one, ask, edge, Proofs::Sample).unwrap();
    sound("both", &both);
    let truth = 10.0 * (round_gives(narrow, r) + 7.0 / 12.0 * round_gives(wide, r));
    let gave = vol(&both) - vol(&body);
    assert!((gave - truth).abs() < 1e-5, "{gave}, not {truth}");
}
