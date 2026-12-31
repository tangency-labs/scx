// Written for solidcorex. Apache-2.0.
//! A ball that rolls off its face part way along an open edge and has to come back before the
//! edge's end (row `PF12016`): one that does not is refused, by whatever reads that end next.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use super::{Backed, Crossing, NextRuns, Overflow, Toward, back_on, plan, roll_on_chained};
use crate::{BlendAsk, Size, TraceError, blend};
use scx_boolean::{BooleanOp, boolean};
use scx_brep::op::PlainCx;
use scx_brep::{Brep, Document, EdgeId, EdgeShape};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_num::frame::Frame;
use scx_num::units::Length;
use scx_num::vector3d::{Point3, Vec3};
use scx_surface::blend::Section;

fn mm(x: f64) -> Length {
    Length::from_mm(x)
}

/// The edges of `b` that `on` holds along.
fn along(b: &Brep, on: impl Fn(Point3) -> bool) -> Vec<EdgeId> {
    b.edges()
        .filter(|e| match e.shape() {
            EdgeShape::Curve { curve, interval } => (0..=8).all(|i| {
                let s = f64::from(i) / 8.0;
                on(curve.point(interval.min() + (interval.max() - interval.min()) * s))
            }),
            EdgeShape::Collapsed => false,
        })
        .map(scx_brep::Edge::id)
        .collect()
}

fn ask(edges: Vec<EdgeId>, r: f64) -> BlendAsk {
    BlendAsk {
        edges,
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    }
}

/// A block of 60 by 30 by 20 with a hole of radius 5 into its front, 9 under the top, the hole's
/// mouth rounded 3: the ball in the block touches that round from within, so one over 3 does not fit.
fn holed() -> Brep {
    let doc = Document::default();
    let mut own = PlainCx::new();
    let mut cx = own.cx(&doc);
    let at = Frame::new(Point3::new(-30.0, 0.0, 0.0), Vec3::Z, Vec3::X).unwrap();
    let block = (scx_make::block(&at, [60.0, 30.0, 20.0].map(mm), &mut cx).unwrap()).body;
    let at = Frame::new(Point3::new(0.0, 15.0, 11.0), -Vec3::Y, Vec3::X).unwrap();
    let pin = (scx_make::cylinder(&at, mm(5.0), mm(20.0), &mut cx).unwrap()).body;
    let b = boolean(&block, &pin, BooleanOp::Subtract, &mut cx)
        .unwrap()
        .body;
    let rim = along(&b, |p| {
        p.y.abs() < 1e-6 && (fmath::hypot(p.x, p.z - 11.0) - 5.0).abs() < 1e-6
    });
    blend(&b, &[ask(rim, 3.0)], &mut cx).unwrap().done.body
}

/// What the ball meets past its crossing of the mouth's edge, asked as [`back_on`] asks it.
fn past_the_crossing(b: &Brep, t: &crate::Trace, r: f64) -> Result<bool, TraceError> {
    let (mut budget, stop) = (Budget::unlimited(), Stop::new());
    let run = &t.runs()[0];
    let ls = crate::leave::leaves_in(b, run, true, [false; 2], &mut budget, &stop)?;
    let l = ls.iter().find(|l| l.smooth()).unwrap();
    let [lo, hi] = l.t();
    let at = Crossing {
        t: 0.5 * (lo + hi),
        end: l.end(),
        vertex: run.pieces().ends(b).unwrap()[l.end()],
        onto: l.onto(),
        rail: l.rail(),
        to: Toward::End,
        swing: 0.0,
        beyond: None,
        capped: false,
        cut: None,
        owed: l.owed_along(),
    };
    let tol = b.resolution().approx().mm();
    let pieces = roll_on_chained(
        b,
        t.runs(),
        0,
        at,
        l.edge(),
        &mut NextRuns::new(b, t.runs()),
        false,
        true,
        tol,
        r,
        &mut budget,
        &stop,
    )?;
    Ok(pieces.is_some())
}

/// A ball of 1.5 rolls round the mouth's 3 and comes back; one over 3 does not fit it. Past that
/// the crossing stays open in the plan and no piece is planned by the roll to the end either, so
/// nothing is built.
#[test]
fn a_ball_that_cannot_come_back_is_not_waved_through_at_the_end() {
    let b = holed();
    let top = along(&b, |p| p.y.abs() < 1e-6 && (p.z - 20.0).abs() < 1e-6);
    let tol = b.resolution().approx();
    for (r, fits) in [(1.5, true), (3.1, false), (4.0, false)] {
        let (mut budget, stop) = (Budget::unlimited(), Stop::new());
        let chain = crate::Chain::new(&b, &top).unwrap();
        let size = Size::Radius(mm(r));
        let t = crate::trace(&b, &chain, &size, Section::Circle, tol, &mut budget, &stop).unwrap();
        let past = past_the_crossing(&b, &t, r);
        let at = (tol.mm(), r);
        let mut next = NextRuns::new(&b, t.runs());
        let ends = t.runs()[0].pieces().ends(&b).unwrap();
        let back = back_on(
            &b,
            &t,
            &mut next,
            0,
            ends,
            None,
            [false; 2],
            false,
            at,
            &mut budget,
            &stop,
        )
        .unwrap();
        let p = plan(&b, &[ask(top.clone(), r)], tol, &mut budget, &stop).unwrap();
        let seams = p.chains()[0].seams().len();
        if fits {
            assert!(matches!(past, Ok(true)), "{r}: {past:?}");
            assert!(matches!(back, Backed::On(..)), "{r}");
            assert!(p.overflows().is_empty(), "{r}: {:?}", p.overflows());
            assert_eq!(seams, 2, "{r}");
        } else {
            let tight = matches!(past, Err(TraceError::TooTight { .. }));
            assert!(tight, "{r}: {past:?}");
            assert!(matches!(back, Backed::Refused), "{r}");
            let open = matches!(
                p.overflows(),
                [Overflow::Unsettled {
                    cause: TraceError::NoCrossing { .. },
                    ..
                }]
            );
            assert!(open, "{r}: {:?}", p.overflows());
            assert_eq!(seams, 0, "{r}");
        }
    }
}
