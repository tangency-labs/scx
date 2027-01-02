// Written for solidcorex. Apache-2.0.
//! What the search for thin sides of polygons charges, and how it ends on a short budget and on a stop.

use std::collections::{BTreeMap, BTreeSet};
use std::f64::consts::TAU;
use std::fmt::Write as _;

use scx_brep::Document;
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_p21::Exchange;
use scx_p21::part42::read::Reader;

use super::BLOCK;
use crate::ReadOptions;
use crate::build::{Assembler, Joins, Reading};
use crate::import::BuildError;
use crate::read::read;

/// A prism 10 high of `FACE`s, its outline a circle of radius 10 in `n` sides, where `thin` more sides
/// one after another go `wide` along y from the corner at y = 0.
fn prism(n: usize, thin: usize, wide: f64) -> Exchange {
    let mut outline: Vec<[f64; 2]> = (0..=thin)
        .map(|k| [10.0, wide * k as f64 / thin as f64])
        .collect();
    outline.extend((1..n).map(|k| {
        let (s, c) = fmath::sin_cos(TAU * k as f64 / n as f64);
        [10.0 * c, 10.0 * s]
    }));
    let all = outline.len();
    let mut s = String::from(
        "#1=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.));\n\
         #2=(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.));\n\
         #3=UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(0.1),#1,'distance_accuracy_value','');\n\
         #4=(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#3))\
         GLOBAL_UNIT_ASSIGNED_CONTEXT((#1,#2))REPRESENTATION_CONTEXT('',''));\n\
         #5=SHAPE_REPRESENTATION('',(#6),#4);\n#6=FACETED_BREP('',#7);\n",
    );
    let first = 10;
    for (k, [x, y]) in outline.iter().enumerate() {
        for (at, z) in [(first + k, 0.0), (first + all + k, 10.0)] {
            let _ = writeln!(s, "#{at}=CARTESIAN_POINT('',({x:?},{y:?},{z:?}));");
        }
    }
    let mut faces: Vec<Vec<usize>> = vec![(0..all).rev().collect(), (all..2 * all).collect()];
    faces.extend((0..all).map(|k| {
        let next = (k + 1) % all;
        vec![k, next, next + all, k + all]
    }));
    let list = |ids: &mut dyn Iterator<Item = usize>| {
        let ids: Vec<String> = ids.map(|i| format!("#{i}")).collect();
        ids.join(",")
    };
    let start = first + 2 * all;
    for (k, f) in faces.iter().enumerate() {
        let (l, points) = (start + 3 * k, list(&mut f.iter().map(|i| first + i)));
        let (b, face) = (l + 1, l + 2);
        let _ = writeln!(s, "#{l}=POLY_LOOP('',({points}));");
        let _ = writeln!(s, "#{b}=FACE_OUTER_BOUND('',#{l},.T.);");
        let _ = writeln!(s, "#{face}=FACE('',(#{b}));");
    }
    let made = list(&mut (0..faces.len()).map(|k| start + 3 * k + 2));
    let _ = writeln!(s, "#7=CLOSED_SHELL('',({made}));");
    let text = format!(
        "ISO-10303-21;\nHEADER;FILE_DESCRIPTION(('t'),'2;1');\
         FILE_NAME('t','',(''),(''),'','','');\
         FILE_SCHEMA(('AUTOMOTIVE_DESIGN'));ENDSEC;\nDATA;\n{s}ENDSEC;\nEND-ISO-10303-21;\n"
    );
    scx_p21::parse(&text).unwrap().exchange
}

/// What one search came to.
#[derive(Debug)]
struct Run {
    made: Result<(), BuildError>,
    /// The points that became another corner's or stayed their corner's own, and the faces left out.
    joined: usize,
    gone: usize,
    /// The units charged, the payments asked for and the largest of them.
    used: u64,
    asked: u64,
    most: u64,
}

/// The search in the one body of `ex` on `limit` units, the stop set as payment `stop_at` is asked for.
fn search(ex: &Exchange, limit: u64, stop_at: Option<u64>) -> Run {
    let imported = read(ex, &ReadOptions::default()).unwrap();
    let body = &imported.bodies[0];
    let (doc, context) = (Document::default(), &body.context);
    let mut reading = Reading {
        ex,
        body,
        curveless: None,
        owed: Vec::new(),
        reader: Reader::new(ex, context.units),
        locals: crate::geom::refined::Locals::default(),
        asm: Assembler::new(
            &doc,
            body.kind,
            context.uncertainty,
            body.proved_to,
            Vec::new(),
            None,
        ),
        joins: Joins::default(),
        left: BTreeSet::new(),
        poly_sides: BTreeMap::new(),
        next_side: 0,
        short_side: f64::INFINITY,
        by_0_8: None,
    };
    let (stop, mut budget) = (Stop::new(), Budget::new(limit));
    let (mut asked, mut most) = (0, 0);
    let made = reading.short_sides(body, &mut |work| {
        if stop_at == Some(asked) {
            stop.set();
        }
        asked += 1;
        most = most.max(work);
        stop.check().map_err(|_| BuildError::Cancelled)?;
        budget.charge(work).map_err(BuildError::Exhausted)
    });
    Run {
        made,
        joined: reading.joins.corners.len(),
        gone: reading.joins.dropped.len(),
        used: budget.used(),
        asked,
        most,
    }
}

/// The search ends as what ended it: done on just the units it takes, out of work on one less, and
/// stopped by a stop at whichever payment it comes, in every list it walks. Nothing is joined then.
#[test]
fn a_search_ends_as_what_ended_it() {
    // A few sides; outlines and a row of thin sides longer than a block; a row told pair by pair.
    for (n, thin, wide) in [(12, 1, 5e-6), (2500, 1100, 8e-6), (12, 60, 9.9e-6)] {
        let what = format!("{n} sides and {thin} thin ones");
        let ex = prism(n, thin, wide);
        let all = search(&ex, u64::MAX, None);
        assert!(all.made.is_ok(), "{what}: {all:?}");
        assert_eq!((all.joined, all.gone), (2 * (thin + 1), thin), "{what}");
        assert!(all.most <= BLOCK as u64, "{what}: {all:?}");
        assert!(search(&ex, all.used, None).made.is_ok(), "{what}");
        let short = search(&ex, all.used - 1, None);
        assert!(
            matches!(short.made, Err(BuildError::Exhausted(_))),
            "{what}: {short:?}"
        );
        let step = (all.asked / 50).max(1);
        for at in (0..all.asked).step_by(step as usize).chain([all.asked - 1]) {
            let run = search(&ex, u64::MAX, Some(at));
            assert!(
                matches!(run.made, Err(BuildError::Cancelled)),
                "{what}, {at}: {run:?}"
            );
            assert_eq!((run.asked, run.joined), (at + 1, 0), "{what}, {at}");
        }
    }
}

/// Four times the sides take four times the units, no more.
#[test]
fn the_work_grows_with_the_file() {
    let used = |n| search(&prism(n, 1, 5e-6), u64::MAX, None).used;
    let (one, four) = (used(500), used(2000));
    assert!(four > 3 * one && four <= 4 * one, "{one}, {four}");
}
