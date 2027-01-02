// Written for solidcorex. Apache-2.0.
//! What the question for a face beside a chain charges, and how it ends on a short budget and on a
//! stop: by the units spent, not the clock.

use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write as _;

use scx_brep::Document;
use scx_num::budget::{Budget, Stop};
use scx_num::extent3d::Extent3d;
use scx_num::vector3d::Point3;
use scx_p21::Exchange;
use scx_p21::part42::read::Reader;

use super::super::file_faces;
use super::{Asked, Lie};
use crate::ReadOptions;
use crate::build::old::copied;
use crate::build::{Assembler, Joins, Reading};
use crate::import::BuildError;
use crate::read::read;

const ZONE: f64 = 1e-5;

/// The writer of a file.
#[derive(Default)]
struct Text(String, u64);

impl Text {
    fn add(&mut self, entity: &str) -> u64 {
        self.1 += 1;
        writeln!(self.0, "#{}={entity};", self.1).unwrap();
        self.1
    }
}

fn list(ids: &[u64]) -> String {
    let ids: Vec<String> = ids.iter().map(|i| format!("#{i}")).collect();
    ids.join(",")
}

/// A sheet of two rectangles on either side of the line from the origin to (100, 0, 0), which is
/// one edge in the lower one and `pieces` in the upper one, with a face of no width between them.
/// Every edge on the line runs on one straight spline of `poles` control points: that spline, the
/// face and the one edge.
fn sheet(pieces: usize, poles: usize) -> (Exchange, [u64; 3]) {
    let (text, ids) = text(pieces, poles);
    (parsed(&text), ids)
}

fn parsed(text: &str) -> Exchange {
    scx_p21::parse(text).unwrap().exchange
}

/// The file of [`sheet`]. The spline's control points are its first entities.
fn text(pieces: usize, poles: usize) -> (String, [u64; 3]) {
    bowed(pieces, poles, 0.0)
}

/// The file of [`sheet`], the one edge of the lower rectangle on a parabola of its own, `off` from the
/// line at its middle; on the spline where `off` is nothing.
fn bowed(pieces: usize, poles: usize, off: f64) -> (String, [u64; 3]) {
    let mut w = Text::default();
    let place = |k: usize, n: usize| 100.0 * k as f64 / n as f64;
    let point =
        |w: &mut Text, x: f64, y: f64| w.add(&format!("CARTESIAN_POINT('',({x:?},{y:?},0.))"));
    let net: Vec<u64> = (0..poles)
        .map(|k| point(&mut w, place(k, poles - 1), 0.0))
        .collect();
    let mults: Vec<&str> = (0..poles)
        .map(|k| if k == 0 || k == poles - 1 { "2" } else { "1" })
        .collect();
    let knots: Vec<String> = (0..poles)
        .map(|k| format!("{:?}", place(k, poles - 1)))
        .collect();
    let spline = w.add(&format!(
        "B_SPLINE_CURVE_WITH_KNOTS('',1,({}),.UNSPECIFIED.,.F.,.F.,({}),({}),.UNSPECIFIED.)",
        list(&net),
        mults.join(","),
        knots.join(",")
    ));
    let vertex = |w: &mut Text, x: f64, y: f64| {
        let p = point(w, x, y);
        (w.add(&format!("VERTEX_POINT('',#{p})")), x, y)
    };
    let on: Vec<(u64, f64, f64)> = (0..=pieces)
        .map(|k| vertex(&mut w, place(k, pieces), 0.0))
        .collect();
    let corners =
        [(100.0, 9.0), (0.0, 9.0), (0.0, -9.0), (100.0, -9.0)].map(|(x, y)| vertex(&mut w, x, y));
    let (first, last) = (on[0], on[pieces]);
    let along =
        |w: &mut Text, a: u64, z: u64| w.add(&format!("EDGE_CURVE('',#{a},#{z},#{spline},.T.)"));
    let whole = if off == 0.0 {
        along(&mut w, first.0, last.0)
    } else {
        let net = [(0.0, 0.0), (50.0, -2.0 * off), (100.0, 0.0)].map(|(x, y)| point(&mut w, x, y));
        let bow = w.add(&format!(
            "B_SPLINE_CURVE_WITH_KNOTS('',2,({}),.UNSPECIFIED.,.F.,.F.,(3,3),(0.,1.),.UNSPECIFIED.)",
            list(&net)
        ));
        w.add(&format!(
            "EDGE_CURVE('',#{},#{},#{bow},.T.)",
            first.0, last.0
        ))
    };
    let parts: Vec<u64> = on
        .windows(2)
        .map(|p| along(&mut w, p[0].0, p[1].0))
        .collect();
    let line = |w: &mut Text, a: (u64, f64, f64), z: (u64, f64, f64)| {
        let p = point(w, a.1, a.2);
        let d = w.add(&format!(
            "DIRECTION('',({:?},{:?},0.))",
            z.1 - a.1,
            z.2 - a.2
        ));
        let v = w.add(&format!("VECTOR('',#{d},1.)"));
        let l = w.add(&format!("LINE('',#{p},#{v})"));
        w.add(&format!("EDGE_CURVE('',#{},#{},#{l},.T.)", a.0, z.0))
    };
    let round = |w: &mut Text, at: [(u64, f64, f64); 4]| {
        [(0, 1), (1, 2), (2, 3)].map(|(a, z)| (line(w, at[a], at[z]), true))
    };
    let above = round(&mut w, [last, corners[0], corners[1], first]);
    let below = round(&mut w, [first, corners[2], corners[3], last]);
    let origin = point(&mut w, 0.0, 0.0);
    let [z, x] = ["0.,0.,1.", "1.,0.,0."].map(|d| w.add(&format!("DIRECTION('',({d}))")));
    let axes = w.add(&format!("AXIS2_PLACEMENT_3D('',#{origin},#{z},#{x})"));
    let plane = w.add(&format!("PLANE('',#{axes})"));
    let mut face = |uses: Vec<(u64, bool)>| {
        let uses: Vec<u64> = (uses.iter())
            .map(|&(e, f)| {
                let way = if f { ".T." } else { ".F." };
                w.add(&format!("ORIENTED_EDGE('',*,*,#{e},{way})"))
            })
            .collect();
        let l = w.add(&format!("EDGE_LOOP('',({}))", list(&uses)));
        let bound = w.add(&format!("FACE_OUTER_BOUND('',#{l},.T.)"));
        w.add(&format!("ADVANCED_FACE('',(#{bound}),#{plane},.T.)"))
    };
    let forward = parts.iter().map(|&e| (e, true));
    let upper = face(forward.chain(above).collect());
    let lower = face(below.into_iter().chain([(whole, false)]).collect());
    let back = parts.iter().rev().map(|&e| (e, false));
    let narrow = face([(whole, true)].into_iter().chain(back).collect());
    let shell = w.add(&format!(
        "OPEN_SHELL('',({}))",
        list(&[upper, lower, narrow])
    ));
    let model = w.add(&format!("SHELL_BASED_SURFACE_MODEL('',(#{shell}))"));
    let mm = w.add("(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.))");
    let rad = w.add("(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.))");
    let context = w.add(&format!(
        "(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNIT_ASSIGNED_CONTEXT((#{mm},#{rad}))\
         REPRESENTATION_CONTEXT('',''))"
    ));
    w.add(&format!("SHAPE_REPRESENTATION('',(#{model}),#{context})"));
    let text = format!(
        "ISO-10303-21;\nHEADER;FILE_DESCRIPTION(('t'),'2;1');\
         FILE_NAME('t','',(''),(''),'','','');\
         FILE_SCHEMA(('AUTOMOTIVE_DESIGN'));ENDSEC;\nDATA;\n{}ENDSEC;\nEND-ISO-10303-21;\n",
        w.0
    );
    (text, [spline, narrow, whole])
}

/// What `f` makes of the reading of the one body of `ex`, before anything is joined.
fn reading<R>(ex: &Exchange, f: impl FnOnce(&mut Reading<'_>) -> R) -> R {
    let imported = read(ex, &ReadOptions::default()).unwrap();
    let body = &imported.bodies[0];
    let doc = Document::default();
    let context = &body.context;
    f(&mut Reading {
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
    })
}

/// The search of the one body of `ex` on `limit` units: how it ends, the faces it leaves out and
/// what it charged.
fn search(ex: &Exchange, limit: u64, stop: &Stop) -> (Result<(), BuildError>, Vec<u64>, u64) {
    reading(ex, |b| {
        let faces = file_faces(ex, b.body);
        let mut budget = Budget::new(limit);
        let made = b.chained_slivers(&faces, ZONE, &mut budget, stop);
        let gone = b.joins.dropped.iter().copied().collect();
        (made, gone, budget.used())
    })
}

/// The narrow face is left out on what the search takes; on any less the search says that the
/// budget is spent, and on a set stop that it was stopped, before a unit is spent.
#[test]
fn a_search_ends_as_what_ended_it() {
    for (pieces, poles) in [(3, 40), (3, 20_000), (300, 40)] {
        let (ex, [_, narrow, _]) = sheet(pieces, poles);
        let (made, gone, took) = search(&ex, u64::MAX, &Stop::new());
        assert!(made.is_ok(), "{made:?}");
        assert_eq!(gone, [narrow], "{pieces} {poles}");
        let (made, gone, _) = search(&ex, took, &Stop::new());
        assert!(made.is_ok(), "{made:?}");
        assert_eq!(gone, [narrow], "{pieces} {poles}");
        for short in [0, 1, 2, 9, 20, took / 4, took / 2, took - 1] {
            let (made, _, _) = search(&ex, short, &Stop::new());
            let spent = matches!(made, Err(BuildError::Exhausted(_)));
            assert!(spent, "{pieces} {poles} {short} of {took}: {made:?}");
        }
        let stop = Stop::new();
        stop.set();
        let (made, gone, took) = search(&ex, u64::MAX, &stop);
        assert!(matches!(made, Err(BuildError::Cancelled)), "{made:?}");
        assert!(gone.is_empty() && took == 0, "{gone:?} {took}");
    }
}

/// The work charged grows with the edges and with the control points of their curve, each edge
/// that is made of it reading them again.
#[test]
fn a_search_charges_for_edges_and_control_points() {
    let took = |pieces, poles| {
        let (made, _, took) = search(&sheet(pieces, poles).0, u64::MAX, &Stop::new());
        assert!(made.is_ok(), "{made:?}");
        took
    };
    let [few, more] = [took(100, 40), took(400, 40)];
    assert!(more >= 3 * few && more <= 5 * few, "{few} {more}");
    for pieces in [3, 30] {
        let [short, long] = [took(pieces, 6_400), took(pieces, 25_600)];
        let read = pieces as u64 * (25_600 - 6_400) / 64;
        assert!(long >= short + read, "{pieces}: {short} {long} {read}");
    }
}

/// A point that is no number, or a distance that is none, lies nowhere beside a spline's box.
#[test]
fn a_point_that_is_no_number_lies_in_no_box() {
    let held = Extent3d::hull([Point3::ORIGIN, Point3::new(4.0, 2.0, 1.0)]).unwrap();
    let on = Lie::Within(held);
    assert!(on.holds(Point3::new(4.0 + 0.5 * ZONE, 1.0, 1.0), ZONE));
    assert!(!on.holds(Point3::new(4.0 + 2.0 * ZONE, 1.0, 1.0), ZONE));
    assert!(!on.holds(Point3::new(f64::NAN, 1.0, 1.0), ZONE));
    assert!(!on.holds(Point3::new(1.0, 1.0, 1.0), f64::NAN));
}

/// Where the points of a spline can lie is read once, on units for all its control points, which
/// must be there before the first is read; a stop ends the walk over the points asked at the next.
#[test]
fn the_control_points_of_a_curve_are_read_once() {
    let (ex, [spline, _, whole]) = sheet(3, 64_000);
    let stop = Stop::new();
    reading(&ex, |b| {
        let mut short = Budget::new(900);
        let mut ask = Asked {
            zone: ZONE,
            budget: &mut short,
            stop: &stop,
            lie: BTreeMap::new(),
        };
        assert!(b.lie_of(spline, &mut ask).is_none());
        assert!(ask.lie.is_empty());
        let mut budget = Budget::unlimited();
        let mut ask = Asked {
            budget: &mut budget,
            ..ask
        };
        assert!(b.lie_of(spline, &mut ask).is_some());
        let first = ask.budget.used();
        assert!(first >= 1_000, "{first}");
        assert!(b.lie_of(spline, &mut ask).is_some());
        assert_eq!(ask.budget.used(), first);
        let ends = [Point3::new(0.0, 0.0, 0.0), Point3::new(100.0, 0.0, 0.0)];
        let mut asked = 0;
        let points = (0..50).map(|k| {
            asked = k + 1;
            if k == 20 {
                stop.set();
            }
            Point3::new(f64::from(k), 0.0, 0.0)
        });
        let mut left = 1_000;
        let passes = b.passes(whole, ends, points, &mut left, &mut ask);
        assert_eq!((passes, asked), (None, 21));
    });
}

/// A curve that nothing read before is paid for by the length of its lists before the first of its
/// control points is read: itself and below a trim or a surface curve, with a control point
/// nothing uses, and with the last one missing from the file, which is found out only at the end.
#[test]
fn a_curve_is_paid_for_before_it_is_first_read() {
    let poles = 64_000;
    let (whole_file, [spline, _, edge]) = text(3, poles);
    let but = |from: &str, to: &str, text: &str| {
        assert_eq!(text.matches(from).count(), 1, "{from}");
        text.replacen(from, to, 1)
    };
    let (trim, on_surfaces) = (900_000, 900_001);
    let end = "ENDSEC;\nEND-ISO";
    let more = format!(
        "#{trim}=TRIMMED_CURVE('',#{spline},(PARAMETER_VALUE(0.)),(PARAMETER_VALUE(100.)),.T.,\
         .PARAMETER.);\n#{on_surfaces}=SURFACE_CURVE('',#{trim},(),.CURVE_3D.);\n{end}"
    );
    let right = but(end, &more, &whole_file);
    let twice = but("1,(#1,#2,", "1,(#1,#1,#2,", &right);
    let twice = but(".F.,.F.,(2,1,", ".F.,.F.,(3,1,", &twice);
    let missing = but(
        &format!("#{poles}),.UNSPECIFIED."),
        "#99999999),.UNSPECIFIED.",
        &right,
    );
    // The control points, the knots and their multiplicities.
    let least = 3 * poles as u64 / 64;
    for (text, unused, reads) in [(right, 0, true), (twice, 1, true), (missing, 0, false)] {
        let ex = parsed(&text);
        reading(&ex, |b| {
            let units = b.body.context.units;
            let mut asked = |of: Option<u64>, limit: u64, stop: &Stop| {
                b.reader = Reader::new(b.ex, units);
                let mut budget = Budget::new(limit);
                let mut ask = Asked {
                    zone: ZONE,
                    budget: &mut budget,
                    stop,
                    lie: BTreeMap::new(),
                };
                let got = match of {
                    Some(of) => b.lie_of(of, &mut ask).map(|l| !matches!(l, Lie::Nowhere)),
                    None => b.pay_edge(edge, &mut ask).map(|()| true),
                };
                (got, budget.used(), b.reader.unused_points().len())
            };
            for of in [Some(spline), Some(trim), Some(on_surfaces), None] {
                let go = Stop::new();
                let (got, took, left) = asked(of, u64::MAX, &go);
                assert_eq!(got, (reads || of.is_some()).then_some(reads), "{of:?}");
                assert!(took >= least && took <= 2 * least, "{of:?}: {took}");
                assert_eq!(left, unused, "{of:?}");
                assert_eq!(asked(of, took, &go), (got, took, unused), "{of:?}");
                let (got, _, _) = asked(of, took - 1, &go);
                assert_eq!(got, None, "{of:?}");
                for short in [0, 1, 1_000, least - 1] {
                    let (got, used, left) = asked(of, short, &go);
                    assert_eq!((got, left), (None, 0), "{of:?} {short}");
                    assert!(used > short, "{of:?} {short}: {used}");
                }
                let stop = Stop::new();
                stop.set();
                assert_eq!(asked(of, u64::MAX, &stop), (None, 0, 0), "{of:?}");
            }
        });
    }
}

/// The passes that leave a narrow face out, in the order a body is read, on `limit` units: how they end,
/// the faces they leave out and what they charged.
fn passes(ex: &Exchange, limit: u64, stop: &Stop) -> (Result<(), BuildError>, Vec<u64>, u64) {
    reading(ex, |b| {
        let faces = file_faces(ex, b.body);
        let (mut budget, wrong) = (Budget::new(limit), BTreeMap::new());
        b.slivers(&faces, &wrong, ZONE, &mut budget, stop);
        // Within twice nothing: only what is narrower than the zone is asked about here.
        b.lenses(&faces, 0.0, ZONE, &mut budget, stop);
        let made = b.chained_slivers(&faces, ZONE, &mut budget, stop);
        let gone = b.joins.dropped.iter().copied().collect();
        (made, gone, budget.used())
    })
}

/// A face between a line and a parabola goes where it is a hundredth narrower than the zone and stays
/// where it is a hundredth wider, whether the line is one edge or three. On any fewer units than that
/// takes the reading says that the budget ran out, and on a set stop that it was stopped: a face is not
/// kept because a search was ended.
#[test]
fn a_narrow_face_is_kept_by_its_width_and_not_by_the_budget() {
    for pieces in [1, 3] {
        for (share, goes) in [(0.99, true), (1.01, false)] {
            let (text, [_, narrow, _]) = bowed(pieces, 2, share * ZONE);
            let ex = parsed(&text);
            let want = if goes { vec![narrow] } else { vec![] };
            let (made, gone, took) = passes(&ex, u64::MAX, &Stop::new());
            assert!(made.is_ok(), "{made:?}");
            assert_eq!(gone, want, "{pieces} {share}");
            let (made, gone, _) = passes(&ex, took, &Stop::new());
            assert!(made.is_ok() && gone == want, "{made:?} {gone:?}");
            let few = took.min(64);
            for short in (0..few).chain([took / 4, took / 2]).chain(took - few..took) {
                let (made, _, _) = passes(&ex, short, &Stop::new());
                let spent = matches!(made, Err(BuildError::Exhausted(_)));
                assert!(spent, "{pieces} {share}, {short} of {took}: {made:?}");
            }
            let stop = Stop::new();
            stop.set();
            let (made, _, _) = passes(&ex, u64::MAX, &stop);
            assert!(matches!(made, Err(BuildError::Cancelled)), "{made:?}");
        }
    }
}

/// The joins of a body read by the rules of 0.8.0, which do not ask for a face beside a chain, say
/// themselves that the budget or the stop ended the question of a narrow face. With enough the face
/// goes where it is narrower than the zone and stays at three times the zone: the file states no
/// uncertainty, so a face goes up to twice the zone ([`Reading::lenses`]).
#[test]
fn a_narrow_face_read_as_in_0_8_is_kept_by_its_width_and_not_by_the_budget() {
    let joins = |ex: &Exchange, limit: u64, stop: &Stop| {
        reading(ex, |b| {
            let old = copied(b.body, &mut Budget::new(u64::MAX), &Stop::new()).unwrap();
            let mut budget = Budget::new(limit);
            let made = b.joins(&old, ZONE, &mut budget, stop);
            let gone: Vec<u64> = b.joins.dropped.iter().copied().collect();
            (made, gone, budget.used())
        })
    };
    for (share, goes) in [(0.99, true), (3.0, false)] {
        let (text, [_, narrow, _]) = bowed(1, 2, share * ZONE);
        let ex = parsed(&text);
        let want = if goes { vec![narrow] } else { vec![] };
        let (made, gone, took) = joins(&ex, u64::MAX, &Stop::new());
        assert!(made.is_ok() && gone == want, "{made:?} {gone:?}");
        let (made, gone, _) = joins(&ex, took, &Stop::new());
        assert!(made.is_ok() && gone == want, "{made:?} {gone:?}");
        assert!(took > 0);
        for short in [0, took / 4, took / 2, took - 1] {
            let (made, _, _) = joins(&ex, short, &Stop::new());
            let spent = matches!(made, Err(BuildError::Exhausted(_)));
            assert!(spent, "{share}, {short} of {took}: {made:?}");
        }
        let stop = Stop::new();
        stop.set();
        let (made, _, _) = joins(&ex, u64::MAX, &stop);
        assert!(matches!(made, Err(BuildError::Cancelled)), "{made:?}");
    }
}
