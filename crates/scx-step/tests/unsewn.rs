// Written for solidcorex. Apache-2.0.
//! Faces written with edges and vertices of their own, sewn by
//! [`ReadOptions::closing_gaps`] (#4631). A ball's face whose rim runs a little more than once
//! round has its seam straightened, and the pole's edge beside it turned: that edge has no curve,
//! and the sewing was refused for it. Where a surface model can't be sewn, the sheet says why, and
//! at which face.

#![allow(
    clippy::pedantic,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::disallowed_methods
)]

use core::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, FRAC_PI_4, PI, SQRT_2};
use core::fmt::Write as _;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::time::Duration;

use scx_brep::Document;
use scx_brep::op::{Cx, Event, NoTrace, Scratch, Settings, Trace};
use scx_check::Finding;
use scx_mass::{RelAccuracy, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::error::ErrorKind;
use scx_p21::parse;
use scx_step::{BuildError, Built, Note, ReadOptions, SolidOrSheet, import};
use scx_stitch::open_edges;

/// The radius of the half ball.
const R: f64 = 10.0;

/// The one body of `text`, read under `opts`.
fn body_of(text: &str, opts: &ReadOptions) -> Result<Built, String> {
    let ex = parse(text).unwrap().exchange;
    let doc = Document::default();
    let (settings, stop) = (Settings::new(), Stop::new());
    let mut scratch = Scratch::default();
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    let mut r = import(&ex, opts, &mut cx).unwrap();
    assert!(r.read.skipped.is_empty(), "{:?}", r.read.skipped);
    if let Some(u) = r.unbuilt.first() {
        return Err(u.why.to_string());
    }
    assert_eq!(r.built.len(), 1);
    Ok(r.built.remove(0))
}

fn volume_of(b: &Built) -> f64 {
    volume(
        &b.body,
        RelAccuracy::new(1e-9).unwrap(),
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
    .value
}

/// A solid of two faces with the half ball's volume, 2/3 pi r^3, and no edge open but the pole's.
fn assert_half_ball(b: &Built, what: &str) {
    assert_eq!(b.kind, SolidOrSheet::Solid, "{what}");
    assert_eq!(b.body.faces().len(), 2, "{what}");
    assert!(b.findings.is_clean(), "{what}: {:?}", b.findings);
    assert!(b.unsewn.is_none(), "{what}: {:?}", b.unsewn);
    let (got, want) = (volume_of(b), 2.0 / 3.0 * PI * R.powi(3));
    assert!((got - want).abs() <= 1e-3, "{what}: {got} for {want}");
}

/// A STEP file written entity by entity.
#[derive(Default)]
struct File {
    data: String,
    next: u64,
}

impl File {
    fn add(&mut self, entity: &str) -> u64 {
        self.next += 1;
        writeln!(self.data, "#{}={entity};", self.next).unwrap();
        self.next
    }

    fn at(&mut self, name: &str, [x, y, z]: [f64; 3]) -> u64 {
        self.add(&format!("{name}('',({x:?},{y:?},{z:?}))"))
    }

    fn vertex(&mut self, p: [f64; 3]) -> u64 {
        let p = self.at("CARTESIAN_POINT", p);
        self.add(&format!("VERTEX_POINT('',#{p})"))
    }

    fn frame(&mut self, o: [f64; 3], z: [f64; 3], x: [f64; 3]) -> u64 {
        let (o, z, x) = (
            self.at("CARTESIAN_POINT", o),
            self.at("DIRECTION", z),
            self.at("DIRECTION", x),
        );
        self.add(&format!("AXIS2_PLACEMENT_3D('',#{o},#{z},#{x})"))
    }

    fn edge(&mut self, [a, b]: [u64; 2], curve: u64) -> u64 {
        self.add(&format!("EDGE_CURVE('',#{a},#{b},#{curve},.T.)"))
    }

    /// A face of one loop of `uses`, each an edge and whether it is used along itself.
    fn face(&mut self, surface: u64, along: bool, uses: &[(u64, bool)]) -> u64 {
        let flag = |t: bool| if t { ".T." } else { ".F." };
        let uses: Vec<String> = uses
            .iter()
            .map(|&(e, t)| {
                let u = self.add(&format!("ORIENTED_EDGE('',*,*,#{e},{})", flag(t)));
                format!("#{u}")
            })
            .collect();
        let l = self.add(&format!("EDGE_LOOP('',({}))", uses.join(",")));
        let b = self.add(&format!("FACE_OUTER_BOUND('',#{l},.T.)"));
        let along = flag(along);
        self.add(&format!("ADVANCED_FACE('',(#{b}),#{surface},{along})"))
    }

    /// The file of `faces`: one closed shell of a solid, or a surface model of an open shell for
    /// each. It states an accuracy of 0.005 mm.
    fn of(mut self, faces: &[u64], solid: bool) -> String {
        let refs = |ids: &[u64]| {
            let ids: Vec<String> = ids.iter().map(|i| format!("#{i}")).collect();
            ids.join(",")
        };
        let item = if solid {
            let s = self.add(&format!("CLOSED_SHELL('',({}))", refs(faces)));
            self.add(&format!("MANIFOLD_SOLID_BREP('',#{s})"))
        } else {
            let shells: Vec<u64> = faces
                .iter()
                .map(|f| self.add(&format!("OPEN_SHELL('',(#{f}))")))
                .collect();
            self.add(&format!(
                "SHELL_BASED_SURFACE_MODEL('',({}))",
                refs(&shells)
            ))
        };
        let mm = self.add("(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.))");
        let rad = self.add("(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.))");
        let sr = self.add("(NAMED_UNIT(*)SI_UNIT($,.STERADIAN.)SOLID_ANGLE_UNIT())");
        let acc = self.add(&format!(
            "UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(0.005),#{mm},\
             'distance_accuracy_value','')"
        ));
        let context = self.add(&format!(
            "(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#{acc}))\
             GLOBAL_UNIT_ASSIGNED_CONTEXT((#{mm},#{rad},#{sr}))REPRESENTATION_CONTEXT('',''))"
        ));
        let kind = if solid {
            "ADVANCED_BREP_SHAPE_REPRESENTATION"
        } else {
            "MANIFOLD_SURFACE_SHAPE_REPRESENTATION"
        };
        self.add(&format!("{kind}('',(#{item}),#{context})"));
        format!(
            "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\n\
             FILE_NAME('','',(''),(''),'','','');\n\
             FILE_SCHEMA(('AUTOMOTIVE_DESIGN'));\nENDSEC;\nDATA;\n{}ENDSEC;\nEND-ISO-10303-21;\n",
            self.data
        )
    }
}

/// A half ball on a flat disc, each face with edges of its own. The ball's rim is two arcs, a
/// quarter from the angle `seam` and the rest, the first `over` mm longer at both of its ends; the
/// ball's seam edge runs from its start up to the pole. The sphere's own seam is at the angle
/// `frame`.
fn half_ball(over: f64, seam: f64, frame: f64, solid: bool) -> String {
    let mut f = File::default();
    let (zero, up) = ([0.0; 3], [0.0, 0.0, 1.0]);
    let on = |a: f64| [a.cos(), a.sin(), 0.0];
    let rim_at = |a: f64| on(a).map(|x| R * x);
    let rim = |f: &mut File, over: f64| {
        let (a, b) = (seam - over / R, seam + FRAC_PI_2 + over / R);
        let (a, b) = (f.vertex(rim_at(a)), f.vertex(rim_at(b)));
        let c = f.frame(zero, up, [1.0, 0.0, 0.0]);
        let c = f.add(&format!("CIRCLE('',#{c},{R:?})"));
        (a, f.edge([a, b], c), f.edge([b, a], c))
    };
    let (_, first, rest) = rim(&mut f, 0.0);
    let at = f.frame(zero, up, [1.0, 0.0, 0.0]);
    let plane = f.add(&format!("PLANE('',#{at})"));
    let disc = f.face(plane, false, &[(rest, false), (first, false)]);
    let (foot, first, rest) = rim(&mut f, over);
    let pole = f.vertex([0.0, 0.0, R]);
    let (x, across) = (on(seam), on(seam - FRAC_PI_2));
    let c = f.frame(zero, across, x);
    let c = f.add(&format!("CIRCLE('',#{c},{R:?})"));
    let up_seam = f.edge([foot, pole], c);
    let at = f.frame(zero, up, on(frame));
    let sphere = f.add(&format!("SPHERICAL_SURFACE('',#{at},{R:?})"));
    let uses = [
        (first, true),
        (rest, true),
        (up_seam, true),
        (up_seam, false),
    ];
    let ball = f.face(sphere, true, &uses);
    f.of(&[disc, ball], solid)
}

/// The file of #4631: on `main` refused with "f1: the pcurve writer refused the rerouted face".
#[test]
fn a_ball_face_with_its_rim_a_little_too_long_is_sewn() {
    let text = include_str!("data/half_ball_rim_moved.step");
    let b = body_of(text, &ReadOptions::default().closing_gaps()).unwrap();
    assert_half_ball(&b, "the file");
}

/// The rim longer or shorter, the seam edge anywhere on the ball, and the sphere's own seam
/// anywhere beside it.
#[test]
fn a_ball_face_is_sewn_wherever_its_seam_lies() {
    let opts = ReadOptions::default().closing_gaps();
    for over in [-2e-3, -5e-4, 0.0, 1e-4, 5e-4, 2e-3] {
        for seam in [0.0, 0.7, FRAC_PI_2, 2.5, PI, 5.0] {
            for turned in [0.0, 1e-4, 1.0, FRAC_PI_2, PI, 4.0] {
                let what = format!("over {over}, seam {seam}, turned {turned}");
                let text = half_ball(over, seam, seam + turned, true);
                let b = body_of(&text, &opts).unwrap_or_else(|e| panic!("{what}: {e}"));
                assert_half_ball(&b, &what);
            }
        }
    }
}

/// A face on `z = 0` through the `corners`, counterclockwise.
fn flat(f: &mut File, corners: &[[f64; 2]]) -> u64 {
    let corners: Vec<[f64; 3]> = corners.iter().map(|&[x, y]| [x, y, 0.0]).collect();
    let v: Vec<u64> = corners.iter().map(|&p| f.vertex(p)).collect();
    let n = corners.len();
    let uses: Vec<(u64, bool)> = (0..n)
        .map(|i| {
            let (p, q) = (corners[i], corners[(i + 1) % n]);
            let d = [q[0] - p[0], q[1] - p[1], 0.0];
            let len = d[0].hypot(d[1]);
            let p = f.at("CARTESIAN_POINT", p);
            let d = f.at("DIRECTION", d.map(|x| x / len));
            let d = f.add(&format!("VECTOR('',#{d},1.)"));
            let line = f.add(&format!("LINE('',#{p},#{d})"));
            (f.edge([v[i], v[(i + 1) % n]], line), true)
        })
        .collect();
    let at = f.frame([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]);
    let plane = f.add(&format!("PLANE('',#{at})"));
    f.face(plane, true, &uses)
}

/// The sheet of `b` as the file wrote it, `n` squares not joined, and the face its note names.
fn left_as_written(b: &Built, n: usize) -> Option<u64> {
    assert_eq!(b.kind, SolidOrSheet::Sheet);
    assert_eq!(b.body.faces().len(), n);
    assert_eq!(open_edges(&b.body).len(), 4 * n);
    let notes: Vec<Option<u64>> = (b.notes.iter())
        .filter_map(|n| match n {
            Note::NotSewn { body, face } => {
                assert_eq!(*body, b.entity);
                Some(*face)
            }
            _ => None,
        })
        .collect();
    assert_eq!(notes.len(), 1, "{:?}", b.notes);
    notes[0]
}

/// The half ball as a surface model of two open shells: sewn all round, and nothing to say.
#[test]
fn a_ball_face_in_a_shell_of_its_own_is_sewn() {
    for over in [0.0, 1e-4, 5e-4, 2e-3] {
        let text = half_ball(over, 0.7, 2.0, false);
        let b = body_of(&text, &ReadOptions::default().closing_gaps()).unwrap();
        assert_eq!(b.body.faces().len(), 2, "{over}");
        assert!(open_edges(&b.body).is_empty(), "{over}");
        assert!(b.unsewn.is_none(), "{over}: {:?}", b.unsewn);
        let said = |n: &Note| matches!(n, Note::NotSewn { .. });
        assert!(!b.notes.iter().any(said), "{over}: {:?}", b.notes);
    }
}

/// Four squares round the origin, each corner there up to 0.005 mm off it. Some of the corners lie
/// farther apart than the file's accuracy of 0.005 mm, each within it of another: the sewing can't
/// say which of them are one point, or leaves an edge with next to no length between two.
#[test]
fn a_sheet_whose_sewing_is_refused_says_why_and_at_which_face() {
    let undecided = [
        [0.002, 0.003],
        [-0.004, -0.003],
        [-0.002, 0.001],
        [0.003, -0.004],
    ];
    let short = [
        [-0.003, -0.004],
        [0.003, 0.001],
        [-0.001, 0.004],
        [-0.003, 0.002],
    ];
    for ([a, b, c, d], kind, name, at) in [
        (undecided, ErrorKind::Unsupported, "edges_pending", 3),
        (short, ErrorKind::Defect, "finish", 0),
    ] {
        let mut f = File::default();
        let faces = [
            [a, [10.0, 0.0], [10.0, 10.0], [0.0, 10.0]],
            [[-10.0, 0.0], b, [0.0, 10.0], [-10.0, 10.0]],
            [[-10.0, -10.0], [0.0, -10.0], c, [-10.0, 0.0]],
            [[0.0, -10.0], [10.0, -10.0], [10.0, 0.0], d],
        ]
        .map(|s| flat(&mut f, &s));
        let text = f.of(&faces, false);
        let b = body_of(&text, &ReadOptions::default().closing_gaps()).unwrap();
        assert_eq!(left_as_written(&b, 4), Some(faces[at]), "{name}");
        let why = b.unsewn.unwrap();
        assert!(matches!(*why, BuildError::Stitch(_)), "{why:?}");
        assert_eq!((why.kind(), why.name()), (kind, name), "{why}");

        // Without the option nothing is sewn, and only that edges lie on each other is said.
        let b = body_of(&text, &ReadOptions::default()).unwrap();
        assert!(b.unsewn.is_none());
        let meet = |n: &Note| matches!(n, Note::OpenEdgesMeet { .. });
        assert!(
            !b.notes.is_empty() && b.notes.iter().all(meet),
            "{:?}",
            b.notes
        );
    }
}

/// A strip narrower than the file's accuracy beside a square: built alone at that accuracy it has
/// a side of no length, which is named by its edge. The note names the strip.
#[test]
fn a_face_refused_by_its_edge_is_named() {
    let square = [[10.0, 0.0], [20.0, 0.0], [20.0, 10.0], [10.0, 10.0]];
    let strip = [[10.0, 10.0], [20.0, 10.0], [20.0, 10.003], [10.0, 10.003]];
    for strip_first in [false, true] {
        let mut f = File::default();
        let sides = if strip_first {
            [strip, square]
        } else {
            [square, strip]
        };
        let faces = sides.map(|s| flat(&mut f, &s));
        let text = f.of(&faces, false);
        let b = body_of(&text, &ReadOptions::default().closing_gaps()).unwrap();
        let strip = faces[usize::from(!strip_first)];
        assert_eq!(left_as_written(&b, 2), Some(strip));
        let why = b.unsewn.unwrap();
        assert!(matches!(*why, BuildError::Degenerate { .. }), "{why:?}");
    }
}

/// The uses of the strip's loop are paid whether another loop follows or not: with its long sides in
/// one, 8 and 32 parts, a loop of 4, 18 and 66 uses, the least budget that names it is 5 more,
/// the square's bound and its four uses, where the square comes first. One unit less is spent.
#[test]
fn the_face_named_is_paid_for_in_either_order() {
    let opts = ReadOptions::default().closing_gaps();
    let square = [[10.0, 0.0], [20.0, 0.0], [20.0, 10.0], [10.0, 10.0]];
    for parts in [1, 8, 32] {
        let along = |k: u32| 10.0 + 10.0 * f64::from(k) / f64::from(parts);
        let strip: Vec<[f64; 2]> = (0..=parts)
            .map(|k| [along(k), 10.0])
            .chain((0..=parts).rev().map(|k| [along(k), 10.003]))
            .collect();
        let least = [true, false].map(|strip_first| {
            let mut f = File::default();
            let sides: [&[[f64; 2]]; 2] = if strip_first {
                [&strip, &square]
            } else {
                [&square, &strip]
            };
            let faces = sides.map(|s| flat(&mut f, s));
            let ex = parse(&f.of(&faces, false)).unwrap().exchange;
            let on = |limit: u64| {
                let (doc, stop) = (Document::default(), Stop::new());
                let settings = Settings::new().with_budget(limit);
                let mut scratch = Scratch::default();
                let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
                let mut r = import(&ex, &opts, &mut cx).unwrap();
                r.built.pop().ok_or_else(|| r.unbuilt.remove(0).why)
            };
            let (mut short, mut enough) = (0, 1 << 20);
            while enough - short > 1 {
                let mid = short + (enough - short) / 2;
                if on(mid).is_ok_and(|b| told(&b)) {
                    enough = mid;
                } else {
                    short = mid;
                }
            }
            let named = faces[usize::from(!strip_first)];
            let notes = on(enough).unwrap().notes;
            let at = notes.iter().find_map(|n| match n {
                Note::NotSewn { face, .. } => Some(*face),
                _ => None,
            });
            assert_eq!(at, Some(Some(named)), "{parts} parts");
            let why = on(short).unwrap_err();
            assert!(
                matches!(why, BuildError::Exhausted(e) if e.limit == short),
                "{why:?}"
            );
            enough
        });
        assert_eq!(least[1] - least[0], 5, "{parts} parts: {least:?}");
    }
}

/// The four squares of [`a_sheet_whose_sewing_is_refused_says_why_and_at_which_face`] that can't be
/// told apart, and a half ball that is sewn; each with whether its sewing is refused.
fn refused_and_sewn() -> [(String, bool); 2] {
    let mut f = File::default();
    let faces = [
        [[0.002, 0.003], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0]],
        [[-10.0, 0.0], [-0.004, -0.003], [0.0, 10.0], [-10.0, 10.0]],
        [[-10.0, -10.0], [0.0, -10.0], [-0.002, 0.001], [-10.0, 0.0]],
        [[0.0, -10.0], [10.0, -10.0], [10.0, 0.0], [0.003, -0.004]],
    ]
    .map(|s| flat(&mut f, &s));
    let sewn = half_ball(5e-4, 0.7, 2.0, false);
    [(f.of(&faces, false), true), (sewn, false)]
}

fn told(b: &Built) -> bool {
    b.unsewn.is_some() || b.notes.iter().any(|n| matches!(n, Note::NotSewn { .. }))
}

/// A budget that ran out is no sewing that failed: on none is a body told not sewn, whether it is
/// sewn or refused with work enough. It is the import's own error, [`BuildError::Exhausted`].
#[test]
fn a_spent_budget_is_an_error_of_its_own() {
    let opts = ReadOptions::default().closing_gaps();
    // And one refused before its faces are joined, by an edge its face is looked up for.
    let mut f = File::default();
    let square = [[10.0, 0.0], [20.0, 0.0], [20.0, 10.0], [10.0, 10.0]];
    let strip = [[10.0, 10.0], [20.0, 10.0], [20.0, 10.003], [10.0, 10.003]];
    let faces = [square, strip].map(|s| flat(&mut f, &s));
    let by_edge = (f.of(&faces, false), true);
    for (text, refused) in refused_and_sewn().into_iter().chain([by_edge]) {
        let ex = parse(&text).unwrap().exchange;
        // The file on `limit` units: its body, or why it has none, and the work charged.
        let on = |limit: u64, opts: &ReadOptions| {
            let (doc, stop) = (Document::default(), Stop::new());
            let settings = Settings::new().with_budget(limit);
            let mut scratch = Scratch::default();
            let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
            let mut r = import(&ex, opts, &mut cx).unwrap();
            assert_eq!(r.built.len() + r.unbuilt.len(), 1);
            let made = r.built.pop().ok_or_else(|| r.unbuilt.remove(0).why);
            (made, scratch.charged())
        };
        let (whole, work) = on(u64::MAX, &opts);
        let whole = whole.unwrap();
        assert_eq!(told(&whole), refused);
        // A body is the whole one, or its check ended with the budget and says what it left undecided.
        let all_the_same = |b: &Built| {
            let shape = |b: &Built| format!("{:?} {:?} {:?}", b.kind, b.body, b.notes);
            shape(b) == shape(&whole)
                && (b.findings.list == whole.findings.list || !b.findings.undecided.is_empty())
        };
        // What the sheet as written takes: past it the budget ends in the sewing.
        let (_, written) = on(u64::MAX, &ReadOptions::default());
        assert!(written < work, "{written} {work}");

        // Of a refused sewing the least budget that tells it, and one unit less. The sheet's check
        // is made before the sewing, so nothing else of the body ends with the budget. The work of
        // the refused stitch is told apart from what is charged, so it may take more than that.
        let mut all = work;
        if refused {
            let (mut short, mut enough) = (written, 2 * work);
            while enough - short > 1 {
                let mid = short + (enough - short) / 2;
                if on(mid, &opts).0.is_ok() {
                    enough = mid;
                } else {
                    short = mid;
                }
            }
            assert!(told(&on(enough, &opts).0.unwrap()));
            let why = on(short, &opts).0.unwrap_err();
            assert!(
                matches!(why, BuildError::Exhausted(e) if e.limit == short),
                "{why:?}"
            );
            all = enough;
        }

        let step = (all / 400).max(1);
        let mut in_sewing = 0;
        for limit in (0..all).step_by(usize::try_from(step).unwrap()) {
            match on(limit, &opts).0 {
                Err(why) => {
                    // Before the sewing the step that ran out may name where it was.
                    assert_eq!(
                        why.kind(),
                        ErrorKind::Exhausted,
                        "{limit} of {work}: {why:?}"
                    );
                    if limit > written {
                        let own = matches!(why, BuildError::Exhausted(e) if e.limit == limit);
                        assert!(own, "{limit} of {work}: {why:?}");
                        in_sewing += 1;
                    }
                }
                Ok(b) => assert!(all_the_same(&b), "{limit} of {work}"),
            }
        }
        assert!(in_sewing > 10, "{in_sewing}");

        // Where the faces of a refused body are asked for as surfaces, they say the same of it.
        let keeping = opts.keeping_refused_as_surfaces();
        for limit in (written + 1..all).step_by(usize::try_from(step).unwrap()) {
            let why = match on(limit, &keeping).0 {
                Ok(b) if b.surfaces.is_none() => {
                    assert!(all_the_same(&b), "{limit} of {work}");
                    continue;
                }
                Ok(b) => {
                    assert!(!told(&b), "{limit} of {work}: {:?}", b.notes);
                    b.surfaces.unwrap().refused
                }
                Err(why) => why,
            };
            assert!(
                matches!(why, BuildError::Exhausted(_)),
                "{limit} of {work}: {why:?}"
            );
        }
    }
}

/// Sets `stop` when the faces, each built alone, are about to be sewn.
struct StopAtSewing<'a> {
    stop: &'a Stop,
    said: AtomicUsize,
}

impl Trace for StopAtSewing<'_> {
    fn event(&self, event: Event) {
        if event == Event::Phase("closing.sewing") {
            self.said.fetch_add(1, Ordering::Relaxed);
            self.stop.set();
        }
    }
}

/// A stop by the caller is no sewing that failed either, whether it comes as the sewing begins or
/// at any time: it is the import's own error, [`BuildError::Cancelled`].
#[test]
fn a_stop_is_an_error_of_its_own() {
    for opts in [
        ReadOptions::default().closing_gaps(),
        (ReadOptions::default().closing_gaps()).keeping_refused_as_surfaces(),
    ] {
        for (text, refused) in refused_and_sewn() {
            let ex = parse(&text).unwrap().exchange;
            let on = |stop: &Stop, trace: &dyn Trace| {
                let (doc, settings) = (Document::default(), Settings::new());
                let mut scratch = Scratch::default();
                let mut cx = Cx::new(&doc, &settings, &mut scratch, stop, trace);
                let mut r = import(&ex, &opts, &mut cx).unwrap();
                assert_eq!(r.built.len() + r.unbuilt.len(), 1);
                r.built.pop().ok_or_else(|| r.unbuilt.remove(0).why)
            };
            let stop = Stop::new();
            let trace = StopAtSewing {
                stop: &stop,
                said: 0.into(),
            };
            let why = on(&stop, &trace).unwrap_err();
            assert_eq!(trace.said.into_inner(), 1);
            assert!(matches!(why, BuildError::Cancelled), "{why:?}");

            for wait in 0..100 {
                let stop = Stop::new();
                let made = std::thread::scope(|s| {
                    s.spawn(|| {
                        std::thread::sleep(Duration::from_micros(30 * wait));
                        stop.set();
                    });
                    on(&stop, &NoTrace)
                });
                match made {
                    Ok(b) => assert_eq!(told(&b), refused, "{wait}"),
                    Err(why) => {
                        assert!(matches!(why, BuildError::Cancelled), "{wait}: {why:?}");
                    }
                }
            }
        }
    }
}

/// What comes together at a point above the rim.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Tip {
    Ball,
    /// The half ball as a net whose side at the pole is one point.
    Net,
    /// A cone as high as its rim's radius.
    Cone,
}

/// The side over the rim of radius `R` on `z = 0` up to its tip, as [`half_ball`] writes the ball's:
/// the rim's first arc `over` mm longer at both ends, the seam's edge at the angle `seam`, the
/// surface's own seam at `frame`. With `below` all of it is turned half round `x`, and with `lift`
/// then moved along `z`.
fn side(f: &mut File, tip: Tip, [over, seam, frame]: [f64; 3], below: bool, lift: f64) -> u64 {
    let s = if below { -1.0 } else { 1.0 };
    let turn = move |[x, y, z]: [f64; 3]| [x, s * y, s * z];
    let put = move |p: [f64; 3]| {
        let [x, y, z] = turn(p);
        [x, y, z + lift]
    };
    let on = |a: f64, r: f64| [r * a.cos(), r * a.sin(), 0.0];
    let (zero, up) = (put([0.0; 3]), turn([0.0, 0.0, 1.0]));
    let foot_at = on(seam - over / R, R);
    let foot = f.vertex(put(foot_at));
    let end = f.vertex(put(on(seam + FRAC_PI_2 + over / R, R)));
    let c = f.frame(zero, up, [1.0, 0.0, 0.0]);
    let c = f.add(&format!("CIRCLE('',#{c},{R:?})"));
    let (first, rest) = (f.edge([foot, end], c), f.edge([end, foot], c));
    let top = f.vertex(put([0.0, 0.0, R]));
    let along = if tip == Tip::Cone {
        let p = f.at("CARTESIAN_POINT", put(foot_at));
        let d = [-foot_at[0], -foot_at[1], R].map(|x| x / (R * 2.0_f64.sqrt()));
        let d = f.at("DIRECTION", turn(d));
        let d = f.add(&format!("VECTOR('',#{d},1.)"));
        f.add(&format!("LINE('',#{p},#{d})"))
    } else {
        let c = f.frame(zero, turn(on(seam - FRAC_PI_2, 1.0)), turn(on(seam, 1.0)));
        f.add(&format!("CIRCLE('',#{c},{R:?})"))
    };
    let along = f.edge([foot, top], along);
    let surface = match tip {
        Tip::Ball => {
            let at = f.frame(zero, up, turn(on(frame, 1.0)));
            f.add(&format!("SPHERICAL_SURFACE('',#{at},{R:?})"))
        }
        Tip::Cone => {
            // Its radius grows along its axis, which points away from the tip.
            let at = f.frame(zero, turn([0.0, 0.0, -1.0]), turn(on(frame, 1.0)));
            f.add(&format!("CONICAL_SURFACE('',#{at},{R:?},{FRAC_PI_4:?})"))
        }
        Tip::Net => {
            let (mut rows, mut weights) = (Vec::new(), Vec::new());
            for k in 0..9 {
                let (a, out) = (frame + f64::from(k) * FRAC_PI_4, k % 2 == 1);
                let (w, far) = if out {
                    (FRAC_1_SQRT_2, SQRT_2)
                } else {
                    (1.0, 1.0)
                };
                let [x, y, _] = on(if k == 8 { frame } else { a }, R * far);
                let row = [[x, y, 0.0], [x, y, R], [0.0, 0.0, R]]
                    .map(|p| format!("#{}", f.at("CARTESIAN_POINT", put(p))));
                rows.push(format!("({})", row.join(",")));
                weights.push(format!("({w:?},{:?},{w:?})", w * FRAC_1_SQRT_2));
            }
            let (rows, weights) = (rows.join(","), weights.join(","));
            f.add(&format!(
                "(BOUNDED_SURFACE()B_SPLINE_SURFACE(2,2,({rows}),.UNSPECIFIED.,.T.,.F.,.F.)\
                 B_SPLINE_SURFACE_WITH_KNOTS((3,2,2,2,3),(3,3),(0.,1.,2.,3.,4.),(0.,1.),\
                 .UNSPECIFIED.)GEOMETRIC_REPRESENTATION_ITEM()\
                 RATIONAL_B_SPLINE_SURFACE(({weights}))REPRESENTATION_ITEM('')SURFACE())"
            ))
        }
    };
    let uses = [(first, true), (rest, true), (along, true), (along, false)];
    f.face(surface, true, &uses)
}

/// The flat face under [`side`], or over it where that is turned `below`.
fn lid(f: &mut File, seam: f64, below: bool, lift: f64) -> u64 {
    let s = if below { -1.0 } else { 1.0 };
    let at = |a: f64| [R * a.cos(), s * R * a.sin(), lift];
    let (a, b) = (f.vertex(at(seam)), f.vertex(at(seam + FRAC_PI_2)));
    let c = f.frame([0.0, 0.0, lift], [0.0, 0.0, s], [1.0, 0.0, 0.0]);
    let c = f.add(&format!("CIRCLE('',#{c},{R:?})"));
    let (first, rest) = (f.edge([a, b], c), f.edge([b, a], c));
    let p = f.frame([0.0, 0.0, lift], [0.0, 0.0, s], [1.0, 0.0, 0.0]);
    let p = f.add(&format!("PLANE('',#{p})"));
    f.face(p, false, &[(rest, false), (first, false)])
}

/// The tip of a cone and the side of a net that is one point are poles as the ball's is, on a flat
/// disc and with another side from below, in which case the body has a pole at each end.
#[test]
fn every_kind_of_pole_is_passed_over() {
    let opts = ReadOptions::default().closing_gaps();
    for tip in [Tip::Ball, Tip::Net, Tip::Cone] {
        let half = PI * R.powi(3) * if tip == Tip::Cone { 1.0 } else { 2.0 } / 3.0;
        for over in [-5e-4, 0.0, 5e-4, 2e-3] {
            for (seam, turned) in [(0.0, 0.0), (0.7, 0.0), (0.7, 1.0), (0.6131, FRAC_PI_2)] {
                for both in [false, true] {
                    // Two nets rim to rim are still refused for some rims that are too short: the
                    // joined face runs more than once round, and its seam is not straightened.
                    if tip == Tip::Net && both && over < 0.0 {
                        continue;
                    }
                    let what = format!("{tip:?} over {over} seam {seam} turned {turned} {both}");
                    let mut f = File::default();
                    let above = side(&mut f, tip, [over, seam, seam + turned], false, 0.0);
                    let under = if both {
                        // Its rim's ends are the other's, from the other side.
                        let seam = -seam - FRAC_PI_2;
                        side(&mut f, tip, [-over, seam, seam + turned], true, 0.0)
                    } else {
                        lid(&mut f, seam, false, 0.0)
                    };
                    let text = f.of(&[above, under], true);
                    let b = body_of(&text, &opts).unwrap_or_else(|e| panic!("{what}: {e}"));
                    assert_eq!(b.kind, SolidOrSheet::Solid, "{what}");
                    assert_eq!(b.body.faces().len(), 2, "{what}");
                    assert!(b.findings.is_clean(), "{what}: {:?}", b.findings);
                    let (got, want) = (volume_of(&b), if both { 2.0 * half } else { half });
                    assert!((got - want).abs() <= 2e-3, "{what}: {got} for {want}");
                }
            }
        }
    }
}

/// Two cones tip to tip, each with its lid, as a surface model: the tips meet in one point and the
/// sewing closes each cone on its own rim. They share a vertex there, which the check tells.
#[test]
fn two_tips_that_meet_are_sewn() {
    for over in [-5e-4, 0.0, 5e-4] {
        let mut f = File::default();
        let faces = [
            side(&mut f, Tip::Cone, [over, 0.7, 0.7], false, -R),
            lid(&mut f, 0.7, false, -R),
            side(&mut f, Tip::Cone, [over, 0.7, 1.7], true, R),
            lid(&mut f, 0.7, true, R),
        ];
        let text = f.of(&faces, false);
        let b = body_of(&text, &ReadOptions::default().closing_gaps()).unwrap();
        assert!(b.unsewn.is_none(), "{over}: {:?}", b.unsewn);
        assert_eq!(b.body.faces().len(), 4, "{over}");
        assert!(open_edges(&b.body).is_empty(), "{over}");
        assert!(
            matches!(
                b.findings.list[..],
                [Finding::VertexNotManifold { pieces: 2, .. }]
            ),
            "{over}: {:?}",
            b.findings
        );
    }
}
