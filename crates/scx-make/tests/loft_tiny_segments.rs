// Written for solidcorex. Apache-2.0.
//! Lofts through sections with segments shorter than the resolution (issue 1477). One rule holds in
//! every loft: a segment that is one point within the resolution, whatever its kind, is left out,
//! and the segments either side of it meet as any two do. So a section with such a segment lofts as
//! the section without it.
//!
//! **Truth.** The bodies are a block of 10 x 10 x 10 and a pyramid on one of its faces, 1000 and
//! 1000 / 3 mm3; the open loft's area is 3 x 10 x 10 mm2.

#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_brep::op::{PlainCx, Scratch};
use scx_brep::{Brep, Document};
use scx_check::Scope;
use scx_curve::{Curve, Line};
use scx_make::loft::{
    End, Leave, Loft, LoftEnd, LoftError, LoftRefusal, LoftRules, OpenSection, Section,
    SectionPoint, loft, loft_capped, loft_connectors, loft_hull, loft_hull_to_point, loft_open,
    loft_open_space, loft_sheet, loft_sheet_end_frames, loft_sheet_planar_g1, loft_to_point,
    loft_uncapped, open_connectors,
};
use scx_make::{MakeError, PatchSide};
use scx_mass::{RelAccuracy, area, volume};
use scx_num::budget::{Budget, Stop};
use scx_num::extent1d::Extent1d;
use scx_num::frame::{Frame, Sense};
use scx_num::vector2d::{Point2, Vec2};
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::Segment;

fn at(z: f64, segments: Vec<Segment>) -> Section {
    let frame = Frame::new(Point3::new(0.0, 0.0, z), Vec3::Z, Vec3::X).unwrap();
    Section::new(frame, segments)
}

/// What a tiny segment up from a point, `l` long, may be.
#[derive(Debug, Clone, Copy)]
enum Kind {
    Line,
    /// A half circle, its ends 2 / pi of its length apart.
    Bulge,
    /// An arc about a centre 5 away, which turns by next to nothing.
    Flat,
    Cubic,
    Conic,
}

const KINDS: [Kind; 5] = [
    Kind::Line,
    Kind::Bulge,
    Kind::Flat,
    Kind::Cubic,
    Kind::Conic,
];

fn tiny(kind: Kind, a: Point2, l: f64) -> Segment {
    let l = match kind {
        Kind::Bulge => l * core::f64::consts::FRAC_2_PI,
        _ => l,
    };
    let up = |by: f64| a + Vec2::new(0.0, by * l);
    let b = up(1.0);
    match kind {
        Kind::Line => Segment::line(a, b),
        Kind::Bulge => Segment::arc(up(0.5), a, b, Sense::Forward),
        Kind::Flat => {
            let way = if l > 0.0 {
                Sense::Forward
            } else {
                Sense::Reversed
            };
            Segment::arc(up(0.5) - Vec2::new(5.0, 0.0), a, b, way)
        }
        Kind::Cubic => Segment::Cubic {
            start: a,
            c1: up(0.3),
            c2: up(0.6),
            end: b,
        },
        Kind::Conic => Segment::Conic {
            start: a,
            apex: up(0.5) + Vec2::new(0.1 * l, 0.0),
            end: b,
            weight: 0.8,
        },
    }
}

/// The sides of the square of 10 from (0, 0), `count` segments of `kind`, each `l` long, at the
/// start of the side up from (10, 0): segments 1 to `count`.
fn square(kind: Kind, l: f64, count: usize) -> Vec<Segment> {
    let p = Point2::new;
    let mut out = vec![Segment::line(p(0.0, 0.0), p(10.0, 0.0))];
    let mut from = p(10.0, 0.0);
    for _ in 0..count {
        let s = tiny(kind, from, l);
        from = s.end();
        out.push(s);
    }
    out.extend([
        Segment::line(from, p(10.0, 10.0)),
        Segment::line(p(10.0, 10.0), p(0.0, 10.0)),
        Segment::line(p(0.0, 10.0), p(0.0, 0.0)),
    ]);
    out
}

fn plain() -> Vec<Segment> {
    square(Kind::Line, 1.0, 0)
}

fn with_cx<T>(f: impl FnOnce(&mut scx_brep::op::Cx<'_>) -> T) -> T {
    let doc = Document::default();
    f(&mut PlainCx::new().cx(&doc))
}

/// The full check finds nothing, and the body has `faces` faces and the size `want`: its volume, or
/// an open body's area.
#[track_caller]
fn is_right(made: Result<Brep, MakeError>, solid: bool, faces: usize, want: f64, what: &str) {
    let body = made.unwrap_or_else(|e| panic!("{what}: {e}"));
    let found = with_cx(|cx| scx_check::check(&body, cx, Scope::Full)).unwrap();
    assert!(found.is_clean(), "{what}: {found:?}");
    assert_eq!(body.faces().count(), faces, "{what}");
    let rel = RelAccuracy::new(1e-11).unwrap();
    let (scratch, budget, stop) = (&mut Scratch::new(), &mut Budget::unlimited(), &Stop::new());
    let got = if solid {
        volume(&body, rel, scratch, budget, stop)
    } else {
        area(&body, rel, scratch, budget, stop)
    };
    let got = got.unwrap().value;
    assert!((got - want).abs() <= 2e-6 * want, "{what}: {got}");
}

/// Every closed loft leaves the segment out, whatever its kind and length and whichever section has
/// it.
#[test]
fn closed_lofts_leave_out_a_segment_shorter_than_the_resolution() {
    let how = Loft::new(LoftRules::as_saved());
    let apex = Point3::new(5.0, 5.0, 10.0);
    for kind in KINDS {
        for l in [1e-10, 1e-7, 5e-6, 9e-6] {
            let has = || square(kind, l, 1);
            for (k, [a, b]) in [[has(), plain()], [plain(), has()], [has(), has()]]
                .into_iter()
                .enumerate()
            {
                let what = |of: &str| format!("{of}: {kind:?} of {l:e}, {k}");
                let s = [at(0.0, a), at(10.0, b)];
                let made = with_cx(|cx| loft(&s, &how, cx)).unwrap_or_else(|e| {
                    panic!("{}: {e}", what("loft"));
                });
                // the wall before it names it
                let of = &made.faces.sources[usize::from(k == 1)];
                assert!(of.contains(&vec![0, 1]), "{}: {of:?}", what("loft"));
                is_right(Ok(made.body), true, 6, 1000.0, &what("loft"));
                let made = with_cx(|cx| loft_uncapped(&s, &how, cx)).map(|m| m.body);
                is_right(made, false, 4, 400.0, &what("uncapped"));
                let made = with_cx(|cx| loft_hull(&s, cx)).map(|m| m.body);
                is_right(made, true, 6, 1000.0, &what("hull"));
                let made =
                    with_cx(|cx| loft_sheet_planar_g1(&s[0], &s[1], End::Start, 0.0, false, cx));
                is_right(made.map(|m| m.body), false, 4, 400.0, &what("g1"));
            }
            let what = format!("{kind:?} of {l:e} to a point");
            let base = at(0.0, has());
            let one = core::slice::from_ref(&base);
            let made = with_cx(|cx| loft_to_point(one, apex, LoftEnd::Free, cx));
            is_right(made.map(|m| m.body), true, 5, 1000.0 / 3.0, &what);
            let made = with_cx(|cx| loft_hull_to_point(&base, apex, cx));
            is_right(made.map(|m| m.body), true, 5, 1000.0 / 3.0, &what);
        }
    }
}

/// So do the open ones, where the segment is one inside or at an end.
#[test]
fn open_lofts_leave_out_a_segment_shorter_than_the_resolution() {
    let open = |mut s: Vec<Segment>| {
        s.pop();
        s
    };
    for kind in KINDS {
        for l in [1e-10, 1e-7, 5e-6, 9e-6] {
            let inside = open(square(kind, l, 1));
            // from the end of the last side on
            let mut last = open(plain());
            last.push(tiny(kind, Point2::new(0.0, 10.0), -l));
            for (place, s) in [("inside", inside), ("at the end", last)] {
                let what = format!("{kind:?} of {l:e} {place}");
                for s in [
                    [at(0.0, s.clone()), at(10.0, open(plain()))],
                    [at(0.0, open(plain())), at(10.0, s.clone())],
                    [at(0.0, s.clone()), at(10.0, s.clone())],
                ] {
                    let made = with_cx(|cx| loft_open(&s, &[], cx)).map(|m| m.body);
                    is_right(made, false, 3, 300.0, &what);
                    let s = s.map(OpenSection::Flat);
                    let made = with_cx(|cx| loft_open_space(&s, cx)).map(|m| m.body);
                    is_right(made, false, 3, 300.0, &what);
                }
            }
        }
    }
}

/// A segment longer than the resolution is a side of its own, as before.
#[test]
fn a_segment_longer_than_the_resolution_keeps_its_wall() {
    for kind in [Kind::Line, Kind::Flat, Kind::Cubic] {
        for l in [1.1e-5, 1e-3] {
            let s = [at(0.0, square(kind, l, 1)), at(10.0, plain())];
            let made =
                with_cx(|cx| loft(&s, &Loft::new(LoftRules::as_saved()), cx)).map(|m| m.body);
            is_right(made, true, 7, 1000.0, &format!("{kind:?} of {l:e}"));
        }
    }
}

/// Two such segments in a row that end farther apart than the resolution cannot both go: the
/// segments beside them do not meet, and the loft says which. Where they do meet, both go.
#[test]
fn what_is_left_must_still_meet() {
    let of = |l: f64| [at(0.0, square(Kind::Line, l, 2)), at(10.0, plain())];
    let made = with_cx(|cx| loft(&of(4e-6), &Loft::new(LoftRules::as_saved()), cx)).map(|m| m.body);
    is_right(made, true, 6, 1000.0, "two that meet");
    let e = with_cx(|cx| loft(&of(9e-6), &Loft::new(LoftRules::as_saved()), cx).map(|m| m.body))
        .unwrap_err();
    let open = LoftRefusal::Open {
        section: 0,
        segment: 0,
    };
    assert_eq!(e, MakeError::Loft(LoftError::Refused(open)));
}

/// The hull reads its sections the same way: what is left of either must close.
#[test]
fn what_is_left_of_a_hulls_section_must_still_meet() {
    let hull = |l: f64, first: bool| {
        let (own, other) = (square(Kind::Line, l, 2), plain());
        let (a, b) = if first { (own, other) } else { (other, own) };
        with_cx(|cx| loft_hull(&[at(0.0, a), at(10.0, b)], cx)).map(|m| m.body)
    };
    let to_point = |l: f64| {
        let s = at(0.0, square(Kind::Line, l, 2));
        with_cx(|cx| loft_hull_to_point(&s, Point3::new(5.0, 5.0, 10.0), cx)).map(|m| m.body)
    };
    let open = |section| {
        let segment = 0;
        MakeError::Loft(LoftError::Refused(LoftRefusal::Open { section, segment }))
    };
    for (first, section) in [(true, 0), (false, 1)] {
        is_right(hull(4e-6, first), true, 6, 1000.0, "a hull that meets");
        assert_eq!(hull(9e-6, first).unwrap_err(), open(section));
    }
    is_right(
        to_point(4e-6),
        true,
        5,
        1000.0 / 3.0,
        "a pyramid that meets",
    );
    assert_eq!(to_point(9e-6).unwrap_err(), open(0));
}

/// A place on a sheet's end names the curves as given: past a column of points it is where it was, and
/// on one it is the corner there.
#[test]
fn a_place_on_an_end_past_a_column_of_points_keeps_its_place() {
    let line = |a: Point3, b: Point3| {
        let line = Line::through(a, b).unwrap();
        PatchSide::new(Curve::Line(line), Extent1d::new(0.0, 1.0).unwrap())
    };
    let strip = |y: f64| {
        let p = [0.0, 4.0, 4.0 + 4e-6, 10.0].map(|x| Point3::new(x, y, 0.0));
        vec![line(p[0], p[1]), line(p[1], p[2]), line(p[2], p[3])]
    };
    let sections = [strip(0.0), strip(5.0)];
    let frames = |segment, fraction| {
        let on = SectionPoint { segment, fraction };
        with_cx(|cx| loft_sheet_end_frames(&sections, 1, [on; 2], cx))
    };
    for (segment, fraction, x) in [(0, 0.5, 2.0), (1, 0.5, 4.0), (2, 0.0, 4.0), (2, 0.5, 7.0)] {
        for (frame, y) in frames(segment, fraction).unwrap().iter().zip([0.0, 5.0]) {
            let want = Point3::new(x, y, 0.0);
            assert!(frame.foot.distance(want) < 1e-5, "{segment}: {frame:?}");
        }
    }
    let e = frames(3, 0.5).unwrap_err();
    let off = LoftRefusal::PointOffSection { section: 0 };
    assert_eq!(e, MakeError::Loft(LoftError::Refused(off)));
}

/// Half a turn of an arc whose ends are about the resolution apart is longer than that, and so is a
/// side. Against a section with no such side it turns right round, up to its corner: that is refused,
/// though it lies over what is beside it by less than the resolution. (It was built, with edges that
/// cross.)
#[test]
fn a_tiny_side_turned_round_to_its_corner_is_refused() {
    let p = Point2::new;
    let k = 0.5523;
    let egg = |x: f64, y: f64, l: f64| {
        let q = |a: f64, b: f64| p(a + x, b + y);
        let (from, to) = (q(-12.0, 0.0), q(-12.0 + 0.6 * l, 0.8 * l));
        let mut sides = vec![
            Segment::Cubic {
                start: q(12.0, 0.0),
                c1: q(12.0, 7.0 * k),
                c2: q(12.0 * k, 7.0),
                end: q(0.0, 7.0),
            },
            Segment::Cubic {
                start: q(0.0, 7.0),
                c1: q(-12.0 * k, 7.0),
                c2: q(-12.0, 7.0 * k),
                end: from,
            },
            Segment::Cubic {
                start: to,
                c1: q(-12.0, -7.0 * k),
                c2: q(-12.0 * k, -7.0),
                end: q(0.0, -7.0),
            },
            Segment::Cubic {
                start: q(0.0, -7.0),
                c1: q(12.0 * k, -7.0),
                c2: q(12.0, -7.0 * k),
                end: q(12.0, 0.0),
            },
        ];
        if l > 0.0 {
            let middle = p(0.5 * (from.x + to.x), 0.5 * (from.y + to.y));
            sides.insert(2, Segment::arc(middle, from, to, Sense::Forward));
        }
        sides
    };
    for swapped in [false, true] {
        let mut s = [at(0.0, egg(0.0, 0.0, 9.9e-6)), at(15.0, egg(2.0, 1.0, 0.0))];
        if swapped {
            s = [at(0.0, egg(0.0, 0.0, 0.0)), at(15.0, egg(2.0, 1.0, 9.9e-6))];
        }
        let made = with_cx(|cx| {
            loft(&s, &Loft::new(LoftRules::as_saved()), cx).map(|m| m.body.faces().count())
        });
        assert!(
            matches!(
                made,
                Err(MakeError::Loft(LoftError::Refused(
                    LoftRefusal::WallsFold { .. }
                )))
            ),
            "{swapped}: {made:?}"
        );
    }
}

/// A section of points only has nothing to loft.
#[test]
fn a_section_of_tiny_segments_only_is_refused() {
    let p = Point2::new;
    let dot = vec![
        Segment::line(p(0.0, 0.0), p(4e-6, 0.0)),
        Segment::line(p(4e-6, 0.0), p(0.0, 4e-6)),
        Segment::line(p(0.0, 4e-6), p(0.0, 0.0)),
    ];
    let s = [at(0.0, plain()), at(10.0, dot)];
    let e =
        with_cx(|cx| loft(&s, &Loft::new(LoftRules::as_saved()), cx).map(|m| m.body)).unwrap_err();
    let none = LoftRefusal::Degenerate {
        section: 1,
        segment: 0,
    };
    assert_eq!(e, MakeError::Loft(LoftError::Refused(none)));
}

/// An arc from a point to itself may be meant to go right round: it is no tiny segment.
#[test]
fn an_arc_from_a_point_to_itself_is_refused() {
    let mut s = plain();
    let corner = Point2::new(10.0, 0.0);
    let whole = Segment::arc(Point2::new(13.0, 0.0), corner, corner, Sense::Forward);
    s.insert(1, whole);
    let s = [at(0.0, s), at(10.0, plain())];
    let e =
        with_cx(|cx| loft(&s, &Loft::new(LoftRules::as_saved()), cx).map(|m| m.body)).unwrap_err();
    let none = LoftRefusal::Degenerate {
        section: 0,
        segment: 1,
    };
    assert_eq!(e, MakeError::Loft(LoftError::Refused(none)));
}

/// A connector names the segments as given: past a segment left out it holds the place it did, and
/// on one it holds the corner there. (It held the place one segment on.)
#[test]
fn a_connector_past_a_tiny_segment_keeps_its_place() {
    let on = |segment, fraction| SectionPoint { segment, fraction };
    let place = |s: &Section, p: SectionPoint| {
        let of = &s.segments[p.segment];
        let q = of.start() + (of.end() - of.start()) * p.fraction;
        s.frame.origin() + *s.frame.x() * q.x + *s.frame.y() * q.y
    };
    // each point on the first section, as given, and the one on the second
    let pairs = [
        (on(2, 0.25), on(1, 0.5)),
        (on(3, 0.75), on(2, 0.5)),
        (on(4, 0.5), on(3, 0.25)),
        (on(1, 0.5), on(1, 0.25)),
        (on(1, 1.0), on(1, 0.25)),
    ];
    for l in [0.0, 5e-6] {
        for (given, to) in pairs {
            let s = [
                at(0.0, square(Kind::Line, l, 1)),
                at(10.0, square(Kind::Line, l, 0)),
            ];
            let how = Loft::new(LoftRules::as_saved()).with_connectors(vec![vec![given, to]]);
            let body = with_cx(|cx| loft(&s, &how, cx)).unwrap().body;
            let shown = with_cx(|cx| loft_connectors(&s, &how, &[], cx)).unwrap();
            let shown = shown.iter().find(|c| c.given == Some(0)).unwrap();
            for (k, p) in [given, to].into_iter().enumerate() {
                let want = place(&s[k], p);
                let got = place(&s[k], shown.points[k]);
                assert!(want.distance(got) < 1e-5, "{given:?}, {k}: {shown:?}");
                let nearest = body.vertices().map(|v| v.point().distance(want));
                let nearest = nearest.fold(f64::INFINITY, f64::min);
                assert!(nearest < 1e-5, "{given:?}, {k}: {nearest}");
            }
        }
    }
    // an open loft's too
    for l in [0.0, 5e-6] {
        for (given, to) in [pairs[0], pairs[1], pairs[3]] {
            let mut s = [
                at(0.0, square(Kind::Line, l, 1)),
                at(10.0, square(Kind::Line, l, 0)),
            ];
            for s in &mut s {
                s.segments.pop();
            }
            let how = [vec![given, to]];
            let shown = with_cx(|cx| open_connectors(&s, &how, cx)).unwrap();
            let shown = shown.iter().find(|c| c.given == Some(0)).unwrap();
            for (k, p) in [given, to].into_iter().enumerate() {
                let want = place(&s[k], p);
                let got = place(&s[k], shown.points[k]);
                assert!(want.distance(got) < 1e-5, "open {given:?}, {k}: {shown:?}");
            }
        }
    }
}

/// Sections in space given curve by curve: a column that is one point in every section has no width
/// and no face. One that is so in some only is refused: the curve matched with it has a length.
#[test]
fn a_column_of_points_is_left_out_where_the_caller_matched_the_sections() {
    let side = |a: [f64; 3], b: [f64; 3]| {
        let (a, b) = (Point3::from_array(a), Point3::from_array(b));
        let line = Curve::Line(Line::new(a, b - a).unwrap());
        PatchSide {
            curve: line,
            interval: Extent1d::new(0.0, 1.0).unwrap(),
        }
    };
    let row = |z: f64, l: f64, closed: bool| {
        let mut out = vec![
            side([0.0, 0.0, z], [10.0, 0.0, z]),
            side([10.0, 0.0, z], [10.0, l, z]),
            side([10.0, l, z], [10.0, 10.0, z]),
        ];
        if closed {
            out.push(side([10.0, 10.0, z], [0.0, 10.0, z]));
            out.push(side([0.0, 10.0, z], [0.0, 0.0, z]));
        }
        out
    };
    for l in [1e-7, 9e-6] {
        let made = with_cx(|cx| {
            loft_sheet(
                &[row(0.0, l, false), row(10.0, l, false)],
                1,
                [Leave::default(); 2],
                cx,
            )
        });
        let made = made.unwrap_or_else(|e| panic!("{l:e}: {e}"));
        let named: Vec<usize> = made
            .faces
            .faces
            .iter()
            .map(|f| f.sources[0].curve)
            .collect();
        assert_eq!(named, [0, 2]);
        is_right(Ok(made.body), false, 2, 200.0, "sheet");
        let made = with_cx(|cx| {
            loft_capped(
                &[row(0.0, l, true), row(10.0, l, true)],
                1,
                LoftRules::as_saved(),
                cx,
            )
        });
        is_right(made.map(|m| m.body), true, 6, 1000.0, "capped");
        let e = with_cx(|cx| {
            loft_sheet(
                &[row(0.0, l, false), row(10.0, 5.0, false)],
                1,
                [Leave::default(); 2],
                cx,
            )
            .map(|m| m.body)
        });
        let none = LoftRefusal::Degenerate {
            section: 0,
            segment: 1,
        };
        assert_eq!(
            e.unwrap_err(),
            MakeError::Loft(LoftError::Refused(none)),
            "{l:e}"
        );
    }
}

/// Where the columns left out are at the end of closed sections, their last curve must still meet
/// their first: it is no open sheet then.
#[test]
fn closed_sections_must_still_close_without_a_column_of_points() {
    let side = |a: [f64; 3], b: [f64; 3]| {
        let (a, b) = (Point3::from_array(a), Point3::from_array(b));
        let on = Extent1d::new(0.0, 1.0).unwrap();
        PatchSide::new(Curve::Line(Line::new(a, b - a).unwrap()), on)
    };
    // The last side ends 3 l above the corner and two of length l come down to it, each a gap below
    // the one before.
    let row = |z: f64, l: f64| {
        vec![
            side([0.0, 0.0, z], [10.0, 0.0, z]),
            side([10.0, 0.0, z], [10.0, 10.0, z]),
            side([10.0, 10.0, z], [0.0, 10.0, z]),
            side([0.0, 10.0, z], [0.0, 4.0 * l, z]),
            side([0.0, 3.0 * l, z], [0.0, 2.0 * l, z]),
            side([0.0, l, z], [0.0, 0.0, z]),
        ]
    };
    let sections = |l: f64| [row(0.0, l), row(10.0, l)];
    let sheet = |l: f64| {
        with_cx(|cx| loft_sheet(&sections(l), 1, [Leave::default(); 2], cx)).map(|m| m.body)
    };
    let capped = |l: f64| {
        with_cx(|cx| loft_capped(&sections(l), 1, LoftRules::as_saved(), cx)).map(|m| m.body)
    };
    is_right(sheet(2e-6), false, 4, 400.0, "a sheet that closes");
    is_right(capped(2e-6), true, 6, 1000.0, "a solid that closes");
    for l in [3e-6, 9e-6] {
        for section in [sheet(l), capped(l)] {
            let gap = LoftRefusal::Gap {
                section: 0,
                curve: 3,
            };
            assert_eq!(
                section.unwrap_err(),
                MakeError::Loft(LoftError::Refused(gap)),
                "{l:e}"
            );
        }
    }
}

/// Two rows with a side `h` long at a corner, matched curve by curve. Shorter than the resolution it
/// makes no wall. As long as that it is a side of its own, which the match refuses by name as before;
/// longer, it has its wall.
#[test]
fn a_side_as_long_as_the_resolution_is_not_left_out() {
    let sheet = |h: f64| {
        let row = |z: f64| {
            let at = [[0.0, 0.0], [10.0, 0.0], [10.0, h], [13.0, 10.0]];
            let at = at.map(|[x, y]| Point3::new(x, y, z));
            at.windows(2)
                .map(|w| {
                    let line = Curve::Line(Line::new(w[0], w[1] - w[0]).unwrap());
                    PatchSide::new(line, Extent1d::new(0.0, 1.0).unwrap())
                })
                .collect::<Vec<_>>()
        };
        with_cx(|cx| loft_sheet(&[row(0.0), row(10.0)], 1, [Leave::default(); 2], cx))
            .map(|m| m.body.faces().count())
    };
    assert_eq!(sheet(0.99999e-5).unwrap(), 2);
    let refused = LoftRefusal::Degenerate {
        section: 0,
        segment: 1,
    };
    assert_eq!(
        sheet(1e-5).unwrap_err(),
        MakeError::Loft(LoftError::Refused(refused))
    );
    assert_eq!(sheet(1.00001e-5).unwrap(), 3);
}
