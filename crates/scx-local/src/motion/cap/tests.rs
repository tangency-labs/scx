// Written for solidcorex. Apache-2.0.
//! Which corners of a prism's fixed end a plane takes in, and what the reading is charged.

use super::*;
use scx_brep::op::{PlainCx, Settings};
use scx_num::{budget::Stop, frame::Frame, units::Length, vector2d::Point2};
use scx_planar::{Region, Segment};

const ZONE: f64 = 1e-5;
/// The heights each side of the resolution and at it.
const ABOUT: [(f64, bool); 3] = [(ZONE - 1e-9, true), (ZONE, false), (ZONE + 1e-9, false)];

/// The plane over z = 0 whose normal leans by `(sin, cos)` to +x, `h` over the corner `(0, y)`.
fn level(sin: f64, cos: f64, h: f64, y: f64) -> Level {
    Level {
        point: Point3::new(0., y, h),
        normal: Vec3::new(sin, 0., cos),
        cos: Ivl::from(cos),
        zone: ZONE,
    }
}

fn steep(h: f64, y: f64) -> Level {
    level(15_f64.sqrt() / 4., 0.25, h, y)
}

/// The corner (0, y) of a rectangle over x -1..0, y..y + 1.
fn rectangle(level: &Level, y: f64) -> Corner {
    let p = |x, dy| Point3::new(x, y + dy, 0.);
    level.corner(p(0., 0.), [p(-1., 0.), p(0., 1.)])
}

/// A ruling of 16e-6 stands 4e-6 off the plane, inside half the resolution. How far along y the
/// body is changes neither.
#[test]
fn a_shift_along_the_plane_takes_no_corner() {
    assert_eq!(rectangle(&steep(16e-6, 0.), 0.), Corner::Under);
    for far in [
        1e3,
        1e6,
        fmath::powi(2., 29),
        fmath::powi(2., 30),
        fmath::powi(2., 40),
    ] {
        let got = rectangle(&steep(16e-6, far), far);
        assert!(
            matches!(got, Corner::Under | Corner::Open),
            "{far}: {got:?}"
        );
        // What is on the plane stays on it, with nothing left out.
        let met = rectangle(&steep(0., far), far);
        assert!(
            matches!(met, Corner::On { off, thin: false } if off < 1e-20),
            "{far}: {met:?}"
        );
    }
}

#[test]
fn only_a_ruling_proved_thinner_goes() {
    for (h, goes) in ABOUT {
        // On the slope the whole of it is within half the resolution of the plane.
        let got = rectangle(&steep(h, 0.), 0.);
        assert_eq!(
            matches!(got, Corner::On { thin: true, .. }),
            goes,
            "{h}: {got:?}"
        );
        assert_eq!(got == Corner::Open, h == ZONE, "{h}: {got:?}");
        // At 45 degrees it is 7e-6 off: no edge would lie on the plane.
        let half = 0.5_f64.sqrt();
        let got = rectangle(&level(half, half, h, 0.), 0.);
        let want = if h > ZONE {
            Corner::Under
        } else {
            Corner::Open
        };
        assert_eq!(got, want, "{h}");
    }
}

/// The plane x = 0 leaning over: the corner (0, 0) past it with sides to both neighbours under
/// it, 90 degrees apart, so that the cut across the tip is `size` long.
#[test]
fn only_a_tip_proved_thinner_goes() {
    for (size, goes) in ABOUT {
        // The plane is x = -size / 2 where it cuts z = 0, and stands steep.
        let (sin, cos) = (15_f64.sqrt() / 4., 0.25);
        let plane = Level {
            point: Point3::new(-0.5 * size, 0., 0.),
            ..level(sin, cos, 0., 0.)
        };
        let p = |x, y| Point3::new(x, y, 0.);
        let got = plane.corner(p(0., 0.), [p(-1., -1.), p(-1., 1.)]);
        assert_eq!(
            matches!(got, Corner::On { thin: true, .. }),
            goes,
            "{size}: {got:?}"
        );
        assert_eq!(got == Corner::Open, size == ZONE, "{size}: {got:?}");
    }
}

/// A prism 10 high over a polygon of `n` sides round a circle of radius 10.
fn prism(n: usize, cx: &mut Cx<'_>) -> (Brep, FaceId) {
    let at = |i: usize| {
        let (s, c) = fmath::sin_cos(core::f64::consts::TAU * (i % n) as f64 / n as f64);
        Point2::new(10. * c, 10. * s)
    };
    let sides = (0..n).map(|i| Segment::line(at(i), at(i + 1))).collect();
    let region = Region::new(sides, vec![], cx.doc.resolution()).unwrap();
    let span = scx_make::Span::new(Length::from_mm(0.), Length::from_mm(10.));
    let b = scx_make::extrude(&region, &Frame::WORLD, span, cx)
        .unwrap()
        .body;
    let lid = b
        .faces()
        .find(|f| f.uses().all(|u| u.start().point().z > 5.))
        .unwrap()
        .id();
    (b, lid)
}

/// The top of [`prism`] through (0, 0, `z`), falling by `slope` along +x.
fn turned(z: f64, slope: f64) -> Surface {
    let x = Vec3::new(1., 0., -slope).normalized().unwrap().as_vec();
    let n = Vec3::new(slope, 0., 1.).normalized().unwrap().as_vec();
    let frame = Frame::new(Point3::new(0., 0., z), n, x).unwrap();
    Surface::Plane(scx_surface::Plane::new(frame))
}

/// What [`closing_end`] answers and what it charged, under a budget of `limit`.
fn closed(n: usize, to: &Surface, limit: u64) -> (Result<Option<usize>, LocalError>, u64) {
    let doc = scx_brep::Document::default();
    let mut plain = PlainCx::default();
    let (b, lid) = prism(n, &mut plain.cx(&doc));
    let mut own = PlainCx::default();
    let mut budget = Settings::new().with_budget(limit).budget();
    let with = [(lid, to.clone())];
    let made = closing_end(&b, &with, &mut own.cx(&doc), &mut budget);
    assert_eq!(own.charged(), budget.used());
    if let Ok(Some(done)) = &made {
        assert_eq!(done.report.work, budget.used());
    }
    let count = made.map(|d| d.map(|d| d.report.closed.iter().map(|c| c.faces.len()).sum()));
    (count, budget.used())
}

/// A plane clear of the other end is told by one look at each face and corner, and all of it is
/// charged, though the answer is no.
#[test]
fn a_plane_that_stays_clear_is_charged_for_the_reading() {
    for n in [16, 256, 1024] {
        let (made, work) = closed(n, &turned(10., 0.1), u64::MAX);
        assert_eq!(made.unwrap(), None);
        let n = n as u64;
        assert!((2 * n..=4 * n + 8).contains(&work), "{n}: {work}");
    }
}

#[test]
fn a_reading_past_its_budget_is_refused_by_name() {
    for limit in [0, 1, 40, 200, 300] {
        for to in [turned(10., 0.1), turned(1., 2.)] {
            let (made, work) = closed(128, &to, limit);
            let short = LocalError::from(MoveUnsupported::ClipBudget {
                face: made_face(128),
            });
            if work > limit {
                assert!(short.spent());
                assert_eq!(made.unwrap_err(), short);
                assert_eq!(work, limit + 1);
            } else {
                made.unwrap();
            }
        }
    }
    assert_eq!(closed(128, &turned(1., 2.), 40).1, 41);
}

fn made_face(n: usize) -> FaceId {
    let doc = scx_brep::Document::default();
    prism(n, &mut PlainCx::default().cx(&doc)).1
}

/// Half the walls go in one run. It is read once round the end, whatever its length.
#[test]
fn a_long_run_is_said_by_one_walk() {
    let doc = scx_brep::Document::default();
    for n in [16, 1024] {
        let (b, lid) = prism(n, &mut PlainCx::default().cx(&doc));
        let base = b
            .faces()
            .find(|f| f.uses().all(|u| u.start().point().z < 5.))
            .unwrap();
        let gone: Vec<FaceId> = b
            .faces()
            .filter(|f| {
                let x: f64 = f.uses().map(|u| u.start().point().x).sum();
                f.id() != lid && f.id() != base.id() && x > 1e-6
            })
            .map(scx_brep::Face::id)
            .collect();
        let mut steps = 0;
        let runs = used_up(base, lid, &gone, &mut || {
            steps += 1;
            Ok(())
        })
        .unwrap();
        assert_eq!(steps, gone.len() + n);
        let [run] = &runs[..] else { panic!("{runs:?}") };
        let mut want = gone.clone();
        want.sort();
        assert_eq!(run.faces.iter().map(|u| u.face).collect::<Vec<_>>(), want);
        // A stop on the way ends it there, while the walls are looked up and round the end.
        for after in [1, gone.len(), gone.len() + 7] {
            let mut left = after;
            let halted = used_up(base, lid, &gone, &mut || {
                left -= 1;
                if left == 0 {
                    Err(LocalError::Stopped)
                } else {
                    Ok(())
                }
            });
            assert_eq!((halted.unwrap_err(), left), (LocalError::Stopped, 0));
        }
    }
}

/// A stop in the reading of the corners ends it at that corner.
#[test]
fn a_stop_ends_the_reading() {
    let doc = scx_brep::Document::default();
    let (b, lid) = prism(64, &mut PlainCx::default().cx(&doc));
    for after in [1, 5, 63, 64, 70, 100] {
        let mut left = after;
        let got = plan(
            &b,
            lid,
            &turned(1., 2.),
            ZONE,
            Near::Taken(Vec3::Z),
            &mut || {
                left -= 1;
                if left == 0 {
                    Err(LocalError::Stopped)
                } else {
                    Ok(())
                }
            },
        );
        assert_eq!((got.err(), left), (Some(LocalError::Stopped), 0), "{after}");
    }
    let mut own = PlainCx::default();
    let stop = Stop::new();
    stop.set();
    let with = [(lid, turned(1., 2.))];
    let mut budget = Settings::new().budget();
    let made = closing_end(&b, &with, &mut own.cx_stopping(&doc, &stop), &mut budget);
    assert_eq!((made.err(), budget.used()), (Some(LocalError::Stopped), 0));
}

/// A reading that ends in no is in the report of the method used after it, and on its budget, for
/// a turn and for a draft.
#[test]
fn the_reading_is_carried_into_the_next_method() {
    let doc = scx_brep::Document::default();
    let n = 64;
    let (b, lid) = prism(n, &mut PlainCx::default().cx(&doc));
    let angle = fmath::atan(0.1);
    let by = crate::Motion::Rotate {
        point: Point3::new(0., 0., 10.),
        axis: scx_num::vector3d::UnitVec3::Y,
        angle,
    };
    let to = turned(10., 0.1);
    let (made, reading) = closed(n, &to, u64::MAX);
    assert_eq!(made.unwrap(), None);
    let mut plain = PlainCx::default();
    let bare = crate::replace::replace_carrying(&b, &[(lid, to)], None, &mut plain.cx(&doc))
        .unwrap()
        .report
        .work;
    let neutral =
        scx_surface::Plane::new(Frame::new(Point3::new(0., 0., 5.), Vec3::X, Vec3::Y).unwrap());
    let pull = scx_num::vector3d::UnitVec3::X;
    let mut turn = |limit| {
        let mut plain = PlainCx::with_budget(limit);
        // As before there was a choice past an end: that one reads no ends first.
        let past = crate::PastEnd::AsBefore;
        crate::move_faces_with(&b, &[lid], by, past, &mut plain.cx(&doc)).map(|d| d.report.work)
    };
    let mut draft = |limit| {
        let mut plain = PlainCx::with_budget(limit);
        crate::draft_faces(
            &b,
            &[lid],
            &neutral,
            pull,
            crate::DraftAngle::FromPull(angle),
            &mut plain.cx(&doc),
        )
        .map(|d| d.report.work)
    };
    let ways: [&mut dyn FnMut(u64) -> Result<u64, LocalError>; 2] = [&mut turn, &mut draft];
    for way in ways {
        let all = way(1 << 32).unwrap();
        assert!(all >= bare + reading, "{all}: {bare} + {reading}");
        assert_eq!(
            way(reading - 1).unwrap_err(),
            MoveUnsupported::ClipBudget { face: lid }.into()
        );
    }
}

/// The runs are grouped by then: each is looked for on the finished body, and a stop in that look
/// ends it within a block of edges.
#[test]
fn a_late_stop_ends_the_look_for_the_runs() {
    let doc = scx_brep::Document::default();
    let (b, lid) = prism(1024, &mut PlainCx::default().cx(&doc));
    let polled = |stop_at: usize| {
        let mut plain = PlainCx::default();
        let mut budget = Settings::new().budget();
        let with = [(lid, turned(1., 0.2))];
        let done = closing_end(&b, &with, &mut plain.cx(&doc), &mut budget)
            .unwrap()
            .unwrap();
        assert_eq!(done.report.closed.len(), 1);
        let edges = done.body.edges().len();
        let mut asked = 0;
        let said = done.say_used_up(&b, &[lid], || {
            asked += 1;
            if asked == stop_at {
                Err(LocalError::Stopped)
            } else {
                Ok(())
            }
        });
        (said.map(|d| d.report.warnings.len()), asked, edges)
    };
    let (said, all, edges) = polled(0);
    assert_eq!(said.unwrap(), 1);
    assert!(edges > 1024 && all > (edges - 1) / 256, "{all} of {edges}");
    for at in [1, 2, all] {
        let (said, asked, _) = polled(at);
        assert_eq!((said.unwrap_err(), asked), (LocalError::Stopped, at));
    }
}

/// The corner (0, 0) with sides back along x and y, and a plane that takes 1.2e-5 off both: the
/// cut across the tip is 1.7e-5 long. Its point slid along the plane, either way, takes nothing.
#[test]
fn a_slide_of_the_plane_in_itself_takes_no_tip() {
    let c = (1_f64 - 2e-8).sqrt();
    let n = Frame::new(Point3::ORIGIN, Vec3::new(1e-4, 1e-4, c), Vec3::X)
        .unwrap()
        .z()
        .as_vec();
    let p = |x, y| Point3::new(x, y, 0.);
    for w in [0., 1e5, fmath::powi(2., 31), fmath::powi(2., 40)] {
        for w in [w, -w] {
            let plane = Level {
                point: Point3::new(w, -w, -1.2e-9),
                normal: n,
                cos: Ivl::from(n.z),
                zone: ZONE,
            };
            let got = plane.corner(p(0., 0.), [p(-1., 0.), p(0., -1.)]);
            assert_eq!(got, Corner::Past, "{w}");
        }
    }
}

/// A corner exactly on the plane needs neither a warning nor a record.
#[test]
fn an_exact_touch_leaves_nothing_out() {
    let doc = scx_brep::Document::default();
    let mut plain = PlainCx::default();
    let (b, lid) = prism(4, &mut plain.cx(&doc));
    let mut budget = Settings::new().budget();
    let with = [(lid, turned(10., 1.))];
    let done = closing_end(&b, &with, &mut plain.cx(&doc), &mut budget)
        .unwrap()
        .unwrap();
    assert!(
        done.report.warnings.is_empty(),
        "{:?}",
        done.report.warnings
    );
    assert!(done.body.removed().is_empty());
    assert_eq!(done.body.faces().len(), 6);
}

/// The side from (0, 0, 0) to (`steps`, 0, 0) on a line whose parameter goes `steps` doubles from
/// one end to the other, cut at x = `at`.
fn cut_far(steps: u32, at: f64) -> Option<Vec<Extent1d>> {
    let doc = scx_brep::Document::default();
    let mut plain = PlainCx::default();
    let size = [f64::from(steps), 1., 1.].map(Length::from_mm);
    let b = scx_make::block(&Frame::WORLD, size, &mut plain.cx(&doc))
        .unwrap()
        .body;
    let ends = [0., f64::from(steps)].map(|x| {
        let want = Point3::new(x, 0., 0.);
        b.vertices().find(|v| v.point() == want).unwrap()
    });
    let far = Point3::new(-fmath::powi(2., 52), 0., 0.);
    let line = Line::through(far, Point3::ORIGIN).unwrap();
    let last = (0..steps).fold(1_f64, |t, _| t.next_up());
    assert_eq!([1., last].map(|t| line.point(t)), ends.map(Vertex::point));
    let on = BTreeSet::new();
    let cut = Cut {
        n: Vec3::new(0.6, 0., 0.8),
        o: Point3::new(at, 0., 0.),
        zone: ZONE,
        on: &on,
        arcs: &BTreeMap::new(),
    };
    cut.straight(&line, Extent1d::new(1., last).unwrap(), ends)
}

/// A side whose parameter has no number at the crossing, or none near it, is not cut elsewhere.
#[test]
fn a_cut_with_no_number_for_it_is_refused() {
    assert_eq!(cut_far(1, 0.5), None);
    assert_eq!(cut_far(2, 0.5), None);
    let kept = cut_far(2, 1.).unwrap();
    assert_eq!(kept, [Extent1d::new(1., 1_f64.next_up()).unwrap()]);
}

/// The farthest a curve of `b` ends from its vertex.
fn ends_off(b: &Brep) -> f64 {
    let each = b.edges().filter_map(|e| {
        let EdgeShape::Curve { curve, interval } = e.shape() else {
            return None;
        };
        let start = curve.point(interval.min()).distance(e.start().point());
        let end = curve.point(interval.max()).distance(e.end().point());
        Some(start.max(end))
    });
    each.fold(0., f64::max)
}

/// The quarter of a unit disc, 10 high, under a plane that falls along (1, 1) and stands `dz` over
/// the middle of the arc, its own point slid `w` along itself.
fn sector(w: f64, dz: f64) -> Result<Option<Done<Moved>>, LocalError> {
    let doc = scx_brep::Document::default();
    let mut plain = PlainCx::default();
    let cx = &mut plain.cx(&doc);
    let p = Point2::new;
    let sides = vec![
        Segment::line(p(0., 0.), p(1., 0.)),
        Segment::arc(p(0., 0.), p(1., 0.), p(0., 1.), Sense::Forward),
        Segment::line(p(0., 1.), p(0., 0.)),
    ];
    let region = Region::new(sides, vec![], cx.doc.resolution()).unwrap();
    let span = scx_make::Span::new(Length::from_mm(0.), Length::from_mm(10.));
    let b = scx_make::extrude(&region, &Frame::WORLD, span, cx)
        .unwrap()
        .body;
    let lid = b
        .faces()
        .find(|f| f.uses().all(|u| u.start().point().z > 5.))
        .unwrap()
        .id();
    let at = Point3::new(w, -w, 12. * 2_f64.sqrt() + dz);
    let frame = Frame::new(at, Vec3::new(12., 12., 1.), Vec3::new(1., -1., 0.)).unwrap();
    let to = Surface::Plane(scx_surface::Plane::new(frame));
    closing_end(&b, &[(lid, to)], cx, &mut Settings::new().budget())
}

/// The upper rail 2e-5 under the foot at the middle of the arc, or as much over it: the plane cuts
/// twice, 3e-3 apart, or not at all. Neither is a touch, wherever the plane's own point is.
#[test]
fn an_arc_is_touched_only_where_it_is_met_at_its_top() {
    let slides = [0., 1., 1e3, fmath::powi(2., 27), fmath::powi(2., 31)];
    for w in slides.into_iter().flat_map(|w| [w, -w]) {
        for dz in [-2e-5, -1e-5, -1e-7, 1e-7, 1e-5, 2e-5] {
            assert!(matches!(sector(w, dz), Ok(None)), "{w} {dz}");
        }
        // Clearly cut, in two places, and clearly met by none.
        let cut = sector(w, -1e-2).unwrap().unwrap();
        assert!(ends_off(&cut.body) < 1e-8, "{w}");
        assert!(sector(w, 1e-2).unwrap().is_none(), "{w}");
    }
    for w in [0., 1., -1.] {
        let met = sector(w, 0.).unwrap().unwrap();
        assert_eq!(met.body.faces().len(), 6, "{w}");
        assert!(ends_off(&met.body) < 1e-12, "{w}");
    }
    // Far out the nearest numbers may stand a rounding off: a touch then, or declined.
    for w in slides {
        if let Some(met) = sector(w, 0.).unwrap() {
            assert!(ends_off(&met.body) < 1e-8, "{w}");
        }
    }
}
