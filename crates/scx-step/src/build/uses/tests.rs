// Written for solidcorex. Apache-2.0.
//! A body with far more edge uses than the file lists is refused with no work done; one within
//! the limit is read as it was. The work is what the build charges, not the clock.

use std::fmt::Write as _;

use scx_brep::Document;
use scx_brep::op::{Cx, NoTrace, Scratch, Settings};
use scx_num::budget::{Budget, Stop};
use scx_num::fmath;
use scx_p21::error::{Counted, Limit};
use scx_p21::{Exchange, P21Error};

use super::{ANY_BODY, TIMES_LISTED, bounded, count};
use crate::build::voids::Voids;
use crate::build::{MAX_BOUNDS, build, build_as_surfaces, build_closing_gaps, faces_of};
use crate::import::{BuildError, Built, Waits};
use crate::skeleton::REFS_AT_ONCE;
use crate::{ImportedBody, ReadOptions};

/// How the faces of a file come to share the edges of one loop.
#[derive(Clone, Copy, Debug)]
enum Shared {
    /// Many faces of one bound.
    Faces,
    /// One face listing one bound many times.
    Bounds,
    /// One face listed many times by its shell.
    Listings,
}

/// A file being written.
#[derive(Default)]
struct Text {
    data: String,
    last: u64,
}

impl Text {
    fn add(&mut self, entity: &str) -> u64 {
        self.last += 1;
        writeln!(self.data, "#{}={entity};", self.last).unwrap();
        self.last
    }

    /// The disc's plane and the loop of its rim cut into `edges` arcs, the first of them a
    /// spline near its arc: to bring a point to that is work which is charged.
    fn disc(&mut self, edges: usize) -> (u64, u64) {
        let origin = self.add("CARTESIAN_POINT('',(0.,0.,0.))");
        let z = self.add("DIRECTION('',(0.,0.,1.))");
        let x = self.add("DIRECTION('',(1.,0.,0.))");
        let axes = self.add(&format!("AXIS2_PLACEMENT_3D('',#{origin},#{z},#{x})"));
        let plane = self.add(&format!("PLANE('',#{axes})"));
        let circle = self.add(&format!("CIRCLE('',#{axes},100.)"));
        let points: Vec<u64> = (0..edges)
            .map(|k| {
                let turn = std::f64::consts::TAU * k as f64 / edges as f64;
                let (x, y) = (100.0 * fmath::cos(turn), 100.0 * fmath::sin(turn));
                self.add(&format!("CARTESIAN_POINT('',({x:?},{y:?},0.))"))
            })
            .collect();
        let vertices: Vec<u64> = points
            .iter()
            .map(|p| self.add(&format!("VERTEX_POINT('',#{p})")))
            .collect();
        let half = std::f64::consts::PI / edges as f64;
        let (x, y) = (100.0, 100.0 * fmath::sin(half) / fmath::cos(half));
        let corner = self.add(&format!("CARTESIAN_POINT('',({x:?},{y:?},0.))"));
        let spline = self.add(&format!(
            "B_SPLINE_CURVE_WITH_KNOTS('',2,(#{},#{corner},#{}),.UNSPECIFIED.,.F.,.U.,(3,3),\
             (0.,1.),.UNSPECIFIED.)",
            points[0], points[1]
        ));
        let uses: Vec<u64> = (0..edges)
            .map(|k| {
                let (a, b) = (vertices[k], vertices[(k + 1) % edges]);
                let curve = if k == 0 { spline } else { circle };
                let e = self.add(&format!("EDGE_CURVE('',#{a},#{b},#{curve},.T.)"));
                self.add(&format!("ORIENTED_EDGE('',*,*,#{e},.T.)"))
            })
            .collect();
        let rim = self.add(&format!("EDGE_LOOP('',({}))", ids(&uses)));
        (plane, rim)
    }

    /// The file whose one body is the open shell of `faces`.
    fn sheet(mut self, faces: &[u64]) -> Exchange {
        let shell = self.add(&format!("OPEN_SHELL('',({}))", ids(faces)));
        let model = self.add(&format!("SHELL_BASED_SURFACE_MODEL('',(#{shell}))"));
        self.file(model)
    }

    /// The file whose one body is the solid of the closed shell of `outer`, with a void of the faces
    /// of each of `voids`.
    fn solid(mut self, outer: &[u64], voids: &[Vec<u64>]) -> Exchange {
        let outer = self.add(&format!("CLOSED_SHELL('',({}))", ids(outer)));
        let voids: Vec<u64> = voids
            .iter()
            .map(|faces| {
                let shell = self.add(&format!("CLOSED_SHELL('',({}))", ids(faces)));
                self.add(&format!("ORIENTED_CLOSED_SHELL('',*,#{shell},.F.)"))
            })
            .collect();
        let solid = self.add(&format!("BREP_WITH_VOIDS('',#{outer},({}))", ids(&voids)));
        self.file(solid)
    }

    /// The file whose one body is `model`.
    fn file(mut self, model: u64) -> Exchange {
        let mm = self.add("(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.))");
        let rad = self.add("(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.))");
        let context = self.add(&format!(
            "(GEOMETRIC_REPRESENTATION_CONTEXT(3)\
             GLOBAL_UNIT_ASSIGNED_CONTEXT((#{mm},#{rad}))REPRESENTATION_CONTEXT('',''))"
        ));
        self.add(&format!("SHAPE_REPRESENTATION('',(#{model}),#{context})"));
        let text = format!(
            "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\n\
             FILE_NAME('','',(''),(''),'','','');\nFILE_SCHEMA(('AUTOMOTIVE_DESIGN'));\nENDSEC;\n\
             DATA;\n{}ENDSEC;\nEND-ISO-10303-21;\n",
            self.data
        );
        scx_p21::parse(&text).unwrap().exchange
    }
}

/// `list` as the references of a list.
fn ids(list: &[u64]) -> String {
    let refs: Vec<String> = list.iter().map(|i| format!("#{i}")).collect();
    refs.join(",")
}

/// A disc whose rim of `edges` arcs bounds a face `times` times, as `how` says.
fn sharing(how: Shared, times: usize, edges: usize) -> Exchange {
    let mut text = Text::default();
    let (plane, rim) = text.disc(edges);
    let bound = text.add(&format!("FACE_OUTER_BOUND('',#{rim},.T.)"));
    let mut face =
        |bounds: &[u64]| text.add(&format!("ADVANCED_FACE('',({}),#{plane},.T.)", ids(bounds)));
    let faces = match how {
        Shared::Faces => (0..times).map(|_| face(&[bound])).collect(),
        Shared::Bounds => vec![face(&vec![bound; times])],
        Shared::Listings => vec![face(&[bound]); times],
    };
    text.sheet(&faces)
}

fn body_of(ex: &Exchange) -> ImportedBody {
    let mut read = crate::read(ex, &ReadOptions::default()).unwrap();
    assert_eq!(read.bodies.len(), 1);
    read.bodies.remove(0)
}

/// A way a body is built.
type Way<'a> = dyn Fn(&mut Cx<'_>) -> Result<Built, BuildError> + 'a;

/// What `make` gives, and the work it charged.
fn charged(
    make: impl FnOnce(&mut Cx<'_>) -> Result<Built, BuildError>,
) -> (Result<Built, BuildError>, u64) {
    let (doc, settings) = (Document::default(), Settings::new());
    let (mut scratch, stop) = (Scratch::default(), Stop::new());
    let made = make(&mut Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace));
    (made, scratch.charged())
}

fn too_many(id: u64, what: Counted, count: usize, limit: usize) -> BuildError {
    P21Error::Exhausted(Limit::TooManyItems {
        id,
        what,
        count,
        limit,
    })
    .into()
}

/// The last count of uses that is read, and the next: the first is refused where it was, by the
/// shell's edges of many faces, after every face was made; the second before any work.
#[test]
fn a_body_is_read_up_to_the_limit() {
    const EDGES: usize = 100;
    let limit = TIMES_LISTED * EDGES + ANY_BODY;
    for how in [Shared::Faces, Shared::Bounds, Shared::Listings] {
        let ex = sharing(how, limit / EDGES, EDGES);
        let body = body_of(&ex);
        let (made, work) = charged(|cx| build(&ex, &body, cx));
        let why = made.unwrap_err();
        assert!(
            matches!(
                why,
                BuildError::Pending {
                    waits: Waits::NonManifold,
                    ..
                }
            ),
            "{how:?}: {why:?}"
        );
        assert!(work > 0, "{how:?}");

        let ex = sharing(how, limit / EDGES + 1, EDGES);
        let body = body_of(&ex);
        let (made, work) = charged(|cx| build(&ex, &body, cx));
        let why = too_many(body.entity, Counted::Uses, limit + EDGES, limit);
        assert_eq!(made.unwrap_err(), why, "{how:?}");
        assert_eq!(work, 0, "{how:?}");
    }
}

/// The plane of the first face of a void.
#[derive(Clone, Copy, Debug, PartialEq)]
enum First {
    /// The rim's: the void is flat.
    Rim,
    /// The rim's, written for each void about another point of it: the void is flat.
    Own,
    /// One 1 mm off the rim: the void is not flat.
    Off,
    /// None: a net of points with rows of two lengths, which cannot be read.
    Unread,
}

/// A solid of `kept` faces and `voids` voids of two faces, every one of them on one rim of `edges`
/// arcs.
fn solid_on_one_rim(kept: usize, voids: usize, edges: usize, first: First) -> Exchange {
    let mut text = Text::default();
    let (rims, rim) = text.disc(edges);
    let bound = text.add(&format!("FACE_OUTER_BOUND('',#{rim},.T.)"));
    let z = text.add("DIRECTION('',(0.,0.,1.))");
    let x = text.add("DIRECTION('',(1.,0.,0.))");
    let p = text.add("CARTESIAN_POINT('',(0.,0.,0.))");
    let rows = format!("((#{p},#{p}),(#{p}))");
    let knots = "(2,2),(2,2),(0.,1.),(0.,1.),.UNSPECIFIED.";
    let net = text.add(&format!(
        "B_SPLINE_SURFACE_WITH_KNOTS('',1,1,{rows},.UNSPECIFIED.,.F.,.F.,.F.,{knots})"
    ));
    let mut plane = |x_at: usize, z_at: usize| {
        let origin = text.add(&format!("CARTESIAN_POINT('',({x_at}.,0.,{z_at}.))"));
        let axes = text.add(&format!("AXIS2_PLACEMENT_3D('',#{origin},#{z},#{x})"));
        text.add(&format!("PLANE('',#{axes})"))
    };
    let firsts: Vec<u64> = match first {
        First::Rim => vec![rims; voids],
        First::Own => (1..=voids).map(|k| plane(k, 0)).collect(),
        First::Off => vec![plane(0, 1); voids],
        First::Unread => vec![net; voids],
    };
    let mut face = |on: u64| text.add(&format!("ADVANCED_FACE('',(#{bound}),#{on},.T.)"));
    let outer: Vec<u64> = (0..kept).map(|_| face(rims)).collect();
    let voids: Vec<Vec<u64>> = firsts.iter().map(|&p| vec![face(p), face(rims)]).collect();
    text.solid(&outer, &voids)
}

/// Of a solid with voids the faces that are kept count: a flat void's do not, any other void's do.
/// Past the limit it is refused as before, for no more work than reading its one rim takes.
#[test]
fn the_faces_that_are_kept_count() {
    const EDGES: usize = 100;
    const VOIDS: usize = 40;
    let limit = TIMES_LISTED * EDGES + ANY_BODY;
    let times = limit / EDGES + 1;
    for (outer, first) in [
        (times, First::Rim),
        (times, First::Own),
        (times, First::Off),
        (times - 2 * VOIDS, First::Off),
    ] {
        let ex = solid_on_one_rim(outer, VOIDS, EDGES, first);
        let body = body_of(&ex);
        let (made, work) = charged(|cx| build(&ex, &body, cx));
        let kept = outer + if first == First::Off { 2 * VOIDS } else { 0 };
        let why = too_many(body.entity, Counted::Uses, kept * EDGES, limit);
        assert_eq!(made.unwrap_err(), why, "{outer} faces, {first:?}");
        assert!(work <= 3 * limit as u64, "{outer} faces, {first:?}: {work}");
    }
}

/// So many flat voids on one long rim, each on a plane written for it alone, that telling them flat
/// would take the voids times the edges: the body is refused with all its uses, for work within a
/// few times the limit, each way it is built.
#[test]
fn flat_voids_times_edges_are_refused() {
    const N: usize = 2_000;
    let ex = solid_on_one_rim(1, N, N, First::Own);
    let body = body_of(&ex);
    let limit = TIMES_LISTED * N + ANY_BODY;
    let why = too_many(body.entity, Counted::Uses, (2 * N + 1) * N, limit);
    let ways: [&Way<'_>; 3] = [
        &|cx| build(&ex, &body, cx),
        &|cx| build_closing_gaps(&ex, &body, cx),
        &|cx| build_as_surfaces(&ex, &body, why.clone(), cx),
    ];
    for (k, way) in ways.into_iter().enumerate() {
        let (made, work) = charged(way);
        assert_eq!(made.unwrap_err(), why, "way {k}");
        assert!(work <= 5 * limit as u64, "way {k}: {work}");
    }
}

/// Voids on one loop are found flat for work that grows with the faces and the edges of the file,
/// not with their product: twice of both is twice the work.
#[test]
fn twice_the_flat_voids_on_one_loop_are_twice_the_work() {
    let work = |voids: usize, edges: usize| {
        let ex = solid_on_one_rim(1, voids, edges, First::Rim);
        let body = body_of(&ex);
        let (mut work, stop) = (Budget::unlimited(), Stop::new());
        let uses = count(&ex, faces_of(&body));
        let flat = Voids::new(&ex, &body, 1e-7, &uses, (&mut work, &stop)).flat(&body);
        assert_eq!(flat.unwrap().len(), voids);
        work.used()
    };
    let once = work(500, 1_000);
    assert!(once < 10_000, "{once}");
    assert!(work(1_000, 1_000) <= 2 * once);
    assert!(work(500, 2_000) <= 2 * once);
    let both = work(1_000, 2_000);
    assert!(
        (once + 1..=2 * once).contains(&both),
        "{both} against {once}"
    );

    // A budget that runs out ends it, and so does a stop.
    let ex = solid_on_one_rim(1, 500, 1_000, First::Rim);
    let body = body_of(&ex);
    let uses = count(&ex, faces_of(&body));
    let (mut work, stop) = (Budget::new(once - 1), Stop::new());
    let flat = Voids::new(&ex, &body, 1e-7, &uses, (&mut work, &stop)).flat(&body);
    assert!(matches!(flat, Err(BuildError::Exhausted(_))), "{flat:?}");
    stop.set();
    let flat = Voids::new(&ex, &body, 1e-7, &uses, (&mut work, &stop)).flat(&body);
    assert_eq!(flat, Err(BuildError::Cancelled));
}

/// Voids on a surface that cannot be read are not flat. Each is charged before it is looked at, so
/// a budget that runs out ends the search there too, and so does a stop.
#[test]
fn voids_on_no_plane_are_charged() {
    const VOIDS: usize = 50;
    let ex = solid_on_one_rim(1, VOIDS, 3, First::Unread);
    let body = body_of(&ex);
    let uses = count(&ex, faces_of(&body));
    let flat = |work: &mut Budget, stop: &Stop| {
        Voids::new(&ex, &body, 1e-7, &uses, (work, stop)).flat(&body)
    };
    let (mut work, stop) = (Budget::new(VOIDS as u64), Stop::new());
    assert!(flat(&mut work, &stop).unwrap().is_empty());
    assert_eq!(work.used(), VOIDS as u64);
    let short = flat(&mut Budget::new(VOIDS as u64 - 1), &stop);
    assert!(matches!(short, Err(BuildError::Exhausted(_))), "{short:?}");
    stop.set();
    let stopped = flat(&mut Budget::unlimited(), &stop);
    assert_eq!(stopped, Err(BuildError::Cancelled));
}

/// The ways [`Voids`] reads the loops of a body.
#[derive(Clone, Copy, Debug)]
enum Route {
    Flat,
    Facets,
}

/// How many voids `voids` finds, by `route`.
fn found(voids: &mut Voids<'_>, body: &ImportedBody, route: Route) -> Result<usize, BuildError> {
    match route {
        Route::Flat => voids.flat(body).map(|flat| flat.len()),
        Route::Facets => voids
            .exterior_facets(body)
            .map(|keep| keep.map_or(0, |k| k.len())),
    }
}

impl Text {
    /// A solid whose outer shell is a triangle on `plane`, with a void of one face for each of
    /// `voids`, a loop and its surface.
    fn voids_of(mut self, plane: u64, voids: &[(u64, u64)]) -> Exchange {
        let corners = ["0.,0.", "1.,0.", "0.,1."]
            .map(|at| self.add(&format!("CARTESIAN_POINT('',({at},0.))")));
        let triangle = self.add(&format!("POLY_LOOP('',({}))", ids(&corners)));
        let mut face = |rim: u64, on: u64| {
            let bound = self.add(&format!("FACE_OUTER_BOUND('',#{rim},.T.)"));
            self.add(&format!("ADVANCED_FACE('',(#{bound}),#{on},.T.)"))
        };
        let outer = face(triangle, plane);
        let voids: Vec<Vec<u64>> = voids.iter().map(|&(rim, on)| vec![face(rim, on)]).collect();
        self.solid(&[outer], &voids)
    }

    /// A spline surface of two rows of `poles` poles, the last of them `last`.
    fn net(&mut self, poles: usize, last: u64) -> u64 {
        let p = self.add("CARTESIAN_POINT('',(0.,0.,0.))");
        let row = vec![p; poles];
        let mut end = row.clone();
        end[poles - 1] = last;
        let (times, knots) = clamped(poles);
        self.add(&format!(
            "B_SPLINE_SURFACE_WITH_KNOTS('',1,1,(({}),({})),.UNSPECIFIED.,.F.,.F.,.U.,(2,2),\
             ({times}),(0.,1.),({knots}),.UNSPECIFIED.)",
            ids(&row),
            ids(&end)
        ))
    }

    /// A loop of two edges in z = 0: one on a spline of `poles` poles, and one on the line back.
    /// With `on` the spline is the curve of a `SURFACE_CURVE` on that surface.
    fn splined(&mut self, poles: usize, on: Option<u64>) -> u64 {
        let ends = ["0.,0.", "9.,0."].map(|at| {
            let p = self.add(&format!("CARTESIAN_POINT('',({at},0.))"));
            (p, self.add(&format!("VERTEX_POINT('',#{p})")))
        });
        let beside = self.add("CARTESIAN_POINT('',(5.,5.,0.))");
        let mut net: Vec<u64> = (0..poles).map(|k| [ends[1].0, beside][k % 2]).collect();
        (net[0], net[poles - 1]) = (ends[0].0, ends[1].0);
        let (times, knots) = clamped(poles);
        let mut curve = self.add(&format!(
            "B_SPLINE_CURVE_WITH_KNOTS('',1,({}),.UNSPECIFIED.,.F.,.U.,({times}),({knots}),\
             .UNSPECIFIED.)",
            ids(&net)
        ));
        if let Some(on) = on {
            curve = self.add(&format!("SURFACE_CURVE('',#{curve},(#{on}),.CURVE_3D.)"));
        }
        let x = self.add("DIRECTION('',(-1.,0.,0.))");
        let back = self.add(&format!("VECTOR('',#{x},1.)"));
        let line = self.add(&format!("LINE('',#{},#{back})", ends[1].0));
        let sides = [(0, 1, curve), (1, 0, line)].map(|(a, b, on)| {
            let (a, b) = (ends[a].1, ends[b].1);
            let e = self.add(&format!("EDGE_CURVE('',#{a},#{b},#{on},.T.)"));
            self.add(&format!("ORIENTED_EDGE('',*,*,#{e},.T.)"))
        });
        self.add(&format!("EDGE_LOOP('',({}))", ids(&sides)))
    }
}

/// The multiplicities and the knots of a clamped spline of degree 1 with `poles` poles.
fn clamped(poles: usize) -> (String, String) {
    let mut times = vec!["1"; poles];
    (times[0], times[poles - 1]) = ("2", "2");
    let knots: Vec<String> = (0..poles).map(|k| format!("{k}.")).collect();
    (times.join(","), knots.join(","))
}

/// A long loop is paid for before it is read, block by block, whichever way asks for it and also
/// where its last reference is bad: a budget that ends before it or inside it buys no more points
/// than it paid for, and says that it ran out, not that the loop cannot be read.
#[test]
fn a_loop_is_paid_for_before_it_is_read() {
    const N: usize = 5_000;
    for (edges, bad) in [(false, false), (false, true), (true, false), (true, true)] {
        let mut text = Text::default();
        let (plane, _) = text.disc(3);
        let a = text.add("CARTESIAN_POINT('',(0.,0.,0.))");
        let b = text.add("CARTESIAN_POINT('',(1.,0.,0.))");
        let mut list: Vec<u64> = (0..N).map(|k| [a, b][k % 2]).collect();
        if edges {
            let [v, w] = [a, b].map(|p| text.add(&format!("VERTEX_POINT('',#{p})")));
            let x = text.add("DIRECTION('',(1.,0.,0.))");
            let along = text.add(&format!("VECTOR('',#{x},1.)"));
            let line = text.add(&format!("LINE('',#{a},#{along})"));
            let e = text.add(&format!("EDGE_CURVE('',#{v},#{w},#{line},.T.)"));
            list = vec![text.add(&format!("ORIENTED_EDGE('',*,*,#{e},.T.)")); N];
        }
        if bad {
            list[N - 1] = plane;
        }
        let kind = if edges { "EDGE_LOOP" } else { "POLY_LOOP" };
        let rim = text.add(&format!("{kind}('',({}))", ids(&list)));
        let ex = text.voids_of(plane, &[(rim, plane)]);
        let body = body_of(&ex);
        let uses = count(&ex, faces_of(&body));
        for route in [Route::Flat, Route::Facets] {
            let case = format!("{kind}, bad {bad}, {route:?}");
            for grant in [0, 1, 3, 20, 1_000, 1_500, 4_000] {
                let (mut work, stop) = (Budget::new(grant), Stop::new());
                let mut voids = Voids::new(&ex, &body, 1e-7, &uses, (&mut work, &stop));
                let ended = found(&mut voids, &body, route);
                let ran_out = matches!(ended, Err(BuildError::Exhausted(_)));
                assert!(ran_out, "{case}, {grant}: {ended:?}");
                // Two points for each side of an EDGE_LOOP.
                let read = voids.seen.points as u64;
                assert!(read <= 2 * grant, "{case}, {grant}: {read}");
                assert_eq!(read > 100, grant >= 1_500, "{case}, {grant}: {read}");
            }
            let (mut work, stop) = (Budget::unlimited(), Stop::new());
            let mut voids = Voids::new(&ex, &body, 1e-7, &uses, (&mut work, &stop));
            let flat = usize::from(matches!(route, Route::Flat) && !bad);
            assert_eq!(found(&mut voids, &body, route), Ok(flat), "{case}");
            assert!(work.used() >= N as u64, "{case}: {}", work.used());

            stop.set();
            let mut voids = Voids::new(&ex, &body, 1e-7, &uses, (&mut work, &stop));
            let ended = found(&mut voids, &body, route);
            assert_eq!(ended, Err(BuildError::Cancelled), "{case}");
            assert_eq!(voids.seen.points, 0, "{case}");
        }
    }
}

/// A curve is decoded only once its poles are paid for, and its hull held against another plane only
/// once that is: a budget that ends after the ends of the loop buys none of it, though the hull is
/// there from the plane before.
#[test]
fn a_hull_is_paid_for_on_every_plane() {
    const POLES: usize = 3_000;
    const HULL: usize = 2 * (POLES - 1);
    let mut text = Text::default();
    let (plane, _) = text.disc(3);
    let origin = text.add("CARTESIAN_POINT('',(7.,0.,0.))");
    let axes = text.add(&format!("AXIS2_PLACEMENT_3D('',#{origin},$,$)"));
    let other = text.add(&format!("PLANE('',#{axes})"));
    let rim = text.splined(POLES, None);
    let ex = text.voids_of(plane, &[(rim, plane), (rim, other)]);
    let body = body_of(&ex);
    let uses = count(&ex, faces_of(&body));
    let run = |work: &mut Budget| {
        let stop = Stop::new();
        let mut voids = Voids::new(&ex, &body, 1e-7, &uses, (work, &stop));
        let flat = voids.flat(&body).map(|flat| flat.len());
        (flat, voids.seen.held, voids.seen.curves.len())
    };
    let mut all = Budget::unlimited();
    // The four ends of the two sides and the hull, on each plane; the spline and the line once.
    assert_eq!(run(&mut all), (Ok(2), 2 * (4 + HULL), 2));
    let (flat, held, _) = run(&mut Budget::new(all.used() - HULL as u64 + 10));
    assert!(matches!(flat, Err(BuildError::Exhausted(_))), "{flat:?}");
    assert_eq!(held, 4 + HULL + 4);
    let (flat, held, curves) = run(&mut Budget::new(POLES as u64));
    assert!(matches!(flat, Err(BuildError::Exhausted(_))), "{flat:?}");
    assert_eq!((held, curves), (4, 0));
}

/// Each surface is asked for once, whatever number of voids is on it, and decoded only where it is
/// written as a plane or as one trimmed: a spline surface is none, read or not.
#[test]
fn a_surface_is_read_once_and_only_as_a_plane() {
    let mut text = Text::default();
    let (plane, rim) = text.disc(3);
    let p = text.add("CARTESIAN_POINT('',(0.,0.,0.))");
    let trimmed = text.add(&format!(
        "RECTANGULAR_TRIMMED_SURFACE('',#{plane},0.,1.,0.,1.,.T.,.T.)"
    ));
    let nets = [p, plane, plane].map(|last| text.net(4, last));
    let on_net = text.add(&format!(
        "RECTANGULAR_TRIMMED_SURFACE('',#{},0.,1.,0.,1.,.T.,.T.)",
        nets[0]
    ));
    let mut surfaces = vec![plane, trimmed, on_net];
    surfaces.extend(nets);
    let voids: Vec<(u64, u64)> = (0..10)
        .flat_map(|_| surfaces.iter().map(|&on| (rim, on)))
        .collect();
    let ex = text.voids_of(plane, &voids);
    let body = body_of(&ex);
    let uses = count(&ex, faces_of(&body));
    let (mut work, stop) = (Budget::unlimited(), Stop::new());
    let mut voids = Voids::new(&ex, &body, 1e-7, &uses, (&mut work, &stop));
    assert_eq!(voids.exterior_facets(&body), Ok(None));
    assert_eq!(voids.flat(&body).unwrap().len(), 20);
    surfaces.sort_unstable();
    voids.seen.planes.sort_unstable();
    assert_eq!(voids.seen.planes, surfaces);
    voids.seen.surfaces.sort_unstable();
    assert_eq!(voids.seen.surfaces, [plane, trimmed]);
}

/// Curves on one surface pay for its poles once, as the reader keeps it, whether it reads or not.
/// Their curves in space stand either way.
#[test]
fn a_surface_curve_pays_for_its_surface() {
    const POLES: usize = 1_000;
    const VOIDS: usize = 5;
    for bad in [false, true] {
        let mut text = Text::default();
        let (plane, _) = text.disc(3);
        let p = text.add("CARTESIAN_POINT('',(0.,0.,0.))");
        let net = text.net(POLES, if bad { plane } else { p });
        let voids: Vec<(u64, u64)> = (0..VOIDS)
            .map(|_| (text.splined(4, Some(net)), plane))
            .collect();
        let ex = text.voids_of(plane, &voids);
        let body = body_of(&ex);
        let uses = count(&ex, faces_of(&body));
        let (mut work, stop) = (Budget::unlimited(), Stop::new());
        let mut voids = Voids::new(&ex, &body, 1e-7, &uses, (&mut work, &stop));
        let flat = voids.flat(&body).unwrap().len();
        assert_eq!(flat, VOIDS);
        // Its poles, its knots and their multiplicities.
        let net = 4 * POLES as u64;
        let used = work.used();
        assert!((net..2 * net).contains(&used), "{used}");
    }
}

impl Text {
    /// Two loops of the same `n` edges, each to and fro between two points of z = 0 on a
    /// `TRIMMED_CURVE` of its own line. The curves are written before the lines, so their numbers
    /// come in one run and those of the lines in the next.
    fn trimmed_twice(&mut self, n: usize) -> [u64; 2] {
        let ends = ["0.,0.", "9.,0."].map(|at| {
            let p = self.add(&format!("CARTESIAN_POINT('',({at},0.))"));
            (p, self.add(&format!("VERTEX_POINT('',#{p})")))
        });
        let x = self.add("DIRECTION('',(1.,0.,0.))");
        let along = self.add(&format!("VECTOR('',#{x},1.)"));
        let from = self.last + n as u64;
        let trims: Vec<u64> = (1..=n as u64)
            .map(|k| {
                self.add(&format!(
                    "TRIMMED_CURVE('',#{},(PARAMETER_VALUE(0.)),(PARAMETER_VALUE(9.)),.T.,\
                     .PARAMETER.)",
                    from + k
                ))
            })
            .collect();
        for _ in 0..n {
            self.add(&format!("LINE('',#{},#{along})", ends[0].0));
        }
        let sides: Vec<u64> = trims
            .iter()
            .enumerate()
            .map(|(k, on)| {
                let e = self.add(&format!(
                    "EDGE_CURVE('',#{},#{},#{on},.T.)",
                    ends[0].1, ends[1].1
                ));
                let way = ["T", "F"][k % 2];
                self.add(&format!("ORIENTED_EDGE('',*,*,#{e},.{way}.)"))
            })
            .collect();
        [(); 2].map(|()| self.add(&format!("EDGE_LOOP('',({}))", ids(&sides))))
    }
}

/// What reading a curve took is added to what is paid by itself: `N` curves, the numbers of each
/// between those of the one before, add their `2 N` entities and go through none of the others.
/// Another loop of the same curves adds none; it asks for each, a stop heard on the way.
#[test]
fn a_curve_adds_only_its_own_to_what_is_paid() {
    const N: usize = 3_000;
    let mut text = Text::default();
    let (plane, _) = text.disc(3);
    let [one, two] = text.trimmed_twice(N);
    let ex = text.voids_of(plane, &[(one, plane), (two, plane)]);
    let body = body_of(&ex);
    let uses = count(&ex, faces_of(&body));
    let run = |stop_at: Option<usize>| {
        let (mut work, stop) = (Budget::unlimited(), Stop::new());
        let mut voids = Voids::new(&ex, &body, 1e-7, &uses, (&mut work, &stop));
        voids.seen.stop_at = stop_at;
        let flat = voids.flat(&body).map(|flat| flat.len());
        let seen = &voids.seen;
        (flat, seen.curves.len(), seen.paid, seen.asked)
    };
    assert_eq!(run(None), (Ok(2), N, 2 * N, 2 * N));
    // In the second loop every curve is known.
    let (flat, read, _, asked) = run(Some(N + 10));
    assert_eq!((flat, read), (Err(BuildError::Cancelled), N));
    assert!(asked <= N + 10 + REFS_AT_ONCE, "{asked}");
}

/// A loop whose first end is off a plane is done with there: none of its curves is asked, however
/// many planes it is held against.
#[test]
fn a_loop_off_a_plane_asks_for_none_of_its_curves() {
    const N: usize = 2_000;
    const PLANES: usize = 50;
    let mut text = Text::default();
    let (plane, _) = text.disc(3);
    let [rim, _] = text.trimmed_twice(N);
    let mut voids = vec![(rim, plane)];
    for k in 1..=PLANES {
        let origin = text.add(&format!("CARTESIAN_POINT('',(0.,0.,{k}.))"));
        let axes = text.add(&format!("AXIS2_PLACEMENT_3D('',#{origin},$,$)"));
        voids.push((rim, text.add(&format!("PLANE('',#{axes})"))));
    }
    let ex = text.voids_of(plane, &voids);
    let body = body_of(&ex);
    let uses = count(&ex, faces_of(&body));
    let (mut work, stop) = (Budget::unlimited(), Stop::new());
    let mut voids = Voids::new(&ex, &body, 1e-7, &uses, (&mut work, &stop));
    // Past the uses the body may have no void is told flat.
    let _ = voids.flat(&body);
    assert_eq!((voids.seen.curves.len(), voids.seen.asked), (N, N));
    assert!(voids.seen.held > 2 * N, "{}", voids.seen.held);
}

/// Four million uses out of a file of 2,000 edges are refused with no work by every way a body is
/// built, and no face of it is built alone to be sewn.
#[test]
fn every_build_refuses_faces_times_edges_with_no_work() {
    const N: usize = 2_000;
    let ex = sharing(Shared::Faces, N, N);
    let body = body_of(&ex);
    let limit = TIMES_LISTED * N + ANY_BODY;
    let why = too_many(body.entity, Counted::Uses, N * N, limit);
    let ways: [&Way<'_>; 3] = [
        &|cx| build(&ex, &body, cx),
        &|cx| build_closing_gaps(&ex, &body, cx),
        &|cx| build_as_surfaces(&ex, &body, why.clone(), cx),
    ];
    for (k, way) in ways.into_iter().enumerate() {
        let (made, work) = charged(way);
        assert_eq!(made.unwrap_err(), why, "way {k}");
        assert_eq!(work, 0, "way {k}");
    }
    assert!(why.to_string().contains("4000000 edge uses"), "{why}");
}

/// A loop with the records of two kinds counts as the build reads it, a `POLY_LOOP` before an
/// `EDGE_LOOP`: an empty one beside the polygon hides none of its sides.
#[test]
fn a_loop_of_two_kinds_counts_as_it_is_read() {
    const POINTS: usize = 100;
    let limit = TIMES_LISTED * POINTS + ANY_BODY;
    for edge_loop in ["EDGE_LOOP('',())", "EDGE_LOOP('',$)"] {
        let file = |times: usize| {
            let mut text = Text::default();
            let (plane, _) = text.disc(3);
            let points: Vec<u64> = (0..POINTS)
                .map(|k| {
                    let turn = std::f64::consts::TAU * k as f64 / POINTS as f64;
                    let (x, y) = (100.0 * fmath::cos(turn), 100.0 * fmath::sin(turn));
                    text.add(&format!("CARTESIAN_POINT('',({x:?},{y:?},0.))"))
                })
                .collect();
            let rim = text.add(&format!("({edge_loop}POLY_LOOP('',({})))", ids(&points)));
            let bound = text.add(&format!("FACE_OUTER_BOUND('',#{rim},.T.)"));
            let faces: Vec<u64> = (0..times)
                .map(|_| text.add(&format!("ADVANCED_FACE('',(#{bound}),#{plane},.T.)")))
                .collect();
            text.sheet(&faces)
        };
        let ex = file(limit / POINTS + 1);
        let body = body_of(&ex);
        let (made, work) = charged(|cx| build(&ex, &body, cx));
        let why = too_many(body.entity, Counted::Uses, limit + POINTS, limit);
        assert_eq!((made.unwrap_err(), work), (why, 0), "{edge_loop}");
    }
}

/// A face of too many bounds is left out of the surfaces whatever its uses: here they are within
/// the limit alone, and past it with those of the faces beside it, which come in.
#[test]
fn a_face_of_too_many_bounds_does_not_count_for_the_others() {
    const GOOD: usize = 5;
    let mut text = Text::default();
    let (plane, rim) = text.disc(100);
    let bound = text.add(&format!("FACE_OUTER_BOUND('',#{rim},.T.)"));
    let mut faces: Vec<u64> = (0..GOOD)
        .map(|_| text.add(&format!("ADVANCED_FACE('',(#{bound}),#{plane},.T.)")))
        .collect();
    let p = text.add("CARTESIAN_POINT('',(0.,0.,0.))");
    let v = text.add(&format!("VERTEX_POINT('',#{p})"));
    // As few loops as may be listed that often.
    let points: Vec<u64> = (0..(MAX_BOUNDS + 1 - ANY_BODY).div_ceil(TIMES_LISTED))
        .map(|_| {
            let l = text.add(&format!("VERTEX_LOOP('',#{v})"));
            text.add(&format!("FACE_BOUND('',#{l},.T.)"))
        })
        .collect();
    let bounds: Vec<u64> = points
        .iter()
        .copied()
        .cycle()
        .take(MAX_BOUNDS + 1)
        .collect();
    let bad = text.add(&format!(
        "ADVANCED_FACE('',({}),#{plane},.T.)",
        ids(&bounds)
    ));
    faces.push(bad);
    let ex = text.sheet(&faces);
    let body = body_of(&ex);
    let of = |out: bool| faces_of(&body).filter(move |f| (f.entity == bad) == out);
    assert!(bounded(&ex, body.entity, of(true)).is_ok());
    assert!(bounded(&ex, body.entity, of(false)).is_ok());

    let why = too_many(bad, Counted::Bounds, MAX_BOUNDS + 1, MAX_BOUNDS);
    let (made, work) = charged(|cx| build(&ex, &body, cx));
    assert_eq!((made.unwrap_err(), work), (why.clone(), 0));
    let (made, _) = charged(|cx| build_as_surfaces(&ex, &body, why.clone(), cx));
    let left_out = made.unwrap().surfaces.unwrap().left_out;
    assert_eq!(left_out.len(), 1, "{left_out:?}");
    assert_eq!((left_out[0].entity, &left_out[0].why), (bad, &why));
}

/// A bound that gives its face no use, an empty loop or none at all, counts as one for each time
/// it is listed; a body of any number of its own is within the limit, so its first is named.
#[test]
fn a_bound_of_no_use_counts_as_one() {
    const BOUNDS: usize = 100;
    let limit = TIMES_LISTED + ANY_BODY;
    for entity in ["EDGE_LOOP('',())", "DIRECTION('',(0.,0.,1.))"] {
        let file = |times: usize| {
            let mut text = Text::default();
            let (plane, _) = text.disc(3);
            let l = text.add(entity);
            let bound = text.add(&format!("FACE_BOUND('',#{l},.T.)"));
            let face = text.add(&format!(
                "ADVANCED_FACE('',({}),#{plane},.T.)",
                ids(&[bound; BOUNDS])
            ));
            text.sheet(&vec![face; times])
        };
        let refused = |times: usize| {
            let ex = file(times);
            let body = body_of(&ex);
            let (made, work) = charged(|cx| build(&ex, &body, cx));
            (made.unwrap_err(), body.entity, work)
        };
        let count = |why: &BuildError| why.to_string().contains("edge uses");
        // The search for a face beside a chain looks at the one face, however often it is listed,
        // where its loops can be followed. The search for thin sides of polygons pays for each time a
        // face is listed, and for the bounds of each face once.
        let times = limit / BOUNDS;
        let (why, _, work) = refused(times);
        assert!(!count(&why), "{entity}");
        let chained = u64::from(entity.starts_with("EDGE_LOOP"));
        assert_eq!(work, chained + (times + BOUNDS) as u64, "{entity}");
        // A body with too many uses is refused before any search.
        let (why, body, work) = refused(limit / BOUNDS + 1);
        assert_eq!(work, 0, "{entity}");
        let used = (limit / BOUNDS + 1) * BOUNDS;
        assert_eq!(why, too_many(body, Counted::Uses, used, limit), "{entity}");

        let mut text = Text::default();
        let (plane, _) = text.disc(3);
        let faces: Vec<u64> = (0..=ANY_BODY)
            .map(|_| {
                let l = text.add(entity);
                let bound = text.add(&format!("FACE_BOUND('',#{l},.T.)"));
                text.add(&format!("ADVANCED_FACE('',(#{bound}),#{plane},.T.)"))
            })
            .collect();
        let ex = text.sheet(&faces);
        assert!(bounded(&ex, body, faces_of(&body_of(&ex))).is_ok());
    }
}

/// Of a body with a face of too many bounds that face is named, as where its uses are few; read
/// as surfaces, it is left out and the face beside it comes in.
#[test]
fn a_face_of_too_many_bounds_is_named_first() {
    let mut text = Text::default();
    let (plane, rim) = text.disc(50);
    let bound = text.add(&format!("FACE_OUTER_BOUND('',#{rim},.T.)"));
    let good = text.add(&format!("ADVANCED_FACE('',(#{bound}),#{plane},.T.)"));
    let bounds = vec![bound; MAX_BOUNDS + 1];
    let bad = text.add(&format!(
        "ADVANCED_FACE('',({}),#{plane},.T.)",
        ids(&bounds)
    ));
    let ex = text.sheet(&[good, bad]);
    let body = body_of(&ex);
    let why = too_many(bad, Counted::Bounds, MAX_BOUNDS + 1, MAX_BOUNDS);
    let (made, work) = charged(|cx| build(&ex, &body, cx));
    assert_eq!((made.unwrap_err(), work), (why.clone(), 0));
    let (made, _) = charged(|cx| build_as_surfaces(&ex, &body, why.clone(), cx));
    let left_out = made.unwrap().surfaces.unwrap().left_out;
    assert_eq!(left_out.len(), 1, "{left_out:?}");
    assert_eq!((left_out[0].entity, &left_out[0].why), (bad, &why));
}

/// A body of its own loops is within the limit at any size, each face listed four times too: the
/// limit grows with what the file lists.
#[test]
fn a_body_of_its_own_loops_is_within_the_limit() {
    const FACES: usize = 6_000;
    let mut text = Text::default();
    let points: Vec<u64> = (0..4)
        .map(|k| text.add(&format!("CARTESIAN_POINT('',({k}.,0.,0.))")))
        .collect();
    let faces: Vec<u64> = (0..FACES)
        .map(|_| {
            let l = text.add(&format!("POLY_LOOP('',({}))", ids(&points)));
            let bound = text.add(&format!("FACE_BOUND('',#{l},.T.)"));
            text.add(&format!("ADVANCED_FACE('',(#{bound}),#{},.T.)", points[0]))
        })
        .collect();
    let ex = text.sheet(&faces);
    let body = body_of(&ex);
    let times = |n: usize| (0..n).flat_map(|_| faces_of(&body));
    assert!(bounded(&ex, body.entity, times(TIMES_LISTED)).is_ok());
    let limit = TIMES_LISTED * 4 * FACES + ANY_BODY;
    assert_eq!(
        bounded(&ex, body.entity, times(TIMES_LISTED + 1)).unwrap_err(),
        too_many(body.entity, Counted::Uses, 5 * 4 * FACES, limit)
    );
}
