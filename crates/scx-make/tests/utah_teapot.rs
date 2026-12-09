// Written for solidcorex. Apache-2.0.
//! brep-bench integration/utah-teapot (row `BB8`): Newell's 32 bicubic Bezier patches (with
//! Crow's bottom), made four solids by stitch (body, lid, spout, handle, each closed by flat
//! faces bounded by the patches' rim cubics), then united. The handle's lower end touches the
//! body tangentially at (-2, 0, 0.9), where the section ends on a cubic NURBS rim edge of the
//! body: the union must hold that end at the touch (`faceface::spread_end`).
//!
//! Truth: the volume is the pin's, 25.995673823646733 (the bench's reference, from three other
//! kernels agreeing to 1e-9, is 25.9956738117: 4.6e-10 below); the area is the re-truthed
//! reference 52.2263896140 (PF1761: the bench's own figure came from a harness
//! area rule that under-integrated the pole rings). Body + handle alone has the independent
//! area 47.7209379599 (88, bench4 port slice 1: Gauss-Legendre over the body's (z, theta) graph
//! and the handle's kept parts, converged to 1e-10).
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

use scx_boolean::{BooleanOp, boolean, boolean_all};
use scx_brep::op::{Cx, NoTrace, PlainCx, Scratch, Settings};
use scx_brep::{Brep, Document};
use scx_mass::{Mass, MassSpec, RelAccuracy, mass};
use scx_num::budget::{Budget, Stop};
use scx_num::frame::Frame;
use scx_num::vector2d::Point2;
use scx_num::vector3d::{Point3, Vec3};
use scx_nurbs::KnotVector;
use scx_nurbs_surface::{Net, NurbsSurface};
use scx_planar::{Region, Segment};

type P = [f64; 3];

/// A bicubic Bezier patch from its 4 x 4 control points (row i, column j), as a sheet.
fn patch(p: &[[P; 4]; 4]) -> Brep {
    let doc = Document::default();
    let k = || KnotVector::new(3, vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0]).unwrap();
    let pts = p.iter().flat_map(|row| row.iter().copied()).collect();
    let s = NurbsSurface::new(k(), k(), Net::new(4, 4, pts).unwrap(), None).unwrap();
    scx_make::nurbs_sheet(s, None, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

/// A point turned a quarter turn about z, `k` times.
fn turn(p: P, k: usize) -> P {
    (0..k).fold(p, |p, _| [-p[1], p[0], p[2]])
}

/// The four patches of a ring on the profile `(r_i, z_i)`: the first from +x to -y, the others
/// it turned 90, 180 and 270 degrees about z; `row1` replaces the first patch's row 1.
fn ring(profile: [[f64; 2]; 4], row1: Option<[P; 4]>) -> Vec<Brep> {
    let mut first = profile.map(|[r, z]| {
        [
            [r, 0.0, z],
            [r, -0.56 * r, z],
            [0.56 * r, -r, z],
            [0.0, -r, z],
        ]
    });
    if let Some(row) = row1 {
        first[1] = row;
    }
    (0..4)
        .map(|k| patch(&first.map(|row| row.map(|p| turn(p, k)))))
        .collect()
}

/// The patch mirrored in the plane y = 0.
fn mirrored(p: &[[P; 4]; 4]) -> [[P; 4]; 4] {
    p.map(|row| row.map(|q| [q[0], -q[1], q[2]]))
}

fn dot(a: P, b: P) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

/// The flat sheet inside the closed loop of the cubic Beziers `curves`, all in the plane
/// through `o` spanned by the unit vectors `x` and `y`. Each curve is halved so that no piece
/// turns a half turn.
fn flat_loop(curves: &[[P; 4]], o: P, x: P, y: P) -> Brep {
    let doc = Document::default();
    let uv = |p: P| {
        let d = [p[0] - o[0], p[1] - o[1], p[2] - o[2]];
        [dot(d, x), dot(d, y)]
    };
    let pt = |q: [f64; 2]| Point2::new(q[0], q[1]);
    let mut segs = Vec::new();
    for c in curves {
        let (a, b) = scx_nurbs::bezier::split(&c.map(uv), 0.5).unwrap();
        for h in [a, b] {
            segs.push(Segment::cubic(pt(h[0]), pt(h[1]), pt(h[2]), pt(h[3])));
        }
    }
    // counter-clockwise in the plane's own coordinates (shoelace over the control polygons)
    let area: f64 = curves
        .iter()
        .flat_map(|c| (0..3).map(move |i| (uv(c[i]), uv(c[i + 1]))))
        .map(|(a, b)| a[0] * b[1] - b[0] * a[1])
        .sum();
    if area < 0.0 {
        segs = segs.iter().rev().map(Segment::reversed).collect();
    }
    let z = [
        x[1] * y[2] - x[2] * y[1],
        x[2] * y[0] - x[0] * y[2],
        x[0] * y[1] - x[1] * y[0],
    ];
    let v = |a: P| Vec3::new(a[0], a[1], a[2]);
    let frame = Frame::new(Point3::new(o[0], o[1], o[2]), v(z), v(x)).unwrap();
    let region = Region::new(segs, Vec::new(), doc.resolution()).unwrap();
    scx_make::sheet(&[region], &frame, &mut PlainCx::new().cx(&doc))
        .unwrap()
        .body
}

/// A row of a patch, and the same row of its mirror image, as a closed loop.
fn row_loop(p: &[[P; 4]; 4], i: usize) -> [[P; 4]; 2] {
    let r = p[i];
    let m = mirrored(p)[i];
    [r, [m[3], m[2], m[1], m[0]]]
}

fn unit(a: P, b: P) -> P {
    let d = [b[0] - a[0], b[1] - a[1], b[2] - a[2]];
    let l = dot(d, d).sqrt();
    d.map(|c| c / l)
}

/// The sheets sewn into one closed solid.
fn solid(sheets: &[Brep]) -> Brep {
    let doc = Document::default();
    let refs: Vec<&Brep> = sheets.iter().collect();
    let (settings, mut scratch, stop) = (
        Settings::new().with_budget(1_000_000_000),
        Scratch::new(),
        Stop::new(),
    );
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    scx_stitch::stitch(&refs, scx_stitch::Want::Solid, &mut cx)
        .unwrap()
        .done
        .body
}

/// The rim disk of radius `r` at height `z`: the loop of a ring's row of that radius.
fn disk(r: f64, z: f64) -> [[P; 4]; 4] {
    let q = [
        [r, 0.0, z],
        [r, -0.56 * r, z],
        [0.56 * r, -r, z],
        [0.0, -r, z],
    ];
    [0, 3, 2, 1].map(|k| q.map(|p| turn(p, k)))
}

/// The teapot's four solids: body, lid, spout, handle.
fn parts() -> [Brep; 4] {
    let (o, ex, ey, ez) = (
        [0.0, 0.0, 2.4],
        [1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.0, 0.0, 1.0],
    );
    // the body: rim, upper and lower body, bottom, closed by the disk inside the rim's row 0
    let mut body = ring(
        [[1.4, 2.4], [1.3375, 2.53125], [1.4375, 2.53125], [1.5, 2.4]],
        None,
    );
    body.extend(ring(
        [[1.5, 2.4], [1.75, 1.875], [2.0, 1.35], [2.0, 0.9]],
        None,
    ));
    body.extend(ring(
        [[2.0, 0.9], [2.0, 0.45], [1.5, 0.225], [1.5, 0.15]],
        None,
    ));
    body.extend(ring(
        [[1.5, 0.15], [1.5, 0.075], [1.425, 0.0], [0.0, 0.0]],
        None,
    ));
    body.push(flat_loop(&disk(1.4, 2.4), o, ex, ey));
    // the lid: knob and lid, closed by the disk inside the lid's row 3
    let knob_row = [
        [0.8, 0.0, 3.15],
        [0.8, -0.45, 3.15],
        [0.45, -0.8, 3.15],
        [0.0, -0.8, 3.15],
    ];
    let mut lid = ring(
        [[0.0, 3.15], [0.8, 3.15], [0.0, 2.85], [0.2, 2.7]],
        Some(knob_row),
    );
    lid.extend(ring(
        [[0.2, 2.7], [0.4, 2.55], [1.3, 2.55], [1.3, 2.4]],
        None,
    ));
    lid.push(flat_loop(&disk(1.3, 2.4), o, ex, ey));
    // the spout and the handle: two patches each and their mirror images, closed at each end
    let spout_lower = [
        [
            [1.7, 0.0, 1.425],
            [1.7, -0.66, 1.425],
            [1.7, -0.66, 0.6],
            [1.7, 0.0, 0.6],
        ],
        [
            [2.6, 0.0, 1.425],
            [2.6, -0.66, 1.425],
            [3.1, -0.66, 0.825],
            [3.1, 0.0, 0.825],
        ],
        [
            [2.3, 0.0, 2.1],
            [2.3, -0.25, 2.1],
            [2.4, -0.25, 2.025],
            [2.4, 0.0, 2.025],
        ],
        [
            [2.7, 0.0, 2.4],
            [2.7, -0.25, 2.4],
            [3.3, -0.25, 2.4],
            [3.3, 0.0, 2.4],
        ],
    ];
    let spout_lip = [
        [
            [2.7, 0.0, 2.4],
            [2.7, -0.25, 2.4],
            [3.3, -0.25, 2.4],
            [3.3, 0.0, 2.4],
        ],
        [
            [2.8, 0.0, 2.475],
            [2.8, -0.25, 2.475],
            [3.525, -0.25, 2.49375],
            [3.525, 0.0, 2.49375],
        ],
        [
            [2.9, 0.0, 2.475],
            [2.9, -0.15, 2.475],
            [3.45, -0.15, 2.5125],
            [3.45, 0.0, 2.5125],
        ],
        [
            [2.8, 0.0, 2.4],
            [2.8, -0.15, 2.4],
            [3.2, -0.15, 2.4],
            [3.2, 0.0, 2.4],
        ],
    ];
    let handle_upper = [
        [
            [-1.6, 0.0, 2.025],
            [-1.6, -0.3, 2.025],
            [-1.5, -0.3, 2.25],
            [-1.5, 0.0, 2.25],
        ],
        [
            [-2.3, 0.0, 2.025],
            [-2.3, -0.3, 2.025],
            [-2.5, -0.3, 2.25],
            [-2.5, 0.0, 2.25],
        ],
        [
            [-2.7, 0.0, 2.025],
            [-2.7, -0.3, 2.025],
            [-3.0, -0.3, 2.25],
            [-3.0, 0.0, 2.25],
        ],
        [
            [-2.7, 0.0, 1.8],
            [-2.7, -0.3, 1.8],
            [-3.0, -0.3, 1.8],
            [-3.0, 0.0, 1.8],
        ],
    ];
    let handle_lower = [
        [
            [-2.7, 0.0, 1.8],
            [-2.7, -0.3, 1.8],
            [-3.0, -0.3, 1.8],
            [-3.0, 0.0, 1.8],
        ],
        [
            [-2.7, 0.0, 1.575],
            [-2.7, -0.3, 1.575],
            [-3.0, -0.3, 1.35],
            [-3.0, 0.0, 1.35],
        ],
        [
            [-2.5, 0.0, 1.125],
            [-2.5, -0.3, 1.125],
            [-2.65, -0.3, 0.9375],
            [-2.65, 0.0, 0.9375],
        ],
        [
            [-2.0, 0.0, 0.9],
            [-2.0, -0.3, 0.9],
            [-1.9, -0.3, 0.6],
            [-1.9, 0.0, 0.6],
        ],
    ];
    let pair = |a: &[[P; 4]; 4], b: &[[P; 4]; 4]| {
        vec![patch(a), patch(&mirrored(a)), patch(b), patch(&mirrored(b))]
    };
    let mut spout = pair(&spout_lower, &spout_lip);
    spout.push(flat_loop(
        &row_loop(&spout_lower, 0),
        [1.7, 0.0, 0.0],
        ey,
        ez,
    ));
    spout.push(flat_loop(&row_loop(&spout_lip, 3), o, ex, ey));
    let mut handle = pair(&handle_upper, &handle_lower);
    let (a, b) = ([-1.6, 0.0, 2.025], [-1.5, 0.0, 2.25]);
    handle.push(flat_loop(&row_loop(&handle_upper, 0), a, unit(a, b), ey));
    let (a, b) = ([-2.0, 0.0, 0.9], [-1.9, 0.0, 0.6]);
    handle.push(flat_loop(&row_loop(&handle_lower, 3), a, unit(a, b), ey));
    [solid(&body), solid(&lid), solid(&spout), solid(&handle)]
}

fn measure(b: &Brep) -> Mass {
    let spec = MassSpec::new(RelAccuracy::new(1e-10).unwrap());
    mass(
        b,
        &spec,
        &mut Scratch::new(),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .unwrap()
}

fn cx_run<T>(f: impl FnOnce(&mut Cx<'_>) -> T) -> T {
    let doc = Document::default();
    let (settings, mut scratch, stop) = (Settings::new(), Scratch::new(), Stop::new());
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    f(&mut cx)
}

#[test]
fn the_utah_teapot_unites_at_truth() {
    let [body, lid, spout, handle] = parts();
    // body + handle: the handle's lower end touches the body at (-2, 0, 0.9)
    let bh = cx_run(|cx| boolean(&body, &handle, BooleanOp::Union, cx))
        .unwrap_or_else(|e| panic!("body + handle: {e:?}"))
        .body;
    let a = 47.720_937_959_9;
    let m = measure(&bh);
    assert!(
        (m.area - a).abs() <= 5e-8 * a,
        "body + handle area {} want {a}",
        m.area
    );
    let all = cx_run(|cx| boolean_all(&body, &[&lid, &spout, &handle], BooleanOp::Union, cx))
        .unwrap_or_else(|e| panic!("teapot: {e:?}"))
        .body;
    let m = measure(&all);
    let (v, a) = (25.995_673_823_646_733, 52.226_389_614_0);
    assert!(
        (m.volume - v).abs() <= 1e-9 * v,
        "volume {} want {v}",
        m.volume
    );
    assert!((m.area - a).abs() <= 5e-8 * a, "area {} want {a}", m.area);
    assert_eq!(all.faces().len(), 34, "faces as the pin");
}
