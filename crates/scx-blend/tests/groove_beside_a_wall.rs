// Written for solidcorex. Apache-2.0.
//! A round along the end of a groove's hollow floor in a disc's flat side, at the vertex where a
//! leaning wall stands along the floor's flat start (row `PF9632`).
//!
//! Five edges meet there: the floor's end, the wall's foot and upright, the crease between the
//! half disc's leaning rim and the disc's wall, and the disc's own upright below. No one face joins the
//! round's two sides, and the wall is the cliff: its plane, carried on down, closes the round.

#![allow(clippy::unwrap_used)]

use super::sc::{arc, cut, edge_at, extrude_in, line, mm, p2, rel, sound, union, vol, with_cx};
use scx_blend::{BlendAsk, InsertError, Size, blend};
use scx_brep::op::{Cx, NoTrace, Proofs, Scratch, Settings};
use scx_brep::{Brep, Document, EdgeId};
use scx_num::budget::Stop;
use scx_num::fmath;
use scx_num::frame::{Frame, Sense};
use scx_num::vector3d::{Point3, Vec3};
use scx_planar::{Corner, Region, Segment};
use scx_surface::blend::Section;

/// Where the part stands: the images of the three axes, at the origin.
type Place = [[f64; 3]; 3];

const LEVEL: Place = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
/// Each axis turned to the next. (At a turn about no axis of the coordinates this end is refused by
/// name, as the end of a flat floor beside the same wall is.)
const TURNED: Place = [[0.0, 1.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]];

fn at(place: &Place, p: [f64; 3]) -> [f64; 3] {
    let [a, b, c] = *place;
    let sum = |x: f64, y: f64, z: f64| p[0] * x + p[1] * y + p[2] * z;
    [
        sum(a[0], b[0], c[0]),
        sum(a[1], b[1], c[1]),
        sum(a[2], b[2], c[2]),
    ]
}

fn framed(place: &Place, origin: [f64; 3], z: [f64; 3], x: [f64; 3]) -> Frame {
    let [o, z, x] = [origin, z, x].map(|p| at(place, p));
    let way = |d: [f64; 3]| Vec3::new(d[0], d[1], d[2]);
    Frame::new(Point3::new(o[0], o[1], o[2]), way(z), way(x)).unwrap()
}

/// A disc of radius 18 with a tip at (6, 25), z from -10 to 10, cut by a groove along x: level in
/// front of y = 0, then a floor of radius 5 turning up by 60 degrees into a flat ramp. In front of
/// y = 0 stands a half disc 10 high, its walls leaning in by `lean` degrees. With it the floor's
/// end in the tip's flat side.
fn part(place: &Place, lean: f64) -> (Brep, EdgeId) {
    let d = 18.0_f64;
    let bearing = fmath::atan2(25.0, 6.0) - fmath::acos(d / 661.0_f64.sqrt());
    let touch = p2(d * fmath::cos(bearing), d * fmath::sin(bearing));
    let up = [0.0, 0.0, 1.0];
    let x = [1.0, 0.0, 0.0];
    let disc = extrude_in(
        &framed(place, [0.0, 0.0, -10.0], up, x),
        vec![
            Segment::arc(p2(0.0, 0.0), p2(-d, 0.0), touch, Sense::Forward),
            Segment::line(touch, p2(6.0, 25.0)),
            Segment::line(p2(6.0, 25.0), p2(-d, 0.0)),
        ],
        vec![],
        0.0,
        20.0,
    );
    let turn = 60.0_f64.to_radians();
    let (s, c) = (fmath::sin(turn), fmath::cos(turn));
    let low = [5.0 * s, 5.0 * (1.0 - c)];
    let high = [low[0] + (15.0 - low[1]) * c / s, 15.0];
    let groove = extrude_in(
        &framed(place, [-40.0, 0.0, 0.0], x, [0.0, 1.0, 0.0]),
        vec![
            arc([0.0, 5.0], 5.0, -core::f64::consts::FRAC_PI_2, turn),
            line(low, high),
            line(high, [-30.0, 15.0]),
            line([-30.0, 15.0], [-30.0, 0.0]),
            line([-30.0, 0.0], [0.0, 0.0]),
        ],
        vec![],
        0.0,
        80.0,
    );
    let half = with_cx(|cx| {
        let rim = vec![
            Segment::arc(p2(0.0, 0.0), p2(-d, 0.0), p2(d, 0.0), Sense::Forward),
            Segment::line(p2(d, 0.0), p2(-d, 0.0)),
        ];
        let region = Region::new(rim, vec![], cx.doc.resolution()).unwrap();
        let taper = scx_taper::Taper::new(lean.to_radians(), Corner::Extend);
        let span = scx_make::Span::new(mm(0.0), mm(10.0));
        let foot = framed(place, [0.0; 3], up, x);
        scx_taper::extrude(&region, &foot, span, taper, cx)
            .unwrap()
            .body
    });
    let body = union(&cut(&disc, &groove), &half);
    let (y, z) = (
        5.0 * fmath::sin(0.5 * turn),
        5.0 * (1.0 - fmath::cos(0.5 * turn)),
    );
    let edge = edge_at(&body, at(place, [-d + 24.0 / 25.0 * y, y, z]));
    (body, edge)
}

fn rounded(body: &Brep, edge: EdgeId, r: f64, proofs: Proofs) -> Result<Brep, InsertError> {
    let (doc, stop, mut scratch) = (Document::default(), Stop::new(), Scratch::new());
    let mut settings = Settings::new();
    settings.proofs = proofs;
    let ask = BlendAsk {
        edges: vec![edge],
        size: Size::Radius(mm(r)),
        section: Section::Circle,
    };
    let mut cx = Cx::new(&doc, &settings, &mut scratch, &stop, &NoTrace);
    blend(body, &[ask], &mut cx).map(|made| made.done.body)
}

/// The volumes taken are the flux of `(x - x_side(y), 0, 0)` through the round alone, by Gauss sums over
/// the ball's path, made by no kernel: the field has divergence 1, is zero on the flat side and runs along the
/// floor, the ramp and the wall's plane. The floor's cylinder is carried on past both its ends, and the
/// round is cut by the wall's plane at the one and the ramp's at the other.
#[test]
fn a_round_on_a_groove_floors_end_stops_on_the_wall_beside_it() {
    let sizes = [
        (LEVEL, 5.0, 0.5, 1.193_211_4),
        (LEVEL, 5.0, 1.0, 5.518_190_4),
        (LEVEL, 5.0, 1.5, 13.805_347_1),
        (LEVEL, 5.0, 2.0, 26.739_983_1),
        (LEVEL, 5.0, 2.5, 44.934_057_0),
        (LEVEL, 2.0, 1.0, 5.521_319_0),
        (LEVEL, 2.0, 2.0, 26.762_827_7),
        (TURNED, 5.0, 2.0, 26.739_983_1),
    ];
    for (place, lean, r, want) in sizes {
        let (body, edge) = part(&place, lean);
        for proofs in [Proofs::Sample, Proofs::Prove] {
            let case = format!("{place:?}, lean {lean}, r {r}, {proofs:?}");
            let out = rounded(&body, edge, r, proofs).unwrap();
            sound(&case, &out);
            let got = vol(&body) - vol(&out);
            assert!(rel(got, want) < 1e-5, "{case}: took {got}, not {want}");
        }
    }
}
