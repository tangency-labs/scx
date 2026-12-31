// Written for solidcorex. Apache-2.0.
// A user's design (47, 2026-12-26, its other sides 2026-12-27) from its plain values (PF9589): a cube
// of 20 with a boss on each of four faces, 10 high, its walls leaning in 5 degrees, each of those
// faces split by the lines of its boss's sketch, and the boss's foot rounded `r`. `boss` picks one of
// the four, which stands alone on the top here, an inner and an outer rectangle drawn round it:
//   round     d 12; the inner square of 12 touches the foot in four points;
//   ellipse   semi-axes 3 and 6; the inner rectangle of 6 x 12 touches it in four points, and the
//             outer one is `outer` - 4 by `outer`;
//   triangle  equilateral in the circle of radius 6; the inner square of 12 touches one corner of it;
//   square    12 wide; the inner square is the foot itself, so only the outer one is a new line.
// The outer rectangle is `outer` square but for the ellipse's.
//
// What the sliders change: the round's contact on the top stands t = r tan(42.5 deg) off the foot.
//   The inner lines: on the round boss and the ellipse the contact crosses them near where they touch
//   the foot as soon as there is a round; on the round boss it holds the whole inner square past
//   radius 6 sqrt(2) (r 2.712).
//   The outer lines: it crosses them from t = outer / 2 - 6 (r 2.183 at 16), and at a corner of the
//   triangle, where the walls' contacts meet 2 t out, from half that (r 1.091).
//   The cube's edges: it runs past them from t = 4 (r 4.365), the triangle's corner from t = 2
//   (r 2.183), and is cut off by the cube's sides there. The round boss's then leaves a piece of the
//   top at each corner, until it holds those too at radius 10 sqrt(2) (r 8.887). The square's
//   leaves nothing of the top as soon as it is past the edges.
// The lines only part the faces, so the solid is that of the unsplit cube.
// The case opens without that round, as a default has to build on both kernels and in both modes: solidcore refuses the round.

// a piece of the foot's round between the angles `a` and `b` of its section, by Gauss's three points in
// 200 steps: at each height the boss's outline, moved out by the round there, inside the cube's sides
fn ring(shape, r, t, a, b) {
    let sum = 0.0;
    let step = (b - a) / 200.0;
    for i in 0..200 {
        for g in [[-0.7745966692414834, 5.0], [0.0, 8.0], [0.7745966692414834, 5.0]] {
            let w = a + step * (i + 0.5 + g[0] / 2.0);
            let z = r * (1.0 - cos(w));
            let far = 6.0 + t - r * sin(w);
            let near = 6.0 - z * sin_deg(5.0) / cos_deg(5.0);
            let area = if shape == "square" {
                let half = if far < 10.0 { far } else { 10.0 };
                4.0 * (half * half - near * near)
            } else if shape == "triangle" {
                // `out` from the axis to a side, `tip` to the corner over it; from `full` down it is
                // wider than the cube
                let out = far - 3.0;
                let inn = near - 3.0;
                let tip = 2.0 * out;
                let low = if out < 10.0 { -out } else { -10.0 };
                let top = if tip < 10.0 { tip } else { 10.0 };
                let full = tip - 10.0 * sqrt(3.0);
                let full = if full > low { full } else { low };
                20.0 * (full - low) + ((tip - full) * (tip - full) - (tip - top) * (tip - top)) / sqrt(3.0)
                    - 3.0 * sqrt(3.0) * inn * inn
            } else {
                let off = if far <= 10.0 { 0.0 } else if far * far >= 200.0 { pi() * far * far - 400.0 } else {
                    let over = sqrt(far * far - 100.0);
                    4.0 * (far * far * atan(over / 10.0) - 10.0 * over)
                };
                pi() * (far * far - near * near) - off
            };
            sum += g[1] / 18.0 * step * area * r * sin(w);
        }
    }
    sum
}

// the ellipse's round past the cube's edges: along each of 400 rays square to the foot, the round's height
// over the top less the boss's own, from the contact on the wall (`from`, inside the foot) to the contact
// on the top or the cube's side. The outline `s` out is `l + s bend` long to a step of the angle, so both
// integrals over `s` are in closed form.
fn oval_ring(r, t) {
    let from = t - r * sin_deg(85.0);
    let t5 = sin_deg(5.0) / cos_deg(5.0);
    let sum = 0.0;
    for i in 0..400 {
        let at = pi() * (i + 0.5) / 200.0;
        let c = cos(at);
        let s = sin(at);
        let l = hypot(3.0 * s, 6.0 * c);
        let bend = 18.0 / (l * l);
        // to the sides at 10, by symmetry in the first quarter
        let across = (10.0 - 3.0 * abs(c)) * l / (6.0 * abs(c));
        let along = (10.0 - 6.0 * abs(s)) * l / (3.0 * abs(s));
        let end = if across < along { across } else { along };
        let end = if t < end { t } else { end };
        // under the ball, by the way from its centre: the areas and moments of its section
        let a = t - end;
        let b = t - from;
        let ha = sqrt(r * r - a * a);
        let hb = sqrt(r * r - b * b);
        let disc = (b * hb - a * ha + r * r * (asin(b / r) - asin(a / r))) / 2.0;
        let area = r * (end - from) - disc - from * from / (2.0 * t5);
        let moment = r * (end * end - from * from) / 2.0 - t * disc
            + (ha * ha * ha - hb * hb * hb) / 3.0 - from * from * from / (3.0 * t5);
        sum += (l * area + bend * moment) * pi() / 200.0;
    }
    sum
}

describe("foot_over_split_lines", "A tapered boss (round, oval, three- or four-sided) on a cube whose top is split by sketch lines round it, the foot rounded over the lines and past the cube's edges");

let r     = param("r", 0.0, #{ min: 0.0, max: 9.0, unit: "mm" });
let shape = choice("boss", "round", ["round", "ellipse", "triangle", "square"]);
let lines = choice("lines", "both", ["none", "inner", "both"]);
let outer = param("outer", 16.0, #{ min: 13.0, max: 19.0, unit: "mm" });

let up = [0.0, 0.0, 1.0];
let x  = [1.0, 0.0, 0.0];
let cube = box(frame([-10.0, -10.0, -10.0], up, x), 20.0, 20.0, 20.0);
let corner = 3.0 * sqrt(3.0);
// the circle and the ellipse each in the four arcs the inner lines cut it into where they touch it
let sag = 6.0 * (cos_deg(45.0) - 1.0);
let profile = switch shape {
    "ellipse"  => ellipse([0.0, 0.0], [3.0, 6.0], [0.0, 90.0, 180.0, 270.0]),
    "triangle" => polygon([[0.0, 6.0], [-corner, -3.0], [corner, -3.0]]),
    "square"   => polygon([[-6.0, -6.0], [6.0, -6.0], [6.0, 6.0], [-6.0, 6.0]]),
    _          => arcs([[6.0, 0.0], [0.0, 6.0], [-6.0, 0.0], [0.0, -6.0]], [sag, sag, sag, sag]),
};
let boss = tapered(frame([0.0, 0.0, 10.0], up, x), profile, 10.0, 5.0);
let body = union(cube, boss);
if lines != "none" && shape != "square" {
    let half = if shape == "ellipse" { 3.0 } else { 6.0 };
    body = imprint(body, box(frame([-half, -6.0, 5.0], up, x), 2.0 * half, 12.0, 20.0));
}
if lines == "both" {
    let half = outer / 2.0 - if shape == "ellipse" { 2.0 } else { 0.0 };
    body = imprint(body, box(frame([-half, -outer / 2.0, 5.0], up, x), 2.0 * half, outer, 20.0));
}
// The foot's area, its length, and `turn`: moved out by s, the outline holds s length + s^2 turn / 2
// more (2 pi for a smooth outline, twice the sum of cot(half the corner) for sharp corners, whose
// sides run on till they meet: the walls lean, so the upright edges are not square to the foot and
// both kernels mitre the round there).
let foot = switch shape {
    "ellipse" => {
        // its length by equal steps of the angle: exact to the last digits, as it closes
        let length = 0.0;
        for i in 0..64 {
            let at = pi() * i / 32.0;
            length += hypot(3.0 * sin(at), 6.0 * cos(at)) * pi() / 32.0;
        }
        [18.0 * pi(), length, 2.0 * pi()]
    },
    "triangle" => [27.0 * sqrt(3.0), 18.0 * sqrt(3.0), 6.0 * sqrt(3.0)],
    "square"   => [144.0, 48.0, 8.0],
    _          => [36.0 * pi(), 12.0 * pi(), 2.0 * pi()],
};
let t5 = sin_deg(5.0) / cos_deg(5.0);
let volume = 8000.0 + 10.0 * foot[0] - 50.0 * t5 * foot[1] + 1000.0 / 6.0 * t5 * t5 * foot[2];
expect(body, #{ check: "clean", volume: [volume, 0.00001] });
show(body);
if r > 0.0 {
    let t = r * sin_deg(42.5) / cos_deg(42.5);
    let phi = 42.5 * pi() / 180.0;
    let out = round(body, between(face(cube, "+z"), boss), r);
    if t <= if shape == "triangle" { 2.0 } else { 4.0 } {
        // on the top: the round's section, the kite between foot, contacts and ball centre less the
        // ball's sector, its area and its moment about the foot, carried along the foot
        let sector = r * r * phi;
        let area = r * t - sector;
        let moment = r * t * t * (3.0 - sin_deg(5.0)) / 6.0
            - sector * (t - 2.0 * r * sin(phi) / (3.0 * phi) * sin_deg(42.5));
        expect(out, #{ check: "clean", volume: [volume + foot[1] * area + foot[2] * moment, 0.0001] });
    } else if shape != "ellipse" {
        // past the cube's edges: from the top up to the wall, parted where the round comes in over
        // each place `past` it: the round boss's passes the edges and then the cube's corners, the
        // triangle's its one corner over an edge, its other two, and its side
        let past = switch shape {
            "round"    => [10.0 * sqrt(2.0) - 6.0, 4.0],
            "triangle" => [7.0, 10.0 / sqrt(3.0) - 3.0, 2.0],
            _          => [4.0],
        };
        let from = 0.0;
        let adds = 0.0;
        for p in past {
            if t > p {
                let to = asin((t - p) / r);
                adds += ring(shape, r, t, from, to);
                from = to;
            }
        }
        adds += ring(shape, r, t, from, 2.0 * phi);
        expect(out, #{ check: "clean", volume: [volume + adds, 0.0001] });
    } else {
        expect(out, #{ check: "clean", volume: [volume + oval_ring(r, t), 0.0001] });
    }
    show(out);
}
gate(#{});
