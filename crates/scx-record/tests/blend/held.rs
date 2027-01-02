// Written for solidcorex. Apache-2.0.
//! Faces of rounds held on an edge (`blend_hold_line`, format version 41): written and read they
//! are equal, and a record that is none is refused by name.

use scx_num::fmath;
use scx_surface::blend::{BlendError, HoldLine, HoldLineError, HoldSection};
use scx_surface::{ProceduralError, SurfaceError};

use super::*;

/// The round of a plane wall's top edge along x, 2 over the floor z = 0 and leaning by 0.4, held on
/// it: the floor's contact 1.5 from its foot at x = 0 and `grow` more for each millimetre. The
/// kept support first, or second.
fn on_a_line(grow: f64, kept: usize) -> Blend {
    on_a_line_with(grow, kept, HoldSection::Envelope)
}

fn on_a_line_with(grow: f64, kept: usize, section: HoldSection) -> Blend {
    let top = Point3::new(0.0, 0.0, 2.0);
    let floor = plane(Point3::ORIGIN, Vec3::Z);
    let wall = plane(top, Vec3::new(0.0, fmath::cos(0.4), fmath::sin(0.4)));
    let floor = support(
        floor,
        Side::Front,
        line_rail(Point2::new(0.0, 1.5), Vec2::new(1.0, grow)),
    );
    let wall = support(
        wall,
        Side::Front,
        line_rail(Point2::ORIGIN, Vec2::new(1.0, 0.0)),
    );
    held_with(floor, wall, x_line(top), [0.0, 10.0], kept, section)
}

/// The round held on a quarter of the circle of radius 10 in the top z = 2, the floor's contact
/// 1.5 further in.
fn on_a_circle(kept: usize) -> Blend {
    let (top, z) = (Point3::new(0.0, 0.0, 2.0), Vec3::Z);
    let edge = Circle::new(frame(top, z), mm(10.0), Sense::Forward).unwrap();
    held(
        support(plane(Point3::ORIGIN, z), Side::Front, circle_rail(8.5)),
        support(plane(top, z), Side::Front, circle_rail(10.0)),
        Curve::Circle(edge),
        [0.0, core::f64::consts::FRAC_PI_2],
        kept,
    )
}

fn held(floor: Support, wall: Support, edge: Curve, span: [f64; 2], kept: usize) -> Blend {
    held_with(floor, wall, edge, span, kept, HoldSection::Envelope)
}

fn held_with(
    floor: Support,
    wall: Support,
    edge: Curve,
    span: [f64; 2],
    kept: usize,
    section: HoldSection,
) -> Blend {
    let sides = if kept == 0 {
        [floor, wall]
    } else {
        [wall, floor]
    };
    let (budget, stop) = (&mut Budget::unlimited(), &Stop::new());
    let asked = Size::Constant(mm(3.0));
    let blend = Blend::new(sides, edge.clone(), asked, Section::Circle).unwrap();
    let least = blend.least_hold_radius_for(kept, &edge, span, section, budget, stop);
    let line = HoldLine {
        kept_support: kept,
        cliff_curve: edge,
        cliff_span: span,
        min_effective_r: least.unwrap(),
        section,
    };
    blend.with_hold_line(line, budget, stop).unwrap()
}

/// The net through the sections at `n` + 1 even places, straight between them.
fn ruled(blend: &Blend, n: usize) -> NurbsSurface<3> {
    let line = blend.hold_line().unwrap();
    let [a, b] = line.cliff_span;
    let at = |i: usize| {
        if i == n {
            b
        } else {
            a + (b - a) * (i as f64 / n as f64)
        }
    };
    let (mut points, mut weights) = (Vec::new(), Vec::new());
    for i in 0..=n {
        let s = blend.hold_line_station(at(i)).unwrap();
        let [k, p] = [s.kept_point, s.cliff_point].map(|p| p - s.section_center);
        let half = k + p;
        let apex = half * (2.0 * s.section_radius * s.section_radius / half.dot(half));
        let mut row = [
            (k, 1.0),
            (apex, half.length() / (2.0 * s.section_radius)),
            (p, 1.0),
        ];
        if line.kept_support == 1 {
            row.reverse();
        }
        for (d, w) in row {
            let q = s.section_center + d;
            points.push([q.x, q.y, q.z]);
            weights.push(w);
        }
    }
    let mut knots = vec![a];
    knots.extend((0..=n).map(at));
    knots.push(b);
    let u = KnotVector::new(1, knots).unwrap();
    let v = KnotVector::new(2, vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]).unwrap();
    let weights = Net::new(n + 1, 3, weights).unwrap();
    NurbsSurface::new(u, v, Net::new(n + 1, 3, points).unwrap(), Some(weights)).unwrap()
}

fn net(blend: &Blend, n: usize) -> BlendNet {
    net_within(blend, n, 1e-4)
}

fn net_within(blend: &Blend, n: usize, tol: f64) -> BlendNet {
    let [a, b] = blend.hold_line().unwrap().cliff_span;
    let (along, net) = (Extent1d::new(a, b).unwrap(), ruled(blend, n));
    let (budget, stop) = (&mut Budget::unlimited(), &Stop::new());
    BlendNet::from_hold_line(blend.clone(), along, tol, net, budget, stop).unwrap()
}

fn face(b: BlendSurface) -> Surface {
    Surface::Procedural(Arc::new(Procedural::new(Definition::Blend(b)).unwrap()))
}

fn blend_of(s: &Surface) -> &BlendSurface {
    let Surface::Procedural(p) = s else {
        panic!("{s:?}");
    };
    let Definition::Blend(b) = p.definition() else {
        panic!("{s:?}");
    };
    b
}

/// The five nets the tests below read: both supports kept, the radius the same along the edge and
/// not, a straight edge and a curved one.
fn nets() -> [BlendNet; 5] {
    [
        net(&on_a_line(0.0, 0), 1),
        net(&on_a_line(0.0, 1), 3),
        net(&on_a_line(0.1, 0), 64),
        net(&on_a_circle(0), 256),
        net(&on_a_circle(1), 256),
    ]
}

/// As made, mirrored, twice the size, and turned and moved.
fn places() -> [Affine; 4] {
    let (s, c) = (fmath::sin(0.7), fmath::cos(0.7));
    [
        Affine::IDENTITY,
        Affine::from_axes(Vec3::X, Vec3::Y, -Vec3::Z, Point3::ORIGIN),
        Affine::from_axes(Vec3::X * 2.0, Vec3::Y * 2.0, Vec3::Z * 2.0, Point3::ORIGIN),
        Affine::from_axes(
            Vec3::new(c, s, 0.0),
            Vec3::new(-s, c, 0.0),
            Vec3::Z,
            Point3::new(5.0, -7.0, 11.0),
        ),
    ]
}

/// The face written and read is the same in both encodings, to the bit: its blend and edge, its
/// net with what was measured of it, its placing, the part of the section it is over.
#[test]
fn a_held_face_reads_back_equal() {
    for n in nets() {
        for place in places() {
            for flip in [[false, false], [true, false], [false, true]] {
                for across in [None, Some([0.1, 0.6]), Some([0.25, 1.0])] {
                    let part = across.map(|[a, b]| Extent1d::new(a, b).unwrap());
                    let made = BlendSurface::placed_across(n.clone(), &place, flip, part).unwrap();
                    let made = face(made);
                    let (b, t) = (bin(&made), txt(&made));
                    for back in [from_bin::<Surface>(&b).unwrap(), from_txt(&t).unwrap()] {
                        assert!(back == made);
                        assert_eq!(format!("{back:?}"), format!("{made:?}"));
                        assert_eq!(back.domain(), made.domain());
                        assert!(bin(&back) == b && txt(&back) == t);
                        let (a, b) = (blend_of(&back).base(), blend_of(&made).base());
                        assert_eq!(a.sampled(), b.sampled());
                        assert!(a.bound().is_none() && a.blend().hold_line().is_some());
                    }
                }
            }
        }
    }
}

/// A placed face is the placed round: on the ball of its own definition, moved as the face is,
/// whichever way its parameters run.
#[test]
fn a_placed_face_lies_on_the_placed_balls() {
    for n in nets() {
        let [a, b] = n.blend().hold_line().unwrap().cliff_span;
        for place in places() {
            for [fu, fv] in [[false, false], [true, false], [false, true]] {
                let s = BlendSurface::placed(n.clone(), &place, [fu, fv]).unwrap();
                let k = s.scale().unwrap();
                let s = face(s);
                for (i, j) in [(0.0, 0.0), (0.3, 0.4), (1.0, 1.0)] {
                    let t = a + i * (b - a);
                    let ball = n.blend().hold_line_station(t).unwrap();
                    let uv = Point2::new(if fu { -t } else { t }, if fv { -j } else { j });
                    let r = s.point(uv).distance(place.apply(ball.center));
                    assert!((r - k * ball.effective_r).abs() <= 1.1e-4 * k, "{r}");
                }
            }
        }
    }
}

/// The kind under an older header is an unknown one, on its own and inside another surface.
#[test]
fn an_older_header_holds_no_held_face() {
    let magic = scx_record::Magic::new(*b"TEST").unwrap();
    for (section, tag, since) in [
        (HoldSection::GreatCircle, 17_u16, 41_u16),
        (HoldSection::Envelope, 18_u16, 43_u16),
    ] {
        let held = face(BlendSurface::from(net(&on_a_line_with(0.0, 0, section), 1)));
        // a blend with that face for a support, whose record holds it
        let rail = || line_rail(Point2::new(0.0, 0.5), Vec2::new(1.0, 0.0));
        let outer = Blend::new(
            [
                support(held.clone(), Side::Front, rail()),
                support(plane(Point3::ORIGIN, Vec3::Z), Side::Front, rail()),
            ],
            x_line(Point3::ORIGIN),
            Size::Constant(mm(1.0)),
            Section::Circle,
        )
        .unwrap();
        let bytes = |put: &dyn Fn(&mut Writer)| {
            let mut w = Writer::new();
            w.header(magic);
            put(&mut w);
            w.finish()
        };
        let [alone, inside] = [
            bytes(&|w| held.put(w).unwrap()),
            bytes(&|w| outer.put(w).unwrap()),
        ];
        for version in [37_u16, 40, 41, 42, scx_record::FORMAT_VERSION] {
            let read = |from: &[u8], nested: bool| {
                let mut from = from.to_vec();
                from[4..6].copy_from_slice(&version.to_le_bytes());
                let mut r = Reader::new(&from);
                assert_eq!(r.header(magic).unwrap(), version);
                if nested {
                    Blend::take(&mut r).map(|b| assert!(b == outer))
                } else {
                    Surface::take(&mut r).map(|s| assert!(s == held))
                }
            };
            for (from, nested) in [(&alone, false), (&inside, true)] {
                let got = read(from, nested);
                if version >= since {
                    got.unwrap();
                } else {
                    let cause = ReadCause::BadTag {
                        record: "surface",
                        found: tag,
                    };
                    assert_eq!(
                        got.unwrap_err().cause,
                        cause,
                        "{section:?} {version} {nested}"
                    );
                }
            }
        }
    }
}

/// A held blend on its own has no record, in either encoding: it would read back as a round of two
/// supports.
#[test]
fn a_held_blend_alone_is_not_written() {
    let b = on_a_line(0.0, 0);
    let missing = |e: WriteError| matches!(e.cause, WriteCause::NoRecord { .. });
    assert!(missing(b.put(&mut Writer::new()).unwrap_err()));
    assert!(missing(b.put(&mut TextWriter::new()).unwrap_err()));
}

/// The net's refusal in a read's cause.
fn net_cause(cause: &ReadCause) -> NetError {
    if let ReadCause::Surface(e) = cause
        && let SurfaceError::Procedural(ProceduralError::BlendNet(e)) = &**e
    {
        return *e;
    }
    panic!("{cause:?}")
}

/// A record with one value of it changed is refused, and says why, in both encodings.
#[test]
fn a_damaged_held_face_is_refused_by_name() {
    let made = face(BlendSurface::from(net(&on_a_line(0.0, 0), 1)));
    let text = txt(&made);
    let lines: Vec<&str> = text.lines().collect();
    // the line of the edge: whether the second support is the kept one, the curve, the run, and
    // the least radius
    let edge = lines
        .iter()
        .position(|l| l.starts_with("0 line") || l.starts_with("false line"))
        .unwrap_or_else(|| panic!("{text}"));
    let with = |line: usize, from_end: usize, word: &str| {
        let mut out: Vec<String> = lines.iter().map(|l| (*l).to_owned()).collect();
        let mut words: Vec<String> = out[line].split(' ').map(str::to_owned).collect();
        let at = words.len() - 1 - from_end;
        words[at] = word.to_owned();
        out[line] = words.join(" ");
        from_txt::<Surface>(&(out.join("\n") + "\n")).map(|_| ())
    };
    let held = |r: Result<(), ReadError>| match r.unwrap_err().cause {
        ReadCause::Blend(e) => match *e {
            BlendError::HoldLine(e) => e,
            e => panic!("{e:?}"),
        },
        e => match net_cause(&e) {
            NetError::HoldLine(e) => e,
            e => panic!("{e:?}"),
        },
    };
    assert!(with(edge, 0, lines[edge].split(' ').next_back().unwrap()).is_ok());
    for bad in ["-3", "2", "1"] {
        assert!(matches!(
            held(with(edge, 0, bad)),
            HoldLineError::LeastRadius { .. }
        ));
    }
    // the run's end under its start, and at it
    for bad in ["-4", "0"] {
        assert!(matches!(
            held(with(edge, 1, bad)),
            HoldLineError::Span { .. }
        ));
    }
    // the edge's run shorter than the net's
    assert!(matches!(
        held(with(edge, 1, "9")),
        HoldLineError::Outside { .. }
    ));
    // the net's own run
    assert_eq!(held(with(edge + 1, 1, "11")), HoldLineError::NetRun);
    assert!(with(edge + 1, 0, "0").is_err());
    assert!(with(edge + 1, 0, "-1").is_err());
}

/// The run of a held face's net and the part of the section it is over, out of order or with an end
/// that is NaN, are refused as any face's range is.
#[test]
fn a_held_faces_range_out_of_order_is_refused_as_any_faces() {
    let net = net(&on_a_line(0.0, 0), 1);
    let (along, tolerance) = (net.along(), net.tolerance());
    let across = Extent1d::new(0.25, 1.0).unwrap();
    let part = BlendSurface::placed_across(net, &Affine::IDENTITY, [false, false], Some(across));
    let made = face(part.unwrap());
    let bytes = bin(&made);
    // the net's run stands before its tolerance, once in the record
    let run = [along.min(), along.max(), tolerance].map(f64::to_le_bytes);
    let run = run.concat();
    let at: Vec<usize> = (0..bytes.len())
        .filter(|&i| bytes[i..].starts_with(&run))
        .collect();
    assert_eq!(at.len(), 1);
    range_is_judged(&made, at[0], along);
    // the record ends with the range across
    range_is_judged(&made, bytes.len() - 16, across);
}

/// The least radius in a record is the one its stations give, to rounding, however small: of a
/// round of 7.8e-6, zero, a negative one and an overstated one are refused in both encodings.
#[test]
fn a_small_least_radius_reads_back_exactly_or_not_at_all() {
    let top = Point3::new(0.0, 0.0, 1e-5);
    let wall = plane(top, Vec3::new(0.0, fmath::cos(0.4), fmath::sin(0.4)));
    let along = Vec2::new(1.0, 0.0);
    let blend = held(
        support(
            plane(Point3::ORIGIN, Vec3::Z),
            Side::Front,
            line_rail(Point2::new(0.0, 7.5e-6), along),
        ),
        support(wall, Side::Front, line_rail(Point2::ORIGIN, along)),
        x_line(top),
        [0.0, 10.0],
        0,
    );
    let least = blend.hold_line().unwrap().min_effective_r.mm();
    assert!((least - 7.8125e-6).abs() < 1e-18, "{least:e}");
    let made = face(BlendSurface::from(net_within(&blend, 1, 1e-10)));
    let (bytes, text) = (bin(&made), txt(&made));
    let at: Vec<usize> = (0..bytes.len() - 7)
        .filter(|&i| bytes[i..i + 8] == least.to_le_bytes())
        .collect();
    let &[at] = &at[..] else { panic!("{at:?}") };
    let lines: Vec<&str> = text.lines().collect();
    let edge = lines.iter().position(|l| l.starts_with("false line"));
    let edge = edge.unwrap();
    let read = |stated: f64| {
        let mut b = bytes.clone();
        b[at..at + 8].copy_from_slice(&stated.to_le_bytes());
        let mut l: Vec<String> = lines.iter().map(|l| (*l).to_owned()).collect();
        let (rest, _) = lines[edge].rsplit_once(' ').unwrap();
        l[edge] = format!("{rest} {stated}");
        [
            from_bin::<Surface>(&b),
            from_txt::<Surface>(&(l.join("\n") + "\n")),
        ]
    };
    for back in read(least) {
        assert!(back.unwrap() == made);
    }
    for stated in [0.0, -1e-6, -3e-6, 7.9e-6, 1.5e-5] {
        for back in read(stated) {
            let cause = back.map(|_| ()).unwrap_err().cause;
            let ReadCause::Blend(e) = &cause else {
                panic!("{stated}: {cause:?}")
            };
            assert!(
                matches!(**e, BlendError::HoldLine(HoldLineError::LeastRadius { .. })),
                "{stated}: {e:?}"
            );
        }
    }
}

/// What is asked of a face on reading is paid from the reader's budget, and stops when told to.
#[test]
fn reading_a_held_face_is_paid_for() {
    let made = face(BlendSurface::from(net(&on_a_circle(0), 256)));
    let bytes = bin(&made);
    let idle = Stop::new();
    let read = |grant: u64, stop: &Stop| {
        let mut r = Reader::new(&bytes).within(Budget::new(grant), stop);
        let got = Surface::take(&mut r).map(|s| assert!(s == made));
        (got, r.work().0.used())
    };
    let (got, all) = read(u64::MAX, &idle);
    got.unwrap();
    assert!(all > 65 + 256, "{all}");
    assert!(read(all, &idle).0.is_ok());
    // one short in the net's rows, and one short in the edge's stations
    let short = |grant| read(grant, &idle).0.unwrap_err().cause;
    assert!(matches!(net_cause(&short(all - 1)), NetError::Exhausted(_)));
    let ReadCause::Blend(e) = short(64) else {
        panic!()
    };
    assert!(matches!(
        *e,
        BlendError::HoldLine(HoldLineError::Exhausted(_))
    ));
    let set = Stop::new();
    set.set();
    let (got, used) = read(u64::MAX, &set);
    let ReadCause::Blend(e) = got.unwrap_err().cause else {
        panic!()
    };
    assert!(*e == BlendError::HoldLine(HoldLineError::Stopped) && used == 0);
}

/// `blend`'s face mirrored and twice the size, over a part of its section, its parameters running
/// back along the edge, through a net of `n` rows.
fn kept_face_of(blend: &Blend, n: usize) -> Surface {
    let place = Affine::from_axes(
        Vec3::X * 2.0,
        Vec3::Y * 2.0,
        Vec3::Z * -2.0,
        Point3::new(5.0, -7.0, 11.0),
    );
    let part = Extent1d::new(0.25, 1.0);
    face(BlendSurface::placed_across(net(blend, n), &place, [true, false], part).unwrap())
}

/// The face format version 41 keeps in both encodings ([`kept_face_of`]).
fn kept_face() -> Surface {
    kept_face_of(&on_a_line_with(0.0, 1, HoldSection::GreatCircle), 1)
}

/// The face format version 43 keeps in both encodings ([`kept_face_of`]): its radius varies.
fn kept_envelope_face() -> Surface {
    kept_face_of(&on_a_line_with(0.1, 1, HoldSection::Envelope), 64)
}

/// The record of a held face as format version 41 first wrote it reads with the values it had, and
/// is written again the same but for its header's version.
#[test]
fn a_held_face_of_version_41_reads_with_its_values() {
    let magic = scx_record::Magic::new(*b"TEST").unwrap();
    let bytes: &[u8] = include_bytes!("../data/face_v41_held_on_edge.bin");
    let text = include_str!("../data/face_v41_held_on_edge.txt");
    let mut r = Reader::new(bytes);
    assert_eq!(r.header(magic).unwrap(), 41);
    let from_bytes = Surface::take(&mut r).unwrap();
    r.finish().unwrap();
    let mut r = TextReader::new(text);
    assert_eq!(r.header(magic).unwrap(), 41);
    let from_text = Surface::take(&mut r).unwrap();
    r.finish().unwrap();
    for s in [from_bytes, from_text] {
        let b = blend_of(&s);
        assert!(b.flip() == [true, false] && b.across() == Extent1d::new(0.25, 1.0));
        assert_eq!(b.scale(), Some(2.0));
        let blend = b.base().blend();
        assert_eq!(blend.size(), &Size::Constant(mm(3.0)));
        let line = blend.hold_line().unwrap();
        assert!(line.kept_support == 1 && line.cliff_span == [0.0, 10.0]);
        assert_eq!(line.section, HoldSection::GreatCircle);
        assert_eq!(line.cliff_curve, x_line(Point3::new(0.0, 0.0, 2.0)));
        // (1.5^2 + 2^2) / 4
        assert_eq!(line.min_effective_r, mm(1.5625));
        assert_eq!(blend.hold_line_station(5.0).unwrap().effective_r, 1.5625);
        assert!(s == kept_face());
        assert!(bytes[6..] == bin(&s)[..], "the binary record changed");
        assert!(text.ends_with(&txt(&s)), "the text record changed");
    }
}

/// A varying-radius held face (`grow = 0.1`, great-circle sections) written by `main` at
/// `9a18bf7e7f` under format version 42 (`face_v42_held_grow0_1.bin`, 7,312 bytes) still reads
/// back as [`HoldSection::GreatCircle`] with the exact mid-point it was saved with, writes back
/// to the exact same bytes, and stays [`HoldSection::GreatCircle`] when rewritten under format
/// version 43.
#[test]
fn a_varying_radius_v42_great_circle_face_survives_read_and_rewrite() {
    let magic = scx_record::Magic::new(*b"TEST").unwrap();
    let v42_raw: &[u8] = include_bytes!("../data/face_v42_held_grow0_1.bin");
    assert_eq!(v42_raw.len(), 7312);
    let expected_mid = Point3::new(5.0, 0.585786437626905, 0.5857864376269047);

    // Verify the great-circle mid-point differs measurably from the envelope section (> 0.05 mm).
    let env_mid = on_a_line(0.1, 0)
        .hold_line_station(5.0)
        .unwrap()
        .point_at(0.5)
        .unwrap();
    assert!(expected_mid.distance(env_mid) > 0.05);

    // Read the raw v42 Surface record directly and also framed under a v42 file header.
    let mut r_raw = Reader::new(v42_raw);
    let read_raw = Surface::take(&mut r_raw).unwrap();
    r_raw.finish().unwrap();

    let mut v42_framed = b"TEST".to_vec();
    v42_framed.extend(42_u16.to_le_bytes());
    v42_framed.extend(v42_raw);
    let mut r_framed = Reader::new(&v42_framed);
    assert_eq!(r_framed.header(magic).unwrap(), 42);
    let read_framed = Surface::take(&mut r_framed).unwrap();
    r_framed.finish().unwrap();

    for read in [read_raw, read_framed] {
        let blend = blend_of(&read).base().blend();
        assert_eq!(blend.hold_line().unwrap().section, HoldSection::GreatCircle);
        let st = blend.hold_line_station(5.0).unwrap();
        assert!(st.effective_r_deriv.is_none());
        assert!(st.center_deriv.is_none());
        assert!(
            read.point(Point2::new(5.0, 0.5)).distance(expected_mid) < 1e-12,
            "got {:?}",
            read.point(Point2::new(5.0, 0.5))
        );
        // Rewriting raw Surface bytes reproduces the exact 7,312 v42 bytes bit-for-bit.
        assert_eq!(bin(&read), v42_raw, "the binary record changed");
        assert!(txt(&read).starts_with("blend_hold_line\n"));
        assert!(from_txt::<Surface>(&txt(&read)).unwrap() == read);

        // Rewriting under current format (43) preserves GreatCircle (`blend_hold_line`).
        let mut wb = Writer::new();
        wb.header(magic);
        read.put(&mut wb).unwrap();
        let rewritten_bin = wb.finish();
        assert_eq!(&rewritten_bin[6..], v42_raw);
        let mut r2 = Reader::new(&rewritten_bin);
        assert_eq!(r2.header(magic).unwrap(), 43);
        let reread = Surface::take(&mut r2).unwrap();
        r2.finish().unwrap();
        assert!(reread == read);
        assert_eq!(
            blend_of(&reread)
                .base()
                .blend()
                .hold_line()
                .unwrap()
                .section,
            HoldSection::GreatCircle
        );
        assert!(reread.point(Point2::new(5.0, 0.5)).distance(expected_mid) < 1e-12);
    }
}

/// A face written by version 0.13.0 (format 42) whose tolerance is exactly how far its net was
/// measured off: the great arcs are read in the same steps, so it is still within it.
#[test]
fn a_held_face_of_version_42_reads_at_its_own_tolerance() {
    let bytes: &[u8] = include_bytes!("../data/face_v42_held_at_its_tolerance.bin");
    let read = from_bin::<Surface>(bytes).unwrap();
    let blend = blend_of(&read).base().blend();
    assert_eq!(blend.hold_line().unwrap().section, HoldSection::GreatCircle);
    assert_eq!(bin(&read), bytes);
}

/// The record of a held face with the envelope's sections as format version 43 first wrote it reads
/// with the values it had, and is written again the same.
#[test]
fn a_held_face_of_version_43_reads_with_its_values() {
    let magic = scx_record::Magic::new(*b"TEST").unwrap();
    let bytes: &[u8] = include_bytes!("../data/face_v43_held_envelope.bin");
    let text = include_str!("../data/face_v43_held_envelope.txt");
    let mut r = Reader::new(bytes);
    assert_eq!(r.header(magic).unwrap(), 43);
    let from_bytes = Surface::take(&mut r).unwrap();
    r.finish().unwrap();
    let mut r = TextReader::new(text);
    assert_eq!(r.header(magic).unwrap(), 43);
    let from_text = Surface::take(&mut r).unwrap();
    r.finish().unwrap();
    for s in [from_bytes, from_text] {
        let b = blend_of(&s);
        assert!(b.flip() == [true, false] && b.across() == Extent1d::new(0.25, 1.0));
        assert_eq!(b.scale(), Some(2.0));
        let line = b.base().blend().hold_line().unwrap();
        assert!(line.kept_support == 1 && line.cliff_span == [0.0, 10.0]);
        assert_eq!(line.section, HoldSection::Envelope);
        assert_eq!(line.min_effective_r, mm(1.5625));
        // the floor's contact is 2 from the edge's foot at x = 5: r = (2^2 + 2^2) / 4, r' = 0.1
        // and C' = (1, 0.1, 0.1)
        let st = b.base().blend().hold_line_station(5.0).unwrap();
        assert!((st.effective_r - 2.0).abs() < 1e-12);
        let want = 2.0 * (1.0 - 0.01 / 1.02_f64).sqrt();
        assert!((st.section_radius - want).abs() < 1e-12);
        assert!(s == kept_envelope_face());
        assert!(bytes[6..] == bin(&s)[..], "the binary record changed");
        assert!(text.ends_with(&txt(&s)), "the text record changed");
    }
}

/// A strongly tapering varying-radius held face (`|r'/|C'|| ~ 0.35..0.60`) round-trips bit-for-bit
/// in binary and text under `FORMAT_VERSION` (43, `blend_hold_envelope`), and every evaluated
/// point on the read-back surface satisfies both the sphere and the envelope equation.
#[test]
fn a_varying_radius_envelope_face_round_trips_in_v43() {
    assert_eq!(scx_record::FORMAT_VERSION, 43);
    let top = Point3::new(0.0, 0.0, 2.0);
    let floor = plane(Point3::ORIGIN, Vec3::Z);
    let wall = plane(top, Vec3::new(0.0, fmath::cos(0.4), fmath::sin(0.4)));
    let blend = held(
        support(
            floor,
            Side::Front,
            line_rail(Point2::new(0.0, 2.0), Vec2::new(1.0, 0.4)),
        ),
        support(
            wall,
            Side::Front,
            line_rail(Point2::ORIGIN, Vec2::new(1.0, 0.0)),
        ),
        x_line(top),
        [0.0, 5.0],
        0,
    );
    let made = face(BlendSurface::from(net(&blend, 64)));
    let (b, t) = (bin(&made), txt(&made));
    assert!(t.starts_with("blend_hold_envelope\n"));
    for back in [
        from_bin::<Surface>(&b).unwrap(),
        from_txt::<Surface>(&t).unwrap(),
    ] {
        assert!(back == made);
        assert_eq!(bin(&back), b);
        assert_eq!(txt(&back), t);
        let back_blend = blend_of(&back).base().blend();
        assert_eq!(
            back_blend.hold_line().unwrap().section,
            HoldSection::Envelope
        );
        for u in [0.5, 2.5, 4.5] {
            let st = back_blend.hold_line_station(u).unwrap();
            assert!(st.section_radius < st.effective_r - 0.05);
            let r_d = st.effective_r_deriv.unwrap();
            let c_d = st.center_deriv.unwrap();
            for v in [0.0, 0.25, 0.5, 0.75, 1.0] {
                let p = back.point(Point2::new(u, v));
                let sphere_err = (p.distance(st.center) - st.effective_r).abs();
                let env_err = ((p - st.center).dot(c_d) + st.effective_r * r_d).abs();
                assert!(
                    sphere_err <= 1.1e-4 && env_err <= 2e-4,
                    "u={u} v={v}: sphere={sphere_err:e} env={env_err:e}"
                );
            }
        }
    }
}
