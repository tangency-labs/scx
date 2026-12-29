// Written for solidcorex. Apache-2.0.
//! Independent local certificate for ruled strips with circular or elliptic sections.
use super::{
    AngleAxis, Brep, Curve2, EdgeShape, FaceRecord, Ivl, Net, ParamAxis, ROUND, Strip, U, UseGeom,
    V, continuation, coordinate,
};

// Two end sections independently describe an affine image of a rational
// circular extrusion. They supply a second coordinate frame, never a
// replacement surface. No points are estimated from the NURBS under test.
#[derive(Clone, Copy, Debug, PartialEq)]
struct Section {
    centre: [f64; 3],
    x: [f64; 3],
    y: [f64; 3],
    phase: f64,
    period: f64,
    v: f64,
}

fn sections(body: &Brep, face: &FaceRecord, axis: ParamAxis) -> Option<[Section; 2]> {
    use scx_curve::Curve;
    let mut rings = Vec::with_capacity(2);
    for u in face.loops.iter().flat_map(|lp| &lp.uses) {
        let UseGeom::Pcurve {
            curve: Curve2::AngleLine(pc),
            ..
        } = &u.geom
        else {
            continue;
        };
        if pc.rate() != 0. || !pc.arcs().is_turn() || (pc.axis() == AngleAxis::U) != (axis == U) {
            continue;
        }
        let EdgeShape::Curve { curve, .. } = body.edge(u.edge)?.shape() else {
            return None;
        };
        let (frame, rx, ry, sense) = match curve {
            Curve::Circle(c) => (c.frame(), c.radius().mm(), c.radius().mm(), c.sense()),
            Curve::Ellipse(c) => (c.frame(), c.semi_x().mm(), c.semi_y().mm(), c.sense()),
            _ => return None,
        };

        let x = frame.x() * rx;
        let y = frame.y() * (ry * sense.sign() * pc.sense().sign());
        let row = Section {
            centre: frame.origin().to_array(),
            x: x.to_array(),
            y: y.to_array(),
            phase: pc.start(),
            period: pc.arcs().length(),
            v: pc.other(),
        };
        if !rings.contains(&row) {
            if rings.len() == 2 {
                return None;
            }
            rings.push(row);
        }
    }
    let [p, q] = rings.as_slice() else {
        return None;
    };
    if p.phase != q.phase
        || p.x != q.x
        || p.y != q.y
        || p.period != q.period
        || p.v == q.v
        || p.centre == q.centre
    {
        return None;
    }
    Some(if p.v < q.v { [*p, *q] } else { [*q, *p] })
}

// The blossom of one standard quarter arc, including simple inserted
// knots. The knot arguments, not equal divisions in angle, determine
// the two Bernstein factors. Only intervals inside one quadrant qualify.
fn radial(s: f64, t: f64, period: f64) -> Option<[f64; 2]> {
    let q = 0.25 * period;
    let k = ((s + (t - s) * 0.5) / q).floor();
    let a = (s - k * q) / q;
    let b = (t - k * q) / q;
    if !(a >= -ROUND && b <= 1. + ROUND && a <= b) {
        return None;
    }
    let p = (1. - a) * (1. - b);
    let r = a * b;
    let m = (a * (1. - b) + b * (1. - a)) * core::f64::consts::FRAC_1_SQRT_2;
    let x = (p + m) / (p + m + r);
    let y = (r + m) / (p + m + r);
    match k.rem_euclid(4.) {
        0. => Some([x, y]),
        1. => Some([-y, x]),
        2. => Some([-x, -y]),
        3. => Some([y, -x]),
        _ => None,
    }
}

// Two equivalent affine evaluations: about the centre, or from the
// negative end of the first diameter (the abscissa then runs from 0
// to 2). The offset must recover the same centre. One evaluation must
// work on *both* faces, not a different one for each control.
struct Evidence {
    algebra: [bool; 3],
    replay: [[bool; 3]; 2],
}

impl Evidence {
    fn new() -> Self {
        Self {
            algebra: [true; 3],
            replay: [[true; 3]; 2],
        }
    }
    fn verified(&self) -> bool {
        self.replay.iter().any(|r| {
            r.iter()
                .zip(self.algebra)
                .all(|(&same, strict)| same || strict)
        })
    }
}

// Use the minimum weight on every span influenced by this pole.
// Unrelated tiny weights elsewhere on a long strip play no part.
fn least(n: &Strip, i: usize) -> Option<f64> {
    let a = i.saturating_sub(2);
    let b = (i + 2).min(n.points().nrows() - 1);
    let w = n.weights()?;
    let mut min = f64::INFINITY;
    for k in a..=b {
        if n.knots(U).get(i.max(k))? < n.knots(U).get(i.min(k) + 3)? {
            for &v in w.row(k)? {
                min = min.min(v);
            }
        }
    }
    (min > 0. && min.is_finite()).then_some(min)
}

fn local(
    n: &Strip,
    turn: f64,
    [p, q]: [Section; 2],
    zone: f64,
    proof: &mut Evidence,
) -> Option<Strip> {
    if n.degree(U) != 2
        || n.degree(V) != 1
        || n.points().ncols() != 2
        || !n.knot_vector(V).is_clamped()
    {
        return None;
    }
    let (lo, hi) = n.knot_vector(V).ends();
    let weights = n.weights()?;
    let mut local = Vec::with_capacity(n.points().points().len());
    let mut delta = 0_f64;
    let mut min_w = f64::INFINITY;
    // Rotate the normalized control before scaling along the two axes.
    // The affine origin must be independent of the pcurve phase.
    let (sin, cos) = scx_num::fmath::sin_cos(p.phase + turn);
    for i in 0..n.points().nrows() {
        let [a, b] = radial(*n.knots(U).get(i + 1)?, *n.knots(U).get(i + 2)?, p.period)?;
        let (a, b) = (a * cos + b * sin, b * cos - a * sin);
        let mut errors = [0_f64; 3];
        let mut first = [0.; 3];
        let mut extent = 0_f64;
        for (j, v) in [lo, hi].into_iter().enumerate() {
            let h = (v - p.v) / (q.v - p.v);
            let pole = n.points().get(i, j)?;
            let (stored, w) = coordinate(n, i, j)?;
            min_w = min_w.min(w);
            let mut xyz = [0.; 3];
            for (c, out) in xyz.iter_mut().enumerate() {
                let centre = *p.centre.get(c)?;
                let x = *p.x.get(c)?;
                let y = *p.y.get(c)?;
                let rise = h * (*q.centre.get(c)? - centre);
                let relative = a * x + b * y + rise;
                *out = relative;
                if j == 0 {
                    *first.get_mut(c)? = relative;
                } else {
                    extent = extent.max((relative - *first.get(c)?).abs());
                }
                let value = *pole.get(c)?;
                let product = *stored.get(c)?;
                if (value * w).to_bits() != product.to_bits() {
                    return None;
                }
                let dif = Ivl::difference(value, centre).sub_ulp(Ivl::from(relative));
                let error = errors.get_mut(c)?;
                *error = error.max(dif.mul_ulp(Ivl::from(w)).mag());
                for (checks, offset) in proof.replay.iter_mut().zip([0., -1.]) {
                    let anchor = centre + offset * x;
                    let placed = anchor + (a * x - offset * x) + b * y + rise;
                    *checks.get_mut(c)? &=
                        anchor - offset * x == centre && placed.to_bits() == value.to_bits();
                }
                let actual = continuation::centred(product, centre, w);
                let reference = relative * w;
                let diff = actual.sub_ulp(Ivl::from(reference)).mag();
                if !diff.is_finite() || !dif.is_finite() {
                    return None;
                }
                delta = delta.max(diff);
            }
            local.push(xyz);
        }
        if !(extent > 0. && extent.is_finite()) {
            return None;
        }
        let limit = ROUND * extent * least(n, i)?;
        for (ok, err) in proof.algebra.iter_mut().zip(errors) {
            *ok &= err <= limit;
        }
    }
    // Same knots and weights. Positivity bounds the deviation of
    // the entire rational surface from the translated witness net.
    if (Ivl::from(2.) * Ivl::from(delta)).hi >= (Ivl::from(zone / 16.) * Ivl::from(min_w)).lo {
        return None;
    }
    Strip::new(
        n.knot_vector(U).clone(),
        n.knot_vector(V).clone(),
        Net::new(n.points().nrows(), 2, local).ok()?,
        Some(weights.clone()),
    )
    .ok()
}

// Only constructed after the ordinary algebraic proof on both
// complete strips in a shared local frame. Never installed on a face.
pub(in super::super) struct Witness(Strip);

impl Witness {
    pub(in super::super) fn net(&self) -> &Strip {
        &self.0
    }
}

pub(super) fn witness(
    body: &Brep,
    [x, y]: [&FaceRecord; 2],
    axis: ParamAxis,
    nets: [&Strip; 2],
    cuts: [f64; 2],
    zone: f64,
) -> Option<Witness> {
    let l = sections(body, x, axis)?;
    let r = sections(body, y, axis)?;
    certify([l, r], nets, cuts, zone)
}

fn certify(
    [l, r]: [[Section; 2]; 2],
    [a, b]: [&Strip; 2],
    [u, v]: [f64; 2],
    zone: f64,
) -> Option<Witness> {
    if l[0].centre != r[0].centre || l[1].centre != r[1].centre {
        return None;
    }
    // Evaluate both phases on the same turn, closest to the cut in
    // the incoming chart. Independently reducing the two charts to
    // their own turns would round the phase differently at the seam.
    // This is a choice of frame for the proof only. Neither trim moves.
    let (cut, _) = super::end(a, u)?;
    let turn = (cut / l[0].period).round() * core::f64::consts::TAU;
    let mut proof = Evidence::new();
    let left = local(a, turn, l, zone, &mut proof)?;
    let right = local(b, turn, r, zone, &mut proof)?;
    if !proof.verified() {
        return None;
    }
    let (net, _) = super::combine(&left, &right, u, v, zone)?;
    Some(Witness(net))
}

#[cfg(test)]
mod tests {
    use super::super::{combine, join};
    use super::*;
    use scx_num::{math::Affine, vector3d::Vec3};
    use scx_nurbs::KnotVector;

    #[test]
    #[allow(clippy::unwrap_used)]
    fn a_local_certificate_never_replaces_the_recorded_poles() {
        // Split a pair of rational quarters independently, keeping some
        // overlap on each side. Insert a simple knot in a retained span.
        let u = KnotVector::new(2, vec![-1., -1., -1., 0., 0., 1., 1., 1.]).unwrap();
        let v = KnotVector::new(1, vec![0., 0., 1., 1.]).unwrap();
        let mut points = Vec::new();
        let mut weights = Vec::new();
        let w = core::f64::consts::FRAC_1_SQRT_2;
        for (x, y, z) in [
            (0., -13., 1.),
            (7., -13., w),
            (7., 0., 1.),
            (7., 13., w),
            (0., 13., 1.),
        ] {
            for h in [0., 8.] {
                points.push([x, y, h]);
                weights.push(z);
            }
        }
        let net = Strip::new(
            u,
            v,
            Net::new(5, 2, points).unwrap(),
            Some(Net::new(5, 2, weights).unwrap()),
        )
        .unwrap();
        let a = net
            .split(U, 0.125)
            .unwrap()
            .0
            .insert_knot(U, -0.5, 1)
            .unwrap();
        let b = net.split(U, -0.25).unwrap().1;
        let shift = Affine::translation(Vec3::new(1e6, -3e6, 5e5));
        let a = a.transformed(&shift).unwrap();
        let b = b.transformed(&shift).unwrap();
        let zone = 1e-5;
        let p = Section {
            centre: [1e6, -3e6, 5e5],
            x: [7., 0., 0.],
            y: [0., 13., 0.],
            phase: 0.,
            period: 4.,
            v: 0.,
        };
        let q = Section {
            centre: [1e6, -3e6, 5e5 + 8.],
            v: 1.,
            ..p
        };
        let witness = certify([[p, q], [p, q]], [&a, &b], [0., 0.], zone).unwrap();
        let (part, _) = join(&a, &b, 0., 0., zone, Some(&witness)).unwrap();
        assert!(combine(&a, &b, 0., 0., zone).is_none());
        let mut proof = Evidence::new();
        let left = local(&a, 0., [p, q], zone, &mut proof).unwrap();
        let right = local(&b, 0., [p, q], zone, &mut proof).unwrap();
        assert!(proof.verified());
        assert!(combine(&left, &right, 0., 0., zone).is_some());
        assert_eq!(coordinate(&part, 1, 1), coordinate(&a, 1, 1));
        assert_eq!(coordinate(&part, 4, 0), coordinate(&b, 3, 0));
        // The exact-knot pass can reuse this result only for the same
        // edge, carrier, axis and station.
        let id = super::super::EdgeId::from_raw(1);
        let joint = super::super::Joint {
            edge: id,
            support: part.into(),
            axis: U,
            at: 0.,
        };
        let k = super::super::KnotLine {
            own: 0.,
            at: 0.,
            times: 2,
        };
        assert!(joint.proves(id, &joint.support, U, k));
        assert!(!joint.proves(id, &joint.support, V, k));
        assert!(!joint.proves(super::super::EdgeId::from_raw(2), &joint.support, U, k));
        assert!(!joint.proves(id, &b, U, k));
        assert!(!joint.proves(
            id,
            &joint.support,
            U,
            super::super::KnotLine { own: -0.5, ..k }
        ));
        assert!(local(&b, 0., [p, q], 1e-14, &mut Evidence::new()).is_none());
        // A one-ulp change confined to a single pole must not be hidden
        // by the correct rims or by the full geometric gap allowance.
        for i in [0, 1, 3, 4] {
            let mut poles = b.points().clone();
            let point = poles.row_mut(i).unwrap().first_mut().unwrap();
            point[1] = point[1].next_up();
            let changed = b.with_points(poles).unwrap();
            let mut test = Evidence::new();
            assert!(local(&changed, 0., [p, q], zone, &mut test).is_none() || !test.verified());
        }
    }

    #[test]
    fn replay_cannot_mix_coordinate_origins_across_poles() {
        let mut proof = Evidence::new();
        proof.algebra = [false, false, true];
        proof.replay = [[true, false, true], [false, true, true]];
        assert!(!proof.verified());
        assert!(radial(0.75, 1.25, 4.).is_none());
    }
}
