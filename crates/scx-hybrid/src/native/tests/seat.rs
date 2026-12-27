// Written for solidcorex. Apache-2.0.
use super::*;
use scx_num::{fmath::hypot, frame::Sense, vector2d::Point2};
use scx_planar::{Region, Segment};

// Extrude a semicircle and its diameter in the XY plane along +Z.
// The planar seat is at y=0. Points below it project outside the curved
// trim, so its boundary search alone gives only an upper estimate.
pub(super) fn half_disk() -> Result<BrepSolid, Error> {
    let doc = Document::default();
    let (a, b) = (Point2::new(5., 0.), Point2::new(-5., 0.));
    let region = Region::new(
        vec![
            Segment::arc(Point2::new(0., 0.), a, b, Sense::Forward),
            Segment::line(b, a),
        ],
        vec![],
        doc.resolution(),
    )
    .map_err(|_| Error::Invalid)?;
    let span = scx_make::Span {
        start: Length::ZERO,
        end: Length::from_mm(12.),
    };
    let made = scx_make::extrude(&region, &Frame::WORLD, span, &mut PlainCx::new().cx(&doc))
        .map_err(|_| Error::Invalid)?;
    BrepSolid::new(made.body, 100_000)
}

#[test]
fn planar_seat_and_axis_survive_trimmed_wall_uncertainty() -> Result<(), Error> {
    let src = half_disk()?;
    assert_eq!(src.body().faces().len(), 4);
    for x in [-3., 0., 3.] {
        for y in [-0.05, 0., 0.05] {
            let p = [x, y, 6.];
            assert!(src.closest(Point3::from(p))?.exact, "{p:?}");
            assert!((src.signed_distance(p)? + y).abs() < 1e-12);
        }
    }
    let zone = src.body().resolution().zone().mm();
    for y in [-zone / 4., zone / 4.] {
        assert_eq!(src.signed_distance([0., y, 6.]), Err(Error::Unknown));
    }
    Ok(())
}

#[test]
fn exclude_the_removed_angular_foot_before_accepting_the_seat() -> Result<(), Error> {
    let src = half_disk()?;
    // Near the end of the diameter, the full cylinder can be closer
    // than the seat. Its angular foot lies outside the trimmed surface.
    let p = [4.99, -0.1, 6.];
    let first = closest_to_point(
        &src.body,
        &src.faces,
        &[],
        Point3::from(p),
        &mut Budget::unlimited(),
        &Stop::new(),
    )
    .map_err(query_error)?
    .ok_or(Error::Unknown)?;
    assert!(!first.exact);
    assert!(src.closest(Point3::from(p))?.exact);
    assert!((src.signed_distance(p)? - half_disk_truth(p)).abs() < 1e-12);
    Ok(())
}

#[test]
fn seat_recheck_is_metered_and_cancellable() -> Result<(), Error> {
    let src = half_disk()?;
    let stop = Stop::new();
    let p = [0., -0.05, 6.];
    let mut total = Budget::unlimited();
    src.query(p, &mut total, &stop)?;
    let mut short = Budget::new(total.used() - 1);
    assert_eq!(src.query(p, &mut short, &stop), Err(Error::Limit));
    stop.set();
    assert_eq!(src.query(p, &mut total, &stop), Err(Error::Cancelled));
    Ok(())
}

// Closed-form signed distance to {x^2 + y^2 <= 25, y >= 0, 0 <= z <= 12}.
// The solid is a product of a convex half disk and an interval, so the
// outside distance combines the two factors and the inside distance is the
// nearest of the four supports.
fn half_disk_truth([x, y, z]: [f64; 3]) -> f64 {
    let r = hypot(x, y);
    let dz = (-z).max(z - 12.).max(0.);
    let planar = if y < 0. {
        if x.abs() <= 5. {
            -y
        } else {
            hypot(x.abs() - 5., y)
        }
    } else {
        (r - 5.).max(0.)
    };
    if planar > 0. || dz > 0. {
        hypot(planar, dz)
    } else {
        -y.min(5. - r).min(z).min(12. - z)
    }
}

#[test]
fn every_answered_probe_matches_the_closed_form() -> Result<(), Error> {
    // Control for the support exclusion: an excluded face must never hide
    // the true nearest point. Probes near the seat, the wall, both caps and
    // their rims; every numerical answer must equal the closed form.
    let src = half_disk()?;
    let mut answered = 0;
    for i in 0..=16 {
        for j in 0..=14 {
            for z in [-0.4, 0.02, 6., 11.97, 12.6] {
                let p = [-6. + 0.75 * f64::from(i), -1. + 0.5 * f64::from(j), z];
                match src.signed_distance(p) {
                    Ok(d) => {
                        answered += 1;
                        assert!((d - half_disk_truth(p)).abs() < 1e-9, "{p:?}: {d}");
                    }
                    Err(Error::Unknown) => (),
                    Err(e) => return Err(e),
                }
            }
        }
    }
    // 1,275 probes: 1,081 answered before the support exclusion, 1,186 with it.
    assert!(answered >= 1186, "{answered}");
    Ok(())
}
