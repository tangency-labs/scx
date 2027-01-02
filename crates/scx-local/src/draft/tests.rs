// Written for solidcorex. Apache-2.0.
//! The enclosed carriers of a drafted face's corner, a stop in the picks' proof, and the limit a
//! spent budget names.

use super::*;
use scx_brep::op::PlainCx;
use scx_surface::{Cone, Cylinder, Sphere};

fn frame(origin: Point3) -> Frame {
    Frame::new(origin, Vec3::new(0.0, 0.0, 1.0), Vec3::new(1.0, 0.0, 0.0)).unwrap()
}

fn holds(x: Ivl, want: f64) -> bool {
    x.lo <= want && want <= x.hi
}

/// A cone's or cylinder's carrier is its axial form enclosed: the axis by its sense, the
/// radius at the origin, and the half angle's tangent strictly inside the slope's
/// widening; a sphere has none.
#[test]
fn a_rounds_carrier_is_its_axial_form_enclosed() {
    let o = Point3::new(1.0, 2.0, 3.0);
    let cone = Surface::Cone(
        Cone::new(
            frame(o),
            Length::from_mm(2.0),
            core::f64::consts::FRAC_PI_6,
            Sense::Reversed,
        )
        .unwrap(),
    );
    let Some(Carrier::Round(q)) = Carrier::of(&cone) else {
        panic!("cone")
    };
    let tan = fmath::tan(core::f64::consts::FRAC_PI_6);
    assert!(q.t.lo < tan && tan < q.t.hi, "{:?}", q.t);
    assert!(
        holds(q.axis.z, -1.0) && holds(q.axis.x, 0.0),
        "{:?}",
        q.axis
    );
    assert!(holds(q.origin.x, 1.0) && holds(q.origin.z, 3.0) && holds(q.r, 2.0));
    // at height 1 along the reversed axis the radius is 2 + tan 30
    assert!(holds(q.rho(Ivl::from(1.0)), 2.0 + tan));
    let tube =
        Surface::Cylinder(Cylinder::new(frame(o), Length::from_mm(5.0), Sense::Forward).unwrap());
    let Some(Carrier::Round(c)) = Carrier::of(&tube) else {
        panic!("cylinder")
    };
    assert_eq!(c.t, Ivl::from(0.0));
    assert!(holds(c.axis.z, 1.0) && holds(c.r, 5.0));
    let ball =
        Surface::Sphere(Sphere::new(frame(o), Length::from_mm(1.0), Sense::Forward).unwrap());
    assert!(Carrier::of(&ball).is_none());
    let form = Implicit::of(&ball).unwrap().axial().unwrap();
    assert!(Round::of(&form).is_none());
}

/// A stop set while the picks are read ends the proof whether the cube's top meets a side at a
/// crease: [`LocalError::Stopped`], not the top's refusal. Nothing before that proof asks the stop
/// on a body of planes, so the sides alone, which need no proof, are read past it.
#[test]
fn a_stop_in_the_proof_of_the_picks_is_a_stop() {
    let doc = scx_brep::Document::default();
    let size = [10.0; 3].map(Length::from_mm);
    let cube = scx_make::block(&frame(Point3::ORIGIN), size, &mut PlainCx::new().cx(&doc)).unwrap();
    let draft = Pull {
        normal: Vec3::Z,
        origin: Point3::ORIGIN,
        dir: Vec3::Z,
        angle: DraftAngle::FromPull(0.1),
        tol: cube.body.resolution().xsect().mm(),
    };
    let stop = Stop::new();
    stop.set();
    let read = |faces: &[FaceId]| {
        picked(&cube.body, faces, &draft, &mut Budget::unlimited(), &stop)
            .map(|(kept, _)| kept.len())
    };
    let mut faces = cube.faces.sides.to_vec();
    assert_eq!(read(&faces), Ok(4));
    faces.push(cube.faces.top);
    assert_eq!(read(&faces), Err(LocalError::Stopped));
}

/// What a step says of its share is said of the limit given, in each cause that has one; any other
/// error stays as it is.
#[test]
fn every_cause_with_a_limit_names_the_one_given() {
    let (edge, face) = (scx_brep::EdgeId::from_raw(3), FaceId::from_raw(4));
    let all = |limit: u64| -> Vec<LocalError> {
        let x = Exhausted { limit };
        let why = Short::Exhausted(x);
        let reached = scx_surface::Bracket::new(0.0, 1.0).unwrap();
        let fit = ProceduralError::Fit(ApproximateError::Exhausted(x));
        vec![
            LocalError::Boolean(BooleanError::Exhausted { limit }),
            LocalDefect::Query(BodyqError::Exhausted { limit }).into(),
            LocalDefect::Tangency(BodyqError::Exhausted { limit }).into(),
            LocalDefect::Corner(BodyqError::Exhausted { limit }).into(),
            LocalDefect::Curve(CurveError::Exhausted(x)).into(),
            LocalDefect::Surface(SurfaceError::Exhausted(x)).into(),
            LocalDefect::Make(MakeError::Defect(Defect::Curve(CurveError::Exhausted(x)))).into(),
            LocalDefect::Make(MakeError::Defect(Defect::Surface(SurfaceError::Exhausted(
                x,
            ))))
            .into(),
            LocalDefect::Pcurves(PcurveWriteError::Fit {
                edge,
                cause: FitCause::Exhausted(x),
            })
            .into(),
            LocalDefect::Pcurves(PcurveWriteError::Gap {
                edge,
                cause: GapError::Undecided { reached, why },
            })
            .into(),
            DraftUnsupported::WallNet { face, cause: fit }.into(),
        ]
    };
    for (short, want) in all(8).into_iter().zip(all(20)) {
        assert_ne!(short, want);
        assert_eq!(of_limit(short, 20), want);
    }
    let fold = LocalError::from(DraftRefusal::WallFolds { face });
    assert_eq!(of_limit(fold.clone(), 20), fold);
}
