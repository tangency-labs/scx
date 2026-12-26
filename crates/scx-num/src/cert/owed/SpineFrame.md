A frame carried along a NURBS curve (row `R10K6`, the pin's
`nurbs::srf_adv::p4::create_b_vectors` and `create_b_vectors_closing`,
`scx_surface::frames::curve_frames`): the rotation-minimising frame stepped from
station to station by double reflection, at the stations given only, and on a closed
curve the closing angle spread evenly. Also along a spline of a loft's centerline (row
`PF7821`, the pin's `sweep::stations::spline_at`, `scx_make::loft::Centerline`): the frame
and the arc length its stations stand at, integrated by adaptive steps. Owed: a bound of
the frame's drift from the exact rotation-minimising frame between and at the stations,
and of the integrated length.
