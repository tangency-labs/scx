Where a face at a joint is a NURBS or a procedural surface, or a kind with no formula for its
normal (`scx_weld::angle_range`, `scx_weld::pair_angle_range`): the angle is read at 257 evenly
spaced places along the joint, and the least and the greatest of them are narrowed between
their neighbours. A turn of the angle that comes and goes between two places is not seen, so a
lesser or a greater angle can be missed. Owed: both normals enclosed over each piece of the
joint (the surface's derivatives over the piece's box of parameters, as the closed-form route
encloses a plane's, a cylinder's, a cone's, a sphere's and a torus's), so each end is proved
within a stated bound.
