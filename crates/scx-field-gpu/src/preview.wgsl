// Written for solidcorex.
var<private> invalid_sample: bool;

fn reject_sample() -> f32 {
    invalid_sample = true;
    return 0.0;
}

// Leave margin below f32::MAX even if the guard rounds up.
fn checked_add(a: f32, b: f32) -> f32 {
    if (abs(a) > 3.4e38f - abs(b)) { return reject_sample(); }
    return a + b;
}

fn checked_mul(a: f32, b: f32) -> f32 {
    if (abs(b) > 1.0 && abs(a) > 3.4e38f / abs(b)) { return reject_sample(); }
    let product = a * b;
    if (a != 0.0 && b != 0.0 && abs(product) < 1.17549435e-38f) { return reject_sample(); }
    return product;
}

fn checked_div(a: f32, b: f32) -> f32 {
    let magnitude = abs(b);
    if (magnitude < 1.17549435e-38f) { return reject_sample(); }
    if (magnitude < 1.0 && abs(a) > magnitude * 3.4e38f) { return reject_sample(); }
    let quotient = a / b;
    if (a != 0.0 && abs(quotient) < 1.17549435e-38f) { return reject_sample(); }
    return quotient;
}

fn checked_sqrt(a: f32) -> f32 {
    if (a < 0.0) { return reject_sample(); }
    return sqrt(a);
}

fn trig_argument(a: f32) -> f32 {
    if (abs(a) > 3.14159265f) { return reject_sample(); }
    return a;
}

// Scaling avoids overflow or underflow from squaring normal inputs.
fn scaled_length(v: vec3<f32>) -> f32 {
    let a = abs(v);
    let scale = max(a.x, max(a.y, a.z));
    if (scale == 0.0) { return 0.0; }
    return scale * length(v / scale);
}
