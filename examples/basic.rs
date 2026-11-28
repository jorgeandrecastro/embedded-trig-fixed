use embedded_trig_fixed::{atan2, consts::FRAC_PI_4, sin_cos, Fixed};

fn main() {
    let (s, c) = sin_cos(FRAC_PI_4);
    println!("sin(pi/4) = {}, cos(pi/4) = {}", s.to_f32(), c.to_f32());
    let a = atan2(Fixed::from_int(1), Fixed::from_int(1)).unwrap();
    println!("atan2(1, 1) = {}", a.to_f32());
}
