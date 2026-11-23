// pointprobe TAPE [H] < points: for each line "x y z", prints "f |grad f| gx gy gz". With H given, where the
// dual-number gradient is finite but shorter than 0.5 (a field signed by a switch lying on its own surface,
// whose distance there is only its solver's leftover, so the dual gradient points along that leftover), the
// gradient is taken instead by central differences at step H, which straddle the surface. A gradient that is
// zero or not finite is printed as it is.
#![allow(dead_code)]
#[path = "../src/tape.rs"] mod tape;
#[path = "../src/eval.rs"] mod eval;
use std::io::{BufRead, Write};
fn main() {
    let a: Vec<String> = std::env::args().collect();
    let t = tape::read(&std::fs::read(&a[1]).unwrap()).unwrap();
    let h: Option<f64> = a.get(2).map(|x| x.parse().unwrap());
    let out = std::io::stdout();
    let mut out = std::io::BufWriter::new(out.lock());
    for line in std::io::stdin().lock().lines() {
        let p: Vec<f64> = line.unwrap().split_whitespace().map(|x| x.parse().unwrap()).collect();
        let p = [p[0], p[1], p[2]];
        let g = t.grad(p);
        let mut d = g.d;
        let mut n = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
        if let Some(h) = h {
            if n > 0.0 && n < 0.5 {
                for k in 0..3 {
                    let (mut lo, mut hi) = (p, p);
                    lo[k] -= h;
                    hi[k] += h;
                    d[k] = (t.value(hi) - t.value(lo)) / (2.0 * h);
                }
                n = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
            }
        }
        writeln!(out, "{:e} {:e} {:e} {:e} {:e}", g.v, n, d[0], d[1], d[2]).unwrap();
    }
}
