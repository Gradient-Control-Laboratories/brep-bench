// pointprobe TAPE < points: for each line "x y z", prints "f |grad f|"
#![allow(dead_code)]
#[path = "../src/tape.rs"] mod tape;
#[path = "../src/eval.rs"] mod eval;
use std::io::{BufRead, Write};
fn main() {
    let a: Vec<String> = std::env::args().collect();
    let t = tape::read(&std::fs::read(&a[1]).unwrap()).unwrap();
    let out = std::io::stdout();
    let mut out = std::io::BufWriter::new(out.lock());
    for line in std::io::stdin().lock().lines() {
        let p: Vec<f64> = line.unwrap().split_whitespace().map(|x| x.parse().unwrap()).collect();
        let g = t.grad([p[0], p[1], p[2]]);
        let n = (g.d[0] * g.d[0] + g.d[1] * g.d[1] + g.d[2] * g.d[2]).sqrt();
        writeln!(out, "{:e} {:e}", g.v, n).unwrap();
    }
}
