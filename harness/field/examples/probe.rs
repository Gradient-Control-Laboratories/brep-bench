// probe TAPE x y z [hx hy hz]: the field at a point, and its bounds over the box about it
#[path = "../src/tape.rs"] mod tape;
#[path = "../src/eval.rs"] mod eval;
fn main() {
    let a: Vec<String> = std::env::args().collect();
    let t = tape::read(&std::fs::read(&a[1]).unwrap()).unwrap();
    let p: Vec<f64> = a[2..5].iter().map(|x| x.parse().unwrap()).collect();
    let h: Vec<f64> = if a.len() > 7 { a[5..8].iter().map(|x| x.parse().unwrap()).collect() } else { vec![0.0; 3] };
    let pt = [p[0], p[1], p[2]];
    println!("f = {:e}", t.value(pt));
    let lo = [p[0] - h[0], p[1] - h[1], p[2] - h[2]];
    let hi = [p[0] + h[0], p[1] + h[1], p[2] + h[2]];
    let b = t.bounds(lo, hi);
    println!("bounds over box: [{:e}, {:e}]", b.lo, b.hi);
}
