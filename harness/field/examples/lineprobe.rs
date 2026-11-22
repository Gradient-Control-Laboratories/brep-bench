// lineprobe TAPE axis s t [box x0 y0 z0 x1 y1 z1]: one line's inside length, area part and signature
#![allow(dead_code)]
#[path = "../src/tape.rs"] mod tape;
#[path = "../src/eval.rs"] mod eval;
#[path = "../src/measure.rs"] mod measure;
fn main() {
    let a: Vec<String> = std::env::args().collect();
    let t = tape::read(&std::fs::read(&a[1]).unwrap()).unwrap();
    let axis: usize = a[2].parse().unwrap();
    let (s, tt): (f64, f64) = (a[3].parse().unwrap(), a[4].parse().unwrap());
    let b: Vec<f64> = a[5..11].iter().map(|x| x.parse().unwrap()).collect();
    let ext = (0..3).map(|k| b[k + 3] - b[k]).fold(0.0, f64::max);
    let sp = measure::Space { f: &t, lo: [b[0], b[1], b[2]], hi: [b[3], b[4], b[5]], ext };
    let sampled = a.iter().any(|x| x == "--sampled");
    let r = if sampled { sp.line_sampled(axis, s, tt) } else { sp.line(axis, s, tt) };
    match r {
        Ok(l) => println!("len {:e} area {:e} sig {} steps {}", l.len, l.area, l.sig,
                          measure::STEPS.load(std::sync::atomic::Ordering::Relaxed)),
        Err(e) => println!("error {e}"),
    }
}
