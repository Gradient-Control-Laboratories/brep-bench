//! The volume and area of the solid a field file describes, measured from the field itself,
//! without meshing it. No crates.
//!
//!     field FILE [--rtol R]     # prints them as JSON; R is the relative tolerance, 1e-6 by default
//!
//! A field file is an expression graph over x, y and z whose value is below zero inside the solid
//! (tape.rs reads omega-core's tape). It is evaluated here in float64, by the harness's own code,
//! not by any kernel's evaluator (eval.rs), and measured along lines parallel to the axes, with
//! adaptive quadrature over the lines (measure.rs says how).
//!
//! The answer: {"volume", "area", "volumes" (one estimate per axis; "volume" is their mean),
//! "box" (min and max corners), "bounded" (the field proven above zero on every face of the box),
//! "seconds"}; {"invalid": why} where the field holds no solid; {"error": why} where it cannot be
//! measured. Lines are measured several at once (`FIELD_THREADS`, by default as many as the
//! machine has cores, eight at most), and summed in a fixed order, so the answer does not depend
//! on how many.

mod eval;
mod measure;
mod tape;

use std::time::Instant;

fn json_num(x: f64) -> String {
    if x.is_finite() { format!("{x:?}") } else { "null".into() }
}

fn json_str(s: &str) -> String {
    let mut o = String::from("\"");
    for c in s.chars() {
        match c {
            '"' => o.push_str("\\\""),
            '\\' => o.push_str("\\\\"),
            c if (c as u32) < 0x20 => o.push_str(&format!("\\u{:04x}", c as u32)),
            c => o.push(c),
        }
    }
    o.push('"');
    o
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let mut path = None;
    let mut rtol = 1e-6;
    let mut sampled = false;
    let mut i = 0;
    while i < args.len() {
        if args[i] == "--sampled" {
            sampled = true;
            i += 1;
        } else if args[i] == "--rtol" && i + 1 < args.len() {
            rtol = args[i + 1].parse().unwrap_or(rtol);
            i += 2;
        } else {
            path = Some(args[i].clone());
            i += 1;
        }
    }
    let Some(path) = path else {
        eprintln!("usage: field FILE [--rtol R] [--sampled]");
        std::process::exit(2);
    };
    let threads = std::env::var("FIELD_THREADS").ok().and_then(|s| s.parse().ok()).unwrap_or_else(|| {
        std::thread::available_parallelism().map(|n| n.get()).unwrap_or(1).min(8)
    });
    let start = Instant::now();
    let answer = match std::fs::read(&path).map_err(|e| e.to_string()).and_then(|d| tape::read(&d)) {
        Err(e) => format!("{{\"error\": {}}}", json_str(&format!("cannot read the field: {e}"))),
        Ok(t) => match measure::measure(&t, &measure::Settings { rtol, threads, sampled }) {
            Err(e) => format!("{{\"error\": {}}}", json_str(&e)),
            Ok(None) => "{\"invalid\": \"the field is nowhere below zero within 1024 mm of the origin\"}".into(),
            Ok(Some(m)) => {
                let v = (m.volumes[0] + m.volumes[1] + m.volumes[2]) / 3.0;
                let row = |r: &[f64; 3]| format!("[{}, {}, {}]", json_num(r[0]), json_num(r[1]), json_num(r[2]));
                format!(
                    "{{\"volume\": {}, \"area\": {}, \"centroid\": {}, \"inertia\": [{}, {}, {}], \"volumes\": [{}, {}, {}], \"box\": [[{}, {}, {}], [{}, {}, {}]], \"bounded\": {}, \"sampled\": {}, \"seconds\": {:.3}}}",
                    json_num(v), json_num(m.area), row(&m.centroid),
                    row(&m.inertia[0]), row(&m.inertia[1]), row(&m.inertia[2]),
                    json_num(m.volumes[0]), json_num(m.volumes[1]), json_num(m.volumes[2]),
                    json_num(m.lo[0]), json_num(m.lo[1]), json_num(m.lo[2]),
                    json_num(m.hi[0]), json_num(m.hi[1]), json_num(m.hi[2]),
                    m.bounded, sampled, start.elapsed().as_secs_f64()
                )
            }
        },
    };
    println!("{answer}");
    if std::env::var("FIELD_STATS").is_ok() {
        use std::sync::atomic::Ordering::Relaxed;
        eprintln!("rows {} lines {} steps {} strips {} strip boxes {}", measure::ROWS.load(Relaxed), measure::LINES.load(Relaxed),
                  measure::STEPS.load(Relaxed), measure::STRIPS.load(Relaxed), measure::STRIP_BOXES.load(Relaxed));
    }
}
