// gradtrace TAPE x y z: the first tape nodes whose dual-number derivative disagrees with a central
// difference of their own value while their inputs agree, with the op and the input values
#![allow(dead_code)]
#[path = "../src/tape.rs"] mod tape;
#[path = "../src/eval.rs"] mod eval;
use eval::{Dual, Num};
use tape::{Node, Tape};

fn run<T: Num>(t: &Tape, upto: usize, env: [T; 3]) -> Vec<T> {
    let mut v: Vec<T> = Vec::with_capacity(upto + 1);
    for i in 0..=upto {
        let x = match t.nodes[i] {
            Node::Axis(a) => env[a],
            Node::Const(c) => T::konst(c),
            Node::Un(op, a) => T::un(op, v[a]),
            Node::Bin(op, a, b) => T::bin(op, v[a], v[b]),
            Node::Remap { target, xyz } => *run(t, target, [v[xyz[0]], v[xyz[1]], v[xyz[2]]]).last().unwrap(),
        };
        v.push(x);
    }
    v
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let t = tape::read(&std::fs::read(&a[1]).unwrap()).unwrap();
    let p: Vec<f64> = a[2..5].iter().map(|x| x.parse().unwrap()).collect();
    let last = *t.outputs.iter().max().unwrap();
    let env = [0, 1, 2].map(|k| { let mut d = [0.0; 3]; d[k] = 1.0; Dual { v: p[k], d } });
    let dual = run(&t, last, env);
    let h = 1e-7;
    let fd: Vec<[f64; 3]> = {
        let mut out = vec![[0.0; 3]; last + 1];
        for k in 0..3 {
            let mut lo = [p[0], p[1], p[2]]; lo[k] -= h;
            let mut hi = [p[0], p[1], p[2]]; hi[k] += h;
            let (vl, vh) = (run::<f64>(&t, last, lo), run::<f64>(&t, last, hi));
            for i in 0..=last { out[i][k] = (vh[i] - vl[i]) / (2.0 * h); }
        }
        out
    };
    let bad = |i: usize| (0..3).any(|k| {
        let (d, f) = (dual[i].d[k], fd[i][k]);
        f.is_finite() && (d - f).abs() > 1e-2 * (1.0 + f.abs())
    });
    let mut shown = 0;
    for i in 0..=last {
        if !bad(i) { continue; }
        let ins: Vec<usize> = match t.nodes[i] {
            Node::Un(_, a) => vec![a], Node::Bin(_, a, b) => vec![a, b],
            Node::Remap { xyz, .. } => xyz.to_vec(), _ => vec![],
        };
        if ins.iter().any(|&j| bad(j)) { continue; }
        println!("node {i} {:?}: value {:e} dual {:?} finite-diff {:?}", t.nodes[i], dual[i].v, dual[i].d, fd[i]);
        for &j in &ins { println!("    input {j} {:?}: value {:e} dual {:?} finite-diff {:?}", t.nodes[j], dual[j].v, dual[j].d, fd[j]); }
        shown += 1;
        if shown >= 4 { break; }
    }
    if let Some(i) = (0..=last).find(|&i| !dual[i].v.is_finite()) {
        println!("first non-finite value: node {i} {:?} = {:e}", t.nodes[i], dual[i].v);
        if let Node::Bin(_, a, b) = t.nodes[i] { for j in [a, b] { println!("    input {j} {:?} = {:e}", t.nodes[j], dual[j].v); } }
        if let Node::Un(_, a) = t.nodes[i] { println!("    input {a} {:?} = {:e}", t.nodes[a], dual[a].v); }
    }
    println!("output node {last}: value {:e} dual {:?} finite-diff {:?}", dual[last].v, dual[last].d, fd[last]);
}
