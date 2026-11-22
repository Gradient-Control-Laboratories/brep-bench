//! Evaluates a tape, one point or box at a time, in float64, over four kinds of number:
//!
//! - `f64`, the field's value;
//! - `Dual`, its value and gradient (forward mode);
//! - `Iv`, bounds of its value over a box (interval arithmetic, each result widened by two ulps
//!   either way, for rounding);
//! - `IvD`, bounds of its value and of its derivative along one axis over a box, for the
//!   mean-value form f(m) + f'([a, b]) [-w, w], which is second order where f is small and flat.
//!
//! The operations mean what Fidget's do (omega-core evaluates with Fidget): `compare` is -1, 0 or
//! 1 (NaN beside a NaN), `and(a, b)` is a where a is 0 else b, `or(a, b)` is a where a is not 0
//! else b, `not` is 1 where its argument is 0 else 0, `mod` is the floored remainder, and `round`
//! rounds half away from zero.

use crate::tape::{Bin, Node, Tape, Un};

pub trait Num: Copy {
    fn konst(c: f64) -> Self;
    fn un(op: Un, a: Self) -> Self;
    fn bin(op: Bin, a: Self, b: Self) -> Self;
    /// for a min or a max: whether it takes its left argument (where the values say so), for the
    /// signature only. Two sides equal to within rounding are a tie, which takes neither: where two
    /// branches give the same value over a region (two candidate distances that are both the
    /// distance to one shared edge), rounding would otherwise pick one at random, point to point.
    fn left(op: Bin, a: Self, b: Self) -> bool;
}

fn round(x: f64) -> f64 {
    x.signum() * (x.abs() + 0.5).floor()
}

fn fmod(x: f64, y: f64) -> f64 {
    x - y * (x / y).floor()
}

fn compare(x: f64, y: f64) -> f64 {
    if x.is_nan() || y.is_nan() { f64::NAN } else if x < y { -1.0 } else if x > y { 1.0 } else { 0.0 }
}

impl Num for f64 {
    fn konst(c: f64) -> Self {
        c
    }
    fn un(op: Un, a: f64) -> f64 {
        match op {
            Un::Neg => -a, Un::Abs => a.abs(), Un::Recip => 1.0 / a, Un::Sqrt => a.max(0.0).sqrt(),
            Un::Square => a * a, Un::Floor => a.floor(), Un::Ceil => a.ceil(), Un::Round => round(a),
            Un::Sin => a.sin(), Un::Cos => a.cos(), Un::Tan => a.tan(), Un::Asin => a.asin(),
            Un::Acos => a.acos(), Un::Atan => a.atan(), Un::Exp => a.exp(), Un::Ln => a.ln(),
            Un::Not => if a == 0.0 { 1.0 } else { 0.0 },
        }
    }
    fn bin(op: Bin, a: f64, b: f64) -> f64 {
        match op {
            Bin::Add => a + b, Bin::Sub => a - b, Bin::Mul => a * b, Bin::Div => a / b,
            Bin::Atan2 => a.atan2(b), Bin::Min => if a <= b { a } else { b },
            Bin::Max => if a >= b { a } else { b }, Bin::Compare => compare(a, b), Bin::Mod => fmod(a, b),
            Bin::And => if a == 0.0 { a } else { b }, Bin::Or => if a != 0.0 { a } else { b },
        }
    }
    fn left(op: Bin, a: f64, b: f64) -> bool {
        if (a - b).abs() <= 1e-12 * (a.abs() + b.abs()) + 1e-15 {
            return false;
        }
        if op == Bin::Min { a <= b } else { a >= b }
    }
}

#[derive(Clone, Copy, Debug)]
pub struct Dual {
    pub v: f64,
    pub d: [f64; 3],
}

impl Dual {
    fn chain(self, dv: f64, v: f64) -> Dual {
        Dual { v, d: [dv * self.d[0], dv * self.d[1], dv * self.d[2]] }
    }
}

impl Num for Dual {
    fn konst(c: f64) -> Self {
        Dual { v: c, d: [0.0; 3] }
    }
    fn un(op: Un, a: Dual) -> Dual {
        let v = a.v;
        let f = f64::un(op, v);
        let dv = match op {
            Un::Neg => -1.0, Un::Abs => v.signum() * (v != 0.0) as i32 as f64, Un::Recip => -1.0 / (v * v),
            Un::Sqrt => if f > 0.0 { 0.5 / f } else { 0.0 }, Un::Square => 2.0 * v,
            Un::Floor | Un::Ceil | Un::Round | Un::Not => 0.0, Un::Sin => v.cos(), Un::Cos => -v.sin(),
            Un::Tan => 1.0 + f * f, Un::Asin => 1.0 / (1.0 - v * v).sqrt(), Un::Acos => -1.0 / (1.0 - v * v).sqrt(),
            Un::Atan => 1.0 / (1.0 + v * v), Un::Exp => f, Un::Ln => 1.0 / v,
        };
        a.chain(dv, f)
    }
    fn bin(op: Bin, a: Dual, b: Dual) -> Dual {
        let (x, y) = (a.v, b.v);
        let mut o = Dual { v: f64::bin(op, x, y), d: [0.0; 3] };
        for k in 0..3 {
            o.d[k] = match op {
                Bin::Add => a.d[k] + b.d[k],
                Bin::Sub => a.d[k] - b.d[k],
                Bin::Mul => a.d[k] * y + x * b.d[k],
                Bin::Div => (a.d[k] * y - x * b.d[k]) / (y * y),
                Bin::Atan2 => {
                    let r = x * x + y * y;
                    if r > 0.0 { (y * a.d[k] - x * b.d[k]) / r } else { 0.0 }
                }
                Bin::Min => if x <= y { a.d[k] } else { b.d[k] },
                Bin::Max => if x >= y { a.d[k] } else { b.d[k] },
                Bin::Compare => 0.0,
                Bin::Mod => a.d[k],
                Bin::And => if x == 0.0 { a.d[k] } else { b.d[k] },
                Bin::Or => if x != 0.0 { a.d[k] } else { b.d[k] },
            };
        }
        o
    }
    fn left(op: Bin, a: Dual, b: Dual) -> bool {
        f64::left(op, a.v, b.v)
    }
}

#[derive(Clone, Copy, Debug)]
pub struct Iv {
    pub lo: f64,
    pub hi: f64,
}

fn widen(lo: f64, hi: f64) -> Iv {
    let lo = if lo.is_nan() { f64::NEG_INFINITY } else { lo.next_down().next_down() };
    let hi = if hi.is_nan() { f64::INFINITY } else { hi.next_up().next_up() };
    Iv { lo, hi }
}

fn mul0(a: f64, b: f64) -> f64 {
    // in bounds, 0 times infinity is 0
    if a == 0.0 || b == 0.0 { 0.0 } else { a * b }
}

impl Iv {
    pub fn point(x: f64) -> Iv {
        Iv { lo: x, hi: x }
    }
    fn hull(a: Iv, b: Iv) -> Iv {
        Iv { lo: a.lo.min(b.lo), hi: a.hi.max(b.hi) }
    }
    fn raw_un(op: Un, a: Iv) -> Iv {
        let (lo, hi) = (a.lo, a.hi);
        let inf = f64::INFINITY;
        match op {
            Un::Neg => Iv { lo: -hi, hi: -lo },
            Un::Abs => Iv { lo: if lo > 0.0 { lo } else if hi < 0.0 { -hi } else { 0.0 }, hi: (-lo).max(hi) },
            Un::Square => Iv {
                lo: if lo > 0.0 { lo * lo } else if hi < 0.0 { hi * hi } else { 0.0 },
                hi: (lo * lo).max(hi * hi),
            },
            Un::Sqrt => Iv { lo: lo.max(0.0).sqrt(), hi: hi.max(0.0).sqrt() },
            Un::Recip => if lo <= 0.0 && hi >= 0.0 { Iv { lo: -inf, hi: inf } } else { Iv { lo: 1.0 / hi, hi: 1.0 / lo } },
            Un::Floor => Iv { lo: lo.floor(), hi: hi.floor() },
            Un::Ceil => Iv { lo: lo.ceil(), hi: hi.ceil() },
            Un::Round => Iv { lo: round(lo), hi: round(hi) },
            Un::Exp => Iv { lo: lo.exp(), hi: hi.exp() },
            Un::Atan => Iv { lo: lo.atan(), hi: hi.atan() },
            Un::Asin => Iv { lo: lo.clamp(-1.0, 1.0).asin(), hi: hi.clamp(-1.0, 1.0).asin() },
            Un::Acos => Iv { lo: hi.clamp(-1.0, 1.0).acos(), hi: lo.clamp(-1.0, 1.0).acos() },
            Un::Ln => Iv { lo: lo.max(0.0).ln(), hi: hi.max(0.0).ln() },
            Un::Sin | Un::Cos => {
                if !(hi - lo).is_finite() || hi - lo >= 2.0 * std::f64::consts::PI {
                    return Iv { lo: -1.0, hi: 1.0 };
                }
                let shift = if op == Un::Sin { 0.0 } else { std::f64::consts::FRAC_PI_2 };
                let (a0, a1) = (lo + shift, hi + shift);
                let (s0, s1) = (a0.sin(), a1.sin());
                let tau = 2.0 * std::f64::consts::PI;
                let half = std::f64::consts::FRAC_PI_2;
                let has_max = half + tau * ((a0 - half) / tau).ceil() <= a1;
                let has_min = -half + tau * ((a0 + half) / tau).ceil() <= a1;
                Iv { lo: if has_min { -1.0 } else { s0.min(s1) }, hi: if has_max { 1.0 } else { s0.max(s1) } }
            }
            Un::Tan => Iv { lo: -inf, hi: inf },
            Un::Not => {
                let zero_in = lo <= 0.0 && hi >= 0.0;
                let only_zero = lo == 0.0 && hi == 0.0;
                Iv { lo: if only_zero { 1.0 } else { 0.0 }, hi: if zero_in { 1.0 } else { 0.0 } }
            }
        }
    }
    fn raw_bin(op: Bin, a: Iv, b: Iv) -> Iv {
        let inf = f64::INFINITY;
        match op {
            Bin::Add => Iv { lo: a.lo + b.lo, hi: a.hi + b.hi },
            Bin::Sub => Iv { lo: a.lo - b.hi, hi: a.hi - b.lo },
            Bin::Mul => {
                let p = [mul0(a.lo, b.lo), mul0(a.lo, b.hi), mul0(a.hi, b.lo), mul0(a.hi, b.hi)];
                Iv { lo: p.iter().cloned().fold(inf, f64::min), hi: p.iter().cloned().fold(-inf, f64::max) }
            }
            Bin::Div => Iv::raw_bin(Bin::Mul, a, Iv::raw_un(Un::Recip, b)),
            Bin::Min => Iv { lo: a.lo.min(b.lo), hi: a.hi.min(b.hi) },
            Bin::Max => Iv { lo: a.lo.max(b.lo), hi: a.hi.max(b.hi) },
            Bin::Atan2 => {
                if b.lo <= 0.0 && a.lo <= 0.0 && a.hi >= 0.0 {
                    return Iv { lo: -std::f64::consts::PI, hi: std::f64::consts::PI };
                }
                let c = [a.lo.atan2(b.lo), a.lo.atan2(b.hi), a.hi.atan2(b.lo), a.hi.atan2(b.hi)];
                Iv { lo: c.iter().cloned().fold(inf, f64::min), hi: c.iter().cloned().fold(-inf, f64::max) }
            }
            Bin::Compare => {
                if a.hi < b.lo { Iv::point(-1.0) } else if a.lo > b.hi { Iv::point(1.0) } else {
                    Iv { lo: if a.lo < b.hi { -1.0 } else { 0.0 }, hi: if a.hi > b.lo { 1.0 } else { 0.0 } }
                }
            }
            Bin::Mod => {
                if b.lo == b.hi && b.lo > 0.0 && (a.lo / b.lo).floor() == (a.hi / b.lo).floor() {
                    Iv { lo: fmod(a.lo, b.lo), hi: fmod(a.hi, b.lo) }
                } else {
                    Iv { lo: b.lo.min(0.0), hi: b.hi.max(0.0) }
                }
            }
            Bin::And | Bin::Or => {
                let a_zero = a.lo == 0.0 && a.hi == 0.0;
                let a_nonzero = a.lo > 0.0 || a.hi < 0.0;
                let (take_a, take_b) = if op == Bin::And { (a_zero, a_nonzero) } else { (a_nonzero, a_zero) };
                if take_a { a } else if take_b { b } else { Iv::hull(a, b) }
            }
        }
    }
}

impl Num for Iv {
    fn konst(c: f64) -> Self {
        Iv::point(c)
    }
    fn un(op: Un, a: Iv) -> Iv {
        let r = Iv::raw_un(op, a);
        widen(r.lo, r.hi)
    }
    fn bin(op: Bin, a: Iv, b: Iv) -> Iv {
        let r = Iv::raw_bin(op, a, b);
        widen(r.lo, r.hi)
    }
    fn left(_: Bin, _: Iv, _: Iv) -> bool {
        false
    }
}

#[derive(Clone, Copy, Debug)]
pub struct IvD {
    pub v: Iv,
    pub d: Iv,
}

const ANY: Iv = Iv { lo: f64::NEG_INFINITY, hi: f64::INFINITY };

fn ib(op: Bin, a: Iv, b: Iv) -> Iv {
    Iv::raw_bin(op, a, b)
}

fn iu(op: Un, a: Iv) -> Iv {
    Iv::raw_un(op, a)
}

impl Num for IvD {
    fn konst(c: f64) -> Self {
        IvD { v: Iv::point(c), d: Iv::point(0.0) }
    }
    fn un(op: Un, a: IvD) -> IvD {
        let (v, d) = (a.v, a.d);
        let out = Iv::un(op, v);
        let dd = match op {
            Un::Neg => Iv { lo: -d.hi, hi: -d.lo },
            Un::Abs => {
                if v.lo > 0.0 { d } else if v.hi < 0.0 { Iv { lo: -d.hi, hi: -d.lo } } else { Iv::hull(d, Iv { lo: -d.hi, hi: -d.lo }) }
            }
            Un::Square => ib(Bin::Mul, ib(Bin::Mul, Iv::point(2.0), v), d),
            Un::Sqrt => {
                if v.lo <= 0.0 { ANY } else {
                    let s = Iv { lo: v.lo.sqrt(), hi: v.hi.sqrt() };
                    ib(Bin::Mul, d, iu(Un::Recip, ib(Bin::Mul, Iv::point(2.0), s)))
                }
            }
            Un::Recip => ib(Bin::Mul, Iv { lo: -d.hi, hi: -d.lo }, iu(Un::Recip, iu(Un::Square, v))),
            Un::Floor | Un::Ceil | Un::Round | Un::Not => Iv::point(0.0),
            Un::Sin => ib(Bin::Mul, d, iu(Un::Cos, v)),
            Un::Cos => { let c = ib(Bin::Mul, d, iu(Un::Sin, v)); Iv { lo: -c.hi, hi: -c.lo } }
            Un::Exp => ib(Bin::Mul, d, out),
            Un::Ln => ib(Bin::Mul, d, iu(Un::Recip, v)),
            Un::Atan => ib(Bin::Mul, d, iu(Un::Recip, ib(Bin::Add, Iv::point(1.0), iu(Un::Square, v)))),
            _ => ANY,
        };
        IvD { v: out, d: widen(dd.lo, dd.hi) }
    }
    fn bin(op: Bin, a: IvD, b: IvD) -> IvD {
        let out = Iv::bin(op, a.v, b.v);
        let dd = match op {
            Bin::Add => ib(Bin::Add, a.d, b.d),
            Bin::Sub => ib(Bin::Sub, a.d, b.d),
            Bin::Mul => ib(Bin::Add, ib(Bin::Mul, a.d, b.v), ib(Bin::Mul, a.v, b.d)),
            Bin::Div => ib(Bin::Mul, ib(Bin::Sub, ib(Bin::Mul, a.d, b.v), ib(Bin::Mul, a.v, b.d)), iu(Un::Recip, iu(Un::Square, b.v))),
            Bin::Min | Bin::Max => {
                let (first, second) = if op == Bin::Min { (a.v.hi < b.v.lo, b.v.hi < a.v.lo) } else { (a.v.lo > b.v.hi, b.v.lo > a.v.hi) };
                if first { a.d } else if second { b.d } else { Iv::hull(a.d, b.d) }
            }
            Bin::Compare => Iv::point(0.0),
            _ => ANY,
        };
        IvD { v: out, d: widen(dd.lo, dd.hi) }
    }
    fn left(_: Bin, _: IvD, _: IvD) -> bool {
        false
    }
}

/// A fixed pseudo-random weight in [0, 1) for node i, for hashing which branches are taken.
fn weight(i: usize) -> f64 {
    let mut z = (i as u64).wrapping_add(0x9e3779b97f4a7c15);
    z = (z ^ (z >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94d049bb133111eb);
    z ^= z >> 31;
    (z >> 11) as f64 / (1u64 << 53) as f64
}

impl Tape {
    /// The value of node `upto` (all nodes before it evaluated in order) at the axis values `env`;
    /// adds to `hash`, where given, the weight of each min or max that takes its left argument.
    fn run<T: Num>(&self, upto: usize, env: [T; 3], hash: &mut Option<f64>, scratch: &mut Vec<T>) -> T {
        let base = scratch.len();
        for i in 0..=upto {
            let v = match self.nodes[i] {
                Node::Axis(a) => env[a],
                Node::Const(c) => T::konst(c),
                Node::Un(op, a) => T::un(op, scratch[base + a]),
                Node::Bin(op, a, b) => {
                    let (x, y) = (scratch[base + a], scratch[base + b]);
                    if let Some(h) = hash.as_mut() {
                        if (op == Bin::Min || op == Bin::Max) && T::left(op, x, y) {
                            *h += weight(i);
                        }
                    }
                    T::bin(op, x, y)
                }
                Node::Remap { target, xyz } => {
                    let sub = [scratch[base + xyz[0]], scratch[base + xyz[1]], scratch[base + xyz[2]]];
                    self.run(target, sub, hash, scratch)
                }
            };
            scratch.truncate(base + i);
            scratch.push(v);
        }
        let r = scratch[base + upto];
        scratch.truncate(base);
        r
    }

    fn eval<T: Num>(&self, env: [T; 3], hash: &mut Option<f64>) -> T {
        let mut scratch = Vec::with_capacity(self.nodes.len());
        let last = *self.outputs.iter().max().unwrap();
        // evaluate once up to the last output, keeping every node, then join the outputs by min
        let mut vals: Vec<T> = Vec::with_capacity(last + 1);
        for i in 0..=last {
            let v = match self.nodes[i] {
                Node::Axis(a) => env[a],
                Node::Const(c) => T::konst(c),
                Node::Un(op, a) => T::un(op, vals[a]),
                Node::Bin(op, a, b) => {
                    let (x, y) = (vals[a], vals[b]);
                    if let Some(h) = hash.as_mut() {
                        if (op == Bin::Min || op == Bin::Max) && T::left(op, x, y) {
                            *h += weight(i);
                        }
                    }
                    T::bin(op, x, y)
                }
                Node::Remap { target, xyz } => self.run(target, [vals[xyz[0]], vals[xyz[1]], vals[xyz[2]]], hash, &mut scratch),
            };
            vals.push(v);
        }
        let mut r = vals[self.outputs[0]];
        for &o in &self.outputs[1..] {
            r = T::bin(Bin::Min, r, vals[o]);
        }
        r
    }

    pub fn value(&self, p: [f64; 3]) -> f64 {
        self.eval(p, &mut None)
    }

    pub fn grad(&self, p: [f64; 3]) -> Dual {
        let env = [0, 1, 2].map(|a| { let mut d = [0.0; 3]; d[a] = 1.0; Dual { v: p[a], d } });
        self.eval(env, &mut None)
    }

    /// which min and max branches the field takes at p, hashed
    pub fn branches(&self, p: [f64; 3]) -> f64 {
        let mut h = Some(0.0);
        self.eval(p, &mut h);
        h.unwrap()
    }

    pub fn bounds(&self, lo: [f64; 3], hi: [f64; 3]) -> Iv {
        self.eval([0, 1, 2].map(|a| Iv { lo: lo[a], hi: hi[a] }), &mut None)
    }

    /// bounds of the field and of its derivative along `axis` over the box
    pub fn bounds_slope(&self, lo: [f64; 3], hi: [f64; 3], axis: usize) -> IvD {
        let env = [0, 1, 2].map(|a| IvD { v: Iv { lo: lo[a], hi: hi[a] }, d: Iv::point(if a == axis { 1.0 } else { 0.0 }) });
        self.eval(env, &mut None)
    }
}
