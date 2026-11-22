//! Measures the solid {f < 0} of a tape: its volume and area, from lines through it.
//!
//! The box. Interval bounds over a grid of cells set aside those where the field cannot be below
//! zero, and the box is shrunk to the cells left, round after round, from 1024 mm a side.
//!
//! Columns. Along a line parallel to an axis, intervals (the tighter of the natural form and the
//! mean-value form) set aside the stretches proven inside or outside, and each change of sign is
//! refined to a root (safeguarded Newton). A stretch the bounds cannot resolve past rounding (a line
//! lying in a face it runs along) takes its midpoint's side whole: such lines are of measure zero.
//! Zero counts as outside, and two roots with nothing between them are dropped, so a face that two
//! solids share is no boundary. The normal at a root is taken a step outside it, where no min or
//! max is tied.
//!
//! Quadrature. For lines along axis a over (s, t):
//!
//!     R(t)   = ∫ (inside length, Σ_roots |n_a|) ds      one adaptive problem per row t
//!     result = ∫ R(t) dt                                  adaptive over the rows
//!     volume = its first part (each axis gives one estimate); area = Σ_a its second part
//!
//! The area holds because ∬ Σ_roots g ds dt is the surface integral of g |n_a|, and the n_a² sum
//! to one; its integrand falls to zero at silhouettes. Each 1D problem is Gauss-Kronrod 7/15 on
//! intervals, with the two endpoints. An interval is split while its Gauss-Kronrod error is over
//! its share of the tolerance (by length), or, where a signature differs among its 17 points (it
//! may hold a jump), while the range of its values times its length is over a fixed share per
//! breakpoint. A line's signature is its count of roots and which min/max branches own them; a
//! row's is its lines' signatures at 17 fixed points. A jump in 1D is a point, so locating one
//! costs about 30 halvings, not a curve of cells. Where an interval's points meet nothing but
//! intervals cannot prove its strip of lines empty, the strip is cut into boxes and refined until
//! proven, or the interval is split.

use crate::tape::Tape;
use std::sync::atomic::{AtomicU64, Ordering::Relaxed};

/// counts for `FIELD_STATS`: lines measured, their steps, strip proofs and their boxes
pub static LINES: AtomicU64 = AtomicU64::new(0);
pub static STEPS: AtomicU64 = AtomicU64::new(0);
pub static STRIPS: AtomicU64 = AtomicU64::new(0);
pub static STRIP_BOXES: AtomicU64 = AtomicU64::new(0);
pub static ROWS: AtomicU64 = AtomicU64::new(0);

/// experiment switches (FIELD_QUADPACK, FIELD_MAP: "0" turns each off)
fn quadpack() -> bool {
    // off by default: measured slower and no more accurate here than |K - G| alone
    std::env::var("FIELD_QUADPACK").map(|v| v != "0").unwrap_or(false)
}
fn strip_budget() -> usize {
    std::env::var("FIELD_STRIP_BUDGET").ok().and_then(|v| v.parse().ok()).unwrap_or(4_000)
}
fn mapped() -> bool {
    std::env::var("FIELD_MAP").map(|v| v != "0").unwrap_or(true)
}

pub struct Settings {
    pub rtol: f64,
    pub threads: usize,
    /// lines by samples (no interval proofs), the box given (FIELD_BOX), faces checked by samples
    pub sampled: bool,
}

/// The quadrature's error is controlled on these many leading parts (volume, area); the moments
/// after them are summed on the same intervals.
const CONTROLLED: usize = 2;

const XK: [f64; 15] = [
    -0.991455371120812639, -0.949107912342758525, -0.864864423359769073, -0.741531185599394440,
    -0.586087235467691130, -0.405845151377397167, -0.207784955007898468, 0.0,
    0.207784955007898468, 0.405845151377397167, 0.586087235467691130, 0.741531185599394440,
    0.864864423359769073, 0.949107912342758525, 0.991455371120812639,
];
const WK: [f64; 15] = [
    0.022935322010529225, 0.063092092629978553, 0.104790010322250184, 0.140653259715525919,
    0.169004726639267903, 0.190350578064785410, 0.204432940075298892, 0.209482141084727828,
    0.204432940075298892, 0.190350578064785410, 0.169004726639267903, 0.140653259715525919,
    0.104790010322250184, 0.063092092629978553, 0.022935322010529225,
];
const WG: [f64; 15] = [
    0.0, 0.129484966168869693, 0.0, 0.279705391489276668, 0.0, 0.381830050505118945, 0.0,
    0.417959183673469388, 0.0, 0.381830050505118945, 0.0, 0.279705391489276668, 0.0,
    0.129484966168869693, 0.0,
];

/// the 17 points of an interval on [-1, 1]: its ends, then Kronrod's
fn points17() -> [f64; 17] {
    let mut u = [0.0; 17];
    u[0] = -1.0;
    u[1..16].copy_from_slice(&XK);
    u[16] = 1.0;
    u
}

/// A box holding {f <= 0}: cells of a tree from [-1024, 1024]^3, each kept while intervals cannot
/// prove the field above zero over it and split into eight, until the cells are a thirty-second of
/// the box they span. Bounds tighten as cells shrink, so a solid far smaller than the start is found.
///
/// A field whose intervals stay loose (one built by mixing branches arithmetically, so that every
/// cell's bounds straddle zero) leaves cells everywhere. That is told apart from geometry by the
/// cells' centres: where most cells left at a level have centres clearly outside (the field there
/// above twice the cell's half-diagonal), it is the bounds that fail, and the field is not measured.
pub fn find_box(f: &Tape) -> Result<Option<([f64; 3], [f64; 3])>, String> {
    let mut cells: Vec<([f64; 3], [f64; 3])> = vec![([-1024.0; 3], [1024.0; 3])];
    let span = |cells: &[([f64; 3], [f64; 3])]| {
        let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
        for (l, h) in cells {
            for a in 0..3 {
                lo[a] = lo[a].min(l[a]);
                hi[a] = hi[a].max(h[a]);
            }
        }
        (lo, hi)
    };
    for _ in 0..60 {
        let mut next = Vec::new();
        for (l, h) in &cells {
            let m: [f64; 3] = std::array::from_fn(|a| 0.5 * (l[a] + h[a]));
            for k in 0..8 {
                let lo: [f64; 3] = std::array::from_fn(|a| if k >> a & 1 == 0 { l[a] } else { m[a] });
                let hi: [f64; 3] = std::array::from_fn(|a| if k >> a & 1 == 0 { m[a] } else { h[a] });
                if f.bounds(lo, hi).lo <= 0.0 {
                    next.push((lo, hi));
                }
            }
        }
        if next.is_empty() {
            return Ok(None);
        }
        cells = next;
        let (lo, hi) = span(&cells);
        let size = (0..3).map(|a| cells[0].1[a] - cells[0].0[a]).fold(0.0, f64::max);
        let ext = (0..3).map(|a| hi[a] - lo[a]).fold(0.0, f64::max);
        if cells.len() >= 4096 {
            let half_diag = 0.5 * size * 3f64.sqrt();
            let outside = cells.iter().filter(|(l, h)| {
                let c: [f64; 3] = std::array::from_fn(|a| 0.5 * (l[a] + h[a]));
                f.value(c) > 2.0 * half_diag
            }).count();
            if 2 * outside > cells.len() {
                return Err(format!(
                    "intervals cannot bound the field: of {} cells of {size:.3} mm left unproven, {outside} have centres \
                     clearly outside the solid (spanning {lo:?} to {hi:?})", cells.len()));
            }
        }
        if size <= ext / 32.0 || cells.len() > 2_000_000 {
            break;
        }
    }
    Ok(Some(span(&cells)))
}

pub struct Space<'a> {
    pub f: &'a Tape,
    pub lo: [f64; 3],
    pub hi: [f64; 3],
    pub ext: f64,
}

/// What one line holds: inside length, Σ |n_axis| over its roots, its signature, and the inside
/// pieces' ∫ u du and ∫ u² du, u measured from the box's centre.
#[derive(Clone, Copy, Default)]
pub struct Line {
    pub len: f64,
    pub area: f64,
    pub sig: f64,
    pub m1: f64,
    pub m2: f64,
}

/// The inside pieces of a line, summed as they are found.
#[derive(Default)]
struct Pieces {
    len: f64,
    m1: f64,
    m2: f64,
}

impl Pieces {
    /// adds the piece [x, y]; `c` is the box's centre along the line
    fn add(&mut self, x: f64, y: f64, c: f64) {
        self.len += y - x;
        let (x, y) = (x - c, y - c);
        self.m1 += 0.5 * (y * y - x * x);
        self.m2 += (y * y * y - x * x * x) / 3.0;
    }
}

/// The least |value| of the cubic through (0, fa) and (1, fb) with slopes h·da and h·db, over its
/// ends and its turning points between them.
fn cubic_nearest_zero(fa: f64, da: f64, fb: f64, db: f64, h: f64) -> f64 {
    let (c1, c2, c3) = (h * da, 3.0 * (fb - fa) - 2.0 * h * da - h * db, 2.0 * (fa - fb) + h * da + h * db);
    let mut least = fa.abs().min(fb.abs());
    if !(c1.is_finite() && c2.is_finite() && c3.is_finite()) {
        return least;
    }
    let (qa, qb, qc) = (3.0 * c3, 2.0 * c2, c1);
    let mut xs = Vec::new();
    if qa.abs() > 1e-300 {
        let disc = qb * qb - 4.0 * qa * qc;
        if disc >= 0.0 {
            let r = disc.sqrt();
            let q = -0.5 * (qb + if qb >= 0.0 { r } else { -r });
            if q != 0.0 {
                xs.push(q / qa);
                xs.push(qc / q);
            }
        }
    } else if qb.abs() > 1e-300 {
        xs.push(-qc / qb);
    }
    for x in xs {
        if x > 0.0 && x < 1.0 {
            least = least.min((fa + x * (c1 + x * (c2 + x * c3))).abs());
        }
    }
    least
}

/// How many times the cubic through (0, fa) and (1, fb) with slopes h·da and h·db changes sign,
/// counted over its ends and its turning points between them, zero counted as outside (≥ 0).
fn cubic_sign_changes(fa: f64, da: f64, fb: f64, db: f64, h: f64) -> usize {
    let (c1, c2, c3) = (h * da, 3.0 * (fb - fa) - 2.0 * h * da - h * db, 2.0 * (fa - fb) + h * da + h * db);
    if !(c1.is_finite() && c2.is_finite() && c3.is_finite()) {
        return usize::from((fa < 0.0) != (fb < 0.0));
    }
    let p = |x: f64| fa + x * (c1 + x * (c2 + x * c3));
    // turning points: c1 + 2 c2 x + 3 c3 x² = 0
    let mut xs: Vec<f64> = Vec::new();
    let (qa, qb, qc) = (3.0 * c3, 2.0 * c2, c1);
    if qa.abs() > 1e-300 {
        let disc = qb * qb - 4.0 * qa * qc;
        if disc >= 0.0 {
            let r = disc.sqrt();
            let q = -0.5 * (qb + if qb >= 0.0 { r } else { -r });
            if q != 0.0 {
                xs.push(q / qa);
                xs.push(qc / q);
            } else {
                xs.push(0.0);
            }
        }
    } else if qb.abs() > 1e-300 {
        xs.push(-qc / qb);
    }
    xs.retain(|&x| x > 0.0 && x < 1.0);
    xs.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let mut seq = vec![fa < 0.0];
    seq.extend(xs.iter().map(|&x| p(x) < 0.0));
    seq.push(fb < 0.0);
    seq.windows(2).filter(|w| w[0] != w[1]).count()
}

impl Space<'_> {
    fn point(&self, axis: usize, s: f64, t: f64, u: f64) -> [f64; 3] {
        let (o0, o1) = others(axis);
        let mut p = [0.0; 3];
        p[o0] = s;
        p[o1] = t;
        p[axis] = u;
        p
    }

    pub fn line(&self, axis: usize, s: f64, t: f64) -> Result<Line, String> {
        let f = self.f;
        let ext = self.ext;
        let delta = ext * 2f64.powi(-10);
        let dmin = ext * 2f64.powi(-44);
        let flat = 1e-12 * ext;
        let c = 0.5 * (self.lo[axis] + self.hi[axis]);
        let mut acc = Pieces::default();
        let mut roots: Vec<(f64, f64, f64)> = Vec::new(); // (u, |n_axis|, branches)
        let mut stack = vec![(self.lo[axis], self.hi[axis])];
        let mut steps = 0usize;
        while let Some((a, b)) = stack.pop() {
            steps += 1;
            if steps > 2_000_000 {
                return Err(format!("a line at ({s}, {t}) along axis {axis} took over 2e6 steps"));
            }
            let (pa, pb) = (self.point(axis, s, t, a), self.point(axis, s, t, b));
            let m = 0.5 * (a + b);
            let w = 0.5 * (b - a);
            let pm = self.point(axis, s, t, m);
            // the slope's own value bounds are the natural form's
            let sl = f.bounds_slope(pa, pb, axis);
            let nat = sl.v;
            let at_m = f.bounds(pm, pm);
            let spread = sl.d.lo.abs().max(sl.d.hi.abs()) * w;
            let (mut flo, mut fhi) = (nat.lo, nat.hi);
            if spread.is_finite() {
                flo = flo.max(at_m.lo - spread);
                fhi = fhi.min(at_m.hi + spread);
            }
            if fhi < 0.0 {
                acc.add(a, b, c);
                continue;
            }
            if flo > 0.0 {
                continue;
            }
            if fhi - flo <= flat {
                if f.value(pm) < 0.0 {
                    acc.add(a, b, c);
                }
                continue;
            }
            if b - a > delta {
                stack.push((m, b));
                stack.push((a, m));
                continue;
            }
            let (fa, fb) = (f.value(pa), f.value(pb));
            let (ia, ib) = (fa < 0.0, fb < 0.0);
            if ia != ib {
                let r = self.root(axis, s, t, a, b, ia);
                if ia { acc.add(a, r, c) } else { acc.add(r, b, c) }
                roots.push(self.root_entry(axis, s, t, r, ia));
            } else if b - a > dmin && (fhi - flo).is_finite() && fhi - flo < 1e4 * (b - a) {
                stack.push((m, b));
                stack.push((a, m));
            } else if ia {
                acc.add(a, b, c);
            }
        }
        Ok(self.finish(acc, roots, steps))
    }

    /// A root's entry: its place, |n_axis| a step outside it (where no min or max is tied), and
    /// which min/max branches own it there.
    fn root_entry(&self, axis: usize, s: f64, t: f64, r: f64, inside_before: bool) -> (f64, f64, f64) {
        let step = 1e-9 * self.ext * if inside_before { 1.0 } else { -1.0 };
        let q = self.point(axis, s, t, r + step);
        let g = self.f.grad(q);
        let gn = (g.d[0] * g.d[0] + g.d[1] * g.d[1] + g.d[2] * g.d[2]).sqrt();
        let n = if gn > 0.0 { g.d[axis].abs() / gn } else { 0.0 };
        (r, n, self.f.branches(q))
    }

    /// The line from its inside pieces and its roots: two roots with nothing between them are dropped.
    fn finish(&self, acc: Pieces, mut roots: Vec<(f64, f64, f64)>, steps: usize) -> Line {
        let ext = self.ext;
        roots.sort_by(|x, y| x.0.partial_cmp(&y.0).unwrap());
        let mut keep = vec![true; roots.len()];
        for i in 1..roots.len() {
            if roots[i].0 - roots[i - 1].0 <= 1e-12 * ext {
                keep[i] = false;
                keep[i - 1] = false;
            }
        }
        let mut line = Line { len: acc.len, m1: acc.m1, m2: acc.m2, ..Default::default() };
        for (r, k) in roots.iter().zip(keep) {
            if k {
                line.area += r.1;
                line.sig += 1000.0 + r.2;
            }
        }
        LINES.fetch_add(1, Relaxed);
        STEPS.fetch_add(steps as u64, Relaxed);
        line
    }

    /// The line with intervals as a shortcut, not a proof: as the interval line, but where a
    /// stretch's bounds neither decide it nor are tight (wider than 8 times the field's slope at the
    /// stretch's middle accounts for, as a field mixed arithmetically from branches gives), the
    /// stretch is not split further but stepped through by the field's own value (`trace`).
    pub fn line_sampled(&self, axis: usize, s: f64, t: f64) -> Result<Line, String> {
        let f = self.f;
        let ext = self.ext;
        let delta = ext * 2f64.powi(-10);
        let dmin = ext * 2f64.powi(-44);
        let flat = 1e-12 * ext;
        let c = 0.5 * (self.lo[axis] + self.hi[axis]);
        let evals = std::cell::Cell::new(0usize);
        let mut acc = Pieces::default();
        let mut roots: Vec<(f64, f64, f64)> = Vec::new();
        let mut stack = vec![(self.lo[axis], self.hi[axis])];
        while let Some((a, b)) = stack.pop() {
            evals.set(evals.get() + 1);
            if evals.get() > 2_000_000 {
                return Err(format!("a line at ({s}, {t}) along axis {axis} took over 2e6 steps"));
            }
            let (pa, pb) = (self.point(axis, s, t, a), self.point(axis, s, t, b));
            let m = 0.5 * (a + b);
            let w = 0.5 * (b - a);
            let pm = self.point(axis, s, t, m);
            let sl = f.bounds_slope(pa, pb, axis);
            let nat = sl.v;
            let at_m = f.bounds(pm, pm);
            let spread = sl.d.lo.abs().max(sl.d.hi.abs()) * w;
            let (mut flo, mut fhi) = (nat.lo, nat.hi);
            if spread.is_finite() {
                flo = flo.max(at_m.lo - spread);
                fhi = fhi.min(at_m.hi + spread);
            }
            if fhi < 0.0 {
                acc.add(a, b, c);
                continue;
            }
            if flo > 0.0 {
                continue;
            }
            if fhi - flo <= flat {
                if f.value(pm) < 0.0 {
                    acc.add(a, b, c);
                }
                continue;
            }
            let gm = f.grad(pm);
            evals.set(evals.get() + 1);
            let slope = gm.d[axis].abs().max(1.0);
            if !(fhi - flo).is_finite() || fhi - flo > 8.0 * slope * (b - a) {
                self.trace(axis, s, t, a, b, &mut acc, &mut roots, &evals)?;
                continue;
            }
            if b - a > delta {
                stack.push((m, b));
                stack.push((a, m));
                continue;
            }
            let (ga, gb) = (f.grad(pa), f.grad(pb));
            evals.set(evals.get() + 2);
            let (fa, da, fb, db) = (ga.v, ga.d[axis], gb.v, gb.d[axis]);
            let (ia, ib) = (fa < 0.0, fb < 0.0);
            if ia != ib {
                let r = self.root(axis, s, t, a, b, ia);
                if ia { acc.add(a, r, c) } else { acc.add(r, b, c) }
                roots.push(self.root_entry(axis, s, t, r, ia));
                continue;
            }
            // ends of one sign: the samples decide, unless the cubic through them dips across zero
            // (halve), or comes nearer zero than its own bend could hide (a grazing touch: halve
            // while the bounds are tight, as the interval line does)
            let h = b - a;
            let dips = cubic_sign_changes(fa, da, fb, db, h) > 1;
            let near = cubic_nearest_zero(fa, da, fb, db, h) < 0.125 * (db - da).abs() * h;
            if b - a > dmin && (dips || (near && fhi - flo < 1e4 * (b - a))) {
                stack.push((m, b));
                stack.push((a, m));
            } else if ia {
                acc.add(a, b, c);
            }
        }
        Ok(self.finish(acc, roots, evals.get()))
    }

    /// The stretch [a0, b0] of a line by samples alone. It steps by the field's own value: from u,
    /// a step of |f(u)| / L, where L is how steep the field has been seen to be along the stretch
    /// (at least 1, and at least |df/du| at each sample), so that for a field no steeper than L the
    /// step cannot pass a surface. Where a step finds the field changed faster than L allows, L is
    /// raised to what was seen and the step taken again, shorter. No step is shorter than a
    /// thousandth of the box. Each stretch between two samples is then read: ends that differ in
    /// sign hold a root (safeguarded Newton); where the cubic through its ends' values and slopes
    /// changes sign more than once (a thin piece or a grazing touch between them) it is halved and
    /// looked at again, down to the interval line's floor. What neither shows is not seen.
    #[allow(clippy::too_many_arguments)]
    fn trace(&self, axis: usize, s: f64, t: f64, a0: f64, b0: f64, acc: &mut Pieces,
             roots: &mut Vec<(f64, f64, f64)>, evals: &std::cell::Cell<usize>) -> Result<(), String> {
        let ext = self.ext;
        let floor = 1e-3 * ext;
        let dmin = ext * 2f64.powi(-44);
        let c = 0.5 * (self.lo[axis] + self.hi[axis]);
        let at = |u: f64| {
            evals.set(evals.get() + 1);
            let g = self.f.grad(self.point(axis, s, t, u));
            (g.v, g.d[axis])
        };
        let too_many = || format!("a line at ({s}, {t}) along axis {axis} took over 2e6 steps");
        // one stretch between samples, as the fixed grid read them
        let mut stretch = |a: f64, fa: f64, da: f64, b: f64, fb: f64, db: f64| -> Result<(), String> {
            let mut stack = vec![(a, fa, da, b, fb, db)];
            while let Some((a, fa, da, b, fb, db)) = stack.pop() {
                if evals.get() > 2_000_000 {
                    return Err(too_many());
                }
                if b - a > dmin && cubic_sign_changes(fa, da, fb, db, b - a) > 1 {
                    let m = 0.5 * (a + b);
                    let (fm, dm) = at(m);
                    stack.push((m, fm, dm, b, fb, db));
                    stack.push((a, fa, da, m, fm, dm));
                    continue;
                }
                let (ia, ib) = (fa < 0.0, fb < 0.0);
                if ia != ib {
                    let r = self.root(axis, s, t, a, b, ia);
                    if ia { acc.add(a, r, c) } else { acc.add(r, b, c) }
                    roots.push(self.root_entry(axis, s, t, r, ia));
                } else if ia {
                    acc.add(a, b, c);
                }
            }
            Ok(())
        };
        let mut lip: f64 = 1.0;
        let (mut u, (mut fu, mut du)) = (a0, at(a0));
        while u < b0 {
            if evals.get() > 2_000_000 {
                return Err(too_many());
            }
            lip = lip.max(du.abs());
            let step = (fu.abs() / lip).max(floor);
            let v = if u + step >= b0 { b0 } else { u + step };
            let (fv, dv) = at(v);
            let seen = (fv - fu).abs() / (v - u);
            if step > floor && seen > lip && v < b0 {
                lip = seen; // steeper than assumed: the step may have passed a surface; take it again
                continue;
            }
            stretch(u, fu, du, v, fv, dv)?;
            (u, fu, du) = (v, fv, dv);
        }
        Ok(())
    }

    /// The faces of the box by samples: on a 64 x 64 grid of each, the field above zero and its
    /// value over its gradient's length more than half the grid's step.
    pub fn bounded_sampled(&self) -> bool {
        let n = 64;
        for axis in 0..3 {
            let (o0, o1) = others(axis);
            let step = (self.hi[o0] - self.lo[o0]).max(self.hi[o1] - self.lo[o1]) / n as f64;
            for &u in &[self.lo[axis], self.hi[axis]] {
                for i in 0..=n {
                    for j in 0..=n {
                        let mut p = [0.0; 3];
                        p[axis] = u;
                        p[o0] = self.lo[o0] + (self.hi[o0] - self.lo[o0]) * i as f64 / n as f64;
                        p[o1] = self.lo[o1] + (self.hi[o1] - self.lo[o1]) * j as f64 / n as f64;
                        let g = self.f.grad(p);
                        let gn = (g.d[0] * g.d[0] + g.d[1] * g.d[1] + g.d[2] * g.d[2]).sqrt();
                        if !(g.v > 0.0) || (gn > 0.0 && g.v / gn <= 0.5 * step) {
                            return false;
                        }
                    }
                }
            }
        }
        true
    }

    fn root(&self, axis: usize, s: f64, t: f64, a: f64, b: f64, inside_at_a: bool) -> f64 {
        let (mut lo, mut hi) = (a, b);
        let mut x = 0.5 * (lo + hi);
        for _ in 0..80 {
            let g = self.f.grad(self.point(axis, s, t, x));
            if g.v == 0.0 {
                return x;
            }
            if (g.v < 0.0) == inside_at_a { lo = x } else { hi = x }
            let xn = x - g.v / g.d[axis];
            x = if xn.is_finite() && xn > lo && xn < hi { xn } else { 0.5 * (lo + hi) };
            if hi - lo <= 4e-16 * self.ext {
                break;
            }
        }
        x
    }

    /// Whether the box s x t x (the whole line) holds a point inside the solid that its sample
    /// lines missed: its boxes are refined, those intervals prove empty set aside, and the search
    /// stops at the first box whose centre is inside (true), or when all are set aside, or when its
    /// budget is spent (false: nothing found). A strip beside a face cannot be proven empty in any
    /// budget, so a spent budget is no reason to split.
    fn strip_hides(&self, axis: usize, s: (f64, f64), t: (f64, f64)) -> bool {
        let (o0, o1) = others(axis);
        let slabs = 16;
        let mut stack = Vec::new();
        for k in 0..slabs {
            let mut lo = [0.0; 3];
            let mut hi = [0.0; 3];
            lo[o0] = s.0; hi[o0] = s.1;
            lo[o1] = t.0; hi[o1] = t.1;
            lo[axis] = self.lo[axis] + (self.hi[axis] - self.lo[axis]) * k as f64 / slabs as f64;
            hi[axis] = self.lo[axis] + (self.hi[axis] - self.lo[axis]) * (k + 1) as f64 / slabs as f64;
            stack.push((lo, hi, 0u32));
        }
        let mut boxes = 0;
        STRIPS.fetch_add(1, Relaxed);
        while let Some((lo, hi, depth)) = stack.pop() {
            boxes += 1;
            STRIP_BOXES.fetch_add(1, Relaxed);
            if self.f.bounds(lo, hi).lo > 0.0 {
                continue;
            }
            let c: [f64; 3] = std::array::from_fn(|a| 0.5 * (lo[a] + hi[a]));
            if self.f.value(c) < 0.0 {
                return true;
            }
            if boxes > strip_budget() {
                return false;
            }
            if depth >= 16 {
                continue; // too deep to look further here; the other boxes are still searched
            }
            let k = (0..3).max_by(|&i, &j| (hi[i] - lo[i]).partial_cmp(&(hi[j] - lo[j])).unwrap()).unwrap();
            let mid = 0.5 * (lo[k] + hi[k]);
            let (mut h1, mut l2) = (hi, lo);
            h1[k] = mid;
            l2[k] = mid;
            stack.push((lo, h1, depth + 1));
            stack.push((l2, hi, depth + 1));
        }
        false
    }

    /// Whether intervals prove f > 0 on every face of the box: the solid lies inside it.
    pub fn bounded(&self) -> bool {
        for axis in 0..3 {
            let (o0, o1) = others(axis);
            for &u in &[self.lo[axis], self.hi[axis]] {
                let mut stack = vec![(self.lo[o0], self.hi[o0], self.lo[o1], self.hi[o1], 0u32)];
                while let Some((s0, s1, t0, t1, d)) = stack.pop() {
                    let mut lo = [0.0; 3];
                    let mut hi = [0.0; 3];
                    lo[axis] = u; hi[axis] = u;
                    lo[o0] = s0; hi[o0] = s1; lo[o1] = t0; hi[o1] = t1;
                    if self.f.bounds(lo, hi).lo > 0.0 {
                        continue;
                    }
                    if d >= 12 {
                        return false;
                    }
                    let (sm, tm) = (0.5 * (s0 + s1), 0.5 * (t0 + t1));
                    stack.extend([(s0, sm, t0, tm, d + 1), (sm, s1, t0, tm, d + 1), (s0, sm, tm, t1, d + 1), (sm, s1, tm, t1, d + 1)]);
                }
            }
        }
        true
    }
}

fn others(axis: usize) -> (usize, usize) {
    match axis { 0 => (1, 2), 1 => (0, 2), _ => (0, 1) }
}

/// Integrates over [a, b] adaptively; `eval` gives each batch of points' values and signatures.
/// `scale` is the size of the whole integral (per part) the tolerance is relative to.
///
/// An interval whose 17 points do not all share one signature holds a breakpoint (a jump, a
/// silhouette, a change of which primitive the lines meet): the first change is located by
/// bisection between the two points that differ, to `min_len`, and the interval is split there.
/// Each side then knows that end as a breakpoint, leaves it out of its own check, and is integrated
/// as a smooth piece. A smooth piece is split while its Gauss-Kronrod error is over its share of
/// the tolerance (by length).
#[allow(clippy::too_many_arguments)]
fn adapt(
    eval: &dyn Fn(&[f64]) -> Result<Vec<(Vec<f64>, f64)>, String>,
    parts: usize, a: f64, b: f64, rtol: f64, scale: [f64; 2], min_len: f64,
    hidden: Option<&dyn Fn(f64, f64) -> bool>, hidden_min: f64,
) -> Result<Vec<f64>, String> {
    let u = points17();
    let length = b - a;
    let mut total = vec![0.0; parts];
    // (a, b, lb, rb): lb > 0 where a is a located breakpoint, the width it was located to (so the
    // sample just inside it is that far in); likewise rb for b
    let mut work: Vec<(f64, f64, f64, f64)> = vec![(a, b, 0.0, 0.0)];
    let mut rounds = 0;
    while !work.is_empty() {
        rounds += 1;
        if work.len() > 200_000 || rounds > 400 {
            if std::env::var("FIELD_OPEN").is_ok() {
                for w in work.iter().take(10) {
                    eprintln!("open: [{:.17e}, {:.17e}] breakpoint widths {:e} {:e} (whole [{a}, {b}])", w.0, w.1, w.2, w.3);
                }
                if let Some(w) = work.first() {
                    let xs: Vec<f64> = (0..=8).map(|k| w.0 + (w.1 - w.0) * k as f64 / 8.0).collect();
                    if let Ok(vs) = eval(&xs) {
                        for (x, v) in xs.iter().zip(vs) {
                            eprintln!("  at {x:.17e}: sig {} values {:?}", v.1, &v.0[..2]);
                        }
                    }
                }
            }
            return Err(format!("{} intervals open after {rounds} rounds", work.len()));
        }
        // an interval with a located breakpoint at each end is halved first, so each has at most one
        let mut halved = Vec::with_capacity(work.len());
        for &(a, b, lb, rb) in &work {
            if lb > 0.0 && rb > 0.0 && b - a > 4.0 * (lb + rb) {
                let m = 0.5 * (a + b);
                halved.push((a, m, lb, 0.0));
                halved.push((m, b, 0.0, rb));
            } else {
                halved.push((a, b, lb, rb));
            }
        }
        work = halved;
        // Next to a located breakpoint (a silhouette, where the integrand goes as the square root of
        // the distance) the points are placed by x = a + L tau^2, which makes the integrand smooth there;
        // the breakpoint's own end is sampled just inside it, so its signature is the side's.
        let place = |a: f64, b: f64, lb: bool, rb: bool, x: f64| -> f64 {
            let tau = 0.5 * (x + 1.0);
            if mapped() && lb && !rb { a + (b - a) * tau * tau } else if mapped() && rb && !lb { b - (b - a) * (1.0 - tau) * (1.0 - tau) } else { a + (b - a) * tau }
        };
        let xs: Vec<f64> = work.iter().flat_map(|&(a, b, lb, rb)| {
            let mut p = u.map(|x| place(a, b, lb > 0.0, rb > 0.0, x));
            if lb > 0.0 { p[0] = a + lb.min(0.25 * (b - a)) }
            if rb > 0.0 { p[16] = b - rb.min(0.25 * (b - a)) }
            p
        }).collect();
        let vals = eval(&xs)?;
        let mut next = Vec::new();
        // brackets to bisect: (interval index, lo, hi, signature at lo, the width to locate it to)
        let mut brackets: Vec<(usize, f64, f64, f64, f64)> = Vec::new();
        for (i, &(a, b, lbw, rbw)) in work.iter().enumerate() {
            let (lb, rb) = (lbw > 0.0, rbw > 0.0);
            let v: Vec<&Vec<f64>> = (0..17).map(|j| &vals[17 * i + j].0).collect();
            let sig: Vec<f64> = (0..17).map(|j| vals[17 * i + j].1).collect();
            let h = 0.5 * (b - a);
            // dx/dx_ref at each Kronrod point, for the placement above (x_ref on [-1, 1])
            let jac = |x: f64| -> f64 {
                let tau = 0.5 * (x + 1.0);
                if mapped() && lb && !rb { 2.0 * tau } else if mapped() && rb && !lb { 2.0 * (1.0 - tau) } else { 1.0 }
            };
            let (mut k, mut g, mut err) = (vec![0.0; parts], vec![0.0; parts], vec![0.0; parts]);
            for c in 0..parts {
                let fx: Vec<f64> = (0..15).map(|j| v[j + 1][c] * jac(XK[j])).collect();
                for j in 0..15 {
                    k[c] += WK[j] * fx[j];
                    g[c] += WG[j] * fx[j];
                }
                // QUADPACK's estimate: |K - G| scaled by how much the integrand varies, to the power 1.5
                let mean = k[c] / 2.0;
                let resasc: f64 = (0..15).map(|j| WK[j] * (fx[j] - mean).abs()).sum::<f64>() * h;
                k[c] *= h;
                g[c] *= h;
                let e = (k[c] - g[c]).abs();
                err[c] = if quadpack() && resasc > 0.0 && e > 0.0 { resasc * (200.0 * e / resasc).powf(1.5).min(1.0) } else { e };
            }
            let change = (0..16).find(|&j| sig[j + 1] != sig[j]);
            if let (Some(j), true) = (change, 2.0 * h > min_len) {
                let (x0, x1) = (xs[17 * i + j], xs[17 * i + j + 1]);
                // located to where the jump's own share of the error is small: a jump J left
                // uncertain over a width w costs up to J w, held to 1% of the tolerance
                let mut width = min_len;
                for c in 0..CONTROLLED {
                    let jump = (v[j + 1][c] - v[j][c]).abs();
                    if jump > 0.0 {
                        width = width.min(0.01 * rtol * scale[c] / jump);
                    }
                }
                brackets.push((i, x0, x1, sig[j], width));
                continue;
            }
            let bad = (0..CONTROLLED).any(|c| err[c] > rtol * scale[c] * (2.0 * h / length));
            let mut split = bad && 2.0 * h > min_len;
            if !split {
                if let Some(hid) = hidden {
                    let zero = v.iter().all(|v| v[0] == 0.0 && v[1] == 0.0);
                    // a stretch ending at a located breakpoint touches the solid there, and cannot be
                    // proven empty; only a stretch with no breakpoint may hide something
                    if zero && !lb && !rb && 2.0 * h > hidden_min && hid(a, b) {
                        split = true;
                    }
                }
            }
            if split {
                let m = 0.5 * (a + b);
                next.push((a, m, lbw, 0.0));
                next.push((m, b, 0.0, rbw));
            } else {
                for c in 0..parts {
                    total[c] += k[c];
                }
            }
        }
        // locate every breakpoint of the round at once, a batch of midpoints per step
        // (a bracket also stops when its midpoint can no longer fall strictly inside it, in float64)
        let open_at = |br: &(usize, f64, f64, f64, f64)| {
            let m = 0.5 * (br.1 + br.2);
            br.2 - br.1 > br.4 && m > br.1 && m < br.2
        };
        while brackets.iter().any(open_at) {
            let open: Vec<usize> = (0..brackets.len()).filter(|&k| open_at(&brackets[k])).collect();
            let mids: Vec<f64> = open.iter().map(|&k| 0.5 * (brackets[k].1 + brackets[k].2)).collect();
            let got = eval(&mids)?;
            for (n, &k) in open.iter().enumerate() {
                if got[n].1 == brackets[k].3 { brackets[k].1 = mids[n] } else { brackets[k].2 = mids[n] }
            }
        }
        for &(i, lo, hi, _, _) in &brackets {
            let (a, b, lbw, rbw) = work[i];
            let x = (0.5 * (lo + hi)).clamp(a, b);
            // located within min_len of an end: a signature flickering by rounding (a min or max
            // crossing over too slowly to be told from noise), not a breakpoint; splitting there
            // would peel off a sliver each round and never narrow the rest, so the interval is
            // halved instead
            if x - a < min_len || b - x < min_len {
                let m = 0.5 * (a + b);
                next.push((a, m, lbw, 0.0));
                next.push((m, b, 0.0, rbw));
                continue;
            }
            // the sample just inside a breakpoint goes past the bracket left, and past rounding
            let w = (hi - lo).max(4.0 * f64::EPSILON * x.abs().max(1e-300));
            next.push((a, x, lbw, w));
            next.push((x, b, w, rbw));
        }
        work = next;
    }
    Ok(total)
}

/// Runs `job` over `items` on `threads` threads, keeping their order.
fn par_map<T: Sync, R: Send>(items: &[T], threads: usize, job: &(dyn Fn(&T) -> R + Sync)) -> Vec<R> {
    if threads <= 1 || items.len() < 2 {
        return items.iter().map(job).collect();
    }
    let chunk = items.len().div_ceil(threads);
    std::thread::scope(|sc| {
        let hs: Vec<_> = items.chunks(chunk).map(|c| sc.spawn(move || c.iter().map(job).collect::<Vec<R>>())).collect();
        hs.into_iter().flat_map(|h| h.join().unwrap()).collect()
    })
}

impl Space<'_> {
    /// The integral over every line along `axis` (u along it, (s, t) across it, each measured
    /// from the box's centre) of: inside length, Σ |n_axis|, ∫u, ∫u², s·length, s²·length, s·∫u,
    /// t·length, t²·length, t·∫u, s·t·length — the volume, the axis's share of the area, and the
    /// first and second moments.
    pub fn axis_integral(&self, axis: usize, rtol: f64, scale: [f64; 2], threads: usize, sampled: bool) -> Result<Vec<f64>, String> {
        let (o0, o1) = others(axis);
        let (s0, s1, t0, t1) = (self.lo[o0], self.hi[o0], self.lo[o1], self.hi[o1]);
        let (sc, tc) = (0.5 * (s0 + s1), 0.5 * (t0 + t1));
        let u = points17();
        let probe: Vec<f64> = u.iter().map(|x| s0 + (s1 - s0) * 0.5 * (x + 1.0)).collect();
        let row_scale = [scale[0] / (t1 - t0), scale[1] / (t1 - t0)];
        let min_len = 1e-3 * rtol * self.ext;
        let line = |s: f64, t: f64| if sampled { self.line_sampled(axis, s, t) } else { self.line(axis, s, t) };
        let row = |t: &f64| -> Result<(Vec<f64>, f64), String> {
            let t = *t;
            ROWS.fetch_add(1, Relaxed);
            let line_eval = |xs: &[f64]| -> Result<Vec<(Vec<f64>, f64)>, String> {
                xs.iter().map(|&s| line(s, t).map(|l| {
                    let ds = s - sc;
                    (vec![l.len, l.area, l.m1, l.m2, ds * l.len, ds * ds * l.len, ds * l.m1], l.sig)
                })).collect()
            };
            let mut sig = 0.0;
            for &s in &probe {
                sig += line(s, t)?.sig;
            }
            let hidden = |a: f64, b: f64| self.strip_hides(axis, (a, b), (t, t));
            let hidden: Option<&dyn Fn(f64, f64) -> bool> = if sampled { None } else { Some(&hidden) };
            let r = adapt(&line_eval, 7, s0, s1, rtol, row_scale, min_len, hidden, 1e-3 * (s1 - s0))?;
            let dt = t - tc;
            let full = vec![r[0], r[1], r[2], r[3], r[4], r[5], r[6], dt * r[0], dt * dt * r[0], dt * r[2], dt * r[4]];
            Ok((full, sig))
        };
        if let Ok(spec) = std::env::var("FIELD_ROW") {
            let v: Vec<f64> = spec.split(',').filter_map(|x| x.parse().ok()).collect();
            if v.len() >= 2 && v[0] as usize == axis {
                for &t in &v[1..] {
                    let (r, sig) = row(&t)?;
                    eprintln!("row axis {axis} t {t}: R = {:?} sig {sig}", r);
                }
            }
        }
        let rows_eval = |ts: &[f64]| -> Result<Vec<(Vec<f64>, f64)>, String> {
            par_map(ts, threads, &row).into_iter().collect()
        };
        let hidden = |a: f64, b: f64| self.strip_hides(axis, (s0, s1), (a, b));
        let hidden: Option<&dyn Fn(f64, f64) -> bool> = if sampled { None } else { Some(&hidden) };
        adapt(&rows_eval, 11, t0, t1, rtol, scale, min_len, hidden, 1e-3 * (t1 - t0))
    }
}

pub struct Measures {
    pub volumes: [f64; 3],
    pub area: f64,
    pub centroid: [f64; 3],
    pub inertia: [[f64; 3]; 3],
    pub lo: [f64; 3],
    pub hi: [f64; 3],
    pub bounded: bool,
}

pub fn measure(f: &Tape, set: &Settings) -> Result<Option<Measures>, String> {
    let t0 = std::time::Instant::now();
    // experiment: FIELD_BOX=x0,y0,z0,x1,y1,z1 is the box, and the box search is skipped
    let given: Option<Vec<f64>> = std::env::var("FIELD_BOX").ok()
        .map(|b| b.split(',').filter_map(|x| x.parse().ok()).collect())
        .filter(|v: &Vec<f64>| v.len() == 6);
    let (lo, hi) = match given {
        Some(v) => ([v[0], v[1], v[2]], [v[3], v[4], v[5]]),
        None if set.sampled => return Err("measuring by samples needs the box given (FIELD_BOX)".into()),
        None => match find_box(f)? { Some(b) => b, None => return Ok(None) },
    };
    if std::env::var("FIELD_STATS").is_ok() {
        eprintln!("box {lo:?} {hi:?} in {:.2} s", t0.elapsed().as_secs_f64());
    }
    let ext = (0..3).map(|a| hi[a] - lo[a]).fold(0.0, f64::max);
    let pad = std::f64::consts::PI * 1e-9 * ext;
    let sp = Space { f, lo: lo.map(|x| x - pad), hi: hi.map(|x| x + pad), ext };
    let d: [f64; 3] = std::array::from_fn(|a| sp.hi[a] - sp.lo[a]);
    let box_vol = d[0] * d[1] * d[2];
    let box_area = 2.0 * (d[0] * d[1] + d[1] * d[2] + d[2] * d[0]);
    let mut volumes = [0.0; 3];
    let mut area = 0.0;
    // first and second moments about the box's centre, each the mean of the three axes' estimates
    let mut m1 = [0.0; 3];
    let mut m2 = [[0.0; 3]; 3];
    for axis in 0..3 {
        // a first pass at 1e-2 of the box finds the size the tolerance is relative to; then the real one
        let first = sp.axis_integral(axis, 1e-2, [box_vol, box_area / 3.0], set.threads, set.sampled)?;
        let scale = [first[0].abs().max(1e-9 * box_vol), first[1].abs().max(1e-9 * box_area)];
        let r = sp.axis_integral(axis, set.rtol, scale, set.threads, set.sampled)?;
        volumes[axis] = r[0];
        area += r[1];
        let (o0, o1) = others(axis);
        m1[axis] += r[2] / 3.0;
        m1[o0] += r[4] / 3.0;
        m1[o1] += r[7] / 3.0;
        let mut put = |i: usize, j: usize, x: f64| {
            m2[i][j] += x / 3.0;
            if i != j {
                m2[j][i] += x / 3.0;
            }
        };
        put(axis, axis, r[3]);
        put(o0, o0, r[5]);
        put(o1, o1, r[8]);
        put(axis, o0, r[6]);
        put(axis, o1, r[9]);
        put(o0, o1, r[10]);
    }
    // the centroid and the inertia tensor about it, of unit density, as harness/mass/ gives them
    let v = (volumes[0] + volumes[1] + volumes[2]) / 3.0;
    let centre: [f64; 3] = std::array::from_fn(|a| 0.5 * (sp.lo[a] + sp.hi[a]));
    let g: [f64; 3] = std::array::from_fn(|a| m1[a] / v);
    let s2: [[f64; 3]; 3] = std::array::from_fn(|i| std::array::from_fn(|j| m2[i][j] - v * g[i] * g[j]));
    let tr = s2[0][0] + s2[1][1] + s2[2][2];
    let inertia: [[f64; 3]; 3] = std::array::from_fn(|i| std::array::from_fn(|j| if i == j { tr - s2[i][i] } else { -s2[i][j] }));
    let centroid: [f64; 3] = std::array::from_fn(|a| centre[a] + g[a]);
    let bounded = if set.sampled { sp.bounded_sampled() } else { sp.bounded() };
    Ok(Some(Measures { volumes, area, centroid, inertia, lo: sp.lo, hi: sp.hi, bounded }))
}
